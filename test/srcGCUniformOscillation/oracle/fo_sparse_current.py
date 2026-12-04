#!/usr/bin/env python3
"""Prescribed first-deposit experiment for Appendix A of the full-orbit proposal.

Each subprocess starts from fresh AMPS fields and particle lists. The oracle
integrates charge carried through the corner CIC basis, independently of the
deposited Jhat, the mass columns, the AMPS smoother and the MPI decomposition.
A physical FAIL is a result of the experiment and gives a nonzero exit code.
"""
import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import subprocess
import time

import mpmath as mp
import numpy as np
from solver_config import check_receipts, cold_expected

CELLS = (32, 32, 16)
FLUX_LIMIT = 0.01
REFERENCE_LIMIT = 0.002
ARMS = ("laboratory", "local-smoothed", "zero-filled", "support-normalized", "advective")

# Each physical check names its reference. In the prescribed common drift,
# a marker's laboratory velocity is constant because E = -U cross B/c.
# This gives a trajectory-flux oracle independently of the field solve.
# The separately measured increment RHS contains the prepared explicit
# current and the consistent mass response evaluated at E^n. Passing here
# establishes their sum for that launch. Gauss residuals use AMPS's direct
# cell-centre charge and require adjacent position levels and the evolved E.


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def support_reference(shape):
    """Enumerate the actual eight incident marker cells, then apply the
    independent tensor-product polynomial. All mask coefficients are integer
    multiples of 2^-30, exactly representable in binary64 on this fixture."""
    loaded = np.ones(CELLS, dtype=bool)
    if shape == "taper":
        loaded[15:17] = False
    elif shape == "node":
        loaded[15:17, 15:17, 7:9] = False
    elif shape == "wide":
        loaded[15:31] = False
    occupied = np.zeros_like(loaded)
    for offset in itertools.product((0, 1), repeat=3):
        occupied |= np.roll(loaded, offset, axis=(0, 1, 2))
    kernel = np.array([1], dtype=np.int64)
    # A stride-s pass has symbol (z^-s + 2 + z^s)/4. The five strides
    # have total radius seven; their three-dimensional product has denominator
    # 4^15. Compute it as an integer convolution to avoid making agreement
    # depend on the floating-point order of any MPI publication or halo sum.
    for stride in (1, 2, 1, 2, 1):
        poly = np.zeros(2*stride + 1, dtype=np.int64)
        poly[0], poly[stride], poly[-1] = 1, 2, 1
        kernel = np.convolve(kernel, poly)
    result = occupied.astype(np.int64)
    for axis in range(3):
        result = sum(w * np.roll(result, j-7, axis=axis) for j, w in enumerate(kernel))
    return result.astype(float) / 2**30


def flux_reference(shape, level, qminus=-1., qplus=1., digits=70):
    """Independent corner current odd in epsilon, Gaussian NORM units.
    A uniform transverse sheet has unit area and reduces 3-D CIC to the two
    axial weights. The marker at x=i+1/2 travels U*dt=1/64, staying inside
    one linear piece. Endpoint trapezoidal integration is therefore exact.
    Use the actual solver charges for each run; even charge cancels in the
    odd response. Re-evaluation at higher precision checks numerical error."""
    with mp.workdps(digits):
        # For corner g let W_g(x)=max(1-|x-g|/h,0). The time-mean current
        # of a represented signed charge dq is dq U/V times the time mean
        # of W_g(X_mid+U t), -dt/2 <= t <= dt/2. Here h=V=1; uniform
        # transverse sheets sum the y,z weights to one. Both endpoints lie
        # on the same affine CIC segment as X_mid. Consequently the endpoint
        # average below equals the midpoint deposition exactly in arithmetic.
        # Absolute Gauss-law satisfaction at each cell is a different test.
        u, dt, w0 = mp.mpf(1)/16, mp.mpf(1)/4, mp.mpf(1)/16
        taper = [min(1, mp.mpf(min(abs(i-15), abs(i-16)))/4)
                 if shape == "taper" else 1 for i in range(32)]
        wave = [mp.cos(2*mp.pi*(i+mp.mpf("0.5"))/32) for i in range(32)]
        mean = mp.fsum(t*f for t, f in zip(taper, wave)) / sum(taper)
        answer = [mp.mpf(0) for _ in taper]
        for i, t in enumerate(taper):
            # dq is half the difference of the +epsilon and -epsilon
            # represented charges in this cell. At zero epsilon the net
            # current of equal-density co-drifting species is zero; averaging
            # the two signs would erase the small transported signal as well.
            dq = (mp.mpf(qplus)-mp.mpf(qminus))*w0*t*level/128*(wave[i]-mean)
            for g in (i, i+1):
                distances = [abs(i+mp.mpf("0.5")+sgn*u*dt/2-g) for sgn in (-1, 1)]
                weight = mp.fsum(1-d for d in distances)/2
                answer[g % 32] += dq*u*weight
        return np.array([float(v) for v in answer])


def load_grid(path, ranks):
    """Read every physical key once. Missing cells, NaNs in a current, and
    overlapping ownership would invalidate a field comparison."""
    grid = np.empty(CELLS+(7,))
    owner = np.full(CELLS, -1)
    for rank in range(ranks):
        rows = np.loadtxt(path / f"charge-rank-{rank}.tsv", ndmin=2)
        if rows.shape[1] != 10 or not np.isfinite(rows[:, 7:]).all():
            raise ValueError("invalid current record")
        keys = rows[:, :3].astype(int)
        if (not np.array_equal(keys, rows[:, :3]) or np.any(keys < 0)
                or np.any(keys >= CELLS) or len(np.unique(keys,axis=0)) != len(keys)):
            raise ValueError("invalid or repeated physical key")
        index = tuple(keys.T)
        if np.any(owner[index] != -1):
            raise ValueError("two owners for a physical corner")
        owner[index], grid[index] = rank, rows[:,3:]
    if np.any(owner < 0):
        raise ValueError("missing physical corner")
    return grid, owner


def shear_reference(qe, me, qi, mi, moving):
    """Independent axial sheet for a nonzero peculiar-current correction.

    A neutral co-drift on either constant side has zero peculiar current.
    At each shear jump the marker sees its smoothed corner velocity and
    has a nonzero difference v-GU. Uniform transverse loading reduces 3-D
    CIC scatter to the mean of the two incident marker cells. Retain both
    xy rotation components, since B along z rotates a peculiar x velocity.
    """
    u = 1/16 if moving else 0
    marker = np.where(np.arange(32)<16, u, u/2)
    def scatter(x):
        return (x+np.roll(x,1,axis=0))/2
    def smooth(x,stride):
        return (np.roll(x,stride,axis=0)+2*x+np.roll(x,-stride,axis=0))/4
    at_corner = scatter(marker)
    for stride in (1,2,1,2,1):
        at_corner = smooth(at_corner,stride)
    gathered = (at_corner+np.roll(at_corner,-1))/2
    peculiar = np.zeros((32,3))
    laboratory = np.zeros_like(peculiar)
    for q,m in ((qe,me),(qi,mi)):
        # t is signed q B_z dt/(2 m c), c=1 in NORM. The (x,y) rotation
        # alpha=[1,t;-t,1]/(1+t^2) acts on each species before its current
        # is scattered. For this shear E_y=U B_z remains spatially uniform:
        # J_lab includes alpha*(q dt/2m)*E^n, whereas the peculiar part is
        # the explicit rotation of v^n minus the gathered bulk velocity.
        t = q*(1/4)*(1/8)/(2*m)
        factor = (q/16)/(1+t*t)
        p = factor*(marker-gathered)
        peculiar[:,0] += p
        peculiar[:,1] -= t*p
        # alpha[v + (q dt/2m) E_n] with E_n=(0,U B/c,0).
        laboratory[:,0] += factor*(marker+t*t*u)
        laboratory[:,1] += factor*t*(u-marker)
    peculiar = scatter(peculiar)
    laboratory = scatter(laboratory)
    return at_corner, laboratory, laboratory+(smooth(peculiar,1)-peculiar)


def run_halo_control(command, path, env, log):
    """Apply the 90 s deadlock watchdog to the collective rebuild.

    Mesh construction, writing the per-corner tables and the subsequent
    GMRES solve have separate costs. The child flushes both marker lines.
    Reading the log independently keeps the MPI child's stdout/stderr on
    disk even when a timeout terminates the launcher.
    """
    begin = "FO_SPARSE_HALO_BEGIN_V1"
    # The positive must both rebuild the exchange schedule and reproduce all
    # saved RHS entries, then execute the first solve. The 90-second clock
    # brackets only the cache/row check. Neither that time nor the separate
    # whole-run allowance enters a flux, velocity or convergence tolerance.
    end = "FO_SPARSE_HALO_V1 4 1 2 identical-rhs"
    with subprocess.Popen(command, cwd=path, env=env, stdout=log, stderr=subprocess.STDOUT) as child:
        try:
            start = time.monotonic()
            entered = None
            completed = False
            with (path/"run.log").open("r", errors="replace") as progress:
                partial = ""
                while True:
                    rc = child.poll()
                    # A read can end midway through a line. Only full markers
                    # advance the watchdog to a new part of the fixture.
                    lines = (partial + progress.read()).split("\n")
                    partial = lines.pop()
                    now = time.monotonic()
                    for line in lines:
                        if line == begin:
                            if entered is not None:
                                raise ValueError("duplicate rank-local halo rebuild start")
                            entered = now
                        elif line == end:
                            if entered is None or completed:
                                raise ValueError("unexpected rank-local halo rebuild completion")
                            completed = True
                    if rc is not None:
                        if rc == 0 and (entered is None or not completed):
                            raise ValueError("missing rank-local halo rebuild start or completion")
                        return rc
                    if entered is not None and not completed and now-entered >= 90:
                        raise ValueError("rank-local halo rebuild exceeded 90 seconds; possible MPI collective mismatch")
                    if now-start >= 40*60 and (entered is None or completed):
                        phase = "after halo rebuild" if completed else "before halo rebuild"
                        raise ValueError("cold fixture exceeded its nightly runtime allowance " + phase)
                    time.sleep(0.2)
        finally:
            if child.poll() is None:
                child.terminate()
                try:
                    child.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    child.kill()


def run_case(amps, out, ranks, arm, shape, frame, level, first_solve=False, assembly=None,
             local_mesh_change=False, launcher="mpiexec"):
    path = out / f"r{ranks}-{arm}-{shape}-{frame}-{level}"
    path.mkdir()
    env = dict(os.environ, AMPS_SCREEN_CURRENT_ESTIMATOR=arm,
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    cmd = [launcher, "-n", str(ranks), str(amps), "--fo-charge-advection",shape,frame,str(level)]
    if first_solve:
        cmd.append("--first-solve")
    if local_mesh_change:
        cmd.append("--rank-local-mesh-change")
    save(path/"manifest.json",dict(command=cmd,estimator=arm,threads=1))
    with (path/"run.log").open("w") as log:
        if local_mesh_change:
            rc=run_halo_control(cmd,path,env,log)
        else:
            rc=subprocess.run(cmd,cwd=path,env=env,stdout=log,stderr=subprocess.STDOUT).returncode
    lines = (path/"run.log").read_text(errors="replace").splitlines()
    receipts = [line.split() for line in lines if line.startswith("FO_SPARSE_V1 ")]
    if arm=="local-smoothed" and shape!="full":
        if rc != 0 and not receipts and any("ECSIM comoving current requires positive finite represented plasma mass at every corner" in l for l in lines):
            return dict(status="PASS",check="typed empty support refusal",exit=rc), None, None
        raise ValueError("missing strict empty-support refusal")
    if rc or len(receipts)!=1:
        raise ValueError(f"runtime exit {rc}, {len(receipts)} fixture receipts; see {path}/run.log")
    mesh = [line.split() for line in lines if line.startswith("FO_SPARSE_MESH_V1 ")]
    if (len(mesh)!=1 or len(mesh[0])!=7 or mesh[0][:-1]!=["FO_SPARSE_MESH_V1",str(np.prod(CELLS)),"1","1","1","1"]
            or not mesh[0][-1].isdigit()):
        raise ValueError("missing physical mesh evidence")
    rows = [line.split() for line in lines if line.startswith("FO_SPARSE_RHS_V1 ")]
    if (len(rows)!=1 or len(rows[0])!=3 or rows[0][1] not in ("NEW","LEGACY")
            or rows[0][2]!="from-matrix-rows" or (assembly and rows[0][1]!=assembly)):
        raise ValueError("missing or inconsistent Maxwell assembly evidence")
    if first_solve and lines.count(f"FO_SPARSE_SOLVE_V1 {rows[0][1]} matched")!=1:
        raise ValueError("missing first solve RHS comparison")
    if local_mesh_change and lines.count("FO_SPARSE_HALO_V1 4 1 2 identical-rhs")!=1:
        raise ValueError("missing rank-local halo invalidation/rebuild evidence")
    if first_solve:
        # This fixture builds one mesh before its first solve. The receipt
        # uses a collective epoch; the local mesh mutation counter in the
        # geometry record is diagnostic and can differ between MPI ranks.
        expected_config=cold_expected(arm,1)
        expected_config["ecsim_assembly"]=assembly or "NEW"
        check_receipts(path/"run.log",[expected_config])
    receipt=receipts[0]
    if receipt[1:6]!=[arm,shape,frame,str(level),str(ranks)] or len(receipt)!=11:
        raise ValueError("configuration mismatch")
    dt,qe,me,qi,mi=map(float,receipt[6:])
    if dt!=0.25 or any(abs(v/n-1)>8*2**-53 or not np.isfinite(v)
                        for v,n in zip((qe,me,qi,mi),(-1,1,1,25))):
        raise ValueError("fixture units mismatch")
    grid, owner=load_grid(path,ranks)
    result=dict(status="PASS",check="first deposit",assembly=rows[0][1],
                actual_solver_rhs=first_solve,charge=[qe,qi])
    if local_mesh_change:
        result["rank_local_halo_rebuild"]="one rank changed; all four rebuilt; identical RHS"
    if shape=="taper" and ranks>1:
        across=np.count_nonzero(owner[15]!=owner[16])
        result["distinct_owners_across_x16"]=int(across)
        if not across:
            raise ValueError("no MPI owner change across the intended taper face")
    if arm!="laboratory":
        # With constant U and nonempty support, F(chi U)=U F(chi).
        # Zero fill returns the numerator; normalization divides it by F(chi)
        # once, and the zero-support fallback has zero estimator velocity.
        # The independent shear reference supplies the spatially varying U.
        support=support_reference(shape)
        u=(1/16 if frame=="moving" else 0)
        expected=support*u if arm=="zero-filled" else np.where(support>0,u,0)
        if shape=="shear":
            expected=shear_reference(qe,me,qi,mi,frame=="moving")[0][:,None,None]
        speed_error=float(np.max(np.abs(grid[:,:,:,0]-expected)))
        result.update(support_error=float(np.max(np.abs(grid[:,:,:,3]-support))),
                      speed_error=speed_error, fallback_corners=int(np.sum(support==0)))
        if (not np.isfinite(grid[:,:,:,:4]).all() or result["support_error"] or speed_error
                or np.any(grid[:,:,:,1:3]!=0)):
            result["status"]="FAIL"
    current=grid[:,:,:,4:].copy()
    if shape=="shear":
        _,lab,adv=shear_reference(qe,me,qi,mi,frame=="moving")
        reference=(adv if arm=="advective" else lab)[:,None,None,:]
        # Absolute cancellation enclosure in Gaussian current density units,
        # on two represented thermal-free species streams of scale w0*U.
        bound=(2048*2**-53)/(1-2048*2**-53)*2/256
        result.update(source_error=float(np.max(np.abs(current-reference))),
                      roundoff_enclosure=bound, max_trial_minus_lab=float(np.max(np.abs(adv-lab))))
        if result["source_error"]>bound or result["max_trial_minus_lab"]<=bound:
            result["status"]="FAIL"
        return result,current,(qe,qi)
    # At rest, or in the neutral uniform co-drift with an exactly recovered
    # velocity, the physical current is zero. Allow accumulated floating-point
    # cancellation, scaled by represented species current. Zero fill can also
    # produce an even-in-epsilon current at an edge; report it independently.
    zero_error=float(np.max(np.abs(current)))
    if frame=="rest" or level==0:
        result["max_zero_reference_current"]=zero_error
        enclosure=(512*2**-53)/(1-512*2**-53)*(1/16)*(1/16)*2
        result["zero_current_enclosure"]=enclosure
        if zero_error>enclosure:
            result["status"]="FAIL"
    return result, current, (qe,qi)


def score_pair(plus, minus, shape, level, charges):
    # Antisymmetrization isolates transported charge from the shared neutral
    # background and other responses even in epsilon. Both reference and
    # assembled data are current densities at the same periodic corners.
    # Absolute zero-reference controls are scored separately in run_case.
    odd=(plus-minus)/2
    ref=flux_reference(shape,level,*charges)
    precise=flux_reference(shape,level,*charges,digits=110)
    phase=np.exp(-2j*np.pi*np.arange(32)/32)
    amplitude=np.mean(ref*phase)
    planes=[15,17]
    # These are the two occupied corner planes flanking dry plane 16 of
    # the taper. The companion full-support controls use the same indices.
    # Taking the worst per-corner vector mismatch also detects transverse
    # contamination that vanishes on averaging over y or z.
    edge_scale=float(np.max(np.abs(ref[planes])))
    if not edge_scale or not abs(amplitude):
        raise ValueError("unresolved reference scale")
    # The physical vector has only an x component. Score the complex phase
    # and every individual edge corner, including any transverse leakage.
    target=np.zeros((2,1,1,3))
    target[:,0,0,0]=ref[planes]
    edge_error=float(np.max(np.linalg.norm(odd[planes]-target,axis=-1))/edge_scale)
    mode=np.mean(odd*phase[:,None,None,None],axis=(0,1,2))
    # The Fourier reference is a complex x-current at k_x=2*pi/(32h).
    # Compare the complex vectors before taking a norm so a spatial shift,
    # a sign reversal or a transverse component each contribute to error.
    mode_error=float(np.linalg.norm(mode-[amplitude,0,0])/abs(amplitude))
    # The orbit remains in a single affine CIC segment, so the midpoint
    # projection is also its exact trajectory integral. Bound rounding of
    # the final mean Fourier coefficient separately from MP evaluation.
    # N=32 terms plus complex multiplications, phases and normalization.
    # Refine the precision for the real-space integral independently.
    u=2**-53
    fourier_roundoff=256*u/(1-256*u)*np.mean(np.abs(ref))/abs(amplitude)
    ref_error=max(float(np.max(np.abs(ref[planes]-precise[planes]))/edge_scale),
                  float(abs(np.mean((ref-precise)*phase))/abs(amplitude)),fourier_roundoff,2*u)
    if ref_error>REFERENCE_LIMIT:
        raise ValueError("reference uncertainty exceeds allocation")
    return dict(status="PASS" if max(edge_error,mode_error)<=FLUX_LIMIT else "FAIL",
                edge_relative_error=edge_error, mode_relative_error=mode_error,
                reference_relative_precision=ref_error, reference_edge_x=float(ref[17]),
                measured_edge_x=float(odd[17,:,:,0].mean()), reference_mode=[amplitude.real,amplitude.imag],
                measured_mode=[mode[0].real,mode[0].imag])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("amps",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--ranks",nargs="+",type=int,choices=(1,4),default=[1,4])
    parser.add_argument("--arms",nargs="+",choices=ARMS,default=ARMS)
    parser.add_argument("--assembly",choices=("NEW","LEGACY"),help="require this production RHS path")
    parser.add_argument("--first-solve",action="store_true",help="also compare the RHS used by the first field solve")
    parser.add_argument("--rank-local-mesh-change",action="store_true",
                        help="also force the four-rank advective shear case to invalidate one rank's halo cache")
    args=parser.parse_args()
    if args.rank_local_mesh_change and not (args.first_solve and 4 in args.ranks and "advective" in args.arms):
        parser.error("--rank-local-mesh-change requires --first-solve and the four-rank advective arm")
    amps=args.amps.resolve()
    out=args.output.resolve()
    out.mkdir()
    save(out/"freeze.json",dict(scope="prescribed first deposit",binary_sha256=digest(amps),
        scorer_sha256=digest(Path(__file__)),flux_limit=FLUX_LIMIT,reference_limit=REFERENCE_LIMIT,
        ranks=args.ranks,arms=args.arms,assembly=args.assembly,first_solve=args.first_solve,rank_local_mesh_change=args.rank_local_mesh_change,
        nominal_edge_current=flux_reference("taper",2)[17]))
    results={}
    for ranks,arm,shape in itertools.product(args.ranks,args.arms,("taper","full","node","wide","shear")):
        # Levels +/-1 and +/-2 represent signed modulations 1/128 and 1/64.
        # The rest and epsilon=0 levels measure absolute leakage. The wide
        # and isolated holes target support handling; only the neutral shear
        # deliberately generates a nonuniform peculiar-current correction.
        if shape=="shear" and arm not in ("laboratory","advective"):
            continue
        charged=shape in ("taper","full") and (arm!="local-smoothed" or shape=="full")
        if shape in ("node","wide") and arm in ("laboratory","local-smoothed"):
            continue
        for frame in (("moving","rest") if charged else ("moving",)):
            pair={}
            for level in ((0,1,-1,2,-2) if charged else (0,)):
                name=f"r{ranks}-{arm}-{shape}-{frame}-{level}"
                try:
                    rebuild=args.rank_local_mesh_change and ranks==4 and arm=="advective" and shape=="shear"
                    row,current,charges=run_case(amps,out,ranks,arm,shape,frame,level,args.first_solve,args.assembly,rebuild)
                    if current is not None and frame=="moving" and level:
                        if level>0:
                            pair[level]=(current,charges)
                        else:
                            positive,positive_charges=pair.pop(-level)
                            if charges!=positive_charges:
                                raise ValueError("different species units in sign pair")
                            scored=score_pair(positive,current,shape,-level,charges)
                            results[name+"-odd"]=scored
                            print(name+"-odd",scored["status"],flush=True)
                except (ValueError,OSError,KeyError) as error:
                    row=dict(status="ERROR",reason=str(error))
                results[name]=row
                save(out/"results.json",results)
                print(name,row["status"],flush=True)
    print({v:sum(r["status"]==v for r in results.values()) for v in ("PASS","FAIL","ERROR")})
    return 2 if any(r["status"]=="ERROR" for r in results.values()) else int(any(r["status"]=="FAIL" for r in results.values()))


if __name__=="__main__":
    raise SystemExit(main())
