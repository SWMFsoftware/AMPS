#!/usr/bin/env python3
"""Freeze, run, and score Stage-0 SW-1 application-screen development cases."""
import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import shutil
import socket
import subprocess
import time

import numpy as np

from application_reference import alias_candidates, parallel_reference, sw1


HERE = Path(__file__).resolve().parent.parent
ROOT = HERE.parents[1]
SEED_FACTORS = {"zero": 0., "plus": 1., "minus": -1., "half-plus": .5, "half-minus": -.5}
FIELDS = ("APP_SETUP", "APP_STATE", "APP_MOMENTS", "APP_SOLVE", "APP_RESIDUAL", "APP_FIRST", "APP_MODE", "APP_COMPLETE")


def sha(path):
    """Hash the exact bytes used by another run or scorer."""
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, data):
    """Create a finite receipt once, leaving existing evidence intact."""
    with path.open("x") as stream:
        json.dump(data, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


def freeze(directory, steps, seed, wave_steps, heating_study=False):
    """Write a versioned case packet shared by execution and scoring.

    The rest/moving comparisons share physical geometry, seed and
    timestep. Fine cases double cells per axis at fixed extent.
    The short nightly cases use a separate packet from full pilot runs.
    """
    directory.mkdir()
    normal = sw1()
    wave = parallel_reference()
    modes = [[1, 0, 0], [1, 0, 1], [15, 1, 1], [16, 1, 1]]
    if steps < 2 or wave_steps < 2 or not 0 < seed < 2**64:
        raise ValueError("at least two steps and a nonzero uint64 seed are required")
    cases = {
        "smoke-moving": ("moving", 45, 1, steps, 1., 0., modes),
        "smoke-rest": ("rest", 45, 1, steps, 1., 0., modes),
        "smoke-moving-fine": ("moving", 45, 2, steps, 1., 0., modes),
    }
    for frame in ("moving", "rest"):
        cases[f"pilot-{frame}-base"] = (frame, 45, 1, 2000, 1., 0., modes)
        cases[f"pilot-{frame}-half-dt"] = (frame, 45, 1, 4000, .5, 0., modes)
        cases[f"pilot-{frame}-fine"] = (frame, 45, 2, 2000, 1., 0., modes)
        cases[f"thermal-{frame}-fine"] = (frame, 45, 2, 4000, .5, 0., modes)
    if heating_study:
        # Match physical horizon to the first 12 original steps even when
        # the native GC run cannot reach step 32. Powers of two preserve
        # the common observation times exactly in the refinement control.
        for frame in ("moving","rest"):
            cases[f"loading-{frame}"]=(frame,45,1,8,1.,0.,modes)
        for divisor in (2,8,16,128,256):
            for frame in ("moving","rest"):
                cases[f"heating-{frame}-dt{divisor}"]=(frame,45,1,12*divisor,1/divisor,0.,modes)
    for name, factor in SEED_FACTORS.items():
        cases[f"wave-{name}"] = ("rest", 0, 1, wave_steps, 1., factor*1e-6, [[1, 0, 0]])
    receipts = {}
    for name, (frame,angle,grid,count,dt_scale,amplitude,bins) in cases.items():
        path = directory / f"{name}.params"
        dt_omega = dt_scale*normal["dt_omega_i"]
        omega, gamma = wave["stable_rest_omega_over_omega_i"]
        # Keep this text layout synchronized with ApplicationScreen::Run.
        # The dimensionless velocity, frequency and field amplitude scales
        # travel with each case; the executable checks its realized mesh.
        tokens = ("AS_PERIODIC_1", frame, angle, grid, count, seed, dt_omega,
                  normal["alfven_over_c"], normal["wind_over_c"], normal["electron_vt_over_c"],
                  normal["ion_vt_over_c"], amplitude, omega, gamma, 32, len(bins))
        path.write_text(" ".join(map(str,tokens)) + "\n" +
                        "".join(" ".join(map(str, mode))+"\n" for mode in bins))
        receipts[name] = {"params_file": path.name, "params_sha256":sha(path), "frame":frame,
                          "angle_deg":angle, "grid_factor":grid, "steps":count, "seed":seed,
                          "dt_omega_i":dt_omega, "seed_amplitude_over_b0":amplitude, "modes":bins}
    actual_dt = normal["dt_omega_i"]/normal["alfven_over_c"]
    aliases = {
        str(mode): {str(order): alias_candidates(mode,[32,32,16],.5,actual_dt,
                                                  np.array([normal["wind_over_c"],0,0]),order)
                    for order in (3,5,7)}
        for mode in modes
    }
    payload = {"schema":1, "scales":normal, "cases":receipts, "references":wave,
               "alias_nominations":aliases,
               "validity": {"initial_moment_relative":1e-12, "initial_constraint_relative":1e-12,
                            "solver_relative":1e-12, "first_integrated_current_relative":1e-12,
                            "modal_linearity_relative":1e-3},
               "power_and_application_limits": "pending Stage A calibration and formal case freeze"}
    for name in ("application_screen.py", "application_reference.py", "sw1_intrinsic.py", "sw1_grid_work.py"):
        payload.setdefault("analysis_sha256", {})[name]=sha(Path(__file__).with_name(name))
    # The filtered companion uses the same particle deck byte for byte. Freeze
    # its independent runtime selector next to that deck so a cluster replay
    # can verify exactly which field operator was requested.
    selector = directory / "full-periodic.in"
    shutil.copyfile(HERE / "filters" / selector.name, selector)
    payload["full_periodic_selector_sha256"] = sha(selector)
    payload["full_periodic_scorer_sha256"] = {
        name: sha(Path(__file__).with_name(name)) for name in ("sw1_baseline.py", "sw1_closure.py")}
    path = directory/"predictions.json"
    write_json(path,payload)
    for item in directory.iterdir():
        item.chmod(0o444)
    with (directory/"SHA256SUMS").open("x") as stream:
        for item in sorted(directory.iterdir()):
            if item.name!="SHA256SUMS":
                stream.write(f"{sha(item)}  {item.name}\n")


def read_packet(path, case):
    """Refuse analysis against a packet frozen with different code."""
    packet = json.loads(path.read_text())
    config = packet["cases"][case]
    for name, digest in packet["analysis_sha256"].items():
        if sha(Path(__file__).with_name(name)) != digest:
            raise ValueError(f"{name} differs from frozen analysis")
    return packet, config


def run_case(executable, packet_path, case, output, ranks, launcher, revision, full_periodic=False,
             intrinsic_moments=False,full_orbit=False,gyrophase=0,work_grid=False,quiet_cic=False,ppc=16,
             comoving_current=False):
    """Run a fresh private MPI case and record how it was launched."""
    packet, config = read_packet(packet_path,case)
    config_path=packet_path.parent/config["params_file"]
    if sha(config_path)!=config["params_sha256"]:
        raise ValueError("frozen parameters changed")
    executable=executable.resolve(strict=True)
    output.mkdir()
    params=output/"application-screen.params"
    (output/"PT/plots").mkdir(parents=True)
    shutil.copyfile(config_path,params)
    shutil.copyfile(packet_path,output/"predictions.json")
    command=[launcher,"-n",str(ranks),str(executable)]
    # Fix OpenMP and BLAS parallelism so independent physical comparisons
    # vary only the case or the declared MPI layout.
    env={**os.environ,"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1"}
    diagnostics = {}
    if ((full_orbit and (full_periodic or intrinsic_moments or work_grid or config["seed_amplitude_over_b0"]))
            or (gyrophase and not full_orbit) or gyrophase<0 or (work_grid and not intrinsic_moments)):
        raise ValueError("incompatible SW-1 model, grid witness or gyrophase")
    if quiet_cic and config["seed_amplitude_over_b0"]:
        raise ValueError("quiet CIC requires an unseeded physical deck")
    for switch in ("AMPS_SCREEN_FULL_ORBIT","AMPS_SCREEN_GYROPHASE","AMPS_SCREEN_WORK_GRID",
                   "AMPS_SCREEN_QUIET_CIC","AMPS_SCREEN_COMOVING_CURRENT"):
        env.pop(switch,None)
    if full_orbit:
        diagnostics.update(AMPS_SCREEN_FULL_ORBIT="1",AMPS_SCREEN_GYROPHASE=str(gyrophase))
    if comoving_current:
        diagnostics["AMPS_SCREEN_COMOVING_CURRENT"]="1"
    if quiet_cic:
        diagnostics["AMPS_SCREEN_QUIET_CIC"]="1"
    if ppc!=16 or case.startswith("loading-"):
        # Production buffer length limits a run at a particular rank count.
        # The configured global weight scales as 1/ppc at fixed density.
        diagnostics.update(AMPS_SCREEN_MARKERS_PER_SPECIES=str(ppc),AMPS_SCREEN_COUNTER_STRIDE="8192")
    if work_grid:
        diagnostics["AMPS_SCREEN_WORK_GRID"]="1"
    if full_periodic:
        selector = packet_path.parent / "full-periodic.in"
        if sha(selector) != packet.get("full_periodic_selector_sha256"):
            raise ValueError("full-periodic input differs from the frozen packet")
        shutil.copyfile(selector, output / selector.name)
        command.extend(["-input", selector.name])
        # Record B*_parallel/|B| at completed particle positions. Retain
        # both integer B levels before each push for independent replay if
        # a predictor or the following deposition hits a hard GC guard.
        diagnostics.update(AMPS_SCREEN_GC_POPULATION="1", AMPS_SCREEN_TERMINAL_FIELDS="1",
                           AMPS_SW1_DEPOSIT_FAILURE_WITNESS="1", AMPS_SCREEN_FILTER_AUDIT_RHS="1")
    if intrinsic_moments:
        # Sampling only. Use the identical particle deck for both frames and
        # operators, and preserve the magnetic levels for a failed step.
        diagnostics.update(AMPS_SCREEN_INTRINSIC_MOMENTS="1", AMPS_SCREEN_GC_POPULATION="1",
                           AMPS_SCREEN_TERMINAL_FIELDS="1", AMPS_SW1_DEPOSIT_FAILURE_WITNESS="1")
    env.update(diagnostics)
    provenance={"case":case,"executable":str(executable),"executable_sha256":sha(executable),
                "params_sha256":sha(params),"prediction_sha256":sha(packet_path),
                "git_revision":revision or subprocess.check_output(["git","-C",str(ROOT),"rev-parse","HEAD"],text=True).strip(),
                "hostname":socket.gethostname(),"command":command,"ranks":ranks,"threads":1,"seed":config["seed"]}
    if full_periodic:
        provenance.update(filter="full-periodic", filter_input_sha256=sha(output / selector.name))
    if diagnostics:
        provenance["diagnostics"]=diagnostics
    start=time.monotonic()
    with (output/"stdout.log").open("x") as stdout,(output/"stderr.log").open("x") as stderr:
        try:
            code=subprocess.run(command,cwd=output,env=env,stdout=stdout,stderr=stderr).returncode
        except OSError as exc:
            stderr.write(f"Unable to start MPI launcher: {exc}\n")
            code=127
    write_json(output/"run_manifest.json",{**provenance,"elapsed_seconds":time.monotonic()-start,"returncode":code})
    return code


def load_run(directory):
    """Require complete, finite, uniquely keyed records from the linked path."""
    manifest=json.loads((directory/"run_manifest.json").read_text())
    path=directory/"predictions.json"
    if sha(path)!=manifest["prediction_sha256"]:
        raise ValueError("predictions do not match manifest")
    packet, config=read_packet(path,manifest["case"])
    if sha(directory/"application-screen.params")!=config["params_sha256"] or manifest["returncode"]:
        raise ValueError(f"invalid parameter receipt or MPI exit {manifest['returncode']}")
    records={tag:{} for tag in FIELDS}
    with (directory/"stdout.log").open() as source:
        for line in source:
            fields=line.split()
            if not fields or fields[0] not in records:
                continue
            tag=fields[0]
            # The driver prints only from rank zero after global reductions.
            # Time histories key on step plus species/mode where applicable.
            keys=0 if tag in ("APP_SETUP","APP_FIRST","APP_COMPLETE") else 2 if tag in ("APP_MOMENTS","APP_MODE") else 1
            key=tuple(map(int,fields[1:1+keys]))
            values=np.asarray([float(v) for v in fields[1+keys:]])
            if key in records[tag] or not np.all(np.isfinite(values)):
                raise ValueError(f"duplicate or nonfinite {tag} {key}")
            records[tag][key]=values
    steps=config["steps"]
    # State and moments include the initial state. Residuals and modes
    # are assembled during each solve, beginning with step 1.
    required={tag:{()} for tag in ("APP_SETUP","APP_FIRST","APP_COMPLETE")}
    required.update(APP_STATE={(i,) for i in range(steps+1)},APP_SOLVE={(i,) for i in range(1,steps+1)},
                    APP_RESIDUAL={(i,) for i in range(1,steps+1)},
                    APP_MOMENTS={(i,s) for i in range(steps+1) for s in (0,1)},
                    APP_MODE={(i,m) for i in range(1,steps+1) for m in range(len(config["modes"]))})
    sizes={"APP_SETUP":17,"APP_FIRST":12,"APP_COMPLETE":1,"APP_STATE":6,"APP_SOLVE":6,
           "APP_RESIDUAL":1,"APP_MOMENTS":15,"APP_MODE":24}
    for tag,keys in required.items():
        if records[tag].keys()!=keys or any(len(v)!=sizes[tag] for v in records[tag].values()):
            raise ValueError(f"bad {tag} record shape or incomplete trace")
    if records["APP_COMPLETE"][()][0]!=steps:
        raise ValueError("run stopped before the declared horizon")
    return manifest, packet, config, records


def moments(row, axis, mass, gc):
    """Use the population's represented weight for all means and temperatures."""
    weight=row[1]
    u=row[3:6]/weight
    total_var=np.sum(row[6:9]/weight-u*u)
    parallel_var=row[9]/weight-np.dot(u,axis)**2
    tpara=mass*parallel_var
    # The FO perpendicular temperature averages two components. GC
    # stores their combined energy mu*|B|, which equals that temperature
    # in energy units. Subtract the bulk drift in the FO covariance.
    tperp=row[10]/weight if gc else .5*mass*(total_var-parallel_var)
    return u,np.asarray([tpara,tperp])


def score_run(directory):
    """Score the local startup and solve contract and retain trend diagnostics."""
    manifest, packet, config, r=load_run(directory)
    x=r["APP_SETUP"][()]
    nx,ny,nz,steps,ranks=map(int,x[:5])
    h,dt,n0,b0,omega,qe,qi,me,mi,u,vte,vti=x[5:]
    if (nx,ny,nz)!=tuple(config["grid_factor"]*n for n in (32,32,16)) or ranks!=manifest["ranks"]:
        raise ValueError("realized grid or rank count differs from manifest")
    theta=math.radians(config["angle_deg"])
    axis=np.array([math.cos(theta),0.,math.sin(theta)])
    w=n0*(nx*ny*nz)*h**3
    initial=r["APP_STATE"][(0,)]
    first=r["APP_FIRST"][()]
    move=packet["scales"]["wind_over_c"] if config["frame"]=="moving" else 0.
    charge_scale=w*abs(qi)
    # Constraint errors are put on the field scale B0/h (Gaussian units).
    # The integrated first-push mismatch is scaled by e*n*volume*v_te
    # even if the total current of the load is close to zero.
    errors = {
        "normalization": max(abs(4*math.pi*n0*qi*qi/mi-1),abs(b0*qi/mi/omega-1),
                             abs(qe/qi+1),abs(100*me/mi-1),abs(dt*omega-config["dt_omega_i"]),
                             abs(omega-packet["scales"]["alfven_over_c"]),abs(u-move),
                             abs(vte-packet["scales"]["electron_vt_over_c"]),
                             abs(vti-packet["scales"]["ion_vt_over_c"])),
        "initial_constraints":max(initial[0]*h/b0,initial[2]*h/b0,4*math.pi*initial[1]*h/b0),
        "first_integrated_current":np.linalg.norm(first[1:4]-first[4:7]-first[7:10])/(charge_scale*vte),
        "solver_relative": max(r["APP_RESIDUAL"][(step,)][0] for step in range(1,steps+1)),
    }
    if config["seed_amplitude_over_b0"]==0:
        errors["initial_constraint_fields"] = initial[3]/b0
    moment_errors=[]
    changes={}
    full_orbit=manifest.get("diagnostics",{}).get("AMPS_SCREEN_FULL_ORBIT")=="1"
    count=int(manifest.get("diagnostics",{}).get("AMPS_SCREEN_MARKERS_PER_SPECIES",16))
    for s,q,m,vt in ((0,qe,me,vte),(1,qi,mi,vti)):
        start=r["APP_MOMENTS"][(0,s)]
        end=r["APP_MOMENTS"][(steps,s)]
        u0,t0=moments(start,axis,m,s==0 and not full_orbit)
        u1,t1=moments(end,axis,m,s==0 and not full_orbit)
        moment_errors.extend([abs(start[0]/(count*nx*ny*nz)-1),abs(start[1]/w-1),abs(start[2]/(q*w)-1),
                              abs(end[0]/start[0]-1),abs(end[1]/start[1]-1)])
        if config["seed_amplitude_over_b0"]==0:
            moment_errors.append(np.linalg.norm(u0-[u,0,0])/vt)
            moment_errors.append(float(np.max(np.abs(t0/(m*vt*vt)-1))))
            if s==1 or full_orbit:
                # For FO ions the entire covariance is independently scored.
                diag=start[6:9]/w-u0*u0
                cross=start[12:15]/w-u0[[0,0,1]]*u0[[1,2,2]]
                moment_errors.extend([float(np.max(np.abs(diag/(vt*vt)-1))),
                                      float(np.max(np.abs(cross)))/(vt*vt)])
        changes[str(s)]={"initial_mean_v":u0.tolist(),"temperature_change_fraction":(t1/t0-1).tolist(),
                         "drift_change_over_vt":((u1-u0)/vt).tolist()}
    errors["initial_weight_and_moments"]=max(moment_errors)
    limits=packet["validity"]
    thresholds = {
        "normalization": limits["initial_moment_relative"],
        "initial_weight_and_moments": limits["initial_moment_relative"],
        "initial_constraints": limits["initial_constraint_relative"],
        "initial_constraint_fields": limits["initial_constraint_relative"],
        "first_integrated_current": limits["first_integrated_current_relative"],
        "solver_relative": limits["solver_relative"],
    }
    violations = [f"{name}={value:.3g} exceeds {thresholds[name]:g}"
                  for name, value in errors.items() if not value <= thresholds[name]]
    if first[0] <= 0 or not np.all(first[10:12] == count*nx*ny*nz):
        violations.append("first-push deposit ID or marker count does not match the solve")
    valid = not violations
    spectra = score_snapshots(directory,(nx,ny,nz),steps,32,ranks,b0)
    result = {"case":manifest["case"], "startup_and_solve_status":"PASS" if valid else "ERROR",
            "application_status":"INCONCLUSIVE" if valid else "ERROR",
            "application_scope":"development runtime and diagnostic check; full-horizon power and reference budgets pending",
            "records":{"steps":steps,"modes":len(config["modes"])},
            "errors":errors, "violations":violations, "species":changes, "field_spectra":spectra,
            "max_gauss_h_over_b0": max(r["APP_STATE"][(j,)][0] for j in range(steps+1))*h/b0,
            "max_magnetic_divergence_h_over_b0": max(r["APP_STATE"][(j,)][2] for j in range(steps+1))*h/b0,
            "max_production_reported_residual":max(r["APP_SOLVE"][(j,)][2] for j in range(1,steps+1)),
            "max_gmres_iterations":max(int(r["APP_SOLVE"][(j,)][0]) for j in range(1,steps+1))}
    if manifest.get("diagnostics",{}).get("AMPS_SCREEN_QUIET_CIC")=="1":
        entries=[s.split() for s in (directory/"stdout.log").read_text().splitlines() if s.startswith("SW1_QUIET_CIC ")]
        if len(entries)!=1 or not 0<=float(entries[0][1])<1e-13:
            raise ValueError("missing or invalid independently evaluated corner thermal-current receipt")
        result["max_quiet_corner_thermal_current"]=float(entries[0][1])
    if full_orbit:
        # The magnetic force does zero work on a full orbit in the implicit
        # midpoint update. Check the change of the independently stored
        # kinetic energy of the entire species against sum q*w*dt*vbar.E.
        lines=(directory/"stdout.log").read_text().splitlines()
        expected="SW1_ORBIT_MODEL Lapenta2017 "+manifest["diagnostics"]["AMPS_SCREEN_GYROPHASE"]
        if [s for s in lines if s.startswith("SW1_ORBIT_MODEL")]!=[expected]:
            raise ValueError("missing or inconsistent full-orbit dispatch receipt")
        samples=[s.split() for s in lines if s.startswith("SW1_ORBIT ")]
        if [int(s[1]) for s in samples]!=list(range(steps+1)):
            raise ValueError("incomplete full-orbit electron history")
        history=[]
        for n,entry in enumerate(samples):
            first_moment,second_moment,work=map(float,entry[2:])
            row=r["APP_MOMENTS"][(n,0)]
            temp=me*(second_moment/row[1]-(first_moment/row[1])**2)
            if not np.all(np.isfinite([temp,work])) or temp<=0:
                raise ValueError("invalid full-orbit local parallel moment")
            if n:
                prev=r["APP_MOMENTS"][(n-1,0)][11]
                if abs(row[11]-prev-work)>512*np.finfo(float).eps*(abs(prev)+abs(row[11])+abs(work)):
                    raise ValueError(f"full-orbit electron kinetic work mismatch at step {n}")
            if n==0 and (work!=0 or abs(temp-me*vte*vte)>1e-12*me*vte*vte):
                raise ValueError("full-orbit initial thermal variance or work disagrees with the launch")
            history.append(dict(step=n,local_parallel_temperature=temp,kinetic_work=work,
                                axis_temperature=moments(row,axis,me,False)[1][0]))
        result["full_orbit_electrons"]=history
    if manifest.get("filter") == "full-periodic":
        from sw1_baseline import load
        from sw1_closure import COMBINED_SOLVE_TARGET

        # Apply the usual startup, charge, species and assembled-solve gates
        # above, then independently require the installed filter, each
        # F^T M F RHS/work witness, and the actual internal solver target.
        if not (sha(directory / "full-periodic.in") == manifest["filter_input_sha256"]
                == packet["full_periodic_selector_sha256"]):
            raise ValueError("filtered run selector differs from the frozen packet")
        for name, digest in packet["full_periodic_scorer_sha256"].items():
            if sha(Path(__file__).with_name(name)) != digest:
                raise ValueError(f"{name} differs from frozen filter analysis")
        case = dict(params_sha256=config["params_sha256"], expected_filter="combined",
                    count=count, steps=steps, angle=config["angle_deg"], solver_target=COMBINED_SOLVE_TARGET,
                    env={"AMPS_SCREEN_GC_POPULATION":"1", "AMPS_SCREEN_FILTER_AUDIT_RHS":"1"})
        result["filter"] = "full-periodic"
        result["filter_history"] = load(directory, case, len(config["modes"]))
    return result


def grid_spectrum(data, norm):
    """Parseval band energy for one real field. data has axes (z,y,x,component)."""
    size=data.shape[:3]
    k=np.meshgrid(*(2*np.pi*np.fft.fftfreq(n) for n in size),indexing="ij")
    f=np.fft.fftn(data,axes=(0,1,2))/math.prod(size)
    power=np.sum(np.abs(f)**2,axis=3)
    # Transverse averaging removes grid-scale content. Use the squared
    # *amplitude* transfer of I-filter for energy, with normalization so
    # the sum of Fourier powers is the real-space mean squared magnitude.
    filt=np.prod([np.cos(kq/2)**2 for kq in k],axis=0)
    highpass=float(np.sum((1-filt)**2*power))
    total=float(np.sum(power))
    band=np.maximum.reduce([abs(kq) for kq in k])>=.8*np.pi
    bins=np.where(band,power,0.)
    index=np.unravel_index(np.argmax(bins),size)
    mode=[int(round(kq[index]*n/(2*np.pi))) for kq,n in zip(k,size)][::-1]
    return {"highpass_rms_over_reference":math.sqrt(highpass)/norm,
            "highpass_fraction":highpass/total if math.sqrt(total)>1e-12*norm else None,
            "largest_near_nyquist_mode":mode,"largest_mode_amplitude_over_reference":math.sqrt(bins[index])/norm}


def score_snapshots(directory,shape,steps,stride,ranks,reference):
    """Stream one snapshot per rank at a time and check exact ownership."""
    def chunks(path):
        with path.open() as f:
            for step,lines in itertools.groupby(map(str.split,f), key=lambda row:int(row[0])):
                yield step,list(lines)

    expected=sorted(set(range(0,steps+1,stride))|{steps})
    streams=[chunks(directory/f"application-fields-{r}.dat") for r in range(ranks)]
    reports=[]
    shape_zyx=tuple(reversed(shape))
    for parts in itertools.zip_longest(*streams):
        if any(part is None for part in parts) or len({part[0] for part in parts})!=1:
            raise ValueError("snapshot steps differ by rank")
        field=np.zeros((*shape_zyx,6))
        owner=np.zeros(shape_zyx,dtype=bool)
        for number,rows in parts:
            # Each rank emits only canonical physical cells. Assemble a
            # complete periodic volume before applying the global FFT.
            for row in rows:
                if len(row)!=10:
                    raise ValueError("malformed field snapshot")
                xyz=tuple(map(int,row[1:4]))
                idx=xyz[::-1]
                if not all(0<=i<n for i,n in zip(xyz,shape)) or owner[idx]:
                    raise ValueError("invalid or duplicate snapshot owner")
                field[idx]=[float.fromhex(value) for value in row[4:]]
                owner[idx]=True
        if not np.all(owner) or not np.all(np.isfinite(field)):
            raise ValueError("snapshot is incomplete or nonfinite")
        reports.append({"step":number,"electric":grid_spectrum(field[...,:3],reference),
                        "magnetic":grid_spectrum(field[...,3:],reference)})
    if [r["step"] for r in reports]!=expected:
        raise ValueError("snapshot timeline disagrees with the frozen run")
    return reports


def poles(signal, step_size, order):
    """Use signed complex samples so independent directional poles can be fit."""
    signal=np.asarray(signal,dtype=complex)
    if len(signal)<max(4,2*order+1) or order not in (1,2):
        raise ValueError("insufficient samples for the pole fit")
    # Fit the recurrence s[n] = sum_j a[j] s[n-1-j]. Its polynomial
    # roots are exp[(gamma - i*omega) dt], so the sign of Arg is reversed.
    values=np.column_stack([signal[order-1-j:-1-j] for j in range(order)])
    target=signal[order:]
    coeff,_,rank,_=np.linalg.lstsq(values,target,rcond=1e-11)
    norm=np.linalg.norm(target)
    if rank!=order or norm==0:
        raise ValueError("unresolved modal fit")
    roots=np.roots(np.r_[1,-coeff])
    return {"modes":[{"frequency":float(-np.angle(z)/step_size),"growth":float(np.log(abs(z))/step_size)}
                     for z in roots if abs(z)>0],
            "relative_fit_error":float(np.linalg.norm(values@coeff-target)/norm),
            "condition":float(np.linalg.cond(values))}


def signed_response(plus,minus,zero,half_plus,half_minus,amplitude):
    """Check the linear response using an unchanged noise realization.

    Odd differencing cancels the common background. The residual even part
    measures sign asymmetry and the half seed tests amplitude dependence.
    """
    odd=(plus-minus)/(2*amplitude)
    even=(plus+minus-2*zero)/(2*amplitude)
    half=(half_plus-half_minus)/amplitude
    peak=float(np.max(np.abs(odd)))
    if peak==0:
        raise ValueError("zero odd response")
    return odd, {"even_over_odd":float(np.max(np.abs(even))/peak),
                 "half_amplitude_difference":float(np.max(np.abs(odd-half))/peak),
                 "zero_baseline_over_seed_response":float(np.max(np.abs(zero))/(peak*amplitude))}


def wave_score(root, first, last, order):
    """Project matched complex E_theta histories onto right-hand helicity."""
    loaded=[load_run(root/f"wave-{name}") for name in SEED_FACTORS]
    _,packet,config,start=loaded[0]
    if not 1<=first<last<=config["steps"]+1:
        raise ValueError("wave scoring window lies outside the run")
    out=[]
    for factor,(receipt,current,case,records) in zip(SEED_FACTORS.values(),loaded):
        if current!=packet or receipt["executable_sha256"]!=loaded[0][0]["executable_sha256"] or any(
            case[field]!=config[field] for field in ("steps","frame","grid_factor","seed","dt_omega_i","modes")
        ) or case["seed_amplitude_over_b0"]!=factor*1e-6 or not np.array_equal(start["APP_SETUP"][()],records["APP_SETUP"][()]):
            raise ValueError("signed wave loads or time levels do not match")
        e=np.asarray([records["APP_MODE"][(n,0)][:6] for n in range(first,last)])
        field=e[:,::2]+1j*e[:,1::2]
        # Inner product with (e_y + i e_z)/2 after selecting the signed
        # spatial mode. Every sample uses the same midpoint time offset.
        out.append(.5*(field[:,1]-1j*field[:,2]))
    zero,plus,minus,half_plus,half_minus=out
    odd,linearity=signed_response(plus,minus,zero,half_plus,half_minus,1e-6)
    fit=poles(odd,config["dt_omega_i"],order)
    return {"status":"INCONCLUSIVE","linearity":linearity,"poles_over_omega_i":fit,
            "reference":packet["references"],"window":[first,last],
            "reason":"physical mode verdict requires converged space/time, load ensemble and frozen uncertainty"}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    commands=cli.add_subparsers(dest="action",required=True)
    p=commands.add_parser("freeze")
    p.add_argument("directory",type=Path)
    p.add_argument("--steps",type=int,default=32)
    p.add_argument("--seed",type=int,default=101)
    p.add_argument("--wave-steps",type=int,default=2000)
    p.add_argument("--heating-study",action="store_true",help="include matched physical-time refinement decks")
    p=commands.add_parser("run")
    p.add_argument("executable",type=Path)
    p.add_argument("predictions",type=Path)
    p.add_argument("case")
    p.add_argument("output",type=Path)
    p.add_argument("--ranks",type=int,default=1)
    p.add_argument("--launcher",default="mpiexec")
    p.add_argument("--revision",help="source commit for an exported source tree without Git metadata")
    p.add_argument("--full-periodic",action="store_true",
                   help="run the matched filter companion with the frozen full-periodic input and per-step audits")
    p.add_argument("--intrinsic-moments",action="store_true",
                   help="record cellwise GC parallel moments and the actual predictor/deposit margin factors")
    p.add_argument("--full-orbit",action="store_true",help="use production Lapenta2017 for electrons and ions")
    p.add_argument("--quiet-cic",action="store_true",help="balance the thermal current at every corner at launch")
    p.add_argument("--ppc",type=int,choices=(16,64,256),default=16,help="markers per species per physical cell")
    p.add_argument("--comoving-current",action="store_true",help="select the production full-orbit comoving Maxwell current")
    p.add_argument("--gyrophase",type=int,default=0,help="independent full-orbit perpendicular load stream")
    p.add_argument("--work-grid",action="store_true",help="save periodic raw fields and the transpose GC force scatter")
    p=commands.add_parser("score")
    p.add_argument("directory",type=Path)
    p.add_argument("--out",type=Path)
    p=commands.add_parser("wave-score")
    p.add_argument("directory",type=Path)
    p.add_argument("--first",type=int,required=True)
    p.add_argument("--last",type=int,required=True)
    p.add_argument("--order",type=int,choices=(1,2),default=1)
    p.add_argument("--out",type=Path)
    args=cli.parse_args()
    if args.action=="freeze":
        freeze(args.directory,args.steps,args.seed,args.wave_steps,args.heating_study)
        return 0
    if args.action=="run":
        if args.ranks<1:
            cli.error("--ranks must be positive")
        return run_case(args.executable,args.predictions,args.case,args.output,args.ranks,args.launcher,args.revision,
                        args.full_periodic,args.intrinsic_moments,args.full_orbit,args.gyrophase,args.work_grid,args.quiet_cic,args.ppc,
                        args.comoving_current)
    try:
        result=(score_run(args.directory) if args.action=="score" else
                wave_score(args.directory,args.first,args.last,args.order))
    except (ValueError,KeyError,OSError,IndexError) as exc:
        result={"status":"ERROR","reason":str(exc)}
    if args.out:
        write_json(args.out,result)
    print(json.dumps(result,indent=2,sort_keys=True,allow_nan=False))
    return 1 if "ERROR" in result.values() else 0


if __name__=="__main__":
    raise SystemExit(main())
