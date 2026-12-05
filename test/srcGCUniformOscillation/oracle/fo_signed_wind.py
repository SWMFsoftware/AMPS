"""Matched full-orbit response to a signed, Gauss-consistent axial charge seed."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

from application_screen import freeze, load_run, moments, sha, write_json
from solver_config import check_receipts, cold_expected

HERE = Path(__file__).resolve().parent
CARD = HERE.parent / "FO_SIGNED_WIND_RESPONSE.md"
FRAMES = ("moving", "rest")
ARMS = ("advective", "local-smoothed")
LEVELS = (2, -2, 0, 1, -1)
CASES = tuple(product(LEVELS, FRAMES, ARMS))


def label(frame, level):
    return f"charge-{frame}-{level:+d}"


def write_inputs(out, seed, levels, frames, schema):
    """Generate physical packets from the common SW-1 scales. The schema
    selects the observer; the charge numerator and velocity seed independently
    select the initial state. The runner verifies every generated file hash.
    """
    base = out / "baseline-packet"
    freeze(base, 32, seed, 2000)
    parent = json.loads((base / "predictions.json").read_text())
    packet = {**parent, "cases": {}}
    for level, frame in product(levels, frames):
        cfg = parent["cases"]["smoke-" + frame].copy()
        header = (base / cfg["params_file"]).read_text().splitlines()[0].split()
        header[0], header[-1] = schema, "1"
        name = label(frame, level)
        path = out / (name + ".params")
        path.write_text(" ".join(header) + f"\n8 0 0\n{level}\n")
        packet["cases"][name] = dict(cfg, params_file=path.name, params_sha256=sha(path),
                                     charge_level=level, modes=[[8, 0, 0]])
    write_json(out / "predictions.json", packet)


def launch(binary, out, revision, jobs):
    """Freeze the existing SW-1 dimensional parameters and a new input schema.

    Keep amplitude_over_b0 zero: there is no injected magnetic wave. The
    signed numerator is a *density* coefficient recorded independently.
    Use separate directories for all solver arms and one binary for the
    complete matrix. A failure in one worker leaves other evidence usable.
    """
    if jobs < 1:
        raise ValueError("expected at least one local worker")
    out.mkdir()
    write_inputs(out, 101, LEVELS, FRAMES, "AS_SIGNED_WIND_1")
    write_json(out / "plan.json", dict(binary=sha(binary), revision=revision, cases=CASES,
               contract=sha(CARD), predictions=sha(out / "predictions.json")))
    def one(case):
        level, frame, arm = case
        env = {k:v for k,v in os.environ.items() if not k.startswith("AMPS_SCREEN_")}
        env.update(AMPS_SCREEN_CURRENT_ESTIMATOR=arm, OMPI_MCA_hwloc_base_binding_policy="none")
        name = label(frame, level)
        cmd = [sys.executable, "-B", str(HERE / "application_screen.py"), "run",
               str(binary), str(out / "predictions.json"), name, str(out / (name+"-"+arm)),
               "--full-orbit", "--ppc", "64", "--ranks", "4", "--revision", revision]
        rc = subprocess.run(cmd, env=env).returncode
        print(name, arm, rc, flush=True)
        return rc
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        return int(any(list(pool.map(one, CASES))))



def modal_work(field, current, dt_volume):
    """Work on particles from k and -k for real fields (k is not Nyquist).

    FFT coefficients are normalized by N. Orthogonality gives the spatial
    mean E.J = 2 Re(E_k* . J_k) for this conjugate pair; multiply by V dt
    for NORM energy. Maxwell work has the opposite sign in the field ledger.
    """
    return 2*dt_volume*np.real(np.sum(field.conj()*current, axis=-1))


def split_signals(plus, minus, zero):
    """Odd finite response and even excess at equal step, frame and loading.

    A sign-independent field/noise cancels in the odd term. Quadratic work
    and heating survive in the even term. Neither subtraction removes a
    nonlinear interaction between the seed and this particular realization.
    """
    return (plus-minus)/2, (plus+minus)/2-zero


def observed_rows(lines, tag, count, width):
    rows = {}
    for line in lines:
        fields = line.split()
        if not fields or fields[0] != tag:
            continue
        index = int(fields[1])
        values = np.array([float(x) for x in fields[2:]])
        if index in rows or values.size != width or not np.isfinite(values).all():
            raise ValueError(f"invalid or duplicate {tag} at {index}")
        rows[index] = values
    if set(rows) != set(range(count)):
        raise ValueError("incomplete " + tag)
    return np.stack([rows[t] for t in range(count)])


def launch_coefficients(charge, a, h, nx, mode):
    """Independent CIC quadrature from the 64 actual subcell coordinates.

    Deposit a periodic line of signed cell weights to the two adjacent
    nodes on each lattice. Then integrate the measured centre charge by a
    periodic prefix sum (discrete Gauss); remove the arbitrary mean Ex.
    This oracle uses neither the driver's cos(kh) transfer nor its sine
    field formula. Stagger-aware projections have the same physical origin.
    """
    k = 2*np.pi*mode/nx
    i = np.arange(nx)
    weight = charge*a*np.cos(k*(i+.5))
    def project(offset):
        line = np.zeros(nx)
        for sub in (.125, .375, .625, .875):
            coord = i+sub-offset
            lo = np.floor(coord).astype(int)
            fraction = coord-lo
            np.add.at(line, lo % nx, weight*(1-fraction)/4)
            np.add.at(line, (lo+1) % nx, weight*fraction/4)
        return line
    center, corner = project(.5), project(0.)
    ex = 4*np.pi*h*np.r_[0., np.cumsum(center[:-1])]
    ex -= ex.mean()
    node = np.exp(-1j*k*i)
    return np.array([np.mean(center*node*np.exp(-.5j*k)), np.mean(ex*node), np.mean(corner*node)])


def current_defects(ex, field, native, species, increment, dt):
    """Independently compare the momentum and field paths in current units.

    Curl(B)_x vanishes for a Fourier mode with k=(kx,0,0), including the
    transverse averages in the actual staggered stencil. Thus longitudinal
    Ampere requires J_x = -(E_x[new]-E_x[old])/(4*pi*dt).
    The particle-law sum can differ from Maxwell's current by exactly the
    explicit correction. The midpoint storage provides a third time check.
    """
    used = native+increment
    defects = dict(
        push=np.max(np.abs(species.sum(axis=1)-native)),
        ampere=np.max(np.abs(np.diff(ex)/(4*np.pi*dt)+used[:,0])),
        midpoint=np.max(np.abs(((ex[1:]+ex[:-1])/2-field[:,0])/(4*np.pi*dt))))
    return used, defects


def case_result(folder, plan, case, expected_seed=101):
    from fo_wind_heating import work_rows
    from sw1_orbit_equivalence import components
    level, frame, arm = case
    manifest, packet, cfg, r = load_run(folder)
    if (manifest['executable_sha256'] != plan['binary'] or manifest['git_revision'] != plan['revision']
            or manifest['prediction_sha256'] != plan['predictions'] or manifest['case'] != label(frame,level)
            or cfg['charge_level'] != level or cfg['frame'] != frame or cfg['modes'] != [[8,0,0]]
            or cfg['angle_deg'] != 45 or cfg['steps'] != 32 or cfg['seed'] != expected_seed or manifest['seed'] != expected_seed
            or manifest['ranks'] != 4 or manifest['threads'] != 1
            or manifest['diagnostics'].get('AMPS_SCREEN_FULL_ORBIT') != '1'):
        raise ValueError("signed case manifest or physical packet mismatch")
    x = r['APP_SETUP'][()]
    nx,ny,nz,steps,ranks = map(int,x[:5])
    h,dt,n0,b0,omega,qe,qi,me,mi,u,vte,vti = x[5:]
    if (nx,ny,nz,steps,ranks) != (32,32,16,32,4):
        raise ValueError("wrong linked mesh or MPI layout")
    scale = packet['scales']
    physical_errors = [4*np.pi*n0*qi**2/mi-1, b0*qi/(mi*omega)-1, 1+qe/qi, 100*me/mi-1,
                       dt*omega-cfg['dt_omega_i'], omega-scale['alfven_over_c'],
                       u-(scale['wind_over_c'] if frame=='moving' else 0), h-.5,
                       vte-scale['electron_vt_over_c'], vti-scale['ion_vt_over_c']]
    expected = cold_expected(arm,1)
    expected['dt'] = 2.5
    path = folder/'stdout.log'
    check_receipts(path,[expected])
    lines = path.read_text().splitlines()
    launches = [l.split() for l in lines if l.startswith('SW1_SIGNED_LAUNCH ')]
    if (len(launches)!=1 or len(launches[0])!=6 or int(launches[0][1])!=level
            or [l for l in lines if l.startswith('APP_LOAD ')]!=['APP_LOAD 64 8192']):
        raise ValueError("missing/mismatched signed launch or load receipt")
    fields, particles, local_var = components(folder,steps,ranks)
    signature = launches[0][2]
    if len(signature)!=16:
        raise ValueError("invalid launch signature")
    tcount = steps+1
    # Explicit layout: centre rho, integer Ex, initial corner rho, species
    # J_e,J_i, and the explicit Maxwell increment. All are complex pairs.
    data = observed_rows(lines,'SW1_SIGNED_MODE',tcount,24)
    z = data[:,::2]+1j*data[:,1::2]
    raw = np.stack([r['APP_MODE'][n,0] for n in range(1,tcount)])
    raw = raw[:,::2]+1j*raw[:,1::2]
    field, native = raw[:,:3], raw[:,6:9]
    species, increment = z[1:,3:9].reshape(steps,2,3), z[1:,9:12]
    used, defects = current_defects(z[:,1],field,native,species,increment,dt)
    charge = n0*qi
    modal_init = abs(z[0,:3]-launch_coefficients(charge,level/8192.,h,nx,8))
    launch_errors = np.array(launches[0][3:],float)/[charge,b0,1.]
    initial = r['APP_STATE'][0,]
    first = r['APP_FIRST'][()]
    volume = nx*ny*nz*h**3
    represented = n0*volume
    norm_errors = [*abs(np.array(physical_errors)),*(modal_init/[charge,b0,charge]),*launch_errors,
                   initial[0]*h/b0, initial[2]*h/b0,
                   np.linalg.norm(first[1:4]-first[4:7]-first[7:10])/(represented*qi*vte)]
    if first[0]<=0 or not np.all(first[10:12]==64*nx*ny*nz):
        raise ValueError("first push population/deposit mismatch")
    quantities = dict(rho=z[:,0], ex=z[:,1], e_theta=field, b_old=raw[:,9:12], j_hat_native=raw[:,3:6], j_native=native, j_maxwell=used,
                      j_explicit_delta=increment, j_species=species)
    fixed, drift, kinetic, bulk_energy = [], [], [], []
    axis = np.array([np.sqrt(.5),0,np.sqrt(.5)])
    for s,(m,vt,q) in enumerate(((me,vte,qe),(mi,vti,qi))):
        rows = [r['APP_MOMENTS'][n,s] for n in range(tcount)]
        means,temp = map(np.asarray,zip(*(moments(row,axis,m,False) for row in rows)))
        start = rows[0]
        # Check all six initial central second moments in laboratory Cartesian
        # axes. This detects a change of thermal loading hidden in a single
        # projection or an excitation that alters the charged species mass.
        diag = start[6:9]/start[1]-means[0]**2
        cross = start[12:15]/start[1]-means[0][[0,0,1]]*means[0][[1,2,2]]
        norm_errors.extend([np.max(abs(diag/vt**2-1)),np.max(abs(cross))/vt**2,
                            np.linalg.norm(means[0]-[u,0,0])/vt,abs(start[1]/represented-1),
                            abs(start[2]/(q*represented)-1)])
        if any(row[0]!=64*nx*ny*nz or abs(row[1]/represented-1)>1e-12 for row in rows):
            raise ValueError("particle population or represented weight changed")
        fixed.append(100*(temp/temp[0]-1))
        drift.append(100*np.linalg.norm(means-means[0],axis=1)/(u if u else vt))
        kinetic.append(np.array([row[11]-start[11] for row in rows]))
        # In the moving case thermal noise can draw on the much larger ion
        # bulk energy. Resolve mean flow and variance in the laboratory
        # frame so equal-and-opposite changes remain visible in the ledger.
        total_bulk = .5*m*np.array([row[1] for row in rows])*np.sum(means**2,axis=1)
        bulk_energy.append(total_bulk-total_bulk[0])
    running_local = np.array([local_var[t] for t in range(tcount)])
    quantities.update(fixed_percent=np.moveaxis(fixed,0,1), drift_percent=np.asarray(drift).T,
                      local_parallel_percent=100*(running_local/running_local[0]-1),
                      kinetic_change=np.asarray(kinetic).T, bulk_change=np.asarray(bulk_energy).T,
                      spread_change=(np.asarray(kinetic)-np.asarray(bulk_energy)).T,
                      species_mode_work=modal_work(field[:,None,:],species,dt*volume),
                      maxwell_mode_work=modal_work(field,used,dt*volume),
                      extra_mode_work=-modal_work(field,increment,dt*volume))
    # The printed field-energy slot is initialized on the first real solve.
    # Construct its launch value independently. For the non-Nyquist signed
    # mode <Ex^2> = 2 |Ex_k|^2. Background B and motional Ey are uniform.
    # Closure uses total species kinetic energy, which includes their bulk
    # motion. Heating/spread alone would omit the wind's energy reservoir.
    electron_work, extra_work = work_rows(path,steps,arm)
    magnetic_and_motional = b0**2*(1+u**2*axis[2]**2)
    initial_field_energy = volume*(magnetic_and_motional+2*abs(z[0,1])**2)/(8*np.pi)
    field_energy = np.r_[initial_field_energy,[r['APP_STATE'][i,][5] for i in range(1,tcount)]]
    field_change = field_energy - initial_field_energy
    energy_scale = initial_field_energy + sum(r['APP_MOMENTS'][0,s][11] for s in (0,1))
    ledger_error = np.max(abs(quantities['kinetic_change'].sum(axis=1)+field_change-extra_work))
    particle_error = np.max(abs(np.diff(quantities['kinetic_change'][:,0])-electron_work[1:]))
    quantities.update(field_energy_change=field_change, cumulative_source_work=extra_work,
                      electron_push_work=electron_work[1:])
    if max(ledger_error,particle_error)>1e-10*energy_scale:
        raise ValueError(f"signed energy ledger mismatch: system={ledger_error}, electron={particle_error}")
    residual = max(r['APP_RESIDUAL'][i,][0] for i in range(1,tcount))
    checks = {k:float(v/(charge*vte)) for k,v in defects.items()}
    if (not np.isfinite(norm_errors).all() or max(norm_errors)>1e-12 or residual>1e-12 or
            max(checks.values())>1e-10):
        raise ValueError(f"startup={max(norm_errors):.5g}, residual={residual:.5g}, current={checks}")
    thermal = max(abs(quantities['fixed_percent'][-1]).max(),abs(quantities['local_parallel_percent'][-1]).max())
    physical = 'PASS' if thermal<=5 and max(quantities['drift_percent'][-1])<=1 else 'FAIL'
    return dict(diagnostic='PASS', physical=physical, initial_signature=signature,
                weighted_launch=[(fields[0,i],particles[0,i]) for i in range(4)],
                initial_corner_charge=[float(z[0,2].real),float(z[0,2].imag)],
                bulk_speed=float(u), current_scale=float(charge*vte),
                max_startup_error=float(max(norm_errors)), max_solve_residual=float(residual),
                current_defects=checks, max_energy_ledger_error=float(ledger_error),
                max_electron_work_error=float(particle_error), terminal_fixed_percent=quantities['fixed_percent'][-1].tolist(),
                terminal_local_percent=quantities['local_parallel_percent'][-1].tolist(),
                terminal_drift_percent=quantities['drift_percent'][-1].tolist()), quantities


def score(runs, out):
    """Save individual verdicts even if a sibling launch failed. An invalid
    matched set cannot contribute a signed response. All half/full comparisons
    use the same physical times, fixed k and the same zero realization.
    """
    out.mkdir()
    plan = json.loads((runs/'plan.json').read_text())
    if (plan['cases']!=list(map(list,CASES)) or plan['contract']!=sha(CARD)
            or plan['predictions']!=sha(runs/'predictions.json')):
        raise ValueError('frozen case list, card or input digest changed')
    cases, traces, pairs, errors = {}, {}, {}, {}
    contrasts = {}
    for case in CASES:
        level,frame,arm = case
        name = label(frame,level)+'-'+arm
        try:
            cases[name],traces[case] = case_result(runs/name,plan,case)
            np.savez_compressed(out/(name+'.npz'), **traces[case])
        except (OSError, ValueError, KeyError, IndexError) as exc:
            cases[name] = dict(diagnostic='ERROR',reason=str(exc))
    for frame in FRAMES:
        try:
            siblings = [cases[label(frame,n)+'-'+arm] for n,arm in product(LEVELS,ARMS)]
            if any(s['diagnostic']!='PASS' for s in siblings):
                raise ValueError('missing certified sibling')
            if len({s['initial_signature'] for s in siblings})!=1:
                raise ValueError('different unweighted marker samples')
            for n in LEVELS:
                if cases[label(frame,n)+'-'+ARMS[0]]['weighted_launch']!=cases[label(frame,n)+'-'+ARMS[1]]['weighted_launch']:
                    raise ValueError('different weighted particles or fields for the estimator pair')
            for arm in ARMS:
                histories = {}
                response = {}
                zero = traces[0,frame,arm]
                for key in zero:
                    odd,even = split_signals(traces[2,frame,arm][key],traces[-2,frame,arm][key],zero[key])
                    half,_ = split_signals(traces[1,frame,arm][key],traces[-1,frame,arm][key],zero[key])
                    histories[key+'_odd'],histories[key+'_even'],histories[key+'_half_odd'] = odd,even,half
                    # Compare the complete complex vector (phase as well as
                    # amplitude). Ratios use the norm over time to avoid
                    # amplifying noise when a component crosses through zero.
                    denominator = np.linalg.norm(odd.ravel())
                    response[key+'_half_defect'] = float(np.linalg.norm((odd-2*half).ravel())/denominator) if denominator else None
                np.savez_compressed(out/(frame+'-'+arm+'-response.npz'),**histories)
                response['max_charge_over_launch'] = float(max(abs(histories['rho_odd']))/abs(histories['rho_odd'][0]))
                response['max_longitudinal_E_over_launch'] = float(max(abs(histories['ex_odd']))/abs(histories['ex_odd'][0]))
                launch_ex = abs(histories['ex_odd'][0])
                response['postlaunch_peak_Ex_over_launch'] = float(max(abs(histories['ex_odd'][1:]))/launch_ex)
                response['last_Ex_over_launch'] = float(abs(histories['ex_odd'][-1])/launch_ex)
                response['peak_midpoint_E_vector_over_launch'] = float(max(np.linalg.norm(histories['e_theta_odd'],axis=1))/launch_ex)
                # E and B share units in Gaussian NORM. B_old is B^0..B^31,
                # so a peak here is reported only over the recorded levels.
                response['peak_old_B_vector_over_launch_E'] = float(max(np.linalg.norm(histories['b_old_odd'],axis=1))/launch_ex)
                response['terminal_even_fixed_percent_points'] = histories['fixed_percent_even'][-1].tolist()
                response['cumulative_even_species_mode_work'] = histories['species_mode_work_even'].sum(axis=0).tolist()
                response['terminal_even_kinetic'] = histories['kinetic_change_even'][-1].tolist()
                pairs[frame+'-'+arm] = response
            # At solve 1 each arm sees identical particles, B and native
            # Jhat/M. At fixed k the prepared-source contrast and M*dE_theta
            # can nearly cancel. Resolve them before taking a magnitude.
            # Later native currents also reflect different particle histories.
            def first_odd(arm, key):
                return (traces[2,frame,arm][key][0,0]-traces[-2,frame,arm][key][0,0])/2
            def difference(key):
                return first_odd(ARMS[0],key)-first_odd(ARMS[1],key)
            correction, response, net = map(difference, ('j_explicit_delta','j_native','j_maxwell'))
            # At rest U=0 and the carried-charge scale vanishes. Save the
            # dimensional complex inputs there; division by U is undefined.
            positive = cases[label(frame,2)+'-'+ARMS[0]]
            negative = cases[label(frame,-2)+'-'+ARMS[0]]
            corner0 = (complex(*positive['initial_corner_charge'])-complex(*negative['initial_corner_charge']))/2
            def complex_pair(v):
                return [float(v.real),float(v.imag)]
            contrasts[frame] = dict(solve=1,component='x',explicit=complex_pair(correction),
                  native_midpoint=complex_pair(response),maxwell=complex_pair(net),
                  carried_reference=complex_pair(corner0*positive['bulk_speed']),
                  native_explicit=complex_pair(difference('j_hat_native')),
                  # A difference of two currents carries both absolute replay
                  # bounds. A ratio of residuals below that scale (notably at
                  # rest) has no defensible physical interpretation.
                  relative_net_to_explicit=float(abs(net/correction))
                     if abs(correction)>2e-10*positive['current_scale'] else None)
        except (ValueError, KeyError) as exc:
            errors[frame] = str(exc)
    write_json(out/'summary.json',dict(cases=cases,pairs=pairs,errors=errors,first_solve_contrast=contrasts,
               diagnostics_passed=sum(c['diagnostic']=='PASS' for c in cases.values()),
               thermal_passed=sum(c.get('physical')=='PASS' for c in cases.values()),
               thermal_failed=sum(c.get('physical')=='FAIL' for c in cases.values())))
    if errors or len(traces)!=len(CASES):
        return 2
    return int(any(c['physical']=='FAIL' for c in cases.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    run = actions.add_parser("launch")
    run.add_argument("binary", type=Path)
    run.add_argument("out", type=Path)
    run.add_argument("revision")
    run.add_argument("--jobs", type=int, default=1)
    assess = actions.add_parser("score")
    assess.add_argument("runs", type=Path)
    assess.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.action == "score":
        try:
            verdict = score(args.runs, args.out)
        except (OSError, ValueError, KeyError, IndexError) as exc:
            print(f"Signed wind evidence error: {exc}", file=sys.stderr)
            verdict = 2
        raise SystemExit(verdict)
    if args.action == "launch":
        raise SystemExit(launch(args.binary.resolve(strict=True), args.out.resolve(), args.revision, args.jobs))
