"""Run or score the frozen full-orbit SW-1 paired temperature experiment."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

from application_screen import load_run, moments, score_run, sha, write_json
from solver_config import check_receipts, cold_expected
from sw1_orbit_equivalence import components

ARMS = ('advective','laboratory','local-smoothed')
FRAMES = ('moving','rest')
CASES = tuple(product((16,64),(101,203),ARMS,FRAMES))
CARD = Path(__file__).resolve().parents[1]/'FO_WIND_AND_FINE_EDGE.md'


def name(case):
    count,seed,arm,frame = case
    return f'{arm}-{frame}-{count}-seed{seed}'


def launch(binary, packets, out, jobs, launcher, revision):
    out.mkdir()
    write_json(out/'plan.json',dict(contract=sha(CARD),binary=sha(binary),revision=revision,cases=CASES))
    def one(case):
        count,seed,arm,frame = case
        # The archived analysis hashes the launcher itself. Supply the AMPS
        # selector in the per-process environment and verify its actual
        # effect from the first-solve receipt. Each frame shares the exact
        # frozen parameters and counter stride of its matched control.
        env={k:v for k,v in os.environ.items() if not k.startswith('AMPS_SCREEN_')}
        env.update(AMPS_SCREEN_CURRENT_ESTIMATOR=arm,AMPS_SCREEN_COUNTER_STRIDE='512' if count==16 else '8192')
        command=[sys.executable,str(Path(__file__).with_name('application_screen.py')),'run',str(binary),
                 str(packets/f'seed{seed}'/'predictions.json'),'smoke-'+frame,str(out/name(case)),
                 '--ranks','4','--full-orbit','--ppc',str(count),'--revision',revision,'--launcher',launcher]
        rc=subprocess.run(command,env=env).returncode
        print(name(case),rc,flush=True)
        return rc
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        return int(any(list(pool.map(one,CASES))))


def snapshot_energy_change(directory, setup, axis, records):
    """Independent end-to-end energy change on the two SW-1 snapshots.

    The ordinary screen has already verified unique global snapshot ownership.
    E and B on disk are perturbations. In Gaussian normalized units c=1,
    E0=B0 cross U and field energy is h^3 sum (E^2+B^2)/(8*pi).
    Accumulate perturbation squares and background cross terms separately;
    the large, unchanged background energy cancels analytically. Summing each
    species' integer-time kinetic energy includes its bulk and thermal parts.
    """
    ranks=int(setup[4])
    h,b0,wind=setup[5],setup[8],setup[14]
    background=np.r_[np.cross(b0*axis,[wind,0.,0.]),b0*axis].astype(np.longdouble)
    delta=np.longdouble(0)
    for rank in range(ranks):
        snapshots={0:[],32:[]}
        with (directory/f'application-fields-{rank}.dat').open() as stream:
            for line in stream:
                t,_,_,_,*f=line.split()
                snapshots[int(t)].append([float.fromhex(v) for v in f])
        for step,sign in ((0,-1),(32,1)):
            field=np.asarray(snapshots[step],dtype=np.longdouble).reshape(-1,6)
            delta+=sign*np.sum(field*(field+2*background))*h**3/(8*np.longdouble(np.pi))
    for species in (0,1):
        delta+=np.longdouble(records['APP_MOMENTS'][32,species][11])-records['APP_MOMENTS'][0,species][11]
    return float(delta)


def check_load(directory, diagnostics, count, plan):
    # With an explicitly shared stride the 16-marker launcher omits its
    # default count from the manifest. Check the effective values reported
    # by the linked driver before comparing realizations across counts.
    stride = plan.get('counter_stride',512 if count==16 else 8192)
    if 'counter_stride' in plan:
        loads = [s for s in (directory/'stdout.log').read_text().splitlines() if s.startswith('APP_LOAD ')]
        if loads != [f'APP_LOAD {count} {stride}']:
            raise ValueError('missing or inconsistent realized count and counter stride')
    fallback = stride if 'counter_stride' in plan else 512
    if (int(diagnostics.get('AMPS_SCREEN_MARKERS_PER_SPECIES',16))!=count
            or int(diagnostics.get('AMPS_SCREEN_COUNTER_STRIDE',fallback))!=stride):
        raise ValueError('unexpected marker count or counter stride')


def measure(directory,case,plan):
    count,seed,arm,frame = case
    manifest,packet,config,r = load_run(directory)
    diagnostics = manifest['diagnostics']
    check_load(directory, diagnostics, count, plan)
    if (manifest['returncode'] or manifest['executable_sha256']!=plan['binary'] or manifest['git_revision']!=plan['revision']
            or manifest['seed']!=seed or config['angle_deg']!=45 or config['frame']!=frame or config['steps']!=32
            or diagnostics['AMPS_SCREEN_FULL_ORBIT']!='1'
            or manifest['ranks']!=4 or manifest['threads']!=1):
        raise ValueError('wrong launch, particle stream, configuration, or binary')
    expected = cold_expected(arm,1)
    # dt*Omega_i and Omega_i are separately frozen by the case packet.
    # The driver divides by the loaded gyrofrequency to set the step.
    expected['dt'] = config['dt_omega_i']/packet['scales']['alfven_over_c']
    check_receipts(directory/'stdout.log',[expected])
    gate = score_run(directory)
    setup = r['APP_SETUP'][()]
    axis = np.array([np.cos(np.pi/4),0.,np.sin(np.pi/4)])
    temperatures,drifts,initial = [],[],[]
    for s,mass in enumerate(setup[12:14]):
        # T_parallel = m Var(v.b); T_perp = m*(tr(Cov)-Var(v.b))/2.
        # Both are in energy units, with the common bulk velocity removed.
        # The rest run uses an absolute speed bound to avoid division by zero.
        series = [moments(r['APP_MOMENTS'][n,s],axis,mass,False) for n in range(33)]
        u0,t0 = series[0]
        initial.append([*u0,*t0])
        speed_scale = packet['scales']['wind_over_c'] if frame=='moving' else setup[15+s]
        temperatures.append([100*(t/t0-1) for _,t in series])
        drifts.append([100*np.linalg.norm(u-u0)/speed_scale for u,_ in series])
    temperatures=np.array(temperatures)
    drifts=np.array(drifts)
    work = []
    for line in (directory/'stdout.log').open():
        if line.startswith('ECSIM_COMOVING_WORK '):
            work.append(list(map(float,line.split()[1:])))
    fields,particles,variances=components(directory,32,4)
    initial_bits=[(fields[0,r],particles[0,r]) for r in range(4)]
    variance=np.array([variances[n] for n in range(33)])
    parallel=100*(variance/variance[0]-1)
    # The archived parallel-temperature screen projects onto the *local*
    # field at each marker. It can differ physically from the projection
    # onto the launch axis when B tilts. Compare like with like using the
    # independent electron local-field sums recorded by the push diagnostic.
    local=np.array([step['local_parallel_temperature'] for step in gate['full_orbit_electrons']])
    if not np.allclose(local,setup[12]*variance[:,0],rtol=1e-9,atol=1e-16):
        raise ValueError('independent local-field electron variances disagree')
    if arm=='laboratory':
        if work: raise ValueError('unexpected extra laboratory work')
        work=np.zeros((32,3))
    else:
        work=np.array(work)
        if (work.shape!=(32,3) or not np.array_equal(work[:,0],np.arange(1,33))
                or not np.isfinite(work).all() or not np.allclose(np.cumsum(work[:,1]),work[:,2],atol=1e-14,rtol=1e-12)):
            raise ValueError('incomplete or inconsistent signed work timeline')
    # A direct change of Maxwell current at theta=1/2 contributes
    # -dt sum_g V E_theta.(J_used-J_lab) to field plus particle energy.
    # A small linear residual certifies the solve only. Physical limits
    # are evaluated independently on the measured terminal temperatures.
    startup=gate['startup_and_solve_status']
    energy_change=snapshot_energy_change(directory,setup,axis,r)
    energy_defect=energy_change-work[-1,2]
    passed=bool(np.max(abs(temperatures[:,-1]))<=5 and np.max(drifts[:,-1])<=1 and np.max(abs(parallel[-1]))<=5)
    return dict(status=('PASS' if passed else 'FAIL') if startup=='PASS' else 'ERROR',startup=startup,
                residual=gate['errors']['solver_relative'],violations=gate['violations'],initial=initial,
                initial_bits=initial_bits,seed=seed,count=count,arm=arm,frame=frame,
                terminal_temperature_percent=temperatures[:,-1].tolist(),peak_temperature_percent=abs(temperatures).max(axis=1).tolist(),
                terminal_drift_percent=drifts[:,-1].tolist(),peak_drift_percent=drifts.max(axis=1).tolist(),
                local_parallel_percent=parallel[-1].tolist(),parallel_temperature_screen=bool(np.max(abs(parallel[-1]))<=5),
                signed_work=float(work[-1,2]),absolute_work_sum=float(abs(work[:,1]).sum()),
                integer_energy_change=energy_change,energy_minus_signed_work=float(energy_defect),
                packet=manifest['prediction_sha256'])


def score(out):
    plan=json.loads((out/'plan.json').read_text())
    if plan['cases']!=list(map(list,CASES)) or plan['contract']!=sha(CARD):
        raise ValueError('wind case list or contract changed')
    results={}
    for case in CASES:
        try:
            results[name(case)]=measure(out/name(case),case,plan)
        except (OSError,ValueError,IndexError,KeyError) as error:
            results[name(case)]=dict(status='ERROR',reason=str(error))
    for count,seed in product((16,64),(101,203)):
        for frame in FRAMES:
            group=[results[name((count,seed,arm,frame))] for arm in ARMS]
            valid=[r for r in group if 'initial' in r]
            if valid and any(r['packet']!=valid[0]['packet'] or r['initial_bits']!=valid[0]['initial_bits']
                   or not np.allclose(r['initial'],valid[0]['initial'],
                   rtol=2e-13,atol=2e-15) for r in valid):
                for row in group: row.update(status='ERROR',reason='unpaired launch')
    return dict(cases=results,counts=dict(Counter(r['status'] for r in results.values())),
                ordering='electron, ion; parallel, perpendicular')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    cmd=parser.add_subparsers(dest='action',required=True)
    run=cmd.add_parser('run')
    for v in ('binary','packets','directory'): run.add_argument(v,type=Path)
    run.add_argument('--revision',required=True)
    run.add_argument('--jobs',type=int,default=1)
    run.add_argument('--launcher',default='mpiexec')
    assess=cmd.add_parser('score')
    assess.add_argument('directory',type=Path)
    assess.add_argument('output',type=Path)
    args=parser.parse_args()
    if args.action=='run':
        raise SystemExit(launch(args.binary.resolve(),args.packets,args.directory,args.jobs,args.launcher,args.revision))
    result=score(args.directory)
    write_json(args.output,result)
    raise SystemExit(2 if result['counts'].get('ERROR') else int(bool(result['counts'].get('FAIL'))))
