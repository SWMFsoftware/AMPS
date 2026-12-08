"""Time the eight-slot B9 resolved pilot, then replay the integrated weight pair."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

from replay_resolved_growth_prefix import SEEDS


FRESH_DAMPING_SEEDS = range(372605000, 372605008)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def location(root, storage, r, seed, arm, sign, host_s=100):
    density = 600 if storage=='resolved' else 250
    model = 'wave-number-resolved' if storage=='resolved' else storage
    return root/f'{model}-n{density}-r{r}-dt{host_s}-{sign}'/str(seed)/arm


def run(binary, out, storage, resolved_count=60, fresh_damping=False, host_s=100, slots=8, select_slots=False):
    if select_slots and (resolved_count!=240 or storage!="resolved"):
        raise ValueError("slot selection follows the resolved 240-marker timing arm")
    if host_s!=100 and (host_s not in (25,50) or storage!="resolved" or resolved_count!=240 or fresh_damping):
        raise ValueError("Short host steps are admitted only on the resolved 240-marker time refinement")
    if fresh_damping and (storage!="resolved" or resolved_count!=60):
        raise ValueError("fresh damping uses fixed resolved levels 120 and 240")
    if resolved_count not in (60,120,240) or (storage!="resolved" and resolved_count!=60):
        raise ValueError("unsupported weight pilot")
    out.mkdir(parents=True,exist_ok=False)
    resolved = storage=='resolved'
    # Only statistical weights change within a representation. Reuse the
    # exact archive keys to preserve covariance in 30->60 and 60->80 shifts.
    cases = [(r,s,a,sign) for s in SEEDS for r in ((resolved_count,) if resolved else (60,80))
             for sign in ('growth','damping') for a in ('live','frozen')]
    if fresh_damping:
        # Freeze the full factorial design before MPI starts. Every seed sees
        # the same two marker weights and both wave evolutions.
        cases=[(r,s,a,'damping') for s in FRESH_DAMPING_SEEDS for r in (120,240)
               for a in ('live','frozen')]
    manifest=dict(cases=cases,storage=storage,slots=slots,exe_sha256=digest(binary),
                  host_s=host_s,steps=2400//host_s,density_per_m3=600 if resolved else 250)
    if fresh_damping:
        manifest.update(design="fresh-damping-120-240",primary="paired 240-minus-120 conditioned excess at 2400 s, joules",interval="marginal two-sided 95% Student",refusal_rule="retain every refusal; omit incomplete ensemble contrasts")
    elif resolved:
        manifest['resolved_count']=resolved_count
    if host_s<100:
        manifest.update(design=f"resolved-host{host_s}",primary=f"{host_s}-minus-{2*host_s} s shift in conditioned excess at 2400 s",
                        secondary_cuts_s=[800,1600],weights_fixed=True)
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    def launch(case, measure_memory=False):
        r,seed,arm,sign=case
        dest=location(out,storage,*case,host_s=host_s)
        dest.mkdir(parents=True)
        mode='feedback-'+sign+('-frozen' if arm=='frozen' else '')
        request=dest/'request.txt'
        request.write_text(f"srcsep-b9-bin-window-v1 {mode} 1 1 {host_s} {manifest['steps']} {r} {seed} {manifest['density_per_m3']}\n")
        cmd=['mpiexec','-n','1',str(binary),'--test','B11N01','--test-input',str(request),
             '--test-output',str(dest/'report'),'--test-output-dir',str(dest/'artifacts'),
             '--shock-model','analytical','--turbulence-model','wave-number-resolved' if resolved else 'integrated',
             '--turbulence-source','self-consistent-spectral' if resolved else 'self-consistent-integrated',
             '--coupling','off','--reflection','off','--cascade','off']
        if measure_memory:
            # Measure the native process itself, inside MPI, in KiB.
            cmd[3:3]=['/usr/bin/time','-f','%M','-o',str(dest/'peak-rss-kib.txt')]
        start=time.monotonic()
        with (dest/'native.log').open('x') as log:
            proc=subprocess.run(cmd,cwd=dest,stdout=log,stderr=subprocess.STDOUT,
                                env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',
                                         OMPI_MCA_hwloc_base_binding_policy='none'),
                                timeout=2400 if host_s==25 else 1200)
        record=dict(case=case,elapsed_s=time.monotonic()-start)
        path=dest/'report/results.json'
        if proc.returncode:
            matches=re.findall(r'B9 batch exceeds available wave energy cell=(\d+) bin=(\d+) old_J=(\S+) delta_J=(\S+) proposed_J=([-+.eE0-9]+)',(dest/'native.log').read_text())
            if len(matches)!=1 or arm!='live' or path.exists() or float(matches[0][-1])>=0:
                raise RuntimeError(f'infrastructure or unclassified native error in {dest}')
            record.update(outcome='refused',refusal=matches[0])
        else:
            row,=json.loads(path.read_text())['results']
            if (row['id'],row['status'])!=('B11N01','PASS'):
                raise RuntimeError(str(path))
            record.update(outcome='completed')
        (dest/'trial.json').write_text(json.dumps(record,indent=2)+'\n')
        return record
    start=time.monotonic()
    trials=[]
    if resolved and resolved_count==240:
        # At the new weight level, first check the memory of one complete
        # arm and the number of markers initially loaded into the cell.
        first=cases[0]
        trials.append(launch(first,measure_memory=True))
        folder=location(out,storage,*first,host_s=host_s)
        particles=folder/'report/B11N01/replicate-0/b11-particles-0.csv'
        with particles.open() as stream:
            initial=sum(line.startswith('0,') for line in stream)
        peak=int((folder/'peak-rss-kib.txt').read_text())
        available=int(next(line.split()[1] for line in Path('/proc/meminfo').read_text().splitlines()
                           if line.startswith('MemAvailable:')))
        if select_slots:
            # Resource scheduling is decided after the timing arm. It does
            # not change the frozen seed list or the order of case submission.
            selected=int(input(f"Timing arm took {trials[0]['elapsed_s']:.1f} s. Concurrent slots (1-{slots}): "))
            if not 1<=selected<=slots:
                raise ValueError("slot count exceeds declared maximum")
            slots=selected
        capacity=dict(initial_markers=initial,peak_rss_KiB=peak,available_KiB=available,slots=slots)
        (out/'capacity.json').write_text(json.dumps(capacity,indent=2)+'\n')
        if initial!=283680 or peak<=0 or peak*slots>=available:
            raise RuntimeError(f'240-representative capacity check failed: {capacity}')
    with ThreadPoolExecutor(slots) as pool:
        trials.extend(pool.map(launch,cases[len(trials):]))
    (out/'completed.json').write_text(json.dumps(dict(trials=trials,wall_s=time.monotonic()-start,
                    manifest_sha256=digest(out/'manifest.json')),indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('storage',choices=['resolved','integrated'])
    parser.add_argument('--resolved-count',type=int,choices=(60,120,240),default=60)
    parser.add_argument("--fresh-damping",action="store_true")
    parser.add_argument("--host-s",choices=(25,50,100),type=int,default=100)
    parser.add_argument("--slots",type=int,choices=range(1,9),default=8)
    parser.add_argument("--select-slots-after-timing",action="store_true")
    a=parser.parse_args()
    run(a.binary.resolve(),a.out.resolve(),a.storage,a.resolved_count,a.fresh_damping,a.host_s,a.slots,a.select_slots_after_timing)
