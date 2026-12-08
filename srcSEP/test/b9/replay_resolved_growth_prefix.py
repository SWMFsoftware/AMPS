"""Replay signed B9 batches with unchanged keys, logging prefix jumps or full-window counts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
import re
from pathlib import Path
import subprocess

SEEDS = range(261210000, 261210008)


def directory(root, representatives, seed, arm, sign="growth"):
    return root/f'wave-number-resolved-n600-r{representatives}-dt100-{sign}'/str(seed)/arm


def replay(exe, dest, archived, full_window=False):
    dest.mkdir(parents=True, exist_ok=False)
    def run(case):
        reps, seed, arm, sign = case
        folder = directory(dest, *case)
        folder.mkdir(parents=True)
        fields = (directory(archived, *case)/'request.txt').read_text().split()
        mode = 'feedback-'+sign + ('-frozen' if arm == 'frozen' else '')
        expected = ['srcsep-b9-refinement-v1', mode, '1', '1', '100', '24', str(reps), str(seed), '600']
        if fields != expected:
            raise ValueError(f'foreign archived request {case}')
        if full_window:
            fields[0] = 'srcsep-b9-bin-window-v1'
        else:
            fields[0], fields[5] = 'srcsep-b9-bin-prefix-v1', '2'
        request = folder/'request.txt'
        request.write_text(' '.join(fields)+'\n')
        cmd = ['mpiexec', '-n','1', str(exe), '--test','B11N01','--test-input',str(request),
               '--test-output',str(folder/'report'),'--test-output-dir',str(folder/'artifacts'),
               '--shock-model','analytical','--turbulence-model','wave-number-resolved',
               '--turbulence-source','self-consistent-spectral','--coupling','off',
               '--reflection','off','--cascade','off']
        with (folder/'native.log').open('x') as log:
            proc = subprocess.run(cmd, cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=False,
                           env=dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                                    OMPI_MCA_hwloc_base_binding_policy='none'), timeout=600)
        if full_window:
            archive_case = directory(archived,*case)
            original = json.loads((archive_case.parent/'pair.json').read_text())[arm]
            if original['outcome']=='refused':
                # Only the same failed wave transaction counts as a replay.
                pattern = r'B9 batch exceeds available wave energy cell=\d+ bin=\d+ old_J=\S+ delta_J=\S+ proposed_J=[-+.eE0-9]+'
                def refusal(path):
                    return re.findall(pattern,path.read_text())
                old = refusal(archive_case/'native.log')
                if (not proc.returncode or not old or refusal(folder/'native.log') != old
                        or (folder/'report/results.json').exists()):
                    raise ValueError('refusal mismatch '+str(folder))
                return (*case,'refused')
        proc.check_returncode()
        row, = json.loads((folder/'report/results.json').read_text())['results']
        if (row['id'], row['status']) != ('B11N01','PASS'):
            raise ValueError(str(folder))
        return (*case,'completed') if full_window else case[:3]
    cases = [(r,s,a,sign) for s in SEEDS for r in (12,30)
             for sign in (('growth','damping') if full_window else ('growth',))
             for a in ('live','frozen')]
    with ThreadPoolExecutor(8 if full_window else 4) as pool:
        done = list(pool.map(run,cases))
    (dest/'completed.json').write_text(json.dumps(dict(completed=done,
        executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest()), indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('binary','destination','archived'):
        parser.add_argument(key,type=Path)
    parser.add_argument("--full-window", action="store_true")
    args = parser.parse_args()
    replay(args.binary.resolve(), args.destination.resolve(), args.archived.resolve(),args.full_window)
