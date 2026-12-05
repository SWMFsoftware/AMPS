#!/usr/bin/env python3
"""Reproduce the independent RK5(4) accepted-step bisection study for A5.9."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
from a5_shared_orbit_input import write_deck


SEP=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--input',type=Path,default=SEP/'validation/physics/a5_shared_orbit_fixture.json')
    a=p.parse_args()
    if a.jobs<1:p.error('--jobs must be positive')
    root=a.output.resolve()
    root.mkdir(exist_ok=False,parents=True)
    fixture=json.loads(a.input.read_text())
    cc=os.environ.get('CXX','g++')
    binary=root/'temporal'
    sources=[SEP/'test/a5_orbit_temporal_reference.cpp',SEP/'util/sep_finite_wave_a5_reference.cpp']
    argv=[cc,'-O3','-std=c++11','-Werror','-Wall','-Wextra','-Wpedantic','-I'+str(SEP/'util'),
          *map(str,sources),'-o',str(binary)]
    subprocess.run(argv,check=True)
    work=[]
    for name in ('W1','E1'):
        deck=root/(name+'.txt')
        write_deck(fixture,name,deck)
        for scheme in ('FV','lattice','C1'):
            if scheme=='C1' and name=='W1':continue
            for h in ((256,512,1024) if scheme=='FV' else (32,64,128,256)):
                work.append((h, [str(binary),str(deck),scheme,str(h),str(root/f'{name}-{scheme}-{h}.csv')]))
    work.sort(key=lambda pair:-pair[0])
    def run(pair):subprocess.run(pair[1],check=True)
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:list(pool.map(run,work))
    files=[a.input,binary,*sources,SEP/'test/a5_shared_orbit_input.h',
           SEP/'test/a5_shared_orbit_input.py',SEP/'util/sep_finite_wave_a5_reference.h',Path(__file__)]
    receipt=dict(compiler=subprocess.check_output([cc,'--version'],text=True).splitlines()[0],
                 compile_argv=argv,run_argv=[v[1] for v in work],
                 sha256={str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in files})
    (root/'build.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(f'PASS {len(work)} time-bisection histories of the independent C++ reference')


if __name__=='__main__':main()
