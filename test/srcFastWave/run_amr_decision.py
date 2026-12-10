#!/usr/bin/env python3
"""Run one isolated compact wave case through the linked fast-wave driver."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time

METHODS = ('native','composite-nodal','edge-face','whole-edge','condensed','whole-edge-reconstructed-slab','whole-edge-reconstructed')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('exe',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('method',choices=METHODS)
    parser.add_argument('material',choices=('vacuum','plasma'))
    parser.add_argument('mesh',choices=('coarse','mixed','fine','mixed-fine'))
    parser.add_argument('per',type=int,choices=(32,64,128,256,512))
    parser.add_argument('steps',type=int,nargs='?')
    parser.add_argument('--initial-guess',choices=('previous','axial-predictor'),
                        help='initial 3-D Krylov vector for whole-edge-reconstructed')
    parser.add_argument('--amplitude',type=int,choices=(-2,-1,1,2),default=2)
    parser.add_argument('--ranks',type=int,default=4)
    parser.add_argument('--rankfile',type=Path,help='optional Open MPI rankfile for an isolated run')
    parser.add_argument('--timeout',type=int,default=21600)
    args=parser.parse_args()
    if args.method=='native' and args.mesh.startswith('mixed'):
        parser.error('native mixed mesh is not qualified in this fixture')
    if args.initial_guess and args.method!='whole-edge-reconstructed':
        parser.error('--initial-guess requires whole-edge-reconstructed')
    exe=args.exe.resolve(strict=True)
    out=args.output.resolve()
    out.mkdir(parents=True)
    (out/'PT'/'plots').mkdir(parents=True)
    selected=args.method if args.method not in ('condensed','whole-edge') else 'edge-face'
    initial=f'initial_guess = {args.initial_guess}\n' if args.initial_guess else ''
    (out/'method.in').write_text(
        f'#begin ecsim_method: full_orbit\nmethod = {selected}\n{initial}#end ecsim_method\n')
    vacuum=args.material=='vacuum'
    period=32. if vacuum else 2*math.pi/.0303008429935908
    speed=1. if vacuum else .152978
    steps=args.steps if args.steps is not None else math.ceil(288/(speed*period/args.per))
    geometry='compact-vacuum' if vacuum else 'compact-slab'
    placement=['--rankfile',str(args.rankfile.resolve(strict=True))] if args.rankfile else ['--bind-to','core']
    cmd=['mpiexec','-n',str(args.ranks),*placement,'--report-bindings',str(exe),
         '--analytic-fast-wave-amr','method.in',geometry,args.mesh,str(args.per),str(args.amplitude),str(steps),'1200']
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    manifest=dict(method=args.method,selected=selected,command=cmd,mesh=args.mesh,
                  per=args.per,steps=steps,ranks=args.ranks,vacuum=vacuum,amplitude=args.amplitude*1.25e-5,
                  binary_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),threads=1)
    if args.method=='whole-edge-reconstructed':
        manifest['initial_guess']=args.initial_guess or 'previous'
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    before=time.monotonic()
    try:
        with (out/'run.log').open('wb') as log:
            rc=subprocess.run(cmd,cwd=out,env=env,stdout=log,stderr=subprocess.STDOUT,
                              timeout=args.timeout).returncode
    except subprocess.TimeoutExpired:
        rc=-1
    result=dict(exit=rc,wall_seconds=time.monotonic()-before)
    (out/'elapsed.json').write_text(json.dumps(result,indent=2)+'\n')
    print(out.name,result,flush=True)
    return rc!=0


if __name__=='__main__':
    raise SystemExit(main())
