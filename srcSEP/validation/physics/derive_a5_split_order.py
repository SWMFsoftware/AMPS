#!/usr/bin/env python3
"""FWE28 exact event-tree order for one and two particles on shared wave bins.

An overflow path contributes zero to the truncated wave moment. Taking
differences for K=4,8,16 avoids any unknown continuum-time limiting value.
This source calculation contains no native mover or wave kernel.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import a5_continuum_chronology_reference as physics
from derive_a5_g4_reference import canonical_inputs


def calculate(name, scheme):
    pair = name == 'G4-2'
    tree = physics.G4Pair(depth=3) if pair else physics.G4(depth=4)
    run = tree.run_pair if pair else tree.run
    values = []
    for steps in (4, 8, 16):
        law, overflow, moments = run(steps, scheme=scheme)
        if abs(math.fsum(law.values())+overflow-1) > 1e-11:
            raise ValueError('tree law and absorbing overflow lost probability')
        # P(no event) uses the (count,plus count) class (0,0). The absolute
        # first moment over retained paths is NOT divided by retained mass.
        values.append([law[(0, 0)], moments[0]/tree.w0[+1]])
    orders = [math.log2(abs((v4-v8)/(v8-v16))) for v4,v8,v16 in zip(*values)]
    if not all((1.97 <= p <= 2.01) == (scheme == 'strang') for p in orders):
        raise ValueError(f'unexpected {name} {scheme} exact-tree order: {orders}')
    return dict(fixture=name,scheme=scheme,depth=tree.depth,K=[4,8,16],
                no_event_and_truncated_wave=values,orders=orders)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fixture',choices=('G4','G4-2'),required=True)
    p.add_argument('--scheme',choices=('strang','lie','start'),required=True)
    p.add_argument('--output',type=Path,required=True)
    a = p.parse_args()
    here = Path(__file__).resolve()
    frozen = here.with_name('a5_g4_fixture.json')
    if canonical_inputs() != json.loads(frozen.read_text()):
        raise ValueError('the order study and canonical G4 physical inputs disagree')
    row = calculate(a.fixture,a.scheme)
    row['source_sha256'] = {x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in
                            (here,frozen,Path(physics.__file__),here.with_name('derive_a5_g4_reference.py'))}
    with a.output.open('x') as f:
        json.dump(row,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')
