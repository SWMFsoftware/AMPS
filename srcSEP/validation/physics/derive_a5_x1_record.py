#!/usr/bin/env python3
"""Build X1's independent 256-bit reference from a serialized binary64 input deck.

Without a campaign-seed override TestSeed returns its first argument. Use
the inherited A4 default and the separately prescribed seed-64 companion.
A CLI override passes the already transformed effective key, including all
64 bits. No event observations from either native engine enter this replay.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import mpmath as mp
import a5_material_deck_encoding as wire

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'test'))
import compare_a5_x1_sequence as reference


def derive(path, seeds):
    deck = json.loads(path.read_text())
    grid = wire.centered_grid([deck['grid/physical_k_lo'], deck['grid/physical_k_hi']])
    if [deck['grid/center_per_m']] != grid['centers_per_m'] or deck['grid/log_width'] != grid['log_width']:
        raise ValueError("X1 declared center or width differs from its physical interval")
    for cell in range(2):
        for branch in range(2):
            wire.require_grid(grid,[deck[f'input/spectrum/{cell}/{branch}/{edge}'] for edge in ('k_lo','k_hi')])
    with mp.workprec(256):
        inputs = {k:mp.mpf(v) for k,v in deck.items() if k.startswith("input/")}
        records = {}
        for seed in seeds:
            if seed < 0 or seed >= 2**64 or str(seed) in records:
                raise ValueError('invalid or duplicated effective seed')
            margins = []
            rows = reference.replay(seed, inputs, margins)
            closest = {label:min(v for k,v in margins if k==label)
                       for label in sorted(set(k for k,v in margins))}
            if min(closest.values()) <= mp.mpf('1e-12') or rows['m2_position_over_L'] <= 2:
                raise ValueError('X1 fixture needs review: ambiguous mark, deadline or escape')
            records[str(seed)] = dict(minimum_separations={k:float(v) for k,v in closest.items()},
                    replay={k:float(v) for k,v in rows.items() if not k.startswith('input/')})
    return dict(status='candidate for review',precision_bits=256, grid=grid, initial_clocks=[
        dict(key=key,event_index=0,uniforms_consumed=1) for key in range(1,5)],
        records=records,source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                            for p in [path,Path(__file__),Path(reference.__file__),Path(wire.__file__)]})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--effective-seed',type=int,nargs='+',default=[20261129,64])
    args=parser.parse_args()
    record=derive(HERE/'a5_x1_canonical_inputs.json',args.effective_seed)
    with args.output.open('x') as out:
        json.dump(record,out,indent=2,sort_keys=True,allow_nan=False)
        out.write('\n')
