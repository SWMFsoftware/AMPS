#!/usr/bin/env python3
"""Check the actual RNG key *domain* of the fixed C16 M0 run.

There is no stochastic pass criterion on the resulting plasma. A duplicate
seed is an intended repeat across backends or geometries and a design error
within a 16-history ensemble. The position, velocity and six injection streams
must not reuse one another's generator seeds even across different histories.
This tests stream initialization, not statistical independence of MT output.
"""
import hashlib
import json
from pathlib import Path
import numpy as np

SEEDS = tuple(range(8101, 8109)) + tuple(range(8201, 8209))


def mix(x):
    # Evaluate the production Mix permutation as unsigned arithmetic modulo
    # 2**64, never through float64 (which loses the bottom 11 bits of a key).
    x = np.asarray(x, dtype=np.uint64)
    x = (x ^ (x >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
    x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
    return x ^ (x >> np.uint64(31))


def audit(seeds=SEEDS, side=32, pushes=600):
    # The standalone pilot always selects the fine-weight loader. Even the
    # coarse octants are seeded on physical fine tiles. Masking by the sphere
    # can only remove keys from this superset. The position draw is deliberately
    # shared by co-located ions and electrons. The velocity draw is separate.
    # A reservoir initiates one generator per tile, face, push and species,
    # even when no incoming particle survives. Include the empty tiles too.
    slots = np.arange(8, dtype=np.uint64) + np.uint64(0x97661a9b)
    cycles = np.arange(1, pushes+1, dtype=np.uint64) + np.uint64(0x97661a9b)
    cell = mix(np.arange(side**3, dtype=np.uint64) + np.uint64(0x5328c027))
    tile = cell[:side**2]
    terms = [(1, 0, cell, slots)] + [(2, s, cell, slots) for s in range(2)]
    terms += [(20+f, s, tile, cycles) for f in range(6) for s in range(2)]
    per_seed = sum(len(items)*len(clock) for _, _, items, clock in terms)
    keys = np.empty((len(seeds), per_seed), dtype=np.uint64)
    digests = []
    with np.errstate(over='ignore'):
        for row, seed in zip(keys, seeds):
            offset = 0
            for stream, species, items, clock in terms:
                base = mix(seed) ^ mix(stream) ^ mix(0x10076113+species)
                n = len(items)*len(clock)
                row[offset:offset+n] = mix(base ^ mix(clock)[:, None] ^ items).ravel()
                offset += n
            digests.append(hashlib.sha256(row.astype('<u8', copy=False)).hexdigest())
    # A single global sort detects cross-purpose and within-seed collisions
    # as well as literal seed overlap. Comparing per-seed digests alone cannot.
    flat = keys.reshape(-1)
    flat.sort()
    collisions = int(np.count_nonzero(flat[1:] == flat[:-1]))
    return dict(status="FAIL" if collisions else "PASS", seeds=list(seeds), duplicate=8101,
                positions_per_seed=8*side**3, velocities_per_seed=16*side**3,
                inlet_per_seed=12*pushes*side**2, total=int(flat.size), collisions=collisions,
                key_sha256_le_u64=digests)


if __name__ == '__main__':
    # Bind the domain to the actual application branch, and fail closed when
    # a new stream or tuple definition would make this enumerator obsolete.
    file = Path(__file__).resolve().parents[1]/'srcGCUniformOscillation/bounded_wind_comparison.h'
    source = ''.join(file.read_text().split())
    for token in ('selection=pilotConfig?"fine"', 'position(Key(1,cell,o))',
                  'velocity(Key(2,cell,o,s))', 'rng(Key(20+face,tile,cycle,s))',
                  'returnMix(Mix(seed)^Mix(stream)^Mix(item+0x5328c027ULL)^Mix(time+0x97661a9bULL)^Mix(species+0x10076113ULL))',
                  'for(cycle=1;cycle<=steps;++cycle)'):
        if token not in source:
            raise ValueError('Re-audit the C16 production generator: '+token)
    negative = audit((8101, 8101), 2, 2)
    if negative['collisions']*2 != negative['total']:
        raise ValueError('Duplicated generator stream escaped detection')
    result = audit()
    result['production_header_sha256'] = hashlib.sha256(file.read_bytes()).hexdigest()
    result['duplicate_fault_detected'] = True
    print(json.dumps(result, indent=2))
    raise SystemExit(int(result['status'] != 'PASS'))
