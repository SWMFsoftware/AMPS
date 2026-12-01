"""Score linked field-buffer owner/replica identity, including deep halo cells."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import json
import math
import sys

SIDE = 8
LABELS = {
    'F': ('previous_B', 'current_B', 'half_E', 'current_E', 'deposit_E'),
    'G': ('previous_B_gather_and_gradient', 'current_B_gather_and_gradient'),
}
STEPS = tuple(range(4))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(directory, ranks):
    files = sorted(directory.glob('center-production-rank-*.txt'))
    require(len(files) == ranks, 'rank trace count mismatch')
    rows = []
    owners = defaultdict(dict)
    for rank, path in enumerate(files):
        with path.open() as stream:
            header = stream.readline().split()
            require(header[:4] == ['I', str(rank), str(ranks), '1'], 'bad rank header')
            view_rows = set()
            for line in stream:
                tag, *tokens = line.split()
                step, owner, physical, *indices = map(int, tokens[:9])
                raw = tuple(x + i for x, i in zip(indices[:3], indices[3:]))
                key = tuple(x % SIDE for x in raw)
                data = tuple(float.fromhex(x) for x in tokens[9:])
                require(tag in LABELS and step in STEPS and 0 <= owner < ranks and physical in (0, 1), line)
                require(len(data) == {'F': 15, 'G': 24}[tag] and all(map(math.isfinite, data)), line)
                require((tag, step, raw) not in view_rows, f'duplicate {tag} view at {raw}')
                view_rows.add((tag, step, raw))
                rows.append((tag, step, rank, owner, physical, raw, key, data))
                if physical and rank == owner:
                    require(key not in owners[tag, step], f'duplicate owner at {key}')
                    owners[tag, step][key] = rank, data
            require(all(any(t == tag and cycle == step for t, cycle, _ in view_rows)
                        for tag, step in product(LABELS, STEPS)), f'incomplete steps for rank {rank}')
    for step in STEPS:
        require(len(owners['F', step]) == SIDE**3, f'incomplete F owners at {step}')
        require(len(owners['G', step]) == SIDE**3 // 8, f'incomplete G owners at {step}')
    return rows, owners


def score(directory, ranks):
    rows, owners = read(directory, ranks)
    report = defaultdict(lambda: defaultdict(lambda: dict(samples=0, mismatches=0, max_abs=0.0)))
    # The rank exchange mask uses adjacency in the expanded AMPS tree,
    # where periodic images are separate blocks with their own MPI owner.
    # Measure distance to any locally owned leaf in that tree. Torus
    # distance to a rank's physical cells conflates periodic-image and
    # subdomain exchange when the two image and source owners differ.
    owned_leaves = [set() for _ in range(ranks)]
    for tag, step, rank, thread, _, raw, _, _ in rows:
        if tag == 'F' and step == 0 and rank == thread:
            owned_leaves[rank].add(tuple(i//4*4 for i in raw))
    distance = {}
    for tag, step, rank, thread, _, raw, _, _ in rows:
        if tag == 'F' and step == 0 and rank != thread:
            distance[rank,raw] = min(max(max(low-i, 0, i-(low+3)) for i, low in zip(raw, origin))
                                     for origin in owned_leaves[rank])
    max_owner_e_update = max_owner_b_update = 0.0
    for step in STEPS[1:]:
        for key, (_, value) in owners['F', step].items():
            _, prior = owners['F', step-1][key]
            require(value[:3] == prior[3:6], f'owner B history broken at step {step} {key}')
            require(value[9:12] == tuple(2 * v - p for v, p in zip(value[6:9], prior[9:12])),
                    f'owner theta update mismatch at step {step} {key}')
            require(value[12:] == prior[9:12], f'deposit E snapshot mismatch at step {step} {key}')
            max_owner_b_update = max(max_owner_b_update, *(abs(a-b) for a,b in zip(value[:3],value[3:6])))
            max_owner_e_update = max(max_owner_e_update, *(abs(a-b) for a,b in zip(value[9:12],prior[9:12])))
    require(max_owner_b_update > 0 and max_owner_e_update > 0, 'owners did not update both fields')
    for tag, step, rank, thread, physical, raw, key, values in rows:
        if physical and rank == thread:
            continue
        canonical_owner, expected = owners[tag, step][key]
        if rank == thread:
            scope = ('wrap_periodic_source_and_image_same_rank' if rank == canonical_owner
                     else 'wrap_periodic_image_owner')
        else:
            if physical:
                require(thread == canonical_owner, 'wrong rank recorded as physical owner')
            depth = distance[rank, raw]
            require(depth >= 1, 'remote copy overlaps locally owned support')
            scope = f'remote_{"real" if physical else "periodic_image"}_depth_{depth}'
        width = len(values)//len(LABELS[tag])
        for j, label in enumerate(LABELS[tag]):
            start = j*width
            delta = max(abs(a-b) for a,b in zip(values[start:start+width], expected[start:start+width]))
            stat = report[(scope, step)][label]
            stat['samples'] += 1
            stat['mismatches'] += delta != 0.0
            if delta > stat['max_abs']:
                stat.update(max_abs=delta, example={'reader_rank': rank, 'canonical_owner_rank': canonical_owner,
                            'image_block_rank': thread, 'raw_cell_index': raw, 'canonical_cell_index': key,
                            'actual': values[start:start+width], 'owner_value': expected[start:start+width]})
    summary = {scope: {str(step): report[scope,step] for scope2, step in sorted(report) if scope2 == scope}
               for scope in sorted({scope for scope, _ in report})}
    require(all(s['mismatches']==0 for (scope,k), records in report.items() if k == 0 for s in records.values()),
            'field replicas are inconsistent at startup')
    if ranks > 1:
        require(all((scope, 3) in report for scope in ('remote_real_depth_1', 'remote_real_depth_2')),
                'MPI layout lacks first-layer or deep live copies')
    return dict(status='FAIL' if any(s['mismatches'] for (scope,k), records in report.items() for s in records.values())
                else 'PASS', ranks=ranks, steps=STEPS[1:], max_owner_b_update=max_owner_b_update,
                max_owner_e_update=max_owner_e_update, groups=summary)


directory = Path(sys.argv[1]); ranks = int(sys.argv[2])
try:
    result = score(directory, ranks)
except (ValueError, OSError, KeyError) as error:
    result = dict(status='ERROR', ranks=ranks, reason=str(error))
(directory/'result.json').write_text(json.dumps(result, indent=2) + '\n')
print(result['status'], result.get('reason', ''))
sys.exit({'PASS':0, 'FAIL':1, 'ERROR':2}[result['status']])
