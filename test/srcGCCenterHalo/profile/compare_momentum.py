"""Check the four-scalar full-orbit mass/momentum exchange on matched cold runs.

Run the existing --advective-only taper/shear nightly on both executables with
the PMPI payload tracer. Also run --fo-charge-advection full moving 2
--first-solve under local-smoothed into strict-1r and strict-4r. The latter
exercises the strict plan, which uses a four-value deposition with a six-value
velocity relay. The sparse plans use separate four- and eight-value records.
"""
import argparse
from pathlib import Path
import json

import numpy as np

from compare import load


def inventory(root, pattern):
    return {path.relative_to(root) for path in root.rglob(pattern)}


def verify(before, after):
    def outcomes(tree):
        rows = [json.loads(line) for line in (tree/'results.jsonl').read_text().splitlines()]
        return [(row['test'],row['status']) for row in rows]
    expected = [('Full-orbit advective current '+shape+' '+str(ranks)+'r','PASS')
                for ranks in (1,4) for shape in ('taper','shear')]
    if outcomes(before)!=expected or outcomes(after)!=expected:
        raise ValueError('incomplete or failed cold nightly')
    owners = inventory(before,'charge-rank-*.tsv')
    if not owners or owners!=inventory(after,'charge-rank-*.tsv'):
        raise ValueError('owner file inventory differs')
    for path in owners:
        if (before/path).read_bytes()!=(after/path).read_bytes():
            raise ValueError(f'owner data changed in {path}')
    traces = inventory(before,'alltoallv-rank-0.tsv')
    if traces!=inventory(after,'alltoallv-rank-0.tsv'):
        raise ValueError('MPI trace inventory differs')
    details = {}
    for path in sorted(traces):
        case = path.parent
        ranks = len(list((before/case).glob('alltoallv-rank-*.tsv')))
        old,new = [load(root/case,ranks)[1] for root in (before,after)]
        if old.shape!=new.shape:
            raise ValueError(f'collective count or peer count changed in {case}')
        changed = np.flatnonzero(np.any(old!=new,axis=(1,2)))
        if 'laboratory' in str(case):
            if len(changed):
                raise ValueError(f'laboratory traffic changed in {case}')
            continue
        # The four-rank setup performs three mesh exchanges before publishing
        # the owner key triples. A single-rank periodic setup starts with the
        # keys. The two subsequent same-mesh prepares must differ only in
        # their initial reverse sum and transpose publication, for EVERY peer.
        key = {1:0,4:3}[ranks]
        first = key+1
        # The four-rank shear control deliberately invalidates the cached
        # topology, constructs a second key map, and replays its first RHS.
        # All three preparations must use the narrowed message. The strict
        # smoother has two additional vector publications per prepare.
        calls = 33 if str(case).startswith('strict-') else 31
        rebuild = str(case).startswith('shear-4r/')
        starts = [first, first+calls]
        if rebuild:
            new_keys = first+calls
            if not (np.array_equal(old[new_keys],old[key]) and
                    'FO_SPARSE_HALO_V1 4 1 2 identical-rhs' in (after/case/'run.log').read_text().splitlines()):
                raise ValueError(f'missing verified halo reconstruction in {case}')
            starts = [first, new_keys+1, new_keys+1+calls]
        expected_calls = [j for i in starts for j in (i,i+1)]
        if len(old)!=starts[-1]+calls or not np.array_equal(changed,expected_calls):
            raise ValueError(f'unexpected payload changes {changed.tolist()} in {case}')
        sites = old[key]//12  # three integer coordinates per replica
        if not np.array_equal(sites*12,old[key]):
            raise ValueError(f'invalid owner-key byte count in {case}')
        for i in starts:
            for index, counts in ((i,sites),(i+1,sites.T)):
                if not (np.array_equal(old[index],counts*48) and np.array_equal(new[index],counts*32)):
                    raise ValueError(f'mass/momentum message has wrong size at {case}/{index}')
        off_rank = ~np.eye(ranks,dtype=bool)
        details[str(case)] = dict(ranks=ranks,calls=len(old),changed=changed.tolist(),
                before_bytes_per_prepare=int(old[first:first+2,off_rank].sum()),
                after_bytes_per_prepare=int(new[first:first+2,off_rank].sum()))
    required = {f'strict-{r}r' for r in (1,4)}
    if (not required.issubset(details) or len(details)!=8 or
            any(not any(k.startswith(f'taper-{r}r/') for k in details) for r in (1,4))):
        raise ValueError('incomplete positive-mass and sparse estimator comparison')
    return dict(status='PASS',nightly=dict(expected),owner_files=len(owners),traces=len(traces),width_changes=details)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('before',type=Path)
    cli.add_argument('after',type=Path)
    args = cli.parse_args()
    print(json.dumps(verify(args.before,args.after),indent=2))
