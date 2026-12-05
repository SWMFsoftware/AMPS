#!/usr/bin/env python3
"""Score S1 splitting orders only after successful same-executable predecessors."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PHYSICS = HERE.parent / 'validation/physics'
ASSETS = PHYSICS / 'a5_reference'
PIN_S1 = '9931397106f9df883298177db1b28052d2c107a74996391917e20deb880afbff'
PIN_W1_E1 = 'bb7e3756c2dfea14ee39f722e26aab0b71d49818b70d823a37cf517c350c3e17'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--binary',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    opt=p.parse_args()
    output=opt.output.resolve()
    output.mkdir(parents=True,exist_ok=False)
    binary=opt.binary.resolve(strict=True)
    binary_hash=sha(binary)
    proof=ASSETS/'s1-review.json'
    candidate=ASSETS/'s1.json'
    fixture=PHYSICS/'a5_shared_orbit_fixture.json'
    review=json.loads(proof.read_text())
    check(sha(proof)==PIN_S1 and sha(candidate)==review['reference_sha256'] and
          sha(fixture)==review['fixture_sha256'] and
          sha(PHYSICS/'review_a5_s1.py')==review['independent_source_sha256'],
          'S1 canonical inputs or independent review changed')
    ref=json.loads(candidate.read_text())
    check(all(sha(PHYSICS/name)==v for name,v in ref['source_sha256'].items()),
          'S1 derivation changed after freeze')
    # Actually run the 24 W1/E1/C1 mesh/solver comparisons and the production
    # WKB registry in this very executable. Neither a name nor another build's
    # PASSED result satisfies the declared predecessor relation.
    prev=output/'fwe25'
    with (output/'fwe25.log').open('x') as log:
        subprocess.run([sys.executable,'-B',str(HERE/'score_a5_shared_orbit_lattice.py'),
                       '--binary',str(binary),'--review',str(ASSETS/'w1-e1-review.json'),
                       '--reviewed-sha256',PIN_W1_E1,'--reference',str(ASSETS/'w1-e1.json'),
                       '--output',str(prev)],stdout=log,stderr=subprocess.STDOUT,check=True)
    check(json.loads((prev/'result.json').read_text())['executable_sha256']==binary_hash,
          'FWE25 build mismatch')
    wkb=output/'wkb.log'
    with wkb.open('x') as log:
        subprocess.run([str(binary),'--wkb-predecessors'],stdout=log,stderr=subprocess.STDOUT,check=True)
    wkb_text=wkb.read_text()
    check('PASS=8 FAIL=0 SKIP=0 ERROR=0' in wkb_text and
          all('WKB%02d'%i in wkb_text for i in range(1,9)), 'WKB predecessors incomplete')
    population=output/'population.txt'
    population.write_text(' '.join(map(repr,ref['start_probabilities']+[ref['start_omega']]))+'\n')
    raw=output/'raw.csv'
    subprocess.run([str(binary),'--s1-reviewed',str(prev/'W1.txt'),str(population),str(raw)],check=True)
    with raw.open() as f:
        observed=list(csv.DictReader(f))
    levels=(8,16,32,64,128)
    schemes=('Strang-exact','Strang-donor','Lie-exact','Lie-donor')
    check([(r['scheme'],int(r['steps'])) for r in observed]==[(s,n) for s in schemes for n in levels],
          'duplicate or missing S1 row')
    unsplit=ref['exact_final_omega_stopped']
    rate=json.loads(fixture.read_text())['constants']['alfven0_m_s']/2e8
    prev_err={}
    with (output/'splitting-errors.csv').open('x',newline='') as f:
        sink=csv.writer(f)
        sink.writerow(('scheme','steps','stage_max_CFL','omega','stopped','omega_error','stopped_error',
                       'omega_order','stopped_order'))
        for row in observed:
            scheme,n=row['scheme'],int(row['steps'])
            cfl=float(row['max_stage_cfl'])
            obs=list(map(float,[row['omega'],row['stopped']]))
            err=[a-b for a,b in zip(obs,unsplit)]
            expected=ref['tables'][scheme][levels.index(n)]
            check(max(abs(a-expected[k]) for a,k in zip(obs,('omega','stopped')))<5e-12,
                  'production and independent split histories disagree: '+str(row))
            if scheme.endswith('donor'):
                calls=2*n if scheme.startswith('Strang') else n
                check(int(row['donor_calls'])==calls and 0<cfl<=1 and
                      abs(cfl-rate*ref['duration_s']/calls)<32*sys.float_info.epsilon,
                      'invalid donor operation count or reported CFL')
            else:
                check(int(row['donor_calls'])==0 and cfl==0,'unexpected native donor in exact arm')
            orders=[]
            if scheme in prev_err:
                orders=[math.log2(abs(a/b)) for a,b in zip(prev_err[scheme],err)]
                if scheme=='Strang-exact':
                    check(all(1.99<=v<=2.01 for v in orders), 'Strang-exact order')
                if scheme=='Strang-donor':
                    check(1<=orders[0]<=1.04 and .75<=orders[1]<=.98,'Strang-donor order')
                if scheme=='Lie-exact':
                    check(.96<=orders[0]<=1,'K14 did not independently miss the Strang band')
            if n==128 and scheme=='Strang-exact':
                check(abs(err[0])<=5.6e-7 and abs(err[1])<=8.1e-7,'finest Strang exact error')
            if n==128 and scheme=='Strang-donor':
                check(abs(err[0])<=1.25e-3,'finest donor error')
            prev_err[scheme]=err
            sink.writerow((scheme,n,cfl,*obs,*err,*(orders or ('',''))))
    check(sha(binary)==binary_hash,'executable changed during S1')
    record=dict(scope='FWE28 S1 rows 1-4 on supplied build',result='PASS',rows=len(observed),
                executable_sha256=binary_hash,fwe25_sha256=sha(prev/'result.json'),
                wkb_log_sha256=sha(wkb),s1_review_sha256=PIN_S1,errors_sha256=sha(output/'splitting-errors.csv'))
    (output/'result.json').write_text(json.dumps(record,indent=2,sort_keys=True)+'\n')
    print('PASS FWE28 S1 source splitting and K14; FWE25 and WKB01–WKB08 on same executable')


if __name__=='__main__':
    main()
