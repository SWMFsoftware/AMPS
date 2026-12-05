#!/usr/bin/env python3
"""Derive the candidate A5.9 class and moment manifest for FWE27.

The continuous-time Markov tree is independent of AMPS and has no random
seed. For one or two particles a half-material map scales transverse
momentum and magnetic energy by exp(-H dt/2). Between these maps the
four marks per particle use the midpoint plasma background. On that
subinterval P(t+dt)=exp(dt Q)P(t). The tree retains all marks through
depth d and carries probability entering depth d+1 into an absorbing sink.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import platform

import numpy
import scipy
from scipy.stats import binom
import a5_continuum_chronology_reference as exact


HERE = Path(__file__).resolve().parent
CASES = ('G4', 'G4-2')
CUTS = (2, 4)
N = 65536


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, values):
    # Native readers can recover each binary64 value exactly from these
    # round-trip JSON numbers, including the SI moments around 10^-19 J^2.
    path.write_text(json.dumps(values, indent=2, sort_keys=True, allow_nan=False)+'\n')


def canonical_inputs():
    base = dict(mass_kg=exact.M_P, charge_C=exact.Q_P, light_m_s=exact.C_L,
                permeability_H_m=exact.MU0, B0_T=exact.B0, volume0_m3=exact.VOL0,
                alfven0_m_s=exact.VA0, represented_protons=exact.W_REP,
                source_speed_m_s=exact.V_SRC, first_plasma_pitch=exact.MU_SRC)
    families = {}
    for name,tree in (('G4',exact.G4()), ('G4-2',exact.G4Pair())):
        particles = tree.pair0 if name=='G4-2' else [tree.x0]
        families[name] = dict(
            initial_p_parallel_perp_kg_m_s=[list(x) for x in particles],
            pitch_step=tree.h, depth=tree.depth, horizon_s=tree.horizon,
            expansion_per_s=tree.H, k_edges_per_m=[tree.k_lo,tree.k_hi],
            initial_plus_minus_magnetic_J=[tree.w0[1],tree.w0[-1]])
    return dict(schema='A5-G4-fixtures-v1', constants=base, fixtures=families)


def class_limits(label, members, p):
    if not 0 < p < 1:
        raise ValueError(f'non-interior class probability at {label}')
    mean = N*p
    sd = math.sqrt(mean*(1-p))
    lo,hi = math.ceil(mean-6*sd),math.floor(mean+6*sd)
    return dict(id=label, member_counts=members, probability=p,
                accepted_count_inclusive=[lo,hi],
                exact_binomial_false_fail=float(binom.cdf(lo-1,N,p)+binom.sf(hi,N,p)))


def derive_case(name, cuts, source):
    tree = exact.G4() if name=='G4' else exact.G4Pair()
    # The serialized physical state is authoritative for both the native
    # fixture and this derivation. Avoid reconstructing momenta, bin edges
    # or expansion times independently at each site.
    particles = tuple(tuple(row) for row in source['initial_p_parallel_perp_kg_m_s'])
    tree.x0 = particles[0]
    if name=='G4-2':
        tree.pair0 = particles
    tree.h,tree.depth = source['pitch_step'],source['depth']
    tree.k_lo,tree.k_hi = source['k_edges_per_m']
    tree.w0 = dict(zip((1,-1),source['initial_plus_minus_magnetic_J']))
    tree.horizon,tree.H = source['horizon_s'],source['expansion_per_s']
    law,overflow,moments = tree.run(cuts) if name=='G4' else tree.run_pair(cuts)
    if abs(math.fsum(law.values())+overflow-1) > 1e-12:
        raise ValueError(f'{name} with K={cuts}: tree lost probability')
    classes,rare = [],[]
    for key,p in sorted(law.items()):
        if p*N >= 25:
            classes.append(class_limits(f'n{key[0]}-plus{key[1]}',[list(key)],p))
        else:
            rare.append(key)
    # All observed paths beyond the declared depth have one outcome here
    # irrespective of their energy or their number of plus marks.
    pooled = math.fsum([overflow]+[law[key] for key in rare])
    classes.append(class_limits('pooled',[list(key) for key in rare],pooled))
    if len(classes)!={'G4':25,'G4-2':16}[name]:
        raise ValueError(f'{name} with K={cuts}: unexpected scored class membership')
    scores = {}
    for i,branch in enumerate(('plus','minus')):
        # A path beyond depth contributes literal zero in both moments.
        # The denominator in Var(mean Y) is the total independent ensemble,
        # including all overflow paths. Conditional moments are diagnostics.
        m1,m2 = float(moments[i]),float(moments[-2+i])
        var = m2-m1*m1
        if not (math.isfinite(var) and var>0):
            raise ValueError(f'{name} K={cuts}: unresolved energy variance')
        scores[branch] = dict(E_Y_J=m1, E_Y2_J2=m2, standard_error_J=math.sqrt(var/N),
                              conditional_mean_J=m1/(1-overflow))
    return dict(tree_depth=tree.depth,cuts=cuts,overflow_probability=overflow,
                classes=classes,truncated_magnetic_moments=scores,
                class_bonferroni_upper_bound=math.fsum(row['exact_binomial_false_fail'] for row in classes))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--derive-inputs', type=Path, help='write the canonical SI fixture and exit')
    parser.add_argument('--inputs', type=Path, default=HERE/'a5_g4_fixture.json')
    parser.add_argument('--output', type=Path, help='write the independently derived candidate statistics')
    parser.add_argument('--verify', type=Path, help='rederive and compare the complete receipt')
    args=parser.parse_args()
    if sum(x is not None for x in (args.derive_inputs,args.output,args.verify))!=1:
        parser.error('choose one of --derive-inputs, --output and --verify')
    if args.derive_inputs:
        write(args.derive_inputs,canonical_inputs())
        return
    inputs=json.loads(args.inputs.read_text())
    if inputs!=canonical_inputs():
        raise ValueError('supplied SI fixture differs from the declared G4/G4-2 derivation')
    cases={f'{name}/K{cuts}':derive_case(name,cuts,inputs['fixtures'][name])
           for name in CASES for cuts in CUTS}
    result=dict(schema='A5-G4-statistics-v1', gate='FWE27', replicas=N,
                reference_status='candidate for A5.9 review',
                inputs_sha256=digest(args.inputs), deriving_script_sha256=digest(Path(__file__)),
                independent_tree_sha256=digest(Path(exact.__file__)),
                numeric_environment=dict(python=platform.python_version(),numpy=numpy.__version__,
                                         scipy=scipy.__version__),
                normal_approximation_eight_moment_tails=8*math.erfc(6/math.sqrt(2)),
                cases=cases)
    if args.verify:
        if result!=json.loads(args.verify.read_text()):
            raise ValueError('candidate, inputs, derivation or tree source changed')
        print('PASS exact replay of four FWE27 trees and 90 manifest entries')
    else:
        write(args.output,result)
        print('Wrote four exact tree laws, 82 class checks and eight SI moment checks')


if __name__=='__main__':
    main()
