"""Locate B9 resolved feedback by host interval and bin, from native particle cuts."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal

from replay_resolved_growth_prefix import SEEDS, directory
from audit_feedback_pilots import kinetics, require
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from run_b11_legacy_benchmark import native_particles, score_artifacts
from b11_benchmark_contract import Case, digest


def populations(rows):
    """N_i is physical proton count, not the number of representative markers."""
    counts = {}
    for r in rows.values():
        if r['resonant']:
            key = (r['primed_momentum'], r['pitch'] > 0)
            nodes = counts.setdefault(key, {})
            mu = r['pitch']
            nodes[mu] = nodes.get(mu, 0.) + r['weight']
    return counts


def advance_blocks(mesh, start, wave, deck, edges, integrals, observed=None, host_s=100):
    """Independent fixed-duration birth-death solve, or a direct net-crossing work decode.

    Detailed balance gives stationary measure m_i = dual_width_i / clock_i.
    The link current is c_j (N_i/m_i - N_{i+1}/m_{i+1}), where c_j = D/h.
    Similarity by sqrt(m) makes the generator symmetric tridiagonal. With waves
    frozen over a host interval its matrix exponential gives exact expected
    counts up to eigensolver roundoff. A zero-flux left wall makes net rightward
    crossings at link i equal minus the prefix sum of all count changes through i.
    Each net crossing carries particle work gamma_A v_A p' (mu_{i+1}-mu_i).
    This also decodes actual marked work from endpoint occupations alone, even
    when a particle recrosses a link. No rate model enters that decoding.
    """
    payment = np.zeros(128)
    end = {}
    for key, nodes in mesh.items():
        p, _ = key
        mu = np.array(sorted(nodes))
        h = np.diff(mu)
        old = np.array([start[key].get(x, 0.) for x in mu])
        k = deck.gamma_a*deck.charge*deck.field/(p*abs((mu[1:]+mu[:-1])/2))
        j = np.searchsorted(edges,k)-1
        if observed is None:
            gp = math.hypot(1, p/(deck.mass*deck.c))
            v = p/(gp*deck.mass)
            mass = (np.r_[0.,h]+np.r_[h,0.])/2*deck.gamma_a*(1+deck.alfven*v*mu/deck.c**2)
            mid = (mu[1:]+mu[:-1])/2
            c = (math.pi*deck.omega/(2*gp*deck.rho*deck.alfven**2)*
                 (1-mid**2)*k*kinetics.shape(deck,k)*wave[j]/
                 (deck.volume*deck.gamma_a**2*integrals[j]*h))
            lam, vec = eigh_tridiagonal(-(np.r_[0.,c]+np.r_[c,0.])/mass,
                                        c/np.sqrt(mass[1:]*mass[:-1]),lapack_driver='stev')
            root = np.sqrt(mass)
            # expm1 avoids subtracting the initial population after propagation.
            delta = root*(vec @ (np.expm1(host_s*lam)*(vec.T @ (old/root))))
        else:
            require(set(observed[key]) <= set(nodes), 'undocumented pitch state')
            delta = np.array([observed[key].get(x,0.) for x in mu])-old
        end[key] = dict(zip(mu, old+delta))
        np.add.at(payment,j,-np.cumsum(delta)[:-1]*deck.gamma_a*deck.alfven*p*h)
    return end,payment


def compare_prefix(new, old, name):
    current = (new/name).read_bytes().splitlines()
    require(current == (old/name).read_bytes().splitlines()[:len(current)], 'prefix mismatch '+str(new/name))


def read_waves(path, steps=2):
    waves = np.zeros((steps+1,128))
    with path.open() as stream:
        for r in csv.DictReader(stream):
            i,j=int(r['interval']),int(r['bin'])
            waves[i,j]=float(r['magnetic_j_before'])
            waves[i+1,j]=float(r['magnetic_j_after'])
    return waves


def audit(native, archived):
    contract, deck = kinetics.read_contract()
    edges, integral = kinetics.grid(deck,128,32)
    # Cross-check the mean-field total using the existing B11 BDF count-and-wave
    # integrator on its independently constructed grid (no native node input).
    common = dict(resolved=True, epsilon=.2, wave_bins=128, speed_nodes=16,
                  pitch_width=.025, pitch_grid=128, spectral_order=32, host_step=100,
                  duration=200, density=600, rtol=1e-9, method='BDF')
    bdf = [kinetics.solve(deck,contract,frozen=frozen,**common)['work_j'][-1]
           for frozen in (False,True)]
    results, fingerprints = {}, {}
    max_error = 0.
    for reps in (12,30):
        cases = []
        for seed in SEEDS:
            arms = {}
            for arm in ('live','frozen'):
                prefix = directory(native,reps,seed,arm)/'report'
                d = prefix/'B11N01/replicate-0'
                old = directory(archived,reps,seed,arm)/'report/B11N01/replicate-0'
                for file in ('b9-native-rank-0.csv','b9-native-bins-rank-0.csv'):
                    compare_prefix(d,old,file)
                row, = json.loads((prefix/'results.json').read_text())['results']
                metrics = {m['name']:m['value'] for m in row['metrics']}
                mode = 'feedback-growth'+('-frozen' if arm=='frozen' else '')
                case = Case('wave-number-resolved',mode,1,1,1,reps,seed)
                # Reassign every marked jump to its resonant bin independently;
                # check encoded velocities, plasma work and each owner's receipt.
                check = score_artifacts(d,case,metrics,dict(host_steps=2,host_step_s=100,
                                        density_per_m3=600),contract,deck)
                max_error = max(max_error,check['largest_bin_payment_error_j'])
                particles = native_particles(d,1)
                cuts = [populations(particles[c]) for c in range(3)]
                waves = read_waves(d/'b9-native-bins-rank-0.csv')
                for file in d.glob('*.csv'):
                    fingerprints[str(file.relative_to(native))]=digest(file)
                measured = []
                for i in range(2):
                    _,work = advance_blocks(cuts[0],cuts[i],waves[i],deck,edges,integral,cuts[i+1])
                    # Bin work also telescopes to the independent velocity decode.
                    net = check['work_history_j'][i+1]-check['work_history_j'][i]
                    require(abs(sum(work)-net)<3e-14,'endpoint work mismatch')
                    if arm=='live':
                        require(np.max(abs(work+2*(waves[i+1]-waves[i])))<3e-14,
                                'pitch counts disagree with wave owner')
                    measured.append(work)
                arms[arm] = cuts,waves,measured
            cuts,waves,live = arms['live']
            fcuts,fwaves,frozen = arms['frozen']
            require(cuts[:2]==fcuts[:2] and np.array_equal(live[0],frozen[0]),
                    'common-key arms separated before wave feedback')
            base, first = advance_blocks(cuts[0],cuts[0],waves[0],deck,edges,integral)
            _, ideal_live = advance_blocks(cuts[0],base,waves[0]-first/2,deck,edges,integral)
            _, ideal_fixed = advance_blocks(cuts[0],base,waves[0],deck,edges,integral)
            # Condition on each seed's actual joint state after batch one.
            # The same population is scattered on two different wave arrays.
            _, actual_live = advance_blocks(cuts[0],cuts[1],waves[1],deck,edges,integral)
            _, actual_fixed = advance_blocks(cuts[0],cuts[1],fwaves[1],deck,edges,integral)
            # Hold the particles at their mean state as a counterfactual:
            # this isolates the interaction of population and wave fluctuations.
            _, waves_only = advance_blocks(cuts[0],base,waves[1],deck,edges,integral)
            expected = ideal_live-ideal_fixed
            conditional = actual_live-actual_fixed
            cases.append(dict(measured=live[1]-frozen[1],mean_field=expected,
                              conditioned=conditional,waves_only=waves_only-ideal_fixed,
                              first_live=live[0],first_reference=first))
        result = {}
        for key in (*cases[0], 'measured_minus_conditioned','population_wave_interaction'):
            if key=='measured_minus_conditioned':
                values=np.array([c['measured']-c['conditioned'] for c in cases])
            elif key=='population_wave_interaction':
                values=np.array([c['conditioned']-c['waves_only'] for c in cases])
            else:
                values=np.array([c[key] for c in cases])
            total=values.sum(axis=1)
            result[key]=dict(by_bin_mean_J=values.mean(axis=0).tolist(),
                             by_bin_SE_J=(values.std(axis=0,ddof=1)/math.sqrt(len(cases))).tolist(),
                             total_by_seed_J=total.tolist(),mean_J=total.mean(),
                             SE_J=total.std(ddof=1)/math.sqrt(len(cases)))
        require(abs(result['mean_field']['mean_J']-(bdf[0]-bdf[1])) < 1e-8,
                'mean-field work disagrees with independent B11 mesh and BDF')
        results[reps]=result
    return dict(second_interval_s=[100,200],units='J',results=results,
                independent_BDF_contrast_J=bdf[0]-bdf[1],
                max_marked_magnetic_payment_error_J=max_error, native_csv_sha256=fingerprints)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('native','archived','output'):
        parser.add_argument(name,type=Path)
    args=parser.parse_args()
    result=audit(args.native,args.archived)
    with args.output.open('x') as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write('\n')
