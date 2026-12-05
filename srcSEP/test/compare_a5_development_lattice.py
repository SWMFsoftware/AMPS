#!/usr/bin/env python3
"""Independent A2/A3 rate and directed-mean-field checks on unscored A5.2 decks."""
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'validation' / 'physics'))
import a5_continuum_chronology_reference as physics


def check_generator(case, faces, bins, energies, orbit, wrong_mean, rate_limit, sink=None):
    """Differentiate the signed analytic rates and verify each stored ODE link.

    Away from C1, only the wave energy in the traversed bin appears in
    q_s=D_b(1+s*h*beta/2)/h^2. At an interface under C1, each bin instead
    contributes one half of its own D_b. In either case a single proton
    receives s*h*(2a/w_tot) joules, all from the traversed bin.
    """
    with Path(str(case)+'-links.csv').open() as source:
        links = list(csv.DictReader(source))
    h = 0.5/faces
    nbin = len(energies)
    expected = {(i, i+s, b) for i in range(1,faces) for s in (-1,1) for b in range(nbin)}
    failed = []
    largest = 0.
    for row in links:
        i, j, kbin = (int(row[k]) for k in ('source','target','power_bin'))
        key = (i,j,kbin)
        if key not in expected:
            raise ValueError(f'{case}: extra directed rate {key}')
        expected.remove(key)
        sign, z = j-i, 0.25+i*h
        # The physics oracle numbers bins by increasing pitch, the engine
        # by increasing k. The midpoint lies strictly inside the paid bin.
        dest = bins.bin_of_interval(min(z,z+sign*h),max(z,z+sign*h))
        power = nbin-1-kbin
        factor = 0.5 if wrong_mean and z==0.625 else float(power==dest)
        q = factor*bins.d(z,power)*(1+sign*h*orbit.beta(z)/2)/h**2
        actual = float(row['rate_per_J_s'])
        error = abs(actual-q)/q if q else abs(actual)
        work = sign*2*orbit.a*h/1e6  # a uses all 10^6 physical protons.
        if sink is not None:
            sink.writerow((i,j,kbin,row['payment_bin'],nbin-1-dest,actual,q,error,
                           row['proton_gain_J'],work,rate_limit))
        if (int(row['payment_bin']) != nbin-1-dest or
                not math.isclose(float(row['proton_gain_J']),work,rel_tol=rate_limit) or
                not math.isfinite(error) or error > (rate_limit if q else 0)):
            failed.append((i,j,kbin,actual,q))
        largest = max(largest,error)
    if expected:
        raise ValueError(f'{case}: {len(expected)} missing directed generator coefficients')
    return len(links),largest,failed


def verify(root):
    orbit, _, kstar = physics.a2_orbit()
    rate_limit = 128 * sys.float_info.epsilon
    largest_rate_error = maximum_history_error = 0.0
    probes = histories = links = 0
    largest_link_error = 0.
    failures = []
    with (root/'independent-rates.csv').open('w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(('fixture','faces','node','direction','W0_J','W1_J','measured_per_s',
                         'reference_per_s','relative_error','limit'))
        for name in ('dev-one','dev-two','dev-mean'):
            edge, wrong_mean = name != 'dev-one', name == 'dev-mean'
            widths = (6.4*kstar,0.6*kstar) if edge else (7*kstar,)
            bins = physics.OneBranchBins(orbit, [0.625] if edge else [], widths)
            initial = [3*orbit.a/16,orbit.a/12] if edge else [3*orbit.a/16]
            for faces in (8,256):
                h = 0.5/faces
                case = root/f'{name}-{faces}'
                count,error,bad = check_generator(case, faces, bins, initial, orbit, wrong_mean, rate_limit)
                links += count
                largest_link_error = max(largest_link_error,error)
                failures.extend((name,faces,'generator',entry) for entry in bad)
                with Path(str(case)+'-rates.csv').open() as source:
                    rows = list(csv.DictReader(source))
                initial_k = initial[::-1]
                expected_power = [initial_k]
                for b in range(len(initial_k)):
                    wb = list(initial_k)
                    wb[b] *= 2
                    expected_power.append(wb)
                if edge:
                    expected_power.append([2*w for w in initial_k])
                expected_nodes = [i for i in range(faces+1) for _ in expected_power]
                if [int(row['node']) for row in rows] != expected_nodes:
                    raise ValueError(f'{name}/{faces}: missing node or probe')
                for nrow,row in enumerate(rows):
                    node = int(row['node'])
                    z = 0.25+node*h
                    stopped = node in (0,faces)
                    at_edge = edge and z == 0.625
                    if (float(row['pitch'])!=z or bool(int(row['stopped']))!=stopped or
                            bool(int(row['at_interface']))!=at_edge):
                        raise ValueError(f'{name}/{faces}/{node}: wrong geometry')
                    power_k = [float(row['W0_J'])] + ([float(row['W1_J'])] if edge else [])
                    if not all(math.isclose(x,y,rel_tol=8*sys.float_info.epsilon)
                               for x,y in zip(power_k,expected_power[nrow%len(expected_power)])):
                        raise ValueError(f'{name}/{faces}/{node}: incorrect magnetic probe')
                    # k increases towards smaller positive pitch. In an
                    # interior cell D=W_b d_b. At an interface, each sign
                    # uses the coefficient on its destination side. C1
                    # deliberately replaces the two D's by their common
                    # arithmetic mean while preserving the payment bins.
                    wave = power_k[::-1]
                    sides = (bins.bin_of_interval(z-h,z), bins.bin_of_interval(z,z+h))
                    coeffs = [bins.d(z,b)*wave[b] for b in sides]
                    if at_edge and wrong_mean:
                        coeffs[:] = [sum(coeffs)/2]*2
                    for j,(direction,sign) in enumerate((('minus',-1),('plus',1))):
                        # The source records the actual one-bin debit. At
                        # positive pitch k decreases as zeta increases.
                        expected_bin = '' if stopped else str(len(wave)-1-sides[j])
                        if row[direction+'_bin'] != expected_bin:
                            failures.append((name,faces,node,direction+' payment bin'))
                        expected = 0 if stopped else coeffs[j]*(1+sign*h*orbit.beta(z)/2)/h**2
                        actual = float(row[direction+'_per_s'])
                        error = abs(actual-expected)/expected if expected else abs(actual)
                        second_bin = power_k[1] if edge else ''
                        writer.writerow((name, faces, node, direction, power_k[0], second_bin,
                                         actual, expected, error, rate_limit))
                        if not math.isfinite(error) or error > (rate_limit if expected else 0):
                            failures.append((name,faces,node,direction))
                        largest_rate_error = max(largest_rate_error,error)
                        probes += 1

                times=(7,91,307)
                radau = physics.mean_field_run(physics.build_lattice_mf,bins,0.25,0.75,0.5,h,
                                               initial,times,control='C1' if wrong_mean else None)
                with Path(str(case)+'-history.csv').open() as source:
                    history = list(csv.DictReader(source))
                if [int(row['time_s']) for row in history] != list(times):
                    raise ValueError(f'{name}/{faces}: wrong time cuts')
                with Path(str(case)+'-radau.csv').open('w', newline='') as target:
                    sink=csv.writer(target)
                    sink.writerow(('time_s','quantity','measured','reference','scaled_error'))
                    for row,(waves,stopped,mean,mass) in zip(history,radau):
                        quantities={'stopped':stopped,'omega_low_pitch':32*waves[0]/orbit.a}
                        if edge:
                            quantities['omega_high_pitch']=32*waves[1]/orbit.a
                        for quantity,expected in quantities.items():
                            actual=float(row[quantity])
                            error=abs(actual-expected)/max(1,abs(expected))
                            sink.writerow((row['time_s'],quantity,actual,expected,error))
                            if not math.isfinite(error) or error>1e-9:
                                failures.append((name,faces,row['time_s'],quantity))
                            maximum_history_error=max(maximum_history_error,error)
                            histories+=1
    if failures:
        raise ValueError(f'A5.2 development comparisons failed at {failures[:5]}; see all saved operands')
    print(f'A5.2 independent development comparison PASS; {probes} rates '
          f'(max relative {largest_rate_error:.4g}), {links} generator coefficients '
          f'(max relative {largest_link_error:.4g}), {histories} history coordinates '
          f'(max scaled {maximum_history_error:.4g})')


if __name__=='__main__':
    verify(Path(sys.argv[1]))
