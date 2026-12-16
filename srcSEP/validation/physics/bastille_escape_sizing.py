"""Local free-escape sizing for the Bastille Day proposal, without event fitting.

Read the C++ sizing CSV, take its actual shock slope and confinement scale,
and compare number spectra at the SAME imposed age edge p_age = p_esc.
This isolates spectral shape. A full event also needs the front history.
The quadrature uses kinetic energies in MeV and momenta in MeV/c throughout.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, simpson
from scipy.optimize import brentq

REST = 1.67262192369e-27 * 299792458.0**2 / 1.602176634e-13  # m_p c^2, MeV
SEED = 0.1
PIVOT = 0.4834


def pc(energy):
    return np.sqrt(energy * (energy + 2 * REST))


def pv(energy):
    return energy * (energy + 2 * REST) / (energy + REST)


def log_escape(x):
    # log(1 / (exp(X) - 1)) remains finite when none of the very small
    # escaping fraction can be represented directly in double precision.
    return -x - np.log(-np.expm1(-x))


def cumulative(values, spacing):
    """Integrate a quadratic on each pair of equal log-momentum intervals."""
    left, middle, right = values[:-1:2], values[1::2], values[2::2]
    result = np.zeros_like(values)
    result[2::2] = np.cumsum((left + 4 * middle + right) * (spacing / 3))
    result[1::2] = result[:-1:2] + (5 * left + 8 * middle - right) * (spacing / 12)
    return result


def kinetic_quadrature(q, edge):
    """Independently integrate 4*pi*p^2 f0 u1 G dp by kinetic energy.

    Use the relativistic dp/dT and the shock slope itself, without the
    cumulative log-p grid, flux evolution or a histogram of sampled births.
    Normalize to one injected proton at p0 using the shock jump condition.
    """
    def momentum(t):
        return math.sqrt(t * (t + 2 * REST))  # pc in MeV

    def factor(t):
        x = (momentum(edge) / momentum(t))**2 * (t + REST) / (edge + REST)
        return math.exp(-x) / -math.expm1(-x)

    def integrand(t):
        # d ln p/dT = (T + mc^2)/(pc)^2 = 1/(p v).
        integral = quad(lambda s: factor(s) * (s + REST) / momentum(s)**2,
                        SEED, t, epsabs=1e-13, epsrel=1e-11)[0]
        shape = (momentum(t) / momentum(SEED))**(-q) * math.exp(-q * integral)
        return q * momentum(t) * (t + REST) * shape * factor(t) / momentum(SEED)**3

    def count(t):
        return quad(integrand, SEED, t, epsabs=1e-13, epsrel=1e-11)[0]

    total = count(edge)
    return dict(upstream_fraction=total,
                median_MeV=brentq(lambda t: count(t) - 0.5 * total, SEED, edge),
                fraction_above_10=1 - count(min(10., edge)) / total)


def spectrum(q, edge, intervals):
    """Return steady fluxes per injected seed on the restricted interval.

    y=ln(p/p0). In units of the seed throughput, F is the flux across y.
    Particle conservation gives F'=-(q-3+q G) F, F(0)=1, G=1/expm1(X).
    q G F escapes upstream, (q-3) F advects downstream per dy. F at
    the age edge is throughput through that edge in this steady slice,
    not a contribution to the upstream flux or an instantaneous stock.
    """
    if intervals < 2 or intervals % 2 or not (q > 3 and edge > SEED and np.isfinite(q + edge)):
        raise ValueError("need a finite compression slope and nonempty energy band")
    top = np.log(pc(edge) / pc(SEED))
    y = np.linspace(0, top, intervals + 1)
    p = pc(SEED) * np.exp(y)
    energy = p * p / (np.hypot(p, REST) + REST)
    x = pv(edge) / pv(energy)
    g = np.exp(log_escape(x))
    log_f = -(q - 3) * y - q * cumulative(g, top / intervals)
    flux = np.exp(log_f)
    escape = np.exp(np.log(q) + log_f + log_escape(x))
    downstream = (q - 3) * flux
    old = (q - 3) * np.exp(-(q - 3) * y - (p / pc(edge))**2)

    def describe(weight):
        # Quantiles are conditional on release. Preserve each integral as
        # well, so normalizing a plot never hides a loss of yield.
        integral = cumulative(weight, top / intervals)
        total = float(integral[-1])
        if not total > 0:
            raise ValueError("use a scaled quadrature for this underflowed law")
        cdf = integral / total
        midpoint = np.interp(0.5, cdf, y)
        half_pc = pc(SEED) * np.exp(midpoint)
        return dict(upstream_fraction=total,
                    median_MeV=float(half_pc**2 / (np.hypot(REST, half_pc) + REST)),
                    fraction_above_10=float(1 - np.interp(np.log(pc(10.) / pc(SEED)), y, cdf)),
                    upstream_MeV_per_seed=float(simpson(energy * weight, x=y)))

    number_residual = simpson(escape + downstream, x=y) + flux[-1] - 1
    # Integrating T dF by parts uses dT/dy=pv. This checks both number
    # and energy units and exposes the omitted downstream and edge terms.
    energy_residual = (simpson((escape + downstream) * energy - pv(energy) * flux, x=y)
                       + edge * flux[-1] - SEED)
    summary = dict(q=q, edge_MeV=edge, old=describe(old), free=describe(escape),
                   log10_escape_factor={str(t): float(log_escape(pv(edge)/pv(t))/np.log(10))
                                        for t in (SEED, PIVOT, 1., 10.)},
                   downstream_fraction=float(simpson(downstream, x=y)),
                   downstream_MeV_per_seed=float(simpson(energy * downstream, x=y)),
                   upper_edge_flux_fraction=float(flux[-1]),
                   number_residual=float(number_residual),
                   energy_residual_MeV_per_seed=float(energy_residual))
    return summary, (energy, old / summary['old']['upstream_fraction'],
                     escape / summary['free']['upstream_fraction'])


def plot_examples(path, examples):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 4.2))
    for ax, (label, arrays) in zip(axes, examples):
        energy, old, escape = arrays
        ax.semilogx(energy, old, lw=2, color='#59738b', label='Earlier prescription')
        ax.semilogx(energy, escape, lw=2, color='#ad4b14', label='Free escape')
        ax.set_title(label)
        ax.set_xlabel('Proton kinetic energy (MeV)')
        ax.set_ylim(bottom=0)
        ax.grid(alpha=.24)
    axes[0].set_ylabel('Released number per ln p, normalized')
    fig.legend(*axes[0].get_legend_handles_labels(), loc='upper center', ncol=2, frameon=False)
    fig.subplots_adjust(left=.07, right=.98, top=.79, bottom=.25, wspace=.22)
    fig.text(.07, .055, 'Same shock slope and upper momentum in each pair. Each curve integrates to one over ln p. '
             'The 1 GeV case is illustrative. No data fit.', fontsize=9)
    fig.savefig(path, dpi=155)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sizing_csv', type=Path)
    parser.add_argument('--plot', type=Path)
    args = parser.parse_args()
    with args.sizing_csv.open() as stream:
        rows = [{key: float(value) for key, value in row.items()} for row in csv.DictReader(stream)]
    cases, examples = {}, []
    for length, multiplier, name in [(1e8, 1, 'nominal'), (1e8, 3, 'xi3'), (5e7, 1, 'half'),
                                    (0.01 * 149597870700., 1, 'wide'), (None, 1, 'illustrative')]:
        selected = [row for row in rows if row['normal_speed_km_s'] == 1150
                    and row['proton_K'] == 2e5 and row['eta_B'] == multiplier
                    and row['escape_distance_m'] == (length or 1e8)]
        if len(selected) != 1:
            raise ValueError('ambiguous or missing local shock case')
        q = selected[0]['q']
        edge = selected[0]['escape_energy_MeV'] if length else 1000.
        coarse, _ = spectrum(q, edge, 16384)
        case, arrays = spectrum(q, edge, 32768)
        case['free_kinetic_quadrature'] = kinetic_quadrature(q, edge)
        case['max_median_shift_MeV'] = max(abs(case[key]['median_MeV'] - coarse[key]['median_MeV'])
                                            for key in ('old', 'free'))
        cases[name] = case
        if name in ('nominal', 'wide', 'illustrative'):
            examples.append((f'Escape scale {edge:.3g} MeV' if length else 'Escape scale 1 GeV', arrays))
    if args.plot:
        plot_examples(args.plot, examples)
    print(json.dumps(dict(sizing_csv_sha256=hashlib.sha256(args.sizing_csv.read_bytes()).hexdigest(),
                          scope='Steady slices only. Upper support set at X=1.', cases=cases),
                     indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
