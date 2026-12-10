"""Reference-only sizing for the proposed 12-hour B9 verification campaign.

Run with the system Python and one BLAS thread. This computes planning values,
not a certified interval, production result, or freeze. All inputs are SI.
"""
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "test"))
from b11_frozen_shadow import key_state
from b9_keyed_replay import advance_keyed


def stationary_chain():
    """Return the one-speed chain on the positive branch-frame pitch interval.

    Choose p' by fixing the resonance scale a. Intersect a/|mu| with the
    physical slab and the legacy full-width bin edges. Only positive-pitch
    nodes reachable from the four markers enter the occupancy calculation.
    Both propagation directions have the same branch-frame generator.
    """
    fixture = json.loads((HERE / "b6_legacy_fixture.json").read_text())
    slab = json.loads((HERE / "b6_legacy_slab_fixture.json").read_text())
    c = float(fixture["constants_si"]["c_m_per_s"])
    mu0 = float(fixture["constants_si"]["mu0_h_per_m"])
    field, density, volume = (float(fixture["cell"][i]) for i in
                              ("field_t", "number_density_per_m3", "volume_m3"))
    mass = float(slab["physical_proton"]["mass_kg"])
    charge = float(slab["physical_proton"]["charge_c"])
    va = field / math.sqrt(mu0 * density * mass)
    gamma_a = 1 / math.sqrt(1 - (va/c)**2)
    a = 6.2e-7  # m^-1
    p = gamma_a * charge * field / a
    energy = math.hypot(mass*c*c, p*c)
    gamma_p = energy / (mass*c*c)
    lo, hi = map(float, slab["band_per_m"])
    length = float(slab["bendover_m"])
    grid = fixture["legacy_grid"]
    dk = math.log(float(grid["max_k_per_m"])/float(grid["min_k_per_m"])) / (grid["centers"] - 1)
    edges = float(grid["min_k_per_m"]) * np.exp((np.arange(grid["centers"] + 1) - 0.5) * dk)
    nodes = np.sort(np.r_[1., a/hi, a/edges[(edges > a) & (edges < hi)]])
    width = np.diff(nodes)
    face = (nodes[:-1] + nodes[1:]) / 2
    k = a/face
    bins = np.searchsorted(edges, k) - 1

    def shape(wavenumber):
        return (1 + (length*wavenumber)**2)**(-5/6)

    def integral(lower, upper):
        return quad(shape, lower, upper, epsabs=1e-22)[0]

    normalization = integral(lo, hi)
    fractions = np.array([integral(max(lo, edges[j]), min(hi, edges[j+1])) / normalization
                          for j in bins])
    # A one-joule magnetic seed is distributed over the full slab. Each
    # endpoint has only its incident accessible half-cell in the pitch mass.
    prefactor = math.pi * (charge * field / mass) / (2 * gamma_p * density * mass * va**2)
    diffusion = prefactor * (1-face**2) * k * shape(k) / (gamma_a**2 * volume * normalization)
    clock = energy / (gamma_a * (energy + va*p*nodes))
    dual = (np.r_[0., width] + np.r_[width, 0.]) / 2
    right = diffusion / width * clock[:-1] / dual[:-1]
    left = diffusion / width * clock[1:] / dual[1:]
    return nodes, bins, fractions, gamma_a*va*p, right, left, p*c*c/energy


def count_distribution(counts, transitions):
    """Convolve the four independent marker destinations during one frozen batch."""
    empty = (0,) * len(counts)
    distribution = {empty: 1.}
    for source, multiplicity in enumerate(counts):
        for _ in range(multiplicity):
            updated = {}
            for prev, probability in distribution.items():
                for dest, factor in enumerate(transitions[source]):
                    state = list(prev)
                    state[dest] += 1
                    key = tuple(state)
                    updated[key] = updated.get(key, 0.) + probability*factor
            distribution = updated
    return distribution


def labelled_work(nodes, initial, psi, rates, live):
    """Check the planning convolution by keeping all four particle labels.

    All markers see the same immutable waves during a batch. Conditional
    on the labelled starting configuration, the probability for a labelled
    destination is the product of its four one-particle probabilities.
    Build this matrix without the count convolution. Only the local rates
    and the signed work potential are shared with the planning calculation.
    """
    configurations = np.array(list(itertools.product(range(len(nodes)), repeat=4)))
    transition = np.empty((len(configurations), len(configurations)))
    work_j = np.empty(len(configurations))
    for source, labels in enumerate(configurations):
        counts = np.bincount(labels, minlength=len(nodes))
        down, up = rates(counts, live)
        generator = np.diag(up[:-1], 1) + np.diag(down[1:], -1) - np.diag(up+down)
        single = expm(100*generator)
        transition[source] = np.prod(single[labels, configurations], axis=1)
        work_j[source] = ((counts - initial) @ psi).sum()

    start_node, = np.flatnonzero(initial)
    probability = np.all(configurations == start_node, axis=1).astype(float)
    cuts = []
    for batch in range(1, 25):
        probability = probability @ transition
        if batch in (12, 24):
            cuts.append(probability @ work_j)
    return np.array(cuts)


def calculate(model, sign, chain):
    nodes, _, fractions, slope, right, left, _ = chain
    width = np.diff(nodes)
    # Set the weight before considering any key. In joules, four markers
    # traversing a link withdraw 4*w*gamma_A*v_A*p'*dmu/2. Limit the
    # largest possible withdrawal to half of the corresponding owner's seed.
    capacity = 1 / width.sum() if model == "integrated" else min(fractions/width)
    weight = 0.5 * capacity / (2*slope)
    psi = weight * slope * np.vstack([np.zeros(len(width)), np.cumsum(np.diag(width), axis=0)])
    states = [row for row in itertools.product(range(5), repeat=len(nodes)) if sum(row) == 4]
    start_node = len(nodes)-1 if sign == "growth" else 0
    initial = np.zeros(len(nodes), dtype=int)
    initial[start_node] = 4
    start = np.zeros(len(states))
    start[states.index(tuple(initial))] = 1
    work = ((np.array(states) - initial) @ psi).sum(axis=1)

    def rates(counts, live):
        by_bin = (counts - initial) @ psi
        scale = np.ones(len(width))
        if live:
            scale = 1-by_bin.sum()/2 if model == "integrated" else 1-by_bin/(2*fractions)
        return np.r_[0., left*scale], np.r_[right*scale, 0.]

    def ideal(live):
        rows = []
        for counts in states:
            down, up = rates(counts, live)
            q = np.diag(up[:-1], 1) + np.diag(down[1:], -1) - np.diag(up+down)
            transitions = expm(100*q)
            dist = count_distribution(counts, transitions)
            rows.append([dist.get(state, 0.) for state in states])
        kernel = np.array(rows)
        if np.min(kernel) < 0 or np.max(abs(kernel.sum(axis=1)-1)) > 1e-12:
            raise ArithmeticError("invalid planning transition matrix")
        return np.array([start @ np.linalg.matrix_power(kernel, cut) @ work for cut in (12, 24)])

    def keyed(live, key):
        ids = np.arange(90010, 90014, dtype=np.uint64)
        words = key_state(key, ids)
        depths = np.zeros(4, dtype=np.longdouble)
        indices = np.full(4, start_node)
        cuts = []
        for batch in range(1, 25):
            counts = np.bincount(indices, minlength=len(nodes))
            down, up = rates(counts, live)
            advance_keyed(down, up, indices, words, depths, 100.)
            if batch in (12, 24):
                cuts.append(((np.bincount(indices, minlength=len(nodes)) - initial) @ psi).sum())
        return cuts

    frozen, live = ideal(False), ideal(True)
    for evolving, counted in ((False, frozen), (True, live)):
        # This checks the binary64 planning implementation. The qualification
        # tolerance comes from the separate interval propagation in the plan.
        np.testing.assert_allclose(labelled_work(nodes, initial, psi, rates, evolving),
                                   counted, atol=1e-14, rtol=5e-13)
    print(f"{model} {sign}, weight {weight:.9g} physical protons per marker")
    print("  ideal frozen, live, difference [mJ at 1200 and 2400 s]:",
          1000*frozen, 1000*live, 1000*(live-frozen))
    # These two key ranges are development evidence. Never issue them as
    # fresh scoring keys. The keyed replay uses ordinary reference arithmetic.
    for first in (770100001, 770200001):
        sampled = np.array([[keyed(arm, key) for arm in (False, True)]
                            for key in range(first, first+64)]).mean(axis=0)
        print(f"  development {first}, difference, frozen and live offsets from ideal [mJ]:",
              1000*(sampled[1]-sampled[0]), 1000*(sampled[0]-frozen), 1000*(sampled[1]-live))


if __name__ == "__main__":
    chain = stationary_chain()
    print("wave-frame speed [m/s], positive nodes, link bins, seed fractions:",
          chain[-1], chain[0], chain[1], chain[2])
    for model in ("integrated", "resolved"):
        for sign in ("growth", "damping"):
            calculate(model, sign, chain)
