"""Independent small-deck B9 endpoint oracle under exponential clocks."""

from collections import defaultdict
import math

import numpy as np


def occupancy_count(classes):
    """Maximum number of distinct labelled class occupancies."""
    return math.prod(math.comb(sum(counts)+len(counts)-1, len(counts)-1) for counts in classes)


def advance_occupancies(initial, seed, intervals, generators, max_states):
    """Propagate the finite-marker occupancy distribution for a small deck.

    Each class specifies its initial integer node counts. The builder returns
    the independent row transition matrix exp(h Q_c(E)) and node potential
    Ψ_c in represented total particle joules per marker per magnetic bin.
    Ψ is fixed in time. For nearest-neighbour marks, link payments telescope
    and E = E_seed − Σ_c (n_c − n_c,0) Ψ_c / 2 at every committed cut.
    The terminal count of a class is a convolution of categorical draws
    from the initially occupied rows. Feasibility is checked after reduction
    across all classes. Refusal is absorbing for the full-window probability.
    This oracle assumes independent memoryless optical depths. It does not
    represent the finite native key space or floating-point clock guards.
    """
    initial = tuple(tuple(row) for row in initial)
    seed = np.asarray(seed, dtype=float)
    if (not initial or any(not row or any(type(n) is not int or n < 0 for n in row)
                           for row in initial) or len(initial) != len(generators)
            or seed.ndim != 1 or not len(seed) or not np.isfinite(seed).all() or np.any(seed < 0)
            or occupancy_count(initial) > max_states):
        raise ValueError("invalid or oversized small B9 occupancy deck")
    potentials = []
    for counts, generator in zip(initial, generators):
        _, potential = generator(seed, 0.)
        potential = np.asarray(potential, dtype=float)
        if potential.shape != (len(counts), len(seed)) or not np.isfinite(potential).all():
            raise ValueError("invalid small-deck bin-pitch potentials")
        potentials.append(potential)

    def energy(state):
        return seed - sum((np.asarray(row)-start) @ psi
                          for row, start, psi in zip(state, initial, potentials))/2

    distribution = {initial: 1.}
    refused = 0.
    history = []
    for duration in intervals:
        if not math.isfinite(duration) or duration <= 0:
            raise ValueError("invalid small-deck host interval")
        next_distribution = defaultdict(float)
        for source, mass in distribution.items():
            energy_at_start = energy(source)
            targets = {(): mass}
            for counts, generator, psi in zip(source, generators, potentials):
                matrix, current_potential = generator(energy_at_start, duration)
                matrix = np.asarray(matrix, dtype=float)
                if (not np.array_equal(psi, current_potential) or matrix.shape != (len(counts), len(counts))
                        or not np.isfinite(matrix).all() or np.any(matrix < 0)
                        or not np.allclose(matrix.sum(axis=1), 1, rtol=0, atol=1e-13)):
                    raise ValueError("invalid transition matrix or changing link payment map")
                class_targets = class_endpoints(counts, matrix)
                targets = {prefix+(end,): p*q for prefix, p in targets.items()
                           for end, q in class_targets.items()}
            for target, probability in targets.items():
                if np.any(energy(target) < 0):
                    refused += probability
                else:
                    next_distribution[target] += probability
        distribution = dict(next_distribution)
        if not math.isclose(math.fsum(distribution.values())+refused, 1, rel_tol=0, abs_tol=1e-11):
            raise ArithmeticError("small-deck reference lost probability")
        history.append(dict(probability=distribution, refused=refused,
                            surviving_work_j=math.fsum(p*2*(seed-energy(state)).sum()
                                                      for state, p in distribution.items())))
    return history


def class_endpoints(counts, matrix):
    """Convolve endpoint probabilities without enumerating marker permutations."""
    probabilities = {(0,)*len(counts): 1.}
    for source, count in enumerate(counts):
        for _ in range(count):
            updated = defaultdict(float)
            for state, probability in probabilities.items():
                for destination in np.flatnonzero(matrix[source]):
                    occupancy = list(state)
                    occupancy[destination] += 1
                    updated[tuple(occupancy)] += probability*matrix[source, destination]
            probabilities = updated
    return probabilities


def bounded_transition(left, right, seconds, method):
    """One four-node row kernel and its absolute maximum row-sum error.

    Uniformization uses a stochastic matrix B=I+Q/r with r twice the
    largest exit rate, so its diagonal is >=1/2. Its truncation error is a
    Poisson upper tail. The independent Taylor route sums (hQ)^k/k! and
    bounds the absolute tail by the scalar series at ||hQ||_infinity.
    The argument is restricted to the reviewed small-hazard deck.

    At most 4 products and 3 additions enter each dot product. With
    binary64 unit roundoff u, their absolute error is bounded by gamma_8
    times the dot product of absolute operands. Across 32 products and
    additions use gamma_512, including rounding the diagonal, weights and
    sums. exp(||hQ||) bounds the sum of the absolute series in both routes.
    The 4 factor converts a componentwise absolute bound to a row bound.
    """
    left,right = np.asarray(left),np.asarray(right)
    if np.any(left<0) or np.any(right<0) or left[0]!=0 or right[-1]!=0:
        raise ValueError("invalid four-node birth-death chain")
    q=np.diag(right[:-1],1)+np.diag(left[1:],-1)-np.diag(left+right)
    z=2*seconds*max(left+right)
    if not 0<z<1 or len(q)!=4:
        raise ValueError("generator outside the reduced enclosure domain")
    I=np.eye(4)
    limit=32
    if method=="uniformization":
        r=2*max(left+right)
        b=I+q/r
        power=I
        weight=math.exp(-z)
        kernel=weight*I
        for k in range(1,limit+1):
            power=power@b
            weight*=z/k
            kernel+=weight*power
    elif method=="taylor":
        power=I
        kernel=I.copy()
        for k in range(1,limit+1):
            power=power@(seconds*q/k)
            kernel+=power
    else:
        raise ValueError("unknown reduced propagator")
    # z<1 implies tail after term 32 <= 2/33!. Bound exp(z) by 3;
    # charge binary64 roundoff for each operand even on the Poisson route.
    eps=np.finfo(float).eps
    radius=4*3*(512*eps)/(1-512*eps)+2/math.factorial(33)
    if (not np.isfinite(kernel).all() or kernel.min()<0 or
            max(abs(kernel.sum(axis=1)-1))>radius):
        raise ArithmeticError("invalid enclosed transition")
    return kernel,radius
