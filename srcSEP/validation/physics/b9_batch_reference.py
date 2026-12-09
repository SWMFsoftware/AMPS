"""Independent B9 batch-end work and integrated effective-time references.

The caller supplies the independently reconstructed birth–death chain on
each speed panel. Work is represented plasma-frame kinetic energy in J.
The wave owner stores magnetic energy, half of the total wave energy.
"""

from dataclasses import dataclass
import math

import numpy as np


@dataclass(frozen=True)
class Panel:
    ids: np.ndarray
    state: np.ndarray
    weight: np.ndarray
    generator: object
    pitch: np.ndarray = None


def transition(chain, seconds):
    """Return exp(h Q) on reflecting blocks, including isolated nodes."""
    if not math.isfinite(seconds) or seconds < 0:
        raise ValueError("invalid host exposure in seconds")
    probability = np.eye(len(chain.rate))
    if not seconds:
        return probability
    for block, root, eigenvalues, modes in chain.blocks:
        symmetric = (modes * np.exp(seconds * eigenvalues)) @ modes.T
        probability[block, block] = symmetric * root[None, :] / root[:, None]
    # A finite-precision endpoint draw needs nonnegative normalized rows.
    # Fail before sampling if roundoff lies outside the replay allowance.
    error = 2e-13
    if probability.min() < -error or np.max(abs(probability.sum(axis=1) - 1)) > error:
        raise ArithmeticError("invalid independent transition matrix")
    probability = np.maximum(probability, 0.)
    return probability / probability.sum(axis=1)[:, None]


def draw_terminal(probability, state, uniforms):
    """Invert rows in O(markers) memory without materializing marker × node."""
    cdf = np.minimum(1., np.cumsum(probability, axis=1))
    # Assign roundoff at the top of each CDF to its last accessible node.
    # Filling the final column alone can introduce an artificial wall jump.
    last = cdf.shape[1] - 1 - np.argmax(probability[:, ::-1] > 0, axis=1)
    cdf[np.arange(cdf.shape[1])[None, :] >= last[:, None]] = 1.
    lower = np.zeros(len(state), dtype=int)
    upper = last[state].copy()
    while np.any(lower < upper):
        mid = (lower + upper) // 2
        right = uniforms >= cdf[state, mid]
        lower = np.where(right, mid + 1, lower)
        upper = np.where(right, upper, mid)
    return lower


def advance(panels, seed_j, intervals_s, key=None, *, frozen=False):
    """Evolve independently sampled markers or deterministic mean occupancies.

    With a key, draw endpoints using one uniform per marker per batch.
    Using the same key in live and frozen arms pairs those uniforms. No
    event-time or streaming quantities can be recovered from endpoints.
    The work primitive telescopes through any sequence of links in a
    batch, including repeated crossings of a bin edge.
    """
    waves = np.asarray(seed_j, dtype=float).copy()
    if waves.ndim != 1 or not waves.size or not np.isfinite(waves).all() or np.any(waves < 0):
        raise ValueError("invalid magnetic seed")
    rng = np.random.default_rng(key) if key is not None else None
    current = [panel.state.copy() for panel in panels]
    weights = None
    kernels = None
    history = []
    for ordinal, seconds in enumerate(intervals_s, 1):
        if kernels is None or not frozen or seconds != previous_seconds:
            kernels = []
            for panel in panels:
                chain, potential = panel.generator(waves)
                kernels.append((transition(chain, seconds), potential, chain))
        previous_seconds = seconds
        if weights is None:
            weights = [np.bincount(panel.state, panel.weight, minlength=len(potential))
                       for panel, (_, potential, _) in zip(panels, kernels)]
        raw = np.zeros_like(waves)
        conditional = np.zeros_like(waves)
        power = np.zeros_like(waves)
        staged = []
        for i, (panel, (probability, potential, chain)) in enumerate(zip(panels, kernels)):
            # The weak-form energy moment is the first moment of the
            # signed adjacent count flux in the entry distribution.
            # Unlike (E_end-E_start)/h, it has units of instantaneous J/s.
            current_flux = weights[i][:-1]*chain.right[:-1] - weights[i][1:]*chain.left[1:]
            power += current_flux @ np.diff(potential, axis=0)
            expected = weights[i] @ probability
            conditional += (expected - weights[i]) @ potential
            moved = expected
            if rng is not None:
                end = draw_terminal(probability, current[i], rng.random(len(current[i])))
                if np.any(probability[current[i], end] <= 0):
                    raise ArithmeticError("independent draw left its reversible block")
                moved = np.bincount(end, panel.weight, minlength=len(potential))
                staged.append(end)
            raw += (moved - weights[i]) @ potential
            weights[i] = moved
        proposed = waves if frozen else waves - raw / 2
        if not np.isfinite(proposed).all():
            raise ArithmeticError("nonfinite reference wave proposal")
        if np.any(proposed < 0):
            j = int(proposed.argmin())
            return dict(history=history, refusal=dict(cut=ordinal, bin=j,
                        before_j=float(waves[j]), proposed_j=float(proposed[j]),
                        attempted_work_by_bin_j=raw.tolist()))
        waves = proposed
        current = staged
        history.append(dict(cut=ordinal, work_j=float(raw.sum()),
                            conditional_work_j=float(conditional.sum()),
                            work_by_bin_j=raw.tolist(), wave_j=waves.tolist(),
                            entry_power_by_bin_j_per_s=power.tolist()))
    return dict(history=history, refusal=None)


def effective_times(panels, intervals_s, seed_j):
    """Advance the deterministic integrated effective clock s in seconds."""
    if not math.isfinite(seed_j) or seed_j <= 0:
        raise ValueError("integrated seed must be positive")
    seconds = 0.
    result = []
    for step in intervals_s:
        mean = integrated_mean(panels, seconds)
        owner = seed_j - mean / 2
        if not math.isfinite(step) or step <= 0 or owner <= 0:
            raise ValueError("invalid or depleted integrated mean-field batch")
        seconds += step * owner / seed_j
        result.append(seconds)
    return result


def integrated_mean(panels, seconds):
    """Expected energy increment of the seed chain with fixed initial weights."""
    return math.fsum(chain.weighted_change(panel.state, np.zeros(len(panel.state)),
                                          seconds, work, panel.weight)[0]
                     for panel, chain, work in panels)


def split_harmonic_history(panels, seed_j, intervals_s, *, frozen=False):
    """Evolve each resonant pitch hemisphere with its own magnetic owner.

    Each harmonic has half the initial branch energy. Supplying twice
    that energy to the equal-harmonic rate reconstruction returns the
    corresponding single-helicity link law. The physical debit is paid
    only to the actual harmonic's half-state.
    """
    histories = []
    seed = np.asarray(seed_j)
    intervals_s = tuple(intervals_s)
    if not intervals_s:
        raise ValueError("split harmonic comparison needs a nonempty window")
    for sign in (-1, 1):
        local = []
        for panel in panels:
            if panel.pitch is None:
                raise ValueError("split harmonics need the branch-frame pitch nodes")
            selected = sign*panel.pitch[panel.state] > 0
            if np.any(selected):
                def single_harmonic(wave, generator=panel.generator):
                    return generator(2*wave)

                local.append(Panel(panel.ids[selected], panel.state[selected], panel.weight[selected],
                                   single_harmonic, panel.pitch))
        histories.append(advance(local, seed/2, intervals_s, frozen=frozen))
    if any(history["refusal"] is not None for history in histories):
        return dict(histories=histories, max_mixture_imbalance=None)
    components = [np.array([row["wave_j"] for row in arm["history"]])[:, seed > 0]
                  for arm in histories]
    imbalance = np.divide(abs(components[0]-components[1]), components[0]+components[1],
                          out=np.zeros_like(components[0]), where=components[0]+components[1]>0)
    return dict(histories=histories, max_mixture_imbalance=float(imbalance.max(initial=0.)))
