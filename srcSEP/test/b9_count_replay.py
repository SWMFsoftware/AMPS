"""Verify compact native cut readback and replay its conditional work."""

from collections import defaultdict
import hashlib
import json
import math

import numpy as np

from b11_conditional_replay import shell_chain
from run_b11_legacy_benchmark import grid, native_particles, rank_dir, records, shape
from b9_batch_reference import transition


def mesh_identity(cohorts, case, deck):
    """Bind material frame, field and actual native nodes to the reference mesh."""
    nodes = {(p["primed_momentum"].hex(), p["pitch"].hex(), p["resonant"])
             for p in cohorts[0].values()}
    if not nodes:
        raise ValueError("native mesh has no initial readback")
    frame = [case.model, case.branch, case.orientation, deck.field.hex(), deck.alfven.hex(),
             [value.hex() for value in deck.band]]
    return hashlib.sha256(json.dumps([frame, sorted(nodes)], separators=(",", ":")).encode()).hexdigest()


def count_replay(artifacts, case, steps, step_s, deck, audit):
    """Compute native cut work without copying a production payment routine.

    A cut gives represented counts per wave-frame speed and signed pitch
    node. Between cuts the waveform is frozen. For a single arm observed
    without unused depths, the remaining hazard is memoryless, giving a
    birth–death transition from every occupied node. Neither independent
    mean work nor the instantaneous flux uses a native hazard readback.
    """
    cohorts = native_particles(artifacts, case.ranks)
    owner = case.ranks - 1
    directory = rank_dir(artifacts, owner)
    n = f"{owner}.csv"
    edges, integrals = grid(deck, 128, 32)
    fractions = integrals / integrals.sum()
    integrated = case.model == "integrated"
    frozen = case.arm.endswith("-frozen")
    spectrum = np.zeros((steps, 2, 128))
    seen = set()
    for row in records(directory/f"b9-native-bins-rank-{n}"):
        cut, bin_index = int(row["interval"]), int(row["bin"])
        if (cut, bin_index) in seen or not (0 <= cut < steps and (
                bin_index == -1 if integrated else 0 <= bin_index < 128)):
            raise ValueError("duplicate or invalid magnetic owner identity")
        seen.add((cut, bin_index))
        energy = np.array([float(row["magnetic_j_before"]), float(row["magnetic_j_after"])])
        if integrated:
            spectrum[cut] = energy[:, None] * fractions
        else:
            spectrum[cut, :, bin_index] = energy
    ledger = records(directory/f"b9-native-rank-{n}")
    counts = defaultdict(dict)
    for row in records(directory/f"b9-counts-{n}"):
        cut = int(row["cut"])
        node = float(row["primed_momentum"]), float(row["pitch"])
        count = float(row["physical_count"])
        if not math.isfinite(count) or count <= 0 or node in counts[cut]:
            raise ValueError("repeated or invalid occupied node")
        counts[cut][node] = count
    for rank in range(owner):
        if records(rank_dir(artifacts, rank)/f"b9-counts-{rank}.csv"):
            raise ValueError("nonowner emitted compact particle state")
    if sorted(counts) != list(range(steps+1)) or len(ledger) != steps:
        raise ValueError("missing or extra committed particle cuts")
    panels = defaultdict(set)
    for particle in cohorts[0].values():
        panels[particle["primed_momentum"]].add(particle["pitch"])
    expected_nodes = {(p, mu) for p, pitches in panels.items() for mu in pitches}
    if any(set(values).difference(expected_nodes) for values in counts.values()):
        raise ValueError("compact readback contains an unknown pitch node")
    for cut in (0, steps):
        tally = defaultdict(list)
        for particle in cohorts[cut].values():
            if particle["resonant"]:
                tally[particle["primed_momentum"], particle["pitch"]].append(particle["weight"])
        if set(tally) != counts[cut].keys() or any(
                not math.isclose(math.fsum(values), counts[cut][node], rel_tol=3e-14)
                for node, values in tally.items()):
            raise ArithmeticError("individually decoded particles disagree with the compact cut")

    result = {}
    raw = mean = 0.
    for i, interval in enumerate(ledger):
        actual = np.zeros(128)
        expected = np.zeros(128)
        flux_power = np.zeros(128)
        for momentum, nodes in panels.items():
            pitch = sorted(nodes)
            a, b = (np.array([counts[cut].get((momentum, mu), 0.) for mu in pitch])
                    for cut in (i, i+1))
            chain, psi, physical_links = shell_chain(deck, edges, integrals, momentum,
                                                    pitch, spectrum[i, 0], shape)
            # Split at zero-rate links as well as geometric gap walls.
            component = np.r_[0, np.cumsum(~physical_links | (chain.right[:-1] == 0))]
            if not np.allclose(np.bincount(component, a), np.bincount(component, b), rtol=3e-14, atol=0):
                raise ArithmeticError("particle count moved across a reflecting wall")
            actual += (b-a) @ psi
            expected += (a @ transition(chain, step_s)-a) @ psi
            current = a[:-1]*chain.right[:-1] - a[1:]*chain.left[1:]
            flux_power += current @ np.diff(psi, axis=0)
        work = float(interval["particle_change_total_j"])
        holding = float(interval["holding_total_j"])
        # Telescope the particle velocity work and its bin attribution
        # independently of the wave-owner publication and batch ledger.
        if (not math.isfinite(work) or not math.isfinite(holding) or
                abs(work-actual.sum()) > 3e-14 or abs(holding-(work if frozen else 0.)) > 3e-14):
            raise ArithmeticError("compact cut disagrees with the signed work or holding account")
        if not frozen:
            change = spectrum[i, 1]-spectrum[i, 0]
            difference = abs(actual.sum()+2*change.sum()) if integrated else np.max(abs(actual+2*change))
            if difference > 3e-14:
                raise ArithmeticError("compact cut disagrees with the magnetic payment")
        raw += work
        mean += float(expected.sum())
        result[str(i+1)] = dict(work_j=raw, innovation_j=raw-mean,
                                matched_on_mesh_power_by_bin_j_per_s=flux_power.tolist())
    if abs(raw-audit["work_j"]) > 3e-14:
        raise ArithmeticError("host ledger disagrees with independently decoded final kinetic work")
    return result, mesh_identity(cohorts, case, deck)
