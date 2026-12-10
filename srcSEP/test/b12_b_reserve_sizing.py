#!/usr/bin/env python3
"""Size the conservative all-reachable-state B12 legacy wave reserve."""

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path

import numpy as np

from b11_conditional_replay import maximum_withdrawal_j, shell_chain
from b12_paired_contract import digest, fixture
from run_b11_legacy_benchmark import grid, read_contract, records, shape


def size(initial_path):
    shell, deck = read_contract()
    schedule = fixture()["native_experiment"]["shell"]
    seed_j = shell["initial_magnetic_j"]
    edges, integrals = grid(deck, 128, 32)
    seed = seed_j*integrals/integrals.sum()
    counts = defaultdict(lambda: defaultdict(list))
    for row in records(initial_path):
        if row["cut"] == "0":
            counts[float(row["primed_momentum"])][float(row["pitch"])].append(float(row["weight"]))
    representatives = schedule["representatives_per_b_node"]
    if (len(counts) != 16 or any(len(weights) != representatives for p in counts.values()
                                 for weights in p.values())):
        raise ValueError("the B12 reserve sizing needs the 16-panel 60-representative cohort")
    represented_count = math.fsum(math.fsum(weights) for p in counts.values() for weights in p.values())
    if not math.isclose(represented_count/deck.volume, schedule["density_per_m3"], rel_tol=1e-6):
        raise ValueError("the B12 reserve sizing needs the 250 m^-3 cohort")
    initial_epsilon = shell["anisotropy"]
    signed = {}
    for epsilon in (-initial_epsilon, initial_epsilon):
        integrated, resolved = 0., np.zeros(len(seed))
        for momentum, panel in counts.items():
            pitch = np.array(sorted(panel))
            weights = np.array([math.fsum(panel[mu]) for mu in pitch])
            # The native input is the growth shell. Reverse its linear
            # angular term, retaining the same particles, clock and volume.
            weights *= (1+epsilon*pitch)/(1+initial_epsilon*pitch)
            _, psi, links = shell_chain(deck, edges, integrals, momentum, pitch, seed, shape)
            indices = np.arange(len(pitch))
            # For fixed p′, signed ledger work telescopes in each bin's
            # link potential. Maximize withdrawal over every particle's
            # connected component, independently of the host clock.
            # The integrated owner maximizes the sum of potentials.
            integrated += float(maximum_withdrawal_j(indices, weights, psi.sum(axis=1)[:, None], links)[0])
            resolved += maximum_withdrawal_j(indices, weights, psi, links)
        ratio = np.divide(resolved, seed, where=seed > 0, out=np.zeros_like(seed))
        worst = int(np.argmax(ratio))
        signed[str(epsilon)] = {"integrated_max_withdrawal_j": integrated, "integrated_seed_j": seed_j,
                                "resolved_worst_bin": worst, "resolved_worst_bin_seed_j": float(seed[worst]),
                                "resolved_worst_bin_withdrawal_j": float(resolved[worst]),
                                "resolved_worst_withdrawal_to_seed": float(ratio[worst]),
                                "resolved_bins_lacking_reserve": np.flatnonzero(ratio > 1).tolist()}
    return {"scope": "unscored all-reachable-state bounding exercise",
            "particles_sha256": digest(initial_path), "generator_sha256": digest(Path(__file__)),
            "schedule": schedule, "signed_results": signed}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("frozen_growth_particles_csv", type=Path)
    args = parser.parse_args()
    print(json.dumps(size(args.frozen_growth_particles_csv), indent=2, allow_nan=False))
