"""Compare the stationary common lattice's one-wave limit with independent B11 pitch transport.

Measure magnetic work (J) at 100 plasma seconds for the signed 250 SEP/m³
shell with 1 magnetic J in the forward wave. The common-lattice transport
and B11 reference use different momentum coordinates, pitch cells and
integrators. This test has no observed particles or native PIC ownership.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from score_solar_orbiter_common_grid import (advance, controlled_deck, export_graph,
                                             generator_operands, initial_population)
from b11_legacy_benchmark_reference import grid, read_contract, solve


def run(binary, packet_file, output):
    output.mkdir(parents=True, exist_ok=False)
    packet = packet_file.read_text()
    deck = controlled_deck()
    fixture, background = read_contract()
    # B11 evolves one wave-frame shell at fixed p' with its own independent
    # pitch fluxes and BDF integration. Take half the negative plasma-work
    # readback because magnetic energy is half the total wave energy.
    reference = []
    for pitch_width in (.005, .0025):
        result = solve(background, fixture, resolved=True, frozen=True, epsilon=.2,
                       duration=100., density=250., pitch_width=pitch_width, speed_nodes=24, method='BDF')
        reference.append(-result['work_j'][-1]/2)
    uncertainty = abs(reference[1]-reference[0])/abs(reference[1])
    if uncertainty >= .005:
        raise ArithmeticError('independent B11 work misses the reference-error share')
    _, fractions = grid(background, 128, 48)
    waves = np.r_[fractions/fractions.sum(), np.zeros(128)]
    levels = []
    for cells in (256, 512):
        head, states, links = export_graph(binary, packet, cells, output)
        pop, kinetic, momentum, measure = initial_population(deck, head, states)
        operands = generator_operands(deck, head, states, links, kinetic, momentum)
        # Exact signed source normalization lives in the B6 per-bin integrals
        # already checked against the independent B11 solution. Keep every
        # backward bin exactly empty; any nonzero magnetic reward there fails.
        scale = 250.*float(deck['cell']['volume_m3'])
        final, payments = advance(pop, measure, waves, operands, scale,
                                  100., head['unit_energy_exit_ceiling_per_s'])
        magnetic = float(np.sum(payments[:128]))
        particle_work = scale * float((final-pop) @ kinetic)
        relative = abs(magnetic-reference[1])/abs(reference[1])
        if np.any(payments[128:] != 0.) or abs(particle_work+2*magnetic)>1.e-10:
            raise ArithmeticError('one-branch invariant or energy ledger')
        levels.append(dict(cells=cells, magnetic_J=magnetic, particle_J=particle_work,
                           relative_difference=relative, count=float(np.sum(pop))))
    # Apply the original 2% finite-time work allowance, reserving 0.5%
    # for independent reference error. Preserve all levels even on failure.
    passed = levels[-1]['relative_difference']+.005 <= .02
    report = dict(scope='stationary common-grid frozen single populated forward branch',
                  probe_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                  packet_sha256=hashlib.sha256(packet.encode()).hexdigest(),
                  passed=passed, reference_J=reference,
                  reference_sensitivity=uncertainty, levels=levels, fraction_limit=.02,
                  reference_allocation=.005)
    (output/'one-branch.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    if not passed:
        raise ArithmeticError('single-branch physical work exceeds reserved allowance')
    print('PASS SO common energy one-branch reduction')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe', type=Path)
    parser.add_argument('packet', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    run(args.probe.resolve(strict=True), args.packet, args.output)
