#!/usr/bin/env python3
"""Freeze independently constructed A4 reference evidence.

The ordinary deck contains labelled state probabilities for the G1 lattice
and G2/G3 event trees (FWE18 and FWE19). The generator is built from formulas
in a4_shared_waves_reference.py and has no linkage to a collision kernel.
Frozen arrays retain precision beyond that used in each finite sample test.
"""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import expm_multiply

import a4_shared_waves_reference as model


def uniformize(generator, initial, time_s, *, dense=False):
    """Evolve p'(t) = Q^T p(t), p(0) = initial, using long-double Poisson sums.

    A row generator has off-diagonal rates [s^-1]. For lambda at least the
    maximum exit rate, P = I + Q^T/lambda is column stochastic. The exact
    semigroup is sum_n Pois(n;lambda*t) P^n. Split long intervals into equal
    pieces so the initial Poisson weight never underflows. Stop each series
    only after the remaining tail, bounded by its geometric majorant, is
    less than the long-double rounding scale.
    """
    rate = np.longdouble(-generator.diagonal().min())
    transposed = generator.T.astype(np.longdouble)
    transport = (eye(generator.shape[0], dtype=np.longdouble, format="csr") +
                 transposed / rate)
    if dense:
        transport = transport.toarray()
    chunks = max(1, math.ceil(rate * time_s / 32))
    exposure = rate * np.longdouble(time_s) / chunks
    tolerance = np.finfo(np.longdouble).eps / chunks
    probability = np.asarray(initial, dtype=np.longdouble)
    for _ in range(chunks):
        weight = np.exp(-exposure)
        power = probability
        probability = weight * power
        order = 0
        while True:
            order += 1
            power = transport @ power
            weight *= exposure / order
            probability += weight * power
            ratio = exposure / (order + 1)
            if ratio < 1 and weight * ratio / (1 - ratio) <= tolerance:
                break
    return probability


def probability_law(generator, initial, time_s, *, dense_witness=False):
    """Reject a freeze when independent matrix exponential actions disagree."""
    law = uniformize(generator, initial, time_s)
    directed = expm_multiply(generator.T * time_s, initial)
    if np.max(np.abs(law - directed)) > 2e-12:
        raise ValueError("sparse exponential and long-double uniformization disagree")
    if dense_witness:
        dense = uniformize(generator, initial, time_s, dense=True)
        if np.max(np.abs(law - dense)) > 2e-17:
            raise ValueError("dense and sparse uniformization disagree")
    if abs(law.sum() - 1) > 2e-12 or np.any(law < 0):
        raise ValueError("reference probability law lost normalization or positivity")
    return law


def g1_deck(particles):
    """G1 exact labelled-node law and checkpoint times [plasma-frame s]."""
    quantum, kp, km = model.g1_setup()
    if particles == 2:
        states, generator = model.g1_generator(quantum, kp, km)
    else:
        states, generator = model.g1_three_particle_generator(quantum, kp, km)
    initial_hazard = quantum * (4 * particles) * particles * (kp[8] + km[8])
    times = [elapsed / initial_hazard for elapsed in (20, 80)]
    initial = np.zeros(len(states))
    initial[0] = 1
    laws = [probability_law(generator, initial, t, dense_witness=(particles == 2))
            for t in times]
    return times, [(state + (0,) * (3 - len(state)), 12 * particles - sum(state), prob)
                   for state, prob in zip(states, zip(*laws))]


def tree_deck(particles, depth):
    """G2 or G3 exact finite-depth law with an absorbing overflow bucket.

    A path stores particle and D6 mark in three bits per event. Depth is
    recorded separately because particle zero's first mark has ordinal zero.
    State probabilities include its physical momenta separately so that the
    test can pool physically identical paths using the prescribed classes.
    """
    nodes, generator, initial = model.build_tree(particles, depth, model.mp.mpf(1) / 32)
    time_s = 2 / nodes[0]["exit"]
    law = probability_law(generator, initial, time_s)
    paths = [0] * len(nodes)
    rows = []
    for i, node in enumerate(nodes):
        parallel = tuple(float(part.ppar) for part in node["parts"])
        rows.append((paths[i], node["depth"], parallel + (0.,) * (2 - len(parallel)), law[i]))
        for child in node["kids"]:
            particle, branch, direction = nodes[child]["event"]
            mark = 2 * (branch < 0) + (direction > 0)
            paths[child] = (paths[i] << 3) | (4 * particle + mark)
    return time_s, law[-1], rows


def inline_value(value):
    """Serialize a scalar at round-trip precision for the C++ binary64 type."""
    return format(float(value), ".17e")


def deterministic_fixtures():
    """Independent F-gap and committing F-edge trajectories (sections 5.3/5.5).

    Geometry is computed on the exact Lorentz chart. Binary64 production
    orbit reconstruction and canonical-edge storage can shift the pitch
    by roundoff, so the tests apply their represented-operand criteria
    when comparing these fixtures.
    """
    mp = model.mp
    h = mp.mpf(1) / 32
    p0 = model.source_particle()

    def kstar(particle, branch):
        return model.GAM * model.Q_P * model.B0 / particle.orbit(branch)[1]

    def constraint(particle, branch):
        return model.WEIGHT * model.GAM * branch * model.V_A * particle.orbit(branch)[1] / 2

    stars = [kstar(p0, branch) for branch in (1, -1)]
    k_first, k_last = min(stars) / 2, 64 * max(stars)

    def branch_rows(particle, branch, edges, magnetic, stop=None):
        # A3 one-sided rates q_d=(2D_d+d b_d h_{-d})/[h_d(h_++h_-)]
        # for direction d=+/-1 and positive distances h_+/h_-.
        # A missing side has zero distance and zero rate.
        energy, momentum, z = particle.orbit(branch)
        if z == 0:
            return ((mp.mpf(0), mp.mpf(0)), (mp.mpf(0), mp.mpf(0)))
        sign = 1 if z > 0 else -1
        pitch_scale = kstar(particle, branch)
        tol = mp.mpf("1e-25")
        chart = [sign * min(mp.mpf(1), pitch_scale / k) for k in edges]
        jacobian = model.GAM**2 * momentum * (energy + branch * model.V_A * momentum * z) / model.C_L**2
        distances = [mp.mpf(0), mp.mpf(0)]
        diffusion = [mp.mpf(0), mp.mpf(0)]
        drift = [mp.mpf(0), mp.mpf(0)]
        for i, wave in enumerate(magnetic[branch, sign]):
            lo, hi = sorted(chart[i:i + 2])
            if wave <= 0 or lo - tol > z or z > hi + tol:
                continue
            a0 = model.mp.pi * model.MU0 * model.Q_P**2 / (model.VOL * (edges[i + 1] - edges[i]))
            to_edges = [z - lo, hi - z]
            for side, distance in enumerate(to_edges):
                if side == 1 and stop is not None:
                    distance = min(distance, stop - z)
                if distance <= tol:
                    continue
                distances[side] = min(h, distance)
                diffusion[side] = wave * a0 * model.f(z) / jacobian
                drift[side] = wave * a0 * model.fprime(z) / jacobian
        width = sum(distances)
        rates = tuple(
            (2 * diffusion[i] + direction * drift[i] * distances[1 - i]) /
            (distances[i] * width) if distances[i] else mp.mpf(0)
            for i, direction in enumerate((-1, 1)))
        return rates, distances

    def fixture_row(particle, edges, magnetic, plus_stopped=False):
        minus = branch_rows(particle, -1, edges, magnetic)[0]
        plus = (0, 0) if plus_stopped else branch_rows(particle, 1, edges, magnetic)[0]
        return (particle.orbit(1)[2], particle.orbit(-1)[2], plus + minus)

    # F-gap starts on the minus-branch chart at x shifted by +h.
    # This is the declared start of the simulation, so it changes no
    # budget. The following two forced (-,-) events debit the right-hand
    # minus reservoir by a_- delta_zeta. The second ends at its gap edge.
    gap_edges = [k_first, k_last]
    gap_waves = {(branch, sign): [8 * abs(constraint(p0, branch)) * h]
                 for branch in (1, -1) for sign in (1, -1)}
    through_gap = p0.after(1, -p0.orbit(1)[2])
    right = through_gap.after(-1, h)
    gap_rows = [fixture_row(right, gap_edges, gap_waves)]
    gap_waves[-1, 1][0] -= constraint(right, -1) * (-h)
    gap_rows.append(fixture_row(through_gap, gap_edges, gap_waves))
    gap_target = kstar(through_gap, -1) / k_last
    gap_step = gap_target - through_gap.orbit(-1)[2]
    left = through_gap.after(-1, gap_step)
    gap_waves[-1, 1][0] -= constraint(through_gap, -1) * gap_step
    gap_rows.append(fixture_row(left, gap_edges, gap_waves))

    # F-edge starts with B on its plus transmission edge and A two
    # steps below. E1 lands A on its plus stop. Its following two
    # reachable minus targets are evaluated separately after their
    # resulting debit or credit of the minus bin.
    edge_node = mp.mpf(1) / 4
    edge_edges = [k_first, 4 * stars[0], k_last]
    b = p0.after(1, edge_node - p0.orbit(1)[2])
    wave_edge = {(branch, sign): [mp.mpf(0), mp.mpf(0)]
                 for branch in (1, -1) for sign in (1, -1)}
    for branch in (1, -1):
        quantum = abs(constraint(b, branch)) * h
        wave_edge[branch, 1][:] = [8 * quantum, 2 * quantum]
    before_b = fixture_row(b, edge_edges, wave_edge)
    a = b.after(1, -h)
    wave_edge[1, 1][1] -= constraint(b, 1) * h
    after_a = fixture_row(a, edge_edges, wave_edge, plus_stopped=True)
    after_b = fixture_row(b, edge_edges, wave_edge)
    _, distances = branch_rows(a, -1, edge_edges, wave_edge)
    e2 = []
    for direction, distance in zip((-1, 1), distances):
        step = direction * distance
        wave = {key: list(values) for key, values in wave_edge.items()}
        wave[-1, 1][0] -= constraint(a, -1) * step
        e2.append(fixture_row(a.after(-1, step), edge_edges, wave, plus_stopped=True))
    # For B's populated transmission edge, M_l=sum_d q_d (delta z_d)^l.
    # One-particle p_parallel changes by Gamma p'_+ delta z, so the first
    # momentum moment is Gamma p'_+ M1 [kg m/s per second].
    rates, (hm, hp) = branch_rows(b, 1, edge_edges, {
        **wave_edge, (1, 1): [8 * constraint(b, 1) * h, 2 * constraint(b, 1) * h]})
    m1 = -rates[0] * hm + rates[1] * hp
    m2 = rates[0] * hm**2 + rates[1] * hp**2
    return gap_rows, (m1, m2, model.GAM * b.orbit(1)[1] * m1), dict(FEdgeBeforeE1B=before_b, FEdgeAfterE1A=after_a, FEdgeAfterE1B=after_b,
                          FEdgeAfterE2MinusMinus=e2[0], FEdgeAfterE2MinusPlus=e2[1])


def fixture_entry(row):
    plus, minus, marks = row
    return "{%s, %s, {{%s}}, %s}" % (
        inline_value(plus), inline_value(minus), ", ".join(map(inline_value, marks)), inline_value(sum(marks)))


def mark_witnesses(edge):
    """Find the first schema-1 keyed grid point in each declared interval."""
    mask = (1 << 64) - 1
    step = 0x9e3779b97f4a7c15
    seed, operator = 20261129, 0x4657454134

    def mix(value):
        value = (value + step) & mask
        value = ((value ^ (value >> 30)) * 0xbf58476d1ce4e5b9) & mask
        value = ((value ^ (value >> 27)) * 0x94d049bb133111eb) & mask
        return value ^ (value >> 31)

    def second_uniform(key):
        state = mix(0x534550524e474b59)
        for tag, value in enumerate((seed, key, operator, 0), 1):
            state = mix(state ^ mix(tag) ^ mix(value))
        draws = []
        while len(draws) < 2:
            state = (state + step) & mask
            mantissa = mix(state) >> 11
            if mantissa:
                draws.append(mantissa / (1 << 53))
        return draws[1]

    def cumulative(row):
        # Reproduce the wire rounding of the independently derived rates.
        marks = row[2]
        q = model.mp.mpf(float(sum(marks)))
        return [sum(model.mp.mpf(float(x)) for x in marks[:i]) / q for i in range(4)] + [1]

    c = cumulative(edge["FEdgeBeforeE1B"])
    now = cumulative(edge["FEdgeAfterE1B"])[2]
    bounds = [(0, min(c[1], c[2] - c[1])),
              (c[2], min(c[3], c[2] + c[4] - c[3])),
              (min(c[2], now), max(c[2], now))]
    records = []
    for lo, hi in bounds:
        key = next(i for i in range(2, 1000000) if lo < second_uniform(i) < hi)
        records.append(dict(key=key, uniform=second_uniform(key),
                            lo=float(lo), hi=float(hi)))
    return records


def precision_fixtures():
    # Dimensionless inputs in the representation used by the reader. A
    # k multiplier acts on RC's binary64 k*. Budget multipliers act on the
    # exact represented long-double a*h so that G1 exhaustions remain exact.
    fulp = dict(edges=[1., 1.96, 8.], pitches=[.375, .5],
                weights=[math.ldexp(1.e6, -56), math.ldexp(1.e6, -10)],
                plus_quanta=2**-7, minus_to_plus=2**14)
    # The six rows are the nonlattice root-ordering cases. Low terms stated
    # as pitch offsets are multiplied by a [J/pitch]. Fixed residuals are J.
    # A residual smaller than the first pitch gap cannot produce a new
    # positive draining mark after the nominal step and must roll back.
    inputs = [
        ("ambiguous_order", 1, 0, 0, 2**-60),
        ("ambiguous_root_pitch", .5, 2**-54, 0, 2**-60),
        ("round_down", .5, 2**-56, 0, 2**-60),
        ("round_up", .5, -2**-56, 0, 2**-60),
        ("positive_sub_ulp_residual", 1, 0, 1.e-26, 0),
        ("quotient_trap", 1, 2**-75, 0, 0),
    ]
    mp = model.mp
    a = model.WEIGHT * model.GAM * model.V_A * model.source_particle().orbit(1)[1] / 2
    start, h = mp.mpf(.5), mp.mpf(2)**-5
    roots = []
    for values in inputs:
        name, quanta, low, residual_j, e = values
        # Work in pitch units (divide R and e_B by |a|). Determine
        # root ordering before any binary64 conversion. For a draining
        # interval inside the step, convert the endpoints independently.
        root = h * quanta + mp.mpf(low) + mp.mpf(residual_j) / a
        lower, upper = root - e, root + e
        target = float(start + h)
        code, depletion, commits = "Unresolved", False, False
        if upper < h:
            rounded_lo, rounded_hi = float(start + lower), float(start + upper)
            target = rounded_lo
            if rounded_lo == rounded_hi:
                code, depletion, commits = "Ok", True, True
        elif lower > h:
            code = "Ok"
            # The next draining target cannot be represented if the
            # exact remaining root still rounds to the nominal target.
            commits = float(start + root) != target
        roots.append((*values, code, depletion, target, commits))
    if any(row[-1] for row in roots if row[0] in ("positive_sub_ulp_residual", "quotient_trap")):
        raise ValueError("residual fixture does not exercise unresolved next preparation")
    halving = dict(start=-.99, root_distance=.03, step=2**-5, halving_limit=1,
                   target=float(-.99 + 2**-6), remaining_per_slope=float(.03 - 2**-6),
                   full="Unresolved", half="Ok", forged="Unresolved")
    # Positivity of q_- is equivalent to 2 - (f'/f) h_+ >= 0 at this
    # negative pitch. The full physical step truncates at the budget root.
    beta = model.fprime(model.mp.mpf(halving["start"])) / model.f(model.mp.mpf(halving["start"]))
    if not (beta * halving["root_distance"] > 2 > beta * halving["step"] / 2):
        raise ValueError("halving fixture does not cross the positivity threshold")
    witness = [(1, 0) if i == 7 else (2 if i == 9 else 1, 1) for i in range(10)]
    node = 0
    quanta = 8
    for _, mark in witness:
        delta = 2 * mark - 1
        node += delta
        quanta -= delta
    if quanta != 0 or node != 8:
        raise ValueError("G1 witness does not exhaust exactly")
    return fulp, roots, halving, witness


def write_routine_header(output, record):
    script_path = Path(__file__)
    files = (script_path, script_path.with_name("a4_shared_waves_reference.py"))
    sources = {file.name: hashlib.sha256(file.read_bytes()).hexdigest() for file in files}
    hashes = " ".join(sources.values())
    lines = [
        "// Generated by freeze_a4_shared_waves.py --routine-header. Do not edit.",
        "// Generator SHA-256 then planning module SHA-256:",
        "// " + hashes,
        "#ifndef SRCSEP_FINITE_WAVE_A4_FROZEN_H",
        "#define SRCSEP_FINITE_WAVE_A4_FROZEN_H",
        "",
        "#include <array>",
        "#include <cstdint>",
        "#include \"sep_finite_wave_jump.h\"",
        "",
        "namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A4Reference {",
        "",
        "// G1 lattice node labels (0..16), integer magnetic quanta, and",
        "// probability at each of the two independently frozen physical times.",
        "struct G1ReferenceRow {",
        "  std::array<unsigned, 3> node;",
        "  unsigned quanta;",
        "  std::array<double, 2> probability;",
        "};",
        "",
        "// Labelled event path, its depth, each particle's parallel momentum",
        "// [kg m/s] in the plasma frame, and its probability at the cutoff.",
        "struct TreeReferenceRow {",
        "  unsigned path;",
        "  unsigned depth;",
        "  std::array<double, 2> parallelMomentum;",
        "  double probability;",
        "};",
        "",
        "// Lorentz-chart pitches and mark rates [s^-1] in D6 order",
        "// (+,-), (+,+), (-,-), (-,+). The total is their sum.",
        "struct FixtureReferenceRow {",
        "  double pitchPlus, pitchMinus;",
        "  std::array<double,4> marks;",
        "  double totalRate;",
        "};",
        "",
    ]
    gap, moments, edge = deterministic_fixtures()
    keys = mark_witnesses(edge)
    fulp, roots, halving, witness = precision_fixtures()
    lines += [
        "constexpr std::array<double,3> FEdgeTransmissionMoments{{" +
        ", ".join(map(inline_value, moments)) + "}};",
        "constexpr std::array<std::uint64_t,3> FWE20Keys{{" +
        ", ".join(str(x["key"]) for x in keys) + "}};",
        "constexpr std::array<double,3> FUlpEdges{{" + ", ".join(map(inline_value, fulp["edges"])) + "}};",
        "constexpr std::array<double,2> FUlpPitches{{" + ", ".join(map(inline_value, fulp["pitches"])) + "}};",
        "constexpr std::array<double,2> FUlpWeights{{" + ", ".join(map(inline_value, fulp["weights"])) + "}};",
        f"constexpr long double FUlpPlusQuanta = {inline_value(fulp['plus_quanta'])}L;",
        f"constexpr unsigned FUlpMinusToPlus = {fulp['minus_to_plus']};",
        "struct RootReferenceRow {",
        "  const char* name;",
        "  double budgetQuanta, lowPitch, residualJ, uncertaintyPitch;",
        "  JumpCode preparation;",
        "  bool depletes;",
        "  double target;",
        "  bool commits;",
        "};",
        "constexpr RootReferenceRow RootReferences[] = {",
    ]
    for name, budget, pitch, residual, uncertainty, code, depletes, target, commits in roots:
        values = [json.dumps(name), *map(inline_value, (budget, pitch, residual, uncertainty)),
                  f"JumpCode::{code}", str(depletes).lower(), inline_value(target), str(commits).lower()]
        lines.append("  {" + ", ".join(values) + "},")
    # F-edge's E1 stops A, E2 draws from A's remaining minus marks and E3
    # restores the plus bin using B. These fixed instructions use D6
    # mark indices (4 denotes an at-expiry draw).
    stop_sequence = [(1, 1), (1, 4), (2, 0)]
    stop_horizon_s = 12
    lines += ["};", "constexpr unsigned FEdgeStopSequence[][2] = {" +
              ", ".join("{%d, %d}" % row for row in stop_sequence) + "};",
              f"constexpr double FEdgeContinuationHorizonS = {stop_horizon_s};",
              "constexpr unsigned G1ExhaustionSequence[][2] = {" +
              ", ".join("{%d, %d}" % row for row in witness) + "};"]
    for field in ("start", "root_distance", "step", "target", "remaining_per_slope"):
        lines.append(f"constexpr double Halving_{field} = {inline_value(halving[field])};")
    lines.append(f"constexpr unsigned HalvingLimit = {halving['halving_limit']};")
    for field in ("full", "half", "forged"):
        lines.append(f"constexpr JumpCode Halving_{field} = JumpCode::{halving[field]};")
    lines.append("")
    lines.append("constexpr FixtureReferenceRow FGapTrajectory[] = {")
    lines.extend("  " + fixture_entry(row) + "," for row in gap)
    lines.extend(["};", ""])
    for name, row in edge.items():
        lines.append(f"constexpr FixtureReferenceRow {name} = {fixture_entry(row)};")
    lines.append("")
    for particles in (2, 3):
        times, rows = g1_deck(particles)
        name = f"G1N{particles}"
        lines.append(f"constexpr double {name}TimesS[] = {{{', '.join(map(inline_value, times))}}};")
        lines.append(f"constexpr G1ReferenceRow {name}[] = {{")
        for labels, quanta, probability in rows:
            lines.append("  {{{%d, %d, %d}}, %d, {{%s}}}," %
                         (*labels, quanta, ", ".join(map(inline_value, probability))))
        lines.extend(["};", ""])
    for fixture, particles, depth in (("G2", 1, 6), ("G3", 2, 4)):
        time_s, overflow, rows = tree_deck(particles, depth)
        lines.append(f"constexpr double {fixture}TimeS = {inline_value(time_s)};")
        lines.append(f"constexpr double {fixture}Overflow = {inline_value(overflow)};")
        lines.append(f"constexpr TreeReferenceRow {fixture}[] = {{")
        for path, n_events, momenta, probability in rows:
            lines.append("  {%d, %d, {{%s}}, %s}," %
                         (path, n_events, ", ".join(map(inline_value, momenta)), inline_value(probability)))
        lines.extend(["};", ""])
    # Bind all generated arrays, including the large probability tables,
    # to the same record. The compiled gate verifies the record and its
    # derivation inputs, without starting an engine event.
    deck_sha = hashlib.sha256("\n".join(lines).encode("ascii")).hexdigest()
    payload = dict(schema="srcsep-a48a-v1", source_hashes=sources, deck_payload_sha256=deck_sha,
                   f_edge_moments=list(map(float, moments)), f_ulp=fulp, fwe20_keys=keys,
                   root_regressions=roots, halving=halving, exact_exhaustion_sequence=witness,
                   f_edge_stop_sequence=stop_sequence, f_edge_continuation_horizon_s=stop_horizon_s)
    receipt = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    staged_record = record.with_suffix(".tmp")
    staged_record.write_text(receipt, encoding="ascii")
    staged_record.replace(record)
    source_records = ", ".join("{%s, %s}" % (json.dumps(name), json.dumps(digest))
                               for name, digest in sources.items())
    lines += [
        "struct RoutineReferenceSource { const char* name; const char* sha256; };",
        f"constexpr RoutineReferenceSource RoutineReferenceSources[] = {{{source_records}}};",
        f"constexpr char RoutineRecordSha256[] = \"{hashlib.sha256(receipt.encode('ascii')).hexdigest()}\";",
    ]
    lines.extend(["}}}} // namespace SEP::Validation::FiniteWaveEnergy::A4Reference",
                  "", "#endif", ""])
    staged = output.with_suffix(".tmp")
    staged.write_text("\n".join(lines), encoding="ascii")
    staged.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--routine-header", type=Path, required=True)
    parser.add_argument("--routine-record", type=Path, required=True)
    args = parser.parse_args()
    write_routine_header(args.routine_header, args.routine_record)


if __name__ == "__main__":
    main()
