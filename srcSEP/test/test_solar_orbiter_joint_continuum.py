"""Check the finite-time common-phase reference on its controlled frozen slab."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

# Sparse evolution in an isolated source step. Small matrix/vector products
# saturate one worker. A threaded BLAS pool can exceed the bounded run time.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from scipy import sparse

PHYSICS = Path(__file__).resolve().parents[1]/"validation/physics"
sys.path.insert(0, str(PHYSICS))
import b11_legacy_benchmark_reference as b11
from solar_orbiter_joint_continuum import frozen_history, uniformized_step
from solar_orbiter_qualification import shell_onset


def check():
    # A two-state continuous-time chain with A→B=2/s and B→A=3/s has
    # P_B(t)=2(1-e^-5t)/5. Integrating a *negative* unit reward on B
    # exercises signed holding work with the same positive particle step.
    # The second cut forces the Poisson propagation to split its time span.
    frequency = 3.
    generator = np.array([[-2., 3., 0.], [2., -3., 0.], [0., -1., 0.]])
    transition = sparse.csr_matrix(np.eye(3)+generator/frequency)
    for time in (.5, 17.):
        answer = uniformized_step(transition, frequency, time, np.array([1., 0., 0.]))
        prob = -.4*np.expm1(-5*time)
        np.testing.assert_allclose(answer, [1-prob, prob, -(.4*time-prob/5)],
                                   rtol=1e-13, atol=1e-15)
    # Check the finite-volume operator with an integration-by-parts onset
    # integral, on the common scalar shell in both wave frames. The separate
    # B11 orbit equation below supplies an independent finite-time anchor in
    # the exactly one-populated-branch limit. No joint-history target is
    # frozen from the output of this solver.
    cuts = [0., 0.5, 1., 2., 50., 100.]
    levels = [256, 512, 1024, 1536]
    histories = [frozen_history(n, cuts) for n in levels]
    fine = histories[-1]
    oracle_power = np.array(shell_onset(.75, .2, order=128))
    np.testing.assert_allclose(fine["initial_magnetic_power_W"], oracle_power,
                               rtol=.005, atol=0)
    for run in histories:
        for row in run["cuts"]:
            assert row["minimum_cell_count_fraction"] >= 0
            # A fully interior shared-gap cell has zero dynamics from BOTH
            # branches. The same holds for a centroid in either branch's
            # shared gap, even when a piece of its cell intersects a wall.
            # This check detects leaking through a partially conducting
            # face. True subcell occupancy still needs a refinement bound.
            assert row["deep_shared_gap_count_fraction"] > 0.
            assert row["deep_shared_gap_l1_change"] < 1.e-12
            assert row["shared_gap_center_l1_change"] < 1.e-12
            # The forward generator column sum vanishes, and each branch
            # contributes half the opposite-signed particle energy change.
            # Compare against the decoded momentum readback, including cuts
            # with tiny signal, at the inherited B11 absolute energy limit.
            np.testing.assert_allclose(row["host_count_over_wave_count"],
                                       run["cuts"][0]["host_count_over_wave_count"],
                                       rtol=0, atol=1e-12)
            np.testing.assert_allclose(row["particle_work_J"]+2*sum(row["exchange_to_magnetic_J"]),
                                       0, atol=1.e-10, rtol=0)
            # Conserving K_pl-u_sigma p_parallel on each firing orbit gives
            # v_A Δp_parallel = -2(ΔE_B,+ - ΔE_B,-). This second readback
            # exposes a branch swap which the summed energy test misses.
            plus, minus = row["exchange_to_magnetic_J"]
            momentum_work = run["alfven_m_per_s"]*row["parallel_impulse_kg_m_per_s"]
            np.testing.assert_allclose(momentum_work+2*(plus-minus), 0,
                                       atol=1.e-10, rtol=0)

    # Reflect the field, both branch powers and the preparation together.
    # This interchanges the two energy coordinates while reversing the signed
    # plasma streaming. Changes in either storage's rate or the opposite
    # frame boost violate this symmetry. Use the same mesh for both arms.
    mirror = frozen_history(512, cuts, .25, prepared=-1)
    for a, b in zip(histories[1]["cuts"], mirror["cuts"]):
        np.testing.assert_allclose(a["exchange_to_magnetic_J"],
                                   b["exchange_to_magnetic_J"][::-1], rtol=1e-10, atol=1e-18)
        np.testing.assert_allclose(a["streaming_per_m2_s"], -b["streaming_per_m2_s"],
                                   rtol=1e-10, atol=0)

    # The optional wall quadrature shares a *single* positive phase mass
    # between the two branch operators. Mirror the two-volume prescription
    # explicitly: asymmetric clipping in just one coordinate direction can
    # change the two magnetic payments while preserving total count.
    clipped = frozen_history(256, [0., 100.], cut_wall_mass=True)
    clipped_mirror = frozen_history(256, [0., 100.], .25, prepared=-1, cut_wall_mass=True)
    for a, b in zip(clipped["cuts"], clipped_mirror["cuts"]):
        np.testing.assert_allclose(a["exchange_to_magnetic_J"],
                                   b["exchange_to_magnetic_J"][::-1], rtol=1e-10, atol=1e-18)
        np.testing.assert_allclose(a["host_count_over_wave_count"], b["host_count_over_wave_count"],
                                   rtol=1e-13, atol=0)

    # B11 computes a different 1-D zero-flux pitch diffusion at EACH speed,
    # using exact walls, the true host-time Jacobian and a stiff time solver.
    # Use a concentration of 1 proton/m³, the signed physical mass/charge,
    # identical 1-J spectrum and a common host-time cut of 100 s. These
    # waves are held fixed in both runs. Only the + branch can receive work.
    only_plus = frozen_history(levels[-1], cuts, 1.)
    fixture, deck = b11.read_contract()
    independent = b11.solve(deck, fixture, resolved=True, frozen=True, epsilon=.2,
                            duration=100., density=1., speed_nodes=48, pitch_width=.005,
                            method="BDF")
    expected = independent["work_j"][-1]
    measured = only_plus["cuts"][-1]["particle_work_J"]
    for row in only_plus["cuts"]:
        assert row["exchange_to_magnetic_J"][1] == 0
        assert row["passive_gap_center_l1_change"] < 1.e-12
    np.testing.assert_allclose(measured, expected, rtol=.02, atol=0)
    # A mutant that simply integrates the t=0 derivative matches the onset
    # exactly. The physical pitch distribution relaxes even with frozen
    # waves, so B11's independent finite-time contrast must detect this.
    unchanged_slope = -2*100*only_plus["initial_magnetic_power_W"][0]
    assert abs(unchanged_slope-expected) > .02*abs(expected)

    # Expand the numerical box at the SAME energy spacing. An artificial
    # reflecting edge in the two energy coordinates can otherwise conserve
    # number while changing both branch energies. Physical pitch walls and
    # both resonance gaps retain their previous locations.
    n = 512
    h = (.85-.20)/n
    wide = frozen_history(n+128, cuts, energy_range=(.20-64*h, .85+64*h))
    for a, b in zip(histories[1]["cuts"], wide["cuts"]):
        np.testing.assert_allclose(a["exchange_to_magnetic_J"],
                                   b["exchange_to_magnetic_J"], rtol=1e-9, atol=1e-18)

    # Persist the size of the discretization limitation. Agreement to 2%
    # with B11 is a bounded reference regression. The proposal reserves only
    # one quarter of that allowance (0.5%) for the qualifying reference and
    # requires independent refinements. There is no claim that comparison
    # with a one-branch solution certifies the joint histories.
    return dict(scope="Frozen-wave two-branch continuum reference development through 100 plasma seconds",
                joint_reference_uncertainty_status="Uncertified",
                independent_onset_W=oracle_power.tolist(),
                energy_grid_refinements=histories,
                one_branch_mesh_cells=levels[-1], one_branch_100s_particle_work_J=measured,
                independent_B11_one_branch_100s_particle_work_J=expected,
                relative_one_branch_disagreement=abs(measured/expected-1),
                one_branch_reference_allocation=.005,
                one_branch_passive_gap_center_l1_change=only_plus["cuts"][-1]["passive_gap_center_l1_change"],
                unchanged_slope_mutant_work_J=unchanged_slope,
                total_particle_energy_allowance_J=1.e-10,
                reference_file_sha256={str(p.name): hashlib.sha256(p.read_bytes()).hexdigest()
                                       for p in (PHYSICS/"solar_orbiter_joint_continuum.py",
                                                 PHYSICS/"solar_orbiter_qualification.py",
                                                 PHYSICS/"b11_legacy_benchmark_reference.py",
                                                 Path(__file__))})


def refine_walls():
    """Extended diagnostic of two independent sources of numerical error.

    Vary B11's speed order, pitch spacing and BDF tolerance separately.
    Independently vary the common energy grid, including off-dyadic levels:
    the physical wall can lie at different subcell offsets on every level.
    The discrepancy of a single-branch limit is an external check. Mesh
    changes in the full joint evolution are sensitivity measurements only.
    """
    fixture, deck = b11.read_contract()
    b11_levels = [(.005, 48, 1.e-8), (.005, 48, 1.e-10),
                  (.00375, 48, 1.e-10), (.00375, 32, 1.e-10),
                  (.0025, 32, 1.e-10)]
    b11_runs = []
    for width, speeds, tolerance in b11_levels:
        data = b11.solve(deck, fixture, resolved=True, frozen=True, epsilon=.2,
                         duration=100., density=1., speed_nodes=speeds, pitch_width=width,
                         rtol=tolerance, method="BDF")
        b11_runs.append(dict(pitch_width=width, speed_nodes=speeds, bdf_rtol=tolerance,
                             particle_work_j=data["work_j"][-1]))
    histories = {}
    for fraction in (1., .75):
        histories[str(fraction)] = [frozen_history(n, [0., 100.], plus_fraction=fraction)
                                    for n in (768, 1024, 1536, 2048)]
    for levels in histories.values():
        for history in levels:
            for row in history["cuts"]:
                assert row["minimum_cell_count_fraction"] >= 0.
                assert row["passive_gap_center_l1_change"] < 1.e-12
    return dict(B11_100s=b11_runs, two_energy_grid=histories)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="write the detailed source report here")
    parser.add_argument("--refine-walls", action="store_true",
                        help="also compare B11 solver settings and extra 100-s energy grids")
    args = parser.parse_args()
    output = args.output or Path(tempfile.mkdtemp(prefix="srcsep-so-joint-continuum."))/"result.json"
    report = check()
    if args.refine_walls:
        report["wall_refinement"] = refine_walls()
    # Preserve old reports when the user explicitly reuses an output path.
    # link(2) publishes a complete flushed file atomically and fails EEXIST.
    with tempfile.NamedTemporaryFile(mode="w", dir=output.parent) as payload:
        json.dump(report, payload, indent=2, allow_nan=False)
        payload.write("\n")
        payload.flush()
        os.link(payload.name, output)
    print("PASS SolarOrbiter joint-continuum")
    print("Reference report", output)
