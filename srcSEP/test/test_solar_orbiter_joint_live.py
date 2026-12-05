"""Verify the controlled resolved two-branch reference and its 100 s feedback."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tempfile

# One source test occupies one CPU slot. Limit BLAS before importing NumPy.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np

PHYSICS = Path(__file__).resolve().parents[1]/"validation/physics"
sys.path.insert(0, str(PHYSICS))
import b11_legacy_benchmark_reference as b11
from solar_orbiter_joint_continuum import frozen_history
from solar_orbiter_joint_live import InfeasibleReservoir, ResolvedSlab, SlabState

HOST_STEPS = (50., 25., 12.5)
DENSITY = 250.
WORK_ALLOWANCE_J = 1.e-10  # Absolute B11 per-cut particle-energy allowance.


def check_history(result):
    """Check exact support and independent kinetic and parallel-impulse readback."""
    start, end, receipts = [np.array(result[k]) for k in ("initial_bin_J", "final_bin_J",
                                                          "requested_bin_J")]
    np.testing.assert_array_equal(end[start == 0], 0.)
    np.testing.assert_array_equal(receipts[start == 0], 0.)
    if result["frozen"]:
        np.testing.assert_array_equal(start, end)
    else:
        np.testing.assert_allclose(end-start, receipts, atol=1.e-15, rtol=0.)
    for row in result["cuts"]:
        assert row["min_population_fraction"] >= 0 and row["min_populated_wave_energy_J"] >= 0
        assert abs(row["count_residual"]) < 1.e-12
        assert abs(row["energy_residual_J"]) < WORK_ALLOWANCE_J
        assert abs(row["impulse_residual_J"]) < WORK_ALLOWANCE_J
        assert row["bin_publish_error_J"] < 1.e-15


def paired_history(cells):
    """One initial common-frame shell supplies BOTH wave directions.

    ΔK_live−ΔK_frozen isolates re-rating with the staged W_j's. For short
    times and frozen initial phase density the feedback term in magnetic
    work has positive coefficient proportional to Σ_j W_j g_j². The
    particle contrast has the opposite sign. We measure the actual finite-
    time contrast separately at each host step; the scaling is a sign check.
    """
    joint = ResolvedSlab(cells, density=DENSITY)
    arms, contrasts = {}, []
    # When every W is held at its initial value, summed validated per-bin
    # flux should reproduce integrating the same smooth W(k) over each FV
    # strip in one piece. The energy grid is identical in both computations.
    frozen_broadband = frozen_history(cells, [0., 100.])["cuts"][-1]
    independent_branch_work = DENSITY*np.array(frozen_broadband["exchange_to_magnetic_J"])
    for dt in HOST_STEPS:
        frozen = joint.history(dt, frozen=True)
        live = joint.history(dt, frozen=False)
        for trajectory in (frozen, live):
            check_history(trajectory)
        np.testing.assert_array_equal(live["cuts"][0]["magnetic_would_receive_J"],
                                      frozen["cuts"][0]["magnetic_would_receive_J"])
        final = live["cuts"][-1]
        assert final["magnetic_would_receive_J"][0] > 0 > final["magnetic_would_receive_J"][1]
        np.testing.assert_allclose(frozen["cuts"][-1]["magnetic_would_receive_J"],
                                   independent_branch_work, rtol=.005, atol=0.)
        contrast = final["decoded_particle_work_J"]-frozen["cuts"][-1]["decoded_particle_work_J"]
        # A negative contrast must exceed the allowance for two independent
        # kinetic ledger readbacks. A disabled feedback update gives zero.
        assert contrast < -2*WORK_ALLOWANCE_J
        arms[str(dt)] = {"live": live, "frozen": frozen, "live_minus_frozen_particle_work_J": contrast}
        contrasts.append(contrast)
    # This second route cancels the identical first interval before forming
    # the small feedback signal. Compare it with the two decoded full histories.
    fixed = fixed_batch_contrast(joint)
    np.testing.assert_allclose(fixed["contrast_J"], contrasts[0], atol=2*WORK_ALLOWANCE_J, rtol=0.)
    return {"fixed_batch_contrast": fixed, "axis_cells": cells, "pairs": arms, "feedback_contrasts_J": contrasts,
            "independent_broadband_frozen_branch_work_J": independent_branch_work.tolist()}


def b11_limit():
    """A wall-fitted one-dimensional pitch solver supplies an external limit.

    With only the prepared (+) branch active, branch-frame speed is invariant
    throughout the run. B11 solves the pitch PDE on separate physical orbits
    using a stiff BDF integrator. Compare initialized *per-bin* power, the
    decoded work in each arm and their difference at identical host freezes.
    """
    fixture, deck = b11.read_contract()
    joint = ResolvedSlab(512, 1., density=DENSITY)
    initial_power = joint.initial_bin_power()
    np.testing.assert_array_equal(initial_power[1], 0.)
    works, histories = {}, {}
    for name, frozen in (("live", False), ("frozen", True)):
        ref = b11.solve(deck, fixture, resolved=True, frozen=frozen, epsilon=.2,
                        duration=100., density=DENSITY, speed_nodes=32, pitch_width=.01,
                        host_step=12.5, method="BDF")
        run = joint.history(12.5, frozen=frozen)
        check_history(run)
        np.testing.assert_array_equal(run["requested_bin_J"][1], 0.)
        expected = np.array(ref["initial_power_by_bin_j_per_s"])
        # Relative L1 controls the entire spectrum, including low-rate bins
        # for which a pointwise relative allowance is ill-conditioned. A
        # one-bin owner shift can preserve total onset power exactly.
        relative_l1 = np.abs(initial_power[0]-expected).sum()/np.abs(expected).sum()
        assert relative_l1 < .02
        shifted_l1 = np.abs(np.roll(initial_power[0], 1)-expected).sum()/np.abs(expected).sum()
        assert shifted_l1 > .02
        works[name] = [run["cuts"][-1]["decoded_particle_work_J"], ref["work_j"][-1]]
        np.testing.assert_allclose(*works[name], rtol=.02, atol=0.)
        histories[name] = {"joint": run, "B11": ref}
    contrast = np.subtract(works["live"], works["frozen"])
    np.testing.assert_allclose(*contrast, rtol=.02, atol=0.)
    return {"mesh_cells": 512, "works_J_joint_B11": works,
            "feedback_contrast_J_joint_B11": contrast.tolist(),
            "initial_bin_power_relative_l1": float(relative_l1),
            "shifted_bin_control_relative_l1": float(shifted_l1), "histories": histories}


def refusal():
    """An overdense numerical control demands more energy than one bin holds."""
    slab = ResolvedSlab(128, density=1.e9)
    snapshot = slab.initial
    before = (snapshot.population.copy(), snapshot.magnetic_J.copy())
    # The frozen control accepts the same signed requests against an external
    # holding reservoir. Establish exhaustibility independently of live guard.
    _, request = slab.advance(snapshot, 50., frozen=True)
    exhausted = np.flatnonzero(before[1]+request < 0.)
    assert len(exhausted) > 0
    try:
        slab.advance(snapshot, 50., frozen=False)
    except InfeasibleReservoir as err:
        assert err.index in exhausted
        assert err.requested_J == request[err.index] and err.stored_J == before[1][err.index]
        np.testing.assert_array_equal(snapshot.population, before[0])
        np.testing.assert_array_equal(snapshot.magnetic_J, before[1])
        return {"density_per_m3_numerical_control": 1.e9, "first_exhausted_bin": err.index,
                "stored_J": err.stored_J, "requested_J": err.requested_J,
                "proposed_negative_bins": len(exhausted)}
    raise AssertionError("accepted an independently infeasible resolved-wave batch")


def fixed_batch_contrast(grid):
    """Resolve the 100 s feedback signal without subtracting two large histories.

    Both arms start with the same frozen W_j for 50 s, so their populations
    and realized current integrals are identical at that cut. Only the live
    arm publishes W_j+ΔW_j. Starting from that common particle population,
    integrate the next interval twice. The difference in the final decoded
    particle populations gives ΔK_live−ΔK_frozen, while the independently
    integrated bin fluxes must give −2 Σ_j (ΔW_live,j−ΔW_frozen,j).
    This evaluates the actual two-batch policy; it does not extrapolate in time.
    """
    mid, first_payment = grid.advance(grid.initial, 50., frozen=False)
    held = SlabState(mid.population, grid.initial.magnetic_J)
    final_live, second_live = grid.advance(mid, 50., frozen=False)
    final_held, second_held = grid.advance(held, 50., frozen=True)
    delta = final_live.population-final_held.population
    contrast = grid.count_scale*float(delta @ grid.grid.kinetic_J)
    bin_difference = second_live-second_held
    branch_difference = bin_difference.reshape(2, grid.bins).sum(axis=1)
    if (abs(contrast+2*branch_difference.sum()) > WORK_ALLOWANCE_J
            or abs(delta.sum()) > 1.e-12):
        raise ArithmeticError("paired finite-batch contrast violates energy or particle conservation")
    return dict(contrast_J=contrast, branch_magnetic_differences_J=branch_difference.tolist(),
                first_payment_J=first_payment.reshape(2,grid.bins).sum(axis=1).tolist(),
                energy_residual_J=contrast+2*branch_difference.sum())


def refine_space(directory):
    """Size spatial uncertainty at the fixed native host interval.

    Four predeclared relative translations move the two physical resonance
    walls through the common energy cells. They are deterministic quadrature
    phases, not independent statistical replicates. Compare phase means and
    the largest deviations at successive levels; reserve a finer, half-phase-
    shifted level to expose aliasing. These are sensitivity diagnostics and
    do not by themselves bound the unknown continuous-space error.
    """
    from solar_orbiter_joint_mesh_study import save
    import time

    directory.mkdir(exist_ok=False, parents=True)
    levels = (640, 960, 1280, 1920)
    design = dict(levels=levels, phase=(0., .25, .5, .75),
                  heldout_phase=(.125, .375, .625, .875), host_step_s=50.,
                  horizon_s=100., density_per_m3=DENSITY, initial_branch_J=[.75,.25],
                  reference_allocation=.005, comparison="phase spread plus adjacent mean shift",
                  source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
                      (Path(__file__), *(PHYSICS/name for name in ("solar_orbiter_joint_live.py",
                       "solar_orbiter_joint_continuum.py", "solar_orbiter_joint_mesh_study.py",
                       "solar_orbiter_qualification.py", "solar_orbiter_inputs.py",
                       "b6_legacy_fixture.json", "b6_legacy_slab_fixture.json",
                       "solar_orbiter_20220831_qualification_fixture.json")))})
    save(directory/"design.json", design)
    summary = []
    previous = None
    for cells in levels:
        results = []
        for phase in design["heldout_phase" if cells == levels[-1] else "phase"]:
            started = time.monotonic()
            grid = ResolvedSlab(cells, density=DENSITY, minus_axis_offset_cells=phase)
            result = fixed_batch_contrast(grid)
            del grid
            result.update(cells=cells, phase=phase, runtime_s=time.monotonic()-started)
            save(directory/f"n{cells}-phase{phase}.json", result)
            results.append(result["contrast_J"])
        mean = math.fsum(results)/len(results)
        spread = max(abs(value/mean-1) for value in results)
        shift = abs(previous/mean-1) if previous is not None else None
        summary.append(dict(cells=cells, phase_mean_J=mean, max_phase_fraction=spread,
                            adjacent_mean_shift_fraction=shift,
                            measured_sensitivity_fraction=spread+shift if shift is not None else None))
        previous = mean
    save(directory/"summary.json", dict(scope="fixed-batch spatial sensitivity pilot", levels=summary))


def refine_host():
    """Estimate host-batch splitting sensitivity on two grids and test a forecast.

    The declared 50 s scheme and the limit dt→0 represent distinct update
    policies. Keep the early pilot for the finite-step policy. For the
    optional continuum-time numerical study only, hold the last half-step
    out of the first-order fit, then run it without altering the prediction.
    """
    study = []
    training_steps = (12.5, 6.25, 3.125, 1.5625, .78125)
    for cells, phase in ((512, 0.), (640, .25)):
        grid = ResolvedSlab(cells, density=DENSITY, minus_axis_offset_cells=phase)
        frozen = grid.history(100., frozen=True)
        check_history(frozen)
        work_frozen = frozen["cuts"][-1]["decoded_particle_work_J"]

        def metrics(dt):
            live = grid.history(dt, frozen=False)
            check_history(live)
            row = live["cuts"][-1]
            return {"host_step_s": dt, "feedback_contrast_J": row["decoded_particle_work_J"]-work_frozen,
                    "branch_magnetic_work_J": row["magnetic_would_receive_J"],
                    "max_decoded_energy_residual_J": max(abs(c["energy_residual_J"]) for c in live["cuts"]),
                    "min_supported_bin_J": min(c["min_populated_wave_energy_J"] for c in live["cuts"])}

        training = [metrics(dt) for dt in training_steps]
        values = np.array([r["feedback_contrast_J"] for r in training])
        delta = np.diff(values)
        forecast = None
        if np.all(delta > 0) or np.all(delta < 0):
            ratio = delta[-2]/delta[-1]
            if ratio > 1:
                # If x_h=x_0+C h^p, successive increments decrease by
                # r=2^p. Use the final training triple to predict both
                # the next finite-h result and its limiting sum. Later
                # check both using the extra, previously excluded level.
                forecast = {"training_increment_ratios": (delta[:-1]/delta[1:]).tolist(),
                            "training_order": float(np.log2(ratio)),
                            "next_contrast_J": float(values[-1]+delta[-1]/ratio),
                            "limit_contrast_J": float(values[-1]+delta[-1]/(ratio-1))}
        heldout = metrics(training_steps[-1]/2)
        if forecast is not None:
            heldout_value = heldout["feedback_contrast_J"]
            last_increment = heldout_value-values[-1]
            forecast["heldout_forecast_relative_residual"] = abs(forecast["next_contrast_J"]/heldout_value-1)
            if last_increment != 0 and delta[-1]/last_increment > 1:
                last_ratio = delta[-1]/last_increment
                heldout_limit = heldout_value+last_increment/(last_ratio-1)
                forecast["heldout_triple_order"] = float(np.log2(last_ratio))
                forecast["heldout_limit_contrast_J"] = float(heldout_limit)
                forecast["heldout_relative_distance_to_limit"] = abs(heldout_value/heldout_limit-1)
        study.append({"mesh_cells": cells, "minus_axis_offset_cells": phase,
                      "frozen_work_J": work_frozen, "training": training, "forecast": forecast,
                      "heldout": heldout})
    return study


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--refine-space", type=Path, metavar="NEW_DIRECTORY",
                      help="separate fixed 50 s batch spatial sizing pilot with held-out mesh phases")
    args.add_argument("--pilot", action="store_true", help="run all three energy meshes")
    args.add_argument("--refine-host", action="store_true", help="optional two-grid fine host-step study")
    args.add_argument("--output", type=Path, help="JSON receipt (defaults to a fresh temporary directory)")
    options = args.parse_args()
    if options.refine_space:
        if options.output or options.refine_host or options.pilot:
            args.error("--refine-space publishes its own design and outputs")
        refine_space(options.refine_space)
        sys.exit(0)
    path = options.output or Path(tempfile.mkdtemp(prefix="srcsep-so-joint-live."))/"result.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    levels = (128, 256, 512) if options.pilot else (128,)
    files = (Path(__file__), *(PHYSICS/n for n in ("solar_orbiter_joint_live.py",
             "solar_orbiter_joint_continuum.py", "solar_orbiter_qualification.py",
             "b11_legacy_benchmark_reference.py", "b6_legacy_fixture.json",
             "b6_legacy_slab_fixture.json", "b11_legacy_benchmark_fixture.json",
             "b12_paired_model_fixture.json", "solar_orbiter_20220831_qualification_fixture.json",
             "solar_orbiter_inputs.py")))
    receipt = {"scope": "deterministic 100 s two-branch reference development",
               "grid_levels": levels, "host_steps_s": HOST_STEPS, "wave_frame_density_per_m3": DENSITY,
               "runtime_layout": {"workers": 1, "BLAS_threads": 1},
               "source_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
               "paired_histories": [paired_history(n) for n in levels],
               "independent_limit": b11_limit(), "refusal": refusal()}
    if options.refine_host:
        receipt["host_time_sensitivity"] = refine_host()
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as tmp:
        json.dump(receipt, tmp, allow_nan=False)
        tmp.write("\n")
    os.replace(tmp.name, path)
    print("Joint live reference receipt", path)
    print("PASS SolarOrbiter joint-live")
