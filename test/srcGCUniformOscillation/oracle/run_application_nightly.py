#!/usr/bin/env python3
"""Run the bounded-cost SW-1 Stage 0 checks for the AMPS nightly."""
import argparse
import importlib.util
import json
import math
from pathlib import Path
import re
import shutil
import time
import unittest


# Keep this runtime contract tied to the four-rank base-grid campaign.
# The short wave window exercises the launcher, sample alignment and seed
# linearity. The reference frequency and damping need a separate campaign.
RANKS = 4
SMOKE_STEPS = 32
WAVE_STEPS = 8
SEED = 101
REFERENCE_TEST = "SW-1 Stage 0 reference and scorer"
LINEARITY_TEST = "SW-1 Stage 0 signed-wave linearity"
FILTER_INPUTS = {"combined": "full-periodic", "seam-y": "flat-seam"}
CHARGE_LAYOUTS = (1, RANKS)


def check_comoving(executable, output, launcher, receipt):
    """Check the production full-orbit Maxwell source on a fixed particle stream.

    The two-step reference was calculated with a separate replicated periodic
    array implementation of the comoving Maxwell current. A uniform periodic filter
    leaves the mean current unchanged, so a box-integrated current comparison
    alone cannot detect an erroneous stencil. The signed nonzero work and the
    particle variances below depend on the spatially varying source. The
    tolerance is the production integration contract, in normalized energy
    units and percentage points respectively. This is a numerical regression.
    """
    import application_screen as screen

    reference_work = (-2.3591191532594298e-5, -1.4550978405411229e-5)
    reference_temperature = (-0.9787031840714278, 0.5475705524377261)
    frozen = output / "frozen"
    screen.freeze(frozen, 2, SEED, 2)
    passed = True
    for ranks in CHARGE_LAYOUTS:
        case = output / f"comoving-{ranks}r"
        start = time.monotonic()
        try:
            code = screen.run_case(executable, frozen / "predictions.json", "smoke-moving",
                                   case, ranks, launcher, None, full_orbit=True, comoving_current=True)
            if code:
                raise ValueError(mpi_error(case, code))
            checks = screen.score_run(case)
            work, variance = {}, {}
            with (case / "stdout.log").open() as log:
                for line in log:
                    fields = line.split()
                    if not fields or fields[0] not in ("ECSIM_COMOVING_WORK", "SW1_ORBIT_VARIANCE"):
                        continue
                    target = work if fields[0] == "ECSIM_COMOVING_WORK" else variance
                    step = int(fields[1])
                    if len(fields) != 4 or step in target:
                        raise ValueError("malformed or duplicate full-orbit diagnostic")
                    target[step] = tuple(map(float, fields[2:]))
                    if not all(map(math.isfinite, target[step])):
                        raise ValueError("nonfinite full-orbit diagnostic")
            if set(work) != {1, 2} or set(variance) != {0, 1, 2} or min(variance[0]) <= 0:
                raise ValueError("incomplete full-orbit current or temperature history")
            work_error = max(max(abs(work[i][0] - reference_work[i-1]),
                                 abs(work[i][1] - sum(reference_work[:i]))) for i in (1, 2))
            temperature = [100*(v/v0 - 1) for v, v0 in zip(variance[2], variance[0])]
            temperature_error = max(abs(a-b) for a,b in zip(temperature, reference_temperature))
            status = ("PASS" if checks["startup_and_solve_status"] == "PASS" and work_error <= 1e-9
                      and temperature_error <= 1e-5 else "FAIL")
            reason = f"work error {work_error:.3e}, temperature error {temperature_error:.3e} percentage points"
            screen.write_json(case / "result.json", dict(status=status, work_error=work_error,
                              temperature_percent=temperature, temperature_error=temperature_error,
                              startup_and_solve_status=checks["startup_and_solve_status"], errors=checks["errors"]))
        except (OSError, ValueError, KeyError, IndexError) as exc:
            status, reason = "ERROR", str(exc)
        report(receipt, f"SW-1 full-orbit comoving current {ranks}r", status, stage="check", reason=reason,
               log=case, duration=time.monotonic() - start)
        passed = passed and status == "PASS"
    return passed


def check_advective(executable, output, launcher, receipt):
    """Check the first Maxwell solve with the campaign's frozen cold oracles.

    Opposite charge seeds isolate transported charge from the neutral common
    drift: J_odd=(J(+epsilon)-J(-epsilon))/2. The two signed results use
    identical marker positions and velocities. Their number weights carry
    opposite perturbations, so the signal is compared directly with the
    reference time average of charge carried at U in the corner shape.
    The neutral shear gives a nonzero response to the peculiar-current
    smoother. These two measurements can detect either erasing the physical
    drift current or accidentally wiring the unmodified laboratory source.
    """
    from fo_sparse_current import run_case, save, score_pair

    passed = True
    for ranks in CHARGE_LAYOUTS:
        for shape in ("taper", "shear"):
            start = time.monotonic()
            directory = output / f"{shape}-{ranks}r"
            directory.mkdir()
            try:
                result = {}
                if shape == "taper":
                    positive, plus, units = run_case(executable, directory, ranks, "advective",
                        shape, "moving", 2, first_solve=True, assembly="NEW", launcher=launcher)
                    negative, minus, other_units = run_case(executable, directory, ranks, "advective",
                        shape, "moving", -2, first_solve=True, assembly="NEW", launcher=launcher)
                    if units != other_units:
                        raise ValueError("signed pair has inconsistent charge units")
                    result.update(positive=positive, negative=negative,
                                  transport=score_pair(plus, minus, shape, 2, units))
                else:
                    for arm in ("laboratory", "advective"):
                        row, _, _ = run_case(executable, directory, ranks, arm, shape, "moving", 0,
                            first_solve=True, assembly="NEW", launcher=launcher,
                            local_mesh_change=(arm == "advective" and ranks == 4))
                        result[arm] = row
                status = "PASS" if all(row["status"] == "PASS" for row in result.values()) else "FAIL"
                reason = ("signed edge and Fourier-mode flux" if shape == "taper"
                          else "shear current in each arm against independent first-solve RHS")
            except (OSError, ValueError, KeyError, IndexError) as exc:
                status, reason = "ERROR", str(exc)
            save(directory / "result.json", dict(status=status, reason=reason, checks=result))
            report(receipt, f"Full-orbit advective current {shape} {ranks}r", status, stage="check",
                   reason=reason, log=directory, duration=time.monotonic()-start)
            passed = passed and status == "PASS"
    return passed


def check_periodic_charge(executable, output, launcher, receipt):
    """Check independent centre charge on every cell, including all eight box corners.

    A net box sum can cancel opposite seam errors. The independent CIC scatter
    uses modular indices and includes both species. Two completed pushes also
    give a centred charge difference to compare with the divergence of the
    actual Maxwell update, including linear-solve and stored-field residuals.
    One rank exercises distinct local image objects. Four also require MPI.
    """
    import application_screen as screen
    import sw1_continuity
    import sw1_intrinsic
    frozen = output / "charge-frozen"
    screen.freeze(frozen, 2, SEED, 2)
    passed = True
    for ranks in CHARGE_LAYOUTS:
        case = output / f"periodic-charge-{ranks}r"
        start = time.monotonic()
        try:
            code = screen.run_case(executable, frozen / "predictions.json", "smoke-moving",
                                   case, ranks, launcher, None, intrinsic_moments=True, work_grid=True)
            if code:
                raise ValueError(mpi_error(case, code))
            intrinsic = sw1_intrinsic.score(case)
            screen.write_json(case / "intrinsic.json", intrinsic)
            if intrinsic["last_completed_step"] != 2:
                raise ValueError("charge regression requires both completed pushes")
            audit = sw1_continuity.analyze(case)
            screen.write_json(case / "continuity.json", audit)
            status = audit["status"]
            reason = (str(audit["failures"][:1]) if audit["failures"] else
                      "centre CIC, assembled current and two-push Gauss identity")
        except (OSError, ValueError, KeyError, IndexError) as exc:
            status, reason = "ERROR", str(exc)
        report(receipt, f"SW-1 periodic charge {ranks}r", status, stage="check", reason=reason,
               log=case, duration=time.monotonic() - start)
        passed = passed and status == "PASS"
    return passed


def report(receipt, test, status, *, reason="", stage="", log="", duration=None):
    # Append complete rows so the nightly can retain finished checks if the
    # runner reaches its outer time limit. The amps-results reader uses the
    # same shared format for other runners.
    with receipt.open("a") as stream:
        stream.write(json.dumps(dict(test=test, status=status, reason=reason, stage=stage,
                                     log=str(log), duration_s=duration)) + "\n")
    print(f"{test}  {status}  {reason}".rstrip(), flush=True)


def mpi_error(directory, code):
    # Preserve the actual AMPS guard in the dashboard as well as the raw
    # logs. A generic MPI abort message usually omits the physical cause.
    output = (directory / "stdout.log").read_text(errors="replace")
    match = re.search(r"AMPS: exit: [^\n]+?message=(.*?)(?:, species |\n|$)", output)
    if match:
        return f"AMPS exit {code}: {match[1]}"
    error = (directory / "stderr.log").read_text(errors="replace").strip().splitlines()
    return f"MPI exit {code}" + (f": {error[0]}" if error else "")


def check_filter_inputs(executable, output, launcher, receipt):
    """One real solve and push in each frame through each runtime operator.

    The periodic oracle directly convolves the FIR. The seam oracle sums
    partial cubes. The baseline reader verifies the selected arm, solver
    setting, independent residual and matched RHS/work at every step.
    """
    import sw1_baseline
    passed = True
    for arm, name in FILTER_INPUTS.items():
        case = output / f"filter-{name}"
        config = Path(__file__).resolve().parents[1] / "filters" / f"{name}.in"
        start = time.monotonic()
        try:
            code = sw1_baseline.run(case, executable, "screen", RANKS, launcher, 1, arm, 1,
                                    1.0, (45,), 1, True, config)
            score = json.loads((case / "result.json").read_text())
            if score["errors"] or len(score["runs"]) != 2:
                raise ValueError(f"incomplete filter witnesses: {score['errors']}")
            if any(r["returncode"] or r["last_completed_step"] != 1 for r in score["runs"].values()):
                raise ValueError("a moving or rest frame failed to complete its solve and push")
            status = "FAIL" if code else "PASS"
            reason = "independent residual exceeds 1e-12" if code else "moving and rest RHS, work and residual checked"
        except (OSError, ValueError, KeyError) as exc:
            status, reason = "ERROR", str(exc)
        report(receipt, f"SW-1 filter {name}", status, reason=reason, stage="check",
               log=case / "result.json", duration=time.monotonic() - start)
        passed = passed and status == "PASS"
    return passed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path, help="new directory for the packet, traces and nightly receipt")
    parser.add_argument("--launcher", default="mpiexec")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--comoving-only", action="store_true", help="run the two full-orbit current checks")
    modes.add_argument("--advective-only", action="store_true", help="check the full-orbit cold taper and shear")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir()
    receipt = output / "results.jsonl"
    if args.advective_only:
        missing = [module for module in ("numpy", "mpmath") if importlib.util.find_spec(module) is None]
        if shutil.which(args.launcher) is None:
            missing.append(args.launcher)
        if missing:
            for ranks in CHARGE_LAYOUTS:
                for shape in ("taper", "shear"):
                    report(receipt, f"Full-orbit advective current {shape} {ranks}r", "SKIPPED",
                           reason="missing " + ", ".join(missing))
            return 0
        return 0 if check_advective(args.executable.resolve(), output, args.launcher, receipt) else 1
    if importlib.util.find_spec("numpy") is None:
        report(receipt, "SW-1 Stage 0", "SKIPPED", reason="Python NumPy is required for the SW-1 oracle and scorer")
        return 0

    from numpy.linalg import LinAlgError

    import application_screen as screen
    import test_application_screen

    if args.comoving_only:
        if shutil.which(args.launcher) is None:
            for ranks in CHARGE_LAYOUTS:
                report(receipt, f"SW-1 full-orbit comoving current {ranks}r", "SKIPPED",
                       reason=f"MPI launcher {args.launcher} is unavailable")
            return 0
        return 0 if check_comoving(args.executable, output, args.launcher, receipt) else 1

    # Run the exact same stand-alone controls used during reference
    # development. Exercise the linked cases independently of their result
    # so that the two sets of evidence survive separately.
    start = time.monotonic()
    unit_log = output / "reference-tests.log"
    with unit_log.open("x") as stream:
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_application_screen)
        reference = unittest.TextTestRunner(stream=stream, verbosity=2).run(suite)
    reference_pass = reference.testsRun > 0 and reference.wasSuccessful() and not reference.skipped
    report(receipt, REFERENCE_TEST, "PASS" if reference_pass else "FAIL", log=unit_log, stage="check",
           reason=f"{reference.testsRun} unit checks executed", duration=time.monotonic() - start)

    cases = ("smoke-rest", "smoke-moving", *(f"wave-{name}" for name in screen.SEED_FACTORS))
    if shutil.which(args.launcher) is None:
        for test in (*cases, LINEARITY_TEST, *(f"SW-1 filter {name}" for name in FILTER_INPUTS.values()),
                     *(f"SW-1 periodic charge {r}r" for r in CHARGE_LAYOUTS)):
            report(receipt, test, "SKIPPED", reason=f"MPI launcher {args.launcher} is unavailable")
        return 0 if reference_pass else 1

    frozen = output / "frozen"
    try:
        screen.freeze(frozen, SMOKE_STEPS, SEED, WAVE_STEPS)
    except (OSError, ValueError, LinAlgError) as exc:
        report(receipt, "SW-1 Stage 0 case packet", "ERROR", stage="check", reason=str(exc))
        return 1
    predictions = frozen / "predictions.json"
    charge_pass = check_periodic_charge(args.executable.resolve(), output, args.launcher, receipt)
    filters_pass = check_filter_inputs(args.executable.resolve(), output, args.launcher, receipt)
    passed = {}
    for case in cases:
        start = time.monotonic()
        directory = output / case
        result = {"case": case, "startup_and_solve_status": "ERROR", "application_status": "ERROR"}
        stage = "run"
        try:
            code = screen.run_case(args.executable, predictions, case, directory, RANKS, args.launcher, None)
            if code:
                result["reason"] = mpi_error(directory, code)
            else:
                stage = "check"
                result = screen.score_run(directory)
        except (OSError, ValueError, KeyError, IndexError) as exc:
            result["reason"] = str(exc)
        if not directory.exists():
            directory.mkdir()
        score = directory / "result.json"
        screen.write_json(score, result)
        passed[case] = result["startup_and_solve_status"] == "PASS"
        report(receipt, case, result["startup_and_solve_status"], stage=stage,
               reason=result.get("reason") or ", ".join(result.get("violations", ())),
               log=score, duration=time.monotonic() - start)

    # Require all signs and magnitudes, including zero. A failed launch
    # already has its own failing row and leaves this comparison unscored.
    if not all(passed[case] for case in cases if case.startswith("wave-")):
        report(receipt, LINEARITY_TEST, "SKIPPED", reason="requires all five signed and zero wave startup/solve checks")
        return 1
    wave_score = output / "wave-linearity.json"
    start = time.monotonic()
    try:
        packet, _ = screen.read_packet(predictions, "wave-zero")
        wave = screen.wave_score(output, 1, WAVE_STEPS + 1, 1)
        limit = packet["validity"]["modal_linearity_relative"]
        # The zero baseline divided by the response and the fitted
        # physical poles remain diagnostics. Only the two signed-amplitude
        # symmetry checks are evaluated against the frozen linearity limit.
        metrics = wave["linearity"]
        linear = max(metrics["even_over_odd"], metrics["half_amplitude_difference"]) <= limit
        wave.update(linearity_status="PASS" if linear else "FAIL", linearity_limit=limit)
        screen.write_json(wave_score, wave)
        report(receipt, LINEARITY_TEST, wave["linearity_status"], stage="check", log=wave_score,
               reason=f"even/odd={metrics['even_over_odd']:.3g}, half-amplitude difference="
                      f"{metrics['half_amplitude_difference']:.3g}, limit={limit:g}. Physical fit is INCONCLUSIVE.",
               duration=time.monotonic() - start)
    except (OSError, ValueError, KeyError, IndexError, LinAlgError) as exc:
        report(receipt, LINEARITY_TEST, "ERROR", stage="check", reason=str(exc))
        return 1
    return 0 if reference_pass and charge_pass and filters_pass and all(passed.values()) and linear else 1


if __name__ == "__main__":
    raise SystemExit(main())
