"""Build and score the 64-minute controlled particle continuation."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time

from detector_response import EnergyPitchGrid, count_rate


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
TOLERANCE = 1.e-10


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def relative(left, right):
    """Use the larger absolute operand as the scale, including exact zeros."""
    scale = max(abs(left), abs(right))
    return abs(left - right) / scale if scale else 0.


def vector_error(first, second, combined):
    """Compare superposition in the L1 norm without dividing by tiny bins."""
    if not (len(first) == len(second) == len(combined)):
        raise ValueError("mismatched branch output dimensions")
    error = math.fsum(abs((x + y) - z) for x, y, z in zip(first, second, combined))
    scale = math.fsum(abs(x) for x in combined)
    return error / scale if scale else (0. if not error else math.inf)


def read_state(path):
    identity, epoch, ledger, density, partial, fluence, inventory, *extra = (
        path.read_text().splitlines())
    values = {"identity": identity, "epoch_s": int(epoch), **{
        key: [float(x) for x in row.split()] for key, row in
        (("ledger", ledger), ("density", density), ("partial", partial),
         ("fluence", fluence), ("inventory", inventory))}}
    if extra:
        values["coverage"] = [float(x) for x in extra[0].split()]
    return values


def balance(state):
    """Reconcile number and energy with an independent inventory census."""
    (seeds, spatial, momentum, seed_j, shock_j, spatial_j, momentum_j,
     *smooth) = state["ledger"]
    smooth_j, smooth_exit, smooth_exit_j = smooth or (0., 0., 0.)
    count, kinetic_j = state["inventory"]
    return max(relative(seeds, math.fsum((count, spatial, momentum, smooth_exit))),
               relative(seed_j + shock_j + max(0., smooth_j),
                        math.fsum((kinetic_j, spatial_j, momentum_j, smooth_exit_j,
                                   max(0., -smooth_j)))))


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def detector_readback(state):
    """Fold time-integrated isotropic density through a controlled detector.

    The measurement model has area 2 cm² for pitch cosine μ in [0,1]
    and accepts representative energy bins 2 through 6. Use 2π dμ,
    speed at the geometric momentum centre and m⁻² to cm⁻² conversion.
    The live interval is the full supported window, including its last
    unfinished nominal exposure. An independent number/area calculation
    verifies the units and angular and energy normalization.
    """
    rest_j = 1.67262192369e-27 * 299792458.**2
    momentum = [1.e-21 * 2.**(j/4.) for j in range(25)]
    pc = [p*299792458. for p in momentum]
    energy_mev = tuple(p*p/(math.hypot(p, rest_j)+rest_j)/1.602176634e-13 for p in pc)
    speed = [p*299792458./math.hypot(p, rest_j)
             for p in (math.sqrt(a*b) for a, b in zip(pc, pc[1:]))]
    bins = len(speed)
    band = "manufactured comoving detector proton pitch axis"
    pitch = (-1., 0., 1.)
    acceptance = EnergyPitchGrid(energy_mev, pitch, tuple(
        (0., 2. if 2 <= j <= 6 else 0.) for j in range(bins)), band)
    observed, oracle = [], []
    for side in range(2):
        start = side*bins
        exposure = math.fsum(state["coverage"][side::2])
        fluence = [math.fsum((a, b)) for a, b in zip(
            state["partial"][start:start+bins], state["fluence"][start:start+bins])]
        if not exposure:
            require(not any(fluence), "fluence without detector coverage")
            observed.append(0.)
            oracle.append(0.)
            continue
        directional_intensity = [
            f*v*1.e-4/(4*math.pi*exposure*(hi-lo))
            for f, v, lo, hi in zip(fluence, speed, energy_mev, energy_mev[1:])]
        grid = EnergyPitchGrid(energy_mev, pitch, tuple((j, j) for j in directional_intensity),
                               band)
        observed.append(exposure*count_rate(grid, acceptance))
        # The accepting hemisphere contributes one half of the 4π
        # isotropic integral. Multiplication by 2 cm² cancels that half.
        oracle.append(1.e-4*math.fsum(speed[j]*fluence[j] for j in range(2, 7)))
    return observed, max(relative(a, b) for a, b in zip(observed, oracle))


def run_resolution(out, binary, step, run, curved=False):
    driver = [binary, "--curved"] if curved else [binary]
    case = out / f"step-{step}s"
    case.mkdir()
    prefix = case / "prefix.txt"
    run(f"prefix-{step}", [*driver, "prefix", step, "R2", prefix])
    before = read_state(prefix)
    sha = digest(prefix)
    require(before["epoch_s"] == 90 and any(before["partial"]) and not any(before["fluence"]),
            "checkpoint must retain a nonempty partial exposure")
    branches = {}
    for arm in (("R0", "R1", "R2", "fresh", "reassembled") if curved
                else ("R0", "R1", "R2", "fresh")):
        resumed = case / f"{arm}.txt"
        direct = case / f"{arm}-direct.txt"
        run(f"{arm}-resume-{step}", [*driver, "resume", step, arm, resumed, prefix])
        # Each branch restarts in a fresh process. The direct run derives
        # the same prefix entirely in memory with no restart-specific path.
        run(f"{arm}-direct-{step}", [*driver, "direct", step, arm, direct])
        require(digest(resumed) == digest(direct), f"{arm} changed on restart")
        require(digest(prefix) == sha, "a continuation changed the common prefix")
        branches[arm] = read_state(resumed)
    rejected = case / "incompatible.txt"
    other_step = 15 if step == 30 else 30
    run(f"wrong-step-{step}", [*driver, "resume", other_step, "R2", rejected, prefix],
        refuse="checkpoint tube or configuration changed")
    require(not rejected.exists(), "incompatible checkpoint published output")
    broken = case / "truncated-prefix.txt"
    broken.write_text("\n".join(prefix.read_text().splitlines()[:-2]) + "\n")
    run(f"truncated-{step}", [*driver, "resume", step, "R2", rejected, broken],
        refuse="invalid checkpoint operand")
    require(not rejected.exists(), "truncated checkpoint published output")

    # The seed law is constant, so integrating it over the duration is
    # independent of either the transport solver or the restart. R0 must
    # preserve the prefix work while R1 adds work without adding seeds.
    r0, r1, r2, fresh = (branches[arm] for arm in ("R0", "R1", "R2", "fresh"))
    previous_seeds = 90 * 1.e5
    new_seeds = 64 * 60 * 1.e5
    require(before["ledger"][0] == previous_seeds and
            r0["ledger"][0] == previous_seeds and r1["ledger"][0] == previous_seeds and
            r2["ledger"][0] == previous_seeds + new_seeds and fresh["ledger"][0] == new_seeds,
            "prefix seed rate or branch source switch changed")
    require(r0["ledger"][4] == before["ledger"][4] and
            r1["ledger"][4] > r0["ledger"][4] and r2["ledger"][4] > r1["ledger"][4],
            "post-join acceleration intervention missing")
    require(all(state["epoch_s"] == 3930 and all(n >= 0 for n in state["density"])
                for state in branches.values()), "invalid end state")
    linear = ("ledger", "density", "inventory")
    errors = {key: vector_error(r1[key], fresh[key], r2[key])
              for key in (linear if curved else (*linear, "partial", "fluence"))}
    budget_error = max(balance(state) for state in branches.values())
    observation, limiter_residual = {}, {}
    if curved:
        require(all(state["ledger"][7] < 0 and state["ledger"][8] > 0
                    for state in branches.values()), "evolving volume lost smooth cooling or escape")
        counts = {}
        for arm, state in branches.items():
            lower = math.fsum(state["coverage"][::2])
            upper = math.fsum(state["coverage"][1::2])
            completed = math.fsum(state["coverage"][:2])
            prefix_time = 90 if arm=="fresh" else 0
            # Absolute passage is fixed analytically by the relative
            # detector and shock velocities. R0 retains 90 s of prefix
            # counted upstream and uses its undivided smooth sampler after.
            expected_upper = (90 if arm=="R0" else 653.25-prefix_time)
            require(relative(upper, expected_upper)<1.e-10 and
                    relative(lower+upper, 3930-prefix_time)<1.e-10 and
                    relative(completed, 3900-prefix_time)<1.e-10,
                    f"{arm} changed the analytic support and passage timing")
            counts[arm], error = detector_readback(state)
            require(error < TOLERANCE, "controlled count-response units or normalization changed")
            require(math.fsum(counts[arm]) > 0., "missing supported predicted counts")
            observation[arm] = {"lower_seconds": lower, "upper_seconds": upper,
                                "counts_by_radius_side": counts[arm], "count_error": error}
        # Nonlinear limiting can change separate spatial reconstructions
        # despite additive densities. Apply the same observation operator
        # once to the sum of the independently propagated cohorts. Keep the
        # separately limited result as a measured observation diagnostic.
        for key in ("partial", "fluence"):
            errors[key] = vector_error(
                branches["reassembled"][key], [0.]*len(r2[key]), r2[key])
            limiter_residual[key] = vector_error(r1[key], fresh[key], r2[key])
        errors["detector_count"] = vector_error(counts["reassembled"], (0., 0.), counts["R2"])
        limiter_residual["detector_count"] = vector_error(counts["R1"], counts["fresh"], counts["R2"])
    require(max(*errors.values(), budget_error) <= TOLERANCE, "closure or cohort addition failed")
    return {"step_s": step, "checkpoint": str(prefix), "checkpoint_sha256": sha,
            "checkpoint_seconds": before["epoch_s"], "unfinished_exposure_s": 90,
            "branch_end_s": r2["epoch_s"], "max_budget_relative": budget_error,
            "additivity_relative": errors,
            "detector": observation,
            "separate_reconstruction_residual_relative": limiter_residual,
            "arms": {arm: {key: state[key] for key in ("ledger", "inventory", "partial", "fluence")}
                     for arm, state in branches.items()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sanitize", action="store_true")
    parser.add_argument("--curved", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    cxx = os.environ.get("CXX", "c++")
    binary = out / "particle-branches"
    model = ROOT / "src/models"
    sources = [HERE / "check_particle_branches.cpp",
               model / "sep_coronal_cme/src/matched_shock_transport.cpp"]
    flags = ["-std=c++17", "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-O2",
             "-I", model / "sep_common", "-I", model / "sep_coronal_cme/include"]
    if args.sanitize:
        flags += ["-fsanitize=address,undefined", "-fno-omit-frame-pointer", "-fno-pie", "-no-pie"]
    env = dict(os.environ, ASAN_OPTIONS="detect_leaks=0", UBSAN_OPTIONS="halt_on_error=1")
    receipt = {"schema": "bastille-controlled-particle-branches-v1",
               "kind": "synthetic-transport-verification",
               "tube": "curved-homologous" if args.curved else "planar-fixed",
               "physical_continuation": "SKIP", "tolerance": TOLERANCE,
               "source_revision": subprocess.check_output(
                   ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
               "compiler": subprocess.check_output([cxx, "--version"], text=True).splitlines()[0],
               "status": "ERROR", "runs": {}}

    def run(name, args, refuse=None):
        command = list(map(str, args))
        log = out / (name + ".log")
        start = time.monotonic()
        with log.open("w") as stream:
            result = subprocess.run(command, cwd=ROOT, env=env, stdout=stream,
                                    stderr=subprocess.STDOUT, timeout=120)
        receipt["runs"][name] = {"command": command, "exit": result.returncode,
                                 "wall_s": time.monotonic()-start, "log_sha256": digest(log)}
        if refuse:
            require(result.returncode == 1 and log.read_text().strip() == refuse,
                    f"{name}: expected controlled refusal")
        elif result.returncode:
            raise RuntimeError(f"{name}: exit {result.returncode}, see {log}")

    try:
        # Record the full checkout dependency closure used by the compiler.
        paths = {Path(__file__).resolve(), HERE / "detector_response.py"}
        for index, source in enumerate(sources):
            dependencies = out / f"source-{index}.d"
            run(f"dependencies-{index}", [cxx, *flags, "-MM", "-MF", dependencies, source])
            body = dependencies.read_text().replace("\\\n", " ").split(":", 1)[1]
            paths.update((ROOT / token).resolve() for token in body.split())
        receipt["sources_sha256"] = {str(p.relative_to(ROOT)): digest(p) for p in sorted(paths)}
        run("build", [cxx, *flags, *sources, "-o", binary])
        receipt["executable_sha256"] = digest(binary)
        if args.curved:
            run("observer-analytic", [binary, "--curved", "observer"])
            observer = (out/"observer-analytic.log").read_text().strip()
            require(observer.startswith("[BDAY-CURVED-BRANCH03] PASS "),
                    "analytic observer evidence missing")
            receipt["observer_analytic"] = observer
        receipt["resolutions"] = [run_resolution(out, binary, dt, run, args.curved)
                                  for dt in (30, 15)]
        if any(digest(ROOT / name) != sha for name, sha in receipt["sources_sha256"].items()):
            raise RuntimeError("source changed during the verification run")
        receipt["status"] = "PASS"
    except AssertionError as error:
        receipt["status"] = "FAIL"
        receipt["reason"] = str(error)
        print(f"branch verification failed: {error}")
        return 1
    finally:
        (out / "receipt.json").write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    case_prefix = "BDAY-CURVED-BRANCH" if args.curved else "BDAY-BRANCH"
    for report, case_id in zip(receipt["resolutions"], (case_prefix+"01", case_prefix+"02")):
        print(f"[{case_id}] PASS step_s={report['step_s']} "
              f"max_budget_relative={report['max_budget_relative']:.6g} "
              f"max_additivity_relative={max(report['additivity_relative'].values()):.6g}")
    if args.curved:
        print(receipt["observer_analytic"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
