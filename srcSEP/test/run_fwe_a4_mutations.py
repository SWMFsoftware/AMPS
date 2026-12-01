#!/usr/bin/env python3
"""Build each A4.10 private-cell mutation and require named FWE evidence."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import difflib
import hashlib
import json
import os
from pathlib import Path

from run_fwe_a3_mutations import detector_evidence, run_logged


ROOT = Path(__file__).resolve().parents[2]
UTIL = ROOT / "srcSEP/util"
COMMON = ROOT / "src/models/sep_common"
ENGINE = UTIL / "sep_finite_wave_a4_engine.cpp"
VALIDATION = UTIL / "sep_finite_wave_a4_validation.cpp"
PHYSICS = ROOT / "srcSEP/validation/physics"


# Each mutant targets one assumption of equations (2.3), (2.5) or
# the anchored time-change generator (2.7). Reports must state FAIL and
# identify the violated invariant; a compile failure or setup ERROR
# never provides evidence of scientific detection.
MUTATIONS = (
    ("K1-stale-shared-rates", "FWE20", ("test assertion", "unmodified_rerating_residual_and_deadline"),
     (("if (staged.control == Control::StaleSharedRates) {",
       "if (staged.control == Control::StaleSharedRates || staged.control == Control::None) {"),
      ("if (staged.control == Control::StaleSharedRates && staged.spectrum",
       "if ((staged.control == Control::StaleSharedRates || staged.control == Control::None) && staged.spectrum"))),
    ("K2-premature-mark", "FWE20", ("test assertion", "unmodified_selects_branch_at_expiry"),
     (("cell.control == Control::PrematureMark && particle.totalRatePerS > 0",
       "(cell.control == Control::PrematureMark || cell.control == Control::None) && particle.totalRatePerS > 0"),
      ("mark = staged.control == Control::PrematureMark ?",
       "mark = (staged.control == Control::PrematureMark || staged.control == Control::None) ?"))),
    ("K3-single-branch-clock", "FWE19", ("test assertion", "tree_joint_class_z_1"),
     (("particle.totalRatePerS = cell.control == Control::SingleBranchClock",
       "particle.totalRatePerS = (cell.control == Control::SingleBranchClock || cell.control == Control::None)"),)),
    ("K4-stale-other-orbit", "FWE20", ("test assertion", "unmodified_other_orbit_rate_relative_error"),
     (("if (cell.control == Control::StaleOtherOrbit) {",
       "if (cell.control == Control::StaleOtherOrbit || cell.control == Control::None) {"),
      ("if (staged.control == Control::StaleOtherOrbit) {",
       "if (staged.control == Control::StaleOtherOrbit || staged.control == Control::None) {"),
      ("if (config.control == Control::StaleOtherOrbit) {",
       "if (config.control == Control::StaleOtherOrbit || config.control == Control::None) {"))),
    ("K5-order-dependent-stream", "FWE21", ("test assertion", "replay_cuts_restart_and_permutation"),
     (("particle.streamKey = config.control == Control::OrderDependentRandom",
       "particle.streamKey = (config.control == Control::OrderDependentRandom || config.control == Control::None)"),)),
    ("K6-nontransactional-failure", "FWE23",
     ("test assertion", "waiting_particle_failure_names_key_and_full_rollback"),
     (("if (staged.control == Control::NonTransactional) cell =",
       "if (staged.control == Control::NonTransactional || staged.control == Control::None) cell ="),)),
    ("K7-branch-stop-absorbs-particle", "FWE21", ("test assertion", "live_particle_after_branch_stop"),
     (("staged.control == Control::StopAbsorbsParticle && firing.activity",
       "(staged.control == Control::StopAbsorbsParticle || staged.control == Control::None) && firing.activity"),)),
    # Rebuilding a chart updates zeta but the mutation leaves the old anchor
    # pitch attached to B. That violates W(zeta_anchor)=B before staging.
    ("other-orbit-anchor-not-rebased", "FWE17",
     ("kernel guard", "shared bin disagrees with its rebased budget"),
     (
         ("  const auto kind = BranchAt(branchIndex);",
          "  const auto kind = BranchAt(branchIndex);\n"
          "  const auto priorPitch = branch.wavePitch;"),
         ("    bin.anchorWavePitch = state.wavePitch;",
          "    bin.anchorWavePitch = rebuildOrbit && particle.eventIndex > 0"
          " ? priorPitch : state.wavePitch;"),
     )),
    # XOR one flips the direction within either propagation branch.
    ("swapped-direction-order", "FWE20", ("test assertion", "full_direction_mark_order"),
     (("return static_cast<Mark>(mark);", "return static_cast<Mark>(mark ^ 1U);"),)),
    # Publish the wrong sign of Delta C_other while leaving the kernel
    # guard intact. FWE17 must recover the signed invariant independently.
    ("wrong-other-invariant-sign", "FWE17",
     ("test assertion", "other_orbit_signed_invariant_error"),
     (("  if (staged.control == Control::StaleOtherOrbit) {",
       "  if (staged.control == Control::None && particle.input.enabled[otherIndex]) {\n"
       "    const long double dp = static_cast<long double>(particle.particle.parallelMomentumKgMPerS)\n"
       "        - oldParticle.parallelMomentumKgMPerS;\n"
       "    particle.branches[otherIndex].orbit.invariantJ = static_cast<double>(\n"
       "        oldOtherOrbit.invariantJ - 2 * firing.orbit.waveSpeedMPerS * dp);\n"
       "  }\n"
       "  if (staged.control == Control::StaleOtherOrbit) {"),)),
    # Repeat the actual branch preparation. The test must observe the
    # extra work even though rates and the reported waiting keys agree.
    ("double-firing-particle-rerating", "FWE20",
     ("test assertion", "unmodified_rerating_residual_and_deadline"),
     (("  particle.lastBranch = branchIndex;\n  IndexReaders(staged);",
       "  particle.lastBranch = branchIndex;\n"
       "  const auto duplicate = PrepareBranch(staged, particle, branchIndex, false);\n"
       "  if (!duplicate.ok()) return Failure(duplicate, Stage::FiringBranch, key, branch);\n"
       "  IndexReaders(staged);"),)),
    ("reset-equal-total-deadline", "FWE21", ("test assertion", "unchanged_rate_keeps_clock_bits"),
     (("  } else if (rate != clock.ratePerS) {",
       "  } else if (rate != clock.ratePerS || clock.anchorTimeS != time) {"),)),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new evidence directory")
    parser.add_argument("--jobs", type=int, default=4, help="parallel variant builds")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    flags = [os.environ.get("CXX", "c++"), "-std=c++11", "-Wall", "-Wextra",
             "-Wpedantic", "-Werror", "-O1", "-g", "-DSRCSEP_FWE_A4_TESTS",
             f'-DSRCSEP_FWE_W1_SOURCE_DIR="{PHYSICS}"', f"-I{ROOT}", f"-I{UTIL}"]
    sources = [UTIL / f"{name}.cpp" for name in (
        "sep_finite_wave_jump", "sep_finite_wave_harness", "sep_finite_wave_reference",
        "sep_finite_wave_validation", "sep_finite_wave_jump_validation",
        "sep_finite_wave_identity_validation", "sep_resonant_collision")]
    sources += [VALIDATION, COMMON / "sep_transport_common.cpp",
                COMMON / "sep_test_registry.cpp", ROOT / "srcSEP/test/test_finite_wave_energy.cpp"]
    original = ENGINE.read_text()
    headers = sorted(UTIL.glob("sep_finite_wave*.h")) + [UTIL / "sep_resonant_collision.h"]
    references = [PHYSICS / name for name in
                  ("a4_routine_reference.json", "freeze_a4_shared_waves.py", "a4_shared_waves_reference.py")]
    manifest = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                for p in (*sources, ENGINE, *headers, *references)}
    (output / "source-sha256.json").write_text(json.dumps(manifest, indent=2) + "\n")

    def compile_common(source):
        target = output / f"{source.stem}.o"
        if run_logged([*flags, "-c", source, "-o", target], target.with_suffix(".log")):
            raise RuntimeError(f"common source did not build: {source}")
        return target

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        objects = list(pool.map(compile_common, sources))

    def execute(name, candidate, ids, verdict, detector=None):
        directory = output / name
        directory.mkdir()
        source = directory / ENGINE.name
        source.write_text(candidate)
        change = difflib.unified_diff(original.splitlines(keepends=True),
                                      candidate.splitlines(keepends=True),
                                      fromfile=str(ENGINE), tofile=str(source))
        (directory / "mutation.patch").write_text("".join(change))
        executable = directory / "fwe"
        if run_logged([*flags, source, *objects, "-o", executable], directory / "build.log"):
            return {"name": name, "detected": False, "reason": "BUILD ERROR"}
        code = run_logged([executable, directory, *ids], directory / "run.log")
        try:
            rows = json.loads((directory / "results.json").read_text())["results"]
            statuses = {row["id"]: row["status"] for row in rows}
        except (OSError, ValueError, TypeError, KeyError):
            return {"name": name, "detected": False, "reason": "INVALID OR MISSING REPORT", "exit": code}
        evidence = detector_evidence(rows[0], detector) if detector and len(rows) == 1 else None
        # Some variants, in particular a stale anchor, can trip a kernel
        # check earlier than the predicted test metric. Preserve that
        # precise guard in the report instead of accepting every FAIL.
        if name == "other-orbit-anchor-not-rebased" and len(rows) == 1 and evidence is None:
            evidence = detector_evidence(rows[0], ("test assertion",
                                                   "rebuilt_other_orbit_keeps_the_exact_shared_anchor"))
        valid = (statuses == dict.fromkeys(ids, verdict) and len(rows) == len(ids)
                 and code == (1 if verdict == "FAIL" else 0)
                 and (detector is None or evidence is not None))
        return {"name": name, "detected": valid, "test_status": statuses, "exit": code,
                "evidence": evidence or ""}

    ids = sorted({row[1] for row in MUTATIONS})
    baseline = execute("unmutated", original, ids, "PASS")
    print(json.dumps(baseline), flush=True)
    if not baseline["detected"]:
        (output / "summary.json").write_text(json.dumps([baseline], indent=2) + "\n")
        return 1

    def run_variant(row):
        name, identity, detector, changes = row
        candidate = original
        for old, new in changes:
            if candidate.count(old) != 1:
                return {"name": name, "detected": False, "reason": "NO UNIQUE MUTATION ANCHOR"}
            candidate = candidate.replace(old, new)
        return execute(name, candidate, [identity], "FAIL", detector)

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        variants = list(pool.map(run_variant, MUTATIONS))
    (output / "summary.json").write_text(json.dumps([baseline, *variants], indent=2) + "\n")
    for variant in variants:
        print(json.dumps(variant), flush=True)
    return 0 if all(row["detected"] for row in variants) else 1


if __name__ == "__main__":
    raise SystemExit(main())
