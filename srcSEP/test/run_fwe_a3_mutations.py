#!/usr/bin/env python3
"""Run the A3.9 one-defect kernel variants in isolated build directories."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import difflib
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[2]
UTIL = ROOT / "srcSEP/util"
KERNEL = UTIL / "sep_finite_wave_jump.cpp"
COMMON = ROOT / "src/models/sep_common"

# Each mutant replaces exactly one source fragment. A stale anchor is
# an infrastructure failure, so a test cannot claim detection of a mutant
# that never built or never ran the intended faulty branch. Each variant
# declares one detector: a failed numerical assertion from the report or the
# diagnostic of a kernel guard that rejected the input to the assertion.
MUTATIONS = (
    ("swap-edge-lengths", "FWE12",
     ("test assertion", "F5_h64_rate_relative_error"),
     "const long double hMinus = minusGeometry.distance;\n"
     "    const long double hPlus = plusGeometry.distance;",
     "const bool swap = sides.atEdge && minusActive && plusActive;\n"
     "    const long double hMinus = swap ? plusGeometry.distance : minusGeometry.distance;\n"
     "    const long double hPlus = swap ? minusGeometry.distance : plusGeometry.distance;"),
    ("swap-edge-diffusions", "FWE12",
     ("test assertion", "F1_h64_rate_relative_error"),
     "const auto& minus = result.minusCoefficients;\n  const auto& plus = result.plusCoefficients;",
     "const bool swap = sides.atEdge && minusActive && plusActive;\n"
     "  const auto& minus = swap ? result.plusCoefficients : result.minusCoefficients;\n"
     "  const auto& plus = swap ? result.minusCoefficients : result.plusCoefficients;"),
    ("omit-edge-beta", "FWE12",
     ("test assertion", "F1_h64_rate_relative_error"),
     "const long double minusNumerator = std::fma(-minus.drift, hPlus, 2 * minus.diffusion);\n"
     "    const long double plusNumerator = std::fma(plus.drift, hMinus, 2 * plus.diffusion);",
     "const long double minusNumerator = std::fma(sides.atEdge ? 0 : -minus.drift, hPlus,"
     " 2 * minus.diffusion);\n"
     "    const long double plusNumerator = std::fma(sides.atEdge ? 0 : plus.drift, hMinus,"
     " 2 * plus.diffusion);"),
    # A4 (88df521) routed this call through the shared-budget choice. The
    # nudge stays on the private (budget == nullptr) path the A3 fixtures use.
    ("cross-the-bin-edge", "FWE14",
     ("kernel guard", "prospective wave debit leaves its traversed bin"),
     "const auto status = budget ? ChooseSharedTarget(view, source, *budget, h, plus, *target) :\n"
     "      ChooseTarget(view, source, energyJ, h, plus, target);\n"
     "  if (!status.ok()) return status;",
     "const auto status = budget ? ChooseSharedTarget(view, source, *budget, h, plus, *target) :\n"
     "      ChooseTarget(view, source, energyJ, h, plus, target);\n"
     "  if (!status.ok()) return status;\n"
     "  if (!budget && !target->depletion && target->pitch == "
     "(plus ? view.upperWavePitch : view.lowerWavePitch)) {\n"
     "    target->pitch = std::nextafter(target->pitch, plus ? 1.0 : -1.0);\n"
     "    target->distance = std::fabs(static_cast<long double>(target->pitch) - source.wavePitch);\n"
     "  }"),
    ("debit-departure-bin", "FWE14",
     ("kernel guard", "prospective wave debit leaves its traversed bin"),
     "const bool wrongDebit = sides.atEdge && minusActive && plusActive &&\n"
     "      context.settings.control == InterfaceControl::DepartureBin;",
     "const bool wrongDebit = sides.atEdge && minusActive && plusActive;"),
    ("edge-power-from-wrong-bin", "FWE12",
     ("test assertion", "F1_h64_rate_relative_error"),
     "result.status = ComputeCoefficients(plusView, plusSource, &result.plusCoefficients);",
     "auto plusRateSource = plusSource;\n"
     "      if (minusActive) plusRateSource.magneticEnergyJ = minusSource.magneticEnergyJ;\n"
     "      result.status = ComputeCoefficients(plusView, plusRateSource, &result.plusCoefficients);"),
    ("edge-rates-times-gamma", "FWE12",
     ("test assertion", "F1_h64_rate_relative_error"),
     "const long double timeFactor = sticky ? 2 : 1;",
     "const long double timeFactor = (sticky ? 2.0L : 1.0L) / context.orbit.waveGamma;"),
    ("reflecting-stale-outward-step", "FWE12",
     ("test assertion", "F3_h64_rate_relative_error"),
     "const long double width = hMinus + hPlus;\n"
     "        const bool sticky",
     "const long double width = hMinus + hPlus + ((!minusActive || !plusActive) ? h : 0);\n"
     "        const bool sticky"),
    ("recompute-one-canonical-edge", "FWE14",
     ("kernel guard", "consecutive mapped bins disagree on their canonical edge"),
     "geometry.upperWavePitch = interval.upperWavePitch;",
     "geometry.upperWavePitch = bin == 1 ? std::nextafter(interval.upperWavePitch, 1.0)"
     " : interval.upperWavePitch;"),
    ("draw-at-absorbing-edge", "FWE15",
     ("test assertion", "exhausted_interface_pauses_without_draw"),
     "const auto prepared = PrepareMultiBinStep(context, state);\n  result.status = prepared.status;",
     "const auto prepared = PrepareMultiBinStep(context, state);\n  result.status = prepared.status;\n"
     "  if (prepared.status.code == JumpCode::Absorbing && std::isfinite(cutoffS)) {\n"
     "    auto changedRandom = random;\n"
     "    (void)DrawDepth(&changedRandom);\n"
     "    result.random = changedRandom.SaveState();\n"
     "  }"),
    ("negative-pitch-positive-drift-sign", "FWE12",
     ("test assertion", "F6_h64_rate_relative_error"),
     "-std::copysign(1.0L, pitch) * (1 + pitch * pitch)",
     "-1.0L * (1 + pitch * pitch)"),
    # Fail immediately at an edge where Eq. 4.1 gives a negative prospective
    # rate. The two-halving fixture must instead rebuild the target distances
    # at h/4 and obtain valid one-sided rates. Already-positive edge rows and
    # the interior halving branch retain their normal behavior.
    ("disable-edge-halving", "FWE15",
     ("test assertion", "edge_halving_two_pass"),
     "if (halvings == context.settings.maximumHalvings ||\n"
     "        !std::isfinite(minusNumerator) || !std::isfinite(plusNumerator)) {",
     "if (sides.atEdge || halvings == context.settings.maximumHalvings ||\n"
     "        !std::isfinite(minusNumerator) || !std::isfinite(plusNumerator)) {"),
)


def run_logged(command, path):
    with path.open("w") as output:
        output.write(repr([str(arg) for arg in command]) + "\n")
        output.flush()
        return subprocess.run(command, stdout=output, stderr=subprocess.STDOUT).returncode


def detector_evidence(row, detector):
    kind, expected = detector
    if kind == "kernel guard":
        # Reconstructing one edge is rejected before a candidate can reach
        # the partition oracle. Require that exact diagnostic in the verdict.
        message = row.get("message", "")
        return f"{kind}: {message}" if expected in message else None

    # A callback can emit several failures for one defect. Require the named
    # invariant to violate its own established bound.
    for metric in row.get("metrics", []):
        if metric["name"] != expected:
            continue
        value, limit, comparison = metric["value"], metric["tolerance"], metric["comparison"]
        if value is None or limit is None or not (math.isfinite(value) and math.isfinite(limit)):
            return None
        if (comparison == "<=" and value > limit) or (comparison == ">=" and value < limit):
            return f"{kind}: {expected} ({value:.17g} violates {comparison} {limit:.17g})"
    return None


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
             "-Wpedantic", "-Werror", "-O1", "-g", "-DSRCSEP_FWE_KERNEL_TESTS",
             f"-I{ROOT}", f"-I{UTIL}"]
    sources = [UTIL / f"{name}.cpp" for name in (
        "sep_finite_wave_reference", "sep_finite_wave_harness", "sep_finite_wave_validation",
        "sep_resonant_collision", "sep_finite_wave_jump_validation",
        "sep_finite_wave_identity_validation", "sep_finite_wave_a3_reference",
        "sep_finite_wave_a3_validation")]
    sources += [COMMON / "sep_transport_common.cpp", COMMON / "sep_test_registry.cpp",
                ROOT / "srcSEP/test/test_finite_wave_energy.cpp"]
    original = KERNEL.read_text()
    headers = sorted(UTIL.glob("sep_finite_wave*.h")) + [UTIL / "sep_resonant_collision.h"]
    source_manifest = {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                       for path in [*sources, KERNEL, *headers]}
    (output / "source-sha256.json").write_text(json.dumps(source_manifest, indent=2) + "\n")

    def compile_common(source):
        target = output / f"{source.stem}.o"
        if run_logged([*flags, "-c", source, "-o", target], target.with_suffix(".log")):
            raise RuntimeError(f"common source did not build: {source}")
        return target

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        objects = list(pool.map(compile_common, sources))

    def execute(name, text, identities, expected, detector=None):
        directory = output / name
        directory.mkdir()
        source = directory / KERNEL.name
        source.write_text(text)
        (directory / "mutation.patch").write_text("".join(difflib.unified_diff(
            original.splitlines(keepends=True), text.splitlines(keepends=True),
            fromfile=str(KERNEL), tofile=str(source))))
        executable = directory / "fwe"
        if run_logged([*flags, source, *objects, "-o", executable], directory / "build.log"):
            return name, "BUILD ERROR", False
        code = run_logged([executable, directory, *identities], directory / "run.log")
        report = directory / "results.json"
        if not report.is_file():
            return name, f"NO REPORT, exit {code}", False
        try:
            rows = json.loads(report.read_text())["results"]
            results = {row["id"]: row["status"] for row in rows}
        except (OSError, ValueError, TypeError, KeyError):
            return name, f"INVALID REPORT, exit {code}", False
        correct = len(rows) == len(identities) and results == dict.fromkeys(identities, expected)
        expected_code = 1 if expected == "FAIL" else 0
        summary = f"{results}, exit {code}"
        if not correct or code != expected_code:
            return name, summary, False
        if detector is not None:
            evidence = detector_evidence(rows[0], detector)
            if evidence is None:
                return name, f"{summary}, missing {detector[0]}: {detector[1]}", False
            summary += f", detected by {evidence}"
        return name, summary, True

    def write_summary(outcomes):
        # Machine-readable copy of the printed verdicts for the nightly
        # orchestrator (step fwe-a3-mutations). "detected" is True for the
        # unmutated baseline when it PASSes and for a variant only when its
        # declared detector produced the expected FAIL.
        rows = [{"name": name, "summary": summary, "detected": correct}
                for name, summary, correct in outcomes]
        (output / "summary.json").write_text(json.dumps(rows, indent=2) + "\n")

    baseline = execute("unmutated", original, sorted({row[1] for row in MUTATIONS}), "PASS")
    print(f"{baseline[0]} {baseline[1]}", flush=True)
    if not baseline[2]:
        write_summary([baseline])
        return 1

    def mutant(item):
        name, identity, detector, old, new = item
        if original.count(old) != 1:
            return name, "NO UNIQUE MUTATION ANCHOR", False
        return execute(name, original.replace(old, new), [identity], "FAIL", detector)

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        outcomes = list(pool.map(mutant, MUTATIONS))
    for name, summary, correct in outcomes:
        print(f"{name} {summary}{'' if correct else ' (expected FAIL from the declared detector)'}")
    write_summary([baseline, *outcomes])
    return 0 if all(row[2] for row in outcomes) else 1


if __name__ == "__main__":
    raise SystemExit(main())
