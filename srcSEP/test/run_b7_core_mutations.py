#!/usr/bin/env python3
"""Build isolated one-defect variants of the legacy B7 wave-transport core."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import difflib
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[2]
UTIL = ROOT / "srcSEP/util"
COMMON = ROOT / "src/models/sep_common"
KERNEL = UTIL / "sep_turbulence_core.cpp"
SOURCES = [
    COMMON / "sep_transport_common.cpp",
    COMMON / "sep_test_registry.cpp",
    UTIL / "sep_focused_transport_core.cpp",
    UTIL / "sep_focused_transport_mfp_core.cpp",
    UTIL / "sep_turbulence_validation.cpp",
    ROOT / "srcSEP/test/step11/test_turbulence.cpp",
]

# Each edit changes a single physical or numerical rule. In particular the
# centered weights sum to one with either denominator. A total-energy check
# alone would let the old edge-to-edge projection pass.
MUTATIONS = (
    ("edge-based-projection", ("initial centered projection", "empty branch refill",
                               "centered boundary input"),
     "                                    (config.spectralBins - 1);",
     "                                    config.spectralBins;"),
    # Emulate the terminal remainder for an unchanged spectrum. Rounding
    # the branch total erases a small, individually representable tail.
    ("rewrite-identity-tail", ("authoritative spectral identity",),
     "  if (requested == static_cast<double>(oldTotal)) return;",
     "  if (requested == static_cast<double>(oldTotal)) {\n"
     "    const std::size_t last = offset + config.spectralBins - 1;\n"
     "    cell->spectralEnergyJ[last] =\n"
     "        requested - static_cast<double>(oldTotal - cell->spectralEnergyJ[last]);\n"
     "    return;\n"
     "  }"),
    # Restore the legacy final-bin remainder during a real rescale. The
    # resulting tiny, nonphysical energy in an empty last bin fails even
    # when the apparent branch energy remains exactly conserved.
    ("remainder-in-empty-bin", ("shape-preserving nonzero rescale",),
     "  long double assigned = 0.0L;\n"
     "  for (std::size_t k = 0; k < config.spectralBins; ++k) {\n"
     "    double& energy = cell->spectralEnergyJ[offset + k];\n"
     "    energy = static_cast<double>((energy / oldTotal) * requested);\n"
     "    assigned += energy;\n"
     "  }\n"
     "  branch = static_cast<double>(assigned);",
     "  const double scale = requested / static_cast<double>(oldTotal);\n"
     "  long double assigned = 0.0L;\n"
     "  for (std::size_t k = 0; k + 1 < config.spectralBins; ++k) {\n"
     "    double& energy = cell->spectralEnergyJ[offset + k];\n"
     "    energy *= scale;\n"
     "    assigned += energy;\n"
     "  }\n"
     "  cell->spectralEnergyJ[offset + config.spectralBins - 1] =\n"
     "      std::max(0.0, requested - static_cast<double>(assigned));"),
    # Incoming energy is a host-step amount. Re-applying it at every CFL
    # stage increases the signed cap account even if the sum still closes.
    ("repeat-incoming-joules", ("centered boundary input",),
     "            advanceInner.value * substep / dtS;",
     "            advanceInner.value;"),
    # The old cell-local CFL formula ignores the large shared face-area
    # to donor-volume ratio. Keep the actual face stencil and compare the
    # predicted limit and branch outputs with the independent donor budget.
    ("cell-local-donor-cfl", ("donor volume CFL",),
     "      const double lossRate = (std::max(-leftRate, 0.0) +\n"
     "                               std::max(rightRate, 0.0)) / cell.volumeM3;",
     "      const double lossRate = (std::fabs(cell.plasmaSpeedMPerS) +\n"
     "                               cell.alfvenSpeedMPerS) / cell.lengthM;"),
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_logged(command, path, cwd=ROOT):
    args = [str(arg) for arg in command]
    with path.open("w") as log:
        log.write(shlex.join(args) + "\n")
        log.flush()
        return subprocess.run(args, stdout=log, stderr=subprocess.STDOUT,
                              cwd=cwd, check=False).returncode


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="fresh evidence directory")
    parser.add_argument("--jobs", type=int, default=2, help="parallel builds")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")

    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    source = KERNEL.read_text()
    flags = [*shlex.split(os.environ.get("CXX", "c++")), "-std=c++11", "-O2",
             "-Wall", "-Wextra", "-Wpedantic", "-Werror", f"-I{UTIL}", f"-I{COMMON}"]
    with tempfile.TemporaryDirectory(prefix="srcsep-b7-core-mutations-") as temp:
        build = Path(temp)

        def compile_common(path):
            obj = build / (path.stem + ".o")
            status = run_logged([*flags, "-c", path, "-o", obj],
                                output / (path.stem + ".build.log"))
            if status != 0:
                raise RuntimeError(f"cannot build test source {path}")
            return obj

        def execute(name, code, expected):
            folder = output / name
            folder.mkdir()
            candidate = build / (name + ".cpp")
            candidate.write_text(code)
            executable = build / name
            patch = difflib.unified_diff(source.splitlines(keepends=True),
                                         code.splitlines(keepends=True),
                                         fromfile=KERNEL.name, tofile=name + ".cpp")
            (folder / "mutation.patch").write_text("".join(patch))
            row = {"case": name, "candidate_sha256": digest(candidate),
                   "expected_assertions": list(expected)}
            if run_logged([*flags, candidate, *objects, "-o", executable],
                          folder / "build.log") != 0:
                return dict(row, status="ERROR", reason="build failed")
            run_log = folder / "run.log"
            status = run_logged([executable], run_log, cwd=folder)
            lines = run_log.read_text().splitlines()
            prefix = "FAIL B7 core "
            failures = [line[len(prefix):] for line in lines if line.startswith(prefix)]
            if expected:
                # A compiler error, a crash or a generic nonzero test status
                # cannot substitute for the declared per-operator assertion.
                passed = status == 1 and set(expected) <= set(failures)
            else:
                passed = (status == 0 and not failures and
                          any(line.startswith("PASS B7 core ") for line in lines))
            return dict(row, status="PASS" if passed else "FAIL", exit_code=status,
                        detected_assertions=failures, executable_sha256=digest(executable))

        def mutate(item):
            name, expected, anchor, replacement = item
            if source.count(anchor) != 1:
                return {"case": name, "status": "ERROR", "reason": "mutation anchor is stale"}
            return execute(name, source.replace(anchor, replacement), expected)

        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            objects = list(pool.map(compile_common, SOURCES))
            results = [execute("baseline", source, ())]
            if results[0]["status"] == "PASS":
                results.extend(pool.map(mutate, MUTATIONS))

    manifest = {str(path.relative_to(ROOT)): digest(path) for path in [KERNEL, *SOURCES]}
    report = {"source_sha256": manifest, "compiler_flags": flags, "results": results}
    (output / "results.json").write_text(json.dumps(report, indent=2) + "\n")
    for result in results:
        detail = result.get("reason") or ", ".join(result.get("detected_assertions", []))
        print(f'{result["status"]} {result["case"]} {detail}'.rstrip())
    return 0 if all(result["status"] == "PASS" for result in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
