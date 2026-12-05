#!/usr/bin/env python3
"""Verify the eight-replica FWE27 moment check against an isolated scorer mutation."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
UTIL = ROOT / "srcSEP/util"
SCORER = UTIL / "sep_finite_wave_a5_g4_score.cpp"
ORIGINAL = "return retainedSum / total;"
DEFECT = "return retainedSum / retained;"
DIAGNOSTIC = "FWE27 eight-path truncated moment denominator"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cxx", default="c++")
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    source = SCORER.read_text()
    if source.count(ORIGINAL) != 1:
        raise ValueError("Expected one division by the full replica count in the shared estimator")
    # CheckDenominator passes eight actual contributions through the same
    # accumulation as the nominal ensemble. Five survive the truncation
    # Y=W*1(n<=d), so a conditional mean gives 15/5 J instead of 15/8 J.
    probe = output / "probe.cpp"
    probe.write_text('''#include "sep_finite_wave_a5_g4_score.h"
#include <exception>
#include <iostream>
int main() {
  try { SEP::Validation::FiniteWaveEnergy::A5G4::Score::CheckDenominator(); }
  catch (const std::exception& e) { std::cerr << e.what() << '\\n'; return 1; }
  return 0;
}
''')
    report = {}
    for case in ("nominal", "conditional-mean"):
        path = output / (case + ".cpp")
        path.write_text(source if case == "nominal" else source.replace(ORIGINAL, DEFECT))
        binary = output / case
        command = [args.cxx, "-std=c++11", "-O2", "-Wall", "-Wextra", "-Werror",
                   "-I", str(ROOT), "-I", str(UTIL), str(probe), str(path), "-o", str(binary)]
        subprocess.run(command, check=True)
        result = subprocess.run([str(binary)], capture_output=True, text=True)
        expected = (0, "") if case == "nominal" else (1, DIAGNOSTIC)
        if (result.returncode, result.stderr.strip()) != expected:
            raise RuntimeError(f"{case}: exit {result.returncode}, stderr={result.stderr!r}")
        report[case] = {"exit": result.returncode, "diagnostic": result.stderr.strip(),
                        "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    (output / "result.json").write_text(json.dumps(report, indent=2) + "\n")
    print("PASS: nominal denominator and conditional-mean mutation")


if __name__ == "__main__":
    main()
