#!/usr/bin/env python3
"""Compile and run the stand-alone rate-coefficient tests.

The C++ program exercises the production srcMars/RateCoefficient.cpp and the
AMPS input parser. This script adds an independent oracle: it evaluates every
library law from the formulas written below, typed from the removed legacy
branches (srcMars/O/Oxygen.cpp and srcMars/Mars.h at 5d69b11), and compares
them with the production values to 1e-14 relative.

    python3 -B srcMars/test/rate_coefficients/check_rate_coefficients.py OUTDIR

Writes OUTDIR/build.log, selftest.log, values.txt and result.json. Exit 0 only
when every check passes.
"""
import json
import math
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[3]

# alpha(Te) in cm^3/s, as written in the legacy code comments' formulas.
ORACLE = {
    "Mehr": lambda t: 1.95e-7 * (300 / t) ** 0.7 if t <= 1200 else 7.39e-8 * (1200 / t) ** 0.56,
    "Hodges": lambda t: 1.6e-7 * (300 / t) ** 0.55,
    "Peverall": lambda t: 2.4e-7 * (300 / t) ** 0.7,
    "Rosen": lambda t: 2.75e-7 * (300 / t) ** 0.55,
    "Cloutier": lambda t: 6.47e-7 * (300 / t) ** 0.53,
    "Mitchell": lambda t: 2.0e-7 * (300 / t) ** 0.48,
}


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    out = pathlib.Path(sys.argv[1]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    exe = out / "test_rate_coefficients"
    command = ["g++", "-O3", "-std=c++17", "-w", f"-I{ROOT/'srcMars'}", f"-I{ROOT/'src/general'}",
               str(ROOT / "srcMars/test/rate_coefficients/test_rate_coefficients.cpp"),
               str(ROOT / "srcMars/RateCoefficient.cpp"), "-o", str(exe)]
    build = subprocess.run(command, capture_output=True, text=True)
    (out / "build.log").write_text(" ".join(command) + "\n" + build.stdout + build.stderr)
    result = {"command": command, "checks": []}
    if build.returncode:
        result["status"] = "ERROR"
        (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
        print("ERROR: build failed, see", out / "build.log")
        return 1

    selftest = subprocess.run([str(exe), "selftest"], capture_output=True, text=True)
    (out / "selftest.log").write_text(selftest.stdout + selftest.stderr)
    for line in selftest.stdout.splitlines():
        if line.startswith(("PASS ", "FAIL ", "ERROR ")):
            status, _, name = line.partition(" ")
            result["checks"].append({"check": name, "status": status})

    values = subprocess.run([str(exe), "values"], capture_output=True, text=True, check=True)
    (out / "values.txt").write_text(values.stdout)
    worst = 0.0
    seen = set()
    for line in values.stdout.split("\n"):
        if not line:
            continue
        name, te, alpha = line.split()
        expected = ORACLE[name](float(te))
        worst = max(worst, abs(float(alpha) / expected - 1))
        seen.add(name)
    ok = worst < 1e-14 and seen == set(ORACLE)
    result["checks"].append({"check": "library values agree with the independent evaluation",
                             "status": "PASS" if ok else "FAIL",
                             "max_relative_difference": worst, "laws": sorted(seen)})
    result["status"] = "PASS" if selftest.returncode == 0 and all(
        c["status"] == "PASS" for c in result["checks"]) else "FAIL"
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    for check in result["checks"]:
        print(check["status"], check["check"])
    print(result["status"])
    return 0 if result["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
