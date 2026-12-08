#!/usr/bin/env python3
"""Plant private clock and transaction defects in canonical FWE31 transition witnesses.

Keep the oracle, particle inputs and outer driver unchanged. Baseline setup
must succeed, and each defect must reach its predeclared scientific check.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
SOURCES = ROOT / "srcSEP"
ENGINE = SOURCES / "util/sep_finite_wave_a4_engine.cpp"
FAULTS = {
    # Omitting this exact comparison makes a one-ULP perturbation look
    # identical when all other operands, including p_perp, are equal.
    "tolerant-noop": ("transitions", "!SameBits(update.parallelMomentumKgMPerS,p.particle.parallelMomentumKgMPerS)",
        "std::fabs(update.parallelMomentumKgMPerS-p.particle.parallelMomentumKgMPerS)"
        ">2*std::numeric_limits<double>::epsilon()*std::fabs(update.parallelMomentumKgMPerS)",
        "one-ulp momentum skipped orbit rebuild"),
    "partial-rebase": ("transitions", "if (!status.ok()) return Failure(status,Stage::RebaseBranch,p.input.key,BranchAt(b));",
        "if (!status.ok()) {*cell=candidate; return Failure(status,Stage::RebaseBranch,p.input.key,BranchAt(b));}",
        "rejected rebase partially committed its private cell"),
    "charge-discard-on-read": ("transitions", "for (auto& a : closed.discarded) a.clear();",
        "/* incorrectly publish the projection's nonzero tails on a no-op */",
        "initial no-op lost a nonzero unprojected tail"),
    # Distinct from a redraw: reusing tau_anchor reinstates previously
    # consumed optical depth even when the random-stream bits stay intact.
    "skip-consumed-optical-depth": ("replay", "const long double residual = ResidualDepth(clock, time);",
        "const long double residual = clock.anchorOpticalDepth;",
        "material cut lost residual depth or next deadline")
}

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--mode", choices=("strict", "sanitized"), required=True)
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    build, output = args.build.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    baseline = build / "fwe31"
    source = ENGINE.read_text()
    env = dict(os.environ, ASAN_OPTIONS="detect_leaks=0:halt_on_error=1",
               UBSAN_OPTIONS="halt_on_error=1")
    smoke = output / "nominal"
    smoke.mkdir()
    subprocess.run([baseline, "transitions", smoke], env=env, check=True)
    def run(item):
        name, (group, old, new, expected) = item
        if source.count(old)!=1:
            raise ValueError("ambiguous mutation anchor " + name)
        case = output / name
        case.mkdir()
        changed = case / "altered_engine.cpp"
        changed.write_text(source.replace(old, new))
        exe = case / "fwe31-control"
        with (case / "build.log").open("w") as log:
            subprocess.run(["make","-f","srcSEP/test/fwe31_cases.mk",
                   f"OUT={build}", f"MODE={args.mode}", f"FWE31_MUTATION_DIR={case}", exe],
                   cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
        probe = subprocess.run([exe,group,case],env=env,capture_output=True,text=True)
        (case/"run.log").write_text(probe.stdout+probe.stderr)
        return dict(name=name, detector=expected, returncode=probe.returncode,
                    detected=probe.returncode==1 and probe.stderr.strip()==f"FAIL FWE31 {group} "+expected,
                    altered_source_sha256=digest(changed), binary_sha256=digest(exe))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results=list(pool.map(run,FAULTS.items()))
    passed=all(row["detected"] for row in results)
    (output/"result.json").write_text(json.dumps(dict(status="PASS" if passed else "FAIL",
        nominal_sha256=digest(baseline), engine_sha256=digest(ENGINE), faults=results),indent=2)+"\n")
    for row in results:
        print("PASS" if row["detected"] else "FAIL",row["name"],row["detector"])
    return 0 if passed else 1

if __name__ == "__main__":
    raise SystemExit(main())
