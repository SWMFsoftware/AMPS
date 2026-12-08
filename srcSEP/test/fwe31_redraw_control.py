"""Plant K9 in a private copy of the engine. Build failures are infrastructure errors.

At a material cut c the Poisson clock owes tau_a - Q_old*(c-t_a).
Replacing this residual by a new exponential violates chronology even when
the new rate is correct. The nominal replay must identify the clock error.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

root = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("build", type=Path, help="completed FWE31 build directory")
parser.add_argument("--mode", choices=("strict", "sanitized"), required=True)
args = parser.parse_args()
build = args.build.resolve()
source = (root / "srcSEP/util/sep_finite_wave_a4_engine.cpp").read_text()
old = "if (status.ok()) status = RerateClock(p,cutTimeS);"
new = "if (status.ok()) status = ArmNext(candidate,p,false);"
if source.count(old) != 1:
    raise ValueError("K9 rebase mutation anchor changed")
mutated = source.replace(old, new)
(build / "k9.cpp").write_text(mutated)
binary = build / "fwe31-k9"
subprocess.run(["make", "-f", "srcSEP/test/fwe31_cases.mk", f"OUT={build}",
                f"MODE={args.mode}", str(binary)], cwd=root, check=True)
out = build / "redraw-control"
out.mkdir(exist_ok=True)
result = subprocess.run([binary, "replay", out], capture_output=True, text=True)
(out / "run.log").write_text(result.stdout + result.stderr)
expected = "FAIL FWE31 replay material cut lost residual depth or next deadline"
if result.returncode != 1 or result.stderr.strip() != expected:
    raise RuntimeError(f"K9 escaped the declared detector: {result.returncode}, {result.stderr}")
(out / "result.json").write_text(json.dumps({
    "control": "K9", "detector": expected, "exit": result.returncode,
    "engine_sha256": hashlib.sha256(source.encode()).hexdigest(),
    "mutated_engine_sha256": hashlib.sha256(mutated.encode()).hexdigest(),
    "verdict": "PASS"}, indent=2) + "\n")
print("PASS K9 redraw detected by independent optical-depth/deadline readback")
