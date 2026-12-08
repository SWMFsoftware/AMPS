"""Run one-factor B9 full-shell development studies on the linked B11N01 host.

Each seed supplies both live and frozen hazard keys.  The response is their
difference in independently decoded particle work (J). The fixed 2400 s
window separates variation of the marker weight (w ~ 1/R) at fixed density
from variation of the frozen-coefficient batching interval dt. Budget
refusals are outcomes for whole windows and stay in the denominator.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import statistics
import subprocess
import tempfile

from b11_benchmark_contract import Case, FIXTURE, STORAGE, digest
from run_b11_legacy_benchmark import read_contract, score_artifacts

# Alternate the three experiments at launch; the 60-marker/100 s cell is the
# common control for the two integrated refinement axes and runs only once.
SETTINGS = (("integrated", 250, 30, 100), ("integrated", 250, 60, 50),
            ("wave-number-resolved", 600, 3, 100), ("integrated", 250, 80, 100),
            ("integrated", 250, 60, 25), ("wave-number-resolved", 600, 12, 100),
            ("integrated", 250, 60, 100), ("wave-number-resolved", 600, 30, 100),
            ("wave-number-resolved", 250, 60, 100))
MARKER = re.compile(r"B9 batch exceeds available wave energy cell=(\d+) bin=(\d+) old_J=(\S+) delta_J=(\S+) proposed_J=([-+.eE0-9]+)")


def save(path, value):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--binary", required=True, type=Path)
    args = parser.parse_args()
    out = args.output.resolve()
    exe = args.binary.resolve(strict=True)
    contract, deck = read_contract()
    lanes = [(setting, sign, seed) for seed in range(261210000, 261210008)
             for setting in SETTINGS for sign in ("growth", "damping")]
    out.mkdir(parents=True, exist_ok=False)
    save(out/"manifest.json", dict(binary=str(exe), binary_sha256=digest(exe),
         fixture_sha256=digest(FIXTURE), runner_sha256=digest(Path(__file__)),
         lanes=lanes, arms=["live","frozen"], workers=8, branch=1, orientation=1,
         horizon_s=2400, scope="development; no formal power or equivalence verdict"))
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               OMPI_MCA_hwloc_base_binding_policy="none")

    def run_pair(lane):
        (model, density, reps, dt), sign, seed = lane
        folder = out/f"{model}-n{density}-r{reps}-dt{dt}-{sign}"/str(seed)
        folder.mkdir(parents=True)
        pair = {}
        for kind in ("live", "frozen"):
            arm = "feedback-"+sign+("-frozen" if kind == "frozen" else "")
            dest = folder/kind
            dest.mkdir()
            req = dest/"request.txt"
            req.write_text(f"srcsep-b9-refinement-v1 {arm} 1 1 {dt} {2400//dt} {reps} {seed} {density}\n")
            report = dest/"report"
            cmd = ["mpiexec","-n","1",str(exe),"--test","B11N01","--test-input",str(req),
                   "--test-output",str(report),"--test-output-dir",str(dest/"artifacts"),
                   "--shock-model","analytical","--turbulence-model",model,"--turbulence-source",
                   STORAGE[model],"--coupling","off","--reflection","off","--cascade","off"]
            log = dest/"native.log"
            with tempfile.TemporaryDirectory(dir=dest) as scratch, log.open("x") as stream:
                code = subprocess.run(cmd, cwd=scratch, env=env, stdout=stream,
                                      stderr=subprocess.STDOUT, timeout=1200).returncode
            path = report/"results.json"
            if code:
                match = MARKER.search(log.read_text())
                if not match or path.exists() or kind == "frozen":
                    raise RuntimeError(f"native error {code}; see {log}")
                cell, index, old, delta, proposed = match.groups()
                pair[kind] = dict(outcome="refused", cell=int(cell), bin=int(index),
                                  old_J=float(old), delta_J=float(delta), proposed_J=float(proposed))
            else:
                row, = json.loads(path.read_text())["results"]
                if row["id"] != "B11N01" or row["status"] != "PASS":
                    raise RuntimeError(f"unexpected verdict in {path}")
                cfg = dict(host_steps=2400//dt, host_step_s=dt, density_per_m3=density)
                metrics = {m["name"]:m["value"] for m in row["metrics"]}
                audit = score_artifacts(report/"B11N01/replicate-0",
                       Case(model,arm,1,1,1,reps,seed),metrics,cfg,contract,deck)
                pair[kind] = dict(outcome="completed", **audit)
        if pair["live"]["outcome"] == "completed":
            pair["contrast_J"] = pair["live"]["work_j"] - pair["frozen"]["work_j"]
        save(folder/"pair.json",pair)
        return folder.parent.name,pair

    groups = {}
    with ThreadPoolExecutor(8) as pool:
        for completed,(key,pair) in enumerate(pool.map(run_pair,lanes),1):
            groups.setdefault(key,[]).append(pair)
            save(out/"progress.json",dict(completed_pairs=completed,total_pairs=len(lanes)))
    result = {}
    for key, pairs in groups.items():
        usable = [p["contrast_J"] for p in pairs if "contrast_J" in p]
        # No population mean conditional on a successful commit is presented
        # as the full-window response. Raw paired records remain available.
        result[key] = dict(pairs=len(pairs),refused=len(pairs)-len(usable),
                           mean_contrast_J=statistics.mean(usable) if len(usable)==len(pairs) else None,
                           standard_error_J=statistics.stdev(usable)/len(usable)**0.5 if len(usable)==len(pairs) else None)
    save(out/"results.json",result)


if __name__ == "__main__":
    main()
