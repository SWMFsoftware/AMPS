#!/usr/bin/env python3
"""Launch paired, read-only population measurements on the ordinary wind binary.

Run each solver and geometry in its own fresh directory. The reference arm
omits the new key entirely. Its target is an unchanged deterministic history
on the *same* ranks, compiler, marker draws and timestep. This is a plumbing
test, so a tolerance, a shift of the time labels or a change of seed cannot
rescue different bytes. Performance and observational claims are out of scope.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "srcMoonPlasma/tools"))
from run_wake_nightly import case_deck, replace_setting   # use the registered solver transformation


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def deck(args):
    text = case_deck(ROOT/"input/test/moon-plasma-nightly.in", args.solver)
    for name, value in [("steps", args.steps), ("sample_every", 1), ("seed", args.seed)]:
        text = replace_setting(text, name, str(value))
    if args.geometry == "wind":
        text = replace_setting(text, "body", "off")
        text, n = re.subn(r"(?ms)^#begin material: sphere\n.*?^#end material\n\n?", "", text)
        if n != 1:
            raise ValueError("missing sphere block")
    return text


def run(path, binary, text, args):
    path.mkdir()
    (path/"run.in").write_text(text)
    command = ["mpiexec", "-n", str(args.ranks), str(binary), "-i", "run.in"]
    settings = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    manifest = dict(command=command, ranks=args.ranks, threads=1, seed=args.seed, steps=args.steps,
                    geometry=args.geometry, solver=args.solver, observation_inputs=[],
                    input_sha256=digest(path/"run.in"), executable_sha256=digest(binary),
                    source_revision=subprocess.check_output(["git", "rev-parse", "HEAD"],
                                                            cwd=ROOT, text=True).strip())
    (path/"run_manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
    with (path/"stdout.log").open("xb") as log:
        rc = subprocess.run(command, cwd=path, env={**os.environ, **settings}, stdout=log,
                            stderr=subprocess.STDOUT, timeout=args.timeout).returncode
    (path/"exit.json").write_text(json.dumps(dict(returncode=rc, mpi_processes=args.ranks))+"\n")
    if rc:
        raise RuntimeError(f"exit {rc} in {path}")
    # Sign only completed runs. Preserve partial runs and their raw output
    # for diagnosis without publishing a partial reference.
    files = sorted(p for p in path.iterdir() if p.is_file())
    hashes = {p.name: digest(p) for p in files}
    (path/"SHA256SUMS").write_text("".join(f"{h}  {name}\n" for name, h in hashes.items()))
    count = 0
    receipts = []
    for line in (path/"stdout.log").read_bytes().splitlines():
        if line.startswith((b"WIND_TUPLES ", b"WIND_NATIVE_AMR_SOLVE ", b"WIND_NODAL_SOLVE ",
                            b"WIND_SPHERE_STEP ")):
            receipts.append(line)
            if b"_SOLVE " in line:
                count += 1
    if count != args.steps:
        raise RuntimeError(f"missing solve records in {path}")
    if ("population_observer_steps" in text) != any(k.startswith("population_") for k in hashes):
        raise RuntimeError(f"wrong observer activation in {path}")
    return ({k: v for k, v in hashes.items() if k.endswith((".tsv", ".csv"))
             and not k.startswith("population_")}, receipts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("solver", choices=["native", "nodal"])
    parser.add_argument("geometry", choices=["wind", "sphere"])
    parser.add_argument("--ranks", type=int, default=4)
    parser.add_argument("--seed", type=int, default=8054)
    parser.add_argument("--steps", type=int, default=3)
    parser.add_argument("--record", type=int, help="only the first N pushes, defaults to all")
    parser.add_argument("--old-binary", type=Path, help="additional baseline from before instrumentation")
    parser.add_argument("--timeout", type=int, default=600)
    args = parser.parse_args()
    record = args.record if args.record is not None else args.steps
    if not 0 < record <= args.steps or args.ranks <= 0:
        parser.error("expected 0 < record <= steps and positive ranks")
    args.out.mkdir(parents=True)
    baseline = deck(args)
    tagged = baseline.replace("#end lunar_wind",
                              f"population_observer_steps = {record}\n#end lunar_wind")
    result = dict(status="ERROR", geometry=args.geometry, solver=args.solver)
    try:
        # Record first so that all read-only analyses can consume the raw
        # state while the paired reference is running. Require the pair
        # to pass before using any of the recorded results as evidence.
        trial = run(args.out/"observer", args.binary.resolve(), tagged, args)
        reference = run(args.out/"ordinary", args.binary.resolve(), baseline, args)
        old_ok = None
        if args.old_binary:
            old_ok = reference == run(args.out/"prior", args.old_binary.resolve(), baseline, args)
        diff = sorted(k for k in set(trial[0]) | set(reference[0]) if trial[0].get(k) != reference[0].get(k))
        good = trial == reference and old_ok is not False and bool(trial[0])
        result.update(status="PASS" if good else "FAIL", files=len(trial[0]), differences=diff,
                      receipts=len(trial[1]), receipts_equal=trial[1] == reference[1], prior_equal=old_ok)
    except (OSError, subprocess.SubprocessError, RuntimeError) as exc:
        result["reason"] = str(exc)
    (args.out/"result.json").write_text(json.dumps(result, indent=2)+"\n")
    print(result)
    return int(result["status"] != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
