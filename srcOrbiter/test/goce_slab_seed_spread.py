"""Repeat the exact S=10 SPARTA slab with a fixed set of fresh seeds.

This is a diagnostic of the original four-seed error estimate. The source
qualification and the spacecraft launcher are read-only dependencies.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
from pathlib import Path
import random
import shutil
import subprocess

import goce_common_force as common


SOURCE = common.ARCHIVE / "goce-publication-r3c-20261224"
SOURCE_SHA = "da775372fb1bd055f08ddbca7896ef0014ad8680fdff47b9c2a01685d218cceb"
SEEDS = range(216224001, 216224129)
# Fixed independent repeat, chosen after inspecting the exploratory 128.
# The prefix cohort used consecutive seeds, as in the original four.
# Use a widely spaced sample without replacement to test reproducibility.
REPLICATION = random.Random(2026122401).sample(range(400000000, 890000000), 512)
OUTPUTS = ("stdout.log", "force-blocks.out", "log.sparta", "run.status")


def prepare(out, repeat):
    """Register all runs before any new forces are available."""
    common.check(SOURCE/"plan.json", SOURCE_SHA)
    original = common.verified_plan(SOURCE)
    model = original["control_jobs"]["slab-01"]
    template = SOURCE/"slab-01"
    common.verify_job(template, model, SOURCE_SHA)
    binary = Path(original["executable"]["sparta"])
    common.check(binary, original["executable_sha256"]["sparta"])
    text = (template/"slab.in").read_text()
    old_seed = f"\nseed {model['seed']}\n"
    if text.count(old_seed) != 1:
        raise ValueError("Expected a single archived SPARTA seed line")
    out.mkdir(parents=True)
    jobs = {}
    for i, seed in enumerate(REPLICATION if repeat else SEEDS):
        path = out/f"trial-{i+1:03d}"
        path.mkdir()
        for name in model["input_sha256"]:
            if name == "slab.in":
                (path/name).write_text(text.replace(old_seed, f"\nseed {seed}\n"))
            else:
                shutil.copyfile(template/name, path/name)
        jobs[path.name] = dict(seed=seed, burn_steps=model["burn_steps"],
                               block_steps=model["block_steps"],
                               input_sha256={f.name: common.digest(f) for f in path.iterdir()})
    design = ("Independent 512-seed repeat of the S=10 slab diagnostic. "
              "Use all 512 runs, excluding the earlier 4, 4 and 128. "
              "Primary estimate: difference of mean drag vs full Maxwellian "
              "panel integral with two-sided pointwise 95% Student interval, "
              "one sample per five-block trajectory. Secondary diagnostics: "
              "X force, count and per-impact contributions and dispersion. "
              "Keep the registered four-seed comparison and verdict intact."
              if repeat else
              "Exploratory independent replication. Use all 128 seed means, "
              "each averaging all five post-burn blocks. Report signed force "
              "and drag differences against the panel integral, two-sided "
              "pointwise 95% Student intervals, empirical spread and 32 "
              "consecutive groups of four. Preserve original verdicts.")
    common.save(out/"plan.json", dict(
        source_sha256=SOURCE_SHA, created_utc=common.stamp(),
        executable=str(binary), binary_sha256=common.digest(binary),
        runner_sha256=common.digest(Path(__file__)), jobs=jobs,
        design=design, independent_repeat=repeat))
    (out/"plan.sha256").write_text(common.digest(out/"plan.json")+"  plan.json\n")


def run(out, workers):
    """Resume only absent or interrupted trials, and keep their exact decks."""
    plan_sha = (out/"plan.sha256").read_text().split()[0]
    common.check(out/"plan.json", plan_sha)
    plan = common.load(out/"plan.json")
    common.check(Path(__file__), plan["runner_sha256"])
    common.check(Path(plan["executable"]), plan["binary_sha256"])
    seeds = REPLICATION if plan["independent_repeat"] else SEEDS
    if [j["seed"] for j in plan["jobs"].values()] != list(seeds):
        raise ValueError("Changed replication roster")

    def execute(name):
        directory = out/name
        job = plan["jobs"][name]
        if (directory/"receipt.json").exists():
            common.verify_job(directory, job, plan_sha)
            return
        for f, digest in job["input_sha256"].items():
            common.check(directory/f, digest)
        # A killed process can leave incomplete files. Keep them outside
        # the live job so they cannot enter the sample or be overwritten.
        if {f.name for f in directory.iterdir()} != set(job["input_sha256"]):
            prior = directory.with_name(name+"-incomplete-"+common.stamp().replace(":", ""))
            directory.rename(prior)
            directory.mkdir()
            for f in job["input_sha256"]:
                shutil.copyfile(prior/f, directory/f)
        command = [plan["executable"], "-in", "slab.in"]
        started = common.stamp()
        with (directory/"stdout.log").open("x") as log:
            rc = subprocess.run(command, cwd=directory, stdout=log, stderr=subprocess.STDOUT,
                                pass_fds=(lock.fileno(),)).returncode
        (directory/"run.status").write_text(f"{rc}\n")
        if rc or any(not (directory/f).is_file() for f in OUTPUTS):
            raise RuntimeError(f"Inspect {directory}/stdout.log, solver exit {rc}")
        common.save(directory/"receipt.json", dict(
            command=command, start_utc=started, end_utc=common.stamp(),
            plan_sha256=plan_sha, returncode=rc,
            output_sha256={f: common.digest(directory/f) for f in OUTPUTS}))
        common.verify_job(directory, job, plan_sha)

    with (out/"runner.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for count, _ in enumerate(pool.map(execute, plan["jobs"]), 1):
                if count % 16 == 0:
                    print(common.stamp(), "verified", count, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("prepare", "run"))
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--independent-repeat", action="store_true",
                        help="Prepare the separate 512-seed cohort")
    args = parser.parse_args()
    if args.operation == "prepare":
        prepare(args.directory.resolve(), args.independent_repeat)
    else:
        run(args.directory.resolve(), args.workers)
