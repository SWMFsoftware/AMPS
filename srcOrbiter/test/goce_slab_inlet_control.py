"""Exploratory inlet RNG intervention for the S=10 SPARTA slab only.

Compile a private copy of the instrumented emitter. Change the uniform
variates it receives, leaving the insertion, kinematics, wall sampler and
force tally intact. Never use this alternate build to qualify SPARTA.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np

import goce_common_force as common
import goce_s10_sparta_replay as replay


# A midpoint in one of 2^52 equal bins is strictly inside (0,1) even
# at the final bin. Use the existing job seed to initialize this one
# independent source, without drawing from any other solver stream.
ALTERNATE = """
#include <random>
#include <cstdlib>
static double inlet_uniform() {
  static std::mt19937_64 engine(std::strtoull(std::getenv("INLET_SEED"), nullptr, 10));
  return ((engine() >> 12) + 0.5) / 4503599627370496.0;
}
"""


def compare(original, out, workers):
    """Run the complete, fixed repeat roster in its original order."""
    common.check(replay.REPEAT/"plan.json", replay.REPEAT_SHA)
    plan = common.load(original/"plan.json")
    if plan["repeat"] != replay.REPEAT_SHA:
        raise ValueError("Wrong replay cohort")
    out.mkdir(parents=True)
    for name in ("observer.cpp", "rice.bin", replay.EMIT.name, replay.WALL.name):
        common.check(original/name, plan["sha256"][name])
        shutil.copyfile(original/name, out/name)
    # This fixture uses one-pass injection. Limit the intervention to
    # this method, excluding subsonic, grid and wall routines.
    path = out/replay.EMIT.name
    text = path.read_text()
    start = text.index("void FixEmitFace::perform_task_onepass()")
    end = text.index("void FixEmitFace::perform_task_twopass()")
    body = text[start:end].replace("random->uniform()", "inlet_uniform()")
    path.write_text(ALTERNATE+text[:start]+body+text[end:])
    cmd = plan["build"][:-1]+["alternate"]
    with (out/"build.log").open("x") as log:
        subprocess.run(cmd, cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True)
    jobs = common.load(replay.REPEAT/"plan.json")["jobs"]
    common.save(out/"plan.json", dict(
        purpose="Exploratory emitter-only uniform stream substitution. Compare X-high inlet "
                "velocity means, conditional mean impulse and sampled recoil, and total drag "
                "against native replay with all 512 deck seeds. No qualification.",
        repeat=replay.REPEAT_SHA, original=common.digest(original/"plan.json"), build=cmd,
        jobs={k: j["seed"] for k, j in jobs.items()}, created_utc=common.stamp(),
        source_sha256=common.digest(Path(__file__)),
        sha256={p.name: common.digest(p) for p in out.iterdir()}))

    def execute(item):
        name, spec = item
        old, new = replay.REPEAT/name, out/name
        common.verify_job(old, spec, replay.REPEAT_SHA)
        new.mkdir()
        for f in spec["input_sha256"]:
            shutil.copyfile(old/f, new/f)
        with (new/"stdout.log").open("x") as stream:
            subprocess.run(["../alternate", "-in", "slab.in"], cwd=new, stdout=stream,
                           stderr=subprocess.STDOUT, check=True,
                           env=dict(os.environ, INLET_SEED=str(spec["seed"])))
        log = (new/"stdout.log").read_text()
        hits = int(re.findall(r"^SurfColl occurs\s*= (\d+)", log, re.M)[-1])
        rows = np.loadtxt(new/"velocity.txt")
        if rows.shape != (7, 10) or rows[:6, 0].sum() != hits or not rows[6, 0]:
            raise ValueError(f"Invalid control counts in {name}")
        common.save(new/"verified.json", {f: common.digest(new/f)
                    for f in ("force-blocks.out", "stdout.log", "velocity.txt")})

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i, _ in enumerate(pool.map(execute, jobs.items()), 1):
            if i % 32 == 0:
                print(common.stamp(), "control", i, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    compare(args.replay.resolve(), args.destination.resolve(), args.workers)
