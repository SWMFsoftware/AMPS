"""Follow-up on the SPARTA emitter using the same scalar seeds and uniform grid.

Run only on the pinned serial, monatomic slab. The private executable
changes the engine behind one-pass inlet draws. No spacecraft jobs or
production binaries are changed by this exploratory experiment.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess

import numpy as np

import goce_common_force as common
import goce_s10_emitter as probe
from goce_s10_seed_audit import EMITTER, EMITTER_SHA


# SPARTA RanKnuth rejects zero and uses integer*FAC in double precision.
# Supply exactly the same allowed set with uniform_int_distribution.
# The seed is the integer after rank-zero truncation of the original
# RanMars scalar. Discard 100 *uniforms* just as in RanKnuth::reset.
ENGINE = """
#include <random>
static std::mt19937_64 engine;
static std::uniform_int_distribution<unsigned> grid(1u,999999999u);
double control_uniform() {
  return grid(engine)*(1.0/1000000000);
}
"""
DESIGN = """Exploratory matched-input intervention after the native SPARTA factorial.
Repeat native initialization for the same 512 deck seeds and all four draw
schedules. Only the inlet PRNG changes. Preserve uniform support, 100-draw
warmup, proposal, rejection and insertion logic. Test XYZ inlet offsets from
the clipped flux target for MT, paired native minus MT at each order,
paired MT order effects relative to unchanged order, and between-engine
differences of those order effects. Use all 42 comparisons with familywise
Holm alpha 0.05. Keep both deck identifiers sharing a native Knuth state
in one dependency group for all paired comparisons. No transport inference."""


def prepare(out):
    common.check(EMITTER/"plan.json", EMITTER_SHA)
    original, _ = probe.verified_plan(EMITTER)
    for f, expected in original["linked_revision_sha256"].items():
        common.check(Path(f), expected)
    common.check(Path(probe.__file__), original["files"]["goce_s10_emitter.py"])
    out.mkdir(parents=True)
    for name in ("slab.in", "gas.species", "surface.sparta", "fix_emit.cpp"):
        shutil.copyfile(EMITTER/name, out/name)
    # Initialization records the native effective integer in every job.
    # Keep the original reset call as well, so nothing in model setup
    # observes an uninitialized SPARTA stream.
    observer = (EMITTER/probe.CPP.name).read_text()
    observer = probe.sole_replace(observer, "  std::atexit(finish);", """
  engine.seed(effective_seed);
  for (int i=0; i<100; ++i) (void) control_uniform();
  std::atexit(finish);""")
    (out/probe.CPP.name).write_text(ENGINE+observer)
    # Per-species one-pass is required by the source probe. Monatomic
    # collisionless oxygen needs no vibrational or rotational draws.
    source = (EMITTER/"fix_emit_face.cpp").read_text()
    start = source.index("void FixEmitFace::perform_task_onepass()")
    end = source.index("void FixEmitFace::perform_task_twopass()")
    body = source[start:end]
    if body.count("random->uniform()") != 27:
        raise ValueError("Unexpected emitter source")
    body = body.replace("random->uniform()", "control_uniform()")
    (out/"fix_emit_face.cpp").write_text(
        "extern double control_uniform();\n"+source[:start]+body+source[end:])
    cmd = original["command"]
    with (out/"build.log").open("x") as log:
        subprocess.run(cmd, cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True)
    shutil.copyfile(Path(__file__), out/Path(__file__).name)
    common.save(out/"plan.json", dict(source_sha256=EMITTER_SHA, roster=original["roster"],
                draw_order=original["draw_order"], created=common.stamp(), design=DESIGN,
                command=cmd, files={p.name: common.digest(p) for p in out.iterdir()}))
    (out/"plan.sha256").write_text(common.digest(out/"plan.json")+"  plan.json\n")


def run(out, workers):
    """Compare no-transport and transported emissions before the main experiment."""
    common.check(EMITTER/"plan.json", EMITTER_SHA)
    original, _ = probe.verified_plan(EMITTER)
    p, sha = probe.verified_plan(out)
    common.check(Path(__file__), p["files"][Path(__file__).name])
    common.check(Path(probe.__file__), original["files"]["goce_s10_emitter.py"])
    if not 1 <= workers <= len(probe.CPUS) or p["roster"] != original["roster"]:
        raise ValueError("Unexpected execution configuration")
    executable = out/"inlet-probe"

    def verify(mode):
        # Use an original control deck outside the new factorial in
        # each arm. Every emitter statistic must be exactly reproduced.
        seed = original["validation"][mode]["seed"]
        arrays = [probe.execute(out, executable, probe.CPUS[mode], out,
                                f"validation/{mode}-{fast}", seed, mode, fast)
                  for fast in (False, True)]
        if not np.array_equal(*arrays):
            raise ValueError("Transport changed the inlet transcript")

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(verify, range(len(probe.ORDERS))))
    jobs = [(i, m, row["deck_seed"]) for i, row in enumerate(p["roster"], 1)
            for m in range(len(probe.ORDERS))]

    def lane(cpu):
        for k, (i, m, seed) in enumerate(jobs[cpu::workers], 1):
            probe.execute(out, executable, probe.CPUS[cpu], out,
                          f"{probe.ORDERS[m]}/trial-{i:04d}", seed, m, True)
            if k % 32 == 0:
                print(common.stamp(), cpu, k, flush=True)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(lane, range(workers)))
    common.save(out/"finished.json", dict(plan_sha256=sha, jobs=len(jobs), date=common.stamp()))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("--workers", type=int, default=9)
    args = cli.parse_args()
    prepare(args.output.resolve())
    run(args.output.resolve(), args.workers)
