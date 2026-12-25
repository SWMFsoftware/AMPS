"""Controlled experiment on the already archived SPARTA S=10 inlet fixture.

The diagnostic compiles the actual native one-pass face emitter. Only
disposable copies in the new archive are modified. No production binary,
archived result, solver gate or spacecraft plan is changed.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import subprocess

import numpy as np

import goce_common_force as common
import goce_s10_sparta_replay as replay
import goce_slab_seed_spread as prior


ROSTER_RANDOM_SEED = 216225331
N = 512
ORDERS = ("native_order", "swap_tangent", "pad_particle", "accept_first")
INITIALIZATIONS = ("native_init", "independent_init")
CPUS = tuple(range(24, 33))
CPP = Path(__file__).with_name("goce_s10_emitter_probe.cpp")
PRIOR_REPLAY = common.ARCHIVE / "goce-s10-slab-replay-20261224"
DECLARE = """extern int emitter_mode;
extern bool emitter_only;
extern void emitter_observe(const double *, int);
"""
# The two rejection loops use the identical candidate support, density
# and acceptance envelope. In accept-first the test draw precedes the
# beta draw and is consumed even for a candidate with outward velocity.
NATIVE_REJECTION = """          do {
            do beta_un = (6.0*random->uniform() - 3.0);
            while (beta_un + scosine < 0.0);
            normalized_distbn_fn = 2.0 * (beta_un + scosine) /
              (scosine + sqrt(scosine*scosine + 2.0)) *
              exp(0.5 + (0.5*scosine)*(scosine-sqrt(scosine*scosine + 2.0)) -
                  beta_un*beta_un);
          } while (normalized_distbn_fn < random->uniform());"""
DIAGNOSTIC_REJECTION = """          int proposals = 0;
          if (emitter_mode != 3) {
            do {
              do {
                ++proposals;
                beta_un = (6.0*random->uniform() - 3.0);
              } while (beta_un + scosine < 0.0);
              normalized_distbn_fn = 2.0 * (beta_un + scosine) /
                (scosine + sqrt(scosine*scosine + 2.0)) *
                exp(0.5 + (0.5*scosine)*(scosine-sqrt(scosine*scosine + 2.0)) -
                    beta_un*beta_un);
            } while (normalized_distbn_fn < random->uniform());
          } else {
            double accept, old_accept;
            do {
              ++proposals;
              accept = random->uniform();
              beta_un = (6.0*random->uniform() - 3.0);
              if (beta_un + scosine < 0.0) {
                old_accept = -1.0;
                continue;
              }
              old_accept = 2.0 * (beta_un + scosine) /
                (scosine + sqrt(scosine*scosine + 2.0)) *
                exp(0.5 + (0.5*scosine)*(scosine-sqrt(scosine*scosine + 2.0)) -
                    beta_un*beta_un);
            } while (old_accept < accept);
          }"""
SEED_CALL = "  random->reset(seed,me,100);"


def sole_replace(body, old, new):
    if body.count(old) != 1:
        raise ValueError(f"Expected one native source site: {old!r}")
    return body.replace(old, new)


def instrument_emitter(text):
    start = text.index("void FixEmitFace::perform_task_onepass()")
    end = text.index("void FixEmitFace::perform_task_twopass()")
    body = text[start:end]
    body = sole_replace(body, "  Particle::OnePart *p;",
        """  Particle::OnePart *p;
  // This transcript assumes the archived single-species monatomic fixture
  // with no regional, subsonic, or auxiliary particle callbacks.
  if (!perspecies || nspecies != 1 || region || subsonic) std::abort();
  const int start_particles = particle->nlocal;""")
    body = sole_replace(body, NATIVE_REJECTION, DIAGNOSTIC_REJECTION)
    body = sole_replace(body,
        """          theta = MY_2PI * random->uniform();
          vr = vscale[isp] * sqrt(-log(random->uniform()));""",
        """          const double first_tangent = random->uniform();
          const double second_tangent = random->uniform();
          theta = MY_2PI * (emitter_mode == 1 ? second_tangent : first_tangent);
          vr = vscale[isp] * sqrt(-log(emitter_mode == 1 ? first_tangent : second_tangent));""")
    body = sole_replace(body, "          p->dtremain = dt * random->uniform();",
        """          p->dtremain = dt * random->uniform();
          if (update->ntimestep > 800 && normal[0] == -1.0)
            emitter_observe(v, proposals);
          if (emitter_mode == 2) (void) random->uniform();""")
    body = sole_replace(body, "  int nfix_update_custom = modify->n_update_custom;",
        """  int nfix_update_custom = modify->n_update_custom;
  if (nfix_update_custom) std::abort();""")
    last = body.rfind("\n}")
    if last < 0 or "nsingle += nactual;" not in body[:last]:
        raise ValueError("Cannot find end of one-pass emitter")
    body = body[:last]+"""
  // Retain the exact insertion loop and its counters. Suppress transport
  // only in the diagnostic mode, after every task has consumed its draws.
  if (emitter_only) particle->nlocal = start_particles;
"""+body[last:]
    return "#include <cstdlib>\n"+DECLARE+text[:start]+body+text[end:]


def select_seeds(excluded, count=N):
    engine = random.Random(ROSTER_RANDOM_SEED)
    deck, init = [], []
    forbidden = set(excluded)
    while len(deck) < count:
        x = engine.randrange(1, 900000001)
        if x not in forbidden:
            deck.append(x)
            forbidden.add(x)
    while len(init) < count:
        x = engine.randrange(1, 2147483647)
        if x not in forbidden:
            init.append(x)
            forbidden.add(x)
    return list(zip(deck, init))


def prepare(out):
    origin = common.verified_plan(prior.SOURCE)
    common.check(prior.SOURCE/"plan.json", prior.SOURCE_SHA)
    common.check(replay.REPEAT/"plan.json", replay.REPEAT_SHA)
    common.check(replay.ARCHIVE, "f9dc09c3331d7a1498fb8c8874e7067d05bb70c175b93c40daea59b26cea5d37")
    common.check(replay.EMIT, "9db0a26a9aba6a5e8f52194db0e2d5a8c97d5a738802f893f7b809ffba01ea04")
    constructor = replay.SOURCE/"fix_emit.cpp"
    old_replay = common.load(PRIOR_REPLAY/"plan.json")
    if old_replay["original"] != prior.SOURCE_SHA or old_replay["repeat"] != replay.REPEAT_SHA:
        raise ValueError("Prior replay lineage mismatch")
    limits = common.load(replay.REPEAT/"plan.json")["jobs"]
    excluded = {job["seed"] for job in (*origin["control_jobs"].values(), *limits.values())}
    exploration = common.ARCHIVE/"goce-s10-seed-spread-20261224/plan.json"
    excluded.update(v["seed"] for v in common.load(exploration)["jobs"].values())
    out.mkdir(parents=True)
    shutil.copyfile(Path(__file__), out/Path(__file__).name)
    shutil.copyfile(CPP, out/CPP.name)
    (out/replay.EMIT.name).write_text(instrument_emitter(replay.EMIT.read_text()))
    (out/constructor.name).write_text(
        "extern double emitter_initialization(double,int);\n"+
        sole_replace(constructor.read_text(), SEED_CALL,
                     "  random->reset(emitter_initialization(seed,me),me,100);"))
    cmd = old_replay["build"][:-1].copy()
    cmd[cmd.index("observer.cpp")] = CPP.name
    cmd[cmd.index(replay.WALL.name)] = constructor.name
    cmd.append("inlet-probe")
    with (out/"build.log").open("x") as log:
        subprocess.run(cmd, cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True)
    spec = origin["control_jobs"]["slab-01"]
    for f, sha in spec["input_sha256"].items():
        common.check(prior.SOURCE/"slab-01"/f, sha)
        shutil.copyfile(prior.SOURCE/"slab-01"/f, out/f)
    source_jobs = [(prior.SOURCE, prior.SOURCE_SHA, k, j) for k, j in origin["control_jobs"].items()]
    source_jobs += [(replay.REPEAT, replay.REPEAT_SHA, k, limits[k]) for k in list(limits)[::128]]
    validation = []
    for folder, plan_sha, name, job in source_jobs:
        common.verify_job(folder/name, job, plan_sha)
        observed = common.load(PRIOR_REPLAY/name/"verified.json")
        common.check(PRIOR_REPLAY/name/"velocity.txt", observed["velocity.txt"])
        validation.append(dict(name=name, path=str(folder/name), seed=job["seed"],
                               native_force_sha256=common.digest(folder/name/"force-blocks.out"),
                               upstream_sha256=observed["velocity.txt"], input_sha256=job["input_sha256"]))
    common.save(out/"plan.json", dict(
        scope="Non-cryptographic simulation diagnostic. S=10 native one-pass emitter only.",
        initialization=list(INITIALIZATIONS), draw_order=list(ORDERS), validation=validation,
        roster=[dict(deck_seed=k, independent_integer=j) for k, j in select_seeds(excluded)],
        generator="Native RanKnuth, unchanged recurrence and 100 draws of warmup",
        windows=dict(burn_moves=800, scored_moves=2000),
        physical_inputs=origin["native_slab_control"], earlier_plan=prior.SOURCE_SHA,
        cpu_pool=list(CPUS), command=cmd,
        endpoint="Mean signed insertion velocity for each Cartesian component on X-high. "
        "Compare paired per-seed means across orders within initialization and across "
        "initializations at each order. Include arm offsets against the analytic target. "
        "Two-sided Student location tests with Holm across all primary quantities.",
        files={f.name: common.digest(f) for f in out.iterdir() if f.is_file()},
        input_sha256=spec["input_sha256"], linked_revision_sha256={
            str(replay.ARCHIVE): common.digest(replay.ARCHIVE),
            str(replay.EMIT): common.digest(replay.EMIT),
            str(constructor): common.digest(constructor),
        },
    ))
    (out/"plan.sha256").write_text(common.digest(out/"plan.json")+"  plan.json\n")


def verified_plan(out):
    plan_sha = (out/"plan.sha256").read_text().split()[0]
    common.check(out/"plan.json", plan_sha)
    plan = common.load(out/"plan.json")
    for f, dg in plan["files"].items():
        common.check(out/f, dg)
    return plan, plan_sha


def checked_tally(path):
    pattern = r"# Native scalar (\S+) effective integer (\d+) mode (\d+) inlet only (\d+)"
    text = path.read_text()
    scalar, effective, mode, fast = re.fullmatch(pattern, text.splitlines()[0]).groups()
    rows = np.loadtxt(path)
    if (rows.shape != (3, 18) or not np.isfinite(rows).all() or rows[0, 0] < 1000000
            or rows[1, 0] <= 0 or rows[2, 0] <= 0
            or rows[0, 1] <= rows[0, 0] or rows[1, 0] != rows[1, 1]
            or not np.array_equal(rows[0, :3], rows[1, :3]+rows[2, :3])
            or not np.allclose(rows[0, 3:9], rows[1, 3:9]+rows[2, 3:9], rtol=5e-12, atol=1e-8)):
        raise ValueError(f"Invalid insertion ledger: {path}")
    return rows, float(scalar), int(effective), int(mode), bool(int(fast))


def execute(out, binary, cpu, inputs, case, deck_seed, mode, fast, initial_integer=None):
    target = out/case
    target.mkdir(parents=True)
    for file in ("gas.species", "surface.sparta"):
        shutil.copyfile(inputs/file, target/file)
    deck, count = re.subn(r"^seed \d+$", f"seed {deck_seed}", (inputs/"slab.in").read_text(), flags=re.M)
    if count != 1:
        raise ValueError(f"Missing deck seed in {inputs}")
    (target/"slab.in").write_text(deck)
    env = dict(os.environ, GOCE_PROBE_MODE=str(mode))
    env.pop("GOCE_PROBE_FAST", None)
    env.pop("GOCE_PROBE_INITIAL_INTEGER", None)
    if fast:
        env["GOCE_PROBE_FAST"] = "1"
    if initial_integer is not None:
        env["GOCE_PROBE_INITIAL_INTEGER"] = str(initial_integer)
    with (target/"stdout.log").open("x") as stream:
        subprocess.run(["taskset", "-c", str(cpu), str(binary), "-in", "slab.in"],
                       env=env, cwd=target, stdout=stream, stderr=subprocess.STDOUT, check=True)
    tally, scalar, integer, actual_mode, actual_fast = checked_tally(target/"inlet.txt")
    native_integer = max(int(scalar*2147483647), 1)
    if ((actual_mode, actual_fast) != (mode, fast) or
            integer != (native_integer if initial_integer is None else initial_integer)):
        raise ValueError(f"Wrong emitter controls in {target}")
    if fast:
        # The actual SPARTA mover/force code runs after each emitter call.
        # Require zero hits after the diagnostic empties the particle list.
        stdout = (target/"stdout.log").read_text()
        if re.findall(r"^SurfColl occurs\s*= (\d+)", stdout, re.M) != ["0", "0"]:
            raise ValueError(f"Inlet-only diagnostic transported particles in {target}")
    common.save(target/"receipt.json", {p.name: common.digest(p) for p in sorted(target.iterdir())})
    return tally


def validate(out, plan, binary, workers):
    """Cross-check the injection transcript at two transport settings."""
    def check(item):
        i, spec = item
        archive = Path(spec["path"])
        for f, sha in spec["input_sha256"].items():
            common.check(archive/f, sha)
        prior_path = PRIOR_REPLAY/spec["name"]/"velocity.txt"
        common.check(prior_path, spec["upstream_sha256"])
        upstream = np.loadtxt(prior_path)[6, :7]
        evidence = {}
        for fast in (False, True):
            mode = "inlet_only" if fast else "full_transport"
            case = f"validation/{spec['name']}/{mode}"
            tally = execute(out, binary, CPUS[i % workers], archive, case, spec["seed"], 0, fast)
            if not np.array_equal(np.r_[tally[0, 0], tally[0, 3:9]], upstream):
                raise ValueError(f"Upstream moments changed in {case}")
            if not fast:
                common.check(out/case/"force-blocks.out", spec["native_force_sha256"])
            evidence[mode] = common.digest(out/case/"inlet.txt")
        return spec["name"], evidence
    with ThreadPoolExecutor(max_workers=workers) as pool:
        matches = dict(pool.map(check, enumerate(plan["validation"])))
    common.save(out/"validation.json", matches)
    print(common.stamp(), "original force and upstream records match", len(matches), flush=True)


def run(out, workers):
    plan, _ = verified_plan(out)
    if not 1 <= workers <= len(CPUS):
        raise ValueError("The assigned core pool contains nine workers")
    binary = out/"inlet-probe"
    validate(out, plan, binary, workers)
    plan_file = out/"plan.json"
    plan_sha = common.digest(plan_file)
    jobs = [(i, source, m, data) for i, data in enumerate(plan["roster"])
            for source in INITIALIZATIONS for m in range(len(ORDERS))]
    # All eight arms for a deck use the same number of steps and are
    # adjacent in the registered roster. The paired trajectory is the
    # statistical unit. Assign one case at a time to each physical core.
    def execute_lane(lane_id):
        for k, (i, source, mode, data) in enumerate(jobs[lane_id::workers], 1):
            common.check(plan_file, plan_sha)
            case = f"{source}/{ORDERS[mode]}/trial-{i+1:04d}"
            seed = data["independent_integer"] if source == INITIALIZATIONS[1] else None
            execute(out, binary, CPUS[lane_id], out, case, data["deck_seed"], mode, True, seed)
            if k % 32 == 0:
                print(common.stamp(), "lane", lane_id, "completed", k, flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(execute_lane, range(workers)))
    common.save(out/"finished.json", dict(jobs=len(jobs), plan_sha256=plan_sha,
                                         date=common.stamp()))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("prepare", "run"))
    cli.add_argument("out", type=Path)
    cli.add_argument("--workers", type=int, default=9)
    args = cli.parse_args()
    out = args.out.resolve()
    if args.action == "prepare":
        prepare(out)
    else:
        run(out, args.workers)
