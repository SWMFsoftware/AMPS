"""Repeat the qualified SPARTA GOCE case at half its time step."""

import argparse
from pathlib import Path
import re
import shutil

import numpy as np

import goce_common_force as common
import goce_common_force_mt as mt
import goce_common_force_report as reader
from goce_s10_emitter import sole_replace


COARSE = common.ARCHIVE/"goce-publication-r3c-mt-20261224"
COARSE_SHA = "44776bba4dc33da93440e217a9a8b03eaca49840f6ae3f584d92c6eb873bd32d"
CORES = tuple(range(8, 16))
SEEDS = tuple(216226100+100*i for i in range(8))
BURN, WINDOW = 2*common.BURN, 2*common.BLOCK
DESIGN = (
    "Eight fresh SPARTA fine trajectories against the eight frozen coarse runs. "
    "Hold geometry, mesh, MT inlet, physical state, particle weight and physical exposure "
    "fixed. Compare force components and along-flow drag on seed means with pointwise "
    "Welch intervals. Apply the original four combined-SE Cartesian and 1.96 drag "
    "screens to both refinements and the fine cross-code contrast. Report the difference "
    "of the two refinements descriptively. No interim inference or seed substitution."
)


def baseline():
    common.check(COARSE/"plan.json", COARSE_SHA)
    plan = common.verified_plan(COARSE)
    report = common.load(COARSE/"report/comparison.json")
    reader.require(report["status"] == "PASS" and report["plan_sha256"] == COARSE_SHA,
                   "Qualified coarse campaign required")
    for name, digest in report["artifact_sha256"].items():
        common.check(COARSE/"report"/name, digest)
    for name, job in plan["jobs"].items():
        common.verify_job(COARSE/name, job, COARSE_SHA)
    return plan, report


def deck(state, seed):
    """Change only the time step and its associated counts at fixed fnum."""
    dt, b = state["dt_s"], common.BLOCK
    text = common.sparta_deck(state, seed)
    for left, right in (
        (f"\ntimestep {dt:.17g}\n", f"\ntimestep {dt/2:.17g}\n"),
        (f"\nstats {b}\n", f"\nstats {WINDOW}\n"),
        (f"\nrun {common.BURN}\n", f"\nrun {BURN}\n"),
        (f"\nrun {common.BLOCKS*b}\n", f"\nrun {common.BLOCKS*WINDOW}\n"),
        (f" ave/surf all 1 {b} {b} ", f" ave/surf all 1 {WINDOW} {WINDOW} "),
        (f" ave/time {b} 1 {b} ", f" ave/time {WINDOW} 1 {WINDOW} ")):
        text = sole_replace(text, left, right)
    return text


def prepare(out):
    p, report = baseline()
    binary = p["executable"]["sparta"]
    common.check(Path(binary), p["executable_sha256"]["sparta"])
    for path in common.ARCHIVE.glob("*/plan.json"):
        for key, jobs in common.load(path).items():
            if key in ("jobs", "control_jobs") and isinstance(jobs, dict):
                reader.require(all(not isinstance(j, dict) or j.get("seed") not in SEEDS
                                   for j in jobs.values()), f"Seed allocated in {path}")
    frozen = out/"frozen"
    frozen.mkdir(parents=True)
    sources = [Path(m.__file__).resolve() for m in (common, reader, reader.geometry, mt)]
    sources.append(Path(__file__).resolve())
    for file in sources:
        shutil.copyfile(file, frozen/file.name)
    shutil.copyfile(COARSE/"plan.json", frozen/"coarse-plan.json")
    shutil.copyfile(COARSE/"report/comparison.json", frozen/"coarse-comparison.json")
    jobs = {}
    for i, (cpu, seed) in enumerate(zip(CORES, SEEDS), 1):
        name = f"sparta-{i:02d}"
        path = out/name
        path.mkdir()
        for file in ("goce.sparta", "gas.species"):
            shutil.copyfile(COARSE/name/file, path/file)
        (path/"common.in").write_text(deck(p["state"], seed))
        jobs[name] = dict(engine="sparta", seed=seed, cpu=cpu, ranks=1,
                          command=["taskset", "-c", str(cpu), binary, "-in", "common.in"],
                          input_sha256={f.name: common.digest(f) for f in path.iterdir()})
    common.save(out/"plan.json", dict(
        design=DESIGN, previous_plan_sha256=COARSE_SHA, state=p["state"], jobs=jobs,
        dt_s=p["state"]["dt_s"]/2, weight=p["state"]["reservoir"]["weight"],
        burn_moves=BURN, window_moves=WINDOW, windows=common.BLOCKS,
        executable={"sparta": binary}, executable_sha256={"sparta": p["executable_sha256"]["sparta"]},
        expected_exterior_m3=report["native"]["sparta-01"]["expected_exterior_m3"],
        source_sha256={str(f): common.digest(f) for f in sources}, created_utc=common.stamp(),
        frozen_sha256={f.name: common.digest(f) for f in frozen.iterdir()}))
    (out/"plan.sha256").write_text(common.digest(out/"plan.json")+"  plan.json\n")


def native_force(stdout, blocks):
    """Read precise native forces and close counts against the collision log."""
    moves = [0, WINDOW, 2*WINDOW, 3*WINDOW]
    entries = [row.split() for row in stdout.splitlines()]
    entries = [r for r in entries if len(r) in (6, 9) and r[0].isdigit()]
    reader.require([int(r[0]) for r in entries] == moves[:3]+[BURN]+moves
                   and int(entries[0][2]) == 0 and int(entries[3][2]) == int(entries[4][2]) > 0
                   and all(int(r[3]) == int(r[4]) == 0 for r in entries)
                   and blocks.shape == (4, 5) and np.array_equal(blocks[:, 0], moves)
                   and np.all(blocks[0] == 0), "Invalid sampling schedule")
    for key in ("Collide attempts", "Collide occurs", "Particles stuck",
                "Surf reactions", "Gas reactions", "Boundary collides"):
        reader.require(re.findall(rf"^{key}\s*= (\d+)", stdout, re.M) == ["0", "0"],
                       f"Unexpected {key}")
    force = np.array([r[6:9] for r in entries[-3:]], dtype=float)
    raw_hits = WINDOW*blocks[1:, 4]
    hits = np.rint(raw_hits).astype(int)
    burn, scored = map(int, re.findall(r"^SurfColl occurs\s*= (\d+)", stdout, re.M))
    reader.require(np.isfinite(force).all()
                   and np.allclose(force, blocks[1:, 1:4], rtol=5.1e-6, atol=0)
                   and burn > 0 and np.all(hits > 0) and sum(hits) == scored
                   and np.all(abs(raw_hits-hits) < 1e-6), "Invalid force or hit ledger")
    return force, hits


def readback(out, plan, digest, dest):
    baseline()
    mesh, _ = reader.geometry.canonical_source((COARSE/"amps-01/goce.bdf").read_bytes())
    used = {mt.read_reset(COARSE/name) for name in plan["jobs"]}
    records, receipts = [], {}
    for name, job in plan["jobs"].items():
        path = out/name
        common.verify_job(path, job, digest)
        receipts[name] = common.digest(path/"receipt.json")
        wanted = deck(plan["state"], job["seed"])
        echo = (path/"log.sparta").read_text().splitlines()
        reader.require((path/"common.in").read_text() == wanted and all(
            line in echo for line in wanted.splitlines() if not line.startswith("#")),
            "Realized deck differs from the sealed input")
        actual = reader.geometry.read_sparta((path/"sparta-readback.surf").read_bytes())
        reader.geometry.compare_facets(mesh, actual, "SPARTA half step")
        stdout = (path/"stdout.log").read_text()
        volume, = re.findall(r"^\s*(\S+) (\S+) = cell-wise and global flow volume$", stdout, re.M)
        reader.require(all(abs(float(v)-plan["expected_exterior_m3"]) < 1e-9 for v in volume)
                       and "94 0 = cells overlapping surfs" in stdout
                       and "1276 7 94 = cells outside/inside/overlapping surfs" in stdout,
                       "Changed native grid or volume")
        seed = mt.read_reset(path)
        reader.require(seed not in used, "Duplicate emitter initialization")
        used.add(seed)
        force, hits = native_force(stdout, np.loadtxt(path/"force-blocks.out"))
        values = reader.with_drag(force, plan["state"]["velocity"])
        for i, (force, count) in enumerate(zip(values, hits), 1):
            records.append(dict(job=name, seed=job["seed"], emitter_seed=seed, window=i,
                                hits=int(count), **{k+"_N": x for k, x in zip(reader.LABELS, force)}))
    dest.mkdir(parents=True)
    reader.csv_table(dest/"windows.csv", records)
    common.save(dest/"summary.json", dict(status="COMPLETE", plan_sha256=digest,
                burn_s=BURN*plan["dt_s"], window_s=WINDOW*plan["dt_s"], receipts=receipts,
                surface_hits=sum(r["hits"] for r in records),
                windows_sha256=common.digest(dest/"windows.csv")))


def execute(out, digest, dest, run):
    common.check(out/"plan.json", digest)
    p = common.verified_plan(out)
    for f, sha in p["source_sha256"].items():
        common.check(Path(f), sha)
    reader.require(p["design"] == DESIGN and list(SEEDS) == [j["seed"] for j in p["jobs"].values()],
                   "Unexpected SPARTA half-step design")
    if run:
        with mt.cpu_lanes(CORES):
            common.launch(out)
    readback(out, p, digest, dest)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("prepare", "run", "report"))
    cli.add_argument("campaign", type=Path)
    cli.add_argument("--plan-sha256")
    cli.add_argument("--output", type=Path)
    args = cli.parse_args()
    root = args.campaign.resolve()
    if args.action == "prepare":
        prepare(root)
    else:
        if not args.plan_sha256 or (args.action == "report" and args.output is None):
            cli.error("Supply the plan digest and a fresh output directory for report")
        execute(root, args.plan_sha256, args.output.resolve() if args.output else root/"report",
                args.action == "run")
