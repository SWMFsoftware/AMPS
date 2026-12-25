"""Fresh single-rank S=10 AMPS trajectories for the analytical slab diagnostic.

Freeze the entire roster, number of scored moves and analysis contract before
starting the solver. No spacecraft job or qualification decision lives here.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import math
import os
from pathlib import Path
import random
import shutil
import subprocess

import numpy as np

import goce_common_force as common
import goce_slab_moments as moments
import goce_slab_single_species as single
import goce_sparta_slab as slab


BASE = common.ARCHIVE/"goce-v4-pure-o-round2-20261222"
BASE_SHA = "4d2c954a692f2a6686956ce2ff16cf7810462ed1ff6e8c4cf71276c15b72710e"
CASE = "cll-s10-a45-o-pure"
CPU = tuple(range(18))
WINDOWS = [25, 50, 100, 200, 400, 800] + [1000]*17
REPLICATES = 512
ROSTER = random.Random(2026122405).sample(range(1100000000, 1200000000), REPLICATES)
OBSERVABLES = ("run.log", "run.status", "PT/plots/force.json", "PT/plots/force-history.jsonl",
               "PT/plots/force-components.jsonl", "PT/plots/drag-coefficient-test.dat",
               "PT/plots/VolumeMesh.dat", "PT/plots/SurfaceTriangulation.dat")

DESIGN = """Diagnostic of the fixed V4 collisionless CLL oxygen slab, S=10, 45 degrees.
Primary: mean signed drag minus the independent full-Maxwellian panel integral in N,
with two-sided pointwise 95% Student interval over 512 independent run seed means.
Average all 17 equal 1000-slot windows after the native startup through output 5.
Use identical exposure for every run. No substitutions, optional stopping, excluding
outliers or interim scientific decisions. A missing or invalid job blocks the estimate.
Secondary: Cartesian components, count and impulse decomposition, first vs last
window contrast, observed vs analytical Poisson spread, and comparison against
the separate 512-seed SPARTA cohort using the Welch interval on trajectory means.
Intervals are marginal and conditional on independent seeds. Do not apply any
correction to either solver. Retain the earlier four-seed gate and spacecraft hold."""


def theory(state, spec):
    """Check the independent recoil quadratures and predict exposure in SI units."""
    box, dt, panels = moments.geometry(BASE/CASE/"PT/plots/VolumeMesh.dat")
    velocity = np.array(state["velocity"])
    std = math.sqrt(moments.slab.KB*state["gas_temperature_k"]/state["mass_kg"])
    # A constant-weight reference of 500 is compiled into the archived build.
    # The expected impact count depends on W/dt, not on printed precision of dt.
    weight_rate = moments.weight_rate(box, velocity, std, 500)
    for order in (64, 96):
        rate, force, second = moments.steady(panels, velocity, state["mass_kg"],
                                             "cll", spec["coefficient"], order)
        if not np.allclose(force, state["analytic_reference_N"], rtol=1e-12, atol=0):
            raise ValueError("Independent panel force calculations disagree")
    if not math.isclose(dt, state["amps_dt_s"], rel_tol=5e-7):
        raise ValueError("Mesh spacing and printed time step disagree")
    return dict(expected_drag_N=float(force @ velocity/np.linalg.norm(velocity)),
                expected_force_N=force.tolist(), expected_hits_per_move=rate/weight_rate,
                weight_per_step_s_inv=weight_rate, mesh_dt_s=dt,
                expected_SE_N=math.sqrt(second*weight_rate/(sum(WINDOWS[6:])*REPLICATES)))


def prepare(out):
    """Only seed and number of iterations differ from the historical AMPS deck."""
    common.check(BASE/"plan.json", BASE_SHA)
    old = common.load(BASE/"plan.json")
    spec = old["jobs"][CASE]
    build_path = Path(spec["build_receipt"])
    state, _ = slab.read_amps(BASE, build_path, case=CASE)
    build = common.load(build_path)
    root = Path(build["tree"])/"build"
    for filename, digest in build["generated_source_sha256"].items():
        common.check(root/filename, digest)
    if ("maxReferenceInjectedParticleNumber=500;" not in (root/"pic/pic_weight_time.cpp").read_text()
            or "_RND_MODE_ _RND_MODE_MERSENNE_TWISTER_" not in (root/"general/rnd.h").read_text()
            or single.COLLISIONS_OFF not in (root/"pic/picGlobal.dfn").read_text()):
        raise ValueError("Wrong AMPS weight setting, RNG or collision configuration")
    oracle = theory(state, spec)
    template = (BASE/CASE/"slab.in").read_text()
    original_seed = f"seed = {spec['seed']}\n"
    # The native loop stops on the first output whose zero-based index
    # exceeds the input. The first 25-slot window spans 24 actual moves.
    request = f"iterations = {sum(spec['windows'])-2}\n"
    if template.count(original_seed) != 1 or template.count(request) != 1:
        raise ValueError("Unexpected baseline input")
    out.mkdir(parents=True)
    frozen = out/"frozen"
    frozen.mkdir()
    for module in (common, moments, single, slab, moments.slab):
        shutil.copy2(module.__file__, frozen)
    for source in (Path(__file__), Path(__file__).with_name("goce_slab_advanced.py"), build_path):
        shutil.copy2(source, frozen)
    jobs = {}
    for i, seed in enumerate(ROSTER):
        name = f"trial-{i+1:03d}"
        dest = out/name
        dest.mkdir()
        text = template.replace(original_seed, f"seed = {seed}\n")
        text = text.replace(request, f"iterations = {sum(WINDOWS)-2}\n")
        (dest/"slab.in").write_text(text)
        shutil.copyfile(BASE/CASE/"goce.bdf", dest/"goce.bdf")
        common.check(dest/"goce.bdf", old["mesh_sha256"])
        cpu = CPU[i % len(CPU)]
        pin = ["/usr/bin/taskset", "-c", str(cpu)]
        cmd = pin+["/usr/bin/mpiexec", "-n", "1", "--bind-to", "none"]+pin+[
            build["executable"], "-i", "slab.in", "-case", CASE]
        jobs[name] = dict(seed=seed, cpu=cpu, command=cmd, input_sha256={
            f: common.digest(dest/f) for f in ("goce.bdf", "slab.in")})
    common.save(out/"plan.json", dict(
        design=DESIGN, created_utc=common.stamp(), source_sha256=BASE_SHA, source_case=CASE,
        configuration=spec, state=state, reference=oracle, jobs=jobs, windows=WINDOWS,
        script_revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        frozen_sha256={p.name: common.digest(p) for p in frozen.iterdir()},
        map_sha256=common.digest(BASE/CASE/"PT/plots/OrbiterProjectionArea.dat")))
    (out/"plan.sha256").write_text(common.digest(out/"plan.json")+"  plan.json\n")
    print(common.digest(out/"plan.json"), oracle)


def verify(out):
    """Validate local run inputs, code and seed ordering before any launch."""
    p = common.verified_plan(out)
    common.check(BASE/"plan.json", BASE_SHA)
    cfg = p["configuration"]
    common.check(Path(cfg["executable"]), cfg["executable_sha256"])
    common.check(Path(cfg["build_receipt"]), cfg["build_receipt_sha256"])
    if (p["design"] != DESIGN or p["windows"] != WINDOWS or p["source_sha256"] != BASE_SHA or
            cfg != common.load(BASE/"plan.json")["jobs"][CASE] or
            [v["seed"] for v in p["jobs"].values()] != ROSTER):
        raise ValueError("Campaign has changed")
    for name, job in p["jobs"].items():
        for f, sha in job["input_sha256"].items():
            common.check(out/name/f, sha)
    return p


def launch(out, expected):
    """Resume interrupted trajectories from the same deck without replacing evidence."""
    common.check(out/"plan.json", expected)
    p = verify(out)
    for f, sha in p["frozen_sha256"].items():
        if f.endswith(".py"):
            common.check(Path(__file__).with_name(f), sha)
    if not set(CPU).issubset(os.sched_getaffinity(0)):
        raise ValueError("Required CPU lanes unavailable")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

    def lane(cpu):
        for name, job in p["jobs"].items():
            if job["cpu"] != cpu:
                continue
            path = out/name
            if (path/"receipt.json").exists():
                common.verify_job(path, job, expected)
                continue
            # An interruption may have left a partial execution. Preserve
            # it under a different name before restarting from time zero.
            if set(f.name for f in path.iterdir()) != set(job["input_sha256"]):
                prior = out/(name+"-interrupted-"+common.stamp().replace(":", ""))
                path.rename(prior)
                path.mkdir()
                for f in job["input_sha256"]:
                    shutil.copyfile(prior/f, path/f)
            for f, sha in job["input_sha256"].items():
                common.check(path/f, sha)
            start = common.stamp()
            print(start, "START", name, flush=True)
            with (path/"run.log").open("x") as log:
                rc = subprocess.run(job["command"], cwd=path, stdout=log, stderr=subprocess.STDOUT,
                                    env=env, pass_fds=(lock.fileno(),)).returncode
            (path/"run.status").write_text(f"{rc}\n")
            if rc:
                raise RuntimeError(f"Native exit {rc} in {path}")
            # The existing V4 reader checks model switches, runtime metadata,
            # mesh, exposure, mass and final force ledgers. A statistical miss
            # in a single window never stops a run or changes its inclusion.
            spec = dict(p["configuration"], windows=WINDOWS, seed=job["seed"])
            single.audit(path, CASE, spec, common.load(BASE/"plan.json"))
            # Retain one copy of the 111 MiB deterministic projection map.
            # Replace only freshly generated, byte-identical copies by links
            # to the first trial, never touching the historical archive.
            surface = path/"PT/plots/OrbiterProjectionArea.dat"
            first = out/"trial-001/PT/plots/OrbiterProjectionArea.dat"
            if (name != "trial-001" and (out/"trial-001/receipt.json").exists()
                    and common.digest(surface) == p["map_sha256"] == common.digest(first)):
                link = surface.with_suffix(".link")
                link.symlink_to(os.path.relpath(first, surface.parent))
                link.replace(surface)
            result = dict(command=job["command"], start_utc=start, end_utc=common.stamp(),
                          plan_sha256=expected, returncode=rc,
                          output_sha256={f: common.digest(path/f) for f in OBSERVABLES})
            common.save(path/"receipt.tmp", result)
            (path/"receipt.tmp").rename(path/"receipt.json")
            common.verify_job(path, job, expected)
            print(common.stamp(), "VERIFIED", name, flush=True)

    with (out/"worker.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with ThreadPoolExecutor(max_workers=len(CPU)) as pool:
            list(pool.map(lane, CPU))
    print(common.stamp(), "COMPLETE", len(p["jobs"]), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "run"))
    parser.add_argument("directory", type=Path)
    parser.add_argument("--expected-plan")
    args = parser.parse_args()
    if args.stage == "prepare":
        prepare(args.directory.resolve())
    else:
        launch(args.directory.resolve(), args.expected_plan)
