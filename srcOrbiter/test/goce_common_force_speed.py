#!/usr/bin/env python3
"""Qualify the second-speed slab control and run a sealed spacecraft comparison."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import copy
import fcntl
import math
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np

import goce_common_force as common
import goce_common_force_report as reader
import goce_sparta_slab as slab

CASE = "cll-s10-a45-o-pure"
STARTS = (2016210100, 216221100)
SLAB_SEEDS = tuple(range(216220001, 216220005))
ROUND2_SHA = "fe61e4fe58d923e937aa11209ba96480b478c2dd3c8e883b0d177e1e448cd5f8"
DOC = "GOCE_COMMON_FORCE_SPEED.md"
AMPS_KEYS = ("velocity", "gas_temperature_k", "wall_temperature_k", "mass_kg",
             "number_density_m3", "dynamic_pressure_pa",
             "cll_normal_energy_accommodation", "cll_tangential_momentum_accommodation")


def input_string(template, velocity, seed):
    """Keep the original stop request, physical temperatures and wall settings."""
    for field, value in (("velocity_m_s", ", ".join(f"{v:.17g}" for v in velocity)),
                         ("seed", str(seed))):
        template, count = re.subn(
            rf"^(\s*{field} = )[^\n]+$", lambda m: m[1]+value, template, flags=re.M)
        if count != 1:
            raise ValueError(f"Expected a single AMPS input assignment for {field}")
    return template


def prepare(out):
    """Read the documented two independent baselines before constructing any jobs."""
    orbiter = Path(__file__).resolve().parents[1]
    archive = orbiter.parent / "test_output/srcOrbiter"
    r2 = archive / "goce-publication-r2c-20261223"
    common.check(r2/"plan.json", ROUND2_SHA)
    baseline = common.verified_plan(r2)
    prior_report = common.load(r2/"report-exit.json")
    common.check(r2/"report/comparison.json", prior_report["comparison_sha256"])
    if prior_report["plan_sha256"] != ROUND2_SHA or prior_report["status"] != "PASS":
        raise ValueError("The accepted Round 2 common-geometry benchmark is required")
    prior = archive/"goce-v4-pure-o-round2-20261222"
    build = Path(baseline["executable"]["amps"]).parents[1]/"build-O_NRLMSIS.json"
    control, triangles = slab.read_amps(prior, build, case=CASE)
    if control["velocity"] != [2*v for v in baseline["state"]["velocity"]]:
        raise ValueError("Selected archived flow direction or speed has changed")
    oracle = common.load(prior/"plan.json")["jobs"][CASE]["reference_force_N"]
    if not np.allclose(control["analytic_reference_N"], oracle, rtol=1e-12, atol=0):
        raise ValueError("Recalculated slab oracle disagrees with the archive")
    control["slab_force_report"] = str(prior/CASE/"result.json")
    for engine, location in baseline["executable"].items():
        common.check(Path(location), baseline["executable_sha256"][engine])
    for name in ("amps-01", "sparta-01"):
        for filename, sha in baseline["jobs"][name]["input_sha256"].items():
            common.check(r2/name/filename, sha)

    # Freeze the audited Round 2 geometry and binary provenance. Save the
    # reader and launch tree, including imports, under its original layout.
    frozen = out/"frozen"
    frozen.mkdir(parents=True)
    for p in (r2/"frozen").iterdir():
        shutil.copyfile(p, frozen/p.name)
    shutil.copyfile(orbiter/DOC, frozen/DOC)
    shutil.copyfile(r2/"plan.json", frozen/"round2-plan.json")
    for subdir in ("tool", "test"):
        target = out/"source/srcOrbiter"/subdir
        target.mkdir(parents=True)
        # These are archived source files, not binaries or previous reports.
        for p in sorted((orbiter/subdir).glob("*.py")):
            shutil.copyfile(p, target/p.name)
    frozen_driver = out/"source/srcOrbiter/test/goce_common_force.py"
    common.check(frozen_driver, baseline["frozen_sha256"]["goce_common_force.py"])

    # At fixed mass, temperature, grid and time step, only the reservoir
    # inlet integral and dynamic pressure change. Recompute weight with
    # the same analytical inward normal flux and 500 injections per move.
    state = copy.deepcopy(baseline["state"])
    state.update({k: control[k] for k in AMPS_KEYS})
    widths = [b-a for a, b in zip(state["box_m"][::2], state["box_m"][1::2])]
    thermal = math.sqrt(2*slab.slab.KB*state["gas_temperature_k"]/state["mass_kg"])
    state["reservoir"] = common.reservoir(
        state["velocity"], widths, thermal, state["dt_s"], state["number_density_m3"])

    jobs = {}
    for name, spec in baseline["jobs"].items():
        engine, rank = name.split("-")
        i = int(rank)-1
        path = out/name
        path.mkdir()
        base = r2/(engine+"-01")
        seed = STARTS[reader.ENGINES.index(engine)] + 100*i
        for filename in spec["input_sha256"]:
            if filename != "common.in":
                shutil.copyfile(base/filename, path/filename)
        deck = (input_string((base/"common.in").read_text(), state["velocity"], seed)
                if engine == "amps" else common.sparta_deck(state, seed))
        (path/"common.in").write_text(deck)
        jobs[name] = dict(spec, seed=seed,
                          input_sha256={p.name: common.digest(p) for p in sorted(path.iterdir())})

    control_jobs = {}
    box = (triangles.min(axis=(0, 1)), triangles.max(axis=(0, 1)))
    for i, seed in enumerate(SLAB_SEEDS):
        name = f"slab-{i+1:02d}"
        path = out/name
        path.mkdir()
        (path/"surface.sparta").write_text(slab.surface(triangles))
        (path/"gas.species").write_text(f"O 15.9994 {control['mass_kg']:.17g} 0 0 0 0 0 1 0\n")
        deck = slab.deck(control, seed, .5, 1, 12, (0, 1, 2), *box)
        (path/"slab.in").write_text(deck)
        cpu = common.CORES[i % len(common.CORES)]
        control_jobs[name] = dict(seed=seed, cpu=cpu, burn_steps=slab.BURN, block_steps=slab.WINDOW,
                                  command=["taskset", "-c", str(cpu), baseline["executable"]["sparta"],
                                           "-in", "slab.in"],
                                  input_sha256={p.name: common.digest(p) for p in sorted(path.iterdir())})
    previous = {s["seed"] for s in baseline["jobs"].values()}
    proposed = [s["seed"] for s in (*jobs.values(), *control_jobs.values())]
    if len(set(proposed)) != len(proposed) or previous.intersection(proposed):
        raise ValueError("Reused solver seed")
    sources = {str(p.relative_to(out)): common.digest(p)
               for p in (out/"source").rglob("*.py")}
    result = dict(baseline, scope="Second documented pure-O CLL spacecraft speed. No flight or table scoring.",
                  revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=orbiter.parent,
                                                   text=True).strip(),
                  state=state, jobs=jobs, round2_plan_sha256=ROUND2_SHA,
                  native_slab_control=control, control_jobs=control_jobs,
                  source_sha256=sources, created_utc=common.stamp(),
                  frozen_sha256={p.name: common.digest(p) for p in sorted(frozen.iterdir())})
    reader.validate_design(result, STARTS)
    common.save(out/"plan.json", result)
    (out/"plan.sha256").write_text(common.digest(out/"plan.json")+"  plan.json\n")


def checked_plan(out):
    plan = common.verified_plan(out)
    for name, sha in plan["source_sha256"].items():
        common.check(out/name, sha)
    reader.validate_design(plan, STARTS)
    return plan


def slab_check(out, plan):
    """Use one average per SPARTA seed and both predeclared slab references."""
    control = plan["native_slab_control"]
    plan_sha = common.digest(out/"plan.json")
    for f, sha in control["file_sha256"].items():
        common.check(Path(f), sha)
    def lane(cpu):
        for name, job in plan["control_jobs"].items():
            if job["cpu"] != cpu:
                continue
            path = out/name
            for fname, sha in job["input_sha256"].items():
                common.check(path/fname, sha)
            if (path/"receipt.json").exists():
                common.verify_job(path, job, plan_sha)
                continue
            common.check(Path(plan["executable"]["sparta"]), plan["executable_sha256"]["sparta"])
            print(common.stamp(), "start", name, "CPU", cpu, flush=True)
            start = common.stamp()
            if set(p.name for p in path.iterdir()) != set(job["input_sha256"]):
                interrupted = path.with_name(name+".interrupted-"+start.replace(":", ""))
                path.rename(interrupted)
                path.mkdir()
                for fname in job["input_sha256"]:
                    shutil.copyfile(interrupted/fname, path/fname)
            with (path/"stdout.log").open("x") as log:
                rc = subprocess.run(job["command"], cwd=path, stdout=log,
                                    stderr=subprocess.STDOUT, check=False).returncode
            (path/"run.status").write_text(f"{rc}\n")
            files = ("force-blocks.out", "log.sparta", "stdout.log", "run.status")
            common.save(path/"receipt.json", dict(
                start_utc=start, end_utc=common.stamp(), returncode=rc, plan_sha256=plan_sha,
                output_sha256={f: common.digest(path/f) for f in files if (path/f).is_file()}))
            common.verify_job(path, job, plan_sha)
            if not all((path/f).is_file() for f in files):
                raise ValueError(f"Incomplete native control outputs in {path}")
    with ThreadPoolExecutor(max_workers=len(common.CORES)) as pool:
        list(pool.map(lane, common.CORES))
    axis = np.array(control["velocity"])/math.hypot(*control["velocity"])
    averages, hits = [], {}
    for name, job in plan["control_jobs"].items():
        path = out/name
        common.verify_job(path, job, plan_sha)
        stdout = (path/"stdout.log").read_text()
        for field in ("Collide attempts", "Collide occurs", "Particles stuck"):
            if re.findall(rf"^{field}\s*= (\d+)", stdout, re.M) != ["0", "0"]:
                raise ValueError(f"Nonzero or missing SPARTA control {field}")
        force, hit = slab.read_blocks(path/"force-blocks.out", job)
        averages.append(np.r_[force.mean(axis=0), (force @ axis).mean()])
        hits[name] = hit
    center = np.mean(averages, axis=0)
    se = np.std(averages, axis=0, ddof=1)/math.sqrt(len(averages))
    checks = {}
    for target, target_se in (("analytic_reference_N", np.zeros(4)),
                              ("amps_force_N", np.r_[control["amps_component_se_N"],
                                                     control["amps_drag_se_N"]])):
        body = np.array(control[target])
        difference = center - np.r_[body, body @ axis]
        combined = np.hypot(se, target_se)
        if np.any(combined <= 0):
            raise ValueError("Undefined statistical slab comparison")
        standardized = difference/combined
        limits = plan["combined_se_limits"]
        checks[target] = dict(difference_N=difference.tolist(), combined_se_N=combined.tolist(),
                              standardized=standardized.tolist(), passed=(abs(standardized)<=limits).tolist())
    complete = dict(status="PASS" if all(all(v["passed"]) for v in checks.values()) else "FAIL",
                    plan_sha256=plan_sha, hits=hits, checks=checks, sparta_mean_N=center.tolist(),
                    sparta_se_N=se.tolist())
    path = out/"slab-comparison.json"
    if path.exists():
        if complete != common.load(path):
            raise ValueError("Recalculated slab report differs from the seal")
    else:
        common.save(path, complete)
    return complete


def run(out):
    """Audit qualification before launching the shared native campaign."""
    plan = checked_plan(out)
    with (out/"campaign.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        control = slab_check(out, plan)
        print(common.stamp(), "slab control", control["status"], flush=True)
        if control["status"] != "PASS":
            return 1
        common.launch(out)
        destination = out/"report"
        if not destination.exists():
            report = reader.report(out, destination, STARTS)
            common.save(out/"report-exit.json", dict(
                status=report["status"], ended_utc=common.stamp(),
                comparison_sha256=common.digest(destination/"comparison.json")))
        sealed = common.load(out/"report-exit.json")
        common.check(destination/"comparison.json", sealed["comparison_sha256"])
        return int(sealed["status"] != "PASS")


def status(out):
    plan = checked_plan(out)
    control = out/"slab-comparison.json"
    label = common.load(control)["status"] if control.is_file() else "pending"
    print(f"slab control {label}")
    for title, jobs in (("slab", plan["control_jobs"]), ("spacecraft", plan["jobs"])):
        complete = active = errors = 0
        for name in jobs:
            path = out/name
            if (path/"receipt.json").is_file():
                if common.load(path/"receipt.json")["returncode"] == 0:
                    complete += 1
                else:
                    errors += 1
            elif (path/"stdout.log").is_file():
                active += 1
        print(f"{title} plan {len(jobs)}; finished {complete}; started {active}; "
              f"queued {len(jobs)-complete-active-errors}; errors {errors}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "run", "status", "report"))
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--output", type=Path, help="New directory for an independent report")
    args = parser.parse_args()
    out = args.campaign.resolve()
    if args.action == "prepare":
        prepare(out)
    elif args.action == "run":
        raise SystemExit(run(out))
    elif args.action == "status":
        status(out)
    else:
        if args.output is None:
            parser.error("report requires --output")
        checked_plan(out)
        result = reader.report(out, args.output.resolve(), STARTS)
        raise SystemExit(int(result["status"] != "PASS"))
