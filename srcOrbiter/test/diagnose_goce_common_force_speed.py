#!/usr/bin/env python3
"""Diagnose a recorded S=10 slab miss without changing its registered verdict."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import math
from pathlib import Path
import re
import subprocess

import numpy as np

import goce_common_force as common
import goce_common_force_report as reader
import goce_sparta_slab as slab

# Each of the existing SPARTA slab controls uses an independent four-seed
# cohort. A fresh nominal arm estimates seed scatter in the failed setup.
SEED_BASE = 216222000


def plan(source, out):
    base = common.verified_plan(source)
    qualification = source/"slab-comparison.json"
    old = common.load(qualification)
    if old["status"] != "FAIL" or old["plan_sha256"] != common.digest(source/"plan.json"):
        raise ValueError("A sealed S=10 qualification miss is required")
    control, old_jobs = base["native_slab_control"], base["control_jobs"]
    old_surface = source/"slab-01/surface.sparta"
    old_species = source/"slab-01/gas.species"
    for f in (old_surface, old_species):
        common.check(f, old_jobs["slab-01"]["input_sha256"][f.name])
    # The archived slab format has a descriptive first line without a
    # comment marker. The geometry reader expects counts after that line.
    mesh = reader.geometry.read_sparta(old_surface.read_bytes().partition(b"\n")[2])
    triangles = np.asarray(mesh.ordered_facets(), dtype=float)
    binary = Path(base["executable"]["sparta"])
    common.check(binary, base["executable_sha256"]["sparta"])
    out.mkdir(parents=True)
    jobs = {}
    for arm_idx, (arm, (pad, subdivisions, cells, axes)) in enumerate(slab.ARMS.items()):
        rotated = triangles[:, :, list(axes)]
        lo, hi = rotated.min(axis=(0, 1)), rotated.max(axis=(0, 1))
        for i in range(4):
            name = f"{arm}-{i+1}"
            seed = SEED_BASE+100*arm_idx+i
            cpu = common.CORES[(4*arm_idx+i) % len(common.CORES)]
            path = out/name
            path.mkdir()
            (path/"surface.sparta").write_text(slab.surface(rotated))
            (path/"gas.species").write_bytes(old_species.read_bytes())
            (path/"slab.in").write_text(slab.deck(control, seed, pad, subdivisions, cells, axes, lo, hi))
            jobs[name] = dict(
                cpu=cpu, seed=seed, arm=arm, axes=axes, subdivisions=subdivisions,
                command=["taskset", "-c", str(cpu), str(binary), "-in", "slab.in"],
                burn_steps=slab.BURN*subdivisions, block_steps=slab.WINDOW*subdivisions,
                input_sha256={f.name: common.digest(f) for f in sorted(path.iterdir())})
    common.save(out/"plan.json", dict(
        scope="Exploratory, four fresh matched controls for the S=10 slab miss",
        source_sha256=common.digest(source/"plan.json"), qualification_sha256=common.digest(qualification),
        driver_sha256=common.digest(Path(__file__)), sparta_sha256=common.digest(binary),
        control=control, jobs=jobs))
    (out/"plan.sha256").write_text(common.digest(out/"plan.json")+"  plan.json\n")


def run(out):
    plan_sha = (out/"plan.sha256").read_text().split()[0]
    common.check(out/"plan.json", plan_sha)
    spec = common.load(out/"plan.json")
    common.check(Path(__file__), spec["driver_sha256"])
    def lane(cpu):
        for name, job in spec["jobs"].items():
            if job["cpu"] != cpu:
                continue
            path = out/name
            for f, sha in job["input_sha256"].items():
                common.check(path/f, sha)
            common.check(Path(job["command"][3]), spec["sparta_sha256"])
            if (path/"receipt.json").is_file():
                common.verify_job(path, job, plan_sha)
                continue
            print(common.stamp(), "start", name, flush=True)
            with (path/"stdout.log").open("x") as log:
                rc = subprocess.run(job["command"], cwd=path, stdout=log, stderr=subprocess.STDOUT).returncode
            (path/"run.status").write_text(f"{rc}\n")
            files = ("stdout.log", "run.status", "force-blocks.out", "log.sparta")
            common.save(path/"receipt.json", dict(
                returncode=rc, plan_sha256=plan_sha,
                output_sha256={f: common.digest(path/f) for f in files if (path/f).is_file()}))
            common.verify_job(path, job, plan_sha)
            if not all((path/f).is_file() for f in files):
                raise ValueError(f"Missing native output in {path}")
    with ThreadPoolExecutor(max_workers=len(common.CORES)) as pool:
        list(pool.map(lane, common.CORES))

    state = spec["control"]
    axis = np.array(state["velocity"])/math.hypot(*state["velocity"])
    reference = np.array(state["analytic_reference_N"])
    reference = np.r_[reference, reference @ axis]
    averages = {arm: [] for arm in slab.ARMS}
    detail = {}
    for name, job in spec["jobs"].items():
        path = out/name
        common.verify_job(path, job, plan_sha)
        force, hits = slab.read_blocks(path/"force-blocks.out", job)
        stdout = (path/"stdout.log").read_text()
        for field in ("Collide attempts", "Collide occurs", "Particles stuck"):
            if re.findall(rf"^{field}\s*= (\d+)", stdout, re.M) != ["0", "0"]:
                raise ValueError(f"Unexpected {field} in {name}")
        force = force[:, np.argsort(job["axes"])]
        vectors = np.column_stack((force, force @ axis))
        averages[job["arm"]].append(vectors.mean(axis=0))
        detail[name] = dict(hit_count=hits, blocks_N=vectors.tolist())
    groups = {arm: reader.summarize(values) for arm, values in averages.items()}
    nominal = groups["nominal"]
    rows = []
    for arm, group in groups.items():
        relative = (group["mean"]-reference)/abs(reference)
        row = dict(arm=arm, relative_to_analytic=relative.tolist(),
                   group={k: v.tolist() for k, v in group.items()})
        if arm != "nominal":
            d = group["mean"]-nominal["mean"]
            se = np.hypot(group["se"], nominal["se"])
            row.update(delta_vs_nominal_N=d.tolist(), combined_se_N=se.tolist(),
                       delta_vs_nominal_in_combined_se=(d/se).tolist())
        rows.append(row)
    common.save(out/"diagnosis.json", dict(status="EXPLORATORY", plan_sha256=plan_sha,
                                          analytic_N=reference.tolist(), controls=rows, jobs=detail))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("plan", "run"))
    cli.add_argument("output", type=Path)
    cli.add_argument("--source", type=Path)
    args = cli.parse_args()
    if args.action == "plan":
        if args.source is None:
            cli.error("plan requires --source")
        plan(args.source.resolve(), args.output.resolve())
    else:
        run(args.output.resolve())
