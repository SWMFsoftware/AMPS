#!/usr/bin/env python3
"""Plan, run and audit the GOCE Round 3 mixture and groove experiments."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np

import goce_drifting_slab as slab
import goce_slab_single_species as single
from goce_slab_round3 import V6_CPUS, V6_SPECIES, V7_CPUS


GROOVE_WINDOWS = (25, 50, 100, 200, 400, 800, 1000, 1000, 1000)
GROOVE_REPEATS = 8
ALPHA_LIMIT = 4.0


def load(path):
    return json.loads(path.read_text())


def trusted(path):
    receipt = load(path)
    executable = Path(receipt["executable"])
    if receipt["status"] != "READY" or slab.digest(executable) != receipt["executable_sha256"]:
        raise ValueError(f"Build receipt fails verification: {path}")
    return receipt


def filter_species(deck, active, occurrences):
    pattern = re.compile(r"(?m)^    #begin species: (\w+)\n(?:^      .+\n)+^    #end species\n")
    labels = sorted(match.group(1) for match in pattern.finditer(deck))
    if labels != sorted(list(slab.MASS)*occurrences):
        raise ValueError("Missing upstream or wall species in the frozen seven-gas template")
    return pattern.sub(lambda match: match.group(0) if match.group(1) in active else "", deck)


def prepare_job(folder, build, receipt, mesh, text, label, cpu):
    folder.mkdir()
    target = folder / "goce.bdf"
    deck = folder / "slab.in"
    shutil.copyfile(mesh, target)
    deck.write_text(text)
    pin = ["taskset", "--cpu-list", str(cpu)]
    return dict(name=label, mesh_sha256=slab.digest(target), input_sha256=slab.digest(deck), cpu=cpu,
                executable=build["executable"], executable_sha256=build["executable_sha256"],
                build_receipt=str(receipt), build_receipt_sha256=slab.digest(receipt),
                command=pin + ["mpiexec", "-n", "1", "--bind-to", "none"] + pin +
                [build["executable"], "-i", "slab.in", "-case", label])


def mixture_plan(output, builds, pure_builds, round2, controls):
    companion = load(round2 / "plan.json")
    original = load(controls / "plan.json")
    if original["matched_mixture_plan_sha256"] != slab.digest(round2 / "plan.json"):
        raise ValueError("The prior oxygen controls must be tied to this exact mixture template")
    output.mkdir(parents=True)
    jobs, reuse = {}, {}
    for law in ("dria", "cll"):
        source_name = f"{law}-s5-a45-o"
        source = companion["cases"][source_name]
        p = round2 / source_name
        if slab.digest(p / "slab.in") != source["input_sha256"] or slab.digest(p / "goce.bdf") != companion["mesh_sha256"]:
            raise ValueError("Mutated Round 2 velocity or mesh template")
        key = f"{source_name}-pure"
        original_job = original["jobs"][key]
        control = controls / key
        if (original_job["velocity_m_s"] != source["velocity_m_s"] or original_job["windows"] != source["windows"]
                or original_job["coefficient"] != source["coefficient"] or original_job["species"] != "O_NRLMSIS"
                or original_job["projected_area_m2"] != source["projected_area_m2"]
                or original_job["characteristic_speed_m_s"] != source["characteristic_speed_m_s"]
                or slab.digest(control / "slab.in") != original_job["input_sha256"]
                or slab.digest(control / "goce.bdf") != companion["mesh_sha256"]):
            raise ValueError("Pure oxygen control has different physical conditions")
        reused = control / "result.json"
        if load(reused)["status"] != "RECORDED":
            raise ValueError("Missing prior oxygen force audit")
        reuse[law] = dict(case=key, path=str(control), result_sha256=slab.digest(reused), input_sha256=original_job["input_sha256"])
        for group in (V6_SPECIES, ("N2_NRLMSIS",), ("HE_NRLMSIS",)):
            # V6 retains one physical U, temperature, mesh, and dt for
            # every species. In particular the V5 speed-scaled N2 and He
            # decks would solve different flow states and are never reused.
            tag = "mix" if len(group) > 1 else group[0].split("_")[0].lower()
            name = f"{law}-v6-{tag}"
            receipt = builds / "build-V6-mixture.json" if len(group) > 1 else pure_builds / f"build-{group[0]}.json"
            binary = trusted(receipt)
            seed = 1733600000 + 100*len(jobs)
            text = filter_species((p / "slab.in").read_text(), group, 2)
            text = text.replace(f"#begin case: {source_name}\n", f"#begin case: {name}\n").replace(f"seed = {source['seed']}\n", f"seed = {seed}\n")
            job = prepare_job(output / name, binary, receipt, p / "goce.bdf", text, name, V6_CPUS[len(jobs)%len(V6_CPUS)])
            job.update(group=group, seed=seed, windows=source["windows"], characteristic_speed_m_s=source["characteristic_speed_m_s"],
                       velocity_m_s=source["velocity_m_s"], coefficient=source["coefficient"], wall=law,
                       grid_sha256=source["native_grid_sha256"])
            jobs[name] = job
    slab.write_json(output / "plan.json", dict(test="V6", jobs=jobs, reused_oxygen=reuse,
                    round2_plan_sha256=slab.digest(round2 / "plan.json"), original_controls_sha256=slab.digest(controls / "plan.json"),
                    force_limit_sigma=ALPHA_LIMIT, cpus=V6_CPUS, driver_sha256=slab.digest(Path(__file__))))


def groove_plan(output, builds, pure_builds, fixtures, oracle):
    reference = load(oracle)["cases"]
    output.mkdir(parents=True)
    jobs, keys = {}, {}
    for replicate in range(1, GROOVE_REPEATS+1):
        for angle in (60, 90):
            for law in ("specular", "diffuse"):
                key = f"{law}-{angle}"
                name = f"{key}-r{replicate}"
                mesh = fixtures / f"groove-{angle}.bdf"
                fpath = fixtures / f"groove-{angle}.json"
                condition = load(fpath)
                if slab.digest(mesh) != condition["mesh_sha256"]:
                    raise ValueError("V7 oracle fixture and linked geometry are not identical")
                if reference[key]["geometry_sha256"]!=slab.digest(fpath) or reference[key]["bdf_sha256"]!=slab.digest(mesh):
                    raise ValueError("Frozen V7 force reference used a different geometry")
                seed = 1733700000 + 100*len(jobs)
                text = slab.make_deck(name, seed, condition["velocity_m_s"], law)
                text = filter_species(text, (condition["species"],), 1)
                text = text.replace(f"iterations = {sum(slab.WINDOWS)-2}", f"iterations = {sum(GROOVE_WINDOWS)-2}")
                variants = ("instrumented", "native") if replicate == 1 else ("instrumented",)
                for variant in variants:
                    receipt = builds / "build-V7-observer.json" if variant=="instrumented" else pure_builds / "build-O_NRLMSIS.json"
                    jobname = name if variant=="instrumented" else name+"-native"
                    job = prepare_job(output / jobname, trusted(receipt), receipt, mesh, text, name, V7_CPUS[len(jobs)%len(V7_CPUS)])
                    job.update(group=[condition["species"]], seed=seed, windows=GROOVE_WINDOWS, characteristic_speed_m_s=8000.0,
                               velocity_m_s=condition["velocity_m_s"], coefficient={}, wall=law, category=key,
                               variant=variant, replicate=replicate, angle=angle, fixture=str(fpath), fixture_sha256=slab.digest(fpath))
                    jobs[jobname] = job
                keys[key] = condition["mesh_sha256"]
    slab.write_json(output / "plan.json", dict(test="V7", jobs=jobs, categories=keys, force_limit_sigma=ALPHA_LIMIT,
                    oracle_file=str(oracle), oracle_sha256=slab.digest(oracle),
                    score_window="last complete 1000 slots after 3574 moves", cpus=V7_CPUS, driver_sha256=slab.digest(Path(__file__))))


def startup_receipt(work, job):
    text = (work / "run.log").read_text()
    if "GOCE normal-flux injection enabled" not in text:
        raise ValueError("Missing the corrected boundary-flux startup receipt")
    times = dict(re.findall(r"AMPS: Global Time Step \(([^)]+)\) = ([0-9.eE+-]+)", text))
    if set(times) != set(job["group"]):
        raise ValueError("The native time-step species do not match the compiled gas set")
    return times


def verify_native_groove(surface, job):
    """Check the loaded mesh including all lips and both closed end faces."""
    fixture = Path(job["fixture"])
    if slab.digest(fixture)!=job["fixture_sha256"]:
        raise ValueError("Original finite groove fixture changed")
    expected = load(fixture)
    lines = surface.read_text().splitlines()
    npoints, ntriangles = map(int, re.search(r"N=(\d+), E=(\d+)",lines[1]).groups())
    if (npoints,ntriangles)!=(len(expected["points_m"]),len(expected["triangles_0based"])):
        raise ValueError("The linked mover loaded a different finite-body mesh")
    coords = np.array([list(map(float,line.split()[:3])) for line in lines[2:2+npoints]])
    triangles = np.array([list(map(int,line.split())) for line in lines[2+npoints:2+npoints+ntriangles]])-1
    if not np.array_equal(triangles,expected["triangles_0based"]) or not np.allclose(coords,expected["points_m"],rtol=5.1e-7,atol=5e-14):
        raise ValueError("Native groove connectivity, metres or face winding differ")
    # pic_cut_cells.cpp stores one native xyz double vector per oriented
    # face. Compare those actual mover normals, not the normals inferred
    # from winding alone or the partial per-vertex Tecplot visualization.
    (native_normals,) = list(surface.parents[2].glob("amr.sig=*.TriangulationExternalNormalVector.bin"))
    native = np.fromfile(native_normals,dtype=np.float64).reshape(ntriangles,3)
    if not np.allclose(native,expected["outward_normals"],rtol=2e-11,atol=2e-11):
        raise ValueError("Actual oriented mover normals differ from the oracle geometry")


def native_result(work, job, test):
    plots = work / "PT/plots"
    history = [json.loads(line) for line in (plots/"force-history.jsonl").read_text().splitlines()]
    force = load(plots/"force.json")
    if ([f["sample_length_iterations"] for f in history] != job["windows"] or history[-1]!=force
            or [f["output_number"] for f in history]!=list(range(len(history)))):
        raise ValueError("AMPS output does not match the frozen sample schedule")
    if (force["runtime_input"]["case"]!=job["name"] or force["random_seed"]["run_seed"]!=job["seed"]
            or force["mpi_processes"]!=1 or force["openmp_threads_per_process"]!=1):
        raise ValueError("Native case, seed or process layout changed")
    inf = force["inflow"]
    wall = force["gas_surface_interaction"]
    if (not np.allclose(inf["velocity_m_s"], job["velocity_m_s"], rtol=1e-13, atol=0) or inf["temperature_k"]!=slab.GAS_K
            or wall["wall_temperature_k"]!=slab.WALL_K or wall["model"]!=dict.fromkeys(job["group"], job["wall"])):
        raise ValueError("Native incoming flow or wall changed")
    if (set(g["name"] for g in inf["species"])!=set(job["group"]) or any(
            g["number_density_m-3"]!=slab.DENSITY or not math.isclose(g["mass_kg"], slab.MASS[g["name"]], rel_tol=1e-13)
            for g in inf["species"])):
        raise ValueError("Wrong runtime gas, density or mass")
    echo = dict(s.split("=",1) for s in (plots/"drag-coefficient-test.dat").read_text().splitlines() if "=" in s)
    if int(echo["iterations"])!=sum(job["windows"])-2 or not math.isclose(
            float(echo["characteristic_speed_m_s"]), job["characteristic_speed_m_s"], rel_tol=5.01e-10):
        raise ValueError("Incorrect native time-step or output threshold")
    for species in job["group"]:
        for key, val in job["coefficient"].items():
            if not math.isclose(float(echo[f"species.{species}.{key}"]), val, rel_tol=5.01e-10):
                raise ValueError(f"Wrong native wall coefficient {key} for {species}")
    if test=="V6" and slab.digest(plots/"VolumeMesh.dat")!=job["grid_sha256"]:
        raise ValueError("The V6 native grid is different from the frozen common fixture")
    if test=="V7":
        verify_native_groove(plots/"SurfaceTriangulation.dat",job)
    time_steps = startup_receipt(work, job)
    total, gases = force["total"], force["species"]
    if (sum(row["hits"] for row in gases)!=total["hits"]
            or not np.allclose(np.sum([row["force_N"] for row in gases],axis=0), total["force_N"], atol=1e-15, rtol=1e-11)):
        raise ValueError("Native species force decomposition did not close")
    result = dict(status="RECORDED", force_history_sha256=slab.digest(plots/"force-history.jsonl"),
                  component_history_sha256=slab.digest(plots/"force-components.jsonl"),
                  total=total, gases=gases, global_steps_s=time_steps,
                  previous_equal_window=history[-2]["total"] if job["windows"][-2]==job["windows"][-1] else None)
    if test=="V7" and job["variant"]=="instrumented":
        text = (work/"run.log").read_text().splitlines()
        prefix = "GOCE_GROOVE_REPEAT "
        repeated = [json.loads(line[len(prefix):]) for line in text if line.startswith(prefix)]
        if len(repeated)!=len(history):
            raise ValueError("Missing one or more repeat-momentum force windows")
        for r,f in zip(repeated,history):
            if (r["output_number"]!=f["output_number"] or r["sample_slots"]!=f["sample_length_iterations"]
                    or r["first_hits"]+r["repeat_hits"]!=f["total"]["hits"]
                    or not np.allclose(np.add(r["first_force_N"],r["repeat_force_N"]),f["total"]["force_N"],atol=1e-15,rtol=2e-11)):
                raise ValueError("Repeat-hit force or count fails native force closure")
        label = "GOCE_CONVERGENCE_INVENTORY "
        (budget,) = [json.loads(line[len(label):]) for line in text if line.startswith(label)]
        (species_budget,) = budget["species"]
        if (species_budget["injected"]!=species_budget["escaped"]+species_budget["remaining"]
                or species_budget["absorbed"] or budget["initial"] or budget["reflected_absorbed"]
                or budget["first_reflections"]!=budget["reflected_escapes"]+budget["remaining_reflected"]):
            raise ValueError("A wall-reflected or total particle inventory fails closure")
        result.update(repeats=repeated[-1], previous_repeats=repeated[-2], budget=budget)
    return result


def run(output):
    plan = load(output / "plan.json")
    if slab.digest(Path(__file__))!=plan["driver_sha256"]:
        raise ValueError("Frozen launcher or scientific readout changed")
    if any((output/folder/"run.log").exists() for folder in plan["jobs"]):
        raise ValueError("Use a fresh output plan to preserve existing native records")
    with (output/"launch.receipt").open("x") as receipt:
        receipt.write(f"plan_sha256={slab.digest(output/'plan.json')}\nlauncher_pid={os.getpid()}\n")

    def lane(cpu):
        for folder, job in plan["jobs"].items():
            if job["cpu"]!=cpu:
                continue
            work = output/folder
            try:
                for path, key in ((work/"slab.in", "input_sha256"), (work/"goce.bdf", "mesh_sha256"),
                                  (Path(job["executable"]), "executable_sha256"), (Path(job["build_receipt"]), "build_receipt_sha256")):
                    if slab.digest(path)!=job[key]:
                        raise ValueError(f"Frozen digest changed for {path}")
                with (work/"run.log").open("x") as log:
                    p = subprocess.run(job["command"],cwd=work,stdout=log,stderr=subprocess.STDOUT,env=dict(os.environ,OMP_NUM_THREADS="1"))
                (work/"run.status").write_text(f"{p.returncode}\n")
                if p.returncode:
                    raise ValueError(f"AMPS returned {p.returncode}")
                record = native_result(work,job,plan["test"])
            except (OSError,ValueError,KeyError,IndexError) as exc:
                record = dict(status="ERROR",reason=str(exc))
            slab.write_json(work/"result.json", record)
            print(folder,record["status"],flush=True)

    with ThreadPoolExecutor(max_workers=len(plan["cpus"])) as pool:
        list(pool.map(lane,plan["cpus"]))
    report(output)


def compare_force(a,b,limit):
    dx = np.subtract(a["force_N"],b["force_N"])
    sd = np.hypot(a["sigma_force_N"],b["sigma_force_N"])
    drag = (a["drag_N"]-b["drag_N"])/math.hypot(a["sigma_drag_N"],b["sigma_drag_N"])
    z = dx/sd
    return dict(status="PASS" if max(np.max(np.abs(z)),abs(drag))<=limit else "FAIL", delta_force_N=dx.tolist(),
                component_z=z.tolist(), drag_z=drag)


def mixture_report(plan, rows):
    results = {}
    for law,key in plan["reused_oxygen"].items():
        mix,n2,he = [rows[f"{law}-v6-{spec}"] for spec in ("mix","n2","he")]
        if any(v["status"]!="RECORDED" for v in (mix,n2,he)):
            results[law] = dict(status="PENDING")
            continue
        old = Path(key["path"])
        if slab.digest(old/"result.json")!=key["result_sha256"] or slab.digest(old/"slab.in")!=key["input_sha256"]:
            raise ValueError("Oxygen control changed after the V6 plan was frozen")
        pure_o = load(old/"PT/plots/force.json")["total"]
        dt = load(old/"result.json")["native_dt_s"]
        if any(float(t)!=dt for r in (mix,n2,he) for t in r["global_steps_s"].values()):
            raise ValueError("Pure and mixture species must share the same measured global step")
        pure = (n2["total"], pure_o, he["total"])
        total = dict(force_N=np.sum([r["force_N"] for r in pure],axis=0).tolist(), drag_N=sum(r["drag_N"] for r in pure),
                     sigma_force_N=np.linalg.norm([r["sigma_force_N"] for r in pure],axis=0).tolist(),
                     sigma_drag_N=math.sqrt(sum(r["sigma_drag_N"]**2 for r in pure)))
        detail = compare_force(mix["total"], total, plan["force_limit_sigma"])
        gas = {r["name"]:r for r in mix["gases"]}
        detail.update(direct_mixture_N=mix["total"]["force_N"], pure_sum_N=total["force_N"], native_dt_s=dt,
                      species_check={s:compare_force(gas[s],r,plan["force_limit_sigma"]) for s,r in zip(V6_SPECIES,pure)})
        results[law] = detail
    return results


def group_force(values):
    a = np.array(values)
    return [np.mean(a,axis=0).tolist(), (np.std(a,axis=0,ddof=1)/math.sqrt(len(values))).tolist()]


def standardized(delta, uncertainty):
    """Represent exact or unresolvable zero-uncertainty comparisons in JSON."""
    z = []
    zero_mismatch = []
    for i, (d, s) in enumerate(zip(delta, uncertainty)):
        if s > 0:
            z.append(float(d/s))
        elif d == 0:
            z.append(0.0)
        else:
            # Some symmetry components vanish exactly. Keep any nonzero
            # mismatch at zero stated uncertainty as an explicit failure.
            z.append(None)
            zero_mismatch.append(i)
    return z, zero_mismatch


def groove_report(plan, rows):
    oracle_path = Path(plan["oracle_file"])
    if slab.digest(oracle_path)!=plan["oracle_sha256"]:
        raise ValueError("The frozen independent groove reference changed")
    oracle = load(oracle_path)["cases"]
    results = {}
    for category in plan["categories"]:
        runs = [row for k,row in rows.items() if plan["jobs"][k]["category"]==category and plan["jobs"][k]["variant"]=="instrumented"
                and row["status"]=="RECORDED"]
        observed = rows[f"{category}-r1"]
        native = rows[f"{category}-r1-native"]
        replay = None if any(v["status"]!="RECORDED" for v in (observed,native)) else all(
            observed[k]==native[k] for k in ("force_history_sha256","component_history_sha256"))
        failed_run = any(r["status"]=="ERROR" for k,r in rows.items() if plan["jobs"][k]["category"]==category)
        summary = dict(status="ERROR" if failed_run or replay is False else "PENDING",
                       disjoint_seeds=len(runs), same_seed_history_identical=replay)
        if len(runs)>=2:
            summary.update(total_force_N_and_se=group_force([r["total"]["force_N"] for r in runs]),
                           drag_N_and_se=group_force([r["total"]["drag_N"] for r in runs]),
                           repeat_force_N_and_se=group_force([r["repeats"]["repeat_force_N"] for r in runs]),
                           repeat_drag_fraction_and_se=group_force([
                               -r["repeats"]["repeat_force_N"][2]/r["total"]["drag_N"] for r in runs]),
                           late_minus_previous_drag_N_and_se=group_force([r["total"]["drag_N"]-r["previous_equal_window"]["drag_N"] for r in runs]),
                           first_hits=sum(r["repeats"]["first_hits"] for r in runs),repeat_hits=sum(r["repeats"]["repeat_hits"] for r in runs))
        if len(runs)==GROOVE_REPEATS and replay and not failed_run:
            ref = oracle[category]
            f,sf = summary["total_force_N_and_se"]
            d,sd = summary["drag_N_and_se"]
            repeat,srepeat = summary["repeat_force_N_and_se"]
            z_force, zero_force = standardized(np.subtract(f,ref["force_N"]),np.hypot(sf,ref["force_se_N"]))
            z_drag, zero_drag = standardized([d-ref["drag_N"]],[math.hypot(sd,ref["drag_se_N"])])
            z_repeat, zero_repeat = standardized(np.subtract(repeat,ref["repeat_force_N"]),np.hypot(srepeat,ref["repeat_force_se_N"]))
            gate = not (zero_force or zero_drag) and max(abs(z) for z in z_force+z_drag)<=plan["force_limit_sigma"]
            status = "PASS" if gate else "FAIL"
            summary.update(status=status, reference_total_force_N=ref["force_N"], reference_total_force_se_N=ref["force_se_N"],
                           force_residual_z=z_force,drag_residual_z=z_drag[0],repeat_force_residual_z=z_repeat,
                           zero_uncertainty_force_mismatches=zero_force,zero_uncertainty_drag_mismatch=bool(zero_drag),
                           zero_uncertainty_repeat_force_mismatches=zero_repeat,
                           reference_repeat_drag_fraction=ref["repeat_drag_fraction"])
        results[category] = summary
    return results


def report(output):
    plan = load(output/"plan.json")
    rows = {}
    for key in plan["jobs"]:
        work = output/key
        record = work/"result.json"
        rows[key] = load(record) if record.is_file() else dict(status="RUNNING" if (work/"run.log").is_file() else "QUEUED")
    reports = mixture_report(plan,rows) if plan["test"]=="V6" else groove_report(plan,rows)
    counts = {s:sum(v["status"]==s for v in rows.values()) for s in ("RUNNING","QUEUED","RECORDED","ERROR")}
    slab.write_json(output/"report.json",dict(counts=counts, runs=rows, summary=reports))
    print(counts, {k:v["status"] for k,v in reports.items()}, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="action",required=True)
    v6 = modes.add_parser("plan-v6")
    for item in ("output","builds","pure_builds","round2","controls"):
        v6.add_argument(item,type=Path)
    v7 = modes.add_parser("plan-v7")
    for item in ("output","builds","pure_builds","fixtures","oracle"):
        v7.add_argument(item,type=Path)
    for command in ("run","report"):
        modes.add_parser(command).add_argument("output",type=Path)
    args = parser.parse_args()
    root = args.output.resolve()
    if args.action=="plan-v6":
        mixture_plan(root,args.builds.resolve(),args.pure_builds.resolve(),args.round2.resolve(),args.controls.resolve())
    elif args.action=="plan-v7":
        groove_plan(root,args.builds.resolve(),args.pure_builds.resolve(),args.fixtures.resolve(),args.oracle.resolve())
    elif args.action=="run":
        run(root)
    else:
        report(root)
