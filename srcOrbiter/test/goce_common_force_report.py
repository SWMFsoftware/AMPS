#!/usr/bin/env python3
"""Audit native Round 2 spacecraft histories and compare complete cohorts only."""

import argparse
import csv
import fcntl
import itertools
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
from scipy.stats import t

import goce_common_force as run
sys.path.insert(0, str(run.ROOT / "srcOrbiter/tool"))
import prepare_goce_common_geometry as geometry


LABELS = ("X", "Y", "Z", "drag")
ENGINES = ("amps", "sparta")
SPECIES = "O_NRLMSIS"
# The first sample is taken before the first move. Thus the first seven
# records include 2575 slots and only 2574 completed mover advances.
SLOTS = (25, 50, 100, 200, 400, 800, 1000, 1000, 1000, 1000)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate_design(plan, seed_starts=(2016200100, 216210100)):
    expected = {f"{engine}-{i+1:02d}": (engine, start+100*i)
                for engine, start in zip(ENGINES, seed_starts)
                for i in range(8)}
    actual = {key: (v["engine"], v["seed"]) for key, v in plan["jobs"].items()}
    require(actual == expected and all(
        v["cpu"] in run.CORES and v["ranks"] == 1 for v in plan["jobs"].values()),
        "Incorrect job, seed, CPU or rank allocation")
    require((plan["burn_moves"], plan["window_moves"], plan["windows"],
             plan["seeds_per_solver"], plan["reference_area_m2"], plan["combined_se_limits"])
            == (2574, 1000, 3, 8, 1, [4, 4, 4, 1.96]), "Changed sampling or screens")
    state = plan["state"]
    q = 0.5*state["mass_kg"]*state["number_density_m3"]*math.hypot(*state["velocity"])**2
    require(math.isclose(q, state["dynamic_pressure_pa"], rel_tol=1e-14) and q > 0,
            "Inconsistent dynamic pressure")


def with_drag(force, velocity):
    """Use signed gas-on-body forces. Keep covariance by projecting each seed."""
    values = np.asarray(force, float)
    direction = np.asarray(velocity)/math.hypot(*velocity)
    require(values.shape == (3, 3) and np.isfinite(values).all(), "Invalid native forces")
    return np.column_stack((values, values @ direction))


def amps_startup(path, state, mesh):
    log = (path/"stdout.log").read_text()
    require("GOCE normal-flux injection enabled" in log, "Incorrect source mode")
    for name, value in (("Time Step", state["dt_s"]),
                        ("Particle Weight", state["reservoir"]["weight"])):
        field, = re.findall(rf"Global {name} \(O_NRLMSIS\) = (\S+)", log)
        require(float(field) == float(f"{value:.6e}"), f"Incorrect AMPS {name}")
    normal_file, = path.glob("*.TriangulationExternalNormalVector.bin")
    info = geometry.check_amps_normals(mesh, normal_file.read_bytes())
    # Parse only Tecplot vertices. Connectivity rows are integers, not points.
    with (path/"PT/plots/VolumeMesh.dat").open() as stream:
        next(stream)
        nodes = int(re.search(r"ZONE N=(\d+),", next(stream)).group(1))
        xyz = np.loadtxt(itertools.islice(stream, nodes))
    box = np.column_stack((xyz.min(axis=0), xyz.max(axis=0))).ravel()
    require(xyz.shape == (nodes, 3) and np.array_equal(
        box, [float(f"{v:.6e}") for v in state["box_m"]]), "Wrong AMPS mesh extent")
    return info


def amps_records(rows, splits, spec, state):
    require(len(rows) == len(splits) == len(SLOTS), "Incomplete AMPS windows")
    gas = {"name": SPECIES, "number_density_m-3": state["number_density_m3"],
           "mass_kg": state["mass_kg"]}
    for i, (record, parts, length) in enumerate(zip(rows, splits, SLOTS)):
        for section in (record, parts):
            require(section["output_number"] == i and section["sample_length_iterations"] == length,
                    "Wrong AMPS sampling schedule")
        require(record["mpi_processes"] == record["openmp_threads_per_process"] == 1
                and record["random_seed"]["run_seed"] == spec["seed"]
                and record["runtime_input"] == {"case": run.CASE, "path": "common.in"},
                "Incorrect AMPS run identity")
        flow = record["inflow"]
        wall = record["gas_surface_interaction"]
        require(flow["species"] == [gas] and flow["velocity_m_s"] == state["velocity"]
                and flow["temperature_k"] == state["gas_temperature_k"]
                and wall["model"] == {SPECIES: "cll"}
                and wall["wall_temperature_k"] == state["wall_temperature_k"],
                "Incorrect AMPS inflow or wall")
        total = record["total"]
        species, = record["species"]
        require(species["name"] == SPECIES and total["force_N"] == species["force_N"]
                and total["hits"] == total["hit_counter"] == species["hits"]
                and total["hits"] >= 0 and (i < 7 or total["hits"] > 0),
                "AMPS species and total ledgers disagree")
        f = np.asarray(total["force_N"])
        split = parts["total"]
        normal, tangent = (np.array(split[k+"_force_N"]) for k in ("normal", "tangential"))
        # Absolute floor covers near-zero summed components in startup records.
        require(f.shape == (3,) and np.isfinite(f).all()
                and np.allclose(f, normal+tangent, rtol=1e-10, atol=1e-17)
                and np.allclose(f*length, total["momentum_rate_sum_N"], rtol=1e-12, atol=1e-17)
                and math.isclose(total["drag_N"], f @ state["velocity"]/math.hypot(*state["velocity"]),
                                 rel_tol=1e-10, abs_tol=1e-17), "AMPS force closure error")
    return ([r["total"]["force_N"] for r in rows[-3:]],
            [r["total"]["hits"] for r in rows[-3:]])


def read_amps(path, spec, state, mesh):
    info = amps_startup(path, state, mesh)
    directory = path/"PT/plots"
    params = dict(row.split("=", 1) for row in
                  (directory/"drag-coefficient-test.dat").read_text().splitlines() if "=" in row)
    for field in ("normal_energy_accommodation", "tangential_momentum_accommodation"):
        require(math.isclose(float(params[f"species.{SPECIES}.{field}"]), state["cll_"+field],
                             rel_tol=6e-10), "AMPS CLL echo mismatch")
    require(float(params["boltzmann_constant"]) == 1.3806503e-23
            and int(params["seed"]) == spec["seed"] and int(params["iterations"]) == 5573,
            "AMPS runtime echo mismatch")
    records, splits = ([json.loads(s) for s in (directory/file).read_text().splitlines()]
                       for file in ("force-history.jsonl", "force-components.jsonl"))
    force, hits = amps_records(records, splits, spec, state)
    require(records[-1] == run.load(directory/"force.json") and int(params["hits"]) == hits[-1],
            "AMPS final force differs from history")
    return force, hits, info


def sparta_blocks(blocks, stdout):
    """Check both native force streams and the direct surface collision count."""
    require(blocks.shape == (4, 5) and np.isfinite(blocks).all()
            and np.all(blocks[0] == 0) and np.array_equal(blocks[:, 0], [0, 1000, 2000, 3000]),
            "SPARTA initialization row or sampling steps invalid")
    for key in ("Collide attempts", "Collide occurs", "Particles stuck", "Surf reactions",
                "Gas reactions", "Boundary collides"):
        require(re.findall(rf"^{key}\s*= (\d+)", stdout, re.M) == ["0", "0"],
                f"Nonzero or missing SPARTA {key}")
    # Stats has eight significant digits. fix ave/time prints six. Compare
    # within the coarser representation's rounding before retaining stats.
    entries = [line.split() for line in stdout.splitlines()]
    entries = [row for row in entries if len(row) in (6, 9) and row[0].isdigit()]
    require([int(r[0]) for r in entries] == [0, 1000, 2000, 2574, 0, 1000, 2000, 3000]
            and int(entries[0][2]) == 0 and int(entries[3][2]) == int(entries[4][2]) > 0
            and all(int(r[3]) == int(r[4]) == 0 for r in entries),
            "SPARTA burn, particle continuity or collision statistics invalid")
    values = np.array([r[6:9] for r in entries[-4:]], float)
    require(values.shape == (4, 3) and np.isfinite(values).all()
            and np.allclose(values, blocks[:, 1:4], rtol=5.1e-6, atol=0),
            "SPARTA force streams disagree")
    raw_hits = blocks[1:, 4]*1000
    hits = np.rint(raw_hits).astype(int)
    burn, sampled = map(int, re.findall(r"^SurfColl occurs\s*= (\d+)", stdout, re.M))
    require(burn > 0 and np.all(hits > 0) and np.all(np.abs(hits-raw_hits) < 1e-6)
            and sum(hits) == sampled, "SPARTA hit accounting invalid")
    return values[1:].tolist(), hits.tolist()


def read_sparta(path, spec, state, mesh):
    native = geometry.read_sparta((path/"sparta-readback.surf").read_bytes())
    geometry.compare_facets(mesh, native, "SPARTA native")
    deck = run.sparta_deck(state, spec["seed"])
    require((path/"common.in").read_text() == deck, "SPARTA physical inputs changed")
    log = (path/"log.sparta").read_text().splitlines()
    require(all(line in log for line in deck.splitlines() if line and not line.startswith("#")),
            "Incomplete SPARTA native input echo")
    stdout = (path/"stdout.log").read_text()
    require("Running on 1 MPI task(s)" in stdout and "300 triangles" in stdout
            and "94 0 = cells overlapping surfs" in stdout
            and "1276 7 94 = cells outside/inside/overlapping surfs" in stdout,
            "Incorrect SPARTA grid or unmapped cut cell")
    # The geometry-only Round 1 smoke used a different outer box. Recompute
    # the exterior gas volume in this actual force run from its six limits.
    box = state["box_m"]
    signed = math.fsum(geometry.dot(a, geometry.cross(b, c))
                       for a, b, c in mesh.ordered_facets())/6
    volume = math.prod(b-a for a, b in zip(box[::2], box[1::2]))-signed
    reported, = re.findall(r"^\s*(\S+) (\S+) = cell-wise and global flow volume$", stdout, re.M)
    errors = [abs(float(value)-volume) for value in reported]
    require(all(e <= 1e-9 for e in errors), "SPARTA mesh volume invalid")
    force, hits = sparta_blocks(np.loadtxt(path/"force-blocks.out"), stdout)
    return force, hits, dict(max_volume_error_m3=max(errors), expected_exterior_m3=volume)


def summarize(samples):
    """One independent observation per seed and quantity, even for returning gas."""
    n = len(samples)
    mean = np.mean(samples, axis=0)
    sd = np.std(samples, axis=0, ddof=1)
    se = sd/math.sqrt(n)
    half = t.ppf(.975, n-1)*se
    return dict(mean=mean, sd=sd, se=se, low95=mean-half, high95=mean+half)


def comparison(cubes, limits):
    # Data axes are independent seed, late window and signed component.
    # Pool within each trajectory before estimating the between-seed scatter.
    for key in ENGINES:
        values = cubes[key]
        require(values.shape == (8, 3, 4) and np.isfinite(values).all(),
                f"Incomplete or nonfinite {key} cohort")
    groups = {k: summarize(x.mean(axis=1)) for k, x in cubes.items()}
    startup = {k: summarize(x[:, 0]-x[:, -1]) for k, x in cubes.items()}
    a, b = (groups[k] for k in ENGINES)
    delta = a["mean"]-b["mean"]
    se = np.hypot(a["se"], b["se"])
    require(np.all(se > 0), "Undefined combined uncertainty")
    degrees = se**4/(a["se"]**4/7 + b["se"]**4/7)
    half = t.ppf(.975, degrees)*se
    contrast = dict(delta=delta, combined_se=se, welch_df=degrees, low95=delta-half,
                    high95=delta+half, standardized=delta/se,
                    limit=np.array(limits), passed=np.abs(delta/se) <= limits)
    return groups, startup, contrast


def csv_table(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def plot(path, q, groups, contrast):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # Embed TrueType glyphs and use plain minus signs in the EPS.
    matplotlib.rcParams.update({"ps.fonttype": 42, "axes.unicode_minus": False})
    fig, axes = plt.subplots(1, 2, figsize=(8.3, 3.3), constrained_layout=True)
    for index, (engine, values) in enumerate(groups.items()):
        axes[0].errorbar(values["mean"]/q, np.arange(4)+.18*(index-.5),
                         xerr=(values["high95"]-values["mean"])/q,
                         label=engine.upper(), capsize=3, fmt=("o", "s")[index],
                         color=("#18568e", "#ab4e14")[index], ms=4)
    axes[0].legend(frameon=False)
    axes[0].set_xlabel("Signed coefficient")
    axes[1].errorbar(contrast["delta"]/q, np.arange(4),
                     xerr=(contrast["high95"]-contrast["delta"])/q, fmt="o",
                     capsize=3, color="#18568e", ms=4)
    axes[1].set_xlabel("AMPS minus SPARTA coefficient")
    for ax in axes:
        ax.axvline(0, linewidth=.7, color="#545454", zorder=0)
        ax.set_yticks(range(4))
        ax.set_yticklabels(LABELS)
        ax.invert_yaxis()
        for side in ("right", "top"):
            ax.spines[side].set_visible(False)
    fig.suptitle("Controlled GOCE shape, O and CLL, eight seeds per solver, pointwise 95% intervals",
                 fontsize=11)
    for ext in ("png", "eps"):
        fig.savefig(path/("force-comparison."+ext), dpi=300)
    plt.close(fig)


def report(root, dest=None, seed_starts=(2016200100, 216210100)):
    plan = run.verified_plan(root)
    validate_design(plan, seed_starts)
    plan_sha = run.digest(root/"plan.json")
    run.check(Path(run.__file__), plan["frozen_sha256"]["goce_common_force.py"])
    mesh, _ = geometry.canonical_source((root/"amps-01/goce.bdf").read_bytes())
    state = plan["state"]
    q = state["dynamic_pressure_pa"]*plan["reference_area_m2"]
    audit, blocks, cubes = {}, [], {k: [] for k in ENGINES}
    for name, spec in sorted(plan["jobs"].items()):
        path = root/name
        if not (path/"receipt.json").is_file():
            continue
        receipt = run.verify_job(path, spec, plan_sha)
        engine = spec["engine"]
        required = run.AMPS_OUTPUTS if engine == "amps" else run.SPARTA_OUTPUTS
        require(set(required + ("stdout.log", "stderr.log", "launch.json", "run.status"))
                <= receipt["output_sha256"].keys(), f"Missing native output digest for {name}")
        reader = read_amps if engine == "amps" else read_sparta
        force, hits, info = reader(path, spec, state, mesh)
        signed = with_drag(force, state["velocity"])
        audit[name] = dict(elapsed_s=receipt["elapsed_s"], scored_hits=sum(hits), **info,
                           receipt_sha256=run.digest(path/"receipt.json"))
        cubes[engine].append(signed)
        for j, row in enumerate(signed):
            blocks.append(dict(job=name, seed=spec["seed"], window=j+1, hits=hits[j],
                               **{f"F_{k}_N": x for k, x in zip(LABELS, row)},
                               **{f"C_{k}": x/q for k, x in zip(LABELS, row)}))
    metadata = dict(plan_sha256=plan_sha, analysis_sha256=run.digest(Path(__file__)),
                    geometry_reader_sha256=run.digest(Path(geometry.__file__)), native=audit)
    if dest is None:
        return dict(comparison="UNSCORED", audited=len(audit), **metadata)
    require(len(audit) == len(plan["jobs"]), "Missing trajectories. Comparison withheld.")
    groups, startup, contrast = comparison(
        {k: np.array(v) for k, v in cubes.items()}, plan["combined_se_limits"])
    dest.mkdir(parents=True)
    csv_table(dest/"windows.csv", blocks)
    rows, differences = [], []
    for units, scale in (("N", 1), ("coefficient", q)):
        for i, label in enumerate(LABELS):
            for target, results in (("mean", groups), ("first_minus_last", startup)):
                for engine in ENGINES:
                    rows.append(dict(units=units, quantity=label, target=target, engine=engine,
                                     **{k: v[i]/scale for k, v in results[engine].items()}))
            force_terms = ("delta", "combined_se", "low95", "high95")
            differences.append(dict(units=units, quantity=label, **{
                k: v[i]/scale if k in force_terms else v[i] for k, v in contrast.items()}))
    csv_table(dest/"estimates.csv", rows)
    csv_table(dest/"contrasts.csv", differences)
    plot(dest, q, groups, contrast)
    result = dict(status="PASS" if all(contrast["passed"]) else "FAIL",
                  scope=plan["scope"], normalization_N=q, quantities=LABELS,
                  caution="Pointwise numerical screens only. No equivalence, convergence or flight claim.",
                  amps_minus_sparta_N={k: v.tolist() for k, v in contrast.items()},
                  artifact_sha256={p.name: run.digest(p) for p in sorted(dest.iterdir())}, **metadata)
    run.save(dest/"comparison.json", result)
    return result


def deferred_report(root, dest, plan_sha):
    """Sleep on the native supervisor's lock. Never score a truncated run."""
    status = dict(plan_sha256=plan_sha, status="ERROR", started_utc=run.stamp())
    try:
        run.check(root/"plan.json", plan_sha)
        print(run.stamp(), "Waiting for the native supervisor", flush=True)
        with (root/"supervisor.lock").open("r") as lock:
            fcntl.flock(lock, fcntl.LOCK_SH)
            run.check(root/"plan.json", plan_sha)
            receipt = run.load(root/"jobs-finished.json")
            require(receipt["plan_sha256"] == plan_sha and receipt["jobs"] == 16,
                    "Wrong native completion marker")
            result = report(root, dest)
            status.update(status=result["status"], comparison_sha256=run.digest(dest/"comparison.json"))
            return result
    except Exception as exc:
        status["reason"] = str(exc)
        raise
    finally:
        run.save(root/"report-exit.json", dict(status, ended_utc=run.stamp()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--report", type=Path, help="New directory. Requires every sealed trajectory.")
    parser.add_argument("--after-native", metavar="PLAN_SHA256",
                        help="Wait for the running native supervisor before writing the report")
    args = parser.parse_args()
    if args.after_native and not args.report:
        parser.error("--after-native requires --report")
    outcome = (deferred_report(args.campaign, args.report, args.after_native)
               if args.after_native else report(args.campaign, args.report))
    print(json.dumps(outcome, indent=2, allow_nan=False))
    raise SystemExit(1 if outcome.get("status") == "FAIL" else 0)
