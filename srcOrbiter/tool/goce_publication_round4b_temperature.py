#!/usr/bin/env python3
"""Run the documented F2 gas-temperature substitution with corrected AMPS inflow."""

import argparse
import json
import math
import os
from pathlib import Path
import re
import shutil
from statistics import mean
import subprocess
import sys
import time
import traceback

import numpy as np
from scipy.integrate import quad

from goce_burn_in import FIRST_MATCHED_WINDOW, RANKS, audit, checked_inputs
from goce_convergence_native import audit_native
from goce_convergence_report import MESH, parameters_from_log, read_windows, write_csv
from goce_expanded_convergence import check_hash
from goce_publication_round2a import RESULT, atomic_json, claim, load_plan, utc
from goce_publication_round2a_report import check_manifest
from goce_publication_round4b import DEFAULT_COHORT
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, sha256
from goce_snapshot_compare import read_echo
from run_goce_interval import verify_mpi_group
from run_gracefo_sample import mpi_prefix, run_case


CASE = "two-orbits-013"
DONOR = "two-orbits-025"
F2 = RUN_ROOT / "goce-f2-controlled-inflow-20261218-C4JVlkWL/run"
SOURCE = Path(__file__).resolve()
PRIMARY = (1, 2, 3)
CPUS = tuple(range(20, 26))
NATIVE = ("force.json", "force-history.jsonl", "force-components.jsonl", "VolumeMesh.dat")


def need(condition, message):
    if not condition:
        raise ValueError(message)


def temperature_deck(text, original, target):
    """Retain the archived case and seed as well as all numerical settings."""
    key = r"(?m)^( +temperature_k = )([^\n]+)$"
    found = [float(m.group(2)) for m in re.finditer(key, text)]
    need(found == [original] and target > 0 and target != original,
         "Expected a unique archived upstream temperature")
    return re.sub(key, lambda m: m.group(1) + repr(target), text)


def normal_flux_rate(flow, thermal, areas, density):
    """Independently integrate all six inward-flux moments [molecules/s]."""
    total = 0.
    for velocity, area in zip(flow, areas):
        for sign in (-1, 1):
            drift = -sign*velocity/thermal
            low = max(-10., -drift)
            if low < 10.:
                moment, _ = quad(lambda t: (t+drift)*math.exp(-t*t), low, 10., epsabs=1e-13)
                total += area*moment
    return density*thermal*total/math.sqrt(math.pi)


def weights(mesh, inflow, kb, dt, temperature, reference_count):
    """Use the native reservoir box and constant reference injection number."""
    with mesh.open() as stream:
        stream.readline()
        count = int(stream.readline().split("N=")[1].split(",")[0])
        xyz = np.loadtxt(stream, max_rows=count)
    width = np.ptp(xyz, axis=0)
    areas = np.prod(width)/width
    return {r["name"]: dt/reference_count*normal_flux_rate(inflow["velocity_m_s"],
            math.sqrt(2*kb*temperature/r["mass_kg"]), areas, r["number_density_m-3"])
            for r in inflow["species"]}


def topology():
    need(set(CPUS) <= os.sched_getaffinity(0), "The assigned logical CPUs must be available")
    result = {}
    for cpu in CPUS:
        root = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        result[str(cpu)] = {name: (root/name).read_text().strip() for name in
                            ("physical_package_id", "core_id", "thread_siblings_list")}
    need(len({(r["physical_package_id"], r["core_id"]) for r in result.values()}) == RANKS,
         "Assign one logical CPU per physical core to this solver")
    return result


def prepare(root):
    plan, digest = load_plan(DEFAULT_COHORT)
    job = min((j for j in plan["jobs"] if j["case"] == CASE), key=lambda j: j["replicate"])
    path, receipt, executable = checked_inputs(plan, job)
    check_manifest(plan, digest, job, path, executable)
    need(job["replicate"] == 1 and receipt["reference_particle_number"] == 500,
         "Expected the first scheduled reference trajectory at N500")
    plots, windows = audit(dict(plan, windows_iterations=job["windows_iterations"],
                                iterations_requested=job["iterations_requested"]), job, path, receipt)
    previous = read_json(path / RESULT)
    need(previous["status"] == "AUDITED" and previous["windows"] == windows, "Nominal audit differs")
    for name, digest_native in previous["force_files_sha256"].items():
        check_hash(plots / name, digest_native)
    nominal_input = path / CASE / "conditions.json"
    reference = read_json(nominal_input)
    donor_plan = F2 / "design.json"
    donors = read_json(donor_plan)
    (tag,) = [row for row in donors["jobs"] if row["case"] == "ref-013-temperature"]
    donor_input = F2 / tag["case"] / "conditions.json"
    check_hash(donor_input, tag["conditions_sha256"])
    substitution = read_json(donor_input)
    need(tag["sources"] == dict(direction=CASE, speed=CASE, temperature=DONOR)
         and donors["choices"][CASE]["temperature"] == DONOR, "F2 donor differs")
    fields = ("simulated_density_kg_m3", "species_number_density_m3", "along_grf", "mass_kg",
              "mesh_sha256", "wall_K", "alpha")
    need(all(substitution[k] == reference[k] for k in fields)
         and np.allclose(substitution["flow_grf_m_s"], reference["flow_grf_m_s"], rtol=1e-15, atol=0),
         "Original F2 and corrected states differ outside the temperature")
    old, new = (r["msis_result"]["Tn"] for r in (reference, substitution))
    inflow = read_json(plots / "force.json")["inflow"]
    dt, measured = parameters_from_log(plots.parents[1] / "amps.log", {s["name"] for s in inflow["species"]})
    need(len(set(dt.values())) == 1, "Expected a common time step")
    step = next(iter(dt.values()))
    echo = read_echo(plots / "drag-coefficient-test.dat")
    weight = [weights(plots / "VolumeMesh.dat", inflow, float(echo["boltzmann_constant"]), step,
                      temp, receipt["reference_particle_number"]) for temp in (old, new)]
    max_error = max(abs(weight[0][gas]/measured[gas]-1.) for gas in measured)
    need(max_error < 2e-6, "Independent flux does not agree with nominal native weights")

    root.mkdir()
    point = root / CASE
    point.mkdir()
    deck = root / "flight.in"
    deck.write_text(temperature_deck((path / "flight.in").read_text(), old, new))
    shutil.copyfile(path / "epochs.csv", root / "epochs.csv")
    conditions = point / "conditions.json"
    atomic_json(conditions, dict(reference, msis_result={"Tn":new}, atmosphere="Only the gas temperature is substituted"))
    inputs = (deck, conditions, root/"epochs.csv", SOURCE, donor_plan, donor_input, path/RESULT,
              MESH, executable, path/"flight.in", path/"run-manifest.json", nominal_input,
              *[plots/name for name in NATIVE])
    manifest = dict(case=CASE, donor_case=DONOR, nominal_temperature_K=old, perturbed_temperature_K=new,
                    nominal_path=str(path), nominal_plan_sha256=digest, rank_seeds=job["rank_seeds"],
                    injection_flux=plan["injection_flux"], rng=plan["rng"],
                    wall=plan["wall"], mesh_sha256=plan["mesh_sha256"],
                    executable=str(executable), executable_sha256=receipt["executable_sha256"],
                    deck_sha256=sha256(deck), volume_mesh_sha256=sha256(plots/"VolumeMesh.dat"),
                    iterations_requested=job["iterations_requested"], windows_iterations=job["windows_iterations"],
                    primary_windows=list(PRIMARY), step_s=step, cpu_topology=topology(),
                    characteristic_speed_m_s=float(echo["characteristic_speed_m_s"]),
                    nominal_max_relative_weight_error=max_error, native_nominal_weights=measured,
                    predicted_nominal_weights=weight[0], predicted_perturbed_weights=weight[1],
                    scope="One same-rank-seed mechanism pair, no population interval",
                    input_sha256={str(item):sha256(item) for item in inputs})
    atomic_json(root / "plan.json", manifest)
    (root / "plan.sha256").write_text(sha256(root / "plan.json") + "\n")
    print(f"Sealed {CASE} at {old:.12f} and {new:.12f} K", flush=True)


def verified(root):
    path = root / "plan.json"
    digest = (root / "plan.sha256").read_text().strip()
    check_hash(path, digest)
    plan = read_json(path)
    for name, h in plan["input_sha256"].items():
        check_hash(Path(name), h)
    text = (Path(plan["nominal_path"]) / "flight.in").read_text()
    need((root / "flight.in").read_text() == temperature_deck(
         text, plan["nominal_temperature_K"], plan["perturbed_temperature_K"]),
         "The solver deck differs outside upstream gas temperature")
    return plan, digest


def report(root, output):
    plan, digest = verified(root)
    launch = read_json(root / "run-manifest.json")
    point = root / CASE
    native = point / CASE
    conditions = read_json(point / "conditions.json")
    need(launch["plan_sha256"] == digest and launch["rank_seeds"] == plan["rank_seeds"]
         and launch["executable_sha256"] == plan["executable_sha256"]
         and read_json(native / "command.json") == launch["command"], "Wrong native launch")
    plots = native / "PT/plots"
    check_hash(plots / "VolumeMesh.dat", plan["volume_mesh_sha256"])
    samples = audit_native(point, conditions, wall=plan["wall"], deck_path=root/"flight.in",
        deck_sha256=plan["deck_sha256"], mesh_sha256=plan["mesh_sha256"],
        characteristic_speed_m_s=plan["characteristic_speed_m_s"], iterations_requested=plan["iterations_requested"],
        sample_windows=tuple(plan["windows_iterations"]))
    dt, weight = parameters_from_log(native / "amps.log", set(plan["predicted_perturbed_weights"]))
    errors = {s:weight[s]/v-1 for s,v in plan["predicted_perturbed_weights"].items()}
    need("GOCE normal-flux injection enabled" in (native / "amps.log").read_text()
         and set(dt.values()) == {plan["step_s"]} and max(map(abs,errors.values())) < 2e-6,
         "Incorrect perturbed particle weights or time step")
    windows = read_windows(plots, np.asarray(conditions["along_grf"]), conditions["mass_kg"],
                           plan["rank_seeds"][0], plan["step_s"], sample_windows=tuple(plan["windows_iterations"]))
    base = Path(plan["nominal_path"])
    reference_plots = base / CASE / CASE / "PT/plots"
    before_history = [json.loads(line) for line in (reference_plots/"force-history.jsonl").read_text().splitlines()]
    before_windows = read_json(base / RESULT)["windows"]
    inflow = samples[-1]["inflow"]
    need(all(v == before_history[-1]["inflow"][k] for k,v in inflow.items() if k != "temperature_k"),
         "Realized state changed outside the gas temperature")
    q = inflow["mass_density_kg_m-3"] * inflow["speed_m_s"]**2 / 2
    rows = []
    for i in range(FIRST_MATCHED_WINDOW, len(windows)):
        a, b = before_windows[i], windows[i]
        fa, fb = [h[i]["total"]["drag_N"] for h in (before_history, samples)]
        rows.append(dict(window=f"W{i-FIRST_MATCHED_WINDOW}", first_move=a["first_move_1_based"],
                         last_move=a["last_move_1_based"], nominal_drag_area_m2=fa/q,
                         perturbed_drag_area_m2=fb/q, drag_area_change_m2=(fb-fa)/q,
                         nominal_decel_um_s2=a["deceleration_um_s2"], perturbed_decel_um_s2=b["deceleration_um_s2"],
                         decel_change_um_s2=b["deceleration_um_s2"]-a["deceleration_um_s2"],
                         nominal_hits=a["hits"], perturbed_hits=b["hits"]))
    output.mkdir()
    write_csv(output / "paired-windows.csv", rows)
    leading = [rows[i] for i in PRIMARY]
    atomic_json(output / "report.json", dict(
        status="MECHANISM_PAIR_AUDITED", plan_sha256=digest, sample_pairs=1, run=launch,
        primary_window_means={k:mean(r[k] for r in leading) for k in rows[0] if k.endswith(("_m2","_um_s2"))},
        native_weight_change_fraction={s:weight[s]/plan["native_nominal_weights"][s]-1 for s in weight},
        signed_weight_prediction_error=errors,
        native_sha256={name:sha256(plots/name) for name in NATIVE},
        table_sha256=sha256(output/"paired-windows.csv")))


def run(root):
    plan, digest = verified(root)
    need(topology() == plan["cpu_topology"], "Assigned core topology changed")
    with claim(root / "temperature.lock") as lock:
        need(lock is not None, "Temperature worker already active")
        point = root / CASE
        native = point / CASE
        need(not native.exists(), "Retain the previous attempt and prepare a fresh archive")
        verify_mpi_group(CPUS)
        native.mkdir()
        (point / "amps").symlink_to(plan["executable"])
        shutil.copyfile(MESH, native / MESH.name)
        command = mpi_prefix(RANKS, CPUS) + ["../amps", "-i", "../../flight.in", "-case", CASE]
        atomic_json(root / "run-manifest.json", dict(command=command, cpu_topology=topology(), ranks=RANKS,
                    threads_per_rank=1, rank_seeds=plan["rank_seeds"], executable_sha256=plan["executable_sha256"],
                    niceness=os.nice(0), plan_sha256=digest, started_utc=utc()))
        start = time.monotonic()
        code = run_case(point, CASE, RANKS, CPUS, input_path="../../flight.in")
        atomic_json(root / "solver-timing.json", dict(status=code, elapsed_s=time.monotonic()-start, ended_utc=utc()))
        need(code == 0, f"AMPS exit {code}. See {native/'amps.log'}")
        report(root, root / "report")


def start(root):
    verified(root)
    launch = ["nice", "-n", "12", sys.executable, "-B", str(SOURCE), "run", str(root)]
    with (root / "worker.log").open("x") as log:
        worker = subprocess.Popen(launch, cwd=REPO, start_new_session=True, stdin=subprocess.DEVNULL,
                                  stdout=log, stderr=log)
    atomic_json(root / "worker.json", dict(pid=worker.pid, command=launch, started_utc=utc()))
    print(f"Started detached temperature worker {worker.pid}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("prepare", "verify", "start", "run", "report"))
    parser.add_argument("archive", type=Path)
    parser.add_argument("--report-output", type=Path)
    args = parser.parse_args()
    root = args.archive.resolve()
    if args.operation == "run":
        try:
            run(root)
        except Exception as error:
            atomic_json(root / "worker-exit.json", dict(status="ERROR", error=str(error), utc=utc()))
            traceback.print_exc()
            raise
        atomic_json(root / "worker-exit.json", dict(status="AUDITED", utc=utc()))
    elif args.operation == "report":
        if args.report_output is None:
            parser.error("Give a fresh --report-output")
        report(root, args.report_output.resolve())
    else:
        {"prepare":prepare, "verify":verified, "start":start}[args.operation](root)


if __name__ == "__main__":
    main()
