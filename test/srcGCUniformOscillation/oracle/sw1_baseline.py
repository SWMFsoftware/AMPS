#!/usr/bin/env python3
"""Run and compare unseeded SW-1 marker-count and direction controls."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

import numpy as np

from application_reference import sw1
from application_screen import ROOT, moments, sha, write_json
from sw1_closure import COMBINED_SOLVE_TARGET


MODES = ((1, 0, 0), (5, 0, 0), (8, 0, 0), (13, 0, 0), (15, 1, 1))
# Three time levels are necessary even for the descriptive slopes. The last
# level can be missing after a GC guard, so report the common interval used.
FIT_STEPS = (2, 8)


def run(output, executable, profile, ranks, launcher, jobs, arm, grid, step_scale, angles, horizon,
        audit_coupling, filter_input=None):
    output.mkdir()
    scales = sw1()
    if profile == "counts":
        arms = [(45, seed, markers, 12, 8192) for seed in (101, 102)
                for markers in (16, 64, 256)]
    elif profile == "direction":
        # The 0-degree pair is the parallel-flow saturation control. Stop at
        # step 200 or at the first hard guard in either individual run.
        arms = [(angle, 101, 16, 200 if angle == 0 else 16, 512) for angle in (0, 45, 90)]
    else:
        arms = [(angle, 101, 16, round(horizon/step_scale), 512) for angle in angles]
    manifest = {"profile": profile, "modes": MODES,
                "fit_steps": [round(step/step_scale) for step in FIT_STEPS],
                "executable": str(executable), "executable_sha256": sha(executable),
                "script_sha256": sha(Path(__file__)),
                "revision": subprocess.check_output(["git", "-C", ROOT, "rev-parse", "HEAD"], text=True).strip(),
                "ranks": ranks, "threads": 1, "arm": arm, "grid_factor": grid,
                "step_scale": step_scale, "cases": {}}
    for angle, seed, count, steps, stride in arms:
        for frame in ("moving", "rest"):
            name = f"{frame}-a{angle}-s{seed}-n{count}"
            case = output / name
            (case / "PT/plots").mkdir(parents=True)
            # AS_PERIODIC_1 keeps the existing load, mover, and integration
            # entry points. Counter overrides are used only by the count scan.
            tokens = ("AS_PERIODIC_1", frame, angle, grid, steps, seed, step_scale*scales["dt_omega_i"],
                      scales["alfven_over_c"], scales["wind_over_c"], scales["electron_vt_over_c"],
                      scales["ion_vt_over_c"], 0, 0, 0, 0, len(MODES))
            params = case / "application-screen.params"
            params.write_text(" ".join(map(str, tokens)) + "\n" +
                              "".join(" ".join(map(str, mode)) + "\n" for mode in MODES))
            env = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
            if profile == "counts":
                env.update(AMPS_SCREEN_MARKERS_PER_SPECIES=str(count), AMPS_SCREEN_COUNTER_STRIDE=str(stride))
            if profile == "screen":
                env["AMPS_SCREEN_GC_POPULATION"] = "1"
            if arm != "unfiltered" and filter_input is None:
                env["AMPS_SCREEN_SPATIAL_FILTER"] = arm
            if audit_coupling:
                env["AMPS_SCREEN_FILTER_AUDIT_RHS"] = "1"
            manifest["cases"][name] = dict(frame=frame, angle=angle, seed=seed, count=count,
                                           steps=steps, stride=stride, params_sha256=sha(params), env=env,
                                           solver_target=COMBINED_SOLVE_TARGET if arm != "unfiltered" else None)
            if filter_input is not None:
                # The executable reads its real -input file. The expected
                # receipt remains independent of the selected dispatch path.
                manifest["cases"][name]["expected_filter"] = arm if arm != "unfiltered" else None
    command = [launcher, "-n", str(ranks), str(executable)]
    if filter_input is not None:
        command += ["-input", str(filter_input)]
        manifest["filter_input_sha256"] = sha(filter_input)
    manifest["command"] = command
    write_json(output / "campaign.json", manifest)

    def launch(name, case):
        path = output / name
        before = time.monotonic()
        with (path / "stdout.log").open("x") as out, (path / "stderr.log").open("x") as err:
            result = subprocess.run(command, cwd=path, stdout=out, stderr=err,
                                    env={**os.environ, **case["env"]}, check=False)
        write_json(path / "run_manifest.json",
                   {**case, "returncode": result.returncode, "elapsed_seconds": time.monotonic()-before})

    with ThreadPoolExecutor(jobs) as pool:
        futures = [pool.submit(launch, name, case) for name, case in manifest["cases"].items()]
        for future in futures:
            future.result()
    return score(output)


def load(path, case, mode_count=len(MODES)):
    """Use complete particle states only. The last field solve can precede an aborted push."""
    receipt = json.loads((path / "run_manifest.json").read_text())
    if sha(path / "application-screen.params") != case["params_sha256"]:
        raise ValueError(f"parameter receipt differs for {path.name}")
    rows, state, modal, load = {}, {}, {}, None
    solve, residual, population = {}, {}, {}
    coupling = {"APP_FILTER_RHS": {}, "APP_FILTER_WORK": {}}
    filter_witness = None
    installed = []
    solve_targets = {}
    for word in map(str.split, (path / "stdout.log").read_text().splitlines()):
        if not word:
            continue
        tag = word[0]
        if tag == "APP_SETUP":
            setup = np.asarray(word[1:], float)
        elif tag == "APP_LOAD":
            load = tuple(map(int, word[1:]))
        elif tag == "APP_CLOSURE_FILTER":
            filter_witness = word[1]
        elif word[:3] == ["ECSIM", "spatial", "filter:"]:
            installed.append(word[3:])
        elif tag == "APP_SOLVE_TARGET":
            solve_targets[int(word[1])] = float(word[2])
        elif tag == "APP_SOLVE":
            solve[int(word[1])] = list(map(float, word[2:]))
        elif tag == "APP_RESIDUAL":
            residual[int(word[1])] = float(word[2])
        elif tag == "SW1_POPULATION":
            population[int(word[1])] = [int(word[2]), *map(float, word[3:10]), *map(int, word[10:])]
        elif tag in coupling:
            coupling[tag][int(word[1])] = list(map(float, word[2:]))
        elif tag == "APP_STATE":
            state[int(word[1])] = np.asarray(word[2:], float)
        elif tag == "APP_MOMENTS":
            rows[int(word[1]), int(word[2])] = np.asarray(word[3:], float)
        elif tag == "APP_MODE":
            values = np.asarray(word[3:], float).reshape(12, 2)
            modal[int(word[1]), int(word[2])] = values[:, 0] + 1j*values[:, 1]
    if case["env"].get("AMPS_SCREEN_COUNTER_STRIDE") and load != (case["count"], case["stride"]):
        raise ValueError(f"missing or incorrect load receipt in {path.name}")
    if filter_witness != case.get("expected_filter", case["env"].get("AMPS_SCREEN_SPATIAL_FILTER")):
        raise ValueError(f"missing or incorrect filter receipt in {path.name}")
    if "expected_filter" in case:
        # This second receipt comes from the installed production catalogue.
        # The earlier APP_CLOSURE_FILTER line names the fixture's oracle.
        expected = case["expected_filter"]
        if expected and expected.startswith("seam-"):
            wire = ["filter=flat-seam", "seam_axis="+expected[-1]]
        else:
            wire = ["filter=full-periodic" if expected == "combined" else "filter=off", "seam_axis=none"]
        if installed != [wire]:
            raise ValueError(f"wrong installed filter in {path.name}: {installed}")
    expected_target = case["solver_target"]
    if expected_target is not None and (
            solve_targets.keys() != solve.keys() or any(t != expected_target for t in solve_targets.values())):
        raise ValueError(f"incorrect GMRES target receipt in {path.name}")
    steps = sorted(n for n in state if (n, 0) in rows and (n, 1) in rows)
    if not steps or steps != list(range(steps[-1]+1)):
        raise ValueError(f"missing state in {path.name}")
    cell_count = np.prod(setup[:3])
    for row in rows.values():
        if row[0] != cell_count*case["count"] or not np.all(np.isfinite(row)):
            raise ValueError(f"particle count or moment mismatch in {path.name}")
    if receipt["returncode"] == 0 and steps[-1] != case["steps"]:
        raise ValueError(f"incomplete successful run in {path.name}")
    if "AMPS_SCREEN_GC_POPULATION" in case["env"] and sorted(population) != steps:
        raise ValueError(f"incomplete GC population witness in {path.name}")
    if "AMPS_SCREEN_GC_POPULATION" in case["env"] and any(i not in residual for i in steps[1:]):
        raise ValueError(f"missing solve certificate in {path.name}")
    if "AMPS_SCREEN_FILTER_AUDIT_RHS" in case["env"]:
        for tag, records in coupling.items():
            if any(i not in records for i in steps[1:]) or steps[-1] != case["steps"]:
                raise ValueError(f"incomplete {tag} controls in {path.name}")
            if any(len(row) != 3 or not np.all(np.isfinite(row)) or not 0 <= row[0] <= row[1]
                   for row in records.values()):
                raise ValueError(f"invalid {tag} receipt in {path.name}")
    # APP_SETUP stores code h, dt, n0, B0 and Omega_i after five integers.
    axis = np.array([np.cos(np.deg2rad(case["angle"])), 0., np.sin(np.deg2rad(case["angle"]))])
    ion = [moments(rows[n, 1], axis, setup[13], False) for n in steps]
    ele = [moments(rows[n, 0], axis, setup[12], True) for n in steps]
    failures = [line for log in ("stdout.log", "stderr.log")
                for line in (path/log).read_text().splitlines() if "NonPositiveBstarPar" in line]
    history = {"time_omega_i": list(np.array(steps)*setup[6]*setup[9]),
               "last_completed_step": steps[-1], "returncode": receipt["returncode"],
               "gc_guard_messages": failures, "elapsed_seconds": receipt["elapsed_seconds"],
               "solves": solve, "solver_targets": solve_targets, "certified_residual_upper": residual,
               "residual_not_certified_steps": [i for i, bound in residual.items() if bound > 1e-12],
               "coupling_audits": coupling,
               "population": population,
               "ion_ux": [vel[0] for vel, _ in ion],
               "ion_temperature": [temperature.tolist() for _, temperature in ion],
               "electron_temperature": [temperature.tolist() for _, temperature in ele],
               "species_energy": [[float(rows[n, s][11]) for s in (0, 1)] for n in steps],
               "field_energy": [state[n][5] for n in steps]}
    # APP_MODE contains Etheta, Jhat, Jtheta and B^n. Select the actual
    # complex B^n coefficient, normalize by B0 and preserve temporal phase.
    history["magnetic_modes"] = [
        [[[a.real/setup[8], a.imag/setup[8]] for a in modal[n, m][9:]]
         for m in range(mode_count)] for n in steps[1:]]
    return history


def score(output):
    manifest = json.loads((output/"campaign.json").read_text())
    results, errors = {}, {}
    for name, case in manifest["cases"].items():
        try:
            results[name] = load(output/name, case)
        except (OSError, ValueError, KeyError, UnboundLocalError) as error:
            errors[name] = str(error)
    pairs = {}
    for name, moving in results.items():
        if not name.startswith("moving-"):
            continue
        rest = results.get("rest-"+name[len("moving-"):])
        if rest is None:
            continue
        end = min(moving["last_completed_step"], rest["last_completed_step"])
        first, requested_last = manifest["fit_steps"]
        last = min(end, requested_last)
        pair = {"shared_completed_steps": end, "fit_steps_used": [first, last]}
        if last-first >= 2:
            times = np.asarray(moving["time_omega_i"])[first:last+1]
            bm, br = (np.asarray(record["magnetic_modes"])[first-1:last] for record in (moving, rest))
            power_excess = np.sum(bm*bm-br*br, axis=(1, 2, 3))
            vx = np.asarray(moving["ion_ux"])-np.asarray(moving["ion_ux"])[0]
            dtemp = np.asarray(moving["ion_temperature"])[:end+1]-np.asarray(rest["ion_temperature"])[:end+1]
            # Fit the square root of positive excess power on the nominated
            # bins. A negative excess is a measured result and remains in
            # the power table. It is not replaced by zero in a growth fit.
            pair.update(times=times.tolist(), magnetic_power_excess=power_excess.tolist(),
                        ion_ux_slope=float(np.polyfit(times, vx[first:last+1], 1)[0]),
                        ion_ux_change_at_shared_end=float(vx[end]),
                        ion_temperature_slope=np.polyfit(times, dtemp[first:last+1], 1)[0].tolist())
            if np.all(power_excess > 0):
                pair["excess_amplitude_slope"] = float(np.polyfit(times, np.sqrt(power_excess), 1)[0])
        pairs[name] = pair
    write_json(output/"result.json", {"development_only": True, "runs": results, "pairs": pairs,
                                     "errors": errors})
    return int(bool(errors) or any(r["residual_not_certified_steps"] for r in results.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--profile", choices=("direction", "counts", "screen"), required=True)
    parser.add_argument("--ranks", type=int, default=4)
    parser.add_argument("--launcher", default="mpiexec")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--arm", choices=("unfiltered", "combined", "interior", "interior-box", "seam-x", "seam-y", "seam-z"), default="unfiltered")
    parser.add_argument("--filter-input", type=Path, help="select the filter via the executable's -input FILE; --arm is the expected receipt")
    parser.add_argument("--grid", type=int, choices=(1, 2), default=1)
    parser.add_argument("--step-scale", type=float, choices=(1., .5, .125), default=1.)
    parser.add_argument("--angles", type=int, choices=(0, 45, 90), nargs="+", default=(0, 45, 90))
    parser.add_argument("--horizon", type=float, default=24, help="duration in full-step units")
    parser.add_argument("--audit-coupling", action="store_true", help="audit the whole-grid RHS and work pair")
    args = parser.parse_args()
    launcher = shutil.which(args.launcher)
    if not launcher or args.ranks < 1 or args.jobs < 1:
        parser.error("a launcher and positive rank/job counts are required")
    if args.profile != "screen" and (args.arm, args.grid, args.step_scale) != ("unfiltered", 1, 1.):
        parser.error("filter and refinement options require the screen profile")
    if (not np.isfinite(args.horizon) or args.horizon < args.step_scale or
            not (args.horizon/args.step_scale).is_integer() or len(set(args.angles)) != len(args.angles)):
        parser.error("use a whole number of steps and unique angles")
    if args.audit_coupling and args.arm == "unfiltered":
        parser.error("coupling audits require an enabled filter")
    if args.filter_input is not None and (args.profile != "screen" or args.arm in ("interior", "interior-box")):
        parser.error("--filter-input requires a library filter or an explicit off screen")
    return run(args.output.resolve(), args.executable.resolve(strict=True), args.profile,
               args.ranks, launcher, args.jobs, args.arm, args.grid, args.step_scale,
               args.angles, args.horizon, args.audit_coupling,
               args.filter_input.resolve(strict=True) if args.filter_input else None)


if __name__ == "__main__":
    raise SystemExit(main())
