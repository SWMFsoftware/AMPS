#!/usr/bin/env python3
"""V4 finite-temperature DRIA/CLL forces and V5 species scaling on the slab."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np
from scipy.special import ive, roots_hermitenorm, roots_legendre

import goce_drifting_slab as slab
from goce_slab_startup import RELATIVE_BOUND, transit_geometry


OXYGEN = "O_NRLMSIS"
MATCHED = (OXYGEN, "N2_NRLMSIS", "HE_NRLMSIS")
LAW = {
    "dria": {"energy_accommodation": 0.82},
    "cll": {"normal_energy_accommodation": 0.76,
            "tangential_momentum_accommodation": 1 - math.sqrt(1 - 0.76)},
}
SCHEDULE = (25, 50, 100, 200, 400, 800)
SEED = 1733300000


@lru_cache(maxsize=None)
def quadrature_nodes(order):
    """Cache ordinary Legendre and standard-normal Hermite weights."""
    normal, normal_weight = roots_legendre(order)
    tangent, tangent_weight = roots_hermitenorm(order)
    return normal, normal_weight, tangent, tangent_weight / math.sqrt(2 * math.pi)


def reflected_pressure(udotn, ut, std, wall_std, model, coeff, order):
    """Integrate the flux-weighted conditional mean outgoing normal momentum.

    This returns E[w E[v_out,n | v]] over w>0 per reservoir molecule [m²/s²].
    It integrates Cartesian tangential Maxwellians directly for DRIA. The
    CLL Rice mean depends only on the incident inward speed. Neither path
    uses AMPS random numbers or a sampled production output.
    """
    normal, normal_weight, tangent, tangent_weight = quadrature_nodes(order)
    # Work in incident standard deviations; the omitted normal tails beyond
    # twelve standard deviations carry negligible flux relative to this grid.
    lower, upper = max(udotn / std, -12.0), 12.0
    if lower >= upper:
        return 0.0
    half = (upper - lower) / 2
    z = normal * half + (lower + upper) / 2
    w = z * std - udotn
    flux_weight = normal_weight * half * w * np.exp(-z**2 / 2) / math.sqrt(2 * math.pi)
    if model == "dria":
        # Convention A sets T_r(v) using each incident speed. The outgoing
        # flux Maxwellian has mean sqrt(pi k T_r/(2 m)) in the outward normal.
        a = coeff["energy_accommodation"]
        vt_sq = (ut + std * tangent[:, None])**2 + (std * tangent[None, :])**2
        v_sq = w[:, None, None]**2 + vt_sq[None, :, :]
        un = np.sqrt((math.pi / 2) * ((1 - a) * v_sq / 3 + a * wall_std**2))
        mean_normal = np.einsum("ijk,j,k->i", un, tangent_weight, tangent_weight)
    elif model == "cll":
        # Rice distribution of the reflected normal speed. Scaled Bessel
        # functions keep its first moment finite in the high-drift regime.
        a = coeff["normal_energy_accommodation"]
        if a == 0:
            mean_normal = w
        else:
            s = math.sqrt(a) * wall_std
            x = (1 - a) * w*w / (4*s*s)
            mean_normal = s * math.sqrt(math.pi / 2) * ((1 + 2*x)*ive(0, x) + 2*x*ive(1, x))
    else:
        raise ValueError(f"Unsupported slab model {model}")
    return float(flux_weight @ mean_normal)


def panel_force(velocity, areas, normals, mass, model, coeff, order):
    """Compute force [N] on a convex slab in body axes for a single gas."""
    std = math.sqrt(slab.KB * slab.GAS_K / mass)
    std_wall = math.sqrt(slab.KB * slab.WALL_K / mass)
    tangent_accommodation = coeff.get("tangential_momentum_accommodation", 1.0)
    fluxes = []
    for area, normal in zip(areas, normals):
        un = float(velocity @ normal)
        tangent = velocity - un * normal
        incoming, incident_pressure = slab.incoming_moments(-un, std)
        emitted_pressure = reflected_pressure(un, float(np.linalg.norm(tangent)), std, std_wall, model, coeff, order)
        fluxes.append(area * (-normal * (incident_pressure + emitted_pressure)
                             + tangent * (tangent_accommodation * incoming)))
    return slab.DENSITY * mass * np.sum(fluxes, axis=0)


def missing_drag_bound(velocity, areas, distance, dt, moves, model, coeff, references):
    """Upper bound incident startup deficit with the exact reflected mean bound."""
    cutoff = distance / (moves * dt)
    speed = float(np.linalg.norm(velocity))
    limits = {}
    for gas, mass in slab.MASS.items():
        std = math.sqrt(slab.KB * slab.GAS_K / mass)
        wall_std = math.sqrt(slab.KB * slab.WALL_K / mass)
        fmax = math.exp(-max(speed - cutoff, 0.0)**2 / (2*std**2)) / (2*math.pi*std**2)**1.5
        if model == "dria":
            a = coeff["energy_accommodation"]
            slope = 1 + math.sqrt(math.pi*(1-a)/6)
            intercept = math.sqrt(math.pi*a/2) * wall_std
        else:
            a = coeff["normal_energy_accommodation"]
            slope = 1 + math.sqrt(1-a) + coeff["tangential_momentum_accommodation"]
            intercept = math.sqrt(math.pi*a/2) * wall_std
        # Bound |v-v_out_mean| by slope*r+intercept for r=|v|. The inward
        # hemisphere integral of |v_n| then gives the following r moments.
        moment = math.pi * (slope*cutoff**5/5 + intercept*cutoff**4/4)
        limits[gas] = slab.DENSITY * mass * float(sum(areas)) * fmax * moment
    limits["total"] = sum(limits.values())
    unit = velocity / speed
    return {s: limits[s] / float(np.asarray(references[s]) @ unit) for s in references}


def deck(name, seed, velocity, model, coeff, speed, windows):
    template = slab.make_deck(name, seed, velocity, model)
    parameters = "".join("    #begin species: " + gas + "\n" +
                         "".join(f"      {key} = {value:.17g}\n" for key, value in coeff.items()) +
                         "    #end species\n" for gas in slab.MASS)
    return (template.replace("  #end physics\n", parameters + "  #end physics\n")
            .replace("characteristic_speed_m_s = 8000", f"characteristic_speed_m_s = {speed:.17g}")
            .replace(f"iterations = {sum(slab.WINDOWS) - 2}", f"iterations = {sum(windows) - 2}"))


def prepare(original, output, cpus):
    prior = json.loads((original / "plan.json").read_text())
    build = json.loads((original / "build.json").read_text())
    exe = Path(build["executable"])
    if slab.digest(exe) != build["executable_sha256"] or build.get("injection_flux") != "normal-drift":
        raise ValueError("Expected the audited normal-flux build")
    output.mkdir(parents=True)
    shutil.copyfile(original / "build.json", output / "build.json")
    _, areas, normals, tri = slab.read_slab()
    worklist = [("dria", 5, 45, target) for target in MATCHED] + [("cll", 5, 45, OXYGEN)]
    worklist += [("cll", 5, 45, target) for target in MATCHED[1:]]
    worklist += [(wall, ratio, angle, OXYGEN) for ratio in (10, 2, 5) for angle in (0, 45, 75, 85)
                 for wall in LAW if (ratio, angle) != (5, 45)]
    jobs = {}
    for wall, ratio, angle, gas in worklist:
        specular_case = f"specular-s{ratio}-a{angle:02}"
        grid = original / specular_case / "PT/plots/VolumeMesh.dat"
        distance, dt_orig = transit_geometry(grid, tri)
        parent = prior["cases"][specular_case]
        scale = math.sqrt(slab.MASS[OXYGEN] / slab.MASS[gas])
        velocity = np.array(parent["velocity_m_s"]) * scale
        test_speed = 8000 * scale
        coeff = LAW[wall]
        reference = {}
        errors = {}
        for species, mass in slab.MASS.items():
            coarse = panel_force(velocity, areas, normals, mass, wall, coeff, 20)
            refined = panel_force(velocity, areas, normals, mass, wall, coeff, 40)
            error = float(np.linalg.norm(refined - coarse) / np.linalg.norm(refined))
            if error > 5e-9:
                finer = panel_force(velocity, areas, normals, mass, wall, coeff, 80)
                error = float(np.linalg.norm(finer - refined) / np.linalg.norm(finer))
                refined = finer
            if error > 5e-9:
                raise ValueError(f"Force quadrature did not stabilize for {wall} S{ratio} A{angle}, {species}")
            reference[species] = refined.tolist()
            errors[species] = error
        reference["total"] = np.sum(list(reference.values()), axis=0).tolist()
        # The three V5 targets at each wall use the same exact slot exposure.
        # Changing characteristic speed with U fixes the nondimensional
        # time step U*dt at the same geometry. For the rest of V4 choose the
        # first 1000-slot native window whose startup bound meets the design.
        matched = (ratio, angle) == (5, 45)
        windows = list(SCHEDULE) + ([1000] if matched else [])
        for attempts in range(8):
            moves = sum(windows) - 1
            upper = missing_drag_bound(velocity, areas, distance, dt_orig/scale, moves, wall, coeff, reference)
            windows.append(1000)
            if max(upper.values()) < RELATIVE_BOUND:
                break
            if matched:
                raise ValueError("A matched V5 state needs more than the common planned burn-in")
        else:
            raise ValueError("No valid analytical startup bound for a slab case")
        name = f"{wall}-s{ratio}-a{angle:02}-{gas.split('_')[0].lower()}"
        cpu = cpus[len(jobs) % len(cpus)]
        seed = SEED + 100 * len(jobs)
        folder = output / name
        folder.mkdir()
        shutil.copyfile(original / specular_case / "goce.bdf", folder / "goce.bdf")
        if slab.digest(folder / "goce.bdf") != prior["mesh_sha256"]:
            raise ValueError("Converted specimen differs from the original V2 geometry")
        (folder / "slab.in").write_text(deck(name, seed, velocity, wall, coeff, test_speed, windows))
        pin = ["taskset", "--cpu-list", str(cpu)]
        cmd = pin + ["mpiexec", "-n", "1", "--bind-to", "none"] + pin + [str(exe), "-i", "slab.in", "-case", name]
        jobs[name] = dict(wall=wall, seed=seed, velocity_m_s=velocity.tolist(), incidence_deg=angle,
                          projected_area_m2=parent["projected_area_m2"], oxygen_speed_ratio=ratio*scale,
                          characteristic_speed_m_s=test_speed, reference_force_N=reference, quadrature_fractional_change=errors,
                          coefficient=coeff, startup_fraction_bound=upper, time_step_lower_s=dt_orig/scale,
                          native_grid_sha256=slab.digest(grid), maximum_path_length_m=distance, burn_in_moves=moves,
                          windows=windows, cpu=cpu, command=cmd, input_sha256=slab.digest(folder / "slab.in"),
                          target_species=gas, relative_reference_speed=ratio, v4=gas == OXYGEN, v5=matched)
    slab.write_json(output / "plan.json", dict(cases=jobs, cpus=cpus, ranks=1,
                    original_plan_sha256=slab.digest(original / "plan.json"), mesh_sha256=prior["mesh_sha256"],
                    executable=str(exe), executable_sha256=build["executable_sha256"], driver_sha256=slab.digest(Path(__file__)),
                    component_sigma_limit=prior["component_sigma_limit"], drag_sigma_limit=prior["drag_sigma_limit"]))


def do_run(output, name, case, plan):
    work = output / name
    if slab.digest(work / "slab.in") != case["input_sha256"] or slab.digest(work / "goce.bdf") != plan["mesh_sha256"]:
        raise ValueError("Input or mesh digest changed before launch")
    with (work / "run.log").open("x") as log:
        code = subprocess.run(case["command"], cwd=work, stdout=log, stderr=subprocess.STDOUT,
                              env=dict(os.environ, OMP_NUM_THREADS="1")).returncode
    (work / "run.status").write_text(f"{code}\n")
    if code:
        raise ValueError(f"Native AMPS exit code {code}")
    plots = work / "PT/plots"
    if slab.digest(plots / "VolumeMesh.dat") != case["native_grid_sha256"]:
        raise ValueError("Realized volume mesh differs from the grid used for the transit estimate")
    echo = dict(line.split("=", 1) for line in (plots / "drag-coefficient-test.dat").read_text().splitlines() if "=" in line)
    if (int(echo["iterations"]) != sum(case["windows"]) - 2
            or int(echo["sample_length"]) != case["windows"][-1]
            or not math.isclose(float(echo["characteristic_speed_m_s"]), case["characteristic_speed_m_s"], rel_tol=5.01e-10)):
        raise ValueError("Native time step or planned force window differs")
    for species in slab.MASS:
        for key, value in case["coefficient"].items():
            if not math.isclose(float(echo[f"species.{species}.{key}"]), value, rel_tol=5.01e-10):
                raise ValueError(f"Native wall parameter mismatch for {species}: {key}")
    status = slab.audit(work, name, case, dict(plan, windows=case["windows"]))
    if status["native_history_windows"] != case["windows"]:
        raise ValueError("Unexpected extra or missing windows")
    native = json.loads((plots / "force.json").read_text())
    row = next(r for r in native["species"] if r["name"] == case["target_species"])
    q_area = 0.5 * slab.DENSITY * slab.MASS[row["name"]] * native["inflow"]["speed_m_s"]**2 * case["projected_area_m2"]
    status.update(c_cartesian=(np.asarray(row["force_N"]) / q_area).tolist(),
                  sigma_c_cartesian=(np.asarray(row["sigma_force_N"]) / q_area).tolist(),
                  c_drag=row["drag_N"] / q_area, sigma_c_drag=row["sigma_drag_N"] / q_area)
    return status


def launch(output):
    plan = json.loads((output / "plan.json").read_text())
    if slab.digest(Path(__file__)) != plan["driver_sha256"] or slab.digest(Path(plan["executable"])) != plan["executable_sha256"]:
        raise ValueError("Frozen runner or executable changed")

    def lane(cpu):
        # Pin each lane to a separate physical core and disable MPI binding.
        # Serialization guarantees equal handling when cadences vary by case.
        for name, spec in plan["cases"].items():
            if spec["cpu"] != cpu:
                continue
            try:
                result = do_run(output, name, spec, plan)
            except (OSError, ValueError, KeyError, IndexError, StopIteration) as exc:
                result = dict(status="ERROR", reason=str(exc))
            slab.write_json(output / name / "result.json", result)
            print(name, result["status"], flush=True)

    with ThreadPoolExecutor(max_workers=len(plan["cpus"])) as pool:
        list(pool.map(lane, plan["cpus"]))
    report(output)


def report(output):
    plan = json.loads((output / "plan.json").read_text())
    records = {}
    for name in plan["cases"]:
        folder = output / name
        record = folder / "result.json"
        records[name] = json.loads(record.read_text()) if record.exists() else dict(status="RUNNING" if (folder/"run.log").exists() else "QUEUED")
    # Compare equal-S/Tw/Tg cases from separate seeds. Combine the native
    # independent-hit force standard errors in quadrature without adding any
    # uncertainty threshold from the observed residuals.
    comparisons = {}
    for wall in LAW:
        matched = {s["target_species"]: records[k] for k, s in plan["cases"].items() if s["v5"] and s["wall"] == wall}
        for i, a in enumerate(MATCHED):
            for b in MATCHED[i+1:]:
                pair = f"{wall}-{a}-{b}"
                if any(matched[s]["status"] not in ("PASS", "FAIL") for s in (a, b)):
                    comparisons[pair] = dict(status="PENDING")
                    continue
                p, q = matched[a], matched[b]
                v = np.subtract(p["c_cartesian"], q["c_cartesian"])
                sd = np.hypot(p["sigma_c_cartesian"], q["sigma_c_cartesian"])
                z = v / sd
                drag_z = (p["c_drag"] - q["c_drag"]) / math.hypot(p["sigma_c_drag"], q["sigma_c_drag"])
                accepted = max(float(np.max(np.abs(z))), abs(drag_z)) <= plan["component_sigma_limit"]
                comparisons[pair] = dict(status="PASS" if accepted else "FAIL", cartesian_z=z.tolist(), drag_z=drag_z)
    v4 = [records[name]["status"] for name, s in plan["cases"].items() if s["v4"]]
    counts = {s: v4.count(s) for s in ("PASS", "FAIL", "ERROR", "RUNNING", "QUEUED")}
    slab.write_json(output / "report.json", dict(v4_counts=counts, v5=comparisons, runs=records))
    print(f"V4 {counts}; V5 pairs {dict((k, v['status']) for k,v in comparisons.items())}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    plan_parser = sub.add_parser("plan")
    plan_parser.add_argument("original", type=Path)
    plan_parser.add_argument("output", type=Path)
    plan_parser.add_argument("--cpus", nargs="+", type=int, default=[12, 13, 14, 15])
    for action in ("run", "report"):
        sub.add_parser(action).add_argument("output", type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    if args.action == "plan":
        if len(set(args.cpus)) != len(args.cpus) or not set(args.cpus).issubset(os.sched_getaffinity(0)):
            parser.error("CPU lanes must be distinct and available")
        prepare(args.original.resolve(), output, args.cpus)
    elif args.action == "run":
        launch(output)
    else:
        report(output)
