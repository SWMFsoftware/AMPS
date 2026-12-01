#!/usr/bin/env python3
"""GCV-13 A. Run one physical C2/a3/b2 fixture in SI and two NORM bases."""

import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import sys


TEST = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(TEST / "srcGCOrbits"))
import gcv04_oracle as orbit  # independent GCV-04 fixture and unit factors
sys.path.insert(0, str(TEST / "srcGCUniformOscillation" / "oracle"))
from gcv05_oracle import read_params

C = 299792458.0  # exact SI metre definition, independent of the executable
MU0_REF = 4.0e-7 * math.pi  # Gaussian-to-SI Ampère convention of GCV-05
FIXTURE = TEST / "srcGCUniformOscillation" / "gcv05v3_params_si_c2.txt"
SCALES = {
    "si": None,
    "norm1": (1.0e-7 * orbit.E_AMPS**2 / orbit.AMU_AMPS, C, orbit.AMU_AMPS),
    "norm2": (1.0e3, C, 2.0 * orbit.AMU_AMPS),
}
SCIENCE_TOL = 1.0e-11
# At most 40 roundings in the independent factor and dimensionless-input
# reconstruction (40*2^-53 = 4.45e-15). A printed double round-trips exactly.
CONVERSION_TOL = 1.0e-14


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read_rows(path, nrows, ncols):
    rows = [[float(x) for x in line.split()] for line in path.read_text().splitlines()
            if line.strip() and not line.startswith("#")]
    require(len(rows) == nrows, f"{path}: wrong row count")
    require(all(len(r) == ncols and all(map(math.isfinite, r)) for r in rows),
            f"{path}: nonfinite data or wrong column count")
    return rows


def close(name, actual, expected):
    require(math.isfinite(actual) and abs(actual - expected) <= abs(expected) * CONVERSION_TOL,
            f"{name}: read-back {actual:.17e}, expected {expected:.17e}")


def vector_close(name, actual, expected):
    require(len(actual) == len(expected), f"{name}: wrong vector size")
    for a, b in zip(actual, expected):
        close(name, a, b)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(out):
    out.mkdir(parents=True)
    declared = FIXTURE.read_text()
    require(declared.count("\nunit_mode SI\n") == 1, "expected one SI declaration in C2")
    for mode, scales in SCALES.items():
        params = declared
        if scales:
            params = declared.replace("\nunit_mode SI\n", "\nunit_mode NORM\n")
            params += "\n# Same physical inputs above in SI. Convert to this NORM basis at startup.\n"
            params += "gcv13_norm_scales " + " ".join(map(repr, scales)) + "\n"
        (out / f"plasma-{mode}.params").write_text(params)


def execute(out, launcher, plasma_si, plasma_norm, orbit_si, orbit_norm):
    binaries = {"plasma": (plasma_si, plasma_norm), "orbit": (orbit_si, orbit_norm)}
    for mode, scales in SCALES.items():
        for fixture in ("plasma", "a3", "b2"):
            run = out / f"{fixture}-{mode}"
            run.mkdir()
            app = "plasma" if fixture == "plasma" else "orbit"
            exe = binaries[app][int(scales is not None)].resolve(strict=True)
            command = [launcher, "-np", "1", str(exe)]
            if fixture == "plasma":
                params = run / "gcv05.params"
                params.write_bytes((out / f"plasma-{mode}.params").read_bytes())
            else:
                command += ["-case", fixture, "-level", "0", "-push-path", "direct", "-out", "."]
                if scales:
                    command += ["-gcv13-norm-scales", *map(repr, scales)]
            with (run / "stdout.log").open("w") as stdout, (run / "stderr.log").open("w") as stderr:
                proc = subprocess.run(command, cwd=run, env={**os.environ, "OMP_NUM_THREADS": "1"},
                                      stdout=stdout, stderr=stderr)
            manifest = {"command": command, "mpi_ranks": 1, "omp_threads": 1,
                        "exit_code": proc.returncode, "executable_sha256": digest(exe),
                        "external_data": None, "seed": 100}
            if fixture == "plasma":
                manifest["parameters_sha256"] = digest(params)
            (run / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


def plasma(run, scales):
    declared = read_params(FIXTURE)
    params = read_params(run / "gcv05.params")
    require(params.pop("unit_mode") == ["NORM" if scales else "SI"], "C2 declared unit mismatch")
    declared.pop("unit_mode")
    if scales:
        require(tuple(map(float, params.pop("gcv13_norm_scales"))) == scales, "C2 declared scale mismatch")
    require(params == declared, "C2 physical declarations differ")
    get = lambda key: float(declared[key][0])
    man = {r[0]: r[1:] for r in (line.split() for line in (run / "gcv05_code_manifest.txt").read_text().splitlines())}
    nat = lambda key: float(man[key][0])
    n, dt, vp, mu = map(get, ("number_density", "dt", "v_parallel0_electron", "mu_electron"))
    size = (get("xmax") - get("xmin")) / get("cells_per_dim")
    nside = int(get("particles_per_cell_dim"))
    b = tuple(map(float, declared["B0"]))
    vi = tuple(map(float, declared["v0_ion"]))
    abs_b = math.hypot(*b)
    w = n * size**3 / nside**3
    steps = int(get("n_steps"))
    require(steps == 200 and declared["polarization"] == ["on"], "expected 200-step C2, polarization on")
    require(man["compiled_unit_mode"] == ["NORM" if scales else "SI"], "C2 executable unit mismatch")
    require(nat("ecsim_LightSpeed") == (1.0 if scales else 100.0 * C), "C2 executable c mismatch")
    for key, value in {"mpi_ranks": 1, "electron_is_gc": 1, "ion_is_gc": 0,
                       "polarization_enabled": 1, "n_steps": steps, "ecsim_theta": 0.5}.items():
        require(nat(key) == value, f"C2 executable {key} mismatch")
    close("C2 electron charge", nat("electron_charge_C"), -orbit.E_AMPS)
    close("C2 ion charge", nat("ion_charge_C"), orbit.E_AMPS)
    close("C2 electron mass", nat("electron_mass_kg"), orbit.ME_AMPS)
    close("C2 ion mass", nat("ion_mass_kg"), orbit.AMU_AMPS)
    if scales:
        read_scales = tuple(map(float, man["gcv13_norm_scales"]))
        require(read_scales[1] == C, "C2 active normalization represents a different physical c")
        vector_close("C2 normalization", read_scales, scales)
    f = orbit.norm_factors(*scales) if scales else orbit.SI_FACTORS
    velocity, magnetic, electric = [f[key] for key in ("Si2NoV", "Si2NoB", "Si2NoE")]
    mu_factor = f["Si2NoM"] * velocity**2 / magnetic
    vector_close("C2 B0", tuple(map(float, man["B0"])), tuple(a * magnetic for a in b))
    vector_close("C2 ion v0", tuple(map(float, man["v0_ion"])), tuple(a * velocity for a in vi))
    for key, value in {"global_time_step": dt * f["Si2NoT"], "cell_size": size * f["Si2NoL"],
                       "v_parallel0_electron": vp * velocity, "mu_electron": mu * mu_factor,
                       "electron_weight": w, "ion_weight": w}.items():
        close("C2 " + key, nat(key), value)
    code_dt = nat("global_time_step")
    code_h = nat("cell_size")
    code_n = w * nside**3 / code_h**3
    code_b = math.hypot(*map(float, man["B0"]))
    me, qe = orbit.ME_AMPS, orbit.E_AMPS
    # The SI code uses the Gaussian conversion but the reported particle
    # velocity, B, etc. are SI. In NORM, c=1 and the coefficient in Ampère
    # is 4*pi. This reconstructs the same four dimensionless physical inputs.
    if scales:
        close("C2 code density", nat("gcv13_normalized_density"), code_n)
        code_me = nat("units_si2no_m_electron")
        code_qe = abs(nat("units_si2no_q_electron"))
        close("C2 active mass", code_me, me * f["Si2NoM"])
        close("C2 active charge", code_qe, qe * f["Si2NoQ"])
        code_c, code_kappa = 1.0, 4.0 * math.pi
    else:
        code_me, code_qe = nat("electron_mass_kg"), abs(nat("electron_charge_C"))
        code_c, code_kappa = C, MU0_REF * C**2
    dims = {
        "c_dt_over_h": code_c * code_dt / code_h,
        "vperp_over_c": math.sqrt(2.0 * nat("mu_electron") * code_b / code_me) / code_c,
        "omega_e_dt": code_qe * code_b * code_dt / code_me,
        "omega_pe_dt": math.sqrt(code_kappa * code_n * code_qe**2 / code_me) * code_dt,
        "weight_over_nh3": nat("electron_weight") / (code_n * code_h**3),
    }
    expect = (C * dt / size, math.sqrt(2.0 * mu * abs_b / me) / C,
              qe * abs_b * dt / me, math.sqrt(MU0_REF * C**2 * n * qe**2 / me) * dt,
              1.0 / nside**3)
    for key, value in zip(dims, expect):
        close("C2 " + key, dims[key], value)

    rows = read_rows(run / "gcv05_diag.dat", steps + 1, 34)
    solver = read_rows(run / "gcv05_solver.dat", steps, 10)
    require(all(r[0] == i and r[4] == 1 and r[1] <= get("solver_tol")
                for i, r in enumerate(solver, 1)), "C2 solve did not meet its declared residual criterion")
    ncorners = int(get("cells_per_dim"))**3
    nmarkers = ncorners * nside**3
    series = {"E": [], "parallel_velocity": [], "ion_velocity": [], "gc_transport_velocity": [], "energy": []}
    require(rows[0][2:5] == [0.0] * 3, "C2 initial electric field is nonzero")
    for i, r in enumerate(rows):
        require(r[0] == i and r[24:29] == [nmarkers, nmarkers, 0, ncorners, 0], "C2 marker/corner integrity")
        close("C2 time", r[1], i * code_dt)
        series["E"].append(tuple(a / electric for a in r[2:5]))
        series["parallel_velocity"].append((r[8] / velocity,))
        series["ion_velocity"].append(tuple(a / velocity for a in r[15:18]))
        series["gc_transport_velocity"].append(tuple(a / velocity for a in r[11:14]))
        e2 = r[6] / electric**2
        e_perp2 = (r[6] - r[7]) / electric**2
        kinetic = n * (me * r[10] + orbit.AMU_AMPS * r[19]) / (2.0 * nmarkers * velocity**2)
        # GCV-05 discrete energy density in SI: kinetic + mu*B +
        # polarization energy + electric field energy. The uniform static
        # magnetic field energy is constant and is excluded from this norm.
        energy = kinetic + n * mu * abs_b + n * me * e_perp2 / (2.0 * abs_b**2) + e2 / (2.0 * MU0_REF * C**2)
        series["energy"].append((energy,))
    initial_energy = series["energy"][0][0]
    series["relative_energy"] = [(e[0] / initial_energy,) for e in series.pop("energy")]
    return dims, series


def orbit_run(run, case, scales):
    meta = json.loads((run / "meta.json").read_text())
    require(meta["case"] == case and meta["level_index"] == 0 and meta["n_ranks"] == 1 and
            meta["push_path"] == "direct" and meta["driver_status"] == "complete", "orbit did not complete the fixture")
    require(meta["unit_mode"] == ("NORM" if scales else "SI"), "orbit executable unit mismatch")
    require(meta["light_speed_code"] == (1.0 if scales else 100.0 * C), "orbit executable c mismatch")
    if scales:
        require(tuple(meta["norm_scales_SI"]) == scales, "orbit normalization declaration mismatch")
    f = orbit.norm_factors(*scales) if scales else orbit.SI_FACTORS
    for key, val in f.items():
        close("orbit " + key, meta["factors"][key], val)
    reference = orbit.build_fixture(case, 0, "SI")
    for key, factor in {"q": "Q", "m": "M", "h": "L", "dt": "T", "B0": "B", "vperp0": "V"}.items():
        close("orbit " + key, meta[key], reference[key] * f["Si2No" + factor])
    h, dt = reference["h"], reference["dt"]
    velocity, length = f["Si2NoV"], f["Si2NoL"]
    bfield = f["Si2NoB"]
    mu_factor = f["Si2NoM"] * velocity**2 / bfield
    close("orbit mu", meta["mu"], reference["mu"] * mu_factor)
    vector_close("orbit initial X", meta["x0"], tuple(a * length for a in reference["x0"]))
    expected_e = tuple(a * f["Si2NoE"] for a in reference["E"])
    vector_close("orbit prescribed E", meta["E"], expected_e)
    vector_close("orbit gathered E", meta["field_check_E_interp"], expected_e)
    magnetic_at_start, _ = orbit.field_B_gradB(reference, reference["x0"])
    vector_close("orbit gathered B", meta["field_check_B_interp"], tuple(a * bfield for a in magnetic_at_start))
    require(meta["polarization_enabled"] is True, "orbit polarization differs from declared default ON")
    steps = reference["nsteps"]
    rows = read_rows(run / "traj.dat", steps + 1, 17)
    series = {"position_over_h": [], "parallel_velocity": [], "gc_transport_velocity": [],
              "magnetic_moment": [], "energy": []}
    for i, r in enumerate(rows):
        require(r[0] == i and r[14] == 0 and r[16] == 1 and
                r[15] == (meta["code_motion_finished"] if i else -100), "orbit marker integrity")
        close("orbit time", r[1], i * dt * f["Si2NoT"])
        x = [a / length for a in r[2:5]]
        vpar = r[5] / velocity
        magnetic_at_x, _ = orbit.field_B_gradB(reference, x)
        abs_b = math.hypot(*magnetic_at_x)
        mu = r[6] / mu_factor
        ve = math.hypot(*orbit.cross(reference["E"], magnetic_at_x)) / abs_b**2
        # Static E gives zero polarization drift, but polarization ON
        # includes 1/2 m |v_E|^2 in the GC energy even in static fields.
        energy = 0.5 * orbit.ME_AMPS * (vpar**2 + ve**2) + mu * abs_b
        series["position_over_h"].append(tuple(a / h for a in x))
        series["parallel_velocity"].append((vpar,))
        series["gc_transport_velocity"].append(tuple(a / velocity for a in r[7:10]))
        series["magnetic_moment"].append((mu,))
        series["energy"].append((energy,))
    initial_energy = series["energy"][0][0]
    series["relative_energy"] = [(e[0] / initial_energy,) for e in series.pop("energy")]
    return {"c_dt_over_h": C * dt / h, "omega_e_dt": reference["Omega0"] * dt,
            "vperp_over_c": reference["vperp0"] / C}, series


def compare(first, second):
    diff = max(math.hypot(*(a - b for a, b in zip(x, y))) for x, y in zip(first, second))
    magnitude = max(math.hypot(*v) for series in (first, second) for v in series)
    return diff / magnitude if magnitude else 0.0


def check(out):
    result = {"test": "GCV-13 A", "status": "ERROR", "comparisons": {}, "inputs": {},
              "threshold": SCIENCE_TOL, "conversion_roundoff_budget": CONVERSION_TOL}
    try:
        for fixture in ("plasma", "a3", "b2"):
            all_series = {}
            for mode, scales in SCALES.items():
                run = out / f"{fixture}-{mode}"
                man = json.loads((run / "run_manifest.json").read_text())
                require(man["exit_code"] == 0, f"{run}: executable exited {man['exit_code']}")
                dimensions, data = plasma(run, scales) if fixture == "plasma" else orbit_run(run, fixture, scales)
                all_series[mode] = data
                result["inputs"][run.name] = dimensions
            for a, b in itertools.combinations(SCALES, 2):
                result["comparisons"][f"{fixture}:{a}/{b}"] = {
                    key: compare(data, all_series[b][key]) for key, data in all_series[a].items()}
        evident = [x for pair in result["comparisons"].values() for x in pair.values()]
        result["max_relative_difference"] = max(evident)
        result["status"] = "PASS" if max(evident) <= SCIENCE_TOL else "FAIL"
    except (ValueError, OSError, KeyError, TypeError, ZeroDivisionError) as exc:
        result["error"] = str(exc)
    (out / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    return 0 if result["status"] == "PASS" else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("out", type=Path)
    run = sub.add_parser("run")
    run.add_argument("out", type=Path)
    run.add_argument("--launcher", default="mpirun")
    for key in ("plasma-si", "plasma-norm", "orbit-si", "orbit-norm"):
        run.add_argument("--" + key, type=Path, required=True)
    evaluate = sub.add_parser("check")
    evaluate.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.out)
    elif args.command == "run":
        execute(args.out, args.launcher, args.plasma_si, args.plasma_norm, args.orbit_si, args.orbit_norm)
    else:
        return check(args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
