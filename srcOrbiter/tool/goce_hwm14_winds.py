#!/usr/bin/env python3
"""Evaluate two stated HWM14 height conventions and prepare GOCE wind controls."""

import argparse
import csv
from datetime import datetime, timedelta, timezone
import fcntl
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import numpy as np

from goce_controlled_inflow import (
    ROOT, RANKS, STUDY, angle, digest, observable, read_json,
    render_case, reserved_rank_seeds, write_json,
)

ALTITUDE_FIELDS = {
    "wgs84-ellipsoidal": "wgs84_ellipsoidal_m",
    "egm96-geopotential-ussa76": "egm96_geopotential_m",
}
ALTITUDES = tuple(ALTITUDE_FIELDS)
ANCHORS = ("two-orbits-013", "two-orbits-038")
SCHEMA = "amps-goce-hwm14-sensitivity/1"
NRL_HASHES = {
    "hwm14.f90": "6bb4e031917b44c93201f0289ada8bf6f6d81eb3f292c89151c6937e2e7bf76e",
    "checkhwm14.f90": "6a58eaafb065ffa9d34cfba409f865531b8cbe7c1a0ee274ca6c21fcbeb26091",
    "hwm123114.bin": "6e445f8337c7efc815b7ff7f9f967d8a9a16b469d93df9c46e54930553beb906",
    "dwm07b104i.dat": "f2b8eff002d55b0f6d49d202c73b7a9cb6685f2c6bb57f1291a2adc7aa07cf4f",
    "gd2qd.dat": "6bb1f2384e30b409240ee92c32726ed2a3d73eb550c05e0969d1178032319804",
    "Check/gfortran.txt": "2b1d4f4f103be3531393c48bf32d034548babfb6c080549884cad9fd3a2c8652",
}
GEOID_HASH = "c02a6eb70a7a78efebe5adf3ade626eb75390e170bb8b3f36136a2c28f5326a0"
# U.S. Standard Atmosphere (1976), Eq. 8, radius for the standardized
# gravity profile. The EGM96 conversion first makes height relative to MSL.
STANDARD_RADIUS_M = 6356766.0


def validate_hashes(sources):
    for file, expected in sources.items():
        if digest(Path(file)) != expected:
            raise ValueError(f"Input identity mismatch: {file}")


def wind_ecef(lat_deg, lon_deg, north_m_s, east_m_s):
    """Rotate the native horizontal velocity to rotating-Earth Cartesian axes."""
    lat, lon = map(math.radians, (lat_deg, lon_deg))
    north = np.array([-math.sin(lat)*math.cos(lon), -math.sin(lat)*math.sin(lon), math.cos(lat)])
    east = np.array([-math.sin(lon), math.cos(lon), 0.0])
    return north_m_s*north + east_m_s*east


def flow_with_wind(conditions, north_m_s, east_m_s):
    """Return the gas velocity relative to GOCE in the archived GRF axes."""
    lat, lon, _ = conditions["geodetic"]
    transform = np.asarray(conditions["grf_from_ecef"])
    satellite = np.asarray(conditions["ecef_velocity_m_s"])
    baseline = np.asarray(conditions["flow_grf_m_s"])
    if (transform.shape != (3, 3) or not np.all(np.isfinite(transform))
            or not np.allclose(transform.T @ transform, np.eye(3), rtol=0, atol=1e-12)
            or not math.isclose(np.linalg.det(transform), 1.0, abs_tol=1e-12, rel_tol=0)):
        raise ValueError("Expected a proper EFRF-to-GRF rotation")
    if not np.allclose(transform @ (-satellite), baseline, atol=2e-10, rtol=0):
        raise ValueError("Archive is not the corotation-only EFRF baseline")
    # The archived velocity is already d(r_EFRF)/dt. An added omega x r
    # here would double count corotation. A *relative* neutral wind changes
    # the common Earth-fixed gas velocity by just w. A rotation of the
    # difference needs no time derivative of the rotation.
    wind_grf = transform @ wind_ecef(lat, lon, north_m_s, east_m_s)
    result = baseline + wind_grf
    if not np.all(np.isfinite(result)):
        raise ValueError("Nonfinite GOCE wind or relative velocity")
    return result, wind_grf


def read_gfz(path):
    """Parse the frozen GFZ file according to its native a_p column header."""
    table = {}
    for line in path.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split()
        if len(fields) != 28:
            raise ValueError("Unexpected GFZ column count")
        date = datetime(*map(int, fields[:3]), tzinfo=timezone.utc).date()
        if date in table:
            raise ValueError(f"Malformed or repeated GFZ daily row {date}")
        table[date] = (tuple(map(int, fields[15:23])), int(fields[27]))
    return table


def wind_inputs(conditions, table, geoid):
    utc = datetime.fromisoformat(conditions["utc"])
    if utc.utcoffset() != timedelta(0):
        raise ValueError("Expected explicit UTC epoch for HWM14")
    seconds = (utc - utc.replace(hour=0, minute=0, second=0, microsecond=0)).total_seconds()
    ap_values, flag = table[utc.date()]
    index = int(seconds // (3*3600))
    ap = ap_values[index]
    msis_inputs = conditions["msis_input"]
    doy = utc.timetuple().tm_yday
    if flag < 1 or not 0 <= ap <= 400:
        raise ValueError("Missing or nondefinitive GFZ ap")
    if (doy, seconds, ap) != (msis_inputs[0], msis_inputs[1], msis_inputs[8]):
        raise ValueError("Independent UTC and GFZ inputs disagree with the archive")
    lat, lon, h = conditions["geodetic"]
    msl_height = geoid.transform(lon, lat, h, errcheck=True)[2]
    if not math.isfinite(msl_height) or abs(h-msl_height) > 150 or min(h, msl_height) <= 0:
        raise ValueError("Invalid EGM96 height")
    geopotential_m = STANDARD_RADIUS_M * msl_height / (STANDARD_RADIUS_M + msl_height)
    return dict(utc=conditions["utc"], iyd=(utc.year % 100)*1000 + doy, seconds=seconds,
                gn_lat_deg=lat, gn_lon_deg=lon, ap_3hr=ap, gfz_flag=flag,
                wgs84_ellipsoidal_m=h, egm96_msl_m=msl_height,
                egm96_geoid_undulation_m=h-msl_height,
                egm96_geopotential_m=geopotential_m)


def build_hwm(nrl, directory):
    """Verify NRL assets, build locally and reproduce the native wind table."""
    sources = {str(nrl / name): sha for name, sha in NRL_HASHES.items()}
    validate_hashes(sources)
    directory.mkdir()
    # NRL's open() uses an implicit read-write mode and checks cwd first.
    # Give it verified private copies, avoiding writes to the raw data tree.
    for name in ("hwm123114.bin", "dwm07b104i.dat", "gd2qd.dat"):
        shutil.copyfile(nrl / name, directory / name)
        if digest(directory / name) != NRL_HASHES[name]:
            raise ValueError(f"HWM14 coefficient copy differs: {name}")
    env = dict(os.environ)
    env.pop("HWMPATH", None)
    adapter = Path(__file__).with_name("hwm14_points.f90").resolve()
    sources[str(adapter)] = digest(adapter)
    commands = []
    for name, source in (("native-check", nrl / "checkhwm14.f90"), ("points", adapter)):
        command = ["gfortran", str(source), str(nrl / "hwm14.f90"), "-o", name]
        commands.append(command)
        subprocess.run(command, cwd=directory, check=True)
        sources[str(directory / name)] = digest(directory / name)
    check = subprocess.run(["./native-check"], cwd=directory, env=env,
                           check=True, capture_output=True)
    (directory / "native-check.out").write_bytes(check.stdout)
    if check.stderr or check.stdout != (nrl / "Check/gfortran.txt").read_bytes():
        raise ValueError("Native HWM14 reference check failed")
    adapter_check = verify_adapter(directory, nrl / "Check/gfortran.txt")
    write_json(directory / "build.json", {
        "compiler": subprocess.check_output(["gfortran", "--version"], text=True).splitlines()[0],
        "commands": commands, "source_and_executable_sha256": sources,
        "reference": "211 lines and 740 wind values match native NRL reference byte for byte",
        "adapter": adapter_check,
    })
    return sources


def evaluate_winds(directory, rows):
    """Require every ordered row, including when a Fortran stop returns zero."""
    env = dict(os.environ)
    env.pop("HWMPATH", None)
    inputs = [str(len(rows))]
    for row, convention in rows:
        height = row[ALTITUDE_FIELDS[convention]]
        fields = (row["iyd"], row["seconds"], height/1000,
                  row["gn_lat_deg"], row["gn_lon_deg"], row["ap_3hr"])
        inputs.append(" ".join(map(str, fields)))
    result = subprocess.run(["./points"], input="\n".join(inputs)+"\n",
                            cwd=directory, env=env, check=True, text=True, capture_output=True)
    lines = result.stdout.splitlines()
    if result.stderr or len(lines) != len(rows):
        raise ValueError(f"Incomplete HWM14 output: {result.stderr} {result.stdout[:160]}")
    winds = []
    for i, line in enumerate(lines, 1):
        fields = line.split()
        if len(fields) != 5 or fields[0] != str(i):
            raise ValueError(f"Unexpected HWM14 record {line}")
        vector = tuple(map(float, fields[1:]))
        if not all(map(math.isfinite, vector)):
            raise ValueError("HWM14 returned nonfinite winds")
        winds.append(vector)
    return winds


def verify_adapter(directory, native_reference):
    """Check the adapter's input order, wind signs and quiet/ap=0 distinction."""
    lines = native_reference.read_text().splitlines()
    height_start = lines.index(" height profile") + 4
    magnetic_start = lines.index(" magnetic activity profile") + 4
    rows, expected = [], []

    def reference_row(values, doy, seconds, height_km, lat, lon, ap):
        # The NRL table's columns are independent evidence of the Fortran
        # interface order. Each winds entry was printed to 0.001 m/s.
        row = {"iyd": 95000+doy, "seconds": seconds, "wgs84_ellipsoidal_m": height_km*1000,
               "gn_lat_deg": lat, "gn_lon_deg": lon, "ap_3hr": ap}
        rows.append((row, ALTITUDES[0]))
        expected.append(tuple(values[1:3]+values[5:7]))

    for line in lines[height_start:height_start+17]:
        values = list(map(float, line.split()))
        reference_row(values, 150, 43200, values[0], -45, -85, 80)
    values = list(map(float, lines[magnetic_start].split()))
    if values[0] != 0:
        raise ValueError("Expected first magnetic activity oracle row at ap=0")
    reference_row(values, 280, 75600, 350, 38, 125, 0)
    actual = evaluate_winds(directory, rows)
    max_error = max(abs(a-b) for row, target in zip(actual, expected) for a,b in zip(row,target))
    if max_error > 0.0005001 or actual[-1][:2] == actual[-1][2:]:
        raise ValueError(f"Adapter differs from published NRL reference: {max_error:g} m/s")
    return {"points": len(rows), "wind_components": 4*len(rows), "max_abs_error_m_s": max_error,
            "reference_rounding_half_width_m_s": 0.0005, "ap_zero_total_differs_from_quiet": True}


def prepare(m3, output, nrl, gfz_path, geoid_path, altitude, ledgers, first_seed):
    from pyproj import Transformer, __version__ as pyproj_version, proj_version_str
    sys.path.insert(0, str(STUDY))
    from goce_snapshot_compare import evaluate

    output.mkdir()
    campaign_path = m3 / "campaign.json"
    campaign = read_json(campaign_path)
    (entry,) = [r for r in campaign["runs"] if r["wall"] == "dria" and r["replicate"] == 1]
    reference = m3 / entry["path"]
    original_deck = reference / "flight.in"
    build = m3 / "build.json"
    baseline_receipt = reference / "run-manifest.json"
    receipt = read_json(baseline_receipt)
    build_info = read_json(build)
    sources = {str(campaign_path): digest(campaign_path),
               str(baseline_receipt): digest(baseline_receipt),
               str(Path(__file__).resolve()): digest(Path(__file__)),
               str(original_deck): entry["deck_sha256"],
               str(reference / "wall.json"): entry["wall_sha256"],
               str(reference / "epochs.csv"): entry["epochs_sha256"],
               str(build): receipt["build_receipt_sha256"],
               receipt["executable"]: receipt["executable_sha256"],
               str(ROOT / "input/goce-flight/goce.bdf"): campaign["mesh_sha256"],
               str(ROOT / "input/species.input"): campaign["species_sha256"],
               str(geoid_path): GEOID_HASH}
    for dependency in (Path(__file__).with_name("goce_controlled_inflow.py"),
                       Path(__file__).with_name("goce_drag_inflow_pilot.py"),
                       STUDY / "run_goce_interval.py", STUDY / "run_gracefo_sample.py",
                       STUDY / "goce_snapshot_compare.py"):
        sources[str(dependency.resolve())] = digest(dependency)
    if ((receipt["ranks_per_case"], receipt["threads_per_rank"]) != (RANKS, 1)
            or receipt["executable"] != build_info["executable"]
            or receipt["executable_sha256"] != build_info["executable_sha256"]):
        raise ValueError("M3 archived solver receipts disagree")
    validate_hashes(sources)
    names = [f"two-orbits-{i:03d}" for i in range(1, 51)]
    for name in names:
        file = reference / name / "conditions.json"
        sources[str(file)] = entry["conditions_sha256"][name]
    validate_hashes(sources)
    points = {name: read_json(reference / name / "conditions.json") for name in names}
    gfz_key = str(gfz_path)
    gfz_digests = {point["sources"][gfz_key] for point in points.values()}
    (sources[gfz_key],) = gfz_digests
    validate_hashes({gfz_key: sources[gfz_key]})
    table = read_gfz(gfz_path)
    geoid = Transformer.from_pipeline(f"+inv +proj=vgridshift +grids={geoid_path} +multiplier=1")
    inputs = {name: wind_inputs(point, table, geoid) for name, point in points.items()}

    hwm = output / "hwm14"
    sources.update(build_hwm(nrl, hwm))
    eval_order = [(name, a) for name in names for a in ALTITUDES]
    arguments = [(inputs[name], a) for name, a in eval_order]
    winds = evaluate_winds(hwm, arguments)
    # Order reversal gives each physical point a different cached history.
    # An exact match detects stale-state leakage in the batch procedure.
    if winds != evaluate_winds(hwm, list(reversed(arguments)))[::-1]:
        raise ValueError("HWM14 batch depends on the order of the requested points")
    result = {}
    for (name, convention), (nq, eq, nt, et) in zip(eval_order, winds):
        point = points[name]
        flow, wind_grf = flow_with_wind(point, nt, et)
        base = np.asarray(point["flow_grf_m_s"])
        speed, old_speed = float(np.linalg.norm(flow)), float(np.linalg.norm(base))
        if not math.isclose(float(np.linalg.norm(wind_grf)), math.hypot(nt, et), abs_tol=1e-10):
            raise ValueError("Horizontal wind magnitude did not survive rotation")
        result[name, convention] = {
            **inputs[name], "case": name, "altitude_convention": convention,
            "quiet_north_m_s": nq, "quiet_east_m_s": eq,
            "total_north_m_s": nt, "total_east_m_s": et,
            "wind_grf_m_s": wind_grf.tolist(), "flow_grf_m_s": flow.tolist(),
            "speed_change_m_s": speed-old_speed,
            "angle_change_deg": math.degrees(angle(flow/speed, base/old_speed)),
        }
    write_json(output / "wind-track.json", list(result.values()))
    sources[str(output / "wind-track.json")] = digest(output / "wind-track.json")

    if tuple(campaign["pilot_cases"][i] for i in (1, 3)) != ANCHORS:
        raise ValueError("Historical quarter-arc reference states changed")
    records = [m3 / "campaign.json", *ledgers]
    for path in ledgers:
        sources[str(path)] = digest(path)
    reserved = reserved_rank_seeds(records)
    last_seed = first_seed + RANKS*len(ANCHORS)-1
    if not 1 <= first_seed <= last_seed <= 2**31-1 or reserved.intersection(range(first_seed,last_seed+1)):
        raise ValueError("Invalid or previously used rank seed interval")

    original_text = original_deck.read_text()
    common = original_text.split("  ! 2013-", 1)[0]
    common = common[common.index("#begin application"):].rstrip()
    blocks = {m[1]:m[0] for m in re.finditer(r"^  #begin case: (\S+)\n.*?^  #end case$",
                                              original_text, re.M | re.S)}
    if set(blocks) != set(names):
        raise ValueError("M3 deck case set changed")
    wall = read_json(reference / "wall.json")
    jobs, cards = [], []
    for index, anchor in enumerate(ANCHORS):
        point = points[anchor]
        parent = reference / anchor
        baseline_folder = parent / anchor
        baseline_force = baseline_folder / "PT/plots/force.json"
        evaluate(parent, dict(point, species_number_density_m3={
                         f"{symbol}_NRLMSIS": number for symbol, number in point["species_number_density_m3"].items()}),
                 mpi_ranks=RANKS, wall=wall, deck_path=original_deck, deck_sha256=entry["deck_sha256"],
                 mesh_sha256=campaign["mesh_sha256"], require_components=True)
        sources[str(baseline_force)] = digest(baseline_force)
        name = f"hwm14-{anchor[-3:]}"
        seed = first_seed + RANKS*index
        if not (baseline_folder / "run.status").read_text().strip() == "0":
            raise ValueError(f"Incomplete source simulation {anchor}")
        row = result[anchor, altitude]
        velocity = row["flow_grf_m_s"]
        keep = ("simulated_density_kg_m3", "species_number_density_m3", "along_grf",
                "mass_kg", "wall_K", "alpha", "mesh_sha256", "msis_result")
        new = {key: point[key] for key in keep}
        new.update(flow_grf_m_s=velocity, cases={name: seed},
                   atmosphere=f"Conditional HWM14 neutral wind sensitivity, {altitude}")
        folder = output / name
        folder.mkdir()
        write_json(folder / "conditions.json", new)
        sources[str(folder / "conditions.json")] = digest(folder / "conditions.json")
        cards.append(render_case(name, blocks[anchor], velocity, point["msis_result"]["Tn"], seed))
        jobs.append({"case": name, "anchor": anchor, "variant": altitude, "rank_seeds": list(range(seed, seed+RANKS)),
                     "baseline_force": str(baseline_force), "baseline_conditions": str(parent/"conditions.json")})
    (output / "flight.in").write_text(f"! Conditional HWM14 wind sensitivity, {altitude}\n"
                                         + common + "\n\n" + "\n\n".join(cards) + "\n#end application\n")
    with (output / "epochs.csv").open("w", newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(("case",))
        writer.writerows((job["case"],) for job in jobs)
    for file in ("flight.in", "epochs.csv"):
        sources[str(output / file)] = digest(output / file)
    write_json(output / "design.json", {
        "schema": SCHEMA, "altitude_convention": altitude,
        "native_nrl_altitude_datum": "undocumented in the archived release",
        "python": sys.version.split()[0], "numpy": np.__version__, "pyproj": pyproj_version,
        "proj": proj_version_str,
        "source_sha256": sources, "build": str(build), "wall": wall, "ranks": RANKS,
        "jobs": jobs, "verification": "NRL reference exact; forward/reverse on all 100 inputs exact",
    })


def load_design(output):
    design = read_json(output / "design.json")
    if design["schema"] != SCHEMA:
        raise ValueError("Unexpected HWM14 campaign schema")
    validate_hashes(design["source_sha256"])
    return design


def run(output, lanes):
    sys.path.insert(0, str(STUDY))
    from run_goce_interval import run as run_goce
    with (output / "run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        design = load_design(output)
        return run_goce(output, lanes, None, Path(design["build"]), True, wall=design["wall"])


def report(output):
    design = load_design(output)
    result = []
    for job in design["jobs"]:
        name = job["case"]
        folder = output / name / name
        if (folder / "run.status").read_text().strip() != "0":
            raise ValueError(f"AMPS run failed: {name}")
        force = read_json(folder / "PT/plots/force.json")
        metrics = read_json(folder / "metrics.json")
        baseline_force = read_json(Path(job["baseline_force"]))
        if (force["random_seed"]["run_seed"] != job["rank_seeds"][0] or metrics["case"] != name
                or metrics["seed"] != job["rank_seeds"][0] or metrics["samples"] != 1000
                or force["mpi_processes"] != RANKS or force["sample_length_iterations"] != 1000):
            raise ValueError(f"Final MPI receipt mismatch: {name}")
        baseline = observable(baseline_force, read_json(Path(job["baseline_conditions"])))
        wind = observable(force, read_json(folder.parent / "conditions.json"))
        if (not math.isclose(wind["drag_area_m2"], metrics["drag_area_m2"], rel_tol=1e-12)
                or not math.isclose(wind["deceleration_um_s2"], -1e6*metrics["signed_along_accel_m_s2"], rel_tol=1e-12)):
            raise ValueError(f"Final metrics differ from native values: {name}")
        result.append({
            "epoch": job["anchor"], "altitude_convention": design["altitude_convention"],
            "baseline_hits": baseline["hits"], "wind_hits": wind["hits"],
            "baseline_area_m2": baseline["drag_area_m2"], "wind_area_m2": wind["drag_area_m2"],
            "area_change_m2": wind["drag_area_m2"] - baseline["drag_area_m2"],
            "area_change_conditional_sigma_m2": math.hypot(wind["drag_area_sigma_m2"], baseline["drag_area_sigma_m2"]),
            "baseline_deceleration_um_s2": baseline["deceleration_um_s2"],
            "wind_deceleration_um_s2": wind["deceleration_um_s2"],
            "deceleration_change_um_s2": wind["deceleration_um_s2"] - baseline["deceleration_um_s2"],
            "deceleration_change_conditional_sigma_um_s2": math.hypot(
                wind["deceleration_sigma_um_s2"], baseline["deceleration_sigma_um_s2"]),
        })
    with (output / "comparison.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(result[0]))
        writer.writeheader()
        writer.writerows(result)
    write_json(output / "results.json", {
        "schema": SCHEMA, "case_count": len(result), "contrasts": result,
        "uncertainty": "One standard deviation conditional on independent impacts and distinct rank seeds",
    })


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True, dest="command")
    setup = commands.add_parser("prepare")
    setup.add_argument("m3", type=Path)
    setup.add_argument("output", type=Path)
    setup.add_argument("--nrl", required=True, type=Path)
    setup.add_argument("--gfz", required=True, type=Path)
    setup.add_argument("--geoid", required=True, type=Path)
    setup.add_argument("--altitude", required=True, choices=ALTITUDES)
    setup.add_argument("--seed-ledger", required=True, type=Path, action="append")
    setup.add_argument("--first-seed", required=True, type=int)
    launch = commands.add_parser("run")
    launch.add_argument("output", type=Path)
    launch.add_argument("--lanes", type=int, default=2)
    summarize = commands.add_parser("report")
    summarize.add_argument("output", type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    if args.command == "prepare":
        prepare(args.m3.resolve(), output, args.nrl.resolve(), args.gfz.resolve(), args.geoid.resolve(),
                args.altitude, [path.resolve() for path in args.seed_ledger], args.first_seed)
    elif args.command == "run":
        raise SystemExit(run(output, args.lanes))
    else:
        report(output)
