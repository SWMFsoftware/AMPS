"""Evolve independent radial piston columns and integrate the inner SSE cap."""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

from numpy.polynomial.legendre import leggauss

import run_piston_prehistory as radial

EVENT = radial.ROOT / "srcSEP/test/event_2000_07_14"
sys.path.insert(0, str(EVENT))
from screen_front_projection import leading_factor

# The archived C35/45 geometry fixes the trial contact shape. Restrict the
# sampled volume to its inner 35 degrees so the radial solver is not forced
# all the way to the SSE tangent. The omitted angular region stays unknown.
HALF_WIDTH_DEG = 45.0
CONE_DEG = 35.0
MU0 = math.cos(math.radians(CONE_DEG))
MU_VACUUM_H_M = 1.25663706212e-6
MOMENTS = (
    "mass_kg", "radial_momentum_kg_m_s", "thermal_j", "kinetic_j", "magnetic_j",
)
LEDGER_COLUMNS = (
    "mass_kg_per_wb", "radial_momentum_kg_m_s_per_wb", "thermal_j_per_wb",
    "kinetic_j_per_wb", "magnetic_j_per_wb",
)
CASES = ("BDAY-PISTONCAP01", "BDAY-PISTONCAP02")
CHECK = radial.require


def ray_geometry(mu):
    """Apex radius factor and positive radial projection of the contact normal."""
    # Heliocentric rays of fixed mu intersect the outer root of a sphere
    # whose centre and radius are c*R and a*R. This uses the same spherical
    # intersection as the optical fit. Projection of its unit normal on
    # that ray is (r - c*R*mu)/(a*R), distinct from the aperture angle.
    if not math.cos(math.radians(HALF_WIDTH_DEG)) < mu <= 1:
        raise ValueError("requested ray has no regular interior SSE contact")
    sine = math.sin(math.radians(HALF_WIDTH_DEG))
    centre = 1 / (1 + sine)
    radius = centre * sine
    if mu == 1:
        return 1.0, 1.0
    q = leading_factor(centre, radius, math.acos(mu))
    return q, (q - centre * mu) / radius


def rings(order):
    # dOmega = 2*pi*dmu on the full azimuth ring. One radial solve gives
    # the state per steradian. These quadrature weights have units sr.
    if order < 2:
        raise ValueError("cap quadrature requires at least two rings")
    abscissae, weights = leggauss(order)
    return [(float(MU0 + (1 + x) * (1 - MU0) / 2),
             float(math.pi * (1 - MU0) * w))
            for x, w in zip(abscissae, weights)]


def integral(samples, weights):
    """Integrate volume and extensive moments given values per steradian."""
    if not samples or len(samples) != len(weights):
        raise ValueError("cap inventory is missing one or more rings")
    # For axisymmetric radial flow, transverse HCI momentum cancels over
    # azimuth. The retained vector is the axial projection times the axis.
    totals = {key: math.fsum(weight * sample[key] for sample, (_, weight)
                             in zip(samples, weights)) for key in ("volume_m3", *MOMENTS)}
    totals["axial_momentum_kg_m_s"] = math.fsum(
        weight * mu * sample["radial_momentum_kg_m_s"]
        for sample, (mu, weight) in zip(samples, weights)
    )
    return totals


def shell_volume(inner, outer):
    # Exact integral of r² dr, per steradian [m³/sr], factored to
    # retain shell thickness at large heliocentric radius.
    if not 0 < inner <= outer < math.inf:
        raise ValueError("invalid radial shell bounds")
    return (outer - inner) * (outer * (outer + inner) + inner * inner) / 3


def verify_geometry():
    # Separate exact geometry at lambda=45°, theta=30°. The orthogonal
    # projection of the sphere centre is sqrt(3)/2 times the centre
    # radius and the radial half chord is one half that centre radius.
    q, cosine = ray_geometry(math.sqrt(3) / 2)
    expected_q = (math.sqrt(3) + 1) / (2 + math.sqrt(2))
    CHECK(math.isclose(q, expected_q, rel_tol=2e-15)
          and math.isclose(cosine, 1 / math.sqrt(2), rel_tol=2e-15),
          "off-axis SSE radius or contact normal disagrees with exact geometry")
    try:
        ray_geometry(math.cos(math.radians(50)))
    except ValueError:
        pass
    else:
        CHECK(False, "accepted a ray outside finite SSE support")

    # Integrate a manufactured uniform radial shell over a cone. Use
    # the analytic volume and exact average mu = (1+mu_min)/2. A polar
    # angle measured in radians is not the solid-angle weight.
    omega = 2 * math.pi * (1 - MU0)
    volume = (5**3 - 3**3) / 3
    samples = dict(zip(("volume_m3", *MOMENTS), (volume, 2*volume, 6*volume,
                                                 11*volume, 9*volume, 4*volume)))
    weight = rings(3)
    result = integral([samples]*3, weight)
    for key, value in samples.items():
        CHECK(math.isclose(result[key], omega*value, rel_tol=2e-15),
              "wrong uniform shell solid-angle moment")
    CHECK(math.isclose(result["axial_momentum_kg_m_s"], 6*volume*omega*(1+MU0)/2,
                       rel_tol=2e-15), "projected momentum over a full ring is incorrect")
    return {"exact_geometry_radius_factor": expected_q, "radial_normal_cosine": cosine,
            "solid_angle_sr": omega, "uniform_shell": result}


def ambient_state(extension):
    a = extension["ambient"]
    alpha = a["alpha_to_proton_number_ratio"]
    ne = a["electron_density_ref_m3"]
    np = ne / (1 + 2*alpha)
    rho = np * (radial.MP_KG + alpha*radial.M_ALPHA_KG)
    pressure = radial.KB_J_K * (ne*a["electron_temperature_k"] + np*(
        a["proton_temperature_k"] + alpha*a["alpha_temperature_k"]))
    return (a["reference_radius_m"], rho, pressure, a["radial_field_ref_t"],
            a["outward_speed_m_s"], a["gamma"])


def timeline_samples(timeline, flux_per_sr):
    result = {}
    with timeline.open(newline="") as stream:
        for row in csv.DictReader(stream):
            key = row["arm"], float(row["epoch_s"])
            CHECK(key not in result, "duplicate piston epoch")
            inner, outer = float(row["contact_m"]), float(row["common_cut_m"])
            sample = {name: float(row[entry])*flux_per_sr
                      for name, entry in zip(MOMENTS, LEDGER_COLUMNS)}
            CHECK(all(map(math.isfinite, sample.values())), "nonfinite sheath inventory")
            result[key] = {"volume_m3": shell_volume(inner, outer), **sample,
                           "contact_m": inner, "common_cut_m": outer,
                           "detected_regions": int(row["zone_count"])}
    return result


def audit_retained_profiles(profiles, timeline, gamma):
    # Integrate the constant cell primitives independently of the native
    # shell-moment reduction. Use rho and p directly, whereas the native
    # reduction uses cell mass and specific internal energy. The profile
    # carries cell-centred v, so this is distinct from the global
    # staggered work ledger. Compare only times actually serialized.
    from itertools import groupby
    maximum = 0.0
    count = 0
    with profiles.open(newline="") as stream:
        for key, rows in groupby(csv.DictReader(stream),
                                 lambda r: (r["arm"], float(r["epoch_s"]))):
            expected = timeline[key]
            left = expected["contact_m"]
            cut = expected["common_cut_m"]
            moments = {key: [] for key in MOMENTS}
            volume = []
            for row in rows:
                lo, hi = float(row["left_m"]), float(row["right_m"])
                CHECK(lo == left and hi > lo, "profile cells are not contiguous")
                left = hi
                if lo >= cut:
                    continue
                measure = shell_volume(lo, min(hi, cut))
                volume.append(measure)
                mass = float(row["rho_kg_m3"])*measure
                u = float(row["u_m_s"])
                field = float(row["radial_b_t"])
                terms = (mass, mass*u, float(row["pressure_pa"])*measure/(gamma-1),
                         0.5*mass*u*u, field*field*measure/(2*MU_VACUUM_H_M))
                for name, value in zip(MOMENTS, terms):
                    moments[name].append(value)
            CHECK(left >= cut, "profile does not reach the comparison cut")
            moments["volume_m3"] = volume
            for name, values in moments.items():
                actual = math.fsum(values)
                target = expected[name]
                residual = abs(target-actual)/max(abs(target), abs(actual), 1.0)
                maximum = max(maximum, residual)
            count += 1
    CHECK(count == 8 and maximum <= 1e-11, "cell-derived sheath inventory does not close")
    return maximum


def calculation(out, verify, resolutions, orders, sanitize):
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    root = radial.ROOT
    receipt = {
        "schema": "bastille-piston-cap-columns-v1",
        "status": "ERROR",
        "event_admission": "SKIP",
        "scope": "independent radial hydrodynamic columns inside an axisymmetric SSE contact",
        "limits": {"half_width_deg": HALF_WIDTH_DEG, "integration_half_width_deg": CONE_DEG,
                   "ring_orders": orders, "radial_cells": resolutions, "sanitize": sanitize,
                   "profile_moment_relative_tolerance": 1e-11},
        "sha256": {}, "runs": [], "cases": [], "cut_summaries": [],
    }

    def pin_input(path):
        receipt["sha256"][str(path.relative_to(root))] = radial.sha(path)

    def execute(argv, name, env=None):
        argv = list(map(str, argv))
        begin = time.monotonic()
        with (out/name).open("w") as log:
            proc = subprocess.run(argv, cwd=root, stdout=log, stderr=subprocess.STDOUT,
                                  env=env, timeout=180, check=False)
        receipt["runs"].append({"argv": argv, "wall_s": time.monotonic()-begin,
                                "log": str(name), "returncode": proc.returncode})
        proc.check_returncode()

    try:
        receipt["source_revision"] = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
        for path in (Path(__file__).resolve(), Path(radial.__file__).resolve(), radial.DESIGN,
                     radial.EXTENSION, EVENT/"screen_front_projection.py"):
            pin_input(path)
        design, extension = radial.load_design(verify)
        archive = design["archived_optical_prefix"]
        if not verify:
            for name in (archive["path"], *extension["source_paths"].values()):
                pin_input(root/name)
            fit = json.loads((root/archive["path"]).read_text())
            match, = (r for r in fit["fits"] if r["case"] == archive["case"])
            # The separately pinned extension stores 15 significant
            # figures of each HCI direction component from the fit.
            CHECK(match["width_deg"] == HALF_WIDTH_DEG and all(
                abs(a-b) <= 2e-15 for a, b in
                zip(match["direction_hci"], extension["direction_hci"])),
                  "selected contact aperture or HCI axis disagrees with the pinned fit")
        receipt["axis_hci"] = extension["direction_hci"]
        receipt["geometry_verification"] = verify_geometry()
        print(f"[{CASES[0]}] PASS exact_sse_intersection_and_cone_moments", flush=True)

        flags = [os.environ.get("CXX", "c++"), "-std=c++17", "-O2", "-Wall", "-Wextra",
                 "-Wpedantic", "-Werror", *("-I"+str(p) for p in radial.INCLUDES)]
        env = dict(os.environ)
        if sanitize:
            flags.extend(("-fsanitize=address,undefined", "-fno-omit-frame-pointer",
                          "-fno-pie", "-no-pie"))
            env.update(ASAN_OPTIONS="detect_leaks=0", UBSAN_OPTIONS="halt_on_error=1")
        execute([flags[0], "--version"], "compiler.log")
        for index, source in enumerate(radial.SOURCES):
            dependencies = out/f"source-{index}.d"
            execute([*flags, "-MM", "-MF", dependencies, source], f"source-{index}.log")
            for path in dependencies.read_text().replace("\\\n", " ").split(":", 1)[1].split():
                pin_input((root/path).resolve())
        executable = out/"piston-prehistory"
        execute([*flags, *radial.SOURCES, "-o", executable], "build.log")
        receipt["executable_sha256"] = radial.sha(executable)

        ambient = ambient_state(extension)
        n = extension["numerics"]
        numerical = design["numerics"]
        flux_per_sr = ambient[3]*ambient[0]**2
        weights_by_order = {order: rings(order) for order in orders}
        cosines = sorted({1.0, *(mu for weights in weights_by_order.values() for mu, _ in weights)})
        join, end = extension["time_s"][0], extension["time_s"][-1]
        output = out/"cap-inventory.csv"
        partial_output = out/".cap-inventory.csv.tmp"
        fields = ("contact_model", "radial_cells", "ring_order", "arm", "epoch_s",
                  "detected_solid_angle_fraction", "multiple_region_solid_angle_fraction",
                  "volume_m3", *MOMENTS, "axial_momentum_kg_m_s",
                  *("uniform_apex_" + key for key in ("volume_m3", *MOMENTS, "axial_momentum_kg_m_s")))
        with partial_output.open("x", newline="") as stream:
            table = csv.DictWriter(stream, fieldnames=fields)
            table.writeheader()
            for label, path in extension["hypotheses"].items():
                for cells in resolutions:
                    histories = {}
                    for index, mu in enumerate(cosines):
                        q, contact_cos = ray_geometry(mu)
                        # Same timestamps and scalar kinematic prescription per
                        # ray. Scaled Hermite knots leave the earliest derivative
                        # at the radial ambient speed, as required by the initial
                        # undisturbed column. Interior rates come from the
                        # locally scaled contact secants and must stay positive.
                        scaled_archive = dict(archive, apex_rsun=[q*r for r in archive["apex_rsun"]])
                        knots = radial.contact_knots(scaled_archive, extension, [q*r for r in path])
                        case = out/f"{label}-n{cells}-ring{index}"
                        case.mkdir()
                        settings, history, profile = (case/name for name in
                                                      ("inputs.txt", "timeline.csv", "profiles.csv"))
                        rows = ((cells, n["cadence_s"], n["outer_radius_rsun"]*extension["solar_radius_m"],
                                 n["solid_angle_sr"], n["cfl"]), ambient, *knots)
                        settings.write_text("".join(" ".join(format(x, ".17g") for x in row) + "\n"
                                                    for row in rows))
                        execute([executable, settings, history, profile],
                                case.relative_to(out)/"run.log", env)
                        audit = radial.analyze(history, profile, knots, cells, ambient[1],
                                               ambient[3], numerical)
                        samples = timeline_samples(history, flux_per_sr)
                        histories[mu] = samples
                        receipt["cases"].append(
                            {"directory": case.name, "contact_model": label, "cells": cells,
                             "ray_cosine": mu, "contact_radius_factor": q, "contact_normal_cosine": contact_cos,
                             "maximum_energy_relative_residual": audit["maximum_energy_relative_residual"],
                             "maximum_profile_inventory_relative_residual": audit_retained_profiles(
                                 profile, samples, ambient[-1]),
                             "sha256": {f.name: radial.sha(f) for f in (settings, history, profile)}})
                    apex = histories[1.0]
                    CHECK(all(h.keys() == apex.keys() for h in histories.values()),
                          "ray histories do not share the same cuts")
                    for order, weights in weights_by_order.items():
                        omega = math.fsum(w for _, w in weights)
                        for (arm, epoch), axis in apex.items():
                            samples = [histories[mu][arm, epoch] for mu, _ in weights]
                            total = integral(samples, weights)
                            # Control that extends the apex's per steradian
                            # state uniformly into the cone, using the same
                            # angular measure as the independent columns.
                            reference = integral([axis]*len(weights), weights)
                            record = {
                                "contact_model": label, "radial_cells": cells, "ring_order": order,
                                "arm": arm, "epoch_s": epoch,
                                "detected_solid_angle_fraction": math.fsum(
                                    w for s, (_, w) in zip(samples, weights) if s["detected_regions"]) / omega,
                                "multiple_region_solid_angle_fraction": math.fsum(
                                    w for s, (_, w) in zip(samples, weights) if s["detected_regions"] > 1) / omega,
                                **total,
                                **{"uniform_apex_"+k: v for k, v in reference.items()},
                            }
                            table.writerow(record)
                            if epoch in (join, end):
                                receipt["cut_summaries"].append(record)
        if verify:
            # Run the historical axis driver with its existing nominal
            # fixture. Independently exercise the axis selection in this
            # runner and require both time and profile bytes to match.
            reference = out/"legacy-axis"
            execute([sys.executable, "-B", radial.__file__, reference, "--verify", "--cells",
                     *resolutions], "legacy-axis.log", env)
            for row in receipt["cases"]:
                if row["ray_cosine"] == 1:
                    path = reference/f"{row['contact_model']}-n{row['cells']}"
                    for name in ("inputs.txt", "timeline.csv", "profiles.csv"):
                        CHECK(row["sha256"][name] == radial.sha(path/name),
                              "SSE apex no longer reproduces the historical radial calculation")
            receipt["independent_apex_replay"] = True

        for name, digest in receipt["sha256"].items():
            radial.pin(root/name, digest)
        # Publish the complete cap table only after all rings, volumes
        # and inputs cross-check. A failed emerging history stays under
        # the temporary name for diagnosis.
        partial_output.replace(output)
        receipt["case_artifacts_sha256"] = {output.name: radial.sha(output)}
        receipt["status"] = "PASS"
        print(f"[{CASES[1]}] PASS paired_columns={len(receipt['cases'])} event=SKIP")
        return 0
    except radial.VerificationFailure as exc:
        receipt.update(status="FAIL", reason=str(exc))
        print(f"[{CASES[1]}] FAIL {exc}", file=sys.stderr)
        return 1
    finally:
        receipt["wall_s"] = time.monotonic()-start
        temporary = out/".receipt.json.tmp"
        temporary.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
        temporary.replace(out/"receipt.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--verify", action="store_true", help="bounded offline fixture and legacy axis replay")
    parser.add_argument("--cells", type=int, nargs="+", choices=(320, 640, 1280, 2560))
    parser.add_argument("--orders", type=int, nargs="+", choices=(3, 5, 7))
    parser.add_argument("--sanitize", action="store_true")
    args = parser.parse_args()
    # The apex columns pass at 320 cells. Some off-axis histories exceed
    # the inherited work-ledger tolerance at that resolution.
    resolutions = args.cells or ([640] if args.verify else [640, 1280])
    orders = args.orders or ([3] if args.verify else [3, 5])
    if len(set(orders)) != len(orders) or len(set(resolutions)) != len(resolutions):
        parser.error("use each radial resolution and angular order at most once")
    return calculation(args.output, args.verify, resolutions, orders, args.sanitize)


if __name__ == "__main__":
    raise SystemExit(main())
