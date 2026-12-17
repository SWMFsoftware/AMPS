"""Build and optionally sample conditional Bastille Day PFSS backgrounds."""

import argparse
from collections import Counter
import csv
from datetime import datetime, timedelta
import hashlib
import json
import math
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
from time import perf_counter

from prepare_coronal_inputs import (
    ASSETS_NAME, acquire, lasco_heights, metric_picks, read_catalog, verify_asset,
    wso_coefficients,
)
from prepare_coronal_imaging import fits_cards, imaging_context
from prepare_event import ARCHIVE, MANIFESTS, digest, utc, verify_manifest


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
HISTORICAL = ROOT / "srcSEP/validation/physics/bastille_moving_shock"
TEMPLATE_SHA = "b773ad5a1804b0ee67f5eec326353a20eeeed66159ad742e196fa478833b1f31"
EPHEMERIS_ROWS_SHA = "0edcf57d8f60b3cf780508c0ddd3921e6025ca6323905e8ee63101c4310e403b"
HORIZONS_URL = ("https://ssd.jpl.nasa.gov/api/horizons.api?format=text&COMMAND=%2710%27"
                "&CENTER=%27500%40399%27&EPHEM_TYPE=OBSERVER&QUANTITIES=%2714%2C20%27"
                "&START_TIME=%272000-07-14%2008%3A00%27&STOP_TIME=%272000-07-14%2011%3A00%27"
                "&STEP_SIZE=%271%20h%27&OBJ_DATA=YES")
# These constants match the AMPS candidate template. The ambient reference
# starts at 09:00; the sphere is an archived diagnostic with a later first
# knot. Keeping these clocks separate avoids extrapolating a shock backward.
START_UTC = "2000-07-14T09:00:00Z"
TRIAL_EPOCH = "2000-07-14T09:55:00Z"
WIND_START_UTC = "2000-07-14T06:00:00Z"
AU_M = 149597870700.
RSUN_M = 695700000.
C_M_S = 299792458.
OMEGA = 2.86533e-6
HARMONIC_MHZ_PER_ROOT_CM3 = .01796
MU0_H_M = 1.25663706212e-6
PROBE_FIELDS = ("ne_m3", "compression", "mach", "u1_m_s", "cf_m_s",
                "p_pa", "rho_kg_m3", "b_t", "cos_bn", "un_m_s", "vn_m_s")
IMAGE_MANIFEST = HERE/"coronal_images_v1.json"


def provider_rows(terms, longitude_deg):
    """Rotate WSO coefficients and convert to the AMPS real orthonormal basis.

    WSO's Eq. 10 is the radial boundary expansion and Eq. 24 uses Schmidt
    semi-normalization with no Condon–Shortley phase. The provider uses
    normalized P_lm with that phase. Thus the basis conversion multiplies
    terms by (-1)^m sqrt(4 pi/(2l+1)), as in the 2013 event preparation.
    The 1e-6 T convention is an input amplitude unit. The candidate's
    Wind |B| normalization cancels this uniform factor exactly.
    """
    rotation = math.radians(longitude_deg)
    rows = []
    monopole = None
    for term in terms:
        l, m, g, h = (term[k] for k in ("degree", "order", "g", "h"))
        if l == 0:
            # A net monopole violates solenoidal magnetic flux. Keep the
            # removed coefficient in the receipt to expose the correction.
            monopole = g
            continue
        phase = math.cos(m*rotation), math.sin(m*rotation)
        scale = (-1)**m*math.sqrt(4*math.pi/(2*l+1))*1e-6
        rows.append((l, m, scale*(g*phase[0]+h*phase[1]),
                     scale*(h*phase[0]-g*phase[1]) if m else 0.))
    return rows, monopole


def read_horizons(path):
    """Validate the authoritative numeric segment and scope of the query.

    The full response carries a creation-time header that changes on replay.
    Record its hash for provenance and verify the pinned ephemeris rows.
    """
    header, opening, tail = path.read_bytes().partition(b"$$SOE")
    body, closing, _ = tail.partition(b"$$EOE")
    if not (opening and closing):
        raise ValueError("missing Horizons numeric data delimiters")
    if (not re.search(rb"Target body name: Sun \(10\)", header)
            or not re.search(rb"Center body name: Earth \(399\)", header)
            or not all(s in header for s in (b"IAU_SUN", b"East-longitude positive",
                                              b"ObsSub-LON ObsSub-LAT", b"delta"))):
        raise ValueError("unrecognized Horizons IAU_SUN geocentric table")
    if hashlib.sha256(body).hexdigest() != EPHEMERIS_ROWS_SHA:
        raise ValueError("Horizons numeric rows differ from the pinned version")
    rows = []
    for line in body.decode("ascii").splitlines():
        if line.strip():
            day, time, lon, lat, distance, _ = line.split()
            stamp = datetime.strptime(day+" "+time, "%Y-%b-%d %H:%M")
            rows.append((stamp, float(lon), float(lat), float(distance)))
    return rows


def horizon_at(rows, stamp):
    # Interpolate deterministic ephemeris geometry within the provided
    # one-hour brackets, never archived plasma or radiance. The observed
    # longitude is light-time aberrated. Undo the solar spin over range/c
    # for an approximate same-epoch longitude. Retain latitude and range
    # from the table, so this rotation is a diagnostic orientation and
    # needs the exact spacecraft geometric transform for event connectivity.
    for left, right in zip(rows, rows[1:]):
        if left[0] <= stamp <= right[0]:
            t = (stamp-left[0])/(right[0]-left[0])
            lon = left[1]+t*((right[1]-left[1]+180) % 360-180)
            lat = (1-t)*left[2]+t*right[2]
            r = AU_M*((1-t)*left[3]+t*right[3])
            lt = r/C_M_S
            return dict(epoch_utc=stamp.isoformat()+"Z", apparent_lon_deg=lon % 360,
                        carrington_deg=(lon-math.degrees(OMEGA*lt)) % 360,
                        latitude_deg=lat, earth_range_m=r, earth_center_light_time_s=lt)
    raise ValueError("epoch outside pinned ephemeris brackets")


def spread(values):
    # Extremes diagnose variability and sample coverage. They are not the
    # instrument error bars or bounds on the coronal plasma.
    return dict(minimum=min(values), median=median(values), maximum=max(values))


def read_window(stream, start, stop, count):
    # The fit and magnetometer rows have native irregular time tags. Refuse
    # duplicate or reordered rows within the declared pre-eruption window.
    previous = None
    for row in csv.reader(stream):
        if len(row) != count+1:
            raise ValueError("unexpected Wind archive row shape")
        t = utc(row[0])
        if start <= t < stop:
            if previous is not None and t <= previous:
                raise ValueError("nonincreasing Wind reference time tags")
            previous = t
            yield tuple(map(float, row[1:]))


def parse_moments(stream, start, stop, fills):
    """Select fit_flag=10 and normalize ion/electron density consistently."""
    velocity, electrons, composition = [], [], []
    in_window = 0
    for values in read_window(stream, start, stop, len(fills)):
        in_window += 1
        flag, vx, _, _, _, np, na = values
        if flag != 10 or any(not math.isfinite(v) or v == f for v, f in zip(values, fills)):
            continue
        if vx >= 0 or np <= 0 or na < 0:
            continue
        # +GSE x points Sunward, so -Vx is the radial bulk-speed proxy.
        # With singly charged protons and doubly charged alpha particles,
        # n_e=n_p+2n_alpha. Convert from cm^-3 to m^-3 before AMPS input.
        velocity.append(-1000*vx)
        electrons.append(1e6*(np+2*na))
        composition.append(na/np)
    if not velocity:
        raise ValueError("no usable Wind ion fits in pre-event window")
    return dict(in_window=in_window, accepted=len(velocity), radial_speed_m_s=spread(velocity),
                electron_density_m3=spread(electrons), alpha_to_proton=spread(composition))


def labels(path, expected):
    parameters = {p["name"]: p for p in json.loads(path.read_text())["parameters"]}
    fills = []
    for name, units, size in expected:
        p = parameters[name]
        if p["units"] != units or p.get("size", [1]) != [size]:
            raise ValueError(f"unrecognized units or shape {name}")
        fills.append(float(p["fill"]))
    return fills


def wind_reference(archive, verified):
    files = ("metadata/WI_H1_SWE.json", "metadata/WI_H0_MFI@1.json",
             "raw/wind-swe-proton-alpha-context.csv", "raw/wind-mfi-3s-context.csv")
    if not all(name in verified for name in files):
        raise ValueError("Wind calibration sources are absent from the trusted archive manifest")
    start, stop = utc(WIND_START_UTC), utc(START_UTC)
    ion_fills = labels(archive/files[0], [
        ("fit_flag", "(10=He_OK,>1=P_OK)", 1),
        *((f"Proton_V{k}_nonlin", "km/s", 1) for k in "XYZ"),
        ("Proton_W_nonlin", "km/s", 1), ("Proton_Np_nonlin", "cm^{-3}", 1),
        ("Alpha_Na_nonlin", "cm^{-3}", 1)])
    b_fill, = labels(archive/files[1], [("B3GSE", "nT (3sec)", 3)])
    with (archive/files[2]).open(newline="") as stream:
        ion = parse_moments(stream, start, stop, ion_fills)
    in_window, b = 0, []
    with (archive/files[3]).open(newline="") as stream:
        for vector in read_window(stream, start, stop, 3):
            in_window += 1
            if all(math.isfinite(x) and x != b_fill for x in vector):
                magnitude = 1e-9*math.sqrt(sum(x*x for x in vector))
                if magnitude > 0:
                    b.append(magnitude)
    if not b:
        raise ValueError("no usable Wind magnetometer vectors in pre-event window")
    return dict(start_utc=WIND_START_UTC, stop_utc=START_UTC, ions=ion,
                magnetometer=dict(in_window=in_window, accepted=len(b), magnitude_t=spread(b)),
                sha256={name: verified[name] for name in files})


def write_deck(out, template, heights, asset, calibration=None):
    # The actual projected LASCO heights are retained. The two early knots
    # and the reception-minus-499 s shifts are the proposal's trial proxy.
    # No fit to GOES, forcing to a fast solution or inferred magnetic line
    # connection occurs here. Only the ambient inputs vary between decks.
    epoch = utc(TRIAL_EPOCH)
    lasco_times = [int((utc(row["reception_utc"])-epoch).total_seconds())-499 for row in heights]
    replacements = {
        "run.reference_epoch": TRIAL_EPOCH,
        "run.end_s": str(103320),
        "history.knot_times_s": ",".join(map(str, [0, 941, *lasco_times, 103320])),
        "history.knot_radii_m": ",".join(map(str, [
            765270000., 967023000., *(RSUN_M*row["apparent_radius_Rsun"] for row in heights), AU_M])),
        "assets.harmonics_file": asset.name,
        "assets.harmonics_sha256": digest(asset),
    }
    if calibration:
        replacements.update(calibration)
    for key, value in replacements.items():
        template, count = re.subn(r"(?m)^(\s*"+re.escape(key)+r"\s*=\s*)[^\n]+",
                                  lambda m: m[1]+str(value), template)
        if count != 1:
            raise ValueError(f"expected exactly one trial deck parameter {key}")
    staged = out/"trial.event.tmp"
    staged.write_text("! C2 conditional spherical background probe, particle mode disabled.\n"+template)
    staged.replace(out/"trial.event")


def image_context(root, download):
    """Verify selected compressed Level 0.5 images and keep their native clocks."""
    manifest = json.loads(IMAGE_MANIFEST.read_text())
    if manifest["schema"] != "bastille-day-coronal-images-v1":
        raise ValueError("unrecognized C2 imaging context manifest")
    files = manifest["files"]
    if download:
        acquire(root, files)
    for name, spec in files.items():
        verify_asset(root/name, spec)
    observations = []
    for name, spec in files.items():
        if not name.endswith(".fts"):
            continue
        index = (root/spec["index"]).read_text()
        rows = [row.split() for row in index.splitlines() if row.startswith(name+" ")]
        if len(rows) != 1:
            raise ValueError("missing unique pinned image index record")
        _, day, stamp, camera, _, nx, ny, *_ = rows[0]
        if camera != spec["detector"] or (nx, ny) != ("1024", "1024"):
            raise ValueError("unexpected native C2 imaging index row")
        # Original NRL values are read ahead of compressed detector pixels.
        # Compare the native FITS clock through seconds with the index. File
        # header values are not inverted for electron density or radiance.
        with (root/name).open("rb") as stream:
            cards = fits_cards(stream)
        if (cards["FILENAME"] != name or cards["DATE-OBS"] != day
                or cards["TIME-OBS"].split(".")[0] != stamp
                or cards["DETECTOR"] != camera or cards["TELESCOP"] != "SOHO"
                or (cards["NAXIS1"], cards["NAXIS2"]) != (nx, ny)):
            raise ValueError("pinned archive image and catalog disagree")
        observations.append(dict(filename=name, detector=camera,
                                 wavelength_angstrom=spec.get("wavelength_angstrom"),
                                 native_reception_utc=day.replace("/", "-")+"T"+cards["TIME-OBS"]+"Z",
                                 native_onboard_compression=cards["COMPRSSN"],
                                 detector_shape=[int(nx), int(ny)], exposure_s=float(cards["EXPTIME"])))
    return dict(manifest_sha256=digest(IMAGE_MANIFEST), source=manifest["source"], files=files,
                native_images=observations, calibrated_geometry="SKIP", density_inversion="SKIP")


def patch_summary(rows):
    """Use accepted fast jumps and retain unsupported quadrature patches."""
    count = Counter(r["state"] for r in rows)
    if not rows:
        raise ValueError("missing native surface patches")
    if len({r["patch_id"] for r in rows}) != len(rows):
        raise ValueError("duplicate native surface patch")
    sampled, upstream, downstream = [], [], []
    regions, solved_regions = Counter(), Counter()
    for row in rows:
        n = row["ne_m3"]
        if n is None:
            if row["state"] == "solved-fast-shock":
                raise ValueError("missing native upstream density for solved jump")
            continue
        if (any(row[key] is None or not math.isfinite(row[key])
                for key in PROBE_FIELDS if key != "compression")
                or min(n, row["cf_m_s"], row["rho_kg_m3"], row["p_pa"]) <= 0
                or not math.isclose(row["mach"], row["u1_m_s"]/row["cf_m_s"], rel_tol=1e-12)
                or not math.isclose(row["u1_m_s"], row["vn_m_s"]-row["un_m_s"],
                                    rel_tol=1e-12, abs_tol=1e-8)):
            raise ValueError("inconsistent fast Mach number or electron density")
        # Independent ideal-MHD fast dispersion relation along the normal.
        # Units are pressure Pa, mass density kg/m^3, field T, speed m/s.
        # In the null-field limit the unsigned direction is immaterial.
        sound2 = (5./3)*row["p_pa"]/row["rho_kg_m3"]
        alfven2 = row["b_t"]**2/(MU0_H_M*row["rho_kg_m3"])
        total = sound2+alfven2
        # This form avoids subtracting nearly equal terms for parallel
        # propagation at equal sound and Alfvén speeds.
        obliquity_sine2 = max(0., 1.-row["cos_bn"]**2)
        discriminant = (sound2-alfven2)**2+4*sound2*alfven2*obliquity_sine2
        cf = math.sqrt(.5*(total+math.sqrt(discriminant)))
        if not math.isclose(row["cf_m_s"], cf, rel_tol=1e-8):
            raise ValueError("native fast speed disagrees with independent MHD dispersion")
        f = HARMONIC_MHZ_PER_ROOT_CM3*math.sqrt(n*1e-6)
        sampled.append(f)
        regions[row["region"]] += 1
        if row["state"] == "solved-fast-shock":
            r = row["compression"]
            if r is None or not math.isfinite(r) or r <= 1 or row["mach"] <= 1:
                raise ValueError("invalid native fast-shock compression or Mach number")
            # For fixed ionic charge fractions, charge neutrality gives
            # electron-density compression equal to mass compression.
            upstream.append(f)
            downstream.append(f*math.sqrt(r))
            solved_regions[row["region"]] += 1
    return dict(patches=len(rows), state_counts=dict(count), solved_fast_patches=len(upstream),
                ambient_regions=dict(regions), solved_fast_regions=dict(solved_regions),
                unavailable_patches=len(rows)-len(sampled),
                maximum_sampled_upstream_harmonic_mhz=max(sampled, default=None),
                maximum_solved_upstream_harmonic_mhz=max(upstream, default=None),
                maximum_solved_downstream_harmonic_mhz=max(downstream, default=None))


def fast_density_scale(row):
    """Return the density multiplier at the fast characteristic, if finite.

    Hold the readback field, temperatures, composition, front speed and flow
    fixed. Scaling mass and electron densities together then scales the
    pressure by the same factor, leaves sound speed constant and changes
    v_A² inversely. This is a local threshold diagnostic in the shock normal
    frame. It does not provide a pressure-consistent new global wind solution.
    """
    sound2 = (5./3)*row["p_pa"]/row["rho_kg_m3"]
    u1 = row["u1_m_s"]
    if u1 <= math.sqrt(sound2):
        return None
    inflow2 = u1*u1
    alfven2 = row["b_t"]**2/(MU0_H_M*row["rho_kg_m3"])
    # Set the larger root of the fast/slow dispersion polynomial equal to
    # u1². The condition u1 > c_s above ensures the crossing is the fast root.
    return alfven2*(inflow2-sound2*row["cos_bn"]**2)/(inflow2*(inflow2-sound2))


def radio_density_requirements(rows, emitter_cm3):
    """Compare trial density with necessary conditions for a published lane."""
    sampled = [row for row in rows if row["ne_m3"] is not None]
    # With fixed charge fractions the electron and mass compression ratios
    # agree. Four is the strong-shock ideal-gas limit for gamma=5/3 and a
    # deliberately generous bound on a regular fast MHD jump in these decks.
    # The downstream possibility uses that limit as a necessary condition.
    # It still needs a solved jump with its actual compression and a source location.
    diagnostics = {}
    for origin, max_compression in (("upstream", 1.), ("downstream", 4.)):
        floor = emitter_cm3/max_compression
        radio_factors, joint_factors = [], []
        for row in sampled:
            radio_factor = floor/(1.e-6*row["ne_m3"])
            radio_factors.append(radio_factor)
            fast_factor = fast_density_scale(row)
            if fast_factor is not None:
                joint_factors.append(max(fast_factor, radio_factor))
        diagnostics[origin] = dict(electron_density_floor_cm3=floor,
                                   maximum_assumed_compression=max_compression,
                                   density_factor_for_lane=spread(radio_factors) if radio_factors else None,
                                   density_factor_for_lane_and_fast_infimum=(
                                       spread(joint_factors) if joint_factors else None),
                                   no_finite_fast_density_factor=len(sampled)-len(joint_factors))
    return dict(emitter_electron_density_cm3=emitter_cm3,
                sampled_patches=len(sampled), unavailable_patches=len(rows)-len(sampled),
                scope="Published harmonic identification conditional on emission mode and location.",
                alternatives=diagnostics)


def prepare(archive, assets, ephemeris, out):
    catalog = read_catalog()["files"]
    for name in ("wso-harmonic.txt", "wso-note.pdf", "height.yht"):
        verify_asset(assets/name, catalog[name])
    verified = verify_manifest(archive/"SHA256SUMS", MANIFESTS["SHA256SUMS"])
    wind = wind_reference(archive, verified)
    earth = horizon_at(read_horizons(ephemeris), utc(TRIAL_EPOCH))
    wso = wso_coefficients(assets/"wso-harmonic.txt")
    coeffs, net_flux_coeff = provider_rows(wso["terms"], earth["carrington_deg"])
    template_path = HISTORICAL/"conditional.event"
    if digest(template_path) != TEMPLATE_SHA:
        raise ValueError("historical front template changed")
    heights = lasco_heights(assets/"height.yht")["rows"]
    template = template_path.read_text()
    control, candidate = out/"quadrupole", out/"wso-wind"
    for folder in (control, candidate):
        folder.mkdir()
    old_asset = control/"analytic_quadrupole.csv"
    old_asset.write_bytes((HISTORICAL/old_asset.name).read_bytes())
    write_deck(control, template, heights, old_asset)
    candidate_asset = candidate/"wso_cr1965.harmonics.csv"
    with candidate_asset.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("degree", "order", "cosine_T", "sine_T"))
        writer.writerows(coeffs)
    r, b = earth["earth_range_m"], math.radians(earth["latitude_deg"])
    params = {
        "ambient.reference_radius_m": r,
        "ambient.magnetic_calibration_position_hci_m": f"{r*math.cos(b)},0,{r*math.sin(b)}",
        "ambient.magnetic_calibration_magnitude_t": wind["magnetometer"]["magnitude_t"]["median"],
        "ambient.wind_speed_at_reference_m_s": wind["ions"]["radial_speed_m_s"]["median"],
        "ambient.electron_density_at_reference_m3": wind["ions"]["electron_density_m3"]["median"],
        "plasma.alpha_to_proton_number_ratio": wind["ions"]["alpha_to_proton"]["median"],
    }
    write_deck(candidate, template, heights, candidate_asset, params)
    blocking = [
        "The coronal density profile is an open-tube wind extrapolation. An independent density reconstruction and uncertainty are unavailable.",
        "The early 3D shock geometry, calibrated differences and a patch-resolved density reconstruction are unavailable.",
        "The event-time WSO coverage and independent MDI magnetic boundary cross-check are unavailable. The synoptic map uses data acquired across the rotation.",
        "The IZMIRAN 130 MHz identification is a publication reference. Calibrated frequency coverage, uncertainty and source localization are unavailable.",
        "The exact Wind/observer HCI geometry and independent Earth-connected patch admission are unavailable.",
        "Species temperatures retain the prescribed trial values. Their coronal pressure and wind lineage require independent constraints.",
    ]
    return dict(schema="bastille-day-c2-background-v1", status="SKIP",
                scope="Conditional trial sphere screening with particle transport disabled",
                background_epoch_utc=START_UTC, trial_sphere_epoch_utc=TRIAL_EPOCH,
                inputs_sha256={"horizons": digest(ephemeris), "wso": catalog["wso-harmonic.txt"]["sha256"],
                               "wso_basis_notes": catalog["wso-note.pdf"]["sha256"],
                               "lasco": catalog["height.yht"]["sha256"], "template": TEMPLATE_SHA},
                horizons=dict(url=HORIZONS_URL, numeric_sha256=EPHEMERIS_ROWS_SHA, **earth),
                reference_norm=wind, candidate_replacements=params,
                removed_wso_monopole_native=net_flux_coeff,
                files_sha256={str(f.relative_to(out)): digest(f) for root in (control, candidate)
                              for f in root.iterdir()},
                radio=metric_picks(), blocking_inputs=blocking, earth_connection="SKIP")


def screen(executable, out):
    """Read the native provider's surface samples and summarize frequency support."""
    # A 130 MHz lane reported near 10:19 refers to the earlier picked
    # reception. Reames's alternative solar epoch and the late published
    # timing pick probe sensitivity. Neither is assigned a new observation.
    phases = (("reames_early_trial", "2000-07-14T10:08:54Z"),
              ("published_lane_trial", "2000-07-14T10:10:41Z"),
              ("late_time_trial_only", "2000-07-14T10:19:41Z"))
    reports = {}
    harmonic_cm3 = metric_picks()["emitter_electrons_cm3_by_harmonic"]["2"]
    for model in ("quadrupole", "wso-wind"):
        path = out/model
        commands = []
        runs = {}
        for name, epoch in phases:
            time = (utc(epoch)-utc(TRIAL_EPOCH)).total_seconds()
            csv_path = path/(name+".csv")
            argv = [str(executable), str(path), str(time)]
            commands.append(argv)
            log_path = path/(name+".log")
            start = perf_counter()
            with csv_path.open("w") as stream, log_path.open("w") as log:
                subprocess.run(argv, check=True, stdout=stream, stderr=log)
            duration = perf_counter()-start
            with csv_path.open(newline="") as stream:
                rows = list(csv.DictReader(stream))
            for row in rows:
                for key in PROBE_FIELDS:
                    row[key] = float(row[key]) if row[key] else None
            runs[name] = dict(solar_utc=epoch, process_wall_s=duration,
                              sha256=digest(csv_path), stderr_sha256=digest(log_path),
                              **patch_summary(rows))
            if name == "published_lane_trial":
                runs[name]["conditional_published_harmonic_density"] = radio_density_requirements(
                    rows, harmonic_cm3)
        reports[model] = dict(commands=commands, trials=runs)
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--assets", type=Path, help="pinned C1 coronal assets directory")
    parser.add_argument("--ephemeris", type=Path, required=True, help="pinned JPL text ephemeris")
    parser.add_argument("--images", type=Path, help="optional directory of reviewed NRL Level 0.5 images")
    parser.add_argument("--fetch-images", action="store_true", help="retrieve the bounded pinned imaging context")
    parser.add_argument("--calibrated-images", type=Path,
                        help="optional directory of pinned Level 1 and adjacent-day polarizer inputs")
    parser.add_argument("--fetch-calibrated-images", action="store_true",
                        help="retrieve the bounded calibrated imaging packet")
    parser.add_argument("--probe", type=Path, help="compiled coronal_candidate_probe executable")
    parser.add_argument("--require-ready", action="store_true", help="return 2 for unresolved event admission")
    parser.add_argument("output", type=Path, help="fresh directory for generated candidates and receipt")
    args = parser.parse_args()
    if args.fetch_images and args.images is None:
        parser.error("--fetch-images requires --images")
    if args.fetch_calibrated_images and args.calibrated_images is None:
        parser.error("--fetch-calibrated-images requires --calibrated-images")
    args.output.mkdir(parents=True, exist_ok=False)
    result = prepare(args.archive, args.assets or args.archive/ASSETS_NAME, args.ephemeris, args.output)
    if args.images:
        result["imaging_context"] = image_context(args.images, args.fetch_images)
    if args.calibrated_images:
        result["calibrated_imaging_context"] = imaging_context(
            args.calibrated_images, args.fetch_calibrated_images)
        result["calibrated_imaging_context"]["reader_sha256"] = digest(
            HERE/"prepare_coronal_imaging.py")
    if args.probe:
        result["probe_sha256"] = digest(args.probe)
        result["screen"] = screen(args.probe.resolve(), args.output.resolve())
    result["preparation_sha256"] = digest(Path(__file__))
    pending = args.output/"background-receipt.json.tmp"
    pending.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    pending.replace(args.output/"background-receipt.json")
    print(f"Conditional C2 inputs written to {args.output}. Physical admission {result['status']}.")
    return 2 if args.require_ready else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, KeyError, OSError, EOFError, subprocess.CalledProcessError) as exc:
        print(f"C2 background preparation error: {exc}", file=sys.stderr)
        sys.exit(1)
