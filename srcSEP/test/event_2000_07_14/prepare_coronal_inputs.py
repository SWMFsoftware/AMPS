"""Prepare the Bastille Day C1 observation receipt and optionally fetch pinned assets."""

import argparse
from datetime import datetime
import json
import math
import os
from pathlib import Path
import re
import tempfile
from urllib.error import URLError
from urllib.request import urlopen

from prepare_event import ARCHIVE, MANIFESTS, END_UTC, digest, radiation_windows, utc, verify_manifest

ASSETS_NAME = "coronal-onset-v1"
SOURCE = Path(__file__).with_name("coronal_assets_v1.json")
CLOCK = "2000-07-14T09:00:00Z"
BASELINE = "2000-07-13T00:00:00Z"
PARTICLE_MANIFESTS = {
    "particle-spectra-supplement-v1/SHA256SUMS":
        "f0dd9a21b29096d174809ce18801d8c231716684f97451ce8428cb72be713fab",
    "particle-spectra-wind-sampex-goes10-v1/SHA256SUMS":
        "0f4c8f3ae6ea4ffb886c9e7403822e5b202945ec303fb6f966dcc7acdc4e96cb",
}


def read_catalog():
    # The repo-owned manifest freezes the asset identity. A fresh download
    # with altered bytes needs review and its own version.
    manifest = json.loads(SOURCE.read_text())
    if manifest["schema"] != "bastille-day-coronal-assets-v1":
        raise ValueError("wrong C1 asset schema")
    for name, entry in manifest["files"].items():
        if Path(name).name != name or name in {"", ".", ".."}:
            raise ValueError(f"asset must be a plain filename: {name}")
        if (not 0 < entry["bytes"] <= 3_000_000
                or not re.fullmatch(r"[a-f0-9]{64}", entry["sha256"])
                or not entry["url"].startswith(("https://", "http://"))):
            raise ValueError(f"invalid size, hash or URL: {name}")
    return manifest


def verify_asset(path, spec):
    if path.is_symlink():
        raise ValueError(f"asset must be a regular file: {path}")
    if path.stat().st_size != spec["bytes"] or digest(path) != spec["sha256"]:
        raise ValueError(f"coronal input bytes do not match the pinned version: {path}")


def acquire(root, catalog):
    """Acquire only versioned, bounded assets, publishing each after verification."""
    root.mkdir(parents=True, exist_ok=True)
    for name, spec in catalog.items():
        path = root / name
        if path.exists() or path.is_symlink():
            verify_asset(path, spec)
            continue
        # TemporaryDirectory cleans up malformed, short or interrupted replies.
        # Hard-limit the response independently of the server's Content-Length.
        with tempfile.TemporaryDirectory(dir=root) as temp:
            copy = Path(temp) / name
            with urlopen(spec["url"], timeout=20) as stream:
                copy.write_bytes(stream.read(spec["bytes"] + 1))
            verify_asset(copy, spec)
            # Hard link publishes the verified bytes atomically without
            # clobbering a previous download if another fetch wins the race.
            try:
                os.link(copy, path)
            except FileExistsError:
                verify_asset(path, spec)


def reception(day, time):
    """Parse the CDAW reception clock without applying a light-time shift."""
    return datetime.strptime(day + " " + time, "%Y/%m/%d %H:%M:%S").isoformat() + "Z"


def lasco_heights(path):
    """Read only YHT leading-edge observations after the version-3 header."""
    lines = path.read_text().splitlines()
    if "#VERSION=3" not in lines or "#FEAT_CODE: 1=LE" not in lines:
        raise ValueError("unsupported LASCO height table")
    header = "# HEIGHT   DATE     TIME   ANGLE  TEL  FC    COL     ROW"
    start = lines.index(header)
    rows = []
    for line in lines[start + 1:]:
        if not line.strip():
            continue
        radius, day, time, angle, telescope, feature, col, row = line.split()
        epoch = reception(day, time)
        geometry = list(map(float, (radius, angle, col, row)))
        if (not all(math.isfinite(x) for x in geometry)
                or not 0 <= geometry[1] < 360 or geometry[0] <= 1
                or telescope not in {"C2", "C3"} or feature != "1"
                or (rows and epoch <= rows[-1]["reception_utc"])):
            raise ValueError(f"invalid LASCO leading-edge row: {line}")
        rows.append(dict(reception_utc=epoch, apparent_radius_Rsun=geometry[0],
                         position_angle_deg=geometry[1], telescope=telescope,
                         image_column=geometry[2], image_row=geometry[3]))
    if not rows:
        raise ValueError("no LASCO leading edges")
    # Upstream chronology uses observations here. The extrapolated catalog
    # onset, width marks and derived speed stay out of the measurement rows.
    return {"frame": "SOHO plane of sky", "feature": "projected running-difference leading edge",
            "fit_usage": "projection constraints after independent geometry and error estimates",
            "rows": rows,
            "excluded_extrapolations_utc": {
                key: reception(*next(l.split()[1:] for l in lines if l.startswith(key + ":")))
                for key in ("#ONSET1", "#ONSET2")}}


def wso_coefficients(path):
    """Decode native WSO Schmidt coefficients, without calibration or HCI rotation."""
    lines = [l for l in path.read_text().splitlines() if l.strip()]
    if len(lines) != 20 or "CT1965:360" not in lines[1] or "h's" not in lines[11]:
        raise ValueError("expected both radial-model CR1965 degree-9 blocks")
    blocks = []
    for first in (0, 10):
        block = []
        for degree, line in enumerate(lines[first:first + 10]):
            fields = line.split("g's")[0].split("h's")[0].split()
            if fields[0] != str(degree) or len(fields) != degree + 2:
                raise ValueError(f"malformed WSO degree {degree} row")
            values = list(map(float, fields[1:]))
            if not all(map(math.isfinite, values)):
                raise ValueError("non-finite WSO coefficient")
            block.append(values)
        blocks.append(block)
    # Carry the native monopole for audit. C2 must remove it explicitly
    # before preparing a solenoidal field, and document the calibration.
    return {"carrington_rotation": 1965, "basis": "Schmidt semi-normalized, no Condon–Shortley phase",
            "coefficient_units": "as tabulated; amplitude calibration unresolved",
            "frame": "native Carrington",
            "terms": [dict(degree=l, order=m, g=g, h=blocks[1][l][m])
                      for l, row in enumerate(blocks[0]) for m, g in enumerate(row)]}


def wind_dh(path):
    """Read the single event from the catalog. Preserve the instrument clock."""
    matches = re.findall(r"^2000/07/14 10:30 [^\n]+", path.read_text(errors="replace"), re.M)
    if len(matches) != 1:
        raise ValueError("missing or ambiguous Wind/WAVES event row")
    row = re.sub(r"<[^>]*>", "", matches[0]).split()
    start, stop = reception(row[0], row[1] + ":00"), reception("2000/" + row[2], row[3] + ":00")
    high_khz, low_khz = map(int, row[4:6])
    if not (start < stop and high_khz > low_khz > 0):
        raise ValueError("invalid DH catalog range")
    return dict(start_reception_utc=start, stop_reception_utc=stop,
                start_kHz=high_khz, stop_kHz=low_khz,
                role="DH catalog endpoints; lane fit and harmonic unresolved")


def eit_header(path):
    """Read the small set of header cards used to locate the 171 Å context image."""
    cards = {}
    with path.open("rb") as stream:
        # Read fixed FITS cards up to END, ahead of the binary image. Reject
        # a short or unbounded header without decoding any detector pixels.
        for _ in range(288):
            raw = stream.read(80)
            if len(raw) != 80:
                raise ValueError("truncated EIT FITS header")
            card = raw.decode("ascii")
            name = card[:8].strip()
            if name == "END":
                break
            if card[8:10] == "= ":
                # Keep slashes inside quoted values, e.g. the archived BUNIT.
                value = card[10:].lstrip()
                cards[name] = (value.split("'", 2)[1].strip() if value.startswith("'")
                               else value.split("/", 1)[0].strip())
        else:
            raise ValueError("missing END in the pinned EIT FITS header")
    if cards["INSTRUME"] != "EIT" or cards["WAVELNTH"] != "171":
        raise ValueError("unexpected pre-event SOHO image")
    utc(cards["DATE_OBS"])
    # Detector coordinates and scale are in the header's native convention.
    # This receipt uses DATE_OBS and reports no calibrated EUV radiance.
    return {"native_utc": cards["DATE_OBS"], "wavelength_A": int(cards["WAVELNTH"]),
            "native_intensity_unit": cards["BUNIT"],
            "detector_shape": [int(cards["NAXIS1"]), int(cards["NAXIS2"])],
            "reference_pixel": [float(cards["CRPIX1"]), float(cards["CRPIX2"])],
            "arcsec_per_pixel": [float(cards["CDELT1"]), float(cards["CDELT2"])],
            "exposure_command_and_shutter_s": float(cards["EXPTIME"]),
            "role": "pre-event context, not a calibrated eruption time series"}


def metric_picks():
    """Record published picks and conditional densities, with no lane fitting."""
    # f_pe [MHz] = 0.00898 sqrt(n_e [cm^-3]). The 130 MHz assignment
    # concerns the catalog's earlier event. Other picks lack that pairing.
    observed_mhz = 130.0
    return {
        "legacy_light_time_s_for_CDAW_reception": 499,
        "Reames_solar_utc": "2000-07-14T10:08:54Z",
        "CDAW_edited_reception_utc": "2000-07-14T10:19:00Z",
        "old_compilation_reception_utc": "2000-07-14T10:28:00Z",
        "IZMIRAN_lane_near_CDAW_edited_MHz": observed_mhz,
        "emitter_electrons_cm3_by_harmonic": {
            str(h): (observed_mhz/(h*0.00898))**2 for h in (1, 2)},
        "role": "publication context; patch position, mode and frequency error unresolved",
    }


def prepare(archive, assets, manifest):
    """Join C1 inputs read-only and preserve explicit gaps in physical admission."""
    receipts = {}
    for name, spec in manifest["files"].items():
        path = assets / name
        if path.is_file() or path.is_symlink():
            verify_asset(path, spec)
            receipts[name] = {**spec, "status": "PASS"}
        else:
            receipts[name] = {**spec, "status": "SKIP"}
    archives = {**MANIFESTS, **PARTICLE_MANIFESTS}
    checked, members = {}, {}
    for name, sha in archives.items():
        try:
            members[name] = verify_manifest(archive / name, sha)
        except FileNotFoundError as exc:
            checked[name] = dict(status="SKIP", sha256=sha,
                                 reason=f"missing archive input {exc.filename}")
        else:
            checked[name] = dict(status="PASS", sha256=sha, file_count=len(members[name]))
    main_archive = "SHA256SUMS" in members
    coverage = (json.loads((archive / "derived/archive_coverage.json").read_text())
                if main_archive else {})
    radiation_manifest = "radiation-pilot-v1/SHA256SUMS"
    radiation_masks = (radiation_windows(
        archive / "radiation-pilot-v1/high-energy/native-cadence-comparisons.csv",
        reporting_clock=CLOCK)
        if radiation_manifest in members else [])
    # The coverage is an index into the verified observation packages,
    # independent of the fitted SEP histories bundled for previous pilots.
    # Keep all archived gaps. Avoid resampling a spectrum to any model bins.
    products = {
        "lasco": lasco_heights(assets / "height.yht") if receipts["height.yht"]["status"] == "PASS" else None,
        "wso": wso_coefficients(assets / "wso-harmonic.txt") if receipts["wso-harmonic.txt"]["status"] == "PASS" else None,
        "wind_dh": wind_dh(assets / "windcat.html") if receipts["windcat.html"]["status"] == "PASS" else None,
        "eit_171": eit_header(assets / "eit171.fts") if receipts["eit171.fts"]["status"] == "PASS" else None,
        "reported_metric_picks": metric_picks(),
    }
    return {"schema": "bastille-day-coronal-inputs-v1", "event": "2000-07-14",
            "coverage_status": ("PASS" if all(x["status"] == "PASS" for x in receipts.values())
                                and all(x["status"] == "PASS" for x in checked.values()) else "SKIP"),
            "status": "SKIP", "scope": "Observation acquisition and C1 preparation",
            "background_start_utc": CLOCK, "requested_pre_event_start_utc": BASELINE,
            "archive_root": str(archive), "asset_root": str(assets),
            "source_manifest_sha256": digest(SOURCE), "sources": receipts,
            "archive_manifests": checked, "parsed_observations": products,
            "verified_spacecraft_coverage": coverage,
            "legacy_radiation_overlap_end_utc": END_UTC,
            "legacy_radiation_exposures": radiation_masks,
            "blocking_inputs": {
                "calibrated_coronal_images": "Need EIT and LASCO exposure metadata, calibration and support masks for feature tracking.",
                "radio_lanes": "Need calibrated IZMIRAN and Wind/WAVES frequency/time lanes with uncertainties and source assignment.",
                "magnetic_boundary": "Need MDI cross-check and WSO event-time coverage, calibration, polarity and HCI transform.",
                "coronal_density": "Need independent spatial density, species pressure and flow constraints.",
                "pre_event_context": "Existing terrestrial ACE and Wind extracts begin on 14 July. The requested 13 July wind and seed context remains incomplete.",
                "instrument_response": "Need response and exposure qualifications before comparing every archive channel.",
            }}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--assets", type=Path, help=f"Versioned raw input directory, default archive/{ASSETS_NAME}.")
    parser.add_argument("--fetch", action="store_true", help="Retrieve missing pinned small assets.")
    parser.add_argument("--require-ready", action="store_true", help="Return 2 if physical admission remains open.")
    args = parser.parse_args()
    assets = args.assets if args.assets is not None else args.archive / ASSETS_NAME
    try:
        manifest = read_catalog()
        if args.fetch:
            acquire(assets, manifest["files"])
        report = prepare(args.archive, assets, manifest)
    except (OSError, URLError, ValueError, KeyError, StopIteration) as exc:
        report = {"status": "ERROR", "reason": str(exc)}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] == "ERROR":
        return 1
    if args.require_ready and report["status"] == "SKIP":
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
