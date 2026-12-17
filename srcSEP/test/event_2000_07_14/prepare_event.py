"""Read-only preparation of the pinned Bastille Day event inputs.

Produce a provenance and admission receipt in JSON. The current package
supports observation availability and an L1 timing check. A connected
shock history and the model-frame material line require further inputs.
"""

import argparse
import csv
from datetime import datetime, timedelta
import hashlib
import json
import math
from pathlib import Path
import re

EVENT = "2000-07-14"
ARCHIVE = Path("/data/vtenishe/sep_validation_data/bastille_day")
# Pin the original bundle and its separate radiation supplement. A revised
# manifest needs a reviewed version even if every listed file agrees with it.
MANIFESTS = {
    "SHA256SUMS": "85db7d2848e777bda9d7ea6cbb8efba2e04feb226ed386541485ee73e01a6f10",
    "radiation-pilot-v1/SHA256SUMS":
        "65f7edd6e27ba75870cbb580434bc8d360922dc7f1717d69dbe24134f4b09708",
}
CLOCK_UTC = "2000-07-14T10:03:00Z"
END_UTC = "2000-07-15T15:00:00Z"
ACE_RAMP_UTC = ("2000-07-15T14:16:19Z", "2000-07-15T14:16:35Z")
SOHO_RAMP_UTC = ("2000-07-15T14:17:36Z", "2000-07-15T14:18:06Z")
# Published Wind ramp and terrestrial proxy have different roles. Neither
# can replace an observed ACE or SOHO exposure boundary.
WIND_RAMP_UTC = "2000-07-15T14:34:50Z"
GOES_PROXY_UTC = "2000-07-15T14:37:00Z"
HSTOF_YIELD_UTC = ("2000-07-15T12:45:00Z", "2000-07-15T14:15:00Z")
EARTH_RADIUS_M = 6_378_000.0


def utc(text):
    """Read explicit UTC into naive UTC datetimes, without local time offsets.

    The event has no UTC leap-second transition. Elapsed datetime seconds
    equal elapsed SI seconds on this interval.
    """
    if not text.endswith("Z"):
        raise ValueError(f"expected UTC timestamp with Z suffix: {text!r}")
    epoch = datetime.fromisoformat(text[:-1])
    if epoch.tzinfo is not None:
        raise ValueError(f"unexpected UTC representation: {text!r}")
    return epoch


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            checksum.update(block)
    return checksum.hexdigest()


def verify_manifest(path, expected):
    """Use each archive's own relative paths and reject malformed entries."""
    if digest(path) != expected:
        raise ValueError(f"manifest SHA-256 mismatch: {path}")
    root = path.parent.resolve()
    verified = {}
    for line in path.read_text().splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
        if match is None:
            raise ValueError(f"malformed SHA-256 entry in {path}")
        sha, name = match.groups()
        relative = Path(name)
        if relative.is_absolute() or ".." in relative.parts or name in verified:
            raise ValueError(f"invalid or duplicate manifest path: {name}")
        member = (root / relative).resolve()
        if root not in member.parents:
            raise ValueError(f"manifest path escapes archive: {name}")
        if digest(member) != sha:
            raise ValueError(f"archive member SHA-256 mismatch: {member}")
        verified[name] = sha
    if not verified:
        raise ValueError(f"empty manifest: {path}")
    return verified


def hapi_rows(path, columns):
    """Read the pinned HAPI extracts in file order, with their native units."""
    with path.open(newline="") as stream:
        for index, row in enumerate(csv.reader(stream), 1):
            if len(row) != columns + 1:
                raise ValueError(f"{path}:{index} has unexpected column count")
            yield utc(row[0]), tuple(map(float, row[1:]))


def ramp_pair(rows, endpoints):
    """Include only the reviewed pair that brackets the observed transition."""
    start, stop = map(utc, endpoints)
    pair = [(epoch, values) for epoch, values in rows if start <= epoch <= stop]
    if [epoch for epoch, _ in pair] != [start, stop]:
        raise ValueError(f"expected exact pair at {endpoints}")
    return pair


def lag_bounds(ace, soho):
    """Earliest SOHO minus latest ACE and latest SOHO minus earliest ACE."""
    return [(soho[0] - ace[1]).total_seconds(), (soho[1] - ace[0]).total_seconds()]


def lag_prediction(displacement_m, normal, speed_m_s, bracket_s):
    """Use n·dx/V for a plane moving into the upstream in the lab frame."""
    norm = math.sqrt(sum(v*v for v in normal))
    if not (math.isfinite(norm) and norm > 0 and math.isfinite(speed_m_s) and speed_m_s > 0):
        raise ValueError("timing model requires a unit direction and positive speed")
    prediction = sum(x*v for x, v in zip(displacement_m, normal)) / (speed_m_s * norm)
    return {"normal_GSE_unit": [v/norm for v in normal], "lag_s": prediction,
            "inside_bracket": bracket_s[0] <= prediction <= bracket_s[1]}


def timing(root):
    """Evaluate the frozen L1 lag control without an HCI transform or fitting."""
    ace = ramp_pair(hapi_rows(root / "raw/ace-mag.csv", 3), ACE_RAMP_UTC)
    soho = ramp_pair(hapi_rows(root / "raw/soho-pm.csv", 6), SOHO_RAMP_UTC)
    soho_epoch, pm = soho[0]
    ace_epoch, ace_position_km = min(
        hapi_rows(root / "raw/ace-pos.csv", 3),
        key=lambda sample: abs(sample[0] - soho_epoch),
    )
    epochs = [[epoch for epoch, _ in pair] for pair in (ace, soho)]
    bracket = lag_bounds(*epochs)
    # ACE reports km. SOHO reports predicted positions in Earth radii.
    # Compare the nearest original ACE record with the last pre-ramp SOHO
    # record. Preserve its time offset as in the prior coverage receipt.
    displacement = [x*EARTH_RADIUS_M - y*1000 for x, y in zip(pm[3:], ace_position_km)]
    # Keep the historical 1150 km/s speed for this GSE diagnostic. A model
    # front must compare all arrivals and normals jointly in its HCI frame.
    speed = 1_150_000.0
    normals = {"radial": (-1.0, 0.0, 0.0), "Wind": (-.93, .26, .26),
               "ACE_Wind": (-.84, .50, .21)}
    return {
        "scope": "Local plane, GSE, historical trial speed. No event front inferred.",
        "trial_lab_speed_m_s": speed,
        "ACE_ramp_utc": ACE_RAMP_UTC,
        "ACE_B_magnitude_nT": [math.sqrt(sum(x*x for x in values)) for _, values in ace],
        "SOHO_ramp_utc": SOHO_RAMP_UTC,
        "SOHO_scalar_speed_km_s": [values[0] for _, values in soho],
        "Wind_ramp_utc": WIND_RAMP_UTC,
        "GOES_terrestrial_proxy_utc": GOES_PROXY_UTC,
        "SOHO_minus_ACE_lag_bounds_s": bracket,
        "SOHO_minus_ACE_position_GSE_m": displacement,
        "ACE_position_epoch_minus_SOHO_s": (ace_epoch - soho_epoch).total_seconds(),
        "planes": {name: lag_prediction(displacement, n, speed, bracket)
                   for name, n in normals.items()},
    }


def exposure_mask(start, stop, valid, ramp, reporting_clock=CLOCK_UTC,
                  reporting_end=END_UTC):
    """Use complete UTC exposures and keep missing archived values explicit."""
    if start >= stop:
        raise ValueError("native exposure must have positive duration")
    if not valid:
        return "archive_fill"
    if start < utc(reporting_clock) or stop > utc(reporting_end):
        return "outside_reporting_interval"
    if stop > ramp:
        return "crosses_or_follows_observed_ramp"
    return "nominal_time_overlap_only"


def radiation_windows(path, reporting_clock=CLOCK_UTC, reporting_end=END_UTC):
    """Use the pinned archive-derived table and ignore its prior model values.

    The pilot script documented the original variable names, fill values and
    nominal band definitions. These rows carry forward that observation-side
    work. The mask checks only archived availability and UTC. A line trace,
    response function and qualified physical time history still control use.
    """
    products = {("GOES-8", "EPS"): (300, GOES_PROXY_UTC),
                ("GOES-8", "HEPAD"): (300, GOES_PROXY_UTC),
                ("ACE", "SIS"): (3600, ACE_RAMP_UTC[0])}
    seen, windows = set(), []
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        for row in reader:
            instrument = (row["platform"], row["instrument"])
            key = (*instrument, row["channel"], row["start_UTC"])
            if key in seen:
                raise ValueError(f"duplicate radiation exposure: {key}")
            seen.add(key)
            start, stop = utc(row["start_UTC"]), utc(row["stop_UTC"])
            duration_s, ramp = products[instrument]
            if stop - start != timedelta(seconds=duration_s):
                raise ValueError(f"wrong native exposure duration: {key}")
            observed = float(row["observation"]) if row["observation"] else None
            if observed is not None and (not math.isfinite(observed) or observed < 0):
                raise ValueError(f"invalid archived radiation value: {key}")
            mask = exposure_mask(start, stop, observed is not None, utc(ramp),
                                 reporting_clock, reporting_end)
            windows.append({"platform": instrument[0], "instrument": instrument[1],
                            "channel": row["channel"], "start_utc": row["start_UTC"],
                            "stop_utc": row["stop_UTC"], "observed_archive_value": observed,
                            "archive_units": row["comparison_units"], "mask": mask,
                            "use": "context" if instrument[1] == "HEPAD" else "comparison_candidate"})
    if not windows:
        raise ValueError("empty radiation exposure table")
    return windows


def prepare(root):
    """Reproduce admissible preparation evidence and list unresolved gates."""
    manifest = {}
    for name, expected in MANIFESTS.items():
        manifest[name] = {"sha256": expected, "files": verify_manifest(root / name, expected)}
    coverage = json.loads((root / "derived/archive_coverage.json").read_text())
    prior = json.loads((root / "derived/preflight-review11.json").read_text())
    windows = radiation_windows(root / "radiation-pilot-v1/high-energy/native-cadence-comparisons.csv")
    l1 = timing(root)
    if l1["SOHO_minus_ACE_lag_bounds_s"] != prior["shock_ramp"]["lag_interval_s"]:
        raise ValueError("recomputed lag disagrees with pinned review-11 bracket")
    return {
        "event": EVENT,
        "status": "SKIP",
        "scope": "Offline archive and geometry preparation. Observational validation pending.",
        "reporting_clock_utc": CLOCK_UTC,
        "reporting_end_utc": END_UTC,
        "reporting_span_s": int((utc(END_UTC) - utc(CLOCK_UTC)).total_seconds()),
        "archive_manifests": manifest,
        "manifest_files_verified": sum(len(item["files"]) for item in manifest.values()),
        "raw_provenance": json.loads((root / "provenance.json").read_text()),
        "radiation_provenance": json.loads((root / "radiation-pilot-v1/provenance.json").read_text()),
        "hapi_coverage": coverage,
        "L1_timing": l1,
        "radiation_exposures": windows,
        "HSTOF_yield_candidate": {"start_utc": HSTOF_YIELD_UTC[0], "stop_utc": HSTOF_YIELD_UTC[1],
                                  "published_channels": [7, 8, 9], "status": "SKIP"},
        "blocking_inputs": {
            "connected_front": "Need independent coronal and heliospheric front constraints "
                               "and a supported HCI trajectory with projection and normal errors.",
            "magnetic_tube": "Need July 2000 PFSS harmonics, a model-frame transform, "
                             "observer HCI states, a verified open tube and spatial coherence.",
            "plasma_lineage": "ACE event SWE parameters are fills. SOHO scalar plasma "
                              "moments repeat and omit the full vector/electron/alpha state. "
                              "Wind transfer and electron time ordering require review.",
            "yield_fit": "Need absolute HSTOF directional response/live time and a "
                         "qualified P3 match over all candidate exposures.",
            "ambient_waves": "Need a bound on transferring the off-event spectrum "
                             "to the event flux tube.",
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--require-ready", action="store_true",
                        help="Exit 2 when a run cannot be admitted.")
    args = parser.parse_args()
    try:
        report = prepare(args.archive)
    except FileNotFoundError as exc:
        report = {"event": EVENT, "status": "SKIP", "reason": f"missing input {exc.filename}"}
    except (OSError, ValueError, KeyError, csv.Error) as exc:
        report = {"event": EVENT, "status": "ERROR", "reason": str(exc)}
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["status"] == "ERROR":
        return 1
    if args.require_ready and report["status"] == "SKIP":
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
