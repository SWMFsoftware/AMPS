"""Freeze Bastille Day particle exposure availability before a model run."""

import argparse
from collections import Counter
import csv
from datetime import datetime, timedelta
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_goes_eps_timing import timing_receipt
from compare_decay import HEPAD, read_ace_integral, read_goes_integral
from compare_hourly_spectra import EPS_BANDS, read_goes, utc_stamp
from compare_observer_exposures import CHANNELS
from prepare_event import ACE_RAMP_UTC, GOES_PROXY_UTC, HSTOF_YIELD_UTC, MANIFESTS, verify_manifest
from run_tube_pilot import ARCHIVE, digest, utc


RADIATION = "radiation-pilot-v1/SHA256SUMS"
SUPPLEMENT = "particle-spectra-wind-sampex-goes10-v1/SHA256SUMS"
SUPPLEMENT_SHA = "0f4c8f3ae6ea4ffb886c9e7403822e5b202945ec303fb6f966dcc7acdc4e96cb"
START = utc("2000-07-14T09:00:00Z")
STOP = utc("2000-07-15T18:00:00Z")
SECOND_DAY_ACE_GAP = (utc("2000-07-15T17:00:00Z"), utc("2000-07-15T18:00:00Z"))


def hepad_channels(path, platform):
    """Read the documented differential bands and integral P11 separately."""
    tag_values = read_goes(path, HEPAD, platform)
    header, table = path.read_text().split("\ndata: \n", 1)
    native = "p11_flux_i"
    if any(f'{native}:{attribute} = "{value}"' not in header for attribute, value in (
            ("description", "P11 Proton integral > 700.0 MeV"),
            ("units", "p/(cm^2 s sr)"), ("missing_value", "-99999"))):
        raise ValueError(f"unrecognized HEPAD integral metadata for {platform}")
    for row in csv.DictReader(table.splitlines()):
        tag, value = datetime.fromisoformat(row["time_tag"]), float(row[native])
        if value != -99999 and not 0 <= value < math.inf:
            raise ValueError(f"unrecognized HEPAD integral fill or flux at {tag}")
        tag_values[tag][native] = None if value == -99999 else value
    return tag_values, [*HEPAD, (native, 700, None)]


def exposure_rows(platform, instrument, product_key, data, channels, cadence, timing,
                  boundary_interval, start=START, stop=STOP):
    """List expected exposures, including missing tags, fills and true zeros.

    The event clock has no leap second. A nominal UTC bin contains no
    inference about live time, anisotropy or effective area. A ramp
    interval defines a pre/passage/post annotation without altering any
    native sample or deleting an exposure. Model values never enter.
    """
    if (stop <= start or cadence <= timedelta() or (stop-start) % cadence
            or timing not in {"audited_start", "nominal_hour", "tags_only"}):
        raise ValueError("invalid observation window or time convention")
    if any(start <= tag < stop and (tag-start) % cadence for tag in data):
        raise ValueError(f"off-grid {product_key} UTC tag")
    for index in range((stop-start)//cadence):
        tag = start+index*cadence
        end = tag+cadence if timing != "tags_only" else None
        side = ("unresolved" if end is None else "pre" if end <= boundary_interval[0]
                else "post" if tag >= boundary_interval[1] else "mixed_or_ramp")
        row = data.get(tag)
        for channel, low, high in channels:
            value = row[channel] if row is not None else None
            status = "missing_tag" if row is None else "archive_fill" if value is None else "available"
            yield {
                "product": product_key, "platform": platform, "instrument": instrument,
                "species": "proton", "native_tag_utc": utc_stamp(tag) if row is not None else None,
                "expected_tag_utc": utc_stamp(tag), "channel": channel,
                "nominal_start_utc": utc_stamp(tag) if end is not None else None,
                "nominal_stop_utc": utc_stamp(end) if end is not None else None,
                "time_basis": timing, "passage_annotation": side, "archive_status": status,
                "lower_MeV": low, "upper_MeV": high, "observed": value,
                "units": "p/(cm^2 s sr MeV)" if high is not None else "p/(cm^2 s sr)",
                "live_s": None, "response_id": None, "observer_ephemeris_id": None,
                "absolute_comparison_status": "SKIP",
            }


def prepare_inventory(archive, timing_assets):
    """Bind each product to exact archive bytes and replay the EPS audit."""
    expected = {**MANIFESTS, SUPPLEMENT: SUPPLEMENT_SHA}
    manifests = {name: verify_manifest(archive/name, sha) for name, sha in expected.items()}
    radiation = "radiation-pilot-v1/observations"
    supplement = "particle-spectra-wind-sampex-goes10-v1/raw"
    eps = {"goes08-eps.csv": archive/radiation/"g08_eps_5m_20000701_20000731.csv",
           "goes10-eps.csv": archive/supplement/"goes10-eps.csv"}
    audit = timing_receipt(eps, timing_assets) if timing_assets is not None else None
    sources = {}
    for directory, folder in ((radiation, "observations"), (supplement, "files")):
        parent = Path(directory).parent
        details = json.loads((archive/parent/"provenance.json").read_text())
        if folder == "observations":
            for name, metadata in details[folder].items():
                sources[f"{directory}/{name}"] = metadata
        else:
            for metadata in details[folder]:
                sources[(parent/metadata["file"]).as_posix()] = metadata
    # Preserve the older terrestrial reference as a proxy. It cannot
    # certify passage at either geosynchronous detector.
    earth = (utc(GOES_PROXY_UTC),)*2
    products = {}
    rows = []

    def add(platform, instrument, path, data, channels, cadence, convention, ramp, blockers):
        # Preserve each archive's provider/version and bind the interpreted
        # data separately from its manifest and the timing audit provenance.
        key = f"{platform}/{instrument}"
        relative = path.relative_to(archive).as_posix()
        metadata = sources[relative]
        sha256 = digest(path)
        if metadata["sha256"] != sha256:
            raise ValueError(f"archive provenance and data differ for {relative}")
        products[key] = {
            "file": relative, "sha256": sha256,
            "archive_url": metadata.get("effective_url") or metadata["url"],
            "native_time_field": "YYYY DAY HR in UTC" if platform == "ACE" else "time_tag in UTC",
            "time_basis": convention, "cadence_s": cadence.total_seconds(),
            "passage_bracket_or_proxy_utc": [utc_stamp(t) for t in ramp],
            "use": "descriptive only", "unavailable_for_absolute_comparison": blockers,
        }
        items = list(exposure_rows(platform, instrument, key, data, channels, cadence,
                                   convention, ramp))
        rows.extend(items)
        products[key]["row_counts"] = dict(sorted(Counter(r["archive_status"] for r in items).items()))

    for suffix in ("08", "10"):
        platform = f"GOES-{suffix}"
        path = eps[f"goes{suffix}-eps.csv"]
        integral, diff = read_goes_integral(path, platform), read_goes(path, EPS_BANDS, platform)
        if integral.keys() != diff.keys():
            raise ValueError(f"inconsistent corrected-channel time tags for {platform}")
        data = {tag: {**values, **diff[tag]} for tag, values in integral.items()}
        add(platform, "EPS", path, data, CHANNELS, timedelta(minutes=5),
            "audited_start" if audit is not None else "tags_only", earth,
            ["corrected-product effective response", "native live-time weights",
             "detector ephemeris, orientation and geomagnetic transmission"])
        path = (archive/radiation/"g08_hepad_5m_20000701_20000731.csv" if suffix == "08"
                else archive/supplement/"goes10-hepad.csv")
        # The raw EPS timing audit cannot identify HEPAD exposure edges.
        data, channels = hepad_channels(path, platform)
        add(platform, "HEPAD", path, data, channels,
            timedelta(minutes=5), "tags_only", earth,
            ["time-tag convention", "live time", "response tails and species contamination",
             "detector geometry and geomagnetic transmission"])
    path = archive/radiation/"ace_sis_omni_hourly.html"
    channels = tuple((f"gt{energy}", energy, None) for energy in (10, 30))
    data = {tag: {c[0]: v for c, v in zip(channels, values)}
            for tag, values in read_ace_integral(path).items()}
    add("ACE", "SIS", path, data, channels, timedelta(hours=1), "nominal_hour",
        tuple(map(utc, ACE_RAMP_UTC)), ["detector response and live time",
                                     "independent HCI tube and detector geometry"])
    gap = (utc_stamp(SECOND_DAY_ACE_GAP[0]), utc_stamp(SECOND_DAY_ACE_GAP[1]))
    gap_rows = [r for r in rows if r["product"] == "ACE/SIS" and r["nominal_start_utc"] == gap[0]]
    if len(gap_rows) != len(channels) or any(r["observed"] is not None for r in gap_rows):
        raise ValueError("the pinned ACE/SIS 17–18 UTC gap changed")

    hstof = archive/"raw/iop04.pdf"
    # A paper marker/candidate calibration band is not an archive exposure.
    # Keep it in the inventory without assigning count response or time tags.
    products["SOHO/HSTOF"] = {
        "file": hstof.relative_to(archive).as_posix(), "sha256": digest(hstof),
        "candidate_window_utc": HSTOF_YIELD_UTC, "published_channels": (7, 8, 9),
        "time_basis": "published window only", "use": "comparison unavailable",
        "unavailable_for_absolute_comparison": ["native particle exposure and live time",
                                               "directional response and velocity transform",
                                               "qualified focused solution for observed tube"],
    }
    # Wind's SOSP spectra supply native channel centers without physical
    # band widths or exposure durations. Preserve their role and traceable
    # files without creating response weights or inferred exposures.
    wind = [f"{supplement}/wi_sosp_3dp_200007{day}_v01.cdf" for day in (14, 15)]
    products["Wind/3DP SOSP"] = {
        "files": [{"file": name, "sha256": sources[name]["sha256"],
                   "archive_url": sources[name]["effective_url"]} for name in wind],
        "time_basis": "native tags, no exposure duration", "use": "context only",
        "unavailable_for_absolute_comparison": ["energy widths", "live time", "effective response",
                                               "detector ephemeris and sampled tube"],
    }
    return rows, {
        "schema": "bastille-particle-exposure-inventory-v1",
        "window_utc": [utc_stamp(START), utc_stamp(STOP)], "products": products,
        "archive_manifest_sha256": expected,
        "archive_provenance_sha256": {
            name: digest(archive/name) for name in
            ("provenance.json", "radiation-pilot-v1/provenance.json",
             "particle-spectra-wind-sampex-goes10-v1/provenance.json")
        },
        "archive_members_verified": sum(len(files) for files in manifests.values()),
        "eps_timing": audit, "ace_sis_gap_utc": gap, "observation_only": True,
        "GOES_passage_annotation": "Inherited terrestrial proxy, no GOES spacecraft passage pick",
        "absolute_comparison_status": "SKIP",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new output directory")
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--timing-assets", type=Path, help="pinned NOAA byte ranges for EPS")
    args = parser.parse_args()
    rows, receipt = prepare_inventory(args.archive, args.timing_assets)
    if args.output.exists():
        parser.error("output directory already exists")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent, prefix=".exposure-inventory-") as staging:
        result = Path(staging)/"complete"
        result.mkdir()
        table = result/"native-particle-exposures.csv"
        with table.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        receipt.update(exposure_rows=len(rows), exposure_table_sha256=digest(table),
                       generator_sha256=digest(Path(__file__)))
        (result/"inventory.json").write_text(json.dumps(receipt, indent=2, allow_nan=False)+"\n")
        result.rename(args.output)


if __name__ == "__main__":
    main()
