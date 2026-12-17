"""Reproduce the time-tag check for the July 2000 NOAA GOES EPS products."""

import argparse
import csv
from datetime import datetime, timedelta
import json
import math
from pathlib import Path
from statistics import median

from compare_hourly_spectra import checked_archive, utc_stamp
from run_tube_pilot import digest, utc


PRODUCT_ROOT = "https://www.ncei.noaa.gov/data/goes-space-environment-monitor/access/avg/2000/07"
NOAA_GUIDE = "https://prod-01-alb-www-swpc.woc.noaa.gov/sites/default/files/images/u2/Usr_guide.pdf#page=12"
# One header range and one event range per satellite. The latter begins
# and ends in CSV records. Keep the original bytes and discard those
# two edge records during parsing. These pins bind both cadences.
PINS = {
    "08": {
        "first": "f3dd1d8085d28ba70283310e064ef5797b31c7f91838f0db5312a6c90242c3f6",
        "event": "5b26d2f2babe97c410fefcfbab2598d79ab1faf4fe60b87b2d637362208d52a9",
        "five": "05d095692f3118c40398211e10d8f78c0109fa4d60eaba3fd8f4d9471cfd5fb9",
    },
    "10": {
        "first": "8a5ed10dea6f2c7c2b6032bb1de30c90ca40bf9c3230fc49f3f610f3b2c68d35",
        "event": "629a816c92328562d1da0c6b80ebe7bf748c7472ae192649d148bb508907e5c4",
        "five": "bb799ac78bff18c751e91be1a61a8c17d196edd54808a8d38c746a7dca132dac",
    },
}
CHANNELS = ("p3_flux", "p7_flux")
MINUTE = timedelta(minutes=1)
OFFSETS = range(-5, 6)
WINDOWS = (("2000-07-14T09:00:00Z", "2000-07-14T18:00:00Z"),
           ("2000-07-15T12:00:00Z", "2000-07-15T18:00:00Z"))


def check_header(metadata, satellite, minutes):
    # The operational products use a shared UTC tag for the raw and
    # corrected channel columns. Identify cadence and the uncorrected
    # differential flux units before comparing the same raw P3/P7
    # channels at the two cadences. Avoid comparing corrected counts.
    attrs = [
        f':satellite_id = "GOES-{satellite}"', ':instrument = "Energetic Particle Sensor"',
        f':sample-time = "{minutes}"', ':sample-unit = "minutes"',
        ':process-type = "Time averaged"', 'SSS UTC',
    ] + [f'{key}:units = "p/(cm^2 s sr MeV)"' for key in CHANNELS] + [
        f'{key}:missing_value = "-99999"' for key in CHANNELS]
    if not all(s in metadata for s in attrs):
        raise ValueError(f"unexpected NOAA EPS metadata for GOES-{satellite}, {minutes} min")


def series(rows, minutes):
    """Keep ordered native UTC records with flags represented as missing."""
    result = {}
    prev = None
    for r in rows:
        t = datetime.fromisoformat(r["time_tag"])
        if (t.tzinfo is not None or t.minute % minutes or t.second or t.microsecond or
                (prev is not None and t <= prev)):
            raise ValueError("invalid, repeated or unordered native EPS tag")
        # Positive raw flux is required for a log-ratio. Negative fills
        # and zero remain unavailable for this timing test only.
        values = [float(r[key]) for key in CHANNELS]
        result[t] = {key: v if math.isfinite(v) and v >= 0 else None
                     for key, v in zip(CHANNELS, values)}
        prev = t
    return result


def offset_errors(one_minute, five_minute, key, start, stop):
    """Compare equal-weight five-minute averages with the native product.

    Use the same available records for all start-time hypotheses. A
    candidate offset j uses [t+j, t+j+5 min) relative to the 5-minute
    tag. We use uncorrected observed flux only and never move solar or
    modeled time series to minimize a residual.
    """
    residual = {j: [] for j in OFFSETS}
    for t, row in five_minute.items():
        y = row[key]
        if not start <= t < stop or y is None or y <= 0:
            continue
        samples = [one_minute.get(t + j*MINUTE, {}).get(key)
                   for j in range(OFFSETS.start, OFFSETS.stop+4)]
        if any(v is None for v in samples):
            continue
        means = [math.fsum(samples[i:i+5])/5 for i, _ in enumerate(OFFSETS)]
        if min(means) <= 0:
            continue
        for j, x in zip(OFFSETS, means):
            residual[j].append(abs(math.log(x/y)))
    return ({j: median(v) for j, v in residual.items()}, len(residual[0])) if residual[0] else ({}, 0)


def checked_start(errors, samples):
    # Allow rounding and minor differences in the native sample weights
    # below 0.5% median. Require a clear separation from every shifted
    # alternative. These are timing-evidence checks, not physical flux
    # accuracy tolerances or an event fit.
    return (samples >= 48 and errors[0] <= 0.005 and min(v for j, v in errors.items() if j) >=
            3*max(errors[0], 1e-6))


def timing_receipt(files, assets):
    """Admit the start convention for the two exact five-minute files."""
    checks = []
    sources = {}
    for satellite, pins in PINS.items():
        paths = {
            "five": files[f"goes{satellite}-eps.csv"],
            "first": assets / f"first-{satellite}.csv",
            "event": assets / f"event-{satellite}.csv",
        }
        for part, path in paths.items():
            if digest(path) != pins[part]:
                raise ValueError(f"unrecognized GOES EPS timing input {path}")
        header, initial = paths["first"].read_text().split("\ndata: \n", 1)
        check_header(header, satellite, 1)
        columns = next(csv.reader(initial.splitlines()))
        one = series(csv.DictReader(paths["event"].read_text().splitlines()[1:-1], fieldnames=columns), 1)
        header, data = paths["five"].read_text().split("\ndata: \n", 1)
        check_header(header, satellite, 5)
        five = series(csv.DictReader(data.splitlines()), 5)
        for a, b in WINDOWS:
            for key in CHANNELS:
                errors, samples = offset_errors(one, five, key, utc(a), utc(b))
                if not checked_start(errors, samples):
                    raise ValueError(f"GOES-{satellite} {key} failed start-tag check in {a} to {b}")
                checks.append({"satellite": f"GOES-{satellite}", "channel": key, "window_utc": [a, b],
                               "common_records": samples, "median_abs_log_ratio": errors})
        sources[f"GOES-{satellite}"] = {
            "one_minute_url": f"{PRODUCT_ROOT}/goes{satellite}/csv/g{satellite}_eps_1m_20000701_20000731.csv",
            "byte_ranges": {"first": [0, 65535], "event": [2350000, 2799999]},
            "sha256": pins,
        }
    return {"status": "PASS", "tag_mode": "start", "clock": "UTC",
            "scope": "nominal 300 s interval for the pinned July 2000 files",
            "noaa_averaging_reference": NOAA_GUIDE, "sources": sources, "checks": checks,
            "response_status": "raw-channel timing check; within-exposure weights and corrected response unqualified"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assets", type=Path, help="downloaded first/event byte ranges for GOES 08 and 10")
    parser.add_argument("observations", type=Path, help="observation SHA256SUMS")
    parser.add_argument("manifest_sha256")
    args = parser.parse_args()
    print(json.dumps(timing_receipt(checked_archive(args.observations, args.manifest_sha256),
                                    args.assets), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
