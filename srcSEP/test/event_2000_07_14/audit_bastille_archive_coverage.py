"""Read bounded STAT archive bytes and calibrated Cassini frequency sample clocks."""

import argparse
import csv
from datetime import datetime, timedelta, timezone
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import tarfile

import numpy as np


MANIFEST = Path(__file__).with_name("bastille_archive_coverage_v1.json")
SCET_EPOCH = datetime(1958, 1, 1, tzinfo=timezone.utc)
C_KM_S = 299792.458
RS_KM = 695700.0


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prefix_members(path):
    """Inventory reachable tar headers without extracting anything."""
    members = []
    complete = False
    # A gzip byte range cannot reach a compressed end index. A returned
    # header establishes existence in this prefix only, even if that
    # member's payload is truncated.
    try:
        with tarfile.open(path, "r|gz") as stream:
            for item in stream:
                members.append({"name": item.name, "bytes": item.size})
        complete = True
    except (EOFError, tarfile.TarError):
        if not members:
            raise
    return {"complete": complete, "reachable_headers": members}


def read_header(raw):
    if raw[:8] != b"CORPWS01":
        raise ValueError("unknown RPWS collection header")
    size, records = struct.unpack_from(">II", raw, 8)
    if size <= 16 or size % 4 or records <= 3 or len(raw) < 3*size:
        raise ValueError("malformed RPWS record dimensions")
    offsets = np.frombuffer(raw, ">f4", (size-16)//4, size+16).astype(float)
    hz = np.frombuffer(raw, ">f4", (size-16)//4, 2*size+16).astype(float)
    if (not np.all(np.isfinite(offsets)) or np.any(offsets < 0) or
            not np.all(np.isfinite(hz)) or np.any(hz <= 0)):
        raise ValueError("nonphysical channel frequencies or acquisition offsets")
    return size, records, offsets, hz


def read_samples(raw, label, expected_file, base):
    """Decode UTC from SCET day/ms and each stored sample offset in seconds."""
    width, records, offsets, hz = read_header(raw)
    # The detached PDS label controls the binary layout. This reader is
    # for calibrated HFR1/HFR2 tables with their common 16-byte preamble.
    fields = {"RECORD_BYTES": width, "FILE_RECORDS": records}
    for key, val in fields.items():
        result = re.search(r"(?m)^"+key+r"\s*=\s*(\d+)\s*$",label)
        if not result or int(result[1]) != val:
            raise ValueError("RPWS label and binary dimensions differ")
    if not re.search(r'\^SPECTRAL_DENSITY_TABLE\s*=\s*\("'+re.escape(expected_file)+r'",4\)',
                     label) or len(raw) != width*records:
        raise ValueError("RPWS density object pointer or archive length differs")
    start = (base-SCET_EPOCH).days
    rows = []
    for index in range(3, records):
        pos = index*width
        day, millisecond, flags = struct.unpack_from(">HII", raw, pos+6)
        sensor = flags & 0xf
        # The released quality format places questionability, sounder,
        # LP sweep, and ground-produced flags in the top four bits. Skip
        # flagged spectra and non-electric sensor channels explicitly.
        if flags & 0xfffffff0 or sensor > 3:
            continue
        if millisecond >= 86400000:
            raise ValueError("SCET day outside this non-leap-second event")
        power = np.frombuffer(raw, ">f4", (width-16)//4, pos+16)
        good = np.isfinite(power)&(power > 0)
        sec = (day-start)*86400+millisecond*0.001+offsets[good]
        rows.extend(zip(sec, hz[good], np.full(good.sum(), sensor), power[good]))
    return rows


def observer_range(horizons, midnight):
    """Read the geometric Sun-centred ephemeris in km, with UT output rows."""
    if ("Cassini (spacecraft) (-82)" not in horizons or
            "Center body name: Sun (10)" not in horizons or
            "Output units    : KM-S" not in horizons or "UT" not in horizons):
        raise ValueError("unexpected Cassini UTC geometric vector metadata")
    times, distances = [], []
    data = horizons.split("$$SOE", 1)[1].split("$$EOE", 1)[0]
    for line in data.strip().splitlines():
        cells = next(csv.reader([line]))
        epoch = datetime.strptime(cells[1].strip(), "A.D. %Y-%b-%d %H:%M:%S.%f")
        times.append((epoch.replace(tzinfo=timezone.utc)-midnight).total_seconds())
        distances.append(math.sqrt(sum(float(x)**2 for x in cells[2:5])))
    if len(times)<2 or np.any(np.diff(times)<=0):
        raise ValueError("Cassini vector times lack ordered support")
    return np.array(times), np.array(distances)


def receive_window(emission_s, envelope_rs, vector_s, range_km):
    """Enclose light time by triangle inequality for a radial source bound."""
    bounds = []
    # Solve t_r = t_e + (r_Cassini(t_r) ± R_max)/c at the two extremes.
    # Geometry-only bracket, with no scattering or refraction delay.
    for sign in (-1, 1):
        # Seed from a tabulated distance. The receiver epoch may be
        # covered even when emission precedes the first receiver vector.
        t = emission_s+(range_km[0]+sign*envelope_rs*RS_KM)/C_KM_S
        for _ in range(8):
            if t < vector_s[0] or t > vector_s[-1]:
                raise ValueError("receiver window exceeds Cassini vector coverage")
            t = emission_s+(np.interp(t, vector_s, range_km)+sign*envelope_rs*RS_KM)/C_KM_S
        bounds.append(t)
    return bounds


def window_coverage(data, lo, hi):
    """Summarize distinct channel sample times with half-open interval cuts."""
    seconds, hz = data[:, :2].T
    inside = (seconds>=lo)&(seconds<hi)
    samples = np.unique(seconds[inside])
    if not samples.size:
        return {"samples": 0, "unique_channels": 0}
    return {"samples": int(inside.sum()), "unique_channels": int(np.unique(hz[inside]).size),
            "first_s": float(samples[0]), "last_s": float(samples[-1]),
            "frequency_min_hz": float(hz[inside].min()), "frequency_max_hz": float(hz[inside].max()),
            "max_missing_interval_s": float(np.diff(np.r_[lo,samples,hi]).max())}


def run(raw, out):
    design = json.loads(MANIFEST.read_text())
    for name, record in design["inputs"].items():
        if digest(raw/name) != record["sha256"]:
            raise ValueError(f"changed pinned input {name}")
    midnight = datetime.fromisoformat(design["midnight_utc"])
    vector_s, range_km = observer_range((raw/"cassini-horizons.txt").read_text(), midnight)
    rows = []
    for i in design["hfr_products"]:
        name=f"T2000196_HFR{i}"
        rows.extend(read_samples((raw/(name+".DAT")).read_bytes(), (raw/(name+".LBL")).read_text(),
                                 name+".DAT", midnight))
    data = np.array(sorted(rows))
    screens = {}
    for name, times in design["source_windows_utc"].items():
        start, end = ((datetime.fromisoformat(t)-midnight).total_seconds() for t in times)
        lower, upper = receive_window(start, design["radius_envelope_rsun"], vector_s, range_km)
        end_lower, end_upper = receive_window(end, design["radius_envelope_rsun"], vector_s, range_km)
        lo, hi = lower, end_upper
        to_utc = lambda t: (midnight+timedelta(seconds=t)).isoformat(timespec="milliseconds")
        band = (data[:,1]>=2.e6)&(data[:,1]<=6.e6)
        subband = (data[:,1]>=0.2e6)&(data[:,1]<2.e6)
        screens[name] = dict(emission_utc=times,
            start_receive_utc=[to_utc(lower),to_utc(upper)],
            end_receive_utc=[to_utc(end_lower),to_utc(end_upper)],
            band_2_to_6_mhz=window_coverage(data[band],lo,hi),
            band_0p2_to_2_mhz=window_coverage(data[subband],lo,hi))
    out.mkdir(parents=True, exist_ok=False)
    with (out/"cassini-native-samples.csv").open("w",newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["cassini_receive_s_since_utc_midnight","frequency_hz",
                         "sensor_number","electric_psd_v2_m2_hz"])
        for row in data[(data[:,0]>=36000)&(data[:,0]<57600)]:
            writer.writerow(row)
    receipt = dict(schema="bastille-instrument-coverage-result-v1", event_admission="SKIP",
                   association="SKIP", scope="native receiver coverage and bounded STAT inventory",
                   input_manifest_sha256=digest(MANIFEST),
                   source_sha256=digest(Path(__file__)),
                   ccmc=prefix_members(raw/"v5-prefix.bytes"), cassini_receive_windows=screens,
                   native_sample_export_sha256=digest(out/"cassini-native-samples.csv"))
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    run(args.raw,args.output)
