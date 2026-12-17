"""Place independent Wind and Cassini receiver samples on a common timing diagram."""

import argparse
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from audit_bastille_archive_coverage import C_KM_S, RS_KM, digest


HERE = Path(__file__).resolve().parent
PINS = HERE / "bastille_dual_radio_geometry_v1.json"
MIDNIGHT = datetime(2000, 7, 14, tzinfo=timezone.utc)
J2000_OBLIQUITY_RAD = math.radians(84381.448 / 3600)


def utc_seconds(label):
    """Read a physical receive or solar UTC label as seconds since event midnight."""
    epoch = datetime.fromisoformat(label.replace("Z", "+00:00"))
    if epoch.utcoffset() != MIDNIGHT.utcoffset():
        raise ValueError("expected a UTC label")
    return (epoch - MIDNIGHT).total_seconds()


def ordered_track(times, xyz):
    times, xyz = np.asarray(times, float), np.asarray(xyz, float)
    if (len(times) < 2 or xyz.shape != (len(times), 3) or
            not np.isfinite(times).all() or not np.isfinite(xyz).all() or
            np.any(np.diff(times) <= 0)):
        raise ValueError("invalid or nonmonotonic position track")
    return times, xyz


def ecliptic(xyz):
    """Apply the same IAU 1976 rotation that Horizons uses for J2000 ecliptic."""
    co, si = math.cos(J2000_OBLIQUITY_RAD), math.sin(J2000_OBLIQUITY_RAD)
    return np.asarray(xyz) @ np.array([[1, 0, 0], [0, co, -si], [0, si, co]])


def read_horizons(data, target, frame):
    """Check the target, physical center, light-time convention, frame and units."""
    required = (f"Target body name: {target}", "Center body name: Sun (10)",
                "Output units    : KM-S", "Output type     : GEOMETRIC cartesian states",
                f"Reference frame : {frame}", "Calendar Date (UT )")
    if not all(token in data for token in required):
        raise ValueError("unexpected geometric Horizons metadata")
    table = data.split("$$SOE", 1)[1].split("$$EOE", 1)[0]
    times, positions = [], []
    for row in csv.reader(table.strip().splitlines()):
        date = datetime.strptime(row[1].strip(), "A.D. %Y-%b-%d %H:%M:%S.%f")
        times.append((date.replace(tzinfo=timezone.utc) - MIDNIGHT).total_seconds())
        positions.append([float(v) for v in row[2:5]])
    times, positions = ordered_track(times, positions)
    return times, ecliptic(positions) if frame == "ICRF" else positions


def read_wind_offsets(data, metadata):
    """Read the native 1-minute GSE spacecraft displacement as a norm in km."""
    pgse = [item for item in metadata["parameters"] if item["name"] == "PGSE"]
    if (len(pgse) != 1 or pgse[0]["units"] != "Re (1min)" or
            "(Define Re = 6378km)" not in pgse[0]["description"] or
            pgse[0]["size"] != [3]):
        raise ValueError("unrecognized Wind PGSE coordinate metadata")
    times, offsets = [], []
    for row in csv.reader(data.splitlines()):
        seconds = utc_seconds(row[0])
        # The optical and radio windows are wholly on July 14. Reject a
        # gap in that day's required trajectory, without imposing a
        # coverage condition on the later spacecraft shock encounter.
        if not 0 <= seconds < 86400:
            continue
        vector = [float(field) for field in row[1:]]
        if any(v == float(pgse[0]["fill"]) for v in vector):
            raise ValueError("missing Wind PGSE coordinate")
        times.append(seconds)
        offsets.append(vector)
    times, offsets = ordered_track(times, offsets)
    if np.any(np.diff(times) != 60):
        raise ValueError("missing or unexpected Wind PGSE 1-minute epoch")
    # Only use the norm. The orientation of GSE is unnecessary for a
    # strict bound on the distance error incurred by the Earth proxy.
    return times, np.linalg.norm(offsets, axis=1) * 6378


def interpolate(track, query):
    """Use linear ephemeris interpolation only within the declared coverage."""
    times, xyz = track
    if (not np.isfinite(query).all() or np.any(np.asarray(query) < times[0]) or
            np.any(np.asarray(query) > times[-1])):
        raise ValueError("query beyond ephemeris")
    return np.stack([np.interp(query, times, xyz[:, k]) for k in range(3)], axis=-1)


def receiver_path_difference(observer_wind, observer_cassini, radius, wind_margin=0,
                             cassini_margin=0):
    """Enclose absolute Cassini-minus-Wind vacuum lag for a source ball, in s.

    The observers are reference Cartesian vectors in heliocentric km. The
    nonnegative margins enclose receiver motion and the Wind Earth proxy.
    For F(x)=|r-x| the Hessian norm on the source ball is <=1/(|r|-R)
    and is positive semidefinite. The two Taylor remainders have opposite
    signs in the difference, which gives the asymmetric interval.
    """
    a, b = np.asarray(observer_wind, float), np.asarray(observer_cassini, float)
    da, db = np.linalg.norm(a), np.linalg.norm(b)
    r = float(radius)
    if (a.shape != (3,) or b.shape != (3,) or not all(map(math.isfinite,
            (da, db, r, wind_margin, cassini_margin))) or
            not 0 <= r < min(da, db) or min(wind_margin, cassini_margin) < 0):
        raise ValueError("invalid observer or source support")
    base = db - da
    linear = r * np.linalg.norm(a / da - b / db)
    displacement = wind_margin + cassini_margin
    rem_wind, rem_cassini = r*r/(2*(da-r)), r*r/(2*(db-r))
    return {"sun_centre_lag_s": base / C_KM_S,
            "lag_s": [(base-linear-rem_wind-displacement)/C_KM_S,
                      (base+linear+rem_cassini+displacement)/C_KM_S],
            "linear_radius_term_s": linear / C_KM_S,
            "remainder_max_s": [rem_wind/C_KM_S, rem_cassini/C_KM_S],
            "receiver_displacement_allowance_s": displacement / C_KM_S,
            "viewing_separation_deg": math.degrees(math.acos(float(np.clip(
                np.dot(a/da, b/db), -1., 1.))))}


def window_delay(earth, cassini, wind_offsets, windows, source_radius):
    """Bound the receiver drift separately for each optical emission interval."""
    receivers = []
    ranges = []
    moves = []
    wind_proxy_bound = 0.
    for track, is_wind in ((earth, True), (cassini, False)):
        times, positions = track
        # Use the full retained track to bound when photons could arrive.
        # Both receiver-distance limits are enlarged by the allowed source
        # radius. The Wind offset is then retained on the excess lag as well.
        margin = float(wind_offsets[1].max()) if is_wind else 0.
        maximum = float(np.linalg.norm(positions, axis=1).max())
        # Outside the Sun, the distance to a point on a line segment is
        # at most its largest endpoint norm. The reverse triangle
        # inequality gives a lower bound even between tabulated knots.
        step = float(np.linalg.norm(np.diff(positions, axis=0), axis=1).max())
        minimum = float(np.linalg.norm(positions, axis=1).min()) - step
        lo = windows[0] + (minimum-source_radius-margin)/C_KM_S
        hi = windows[1] + (maximum+source_radius+margin)/C_KM_S
        if not times[0] <= lo < hi <= times[-1]:
            raise ValueError("possible reception interval outside retained vectors")
        ref = interpolate(track, (lo+hi)/2)
        edges = interpolate(track, np.array([lo, hi]))
        spans = np.vstack((edges, positions[(times>lo)&(times<hi)]))
        move = float(np.linalg.norm(spans-ref, axis=1).max())
        if is_wind:
            offset_times, offset_km = wind_offsets
            if not offset_times[0] <= lo < hi <= offset_times[-1]:
                raise ValueError("possible Wind reception outside displacement record")
            # A linear interpolation of the magnitudes upper-bounds the
            # norm of linearly interpolated GSE components.
            wind_proxy_bound = max(np.interp(lo, offset_times, offset_km),
                                   np.interp(hi, offset_times, offset_km),
                                   max(offset_km[(offset_times>lo)&(offset_times<hi)], default=0.))
            move += wind_proxy_bound
        receivers.append(ref)
        moves.append(move)
        ranges.append([lo, hi])
    result = receiver_path_difference(*receivers, source_radius, *moves)
    result.update(receive_s_since_utc_midnight=dict(zip(("wind", "cassini"), ranges)),
                  emission_s_since_utc_midnight=list(windows),
                  wind_earth_proxy_allowance_s=wind_proxy_bound/C_KM_S)
    return result


def sun_reference(samples, track, start, end):
    """Return the Sun-centre display time after a single geometric correction.

    Select supported receive epochs before the correction. Missing samples
    remain absent, and a displayed time makes no claim about the emission site.
    """
    use = samples[(samples[:, 0]>=track[0][0])&(samples[:, 0]<=track[0][-1])]
    t = use[:, 0] - np.linalg.norm(interpolate(track, use[:, 0]), axis=1)/C_KM_S
    sel = (t>=start)&(t<end)
    return np.column_stack((t[sel], use[sel, 1:]))


def frequency_cells(samples, start, end, width_s):
    """Group native channel centres and half-open time bins without filling gaps."""
    if not start < end or width_s <= 0:
        raise ValueError("invalid radio display window")
    cells = {}
    for t, f, power in samples:
        if start<=t<end and math.isfinite(f) and f>0 and math.isfinite(power):
            key = (math.floor((t-start)/width_s), float(f))
            cells.setdefault(key, []).append(float(power))
    return cells


def common_coverage(wind, cassini):
    """Count co-observed cells. Matching bin/channel does not associate features."""
    common = sorted(wind.keys() & cassini.keys())
    return {"wind_cells": len(wind), "cassini_cells": len(cassini),
            "joint_cells": len(common), "joint_frequency_hz": sorted({f for _, f in common}),
            "joint_time_bins": len({i for i, _ in common})}


def radio_samples(paths, cassini_csv):
    """Use native quality/timing reductions from the earlier receiver audits."""
    from prepare_radio_ips import read_cdf, unique_samples
    wind = []
    for mode, path in zip(("RAD1", "RAD2"), paths):
        axis, time, sequence, psd, bg, good, _ = read_cdf(path, mode)
        for channel, hz in enumerate(axis):
            use = good[:, channel]
            t, p = unique_samples(time[use, channel], sequence[use, channel], psd[use, channel])
            if not np.isfinite(bg[channel]) or bg[channel] <= 0:
                raise ValueError(f"invalid reported Wind receiver background at {hz} Hz")
            # Same receiver-local contrast as the existing RAD1/2 reducer.
            wind.append(np.column_stack((t * 1.e-9, np.full(len(t), hz),
                                         10*np.log10(p.astype(float)/bg[channel]))))
    with cassini_csv.open(newline="") as inp:
        header = next(csv.reader(inp))
        if header != ["cassini_receive_s_since_utc_midnight", "frequency_hz",
                      "sensor_number", "electric_psd_v2_m2_hz"]:
            raise ValueError("unexpected Cassini sample export")
        cassini = np.array([[float(t), float(f), float(p)] for t, f, _, p in csv.reader(inp)])
    if not np.isfinite(cassini).all() or np.any(cassini[:, 2]<=0):
        raise ValueError("invalid retained Cassini sample")
    return np.vstack(wind), cassini


def run(paths, output):
    """Produce a pinned, descriptive common-channel receipt and sparse table."""
    design = json.loads(PINS.read_text())
    pins = design["input_sha256"]
    for name in pins:
        if digest(paths[name]) != pins[name]:
            raise ValueError(f"changed pinned input {name}")
    earth = read_horizons(paths["earth"].read_text(), "Earth (399)", "ICRF")
    cassini = read_horizons(paths["cassini"].read_text(), "Cassini (spacecraft) (-82)",
                            "Ecliptic of J2000.0")
    wind_offsets = read_wind_offsets(paths["pgse"].read_text(),
                                     json.loads(paths["pgse_metadata"].read_text()))
    wind_data, cassini_data = radio_samples([paths["rad1"], paths["rad2"]], paths["cassini_samples"])
    coverage_path = HERE / "bastille_archive_coverage_v1.json"
    coverage_design = json.loads(coverage_path.read_text())
    radius = coverage_design["radius_envelope_rsun"] * RS_KM
    width = design["display_bin_s"]
    receipt = {"schema": "bastille-dual-radio-geometry-result-v1", "event_admission": "SKIP",
               "association": "SKIP", "design_sha256": digest(PINS),
               "inputs_sha256": pins, "source_radius_rsun": radius/RS_KM,
               "optical_window_input_sha256": digest(coverage_path),
               "source_sha256": digest(Path(__file__)), "display_bin_s": width,
               "clock": "Solar UTC Sun-centre display approximation only",
               "propagation": "vacuum geometry with receiver displacement bound",
               "windows": {}}
    if output.exists():
        raise FileExistsError(output)
    with TemporaryDirectory(dir=output.parent, prefix=".dual-radio-") as tmp:
        stage = Path(tmp)/"complete"
        stage.mkdir()
        table = stage/"radio-cells.csv"
        with table.open("w", newline="") as out:
            writer = csv.writer(out)
            writer.writerow(("window", "sun_reference_start_s_since_utc_midnight",
                             "bin_s", "channel_hz", "wind_sample_count", "wind_median_contrast_db",
                             "cassini_sample_count", "cassini_median_electric_psd_v2_m2_hz"))
            for name, epochs in coverage_design["source_windows_utc"].items():
                start, end = map(utc_seconds, epochs)
                bounds = window_delay(earth, cassini, wind_offsets, (start, end), radius)
                w = frequency_cells(sun_reference(wind_data, earth, start, end), start, end, width)
                c = frequency_cells(sun_reference(cassini_data, cassini, start, end), start, end, width)
                bands = {}
                # Joint coverage is evaluated on channel centres only. Native
                # response functions differ and no spectral resampling is used.
                for lower, upper in ((200000, 6000000), (2000000, 6000000)):
                    wf = {k: v for k, v in w.items() if lower<=k[1]<=upper}
                    cf = {k: v for k, v in c.items() if lower<=k[1]<=upper}
                    bands[f"{lower}_{upper}_hz"] = common_coverage(wf, cf)
                for i, hz in sorted(w.keys() | c.keys()):
                    if not 200000<=hz<=6000000:
                        continue
                    wa, ca = w.get((i, hz), []), c.get((i, hz), [])
                    writer.writerow((name, start+i*width, width, hz, len(wa),
                                     np.median(wa) if wa else None, len(ca),
                                     np.median(ca) if ca else None))
                receipt["windows"][name] = {"bounds": bounds, "display_coverage": bands}
        receipt["radio_cells_sha256"] = digest(table)
        (stage/"receipt.json").write_text(json.dumps(receipt, indent=2, allow_nan=False)+"\n")
        stage.rename(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("earth", "cassini", "pgse", "pgse_metadata", "rad1", "rad2", "cassini_samples"):
        parser.add_argument("--"+name.replace("_", "-"), type=Path, required=True)
    parser.add_argument("output", type=Path)
    args = vars(parser.parse_args())
    output = args.pop("output")
    run(args, output)
