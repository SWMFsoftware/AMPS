"""Compare C7 model exposure spectra with corrected GOES EPS archive tags."""

import argparse
from collections import Counter
import csv
from datetime import timedelta
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_goes_eps_timing import timing_receipt
from compare_decay import INTEGRAL, read_goes_integral
from compare_hourly_spectra import EPS_BANDS, checked_archive, fold, read_goes, utc_stamp
from run_tube_pilot import CLOCK, digest, utc


EXPOSURE = timedelta(minutes=5)
CHANNELS = tuple((key, low, None) for key, low in INTEGRAL.items()) + tuple(EPS_BANDS)
SIDE_COLUMNS = ("upstream_covered_s", "downstream_covered_s",
                "upstream_fluence_per_cm2_sr_MeV", "downstream_fluence_per_cm2_sr_MeV")


def spectra(path, clock, side_intervals=None):
    """Read UTC intervals, model coverage seconds, and mean intensity bins.

    C7 writes intensity per MeV and per cm² s sr, averaged over covered
    time. Keep partial exposure means for diagnostics. A bin from another
    grid or a missing bin would break conservative energy quadrature.
    """
    groups = {}
    partition = {}
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        side_fields = set(SIDE_COLUMNS).intersection(reader.fieldnames or ())
        if side_fields and side_fields != set(SIDE_COLUMNS):
            raise ValueError("incomplete shock-side exposure columns")
        for row in reader:
            start, stop = (clock + timedelta(seconds=float(row[k])) for k in ("start_s", "stop_s"))
            covered, a, b = (float(row[k]) for k in ("covered_s", "T_low_MeV", "T_high_MeV"))
            field = row["j_per_cm2_s_sr_MeV"]
            j = float(field) if field else None
            duration = (stop - start).total_seconds()
            if (not math.isfinite(covered) or not 0 <= covered <= duration + 1e-8 or
                    not 0 < duration <= EXPOSURE.total_seconds() or
                    not 0 < a < b < math.inf or
                    (covered > 0 and j is None) or
                    (j is not None and not 0 <= j < math.inf)):
                raise ValueError(f"invalid model interval or energy bin at {start}")
            if (start, stop) not in groups:
                groups[start, stop] = (covered, [])
            seconds, bins = groups[start, stop]
            if seconds != covered or (bins and a != bins[-1][1]):
                raise ValueError(f"mixed coverage or noncontiguous model energy bins at {start}")
            bins.append((a, b, j))
            if side_fields:
                up_time, down_time, up, down = (float(row[k]) for k in SIDE_COLUMNS)
                # The side fluences are time integrals [p/(cm² sr MeV)].
                # Their sum must return the combined intensity times
                # its covered seconds for each bin. GOES samples remain
                # complete exposures independent of this model partition.
                if (not all(0 <= x < math.inf for x in (up_time, down_time, up, down)) or
                        not math.isclose(up_time+down_time, covered, rel_tol=0, abs_tol=1e-8) or
                        (up_time == 0 and up != 0) or (down_time == 0 and down != 0) or
                        not math.isclose(up+down, (j or 0)*covered, rel_tol=1e-9, abs_tol=1e-250)):
                    raise ValueError(f"inconsistent shock-side exposure partition at {start}")
                times, up_bins, down_bins = partition.setdefault(
                    (start, stop), ((up_time, down_time), [], []))
                if times != (up_time, down_time):
                    raise ValueError(f"mixed shock-side exposure durations at {start}")
                up_bins.append((a, b, up))
                down_bins.append((a, b, down))
    if not groups:
        raise ValueError("the model exposure spectrum is empty")
    last = None
    reference_grid = tuple((a, b) for a, b, _ in next(iter(groups.values()))[1])
    for (start, stop), (_, bins) in groups.items():
        if ((last is not None and start < last) or
                tuple((a, b) for a, b, _ in bins) != reference_grid):
            raise ValueError("overlapping exposure rows or changed model energy coverage")
        last = stop
    if side_intervals is not None:
        side_intervals.update(partition)
    return groups


def channel_stop(bins, lower, upper):
    """Return the upper integration edge if the model spans this band."""
    model_lower, model_upper = bins[0][0], bins[-1][1]
    stop = model_upper if upper is None else upper
    return stop if model_lower <= lower < stop <= model_upper else None


def channel_values(covered, bins):
    # Idealized top hats over the native mean energy bins. An integral
    # starts at its stated threshold and ends at the upper model face.
    # EPS differential channels can overlap and are folded individually.
    return {key: (fold(bins, lo, hi) if covered and channel_stop(bins, lo, hi) is not None
                  else None) for key, lo, hi in CHANNELS}


def comparison(groups, obs, start, stop, tag_mode):
    """Join complete coincident exposures and retain missing/archive fills.

    A five-minute duration alone does not identify where the time tag
    falls in the exposure. In tags-only mode retain the native tags and
    omit model pairs. Otherwise derive windows with a documented offset
    and require exact coverage. No nearest-neighbor matching or gap fill.
    """
    offset = {"tags": None, "start": timedelta(), "midpoint": EXPOSURE / 2, "end": EXPOSURE}[tag_mode]
    model = {window: (covered, bins, channel_values(covered, bins))
             for window, (covered, bins) in groups.items()}
    for platform, table in obs.items():
        # The reporting bounds refer to native tags. Generate only the
        # expected five-minute grid and reject a tag that falls off it.
        times = (start + i * EXPOSURE for i in range((stop - start) // EXPOSURE))
        if any(start <= t < stop and (t-start) % EXPOSURE for t in table):
            raise ValueError(f"{platform} contains an off-grid tag in the report window")
        for tag in times:
            a = tag - offset if offset is not None else None
            b = a + EXPOSURE if a is not None else None
            covered, bins, values = model.get((a, b), (0., [], {}))
            full = (a, b) in model and abs(covered - EXPOSURE.total_seconds()) <= 1e-8
            row = table.get(tag)
            for key, lo, hi in CHANNELS:
                value = row[key] if row is not None else None
                observed_status = "missing_tag" if row is None else (
                    "archive_fill" if value is None else "available")
                # A valid time interval cannot substitute for absent
                # energy coverage. An unsupported band leaves its
                # observation available and cannot veto a supported band.
                fold_stop = channel_stop(bins, lo, hi) if bins else None
                if offset is None:
                    modeled_status = "tag_convention_unresolved"
                elif full:
                    modeled_status = "complete" if fold_stop is not None else "energy_uncovered"
                else:
                    modeled_status = "partial" if covered > 0 else "uncovered"
                yield {
                    "platform": platform, "native_tag_utc": utc_stamp(tag),
                    "start_utc": utc_stamp(a) if a is not None else None,
                    "stop_utc": utc_stamp(b) if b is not None else None,
                    "channel": key, "lower_MeV": lo, "upper_MeV": hi,
                    "model_fold_upper_MeV": fold_stop,
                    "units": "p/(cm^2 s sr MeV)" if hi is not None else "p/(cm^2 s sr)",
                    "observed": value, "observed_status": observed_status,
                    "model": values.get(key) if full else None, "model_status": modeled_status,
                    "model_covered_s": covered if offset is not None else None,
                }


def write_table(path, rows):
    writer = None
    count = 0
    with path.open("w", newline="") as stream:
        for row in rows:
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
            count += 1
    return count


def model_channel_table(model, sides):
    """Project each exposure and its optional shock-side fluences."""
    for (a, b), (covered, bins) in model.items():
        values = channel_values(covered, bins)
        for key, low, high in CHANNELS:
            fold_stop = channel_stop(bins, low, high)
            row = {"start_utc": utc_stamp(a), "stop_utc": utc_stamp(b), "covered_s": covered,
                   "channel": key, "value": values[key],
                   "model_fold_upper_MeV": fold_stop,
                   "units": "p/(cm^2 s sr MeV)" if high is not None else "p/(cm^2 s sr)"}
            if sides:
                (up_time, down_time), up_bins, down_bins = sides[a, b]
                # fold multiplies by the overlap width for integral
                # thresholds and returns a band mean for differential
                # channels. It is linear in the bin fluences.
                row.update(upstream_covered_s=up_time, downstream_covered_s=down_time,
                           upstream_fluence=fold(up_bins, low, high) if fold_stop is not None else None,
                           downstream_fluence=fold(down_bins, low, high) if fold_stop is not None else None,
                           fluence_units="p/(cm^2 sr MeV)" if high is not None else "p/(cm^2 sr)")
            yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spectrum", type=Path, help="C7 observer-exposures.csv")
    parser.add_argument("output", type=Path, help="new comparison directory")
    parser.add_argument("--observations", nargs=2, metavar=("MANIFEST", "SHA256"), required=True)
    parser.add_argument("--spectrum-sha256", required=True, help="SHA-256 from the model run receipt")
    parser.add_argument("--clock-utc", default=utc_stamp(CLOCK), help="model epoch for elapsed seconds")
    parser.add_argument("--start-utc", default="2000-07-14T09:00:00Z")
    parser.add_argument("--stop-utc", default="2000-07-14T18:00:00Z")
    parser.add_argument("--tag-mode", choices=("tags", "start", "midpoint", "end"), default="tags")
    parser.add_argument("--tag-evidence", help="documented timing convention for both supplied EPS files")
    parser.add_argument("--timing-assets", type=Path,
                        help="pinned NOAA one-minute byte ranges for the start-tag audit")
    args = parser.parse_args()
    if args.timing_assets and (args.tag_mode != "tags" or args.tag_evidence):
        parser.error("--timing-assets determines the convention and cannot be combined with manual timing")
    if args.tag_mode != "tags" and not args.tag_evidence:
        parser.error("--tag-evidence is required for exposure pairs")
    if digest(args.spectrum) != args.spectrum_sha256:
        parser.error("model spectrum SHA-256 mismatch")
    start, stop = utc(args.start_utc), utc(args.stop_utc)
    if stop <= start or any((t.minute % 5 or t.second or t.microsecond) for t in (start, stop)):
        parser.error("the report window must be aligned to five-minute UTC tags")
    files = checked_archive(Path(args.observations[0]), args.observations[1])
    audited_timing = timing_receipt(files, args.timing_assets) if args.timing_assets else None
    tag_mode = audited_timing["tag_mode"] if audited_timing else args.tag_mode
    obs = {}
    for suffix in ("08", "10"):
        platform = "GOES-" + suffix
        path = files[f"goes{suffix}-eps.csv"]
        integral = read_goes_integral(path, platform)
        diff = read_goes(path, EPS_BANDS, platform)
        if integral.keys() != diff.keys():
            raise ValueError(f"mismatched differential and integral tags for {platform}")
        obs[platform] = {t: {**values, **diff[t]} for t, values in integral.items()}
    sides = {}
    model = spectra(args.spectrum, utc(args.clock_utc), sides)

    # Publish the pair of CSVs and their receipt together. Keep projected
    # model intensities independent of whether the archive product can be
    # timed. Even a complete pair is nominal because the response is ideal.
    if args.output.exists():
        parser.error("output directory already exists")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="c7-stage-", dir=args.output.parent) as directory:
        staged = Path(directory) / "result"
        staged.mkdir()
        model_count = write_table(staged / "model-channels.csv", model_channel_table(model, sides))
        rows = list(comparison(model, obs, start, stop, tag_mode))
        write_table(staged / "goes.csv", rows)
        pairs = sum(r["observed"] is not None and r["model"] is not None for r in rows)
        _, bins = next(iter(model.values()))
        receipt = {
            "scope": "nominal EPS energy bands and integral thresholds",
            "integral_upper_edge": ("integrate to the recorded model upper energy only. "
                                    "The unrepresented tail has no bound here."),
            "validation": "SKIP", "tag_mode": tag_mode, "tag_evidence": args.tag_evidence,
            "audited_timing": audited_timing,
            "clock_utc": args.clock_utc, "model_spectrum_sha256": args.spectrum_sha256,
            "model_energy_support_MeV": [bins[0][0], bins[-1][1]],
            "model_exposures_straddling_shock": (
                sum(up > 0 and down > 0 for (up, down), _, _ in sides.values()) if sides else None),
            "observations_manifest_sha256": args.observations[1],
            "model_rows": model_count, "goes_rows": len(rows), "coincident_valid_pairs": pairs,
            "model_status_counts": dict(Counter(r["model_status"] for r in rows)),
            "output_sha256": {p.name: digest(p) for p in staged.iterdir()},
        }
        (staged / "result.json").write_text(json.dumps(receipt, indent=2, allow_nan=False)+"\n")
        staged.rename(args.output)
    print(json.dumps(receipt, allow_nan=False))


if __name__ == "__main__":
    main()
