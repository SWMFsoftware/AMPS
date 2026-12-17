"""Audit external MAS support and the separately reported Wind second burst."""

import argparse
from collections import defaultdict
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from urllib.parse import urlparse


HERE = Path(__file__).resolve().parent
PINS = HERE / "bastille_independent_reconstruction_v1.json"


def file_digest(path):
    """Produce a content digest for a bounded input or generated artifact."""
    return sha256(path.read_bytes()).hexdigest()


def catalog_urls(data):
    """Read a public BigBang listing as data. Never dispatch its URLs."""
    urls = data.splitlines()
    if not urls or len(urls) != len(set(urls)):
        raise ValueError("empty or duplicate entries in OpenSpace catalog")
    for url in urls:
        parsed = urlparse(url)
        if (parsed.scheme not in ("http", "https") or
                parsed.hostname != "liu-se.cdn.openspaceproject.com" or
                parsed.query or parsed.fragment):
            raise ValueError("unrecognized OpenSpace asset URL")
    return urls


def density_steps(data):
    """Require a rendering array and its dictionary at each listed step."""
    steps = defaultdict(set)
    for link in catalog_urls(data):
        match = re.fullmatch(r"mas_merged_step_(\d+)\.(dictionary|rawvolume)", link.rsplit("/", 1)[1])
        if not match:
            raise ValueError("invalid OpenSpace density product")
        steps[int(match[1])].add(match[2])
    if any(parts != {"dictionary", "rawvolume"} for parts in steps.values()):
        raise ValueError("unpaired OpenSpace density product")
    return sorted(steps)


def fieldline_times(data):
    """Keep per-frame published time labels, including unrepresented steps."""
    times = []
    for link in catalog_urls(data):
        match = re.fullmatch(r"(\d{4}-\d\d-\d\d)T(\d\d)-(\d\d)-(\d\d)-(\d{3})\.osfls",
                             link.rsplit("/", 1)[1])
        if not match:
            raise ValueError("invalid OpenSpace field-line time label")
        day, hour, minute, second, ms = match.groups()
        times.append(datetime.fromisoformat(f"{day}T{hour}:{minute}:{second}.{ms}+00:00"))
    if any(b <= a for a, b in zip(times, times[1:])):
        raise ValueError("nonmonotone OpenSpace field-line time labels")
    return times


def volume_metadata(data):
    """Read the Lua literal as text, never by evaluating remote code.

    The unit is a display label. The numeric limits specify render values,
    and provide neither a normalization map nor physical electron density.
    """
    def tuple_field(name):
        match = re.search(rf"\b{name}=\{{([+\-\d.Ee,]+)\}}", data)
        if not match:
            raise ValueError(f"missing descriptor {name}")
        values = [float(part) for part in match[1].split(",")]
        if len(values) != 3 or not all(map(math.isfinite, values)):
            raise ValueError(f"invalid descriptor {name}")
        return values

    def quoted_field(name):
        match = re.search(rf'\b{name}="([^"]+)"', data)
        if not match:
            raise ValueError(f"missing descriptor {name}")
        return match[1]

    dims = tuple_field("Dimensions")
    low, high = tuple_field("LowerDomainBound"), tuple_field("UpperDomainBound")
    if (not all(d.is_integer() and d > 1 for d in dims) or
            not all(a < b for a, b in zip(low, high)) or not 0 < low[0]):
        raise ValueError("invalid OpenSpace grid bounds")
    time_label = datetime.fromisoformat(quoted_field("Time")).replace(tzinfo=timezone.utc)
    return {"time": time_label.isoformat(), "dimensions": [int(v) for v in dims],
            "lower_spherical_bounds": low, "upper_spherical_bounds": high,
            "display_units": quoted_field("VisUnit")}


def stat_parameters(data):
    """Decode the public report's JSON-like parameter object as text."""
    prefix, suffix = "var inputParams = ", ";"
    data = data.strip()
    if not (data.startswith(prefix) and data.endswith(suffix)):
        raise ValueError("unknown CCMC STAT parameter syntax")
    fields = json.loads(re.sub(r",\s*}", "}", data[len(prefix):-len(suffix)]))
    return {key: fields[key] for key in ("mas_name", "mas_cr_ut", "mas_res",
                                           "eprem_pre_eruption_duration",
                                           "eprem_num_rows_per_face", "eprem_r1")}


def archive_coverage(raw, design):
    """Inspect lineage and time/radius reach without regarding it as a provider."""
    for name, pin in design["files"].items():
        if file_digest(raw / name) != pin["sha256"]:
            raise ValueError(f"input hash mismatch: {name}")
    for name, ident, asset in (("density", "bastille_day_mas_density", "density_volume"),
                               ("fieldlines", "bastille_day_mas_fieldlines", "fieldlines")):
        spec = (raw / f"bday-{asset}.asset").read_text()
        if f'Identifier = "{ident}"' not in spec or "Version = 1" not in spec:
            raise ValueError(f"unrecognized OpenSpace {name} version")
    steps = density_steps((raw / "bastille_day_mas_density.txt").read_text())
    times = fieldline_times((raw / "bastille_day_mas_fieldlines.txt").read_text())
    descriptors = {step: volume_metadata((raw / f"bday-volume-{step}.dictionary").read_text())
                   for step in (steps[0], design["pre_join_descriptor_step"], steps[-1])}
    for step, desc in descriptors.items():
        if datetime.fromisoformat(desc["time"]) != times[step-1]:
            raise ValueError(f"density and geometry clocks differ at published step {step}")
    runs = {name: stat_parameters((raw / f"bday-cme20000714_{name}-params.js").read_text())
            for name in ("v5", "v173_report")}
    if runs["v5"]["mas_name"] != runs["v173_report"]["mas_name"]:
        raise ValueError("CCMC runs name different parent MAS inputs")
    end, join = (datetime.fromisoformat(design[f"pilot_{key}_solar_utc"]) for key in ("end", "join"))
    available_end = datetime.fromisoformat(descriptors[steps[-1]]["time"])
    if end <= join:
        raise ValueError("invalid pilot time interval")
    # These subtractions compare published labels without realigning a model
    # clock to any observation. The visualization omits physical variables
    # even on its overlap. Label overlap cannot establish an MHD history.
    return {"ccmc_stat_input_metadata": runs, "density_render_step_count": len(steps),
            "missing_render_steps_within_catalog": sorted(set(range(steps[0], steps[-1]+1))-set(steps)),
            "fieldline_frame_count": len(times), "first_frame_label": times[0].isoformat(),
            "last_frame_label": times[-1].isoformat(), "sampled_descriptors": descriptors,
            "pilot_join_apex_Rsun": design["pilot_join_apex_Rsun"],
            "pilot_common_clock_shortfall_at_end_s": (end - available_end).total_seconds(),
            "pilot_common_clock_overlap_after_join_s":
                max(0.0, (min(end,available_end)-join).total_seconds()),
            "pilot_join_apex_outside_sampled_density_domain":
                design["pilot_join_apex_Rsun"] > descriptors[steps[-1]]["upper_spherical_bounds"][0],
            "physical_admission": "SKIP",
            "missing": ["parent volume", "physical density normalization", "pressure or total energy",
                        "three-component flow and magnetic field", "trajectory/contact support",
                        "complete time span", "verified geometry and clock mapping"]}


def density_range_cm3(frequencies_hz, harmonic):
    """Invert the cold-electron plasma relation for a single emission mode."""
    if (harmonic not in (1, 2) or len(frequencies_hz) != 2 or
            not 0. < frequencies_hz[0] <= frequencies_hz[1] < math.inf):
        raise ValueError("invalid plasma frequency bracket or harmonic")
    return [(f / (8980.0 * harmonic))**2 for f in frequencies_hz]


def select_time_bins(time_ns, value, start_ns, width_s, count):
    """Group native receive times in half-open UTC cells, without filling gaps."""
    width_ns = width_s * 1_000_000_000
    groups = [[] for _ in range(count)]
    for t, v in zip(time_ns, value):
        index = (int(t)-start_ns)//width_ns
        if 0 <= index < count:
            groups[index].append(float(v))
    return groups


def radio_description(raw, output, radio_design):
    """Rebin true RAD2 readings around the second burst at native frequencies.

    The published 6-to-2 MHz range applies to a reported distinct burst.
    No peak statistic here estimates its drift, significance or source.
    """
    import numpy as np
    from prepare_radio_ips import read_cdf, unique_samples

    source = raw / radio_design["product"]
    if file_digest(source) != radio_design["sha256"]:
        raise ValueError("RAD2 input hash mismatch")
    freqs, time, seq, psd, bg, good, metadata = read_cdf(source, "RAD2")
    # The Level 2 reducer supplies corrected receive-clock offsets relative
    # to July 14 00:00 UTC. Contrast is 10 log10 of S antenna PSD divided by
    # its file background. This is neither flux density nor calibrated gain.
    start_s = radio_design["start_s_since_14_jul"]
    span_s = radio_design["piece_s"]
    lower, upper = radio_design["reported_frequency_Hz"]
    receipt = {}
    for width_s in radio_design["time_bin_s"]:
        points = [[], [], []]
        samples = [0, 0, 0]
        bins_per_piece = span_s // width_s
        if bins_per_piece*width_s != span_s:
            raise ValueError("diagnostic bins must tile equal comparison intervals")
        path = output / f"rad2-{width_s:03d}s.csv"
        with path.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("receive_start_s_since_14_jul", "duration_s", "frequency_Hz",
                             "valid_samples", "median_contrast_dB", "p90_contrast_dB"))
            for channel in np.flatnonzero((freqs>=lower)&(freqs<=upper)):
                valid = good[:,channel]
                t, reading = unique_samples(time[valid,channel], seq[valid,channel], psd[valid,channel])
                contrast = 10*np.log10(reading.astype(np.float64)/bg[channel])
                groups = select_time_bins(t, contrast, start_s*10**9, width_s, 3*bins_per_piece)
                for j, group in enumerate(groups):
                    middle = float(np.median(group)) if group else None
                    peak = float(np.quantile(group, .9)) if group else None
                    piece = j//bins_per_piece
                    if group:
                        points[piece].append(middle)
                        samples[piece] += len(group)
                    writer.writerow((start_s+j*width_s,width_s,int(freqs[channel]),len(group),
                                     middle,peak))
        receipt[str(width_s)] = {
            "populated_frequency_time_cells": [len(group) for group in points],
            "per_cell_median_dB_p90": [float(np.quantile(group,.9)) if group else None
                                       for group in points],
            "valid_samples": samples,
            "csv_sha256": file_digest(path)}
    return {"native_file": metadata["file"], "start_s_since_14_jul_utc": start_s,
            "piece_s": span_s, "piece_order": ["before", "reported_second_burst", "after"],
            "published_6_to_2_MHz_electron_density_range_cm3":
                {str(h):density_range_cm3((lower,upper),h) for h in (1,2)},
            "windows":receipt, "first_shock_association":"SKIP"}


def run(raw, radio_raw, output):
    """Publish only a fully validated and complete diagnostic archive."""
    design=json.loads(PINS.read_text())
    result = {"design_sha256":file_digest(PINS), "inputs":design["files"],
              "script_sha256":file_digest(Path(__file__)), "archive":archive_coverage(raw,design)}
    if output.exists():
        raise FileExistsError(output)
    with TemporaryDirectory(dir=output.parent,prefix=".independent-reconstruction-") as temp:
        staging = Path(temp)/"complete"
        staging.mkdir()
        result["second_burst"] = radio_description(radio_raw, staging, design["rad2"])
        result["rad2_input"] = design["rad2"]
        (staging/"receipt.json").write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
        staging.rename(output)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw",type=Path,help="pinned OpenSpace and CCMC text inputs")
    parser.add_argument("radio_raw",type=Path,help="pinned native Wind/WAVES RAD2 input")
    parser.add_argument("output",type=Path,help="new output folder inside an existing parent")
    args=parser.parse_args()
    run(args.raw,args.radio_raw,args.output)


if __name__ == "__main__":
    main()
