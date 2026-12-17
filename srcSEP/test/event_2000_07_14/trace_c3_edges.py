"""Trace brightness edges without using a fitted shock or particle measurements.

The two derivative scales and threshold are descriptive detection settings.
Edge strength, relative brightness, and projected separation help compare
features between exposures. They do not identify a shock or material contact.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d, minimum_filter1d
from scipy.signal import find_peaks

from lasco_continuation import (ANNULUS_RSUN, CATALOG, SECTORS_DEG,
                                catalog_times, check_sequence,
                                difference_profile, read_image)
from lasco_rim_screen import DESIGN
from prepare_coronal_inputs import verify_asset
from prepare_event import digest, utc


IMAGES = Path(__file__).with_name("coronal_imaging_v2.json")
EARLY = ("35055395.fts", "35055396.fts")
SIGMA_PIXELS = (3., 6.)
GAUSSIAN_TRUNCATION = 3.
QUIET_RADIUS_RSUN = 2.
QUIET_QUANTILE = .99
MIN_QUIET_SAMPLES = 16
EDGE_MATCH_RSUN = .25
# Require separation across two complete edge-matching intervals. Adjacent
# peaks on either flank of one edge do not count as a double-rim candidate.
MIN_PAIR_SEPARATION_RSUN = 2*EDGE_MATCH_RSUN


def derivative(profile, spacing, sigma):
    """Return outward brightness drop [MSB/apparent R_sun] on complete stencils."""
    support = int(GAUSSIAN_TRUNCATION*sigma + .5)
    finite = np.isfinite(profile)
    complete = minimum_filter1d(finite.astype(np.uint8), 2*support+1,
                                mode="constant", cval=0).astype(bool)
    smoothed = gaussian_filter1d(np.where(finite, profile, 0.), sigma, order=1,
                                 mode="constant", truncate=GAUSSIAN_TRUNCATION)
    return np.where(complete, -smoothed/spacing, np.nan)


def inspect_profile(radius, running, fixed, quiet):
    """Require a positive edge at both scales and with both references."""
    spacing = radius[1]-radius[0]
    drops = []
    for sigma in SIGMA_PIXELS:
        quiet_drop = np.abs(derivative(quiet, spacing, sigma))
        for values in (running, fixed):
            d = derivative(values, spacing, sigma)
            peaks = find_peaks(np.where(np.isfinite(d), d, -np.inf))[0]
            retained = []
            for peak in peaks:
                if not np.isfinite(d[peak-1:peak+2]).all() or d[peak] <= 0:
                    continue
                # Compare the brightness just inside the edge. A negative
                # lobe of a running difference is not itself a bright rim.
                inner = values[max(0, peak-int(sigma)):peak]
                if inner.size < sigma or not np.isfinite(inner).all() or np.mean(inner) <= 0:
                    continue
                near = quiet_drop[np.abs(radius-radius[peak]) <= QUIET_RADIUS_RSUN]
                near = near[np.isfinite(near)]
                if near.size >= MIN_QUIET_SAMPLES and d[peak] > np.quantile(near, QUIET_QUANTILE):
                    retained.append((peak, float(np.mean(inner)), float(d[peak])))
            drops.append(retained)
    edges = []
    for i, brightness, strength in drops[1]:  # narrow-scale fixed reference
        if all(any(abs(radius[j]-radius[i]) <= EDGE_MATCH_RSUN for j, *_ in other)
               for other in (drops[0], drops[2], drops[3])):
            edges.append(dict(projected_rsun=float(radius[i]), inner_msb=brightness,
                              narrow_fixed_drop_msb_per_rsun=strength))
    pairs = []
    for i, inner in enumerate(edges):
        for outer in edges[i+1:]:
            separation = outer["projected_rsun"]-inner["projected_rsun"]
            if separation >= MIN_PAIR_SEPARATION_RSUN and inner["inner_msb"] > outer["inner_msb"]:
                pairs.append(dict(inner_rsun=inner["projected_rsun"], outer_rsun=outer["projected_rsun"],
                                  projected_separation_rsun=separation,
                                  outer_to_inner_brightness=outer["inner_msb"]/inner["inner_msb"]))
    return edges, pairs


def trace(packet, early, out):
    """Produce fit-independent optical measurements using only pinned inputs."""
    design = json.loads(DESIGN.read_text())
    earlier = json.loads(IMAGES.read_text())
    assets = {**{n: packet/n for n in design["files"]}, **{n: early/n for n in EARLY}}
    for name, path in assets.items():
        spec = design["files"].get(name, earlier["files"].get(name))
        verify_asset(path, spec)
    catalogue = catalog_times(packet/CATALOG)
    frames, intervening = check_sequence(catalogue, EARLY[0], [
        EARLY[1], design["pre_anchor"], *design["optical_sequence"]])
    quiet_name, ref_name = design["quiet_control"], design["fixed_reference"]
    ref, quiet = (read_image(assets[n], catalogue[n]) for n in (ref_name, quiet_name))
    images = [read_image(assets[n], catalogue[n]) for n in frames]
    grid_header = images[frames.index(design["optical_sequence"][0])][0]
    radius = np.arange(*ANNULUS_RSUN, float(grid_header["CDELT1"])/float(grid_header["RSUN"]))
    # PA increases north through east. The shared calibrated reader masks the
    # detector support vane and requires at least 80% common valid rays.
    quiet_profiles = [difference_profile(*quiet, *ref, radius, int(pa))[0] for pa in SECTORS_DEG]
    # Reusing the quiet difference as a candidate is a descriptive false-pick
    # check. It shares samples with the quiet threshold and has no tail area.
    null = [inspect_profile(radius, q, q, q) for q in quiet_profiles]
    records, fixed_arrays, run_arrays = [], [], []
    for frame, name in enumerate(frames):
        current = images[frame]
        past = images[frame-1] if frame else ref
        fixed = np.array([difference_profile(*ref, *current, radius, int(pa))[0] for pa in SECTORS_DEG])
        running = np.array([difference_profile(*past, *current, radius, int(pa))[0] for pa in SECTORS_DEG])
        sectors = []
        for pa, rp, fp, qp in zip(SECTORS_DEG, running, fixed, quiet_profiles):
            edges, pairs = inspect_profile(radius, rp, fp, qp)
            sectors.append(dict(pa_deg=int(pa), joint_samples=int((np.isfinite(rp)&np.isfinite(fp)).sum()),
                                edges=edges, bright_inner_pairs=pairs))
        records.append(dict(product=name, reception_utc=current[0]["DATE-OBS"]+"Z",
                            distinct_running_reference=bool(frame),
                            skipped_acquisition_ids=intervening[frame-1] if frame else None,
                            sectors=sectors))
        fixed_arrays.append(fixed)
        run_arrays.append(running)
    out.mkdir(parents=True, exist_ok=False)
    path = out/"independent-edge-profiles.npz"
    np.savez_compressed(path, radius_rsun=radius, position_angle_deg=SECTORS_DEG,
                        running_msb=run_arrays, fixed_msb=fixed_arrays,
                        quiet_msb=quiet_profiles)
    result = dict(schema="bastille-c3-independent-edges-v1",
                  clock="SOHO reception UTC", physical_association="SKIP",
                  geometry="projected radius only", sigma_pixels=SIGMA_PIXELS,
                  quiet_radius_rsun=QUIET_RADIUS_RSUN, quiet_quantile=QUIET_QUANTILE,
                  gaussian_truncation_sigma=GAUSSIAN_TRUNCATION,
                  match_rsun=EDGE_MATCH_RSUN, min_pair_separation_rsun=MIN_PAIR_SEPARATION_RSUN,
                  input_sha256={name:digest(p) for name,p in assets.items()},
                  source_sha256={p.name:digest(p) for p in (Path(__file__), DESIGN, IMAGES,
                                 Path(__file__).with_name("lasco_continuation.py"))},
                  profiles_sha256=digest(path),
                  quiet_control_edge_count=sum(len(e) for e,_ in null),
                  quiet_control_pair_count=sum(len(p) for _,p in null),
                  exposures=records)
    (out/"independent-edges.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", required=True, type=Path)
    parser.add_argument("--early", required=True, type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    trace(args.packet, args.early, args.output)


if __name__ == "__main__":
    main()
