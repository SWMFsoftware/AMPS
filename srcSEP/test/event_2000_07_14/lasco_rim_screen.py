"""Screen alternative continuations of the Bastille Day LASCO white-light rims."""

import argparse
from datetime import datetime, timedelta, timezone
import json
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.signal import find_peaks

from lasco_continuation import ANNULUS_RSUN, CATALOG, catalog_times, check_sequence
from lasco_continuation import difference_profile, read_image
from prepare_coronal_inputs import acquire, verify_asset
from prepare_event import digest, utc


DESIGN = Path(__file__).with_name("coronal_lasco_rim_screen_v1.json")
REFERENCE = datetime(2000, 7, 14, 9, 55, tzinfo=timezone.utc)
RSUN_M = 695_700_000.0
LIGHT_M_S = 299_792_458.0
ARCSEC_TO_RAD = np.pi/(180.*3600.)
PAS = np.arange(240.,301.,10.)
WINDOWS = (4, 8)
GRID_STEP_RSUN = .025


class Features(NamedTuple):
    index: np.ndarray
    drop: np.ndarray
    valid: np.ndarray


def extract_peaks(profile, width, positive=True):
    """Find local maxima of the drop across a radial stencil in MSB."""
    stencil = np.lib.stride_tricks.sliding_window_view(profile, 2*width+1)
    complete = np.all(np.isfinite(stencil), axis=1)
    values = (np.median(stencil[:, :width], axis=1) -
              np.median(stencil[:, width+1:], axis=1))
    drop = np.full(len(profile), np.nan)
    drop[width:-width] = np.where(complete, values, np.nan)
    # Missing samples cannot create a one-sided extremum. A positive edge
    # in event differences also requires a positive residual at its centre.
    peaks, _ = find_peaks(np.nan_to_num(drop, nan=-np.inf), height=0.)
    peaks = peaks[np.isfinite(drop[peaks-1]) & np.isfinite(drop[peaks+1])]
    if positive:
        peaks = peaks[(profile[peaks] > 0.) & (drop[peaks] > 0.)]
    return Features(peaks, drop[peaks], drop)


def edge_radii(radius, running, fixed, quiet, width, allowance):
    """Retain all positive running peaks with quiet and fixed-reference support."""
    r, f = (extract_peaks(values, width) for values in (running, fixed))
    # Use the 95th percentile of the absolute quiet stencil differences
    # within 2 solar radii as an empirical noise scale. This is a descriptive
    # screen for artifacts. Adjacent samples share pixels and the quiet
    # difference is a single pair, so the percentile has no confidence meaning.
    control = extract_peaks(quiet, width, positive=False).valid
    retained = []
    for index, drop in zip(r.index, r.drop):
        close = np.abs(radius - radius[index]) <= 2.
        local_quiet = np.abs(control[close & np.isfinite(control)])
        if local_quiet.size < 2*width+1:
            continue
        floor = np.quantile(local_quiet, .95)
        if drop > floor and np.any((np.abs(radius[f.index] - radius[index]) <= allowance) &
                                   (f.drop > floor)):
            retained.append(index)
    return radius[retained], radius[r.index]


def project_cap(apex_rsun, direction, width, pa, observer_hci_m, apparent_sun_arcsec):
    """Project the leading spherical-cap tangent into the native C3 TAN grid.

    The state vector uses the original fit's HCI axes. Return a detector
    radius in apparent solar radii and a tangent point in physical solar
    radii. These are distinct quantities and neither is the cap apex.
    """
    observer = np.asarray(observer_hci_m)/RSUN_M
    distance = np.linalg.norm(observer)
    radial = observer/distance
    north = np.array([0., 0., 1.]) - radial[2]*radial
    north /= np.linalg.norm(north)
    east = -np.cross(north, radial)
    psi = np.deg2rad(pa)[:, None]
    ray = np.cos(psi)*north + np.sin(psi)*east
    across = -np.sin(psi)*north + np.cos(psi)*east
    sine = np.sin(np.deg2rad(width))
    apex = np.asarray(apex_rsun)
    center = apex[:, None]*np.asarray(direction)/(1.+sine)
    sphere = sine*apex/(1.+sine)
    # Intersect the sphere with each observer/PA plane. The larger of the
    # two angular tangent roots is the candidate outer edge.
    l = distance - center@radial
    b = center@ray.T
    side2 = sphere[:, None]**2 - (center@across.T)**2
    distance2 = b**2 + l[:, None]**2
    valid = (side2 >= 0.) & (side2 < distance2) & (l[:, None] > 0.)
    sine_alpha = np.sqrt(np.divide(np.where(valid, side2, 0.), distance2,
                                  where=distance2 > 0., out=np.zeros_like(side2)))
    elongation = np.arctan2(b, l[:, None]) + np.arcsin(sine_alpha)
    sight = -np.cos(elongation)[..., None]*radial + np.sin(elongation)[..., None]*ray
    along = np.sum(sight*(center[:, None, :]-observer), axis=-1)
    tangent = observer + along[..., None]*sight
    leading = np.sum(tangent*(tangent-center[:, None, :]), axis=-1)
    valid &= (elongation > 0.) & (elongation < np.pi/2.) & (along > 0.) & (leading >= 0.)
    return (np.where(valid, np.tan(elongation)/(apparent_sun_arcsec*ARCSEC_TO_RAD), np.nan),
            np.where(valid[..., None], tangent, np.nan))


def fit_sweep(predicted, edges, allowance):
    """Fit even-layout sectors, then check a contiguous held-out neighbour."""
    # Here 240, 260, 280 and 300 degrees constrain each new apex.
    # 250, 270 and 290 degrees are confirmation sectors. They share the
    # exposure and some interpolation pixels, so this is a shape check.
    matched = np.column_stack([
        np.any(np.abs(predicted[:, i, None] - candidates) <= allowance, axis=1)
        for i, candidates in enumerate(edges)
    ])
    fit = (matched[:, :-2:2] & matched[:, 2::2])
    validation = fit & matched[:, 1::2]
    return fit.any(axis=1), validation.any(axis=1), matched


def runs(mask):
    """Inclusive grid indices belonging to each contiguous accepted interval."""
    delta = np.diff(np.r_[False, mask, False].astype(int))
    return list(zip(np.flatnonzero(delta == 1), np.flatnonzero(delta == -1)-1))


def read_soho(path):
    """Read checked geometric Horizons vectors, with a closed prediction domain."""
    header, payload = path.read_text().split("$$SOE")
    required = ("SOHO (spacecraft) (-21)", "Sun (10)", "Output units    : KM-S",
                "Reference frame : ICRF", "Output type     : GEOMETRIC cartesian states",
                "Calendar Date (UT")
    if any(key not in header for key in required):
        raise ValueError("SOHO vector identity, origin, time scale or units disagree")
    lines = payload.split("$$EOE")[0].strip().splitlines()
    fields = [line.split(",") for line in lines]
    times = [(datetime.strptime(r[1].strip(), "A.D. %Y-%b-%d %H:%M:%S.%f")
              .replace(tzinfo=timezone.utc) - REFERENCE).total_seconds() for r in fields]
    positions = 1000.*np.asarray([[float(v) for v in r[2:5]] for r in fields])
    if (not times or times[0] != 0. or not np.all(np.diff(times) == 60.) or
            not np.all(np.isfinite(positions))):
        raise ValueError("SOHO ephemeris needs one-minute support from the fit origin")
    return np.asarray(times), positions


def exposure_geometry(reception, table, rotation):
    """Return HCI metres and seconds on the approximate solar clock."""
    # The archive UTC parser returns a naive datetime. Attach its
    # documented UTC zone before subtracting an absolute reference.
    received = utc(reception).replace(tzinfo=timezone.utc)
    elapsed = (received-REFERENCE).total_seconds()
    stamps, vectors = table
    if not stamps[0] <= elapsed <= stamps[-1]:
        raise ValueError("SOHO reception falls outside the geometric ephemeris")
    observer = rotation@np.array([np.interp(elapsed, stamps, v) for v in vectors.T])
    delay = np.linalg.norm(observer)/LIGHT_M_S
    return observer, elapsed-delay


def sweep_case(case, observer, sun_arcsec, radius, edges, tolerance):
    """Return all morphologically supported apex intervals, including ties."""
    # A diagnostic grid extends outward from the old apex. Report sampled
    # intervals, without inventing a confidence region between sample centres.
    # An 80 R_sun apex ceiling lies beyond the supported 26 R_sun detector
    # radius for the retained angles and initial fixed-shape family.
    start = case["apex_rsun"][-1]
    a = np.arange(np.floor(start/GRID_STEP_RSUN)+1, 80/GRID_STEP_RSUN+1)*GRID_STEP_RSUN
    projected, tangent = project_cap(a, case["direction_hci"], case["width_deg"],
                                     PAS, observer, sun_arcsec)
    projected[(projected < radius[0]) | (projected > radius[-1])] = np.nan
    # The same apex must be stable to both radial stencil choices.
    results = [fit_sweep(projected, edges[width], tolerance) for width in WINDOWS]
    fit = np.logical_and.reduce([r[0] for r in results])
    matched = results[0][2] & results[1][2]
    accepted = (matched[:, :-2:2] & matched[:, 1::2] & matched[:, 2::2]).any(axis=1)
    if np.count_nonzero(np.isfinite(projected[-1])) >= 3:
        raise ValueError(f"apex search ceiling fails to cover measurable rims in {case['case']}")
    intervals = []
    for lo, hi in runs(accepted):
        good = matched[lo:hi+1]
        points = tangent[lo:hi+1][good]
        # Relative to reception minus Sun-centre light time, a nearer optical
        # tangent emitted later. This is a conditional projection correction
        # and does not fix the actual emission depth of the measured plasma.
        shift = (np.linalg.norm(observer) - np.linalg.norm(points*RSUN_M - observer, axis=1))/LIGHT_M_S
        intervals.append(dict(apex_Rsun=[float(a[lo]),float(a[hi])],
                              matched_pa_deg=PAS[good.any(axis=0)].tolist(),
                              tangent_solar_clock_offset_s=[float(shift.min()),float(shift.max())]))
    return dict(case=case["case"], last_fit_apex_Rsun=start,
                fit_grid_count=int(fit.sum()), supported_grid_count=int(accepted.sum()),
                candidate_intervals=intervals)


def order_check(scenarios, epochs):
    """Find the farthest contiguous observation-ordered expanding prefixes.

    Under the sole condition of increasing apex radius, retaining the
    smallest reachable radius suffices for existence of a path to the next
    frame. This is a consistency screen on a sampled radius grid. It has
    neither a speed constraint nor an optical association across frames.
    """
    receipt = []
    for case in scenarios:
        lower = case["apex_rsun"][-1]
        path = []
        for new in epochs:
            result = next(row for row in new["conditional_fits"] if row["case"] == case["case"])
            lower_index = round(lower/GRID_STEP_RSUN)
            # The first lower bound is the nonsampled original apex. Use
            # floor there and exact grid indices for candidates thereafter.
            if not path:
                lower_index = int(np.floor(lower/GRID_STEP_RSUN))
            intervals = [interval["apex_Rsun"] for interval in result["candidate_intervals"]]
            viable = [max(round(a/GRID_STEP_RSUN), lower_index+1)
                      for a,b in intervals if round(b/GRID_STEP_RSUN) > lower_index]
            if not viable:
                break
            lower = min(viable)*GRID_STEP_RSUN
            path.append(dict(reception_utc=new["reception_utc"], smallest_apex_Rsun=lower))
        receipt.append(dict(case=case["case"], ordered_frames=len(path), smallest_ordered_path=path))
    return receipt


def screen(packet, fit_path, soho_path, out_dir):
    """Read only catalogue, optical and geometry inputs and report no new knots."""
    pin = json.loads(DESIGN.read_text())
    for name, spec in pin["files"].items():
        verify_asset(packet/name, spec)
    if digest(fit_path) != pin["prefix_fit_sha256"] or digest(soho_path) != pin["soho_sha256"]:
        raise ValueError("prefix fit or extended Horizons state differs from the pinned release")
    fit = json.loads(fit_path.read_text())
    catalog = catalog_times(packet/CATALOG)
    sequence, gaps = check_sequence(catalog, pin["pre_anchor"], pin["optical_sequence"])
    ref, quiet = pin["fixed_reference"], pin["quiet_control"]
    if not utc(catalog[quiet]) < utc(catalog[ref]) < utc("2000-07-14T10:03:00Z"):
        raise ValueError("both quiet-control images must precede the event")
    ref_header, reference = read_image(packet/ref, catalog[ref])
    quiet_header, quiet_pixels = read_image(packet/quiet, catalog[quiet])
    headers, images = zip(*(read_image(packet/f, catalog[f]) for f in sequence))
    if utc(headers[1]["DATE-OBS"]+"Z") != utc(fit["times_reception_utc"][-1]):
        raise ValueError("first scored profile needs the original final fit knot")
    dr = float(headers[1]["CDELT1"])/float(headers[1]["RSUN"])
    radius = np.arange(*ANNULUS_RSUN, dr)
    # Allow the narrow stencil width in radial samples for differences
    # between both difference images and projected rim alignment.
    tolerance = WINDOWS[0]*dr
    quiet_profiles = [difference_profile(quiet_header, quiet_pixels, ref_header, reference, radius, pa)[0]
                      for pa in PAS]
    soho = read_soho(soho_path)
    rot = np.asarray(fit["rotation_hci_from_icrf"])
    results, running_profiles, fixed_profiles = [], [], []
    for i in range(1,len(headers)):
        hdr, current = headers[i], images[i]
        observer, source_s = exposure_geometry(hdr["DATE-OBS"]+"Z", soho, rot)
        received = utc(hdr["DATE-OBS"]+"Z").replace(tzinfo=timezone.utc)
        comparison = ((headers[i-1],images[i-1]),(ref_header,reference))
        running, fixed = [[difference_profile(h, pixels, hdr, current, radius, pa)[0]
                           for pa in PAS] for h, pixels in comparison]
        running_profiles.append(running)
        fixed_profiles.append(fixed)
        edges, records = {}, {}
        for width in WINDOWS:
            candidates = [edge_radii(radius, r, f, q, width, tolerance)
                          for r, f, q in zip(running, fixed, quiet_profiles)]
            edges[width] = [selected for selected,_ in candidates]
            records[width] = [dict(pa_deg=pa, running_candidates_Rsun=raw.tolist(),
                                   cross_checked_Rsun=selected.tolist())
                             for pa,(selected,raw) in zip(PAS,candidates)]
        row = dict(product=sequence[i], reception_utc=received.isoformat(),
                   approximate_solar_utc=(REFERENCE+timedelta(seconds=source_s)).isoformat(),
                   solar_elapsed_s=source_s, soho_position_hci_m=observer.tolist(),
                   intervening_sequence_ids=gaps[i-1], edges_by_window=records)
        if i > 1:
            row["conditional_fits"] = [
                sweep_case(case, observer, float(hdr["RSUN"]), radius, edges, tolerance)
                for case in fit["fits"]]
        else:
            anchor = []
            for case in fit["fits"]:
                projected, _ = project_cap([case["apex_rsun"][-1]], case["direction_hci"],
                                           case["width_deg"], PAS, observer, float(hdr["RSUN"]))
                agree = fit_sweep(projected, edges[4], tolerance)[2] & fit_sweep(
                    projected, edges[8], tolerance)[2]
                anchor.append(dict(case=case["case"], shared_pa_deg=PAS[agree[0]].tolist(),
                                   same_triplet_screen=bool(np.any(
                                       agree[:, :-2:2] & agree[:, 1::2] & agree[:, 2::2]))))
            row["frozen_anchor_check"] = anchor
        results.append(row)
    report = dict(schema="bastille-c3-rim-screen-v1", feature_association="SKIP",
                  physical_continuation_admission="SKIP",
                  scope="conditional white-light rim geometry and shape replication without SEP inputs",
                  clock_origin_utc=fit["reference_utc"], radial_sample_Rsun=dr,
                  comparison_allowance_Rsun=tolerance, apex_grid_step_Rsun=GRID_STEP_RSUN,
                  inputs=pin, design_sha256=digest(DESIGN), script_sha256=digest(Path(__file__)),
                  reduction_sha256=digest(Path(__file__).with_name("lasco_continuation.py")),
                  fixed_reference=ref, quiet_control=quiet, epochs=results,
                  contiguous_order_check=order_check(fit["fits"], results[1:]))
    out_dir.mkdir(parents=True, exist_ok=False)
    product = out_dir/"c3-west-profiles.npz"
    np.savez_compressed(product, radius_Rsun=radius, pa_deg=PAS,
                        running_delta_msb=running_profiles, fixed_delta_msb=fixed_profiles,
                        quiet_delta_msb=quiet_profiles)
    report["profile_product_sha256"] = digest(product)
    (out_dir/"rim-screen.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", type=Path, required=True)
    parser.add_argument("--fits", type=Path, required=True)
    parser.add_argument("--soho", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true", help="fetch the pinned C3 catalogue and frames")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.fetch:
        acquire(args.packet, json.loads(DESIGN.read_text())["files"])
    screen(args.packet, args.fits, args.soho, args.output)


if __name__ == "__main__":
    main()
