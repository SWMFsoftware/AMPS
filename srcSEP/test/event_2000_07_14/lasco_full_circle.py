"""Screen full-circle LASCO C3 edges with unchanged cap geometry and optical controls."""

import argparse
import json
from pathlib import Path

import numpy as np

import lasco_rim_screen as west
from lasco_continuation import ANNULUS_RSUN, CATALOG, catalog_times, check_sequence
from lasco_continuation import difference_profile, read_image
from prepare_coronal_inputs import acquire, verify_asset
from prepare_event import digest, utc


DESIGN = Path(__file__).with_name("coronal_lasco_full_circle_v1.json")
PA = np.arange(0.,360.,10.)
W_COLS = np.isin(PA, west.PAS)
W_CENTRES = np.isin(PA,[250.,270.,290.])
# A flank centre plus or minus one sector must be outside the seven west
# sectors. Enforce actual non-overlap in the geometrical triplet calculation.
F_CENTRES = (PA <= 220.) | (PA >= 320.)
WINDOW_WIDTHS = west.WINDOWS
SHIFT_CASES_RSUN = (-2., 2.)


def angular_groups(match):
    """Return periodic triplets, disjoint pairs, and joint west/flank groups."""
    centres = match & np.roll(match, 1, axis=1) & np.roll(match, -1, axis=1)
    # Any two triplet centres three or more indices apart in BOTH circular
    # directions have disjoint sector footprints. This is a coverage
    # diagnostic. It does not assert independent pixels or probabilities.
    pair = np.zeros(len(match),dtype=bool)
    for offset in range(3,len(PA)-2):
        pair |= np.any(centres & np.roll(centres, offset, axis=1),axis=1)
    bridge = centres[:,W_CENTRES].any(axis=1) & centres[:,F_CENTRES].any(axis=1)
    return centres, pair, bridge


def masked_match(projected, edges, radius, stencil_support, allowance):
    """Evaluate two-width edge agreement at native valid profile locations."""
    # Check the nearest native radial sample [apparent R_sun] before matching
    # a candidate. A gap or occulted ray cannot be repaired by a nearby rim.
    extent = (projected >= radius[0]) & (projected <= radius[-1])
    index = np.rint((np.where(extent, projected, radius[0])-radius[0])
                    /(radius[1]-radius[0])).astype(int)
    visible = extent & stencil_support[np.arange(projected.shape[1]), index]
    match = visible.copy()
    for width in WINDOW_WIDTHS:
        for i,peaks in enumerate(edges[width]):
            match[:,i] &= np.any(np.abs(projected[:,i,None]-peaks) <= allowance,axis=1)
    return visible, match


def profile_bundle(old_h, old, new_h, new, radius):
    """Calculate MSB profiles with the inherited coverage and detector masks."""
    values = [difference_profile(old_h, old, new_h, new, radius, pa) for pa in PA]
    return tuple(np.moveaxis(values, 1, 0))


def derive_edges(radius, running, fixed, noise, allowance):
    edges = {}
    finite = np.ones_like(running,dtype=bool)
    for width in WINDOW_WIDTHS:
        edges[width] = [west.edge_radii(radius,r,f,q,width,allowance)[0]
                        for r,f,q in zip(running,fixed,noise)]
        # Image acceptance comes from complete running AND fixed stencils.
        # Availability of the pre-event scale is also required for a pick.
        for i,(r,f,q) in enumerate(zip(running,fixed,noise)):
            for profile in (r,f,q):
                finite[i] &= np.isfinite(west.extract_peaks(profile,width).valid)
    return edges, finite


def interval_rows(grid, mask):
    return [dict(apex_Rsun=[float(grid[i]),float(grid[j])]) for i,j in west.runs(mask)]


def screen_geometry(projected, radius, edges, support, allowance, grid):
    """Summarize masked aperture before measuring candidate coincidences."""
    visible, match = masked_match(projected, edges, radius, support, allowance)
    mask_centres, mask_two, _ = angular_groups(visible)
    centres, pair, bridge = angular_groups(match)
    any_arc = centres.any(axis=1)
    count = np.count_nonzero
    # The full-circle scan uses both staggerings. Carry every angular
    # centre and radius through the receipt. They are not independent trials.
    return dict(geometric_triplet_grid_count=int(count(mask_centres.any(axis=1))),
                geometric_two_arc_grid_count=int(count(mask_two)),
                triplet_grid_count=int(count(any_arc)), disjoint_arc_grid_count=int(count(pair)),
                west_and_flank_grid_count=int(count(bridge)),
                maximum_triplet_centres=int(count(centres,axis=1).max()),
                maximum_matched_sectors=int(count(match,axis=1).max()),
                triplet_intervals=interval_rows(grid,any_arc),
                disjoint_arc_intervals=interval_rows(grid,pair),
                west_and_flank_intervals=interval_rows(grid,bridge),
                supported_centres_deg=PA[centres.any(axis=0)].tolist(),
                ceiling_has_triplet=bool(mask_centres[-1].any()))


def frozen_apex_grid(initial, observer):
    # Scan the leading cap fully inside the observer sphere. The ceiling
    # is reported if it limits the diagnostic. Near this ceiling a fitted
    # arc would require a separate physical speed/depth analysis.
    h = west.GRID_STEP_RSUN
    lower = int(np.floor(initial/h))+1
    upper = int(np.floor(.98*np.linalg.norm(observer)/(west.RSUN_M*h)))
    return h*np.arange(lower,upper+1)


def project_scenarios(cases, observer, angle, radius, edges, valid, control, allowance, initial=None):
    results = []
    for case in cases:
        grid = (frozen_apex_grid(case["apex_rsun"][-1],observer) if initial is None
                else np.array([case["apex_rsun"][initial]]))
        projected, _ = west.project_cap(grid, case["direction_hci"],case["width_deg"],
                                        PA,observer,angle)
        result = screen_geometry(projected,radius,edges,valid,allowance,grid)
        result["case"] = case["case"]
        result["tested_apex_Rsun"] = [float(grid[0]),float(grid[-1])]
        result["controls"] = {
            "quiet_four_exposure": screen_geometry(projected,radius,*control,allowance,grid)}
        for shift in SHIFT_CASES_RSUN:
            # Displace ALL theoretical projected radii while preserving
            # their angular shape and taking the shifted validity masks.
            result["controls"][f"radial_shift_{shift:+g}_Rsun"] = screen_geometry(
                projected+shift,radius,edges,valid,allowance,grid)
        if initial is None:
            # Re-run the previous west-only algorithm on exactly its grid
            # and without any extra projected-centre validity restriction.
            # It is a positive regression reference for changed scan scope.
            w = west.sweep_case(case,observer,angle,radius,
                                {w:[e for e,k in zip(edges[w],W_COLS) if k]
                                 for w in WINDOW_WIDTHS},allowance)
            result["west_v1_candidate_intervals"] = w["candidate_intervals"]
        results.append(result)
    return results


def track_order(cases, accepted_epochs):
    """Test whether ordered candidates exist for every contiguous frame."""
    result = {}
    for key in ("triplet","disjoint_arc","west_and_flank"):
        epochs = [{"reception_utc":row["reception_utc"],
                   "conditional_fits":[{"case":res["case"],
                                        "candidate_intervals":res[key+"_intervals"]}
                                       for res in row["geometries"]]}
                  for row in accepted_epochs]
        result[key] = west.order_check(cases,epochs)
    return result


def run(packet, fit_path, soho_path, west_receipt, out):
    design = json.loads(DESIGN.read_text())
    original = json.loads(west.DESIGN.read_text())
    files = {**original["files"], **design["additional_files"]}
    for name,spec in files.items():
        verify_asset(packet/name,spec)
    for path,expected in ((fit_path,original["prefix_fit_sha256"]),
                          (soho_path,original["soho_sha256"]),
                          (west_receipt,design["west_result_sha256"])):
        if digest(path) != expected:
            raise ValueError(f"input differs from pinned optical lineage: {path}")
    fits = json.loads(fit_path.read_text())
    wref = json.loads(west_receipt.read_text())
    catalog = catalog_times(packet/CATALOG)
    sequence,gaps = check_sequence(catalog, design["lookback"][0],
        [*design["lookback"][1:],original["pre_anchor"],*original["optical_sequence"]])
    quiet_ids = design["quiet_four_exposure"]
    if not all(utc(catalog[a]) < utc(catalog[b]) for a,b in zip(quiet_ids,quiet_ids[1:])) or not (
            utc(catalog[quiet_ids[-1]]) < utc("2000-07-14T10:03:00Z")):
        raise ValueError("nonchronological or event-contaminated quiet controls")
    all_ids = set(sequence+quiet_ids)
    frames = {f:read_image(packet/f,catalog[f]) for f in all_ids}
    ref = original["fixed_reference"]
    base = frames[original["optical_sequence"][0]][0]
    dr = float(base["CDELT1"])/float(base["RSUN"])
    radius = np.arange(*ANNULUS_RSUN,dr)
    allowance = WINDOW_WIDTHS[0]*dr
    # Event and quiet comparisons have the same shared-current structure.
    # The 08:17–08:41 quiet floor is disjoint from the 09:17–09:41 running
    # control. The quiet fixed comparison uses 08:41 as its base.
    q0,q1,q2,q3 = quiet_ids
    quiet_floor = profile_bundle(*frames[q0],*frames[q1],radius)[0]
    quiet_running = profile_bundle(*frames[q2],*frames[q3],radius)[0]
    quiet_fixed = profile_bundle(*frames[q1],*frames[q3],radius)[0]
    quiet_edges = derive_edges(radius,quiet_running,quiet_fixed,quiet_floor,allowance)
    event_floor = profile_bundle(*frames[original["quiet_control"]],*frames[ref],radius)[0]
    fit_receptions = [utc(t).replace(tzinfo=None) for t in fits["times_reception_utc"]]
    join_index = sequence.index(original["optical_sequence"][0])
    soho = west.read_soho(soho_path)
    rotation = np.asarray(fits["rotation_hci_from_icrf"])
    epochs, running_stack, fixed_stack, masks, shape_stack = [], [], [], [], []
    for i,name in enumerate(sequence):
        h,image = frames[name]
        receive = h["DATE-OBS"]+"Z"
        observer,source = west.exposure_geometry(receive,soho,rotation)
        fixed,cf,_ = profile_bundle(*frames[ref],h,image,radius)
        if i == 0:
            # The first lookback frame has no pinned adjacent earlier
            # event image. Retain its fixed difference and missing mask.
            running,cr = np.full_like(fixed,np.nan),np.zeros_like(cf)
        else:
            running,cr,_ = profile_bundle(*frames[sequence[i-1]],h,image,radius)
        edges, valid = derive_edges(radius,running,fixed,event_floor,allowance)
        running_stack.append(running)
        fixed_stack.append(fixed)
        masks.append([cr,cf])
        shape_stack.append(valid)
        row = dict(product=name,reception_utc=receive,approx_solar_elapsed_s=source,
                   soho_hci_m=observer.tolist(),
                   running_previous=None if i == 0 else sequence[i-1],
                   intervening_sequence_ids=None if i == 0 else gaps[i-1],
                   by_window=[dict(window=w,candidates_Rsun=[a.tolist() for a in edges[w]])
                              for w in WINDOW_WIDTHS])
        if i >= join_index-1:
            angle = float(h["RSUN"])
            initial = (fit_receptions.index(utc(receive)) if i <= join_index else None)
            row["geometries"] = project_scenarios(fits["fits"],observer,angle,radius,edges,
                                                  valid,quiet_edges,allowance,initial)
            if i > join_index:
                ref_row = wref["epochs"][i-join_index]["conditional_fits"]
                if any(res["west_v1_candidate_intervals"] != old["candidate_intervals"]
                       for res,old in zip(row["geometries"],ref_row)):
                    raise ValueError(f"west-only control did not reproduce at {name}")
        epochs.append(row)
    report = dict(schema="bastille-lasco-full-circle-screen-v1",
                  feature_association="SKIP", physical_continuation="SKIP",
                  scope="fixed-optical-geometry candidate admits across the C3 annulus",
                  design_sha256=digest(DESIGN), source_sha256=digest(Path(__file__)),
                  west_algorithm_sha256=digest(Path(west.__file__)),
                  west_design_sha256=digest(west.DESIGN), west_receipt_sha256=digest(west_receipt),
                  fit_sha256=digest(fit_path), soho_sha256=digest(soho_path),
                  files=files, clock_origin_utc=fits["reference_utc"],
                  radial_sample_rsun=dr, apex_grid_rsun=west.GRID_STEP_RSUN,
                  angular_centres_deg=PA.tolist(), west_control="all seven epoch rows reproduced",
                  epochs=epochs, ordered_after_anchor=track_order(fits["fits"],epochs[join_index+1:]))
    out.mkdir(parents=True,exist_ok=False)
    data = out/"full-circle-profiles.npz"
    np.savez_compressed(data,radius_Rsun=radius,pa_deg=PA,
                        running_delta_msb=running_stack,fixed_delta_msb=fixed_stack,
                        ray_coverage=masks,stencil_valid=shape_stack,
                        quiet_running_msb=quiet_running,quiet_fixed_msb=quiet_fixed)
    report["profile_sha256"] = digest(data)
    (out/"full-circle.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet",type=Path,required=True)
    parser.add_argument("--fits",type=Path,required=True)
    parser.add_argument("--soho",type=Path,required=True)
    parser.add_argument("--west-receipt",type=Path,required=True)
    parser.add_argument("--fetch",action="store_true")
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    if args.fetch:
        acquire(args.packet,{**json.loads(west.DESIGN.read_text())["files"],
                             **json.loads(DESIGN.read_text())["additional_files"]})
    run(args.packet,args.fits,args.soho,args.west_receipt,args.output)


if __name__ == "__main__":
    main()
