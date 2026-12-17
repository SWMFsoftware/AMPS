"""Compare LASCO differences with explicit Thomson projections of radial piston states."""

import argparse
import csv
import json
from pathlib import Path
import re

import numpy as np

import lasco_thomson_fit as optical
from prepare_event import digest


PISTON_DESIGN = Path(__file__).parents[2]/"validation/physics/bastille_moving_shock/candidate_piston_v1.json"
PROTON_MASS_KG = 1.67262192369e-27
ALPHA_MASS_KG = 6.6446573357e-27
LAYER_COUNTS = (16, 32)


def layer_weights(left, right, ne, bounds, ambient_nr2):
    """Return layer amplitudes from electron excess per unit solid angle.

    A simulation cell has constant electron number density in the clipped
    shell. The ambient n(r)=ambient_nr2/r² integrates to ambient_nr2*dr.
    Each optical layer uses an inverse-square template. The amplitude
    preserves the signed electron count per unit solid angle on the apex
    ray. Native radiance is never fitted or rescaled here.
    """
    if (left.shape != right.shape or left.shape != ne.shape or not left.size or
            not all(np.all(np.isfinite(a)) for a in (left,right,ne,bounds)) or
            np.any(right<=left) or np.any(ne<0) or np.any(np.diff(bounds)<=0) or
            not np.array_equal(left[1:],right[:-1]) or
            bounds[0]<left[0] or bounds[-1]>right[-1]):
        raise ValueError("optical shell has incomplete, nonphysical or unordered density support")
    layers = []
    for inner, outer in zip(bounds,bounds[1:]):
        a,b = np.maximum(inner,left),np.minimum(outer,right)
        use = b>a
        a,b = a[use],b[use]
        # Cancellation-free cell volume per solid angle [m³/sr].
        excess = np.sum((b-a)*(ne[use]*(a*a+a*b+b*b)/3.-ambient_nr2))
        template = (outer-inner)*optical.REFERENCE_DENSITY_M3*(
            optical.REFERENCE_RADIUS_RSUN*optical.RSUN_M)**2
        layers.append(float(excess/template))
    return np.array(layers)


def trace_profile(frame, axis, width, edges_m, weights, limb, order):
    # A homothetic cap is an angular hypothesis applied to one computed
    # radial column. Each shell follows the leading SSE cap with the
    # band's inverse-square scaling. Regions before the contact, past
    # the outermost compression centroid and outside the cone model no
    # excess. None of those regions is physically constrained by this
    # calculation, so a residual cannot determine the real sheath state.
    total = np.zeros(len(frame.rays))
    for inner, outer, amplitude in zip(edges_m,edges_m[1:],weights):
        tb, _ = optical.shell_ray(frame.observer_hci_m/optical.RSUN_M,frame.rays,axis,width,
                                  inner/optical.RSUN_M,outer/optical.RSUN_M,limb,order)
        total += amplitude*tb
    return frame.resample_native(total)


def compare_history(history,profile,frames,times,design,layer_count,axis,width,limb,order):
    alpha = design["ambient"]["alpha_to_proton_number_ratio"]
    # Quasi-neutral p/alpha plasma as used by the driver. rho is in
    # kg/m³, n_e in m⁻³, temperatures and shock source do not enter tB.
    electron_per_kg = (1.+2.*alpha)/(PROTON_MASS_KG+alpha*ALPHA_MASS_KG)
    ambient = design["ambient"]["electron_density_ref_m3"]*design["ambient"]["reference_radius_m"]**2
    all_native, bounds_out = {}, {}
    for arm in ("carried","reset"):
        native, row_bounds = [], []
        for epoch, frame in zip(times,frames):
            tags = [r for r in history if float(r["epoch_s"]) == epoch and r["arm"] == arm]
            if len(tags)!=1 or not tags[0]["detected_shock_m"]:
                raise ValueError("profile lacks a unique outer compression extent on the selected epoch")
            tag = tags[0]
            selected = [r for r in profile if float(r["epoch_s"]) == epoch and r["arm"] == arm]
            if not selected:
                raise ValueError("time interpolation of snapshots is not supported")
            left,right,rho = (np.array([float(r[k]) for r in selected])
                              for k in ("left_m","right_m","rho_kg_m3"))
            inner,outer = float(tag["contact_m"]),float(tag["detected_shock_m"])
            edges = np.linspace(inner,outer,layer_count+1)
            amplitude = layer_weights(left,right,rho*electron_per_kg,edges,ambient)
            native.append(trace_profile(frame,axis,width,edges,amplitude,limb,order))
            row_bounds.append({"contact_m":inner,"outer_compression_m":outer,
                               "compression_zones":int(tag["zone_count"])})
        all_native[arm] = np.stack(native)
        bounds_out[arm] = row_bounds
    return all_native,bounds_out


def run(packet,fit_file,soho_file,full_file,piston,output,cells):
    design = json.loads(optical.DESIGN.read_text())
    model = json.loads(PISTON_DESIGN.read_text())
    inputs = []
    if digest(full_file)!=design["full_circle_sha256"]:
        raise ValueError("changed full-circle optical receipt")
    full = json.loads(full_file.read_text())
    if digest(fit_file)!=full["fit_sha256"] or digest(soho_file)!=full["soho_sha256"]:
        raise ValueError("changed fitted geometry or ephemeris")
    fit=json.loads(fit_file.read_text())
    cap, = (record for record in fit["fits"] if record["case"]==design["geometry"])
    axis,width=np.asarray(cap["direction_hci"]),cap["width_deg"]
    frameset=design["event_frames"][1:]
    if len(frameset)!=len(model["time_s"]):
        raise ValueError("piston snapshot clock differs from the three LASCO epochs")
    quiet_file = design["quiet_frames"][-1]
    for name in (*frameset,quiet_file,optical.CATALOG):
        optical.verify_asset(packet/name,full["files"][name])
    catalog=optical.catalog_times(packet/optical.CATALOG)
    soho=optical.rim.read_soho(soho_file)
    rotation=np.asarray(fit["rotation_hci_from_icrf"])
    radius=np.arange(4.5,26.,design["radial_stride_native_pixels"]*full["radial_sample_rsun"])
    offsets=np.linspace(-5.,5.,design["rays_per_sector"])
    frames=[]
    for name, time in zip(frameset,model["reception_utc"]):
        header,image=optical.read_image(packet/name,catalog[name])
        if header["DATE-OBS"]+"Z" != time:
            raise ValueError(f"detector/piston reception clock mismatch for {name}")
        observer,_=optical.rim.exposure_geometry(time,soho,rotation)
        frames.append(optical.frame_rays(header,image,observer,radius,offsets))
    quiet=optical.frame_rays(*optical.read_image(packet/quiet_file,catalog[quiet_file]),None,radius,offsets)
    actual=np.stack([f.brightness for f in frames])
    mask=np.stack([f.valid for f in frames])
    fixed_mask=mask&quiet.valid
    running_mask=mask[1:]&mask[:-1]
    observed=optical.paired_mean(actual,quiet.brightness,fixed_mask)
    running=optical.paired_mean(actual[1:],actual[:-1],running_mask)
    scores,products={},{}
    receipt_file=piston/"receipt.json"
    source=json.loads(receipt_file.read_text())
    if source["status"]!="PASS" or source["event_admission"]!="SKIP":
        raise ValueError("expected completed conditional piston receipt")
    for name in model["hypotheses"]:
        label=f"{name}-n{cells}"
        case,=(c for c in source["cases"] if c["label"]==label)
        files={}
        for filename in ("timeline.csv","profiles.csv"):
            path=piston/label/filename
            if digest(path)!=case["sha256"][filename]:
                raise ValueError(f"modified piston history {path}")
            inputs.append({"filename": str(path), "sha256": digest(path)})
            with path.open(newline="") as stream:
                files[filename]=list(csv.DictReader(stream))
        result = {}
        for layer_count in LAYER_COUNTS:
            native, bounds=compare_history(files["timeline.csv"],files["profiles.csv"],
                frames,model["time_s"],model,layer_count,axis,width,
                design["limb_darkening"],design["los_order"])
            for arm, prediction in native.items():
                fixed=optical.paired_mean(prediction,0.,fixed_mask)
                difference=optical.paired_mean(prediction[1:],prediction[:-1],running_mask)
                if layer_count == LAYER_COUNTS[-1]:
                    products[f"{label}_{arm}_fixed_msb"]=fixed
                    products[f"{label}_{arm}_running_msb"]=difference
                fixed_keep=np.ones(fixed.shape,dtype=bool)
                diff_keep=np.ones(difference.shape,dtype=bool)
                result[f"{arm}-{layer_count}"] = {
                    "compression_bounds":bounds[arm],
                    "fixed": [optical.rms_score(*x) for x in zip(observed,fixed,fixed_keep)],
                    "running": [optical.rms_score(*x) for x in zip(running,difference,diff_keep)],
                }
        scores[label]=result
    output.mkdir(parents=True, exist_ok=False)
    product=output/"piston-thomson-profiles.npz"
    np.savez_compressed(product,observed_fixed_msb=observed,observed_running_msb=running,
                        radius_rsun=radius,pa_deg=optical.PA,**products)
    report=dict(schema="bastille-piston-thomson-v1",event_admission="SKIP",
                scope="conditional cap embedding of a single radial piston column",
                inputs=inputs,source_sha256=digest(Path(__file__)),
                piston_receipt_sha256=digest(receipt_file),
                piston_design_sha256=digest(PISTON_DESIGN),
                optical_design_sha256=digest(optical.DESIGN),
                full_circle_sha256=digest(full_file),
                reception_utc=model["reception_utc"],
                source_elapsed_s=model["time_s"],scores=scores,profiles_sha256=digest(product))
    (output/"receipt.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("packet","fit-file","soho-file","full-file","piston"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--cells",type=int,default=1280)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    run(args.packet,args.fit_file,args.soho_file,args.full_file,args.piston,args.output,args.cells)
