#!/usr/bin/env python3
"""Check a fixed-AMR lunar campaign and extract wake time series and profiles."""

import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import statistics

from run_wake_campaign import write_json
from verify_pilot import digest, read_records, require
from view_snapshot import GEOMETRY, snapshot


FACES = tuple(f"{axis}-{side}" for axis in "xyz" for side in ("min","max"))
SPECIES = {"electron":"e", "proton":"i"}
ENERGY_COLS = ("kinetic_e_J","kinetic_i_J","electric_J","magnetic_J")
REGION_NAMES = ("wake","outer_wake","upstream")
PROFILE_X_RM = (-1.25,-1.75,-2.50,-3.25)
METRICS = ("e_density_over_inlet","i_density_over_inlet","i_speed_km_s",
           "b_perturbation_rms_nT","e_perturbation_rms_mV_m")
RESIDUAL_LIMIT = 1e-10
WORK_LIMIT = 2e-11


def number(value):
    value = float(value)
    require(math.isfinite(value), "nonfinite value in numerical record")
    return value


def count(value):
    value = number(value)
    require(value>=0 and value.is_integer(), "invalid marker count")
    return int(value)


def tokens(log, prefix):
    return [line.split()[1:] for line in log.splitlines() if line.startswith(prefix+" ")]


def validate_steps(rows, expected, label, field=0):
    require([int(row[field]) for row in rows]==list(expected), f"{label} does not cover the expected steps")


def read_flux(directory, last):
    """Integrate face fluxes through the last complete step using logged directions."""
    flux = defaultdict(Counter)
    found = set()
    for row in read_records(directory/"boundary-flux.tsv","\t"):
        step = int(row["step"])
        if step>last:
            continue
        face, species, direction = (row[k] for k in ("face","species","direction"))
        key = step,face,species,direction
        require(step>0 and face in FACES and species in SPECIES and direction in ("in","out")
                and key not in found, "invalid or duplicate particle flux record")
        found.add(key)
        sign = 1 if direction=="in" else -1
        flux[step][species]+=sign*count(row["macro_count"])
        for key in ("represented_number","charge_norm","px_norm","py_norm","pz_norm","kinetic_norm"):
            flux[step][key]+=sign*number(row[key])
    require(len(found)==24*last, "incomplete particle boundary ledger")
    work = defaultdict(float)
    found = set()
    for row in read_records(directory/"field-boundary-work.tsv","\t"):
        step = int(row["step"])
        if step>last:
            continue
        key = step,row["face"]
        value = number(row["outgoing_perturbation_work_norm"])
        require(step>0 and row["face"] in FACES and key not in found and value>=0.,
                "invalid or duplicate outgoing field work record")
        found.add(key)
        work[step]+=value
    require(len(found)==6*last, "incomplete field boundary ledger")
    return flux,work


def mesh_keys(cfg):
    """Enumerate the C16 cell tiling with its aligned central 2:1 patch."""
    length = cfg["box_width_m"]
    patch = cfg["refined_width_m"]
    coarse, fine = length/16., length/32.
    return {
        (*coords,width)
        for span,width in ((length,coarse),(patch,fine))
        for i in range(round(span/width))
        for j in range(round(span/width))
        for k in range(round(span/width))
        for coords in [tuple((index+.5)*width-span/2. for index in (i,j,k))]
        if width==fine or max(map(abs,coords))>=patch/2.
    }


def select_region(row, radius):
    x = row["x_m"]/radius
    radial = math.hypot(row["y_m"],row["z_m"])/radius
    if -3.<x<-1.5 and radial<.75:
        return "wake"
    if -3.6<x<-3. and radial<1.25:
        return "outer_wake"
    if 2.<x<3.5 and radial<1.25:
        return "upstream"
    return None


def moments(rows, cfg, area_weight=False):
    widths = [row["width_m"]**(2 if area_weight else 3) for row in rows]
    volume = sum(widths)
    require(volume>0., "empty diagnostic region")
    data = {}
    for short in SPECIES.values():
        weights = [v*row[f"{short}_density_m3"] for v,row in zip(widths,rows)]
        total = sum(weights)
        data[f"{short}_density_over_inlet"] = total/volume/cfg["density_m3"]
        data[f"{short}_markers"] = sum(count(row[f"{short}_markers"]) for row in rows)
        for axis in ("x","y","z"):
            value = sum(w*number(row[f"{short}_u{axis}_m_s"])
                        for w,row in zip(weights,rows) if w)
            data[f"{short}_u{axis}_km_s"] = value/total/1e3 if total else None
        data[f"{short}_speed_km_s"] = -data[f"{short}_ux_km_s"] if total else None
        for temp in ("temperature","t_parallel","t_perpendicular"):
            valid = [(w,row[f"{short}_{temp}_K"]) for w,row in zip(weights,rows)
                     if w and math.isfinite(row[f"{short}_{temp}_K"])]
            mass = sum(w for w,_ in valid)
            data[f"{short}_{temp}_K"] = sum(w*t for w,t in valid)/mass if mass else None
            data[f"{short}_{temp}_coverage"] = mass/total if total else None
    for prefix,unit,scale,ambient in (
        ("b","T",1e9,cfg["ambient_B_T"]),
        ("e","V_m",1e3,[0.,0.,cfg["wind_speed_m_s"]*cfg["ambient_B_T"][1]]),
    ):
        square = sum(v*sum((number(row[f"{prefix}{axis}_{unit}"])-a)**2
                           for axis,a in zip("xyz",ambient))
                     for v,row in zip(widths,rows))
        data[f"{prefix}_perturbation_rms_{'nT' if prefix=='b' else 'mV_m'}"] = scale*math.sqrt(square/volume)
    return data


def geometry_sample(directory, step, cfg, expected_mesh):
    ranks = cfg["ranks"]
    require(all((directory/f"plasma-{step}-r{i}.csv").exists() for i in range(ranks)),
            "missing rank snapshot")
    _, rows = snapshot(directory,step,False)
    require({tuple(row[key] for key in GEOMETRY) for row in rows}==expected_mesh,
            "leaf snapshot differs from the configured fixed mesh")
    for row in rows:
        for short in SPECIES.values():
            density = number(row[f"{short}_density_m3"])
            require(density>=0 and (density>0)==(row[f"{short}_markers"]>0),
                    "inconsistent density and particle census")
    return rows


def snapshot_budget(directory, step, rows, cfg, stream, cumulative_flux, hit, initial,
                    *, surface_fluence=None):
    """Cross-check the cell census against trajectory contacts and face crossings."""
    if surface_fluence is None:
        surface_fluence = stream["body"]
    census = {}
    spectrum = read_records(directory/f"spectrum-{step}.csv")
    surface = read_records(directory/f"surface-{step}.csv") if surface_fluence else []
    fine = cfg["box_width_m"]/32.
    weight = cfg["density_m3"]*fine**3/stream["markers_per_fine_cell"]
    for idx,(species,short) in enumerate(SPECIES.items()):
        markers = sum(count(row[f"{short}_markers"]) for row in rows)
        collected = count(hit[idx])
        require(markers==initial.get(species,markers)+cumulative_flux[species]-collected,
                f"{species} marker ledger at step {step}")
        physical = sum(row[f"{short}_density_m3"]*row["width_m"]**3 for row in rows)
        require(math.isclose(physical,markers*weight,rel_tol=2e-13),f"{species} represented weight")
        bins = [number(row["represented_particles"]) for row in spectrum if row["species"]==species]
        require(len(bins)==66 and math.isclose(sum(bins), physical, rel_tol=1e-12),
                f"{species} spectrum total at step {step}")
        surface_bins = [number(row["area_m2"])*number(row["fluence_m2_inverse"])
                        for row in surface if row["species"]==species]
        if surface_fluence:
            require(len(surface_bins)==288 and math.isclose(sum(surface_bins),collected*weight,rel_tol=2e-13),
                    f"{species} surface fluence at step {step}")
        census[species] = markers
    return census


def summarize_stream(directory, cfg, partial, histories, profiles):
    manifest = json.loads((directory/"run_manifest.json").read_text())
    require(digest(directory/"run.in")==manifest["input_sha256"], "run input hash differs")
    state = json.loads((directory/"exit.json").read_text()) if (directory/"exit.json").exists() else None
    complete = state is not None and state.get("returncode")==0
    log = (directory/"stdout.log").read_text(errors="replace")
    solver = "WIND_NODAL_SOLVE" if manifest["method"]=="composite-nodal" else "WIND_NATIVE_AMR_SOLVE"
    solver_rows = [row for row in tokens(log,solver) if len(row)>=6]
    last = min(int(solver_rows[-1][0]),cfg["steps"]) if solver_rows else 0
    status = {"last_solver_step":last,"state":state,"snapshot_count":0}
    if state is None and not partial:
        return {"status":"PENDING",**status}
    if state is not None and not complete and not partial:
        return {"status":"ERROR",**status}
    if last==0 and not complete:
        return {"status":"RUNNING" if state is None else "ERROR",**status}
    validate_steps(solver_rows,range(1,last+1),"solver log")
    if complete:
        require(last==cfg["steps"], "successful process exit lacks all solver steps")
    require("ECSIM_BOUNDED_RADIATION_V1" in log, "characteristic boundary receipt missing")
    residuals = [number(row[1]) for row in solver_rows]
    status["max_scaled_residual"] = max(residuals)
    status["max_work_defect"] = max(abs(number(row[i])) for row in solver_rows for i in (3,4))
    status["mean_gmres_columns"] = statistics.mean(int(row[2]) for row in solver_rows)
    status["max_gmres_columns"] = max(int(row[2]) for row in solver_rows)
    require(min(residuals)>=0. and status["max_scaled_residual"]<=RESIDUAL_LIMIT
            and status["max_work_defect"]<=WORK_LIMIT,
            "field residual or work check exceeded its limit")
    # A later solver record confirms that the previous sample finished writing.
    # Face ledgers are buffered, so live reads are restricted to their common prefix.
    end = last
    if not complete:
        ledgers = [read_records(directory/f,"\t") for f in ("boundary-flux.tsv","field-boundary-work.tsv")]
        end = max(0,min(last-1,*(max((int(r["step"]) for r in rows
                                    if all(value is not None for value in r.values())),default=0)-1
                                for rows in ledgers)))
    steps = list(range(0,end+1,cfg["sample_every"]))
    if complete and steps[-1]!=end:
        steps.append(end)
    history = [row for row in read_records(directory/"science-history.csv") if int(row["step"])<=end]
    validate_steps(history,steps,"science history","step")
    impacts = tokens(log,"WIND_SPHERE_STEP")
    if manifest["body"]:
        impacts = [row for row in impacts if int(row[0])<=end]
        validate_steps(impacts,range(end+1),"impact log")
    else:
        require(not impacts, "empty-domain case has impacts")
    flux, work = read_flux(directory,end)
    if end:
        require(sum(work.values())>0., "missing outgoing perturbation work")
    mesh = mesh_keys(cfg)
    initial = {}
    accumulated = Counter()
    outgoing_work = 0.
    previous = 0
    for step,time_row in zip(steps,history):
        rows = geometry_sample(directory,step,cfg,mesh)
        for push in range(previous+1,step+1):
            # Counter.update preserves signed increments, including net outflow.
            accumulated.update(flux[push])
            outgoing_work+=work[push]
        previous = step
        hit = impacts[step][1:3] if impacts else (0,0)
        census = snapshot_budget(directory,step,rows,cfg,manifest,accumulated,hit,initial)
        if step==0:
            initial = census
        t = number(time_row["t_s"])
        require(math.isclose(t,cfg["dt_s"]*step,abs_tol=1e-10), "snapshot time is inconsistent")
        base = {"stream":directory.name,"step":step,"t_s":t}
        for name in REGION_NAMES:
            metrics = moments([r for r in rows if select_region(r,cfg["lunar_radius_m"])==name],cfg)
            histories.append({**base,"region":name,**metrics,
                              **{key:number(time_row[key]) for key in ENERGY_COLS},
                              "cumulative_e_hits":count(hit[0]),"cumulative_i_hits":count(hit[1]),
                              "e_domain_markers":census["electron"],"i_domain_markers":census["proton"],
                              "cumulative_retained_charge_norm":number(impacts[step][5]) if impacts else 0.,
                              "cumulative_field_boundary_work_norm":outgoing_work,
                              **{f"cumulative_net_boundary_{key}":accumulated[key] for key in
                                 ("represented_number","charge_norm","kinetic_norm")}})
        for x_r in PROFILE_X_RM:
            radius = cfg["lunar_radius_m"]
            x = x_r*radius
            cells = [r for r in rows if r["x_m"]-r["width_m"]/2.<=x<r["x_m"]+r["width_m"]/2.
                     and math.hypot(r["y_m"],r["z_m"])<1.5*radius]
            metrics = moments(cells,cfg,area_weight=True)
            area = sum(r["width_m"]**2 for r in cells if r["i_density_m3"]<.5*cfg["density_m3"])
            profiles.append({**base,"x_Rm":x_r,**metrics,"half_density_area_radius_Rm":math.sqrt(area/math.pi)/radius})
    return {"status":"PASS" if complete else ("RUNNING" if state is None else "ERROR"),
            **status,"snapshot_count":len(steps),"last_snapshot_s":number(history[-1]["t_s"]),
            "cumulative_field_boundary_work_norm":outgoing_work}


def window_statistics(histories, cfg):
    """Report temporal spread in two successive late wind transit windows."""
    transit = cfg["box_width_m"]/cfg["wind_speed_m_s"]
    end = cfg["steps"]*cfg["dt_s"]
    if end<3.*transit:
        return {"status":"SKIPPED","reason":"run shorter than three wind transits","rows":[]}
    edges = (end-2.*transit,end-transit,end)
    rows = []
    for name in cfg["streams"]:
        for region in REGION_NAMES:
            track = [row for row in histories if row["stream"]==name and row["region"]==region]
            if not track or track[-1]["t_s"]<end:
                continue
            for metric in METRICS:
                windows = [
                    [r[metric] for r in track if r[metric] is not None and
                     lo<=r["t_s"] and (r["t_s"]<hi or (j==1 and r["t_s"]==hi))]
                    for j,(lo,hi) in enumerate(zip(edges,edges[1:]))
                ]
                if not all(windows):
                    continue
                first, second = (statistics.mean(w) for w in windows)
                rows.append({"stream":name,"region":region,"metric":metric,
                             "first_samples":len(windows[0]),"second_samples":len(windows[1]),
                             "first_mean":first,"second_mean":second,"change":second-first,
                             "first_stdev":statistics.stdev(windows[0]) if len(windows[0])>1 else None,
                             "second_stdev":statistics.stdev(windows[1]) if len(windows[1])>1 else None})
    return {"status":"DESCRIPTIVE" if rows else "PENDING","edges_s":edges,"rows":rows}


def paired_differences(histories):
    base = {(r["step"],r["region"]):r for r in histories if r["stream"]=="A"}
    for row in histories:
        ref = base.get((row["step"],row["region"]))
        if row["stream"]=="A" or ref is None:
            continue
        # Each column is case minus A at the same saved time and physical mask.
        yield {**{key:row[key] for key in ("stream","step","t_s","region")},
               **{key:(row[key]-ref[key] if row[key] is not None and ref[key] is not None else None)
                  for key in METRICS}}


def write_csv(path, rows):
    rows = list(rows)
    temporary = path.with_suffix(".tmp")
    with temporary.open("w",newline="") as handle:
        if rows:
            writer = csv.DictWriter(handle,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    temporary.replace(path)


def write_report(path, results, histories, windows):
    lines = ["# Fixed AMR lunar wake campaign","",
             "| Stream | Status | Solver steps | Saved samples | Max scaled residual | Max work defect |",
             "|---|---|---:|---:|---:|---:|"]
    for name,row in results.items():
        values = [row.get(key) for key in ("max_scaled_residual","max_work_defect")]
        residual, work = (f"{v:.3g}" if v is not None else "—" for v in values)
        lines.append(f"| {name} | {row['status']} | {row.get('last_solver_step','—')} | "
                     f"{row.get('snapshot_count','—')} | {residual} | {work} |")
    for name,row in results.items():
        if row.get("reason"):
            lines.extend(("",f"Stream {name} reported {row['reason']}.",""))
    wake = {name:{r["t_s"]:r for r in histories if r["stream"]==name and r["region"]=="wake"}
            for name in results}
    common_times = set.intersection(*(set(track) for track in wake.values()))
    if common_times:
        latest = max(common_times)
        lines.extend(("",f"## Common wake sample at {latest:g} s","",
                      "| Stream | Ion density / inlet | Ion markers | Magnetic RMS perturbation (nT) |",
                      "|---|---:|---:|---:|"))
        for name,track in wake.items():
            r = track[latest]
            lines.append(f"| {name} | {r['i_density_over_inlet']:.5g} | {r['i_markers']} | "
                         f"{r['b_perturbation_rms_nT']:.5g} |")
    lines.extend(("",f"Late-window comparison is {windows['status'].lower()}. "
                      "The time spread describes the sampled history. Wake convergence and "
                      "observational validation require separate comparisons.",""))
    temporary = path.with_suffix(".tmp")
    temporary.write_text("\n".join(lines))
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--partial",action="store_true",help="read the common completed prefix of active runs")
    args = parser.parse_args()
    cfg = json.loads((args.output/"campaign.json").read_text())
    histories,profiles,results = [],[],{}
    for name in cfg["streams"]:
        history_rows,profile_rows = [],[]
        try:
            results[name] = summarize_stream(args.output/name,cfg,args.partial,history_rows,profile_rows)
        except ValueError as error:
            results[name] = {"status":"FAIL","reason":str(error)}
        except (OSError,KeyError,IndexError) as error:
            results[name] = {"status":"ERROR","reason":str(error)}
        else:
            histories.extend(history_rows)
            profiles.extend(profile_rows)
    out = args.output/("analysis-partial" if args.partial else "analysis")
    out.mkdir(exist_ok=True)
    write_csv(out/"region_history.csv",histories)
    write_csv(out/"downstream_profiles.csv",profiles)
    write_csv(out/"case_minus_A.csv",paired_differences(histories))
    windows = window_statistics(histories,cfg)
    write_csv(out/"late_windows.csv",windows.pop("rows"))
    report = {"streams":results,"late_windows":windows,"observational_validation":"SKIPPED"}
    write_json(out/"summary.json",report)
    write_report(out/"REPORT.md",results,histories,windows)
    print(json.dumps(report,indent=2))
    return int(any(r["status"]!="PASS" for r in results.values()) and not args.partial)


if __name__=="__main__":
    raise SystemExit(main())
