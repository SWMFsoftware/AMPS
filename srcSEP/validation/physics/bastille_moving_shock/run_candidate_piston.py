"""Run two conditional C35/45 ejecta interpretations through the radial piston."""

import argparse
import csv
from datetime import datetime, timedelta
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
DESIGN = HERE / "candidate_piston_v1.json"
P = ROOT / "src/models"
SOURCES = (HERE / "candidate_piston.cpp", ROOT / "srcSEP/util/sep_sheath_inventory.cpp",
           P / "sep_corona_swcme/src/piston_solver.cpp")
INCLUDES = (P / "sep_corona_swcme/include", P / "sep_corona_swcme/shock_front",
            P / "sep_coronal_cme/include", P / "sep_common", ROOT / "srcSEP/util")
FAST_STATUS = "conditional-single-fast"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(output, verify, readback_refinement=False, half_cfl=False):
    if verify and readback_refinement:
        raise ValueError("the readback matrix requires the archived campaign inputs")
    if half_cfl and not readback_refinement:
        raise ValueError("the half-CFL study uses the finest readback grid")
    design = json.loads(DESIGN.read_text())
    out = output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    receipt = {"schema": "bastille-c35-piston-run-v1", "status": "ERROR",
               "scope": "numerical verification" if verify else "conditional radial-apex hypotheses",
               "event_admission": "SKIP", "source_revision": subprocess.check_output(
                   ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
               "design_sha256": sha(DESIGN), "cases": [], "commands": [], "inputs_sha256": {}}

    def invoke(argv, logfile):
        argv = list(map(str, argv))
        start = time.monotonic()
        with logfile.open("w") as stream:
            process = subprocess.run(argv, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT,
                                     timeout=120)
        receipt["commands"].append({"argv": argv, "wall_s": time.monotonic()-start,
                                    "exit": process.returncode, "log_sha256": sha(logfile)})
        if process.returncode:
            raise RuntimeError(f"command failed. See {logfile}")

    try:
        # Work from a small pinned parameter record in automated tests. A
        # campaign must also verify the retained optical and background inputs.
        if not verify:
            for name, digest in design["source_sha256"].items():
                supplied = ROOT / design["source_paths"][name]
                if sha(supplied) != digest:
                    raise ValueError(f"changed archived input: {supplied}")
                receipt["inputs_sha256"][str(supplied.relative_to(ROOT))] = digest
        for path in (*SOURCES, DESIGN, Path(__file__).resolve()):
            receipt["inputs_sha256"][str(path.relative_to(ROOT))] = sha(path)
        flags=[os.environ.get("CXX","c++"), "-std=c++17", "-O2", "-Wall", "-Wextra",
               "-Wpedantic", "-Werror", *("-I"+str(p) for p in INCLUDES)]
        for i, source in enumerate(SOURCES):
            dep=out / f"source{i}.d"
            invoke([*flags, "-MM", "-MF", dep, source], out / f"source{i}.log")
            for filename in dep.read_text().replace("\\\n"," ").split(":", 1)[1].split():
                path=(ROOT / filename).resolve()
                receipt["inputs_sha256"][str(path.relative_to(ROOT))]=sha(path)
        exe=out / "candidate-piston"
        invoke([*flags, *SOURCES, "-o", exe], out / "compile.log")
        receipt["executable_sha256"]=sha(exe)
        a=design["ambient"]
        n=design["numerics"]
        t=design["time_s"]
        radius_unit=design["solar_radius_m"]
        direction=design["direction_hci"]
        if abs(math.hypot(*direction)-1)>1e-12:
            raise ValueError("candidate HCI apex direction is not a unit vector")
        initial_time=datetime.fromisoformat(design["clock_origin_utc"].replace("Z","+00:00"))
        radio=[]
        # Retain the archived matrix by default. The dedicated one-sided
        # readback study adds one factor-of-two level with the same deck,
        # outer radius, viscosity, time cuts and CFL.
        cells=n["cells"][:1] if verify else n["cells"]
        if readback_refinement:
            cells = [*cells, 2*cells[-1]]
        if half_cfl:
            # Change only the time-step bound at 1,280 cells. Keep the
            # publication epochs and both one-sided spatial stencils fixed.
            cells = cells[-1:]
        cfl = n["cfl"]/2 if half_cfl else n["cfl"]
        receipt["piston_numerics"] = {"cells": cells, "cfl": cfl}
        scales=a["density_scales"][:1] if verify else a["density_scales"]
        for (scenario, radii), scale, resolution in itertools.product(
                design["hypotheses"].items(), scales, cells):
            label=f"{scenario}-density{scale}-n{resolution}"
            destination=out / label
            destination.mkdir()
            inputs=destination / "inputs.txt"
            rows=[
                [resolution,n["cadence_s"],n["outer_radius_rsun"]*radius_unit,n["solid_angle_sr"],cfl],
                [a["reference_radius_m"],scale*a["electron_density_ref_m3"],a["radial_field_ref_t"],
                 a["outward_speed_m_s"],a["electron_temperature_k"],a["proton_temperature_k"],
                 a["alpha_temperature_k"],a["alpha_to_proton_number_ratio"],a["gamma"]],
                *([epoch,radius*radius_unit] for epoch,radius in zip(t,radii)),
            ]
            inputs.write_text("".join(" ".join(format(value,".17g") for value in row)+"\n" for row in rows))
            history=destination / "timeline.csv"
            profiles=destination / "profiles.csv"
            invoke([exe, inputs, history, profiles], destination / "run.log")
            with history.open(newline="") as stream:
                items=list(csv.DictReader(stream))
            with profiles.open(newline="") as stream:
                profile=list(csv.DictReader(stream))
            times=[float(r["epoch_s"]) for r in items]
            if times!=sorted(set(times)) or times[0]!=t[0] or times[-1]!=t[-1] or t[1] not in times:
                raise ValueError(f"unbounded or incomplete time support in {label}")
            if any(abs(float(items[times.index(epoch)]["contact_m"])/radius_unit-want)>1e-11
                   for epoch,want in zip(t,radii)):
                raise ValueError(f"contact lost its frozen milestone in {label}")
            if len(profile)!=2*resolution or any(float(r["rho_kg_m3"])<=0 or float(r["pressure_pa"])<=0
                                                 for r in profile):
                raise ValueError(f"incomplete evolved profile in {label}")
            if items[0]["status"]!="unsupported-no-detected-compression":
                raise ValueError("ambient-only startup manufactured a shock")
            eligible=[r for r in items if r["status"]==FAST_STATUS]
            for row in items:
                valid=row["status"]==FAST_STATUS
                radius=float(row["detected_shock_m"]) if row["detected_shock_m"] else None
                if valid and (radius<=float(row["contact_m"]) or int(row["zone_count"])!=1 or
                              float(row["normal_fast_mach"])<=1 or
                              float(row["downstream_normal_alfven_mach"])<=1 or
                              float(row["upstream_ne_cm3"])<=0 or float(row["compression"])<=1):
                    raise ValueError(f"an inadmissible fast shock escaped the guard in {label}")
                p=[radius*d for d in direction] if radius is not None else ["","",""]
                utc=initial_time+timedelta(seconds=float(row["epoch_s"]))
                radio.append({"scenario":scenario,"density_scale":scale,"resolution_cells":resolution,
                              "epoch_solar_utc":utc.isoformat(timespec="milliseconds").replace("+00:00","Z"),
                              "epoch_s":row["epoch_s"],"radius_Rs":radius/radius_unit if radius is not None else "",
                              "hci_x_m":p[0],"hci_y_m":p[1],"hci_z_m":p[2],"status":row["status"],
                              "upstream_ne_cm3":row["upstream_ne_cm3"] if valid else "",
                              "compressed_ne_cm3":row["compressed_ne_cm3"] if valid else "",
                              "compression":row["compression"] if valid else "", "clock_lineage":design["clock_convention"]})
            receipt["cases"].append({"label":label,"supported_fast_samples":len(eligible),
                                     "status_counts":{status:sum(r["status"]==status for r in items)
                                                      for status in sorted({r["status"] for r in items})},
                                     "maximum_relative_column_mass_residual":
                                         max(float(r["column_relative_mass_residual"]) for r in items),
                                     "maximum_relative_energy_residual":
                                         max(float(r["energy_relative_residual"]) for r in items),
                                     "final":items[-1],"inputs_sha256":sha(inputs),"timeline_sha256":sha(history),
                                     "profiles_sha256":sha(profiles)})
        with (out / "radio-density.csv").open("w",newline="") as stream:
            writer=csv.DictWriter(stream,radio[0].keys())
            writer.writeheader()
            writer.writerows(radio)
        for filename,digest in receipt["inputs_sha256"].items():
            if sha(ROOT / filename)!=digest:
                raise ValueError(f"input changed during the run: {filename}")
        receipt["status"]="PASS"
        print(f"[BDAY-PISTON-B01] PASS conditional_settings={len(receipt['cases'])} bounded_material_histories")
    finally:
        (out / "receipt.json").write_text(json.dumps(receipt, indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--verify",action="store_true")
    parser.add_argument("--readback-refinement", action="store_true")
    parser.add_argument("--half-cfl", action="store_true")
    args=parser.parse_args()
    run(args.output,args.verify,args.readback_refinement,args.half_cfl)
