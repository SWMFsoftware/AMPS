"""Run three Parker histories on prescribed radial piston readbacks."""

import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import time

from shock_state_readback import UnsupportedShock, local_limits

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
MODELS = ROOT / "src/models"
DESIGN = HERE / "candidate_piston_v1.json"
PROTON_KG = 1.67262192369e-27
ALPHA_KG = 6.6446573357e-27
MEV_J = 1.602176634e-13


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_carried(path):
    """Use only the earlier-start material column, preserving absolute seconds."""
    with path.open(newline="") as stream:
        return [row for row in csv.DictReader(stream) if row["arm"] == "carried"]


def profile(row):
    return (float(row["center_m"]), float(row["u_m_s"]), float(row["radial_b_t"]))


def read_piston(case, configuration):
    """Replace the outer viscosity zone by two common-radius limits.

    All inner regions stay in the smooth radial profile. This is one declared
    accelerator hypothesis. An independent per-zone shock classification is
    needed to admit the event or activate further accelerators.
    """
    cells, zones = defaultdict(list), defaultdict(list)
    for row in read_carried(case / "cells.csv"):
        cells[float(row["epoch_s"])].append(row)
    for row in read_carried(case / "zones.csv"):
        zones[float(row["epoch_s"])].append(row)
    join = configuration["time_s"][0]
    mass = PROTON_KG+configuration["ambient"]["alpha_to_proton_number_ratio"]*ALPHA_KG
    frames = []
    stopped = None
    for row in read_carried(case / "timeline.csv"):
        epoch = float(row["epoch_s"])
        ordered = cells[epoch]
        cuts = zones[epoch]
        if [int(q["cell"]) for q in ordered] != list(range(len(ordered))):
            raise ValueError(f"noncontiguous piston profile at {epoch}")
        if len(cuts) != int(row["zone_count"]):
            raise ValueError(f"zone export differs from piston count at {epoch}")
        try:
            if not cuts:
                raise UnsupportedShock("no compression")
            outermost = max(cuts, key=lambda q: int(q["last_cell"]))
            first, last = int(outermost["first_cell"]), int(outermost["last_cell"])
            radius = float(outermost["radius_m"])
            if radius != float(row["detected_shock_m"]):
                raise ValueError("outer compression centroid changed")
            # Mark other viscosity zones separately. The common-radius
            # stencil helper refuses any fit that samples one of them.
            blocked = {j for q in cuts if q is not outermost
                       for j in range(int(q["first_cell"]), int(q["last_cell"])+1)}
            fitted = [dict(q, left_face_m=q["left_m"], right_face_m=q["right_m"],
                           velocity_m_s=q["u_m_s"], br_t=q["radial_b_t"],
                           region=("compression" if first <= j <= last else
                                   "other-compression" if j in blocked else
                                   "interior" if j < first else "ahead"))
                      for j, q in enumerate(ordered)]
            (up, _), (down, _) = local_limits(fitted, radius, "near")
        except UnsupportedShock as exc:
            if frames and frames[-1][0][0] > join:
                # No interval straddling an unresolved split/merge owns an
                # accelerator. Retain the contiguous supported run and stop.
                stopped = {"epoch_s": epoch, "reason": str(exc)}
                break
            if frames or epoch >= join:
                raise ValueError(f"unsupported outer compression at {epoch}: {exc}") from exc
            continue
        left, right = float(row["contact_m"]), float(row["outer_m"])
        inner = [(left, *profile(ordered[0])[1:]), *map(profile, ordered[:first]),
                 (radius, down.velocity, down.radial_field)]
        outer = [(radius, up.velocity, up.radial_field), *map(profile, ordered[last+1:]),
                 (right, *profile(ordered[-1])[1:])]
        frames.append(((epoch, left, radius, right, up.density/mass, up.density), inner, outer))
    if not frames or not frames[0][0][0] < join < frames[-1][0][0]:
        raise ValueError("piston readback cannot support the prefix and continuation")
    if any(not 0. < b[0][0]-a[0][0] <= 120.000001 for a, b in zip(frames,frames[1:])):
        raise ValueError("piston frames contain an unsupported time gap")
    return join, frames, stopped


def fixture():
    # The test shock and material boundaries translate at fixed known
    # speeds. Uniform side states yield an exact integral of n1 u1 Ω r²
    # over time, independent of the solver, and nonzero acceleration.
    frames = []
    for t in (0., 60., 120., 180., 240.):
        r = 1.e10+2.2e6*t
        left, right = 9.e9+1.6e6*t, 1.9e10+6e5*t
        n = 4.e8
        frames.append(((t, left, r, right, n, n*PROTON_KG),
                       [(left, 1.6e6, 5e-7), (r, 1.6e6, 5e-7)],
                       [(r, 6e5, 5e-7), (right, 6e5, 5e-7)]))
    return 120., frames, None


def save_layout(path, omega, join, frames):
    def encode(values):
        return " ".join(format(v, ".17g") for v in values)+"\n"

    with path.open("w") as stream:
        stream.write(encode((omega, join, len(frames))))
        for metrics, *sides in frames:
            stream.write(encode(metrics))
            for nodes in sides:
                stream.write(str(len(nodes))+"\n")
                for row in nodes:
                    stream.write(encode(row))


def summarize(path, join, verify):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    by_arm = {label: [row for row in rows if row["arm"] == label]
              for label in ("R0","R1","R2","fresh")}
    prefix, = (r for r in by_arm["R2"] if float(r["epoch_s"]) == join)
    first_seeds, first_work = (float(prefix[k]) for k in ("seed_count","shock_J"))
    final = {label: {k:float(v) for k,v in arm[-1].items() if k != "arm"}
             for label,arm in by_arm.items()}
    seeds = {label: row["seed_count"] for label,row in final.items()}
    if not (first_seeds > 0. and seeds["R0"] == seeds["R1"] == first_seeds <
            seeds["R2"] and first_work == final["R0"]["shock_J"] <
            final["R1"]["shock_J"] < final["R2"]["shock_J"]):
        raise ValueError("source or shock-work intervention failed")
    # Compare physical source energy against number independently of the
    # represented momentum centres used in the compiled solver.
    for row in final.values():
        if not math.isclose(row["seed_J"], row["seed_count"]*.1*MEV_J, rel_tol=1e-12):
            raise ValueError("seed-energy moment mismatch")
    if not math.isclose(seeds["R2"],seeds["R1"]+seeds["fresh"],rel_tol=1e-12):
        raise ValueError("cohorts do not account for all injected protons")
    if verify:
        duration=final["R2"]["epoch_s"]
        r0,r1=1e10,1e10+2.2e6*duration
        expected=1e-6*4e8*1.6e6*1e-4*duration*(r0*r0+r0*r1+r1*r1)/3
        if not math.isclose(seeds["R2"],expected,rel_tol=1e-6):
            raise ValueError("shock swept-flux integral disagrees with manufactured case")
    return {"prefix": prefix,"final":final,"sha256":sha(path),
            "max_relative": {key:max(float(row[key]) for row in rows)
                             for key in ("max_step_relative","number_relative",
                                         "energy_relative","additivity_relative")}}


def check_work_control(baseline, controlled):
    """Only the post-join no-work arm may respond to the diffusion intervention."""
    def read(path):
        with path.open(newline="") as source:
            return list(csv.DictReader(source))

    base, shared = read(baseline), read(controlled)
    if len(base) != len(shared):
        raise ValueError("matched scattering changed the output cuts")
    changed = False
    for a, b in zip(base, shared):
        if a["arm"] != b["arm"] or a["epoch_s"] != b["epoch_s"]:
            raise ValueError("matched scattering changed a branch or accepted epoch")
        if a["arm"] != "R0":
            if a["arm"] in ("R1", "R2", "fresh") and a != b:
                raise ValueError("changing the passive scattering altered an active arm")
        else:
            fixed = ("seed_count", "seed_J", "shock_J", "incident_J")
            if any(a[key] != b[key] for key in fixed):
                raise ValueError("the no-work control changed source or shock work")
            changed |= a["inventory_J"] != b["inventory_J"]
    if not changed:
        raise ValueError("the matched scattering intervention has no observable effect")


def run(output, datasets, verify, sanitize, work_study=False):
    output = output.resolve()
    output.mkdir(parents=True,exist_ok=False)
    sources = (HERE / "piston_sep_case.cpp", MODELS / "sep_coronal_cme/src/matched_shock_transport.cpp")
    headers = (MODELS / "sep_coronal_cme/include", MODELS / "sep_common")
    receipt = {"status":"ERROR","event_admission":"SKIP","commands":[],"cases":{},
               "source_revision":subprocess.check_output(["git","rev-parse","HEAD"],
                                                         cwd=ROOT,text=True).strip(),
               "inputs_sha256":{}}
    def invoke(args, log):
        args = list(map(str,args))
        before = time.monotonic()
        with log.open("w") as stream:
            process = subprocess.run(args,cwd=ROOT,stdout=stream,stderr=subprocess.STDOUT,timeout=180)
        receipt["commands"].append({"argv":args,"returncode":process.returncode,
                                    "wall_seconds":time.monotonic()-before,
                                    "log":str(log)})
        if process.returncode:
            raise RuntimeError(log.read_text().strip() or f"failed command, see {log}")

    try:
        binary = output / "piston-sep"
        flags = [os.environ.get("CXX","c++"),"-std=c++17","-Wall","-Wextra","-Wpedantic","-Werror",
                 *("-I"+str(p) for p in headers)]
        flags.extend(("-O1","-g","-fsanitize=address,undefined","-no-pie")
                     if sanitize else ("-O2",))
        for i,source in enumerate(sources):
            dep=output/f"source-{i}.d"
            invoke([*flags,"-MM","-MF",dep,source],output/f"source-{i}.log")
            for name in dep.read_text().replace("\\\n"," ").split(":",1)[1].split():
                path=(ROOT/name).resolve()
                receipt["inputs_sha256"][str(path)]=sha(path)
        for path in (Path(__file__).resolve(),DESIGN,HERE/"shock_state_readback.py"):
            receipt["inputs_sha256"][str(path)]=sha(path)
        invoke([*flags,*sources,"-o",binary],output/"build.log")
        receipt["executable_sha256"]=sha(binary)
        configuration=json.loads(DESIGN.read_text())
        profiles=[]
        for case in datasets:
            inputs=[(case/name).resolve() for name in ("cells.csv","zones.csv","timeline.csv")]
            piston_receipt=(case.parent/"receipt.json").resolve()
            receipt["inputs_sha256"][str(piston_receipt)]=sha(piston_receipt)
            source=json.loads(piston_receipt.read_text())
            if source["schema"]!="bastille-piston-prehistory-receipt-v1" or source["status"]!="PASS":
                raise ValueError(f"piston run has no accepted engineering receipt: {case}")
            provenance,=(row["sha256"] for row in source["cases"] if row["label"]==case.name)
            for path in inputs:
                digest=sha(path)
                if digest!=provenance[path.name]:
                    raise ValueError(f"piston profile digest disagrees with the run receipt: {path}")
                receipt["inputs_sha256"][str(path)]=digest
            profiles.append((case.name,*read_piston(case,configuration)))
        for label,join,frames,stopped in ([("analytic",*fixture())] if verify else profiles):
            layout=output/f"{label}.profile"
            save_layout(layout,configuration["numerics"]["solid_angle_sr"],join,frames)
            entries={}
            # Keep time and momentum fixed in the spatial study. Pair
            # the legacy and thin shock-cell geometries at 64 cells per
            # side, then hold the thin width fixed while refining sides.
            if work_study:
                controls = [(64, 15, 5.e5, False), (64, 15, 5.e5, True),
                            *((n, 15, 5.e3, True) for n in (64, 128, 256))]
            elif verify:
                controls = [(20, 30, 5.e5, False), (40, 15, 5.e5, False),
                            (40, 15, 5.e5, True)]
            else:
                controls = [(32, 30, 5.e5, False), (64, 15, 5.e5, False)]
            paired_paths = []
            for cells,step,half,shared in controls:
                key=f"n{cells}-dt{step}-half{half:g}-shared{int(shared)}"
                original=f"n{cells}-dt{step}"
                table=output/f"{label}-{key if shared or work_study else original}.csv"
                partial=table.with_suffix(".partial")
                args=[binary,layout,partial,cells,step]
                if shared:
                    args.extend((half, "shared-scattering"))
                invoke(args,table.with_suffix(".log"))
                result=summarize(partial,join,verify)
                partial.replace(table)
                entries[key if work_study or shared else str(cells)]={
                    "max_step_s":step,"shock_half_width_m":half,
                    "r0_shared_scattering":shared,"table":table.name,**result}
                if (work_study and cells==64 or verify and cells==40) and half==5.e5:
                    paired_paths.append(table)
            if paired_paths:
                check_work_control(*paired_paths)
            receipt["cases"][label]={"start_s":frames[0][0][0],"join_s":join,
                                     "end_s":frames[-1][0][0],"layout_sha256":sha(layout),
                                     "stopped_at_unresolved_cut":stopped,
                                     "resolutions":entries}
        if any(sha(Path(path))!=digest for path,digest in receipt["inputs_sha256"].items()):
            raise ValueError("piston or source inputs changed during the run")
        receipt["status"]="PASS"
        if verify:
            print("[BDAY-PISTON-SEP01] PASS source_flux_budget_and_branch_addition event=SKIP")
            print("[BDAY-PISTON-SEP02] PASS matched_scattering_changes_only_passive_arm event=SKIP")
    finally:
        (output/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify",action="store_true")
    mode.add_argument("--piston",type=Path,nargs="+")
    parser.add_argument("--sanitize",action="store_true")
    parser.add_argument("--work-study",action="store_true",
                        help="with --piston, refine the shock cell and keep R0/R1 scattering identical")
    args=parser.parse_args()
    if args.work_study and not args.piston:
        parser.error("--work-study requires --piston")
    run(args.output,args.piston or [],args.verify,args.sanitize,args.work_study)
