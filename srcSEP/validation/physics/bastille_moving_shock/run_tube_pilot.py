"""Run the frozen Bastille full-domain grid pilot and prepare data evidence."""

import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from datetime import timedelta
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0, str(ROOT / "srcSEP/test/event_2000_07_14"))
from prepare_event import ARCHIVE, prepare, utc

DESIGN = HERE / "pilot_design_v1_review3.json"
DESIGN_SHA = "7896f4e29fdd405625246c9ca6560b81f6dd85f1bd584adbfff702e7640667f7"
FIELD_SHA = "5b9629e26018b0ad6749182be20ae44961b0aab235442f574e6842ee0e5aaa0b"
END_S = 100272
CUTS = (("2000-07-14T16:00:00Z", "2000-07-14T17:00:00Z"),
        ("2000-07-15T13:00:00Z", "2000-07-15T14:00:00Z"))
CLOCK = utc("2000-07-14T10:45:48Z")
BANDS = (10, 30, 50, 60, 100)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(out):
    """Build isolated static libraries and one strict C++ driver."""
    coronal = ROOT / "src/models/sep_coronal_cme"
    front = ROOT / "src/models/sep_corona_swcme"
    compiler = os.getenv("CXX", "g++")
    executable = out / "tube-pilot"
    commands = [
        ["make", "-C", coronal, "lib", f"BUILD={out/'coronal'}"],
        ["make", "-C", front, "lib", f"BUILD={out/'front'}"],
        [compiler, "-O2", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
         f"-I{front}", f"-I{front/'include'}", f"-I{coronal/'include'}",
         f"-I{coronal.parent/'sep_common'}", HERE/"tube_pilot.cpp",
         out/"front/libsep_corona_swcme.a", out/"coronal/libsep_coronal_cme.a", "-o", executable],
    ]
    with (out/"build.log").open("w") as log:
        subprocess.run([compiler, "--version"], stdout=log, check=True)
        for command in commands:
            log.write(json.dumps(list(map(str,command)))+"\n")
            log.flush()
            subprocess.run(command, cwd=ROOT, stdout=log, stderr=log, check=True)
    return executable


def seal(out, case, end, refine, q_resolution, design, first_crossings):
    """Seal the exact analytic event and parameters before opening SEP fluxes.

    The two endpoint knots give exactly constant speed under the same PCHIP
    resolver. Their secant replaces the front history without modifying wind.
    """
    family, fraction, absorbing = case
    deck = (HERE/"conditional.event").read_text()
    if family == "constant-speed":
        deck = deck.replace("history.knot_times_s = 0,1439,2926,100272",
                            "history.knot_times_s = 0,100272")
        deck = deck.replace("history.knot_radii_m = 3624597000,6136074000,8522325000,149597870700",
                            "history.knot_radii_m = 3624597000,149597870700")
        if "1439" in deck or "6136074000" in deck:
            raise ValueError("constant-speed control did not replace its designated knots")
    o = design["nominal_shared_with_P3"]
    g = design["pilot_downstream_support"]
    out.mkdir()
    (out/"conditional.event").write_text(deck)
    (out/"analytic_quadrupole.csv").write_bytes((HERE/"analytic_quadrupole.csv").read_bytes())
    # Numerical refinement halves the host step and increases both mesh
    # resolutions. The three deciding variants use a common refinement.
    operands = (fraction, 60/refine, end, o["trial_seed_fraction"], o["seed_kinetic_MeV"],
                g["proxy_normal_depth_m_at_1au"], g["geometry"]["relative_radius_error_limit"],
                o["confinement_normal_m"], o["transition_normal_m"],
                o["accelerator_kappa_perp_over_parallel"], *o["bohm_factors_upstream_downstream"],
                o["lambda_reference_AU"], o["reference_proton_kinetic_MeV"],
                q_resolution*refine, refine, int(absorbing), int(family!="no-cooling"),
                int(first_crossings))
    (out/"parameters.txt").write_text(" ".join(map(str,operands))+"\n")
    return {key:digest(out/key) for key in ("conditional.event","analytic_quadrupole.csv","parameters.txt")}


def load_history(path, stop):
    """Require contiguous accepted steps after the explicitly empty start."""
    with path.open(newline="") as stream:
        rows = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
    if not rows or rows[-1]["stop_s"]!=stop:
        raise ValueError("pilot history did not reach its stop")
    for i,row in enumerate(rows):
        if (not all(map(math.isfinite,row.values())) or row["stop_s"]<=row["start_s"]
                or (i and row["start_s"]!=rows[i-1]["stop_s"])):
            raise ValueError("non-finite or discontinuous accepted pilot history")
    return rows


def passive_balance(rows, switch):
    """Check source-off transfer and transport in protons and joules.

    The first passive row starts with the final active inventory, so this
    independent recount detects missing or duplicated remap weight too.
    """
    split = next(i for i, row in enumerate(rows) if row["start_s"] >= switch)
    before, tail = rows[split-1], rows[split:]
    if not (split and before["active"] == 1 and before["stop_s"] == switch
            and tail[0]["start_s"] == switch and before["inventory"] > 0):
        raise ValueError("passive phase has no conserved handoff at the shock stop")
    number_keys = ("upstream_loss", "downstream_loss", "momentum_loss")
    energy_keys = ("upstream_loss_J", "downstream_loss_J", "momentum_loss_J")
    source_keys = ("active", "seed_per_s_per_Wb", "seeds", "seed_J", "shock_J")
    if any(row[key] != 0 for row in tail for key in source_keys):
        raise ValueError("seed source or shock work found in passive history")
    errors = []
    for previous, row in zip([before, *tail], tail):
        number = row["inventory"] + math.fsum(row[k] for k in number_keys)
        energy = row["inventory_J"] + math.fsum(row[k] for k in energy_keys)
        work = row["smooth_J"]
        errors.append(max(abs(number-previous["inventory"])/previous["inventory"],
                          abs(energy-previous["inventory_J"]-work)
                          /(previous["inventory_J"]+abs(work))))
    return {"start_s":switch, "steps":len(tail), "max_relative_balance_error":max(errors),
            "initial_number_per_Wb":before["inventory"],
            "final_number_per_Wb":tail[-1]["inventory"],
            "inner_exit_per_Wb":math.fsum(row["upstream_loss"] for row in tail),
            "outer_exit_per_Wb":math.fsum(row["downstream_loss"] for row in tail)}


def run_case(executable, path, stop, passive_seconds=0):
    cmd=[executable,path,path/"parameters.txt",path/"history.csv",path/"spectra.csv"]
    if passive_seconds:
        cmd.extend((path/"hourly.csv", str(passive_seconds)))
    start=time.monotonic()
    with (path/"process.log").open("w") as log:
        log.write(json.dumps(list(map(str,cmd)))+"\n")
        log.flush()
        result=subprocess.run(cmd,stdout=log,stderr=log)
    if result.returncode:
        return {"status":"ERROR","wall_s":time.monotonic()-start,
                "exit":result.returncode,"log":str(path/"process.log")}
    rows=load_history(path/"history.csv",stop+passive_seconds)
    # Recount the terminal balances independently from exported cumulative
    # histories. Mesh initialization has zero event inventory by contract.
    total=lambda key:math.fsum(r[key] for r in rows)
    number=total("seeds")
    energy=total("seed_J")+total("shock_J")
    represented_n=rows[-1]["inventory"]+sum(total(k) for k in
                                            ("upstream_loss","downstream_loss","momentum_loss"))
    represented_e=rows[-1]["inventory_J"]+sum(total(k) for k in
        ("upstream_loss_J","downstream_loss_J","momentum_loss_J"))-total("smooth_J")
    number_error=abs(represented_n/number-1)
    energy_error=abs(represented_e/energy-1)
    power=max(r["seed_plus_work_fraction"] for r in rows)
    ledger=max(max(r["number_residual"],r["energy_residual"]) for r in rows)
    passive=passive_balance(rows,stop) if passive_seconds else {}
    result={"status":"PASS" if max(number_error,energy_error,ledger,
                         passive.get("max_relative_balance_error",0))<=1e-8 else "FAIL",
            "wall_s":time.monotonic()-start,"start_s":rows[0]["start_s"],"steps":len(rows),
            "max_interval_ledger_error":ledger,"number_error":number_error,"energy_error":energy_error,
            "max_seed_plus_work_fraction":power,"test_particle_screen":"PASS" if power<=.01 else "FAIL",
            "history_sha256":digest(path/"history.csv"),"spectra_sha256":digest(path/"spectra.csv")}
    if passive_seconds:
        result.update(passive=passive,hourly_sha256=digest(path/"hourly.csv"))
    return result


def average(rows, key, start, stop):
    """Use the complete UTC interval with conservative overlap in time.

    Endpoint right-rule intensities inherit the first-order time error of
    the grid update. Gross upward crossings are step counts, so convert
    to rates before splitting a step. The pre-activation event is empty.
    """
    vals=[]
    for row in rows:
        a,b=row["start_s"],row["stop_s"]
        width=min(b,stop)-max(a,start)
        if width>0:
            val=row[key]/(b-a) if key.startswith(("gross_","first_shock_")) else row[key]
            vals.append(width*val)
    if start<0 or stop>rows[-1]["stop_s"] or stop<=start:
        raise ValueError("exposure lies outside pilot time coverage")
    return math.fsum(vals)/(stop-start)


def hours(rows):
    cuts=[tuple((utc(t)-CLOCK).total_seconds() for t in hour) for hour in CUTS]
    keys=[f"j_gt_{e}" for e in BANDS]+[f"gross_upward_{e}" for e in (10,30,100)]
    if "first_shock_upward_10" in rows[0]:
        keys.extend(f"first_shock_upward_{e}" for e in (10,30,100))
    result={key:[average(rows,key,a,b) for a,b in cuts] for key in keys}
    for e in BANDS:
        a,b=result[f"j_gt_{e}"]
        result[f"log_change_gt_{e}"]=math.log(b/a) if min(a,b)>0 else None
    d10,d100=result["log_change_gt_10"],result["log_change_gt_100"]
    result["hardness_log_change"]=None if d10 is None or d100 is None else d100-d10
    return result


def boundary_screen(values):
    """Use the two revision-3 differences against full zero-gradient.

    These are point estimates from a sizing grid. Numerical uncertainty
    and an omitted-tail bound are still required to pass the formal gate.
    """
    results={}
    for family in ("nominal","no-cooling","constant-speed"):
        baseline=values.get((family,1,False))
        if baseline is None:
            continue
        decisions={}
        for label,case in (("full_absorbing",(family,1,True)),
                           ("half_zero_gradient",(family,.5,False))):
            arm=values.get(case)
            if arm is None:
                continue
            differences={}
            for key, ref in baseline.items():
                if isinstance(ref,list):
                    differences[key]=[b/a-1 if a else None for a,b in zip(ref,arm[key])]
                elif ref is not None and arm[key] is not None:
                    differences[key]=arm[key]-ref
            decisions[label]=differences
        results[family]=decisions
    return results


def prepare_data(out, archive):
    """Prepare the archived GOES/ACE exposure table after all model runs.

    Keep the observed particle data separate until the event admission
    function has a supported geometry, sheath and operator. The existing
    preparation routine provides a quantitative shock-arrival comparison.
    """
    result=prepare(archive)
    (out/"data-preparation.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    rows=result["radiation_exposures"]
    observed={}
    for e in (10,30,50,60,100):
        channel=f">{e} MeV"
        means=[]
        for a,b in CUTS:
            eligible=[r for r in rows if r["instrument"]=="EPS" and r["channel"]==channel
                      and r["mask"]=="nominal_time_overlap_only" and a<=r["start_utc"]
                      and r["stop_utc"]<=b and r["observed_archive_value"] is not None]
            stamps={utc(a)+timedelta(minutes=5*i) for i in range(12)}
            if len(eligible)!=12 or {utc(r["start_utc"]) for r in eligible}!=stamps:
                means.append(None)
            else:
                means.append(math.fsum(r["observed_archive_value"] for r in eligible)/12)
        observed[channel]={"hourly_mean_pfu":means,"log_change":
                           math.log(means[1]/means[0]) if all(v and v>0 for v in means) else None}
    a,b=observed[">10 MeV"]["log_change"],observed[">100 MeV"]["log_change"]
    observed["hardness_log_change"]=b-a if a is not None and b is not None else None
    (out/"observed-goes-hours.json").write_text(json.dumps(observed,indent=2,allow_nan=False)+"\n")
    return {"status":result["status"],"verified_files":result["manifest_files_verified"],
            "timing":result["L1_timing"],"particle_comparison":"SKIP",
            "reason":"Conditional equatorial geometry and sheath. Native handoff, precision, response and P3 admission gates open."}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    parser.add_argument("--suite",choices=("smoke","matrix","production","decay"),default="smoke")
    parser.add_argument("--passive-hours",type=float,default=0,
                        help="append prescribed Parker transport with the shock source off")
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--production-refinement", type=int, choices=(1,2), default=1,
                        help="mesh and time refinement for the separate first-crossing campaign")
    parser.add_argument("--archive",type=Path,default=ARCHIVE)
    parser.add_argument("--executable",type=Path,help="use an already built version and record its hash")
    args=parser.parse_args()
    out=args.out.resolve()
    if args.jobs<1:
        parser.error("jobs must be positive")
    passive_seconds=args.passive_hours*3600
    if (not math.isfinite(passive_seconds) or passive_seconds<0
            or (args.suite=="decay" and not passive_seconds)
            or (passive_seconds and args.suite not in ("smoke","decay"))):
        parser.error("passive hours must be positive for decay and are optional for smoke")
    out.mkdir(parents=True)
    if (digest(DESIGN)!=DESIGN_SHA or digest(HERE/"analytic_quadrupole.csv")!=FIELD_SHA):
        raise ValueError("modified pilot design or field")
    design=json.loads(DESIGN.read_text())
    if digest(HERE/"conditional.event")!=design["pilot_background_only"]["input_sha256"]:
        raise ValueError("modified pilot event")
    executable=args.executable.resolve() if args.executable else build(out)
    geometry=design["pilot_downstream_support"]
    # The short linked smoke includes nominal activation and stops at the
    # end of the first model hour. Both ends exercise the same tube metric.
    # The full matrix includes controls and a finer nominal deciding trio.
    cases=[("nominal", f, b) for f in (1,) for b in (False,True)]
    if args.suite=="matrix":
        cases=[(family,f,b) for family in ("nominal","no-cooling","constant-speed")
               for f in geometry["trial_fractions_of_maximum"] for b in (False,True)]
    stop=3600 if args.suite=="smoke" else END_S
    specs=[(case,1) for case in cases]
    if args.suite=="matrix":
        specs.extend((case,2) for case in (("nominal",1,False),("nominal",1,True),
                                          ("nominal",.5,False)))
    if args.suite=="production":
        specs=[(case,args.production_refinement)
               for case in (("nominal",1,False),("nominal",1,True),("nominal",.5,False))]
    if args.suite=="decay":
        # Carry all three deciding upstream histories into the same ambient
        # decay control, and retain a coarser nominal run to size grid error.
        specs=[(("nominal",1,False),1),(("nominal",1,False),2),
               (("nominal",1,True),2),(("nominal",.5,False),2)]
    receipt={"suite":args.suite,"scope":"conditional deterministic full-domain grid",
             "source_revision":subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
             "design_sha256":digest(DESIGN),"executable_sha256":digest(executable),
             "source_sha256":{str(p.relative_to(ROOT)):digest(p) for p in
                (Path(__file__).resolve(),HERE/"tube_pilot.cpp",
                 ROOT/"src/models/sep_coronal_cme/src/matched_shock_transport.cpp",
                 ROOT/"src/models/sep_coronal_cme/include/sep_coronal_cme/matched_shock_transport.h")},
             "jobs":args.jobs,"cases":{}}
    if passive_seconds:
        receipt["passive_control"]={"start_s":stop,"stop_s":stop+passive_seconds,
            "model":"fixed equatorial Parker wind with zero source and no compression jump",
            "radius_AU_at_1au_switch":[0.5,2.0],"physics_qualification":"SKIP"}
    work=[]
    for case, refinement in specs:
        family,f,absorbing=case
        name=f"{family}-{f:g}-{'absorbing' if absorbing else 'outflow'}-r{refinement}"
        path=out/name
        receipt["cases"][name]={"input_hashes":
            seal(path,case,stop,refinement,64,design,args.suite not in ("matrix","decay"))}
        work.append((case,refinement,name,path))
    (out/"sealed.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    values={1:{},2:{}}
    started=time.monotonic()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures=[pool.submit(run_case,executable,path,stop,passive_seconds) for _,_,_,path in work]
        for (case,refinement,name,path),future in zip(work,futures):
            summary=future.result()
            receipt["cases"][name].update(summary)
            if args.suite!="smoke" and summary["status"]=="PASS":
                values[refinement][case]=hours(load_history(path/"history.csv",stop+passive_seconds))
                receipt["cases"][name]["model_only_hours"]=values[refinement][case]
            # A terminated campaign retains substantiated completed cases.
            # Rename only after serializing a complete JSON progress record.
            staging=out/"partial.next.json"
            staging.write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
            staging.replace(out/"partial.json")
            print(f"{name} {summary['status']} {summary['wall_s']:.2f} s",flush=True)
    receipt["process_wall_s"]=time.monotonic()-started
    passed=all(case["status"]=="PASS" for case in receipt["cases"].values())
    if args.suite!="smoke":
        receipt["boundary_sizing_by_refinement"]={r:boundary_screen(v) for r,v in values.items()}
        try:
            receipt["data"]=prepare_data(out,args.archive)
        except FileNotFoundError as error:
            receipt["data"]={"status":"SKIP","reason":str(error)}
        receipt["physics_qualification"]="SKIP"
    else:
        # A separate gate catches an ignored absorbing flag. It also prevents
        # the test from passing solely by propagating an empty population.
        a,b=([r for r in load_history(path/"history.csv",stop+passive_seconds) if r["active"]]
             for _,_,_,path in work)
        # At the short remote end even a very small occupation is enough to
        # produce a larger absorbing flux than the zero-gradient flux.
        delta=math.fsum(r["downstream_loss"] for r in b)-math.fsum(r["downstream_loss"] for r in a)
        boundary_ok=(delta>0 and a[-1]["inventory"]>0 and
                     all(r["test_particle_screen"]=="PASS" for r in receipt["cases"].values()))
        # The never-crossed copy may remove only an otherwise counted
        # upward crossing. With continued injection it must count a
        # positive mark at each cut and never exceed gross crossings.
        for rows in (a,b):
            for e in (10,30,100):
                first=[r[f"first_shock_upward_{e}"] for r in rows]
                gross=[r[f"gross_upward_{e}"] for r in rows]
                boundary_ok &= (math.fsum(first)>0 and
                                all(0<=f<=g*(1+1e-12) for f,g in zip(first,gross)))
        receipt["smoke_absorbing_loss_difference"]=delta
        print(f"[BDAY-T01] {'PASS' if boundary_ok else 'FAIL'} "
              f"moving-grid closed ledgers and distinct absorbing loss {delta:.6g}")
        if passive_seconds:
            print(f"[BDAY-T02] {'PASS' if passed else 'FAIL'} "
                  "conservative handoff and zero seed or shock work during passive transport")
        passed=passed and boundary_ok
    (out/"results.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    return 0 if passed else 1


if __name__=="__main__":
    raise SystemExit(main())
