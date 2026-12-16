"""Run the deterministic, prescribed-scattering Bastille continuation."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from dataclasses import dataclass
import json
import math
from pathlib import Path
import re
import subprocess
import time

from run_tube_pilot import CLOCK, DESIGN, END_S, HERE, ROOT, build, digest, load_history, utc

CONTINUATION = HERE / "beyond_1au_design_v1_review3.json"
AU = 149597870700
HOUR = 3600
SCOPE = "connected analytic engineering geometry; observational validation SKIP"


@dataclass(frozen=True)
class Case:
    name: str
    broad: bool = True
    parker: bool = True
    gamma_km: float = 0
    ratio: float = 1
    outer_au: float = 3
    inner_au: float = 0.5
    refine: int = 1
    step_seconds: float = 0
    bins_per_decade: int = 0
    absorbing: bool = False
    zero_work: bool = False
    audit: bool = False
    resonant: bool = False


def cases(suite):
    if suite == "post-passage":
        # The frozen engineering geometry is common. Match at fixed
        # downstream closure to isolate the effect of the upstream law.
        return (*(
            Case(f"{upstream}-{downstream}", broad=False,
                 parker=downstream=="parker", resonant=upstream=="resonant")
            for upstream in ("thin", "resonant") for downstream in ("parker", "bohm")
        ), Case("resonant-parker-zero-work", broad=False, resonant=True, zero_work=True),
            Case("broad-parker"), Case("resonant-parker-refined", broad=False, resonant=True, refine=2),
            Case("resonant-parker-extended-caps", broad=False, resonant=True, outer_au=3.5, inner_au=.35))
    if suite == "smoke":
        return (Case("thin-parker-audit", broad=False, audit=True),
                Case("thin-parker-zero-work", broad=False, zero_work=True, absorbing=True))
    if suite == "first-segment":
        return (Case("broad-parker"), Case("broad-parker-anisotropic", ratio=.1),
                Case("broad-parker-refined", refine=2),
                Case("broad-parker-time30", step_seconds=30),
                Case("broad-parker-time15", step_seconds=15),
                Case("broad-parker-momentum", bins_per_decade=128),
                Case("broad-parker-momentum256", bins_per_decade=256),
                Case("broad-parker-anisotropic-momentum", ratio=.1, bins_per_decade=128),
                Case("broad-parker-anisotropic-momentum256", ratio=.1, bins_per_decade=256))
    # Four common-front scattering cases, the two alternate post-NEAR
    # drag histories and the local accelerator tensor sensitivity.
    nominal = tuple(Case(f"{width}-{remote}", broad=width == "broad", parker=remote == "parker")
                    for width in ("thin", "broad") for remote in ("bohm", "parker"))
    return (*nominal, Case("broad-parker-drag-low", gamma_km=2e-8),
            Case("broad-parker-drag-high", gamma_km=1e-7),
            Case("broad-parker-anisotropic", ratio=.1),
            Case("broad-parker-refined", refine=2),
            Case("broad-parker-extended-caps", outer_au=3.5, inner_au=.35),
            Case("broad-parker-inner-absorbing", absorbing=True),
            Case("broad-parker-zero-work", zero_work=True))


def write_inputs(folder, case, stop, continuation, inherited, suite):
    # Expand ambient radial coverage only. The data-driven pre-passage
    # provider keeps the same clock, knot radii and terminal speed.
    folder.mkdir()
    source = (HERE / "conditional.event").read_text()
    deck, replacements = re.subn(r"(?m)^  domain\.coverage_radius_m = [0-9]+$",
                                 f"  domain.coverage_radius_m = {int(3.65 * AU)}", source)
    if replacements != 1:
        raise ValueError("unexpected Bastille ambient coverage declaration")
    (folder / "conditional.event").write_text(deck)
    (folder / "analytic_quadrupole.csv").write_bytes((HERE / "analytic_quadrupole.csv").read_bytes())
    o = inherited["nominal_shared_with_P3"]
    g = inherited["pilot_downstream_support"]
    # Separate time and momentum controls tile the same physical volume.
    # The combined refinement also halves the spatial spacing locally.
    step=case.step_seconds or 60/case.refine
    bins=case.bins_per_decade or (20 if suite=="smoke" else 64)*case.refine
    transverse = (1, step, stop, o["trial_seed_fraction"], o["seed_kinetic_MeV"],
                  g["proxy_normal_depth_m_at_1au"], g["geometry"]["relative_radius_error_limit"],
                  o["confinement_normal_m"], o["transition_normal_m"],
                  o["accelerator_kappa_perp_over_parallel"], *o["bohm_factors_upstream_downstream"],
                  o["lambda_reference_AU"], o["reference_proton_kinetic_MeV"],
                  bins, case.refine,
                  int(case.absorbing), 1, 0)
    f = continuation["front"]
    anchor = (utc(f["near_anchor_provisional_utc"])-CLOCK).total_seconds()
    extra = (END_S, anchor, AU*f["near_anchor_radius_approx"], case.gamma_km/1000,
             1000*f["reference_radial_wind"], AU*case.outer_au, AU*case.inner_au,
             case.ratio, int(case.broad), int(case.parker), int(case.zero_work), int(case.audit))
    if case.resonant:
        extra += (0, 0, "resonant-v1")
    for name, fields in (("parameters.txt", transverse), ("continuation.txt", extra)):
        (folder / name).write_text(" ".join(map(str, fields))+"\n")
    return {name: digest(folder/name) for name in
            ("conditional.event", "analytic_quadrupole.csv", "parameters.txt", "continuation.txt")}


def read_cohorts(path):
    with path.open(newline="") as stream:
        return [{key:float(value) for key,value in row.items()} for row in csv.DictReader(stream)]


def verify(folder, case, stop):
    history = load_history(folder/"history.csv", stop)
    cohorts = read_cohorts(folder/"cohorts.csv")
    post = [row for row in history if row["start_s"] >= END_S]
    if not cohorts or len(cohorts) != len(post) or cohorts[0]["start_s"] != END_S:
        raise ValueError("missing crossing state or cohort history")
    if any(not all(map(math.isfinite, r.values())) for r in cohorts):
        raise ValueError("non-finite cohort result")
    keys = [f"{which}_{kind}_residual" for which in ("earlier","fresh") for kind in ("number","energy")]
    def sum_history(field):
        return math.fsum(row[field] for row in history)
    cohort_error = max(row[k] for row in cohorts for k in keys+["superposition_relative"])
    max_spectral_discrepancy = 0.
    for row, interval in zip(cohorts, post):
        if (row["start_s"],row["stop_s"]) != (interval["start_s"],interval["stop_s"]):
            raise ValueError("the paired cohorts used different accepted intervals")
        for band in (10,30,100):
            expected = interval[f"j_gt_{band}"]
            actual = row[f"earlier_gt_{band}"]+row[f"fresh_gt_{band}"]
            max_spectral_discrepancy = max(max_spectral_discrepancy,
                abs(expected-actual)/max(expected,actual,1e-300))
            if min(row[f"earlier_gt_{band}"], row[f"fresh_gt_{band}"]) < 0:
                raise ValueError("negative intensity")
    total = sum_history("seeds")
    energy = sum_history("seed_J")+sum_history("shock_J")
    losses = sum(sum_history(k) for k in ("upstream_loss","downstream_loss","momentum_loss"))
    energy_losses = sum(sum_history(k) for k in ("upstream_loss_J","downstream_loss_J","momentum_loss_J"))
    balance = max(abs((history[-1]["inventory"]+losses)/total-1),
                  abs((history[-1]["inventory_J"]+energy_losses-sum_history("smooth_J"))/energy-1))
    power = max(r["seed_plus_work_fraction"] for r in history)
    crossing=next(row for row in history if row["stop_s"]==END_S)
    checkpoint=read_cohorts(folder/"crossing.csv")
    if not checkpoint or any(r["elapsed_s"]!=END_S or r["fresh_per_m3"]!=0
                             or r["earlier_per_m3"]<0 or not all(map(math.isfinite,r.values()))
                             for r in checkpoint):
        raise ValueError("invalid persisted crossing state")
    number_at_crossing=math.fsum(r["volume_m3_per_Wb"]*r["earlier_per_m3"] for r in checkpoint)
    energy_at_crossing=math.fsum(r["volume_m3_per_Wb"]*r["earlier_per_m3"]*r["center_kinetic_J"]
                                 for r in checkpoint)
    checkpoint_error=max(abs(number_at_crossing/crossing["inventory"]-1),
                         abs(energy_at_crossing/crossing["inventory_J"]-1))
    zero_correct = not case.zero_work or all(r["earlier_shock_J"]==r["fresh_shock_J"]==r["fresh_seeds"]==0
                                            for r in cohorts)
    active = case.zero_work or max(r["fresh_seeds"] for r in cohorts) > 0
    qualified = (max(cohort_error,balance,max_spectral_discrepancy,checkpoint_error)<=1e-8
                 and zero_correct and active)
    return dict(status="PASS" if qualified else "FAIL", steps=len(history), cohort_steps=len(cohorts),
                ledger_relative=balance, cohort_relative=cohort_error,
                superposition_relative=max(row["superposition_relative"] for row in cohorts),
                combined_spectrum_relative=max_spectral_discrepancy, test_particle_energy_fraction=power,
                crossing_checkpoint_relative=checkpoint_error,
                test_particle_screen="PASS" if power<=.01 else "FAIL", final_radius_AU=history[-1]["R_m"]/AU,
                earlier_shock_J_per_Wb=math.fsum(r["earlier_shock_J"] for r in cohorts),
                fresh_seeds_per_Wb=math.fsum(r["fresh_seeds"] for r in cohorts),
                zero_work_consistent=zero_correct, outcomes_sha256={name:digest(folder/name) for name in
                    ("history.csv","hourly.csv","spectra.csv","cohorts.csv","cohort-hourly.csv","crossing.csv")})


def run(output, executable, case, stop, continuation, inherited, suite):
    folder=output/case.name
    prepared=write_inputs(folder,case,stop,continuation,inherited,suite)
    cmd=[executable,folder,folder/"parameters.txt",folder/"history.csv",folder/"spectra.csv",
         folder/"hourly.csv","--beyond-1au"]
    start=time.monotonic()
    with (folder/"process.log").open("w") as log:
        log.write(json.dumps(list(map(str,cmd)))+"\n")
        log.flush()
        process=subprocess.run(cmd,stdout=log,stderr=log)
    try:
        result=verify(folder,case,stop) if not process.returncode else dict(status="ERROR",exit=process.returncode)
    except (OSError,ValueError) as failure:
        result=dict(status="ERROR",reason=str(failure))
    result.update(inputs_sha256=prepared, wall_s=time.monotonic()-start, configuration=vars(case))
    (folder/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(f"{case.name} {result['status']} in {result['wall_s']:.0f} s",flush=True)
    return case.name,result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--suite",choices=("smoke","first-segment","campaign","post-passage"),default="campaign")
    parser.add_argument("--case",action="append",help="select named cases within the chosen suite")
    parser.add_argument("--stop-at",help="alternative UTC cutoff for first-segment or post-passage controls")
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--executable",type=Path)
    arguments=parser.parse_args()
    output=arguments.output.resolve()
    output.mkdir(parents=True)
    matrix=cases(arguments.suite)
    if arguments.case:
        matrix=tuple(case for case in matrix if case.name in arguments.case)
        if {case.name for case in matrix} != set(arguments.case):
            parser.error("unknown case for chosen suite")
    if arguments.jobs<1:
        parser.error("jobs must be positive")
    executable=arguments.executable.resolve() if arguments.executable else build(output)
    continuation=json.loads(CONTINUATION.read_text())
    if digest(DESIGN) != continuation["inherited_pilot"]["sha256"]:
        raise ValueError("the inherited pre-passage design hash changed")
    inherited=json.loads(DESIGN.read_text())
    stop=(utc(continuation["front"]["end_utc"])-CLOCK).total_seconds()
    if arguments.suite == "first-segment":
        stop=(utc(continuation["reachability_sizing"]["sheath_end_utc"])-CLOCK).total_seconds()
    if arguments.stop_at:
        selected_stop=(utc(arguments.stop_at)-CLOCK).total_seconds()
        maximum=(utc(continuation["front"]["end_utc"])-CLOCK).total_seconds()
        if arguments.suite not in ("first-segment","post-passage") or not END_S<selected_stop<=maximum:
            parser.error("--stop-at requires a first-segment or post-passage control within the continuation")
        stop=selected_stop
    if arguments.suite == "smoke":
        stop=END_S+5*60
    source_hashes={str(path.relative_to(ROOT)):digest(path) for path in
        (Path(__file__).resolve(),HERE/"tube_pilot.cpp",HERE/"post_passage_scattering.h",
         ROOT/"src/models/sep_coronal_cme/src/matched_shock_transport.cpp",
         ROOT/"src/models/sep_coronal_cme/include/sep_coronal_cme/matched_shock_transport.h")}
    receipt=dict(scope=SCOPE,suite=arguments.suite,stop_s=stop,crossing_s=END_S,
        workers=arguments.jobs, executable_sha256=digest(executable), source_hashes=source_hashes,
        revision=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
        design_sha256=digest(CONTINUATION))
    (output/"configuration.json").write_text(json.dumps(receipt,indent=2)+"\n")
    with ThreadPoolExecutor(max_workers=arguments.jobs) as pool:
        results=dict(pool.map(lambda case:run(output,executable,case,stop,continuation,inherited,
                                              arguments.suite),matrix))
    receipt["cases"]=results
    (output/"results.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    passed=all(r["status"]=="PASS" for r in results.values())
    print(f"[BDAY-T03] {'PASS' if passed else 'FAIL'} beyond-1-AU cohort transport and ledgers")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
