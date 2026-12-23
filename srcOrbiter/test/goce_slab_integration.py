#!/usr/bin/env python3
"""Read archived linked GOCE slab/groove results without altering their dispositions."""

import argparse
from collections import Counter
from copy import deepcopy
import json
import math
from pathlib import Path
import shutil
import statistics

import numpy as np

import goce_drifting_slab as slab
import goce_slab_single_species as pure
from goce_slab_exposure import CASES as STARTUP_CASES, read_windows
from goce_slab_round3_runs import groove_report, mixture_report, native_result


CAMPAIGNS = {
    "v2_original": "goce-v2-slab-20261222-mpi",
    "v2_startup": "goce-v2-slab-round1-20261222",
    "v4_mixed": "goce-v4-v5-slab-round2-20261222",
    "v4_pure_o": "goce-v4-pure-o-round2-20261222",
    "v5_pure": "goce-v5-pure-round2-20261222",
    "v6": "goce-v6-round3-native-20261222",
    "v7": "goce-v7-round3-native-20261222",
}
OXYGEN = "O_NRLMSIS"
FORCE_LIMIT = 4.0
DRAG_LIMIT = 1.959963984540054


def load(path):
    return json.loads(path.read_text())


def require_equal(actual, expected, reason):
    if actual != expected:
        raise ValueError(reason)


def verify_digest(path, expected):
    if slab.digest(path) != expected:
        raise ValueError(f"Changed archived input or reference: {path}")


def verify_limits(plan, drag=True):
    limit_key = "component_sigma_limit" if drag else "force_limit_sigma"
    require_equal(plan[limit_key], FORCE_LIMIT, "Archived Cartesian force threshold changed")
    if drag:
        require_equal(plan["drag_sigma_limit"], DRAG_LIMIT, "Archived pointwise drag threshold changed")


def verify_case(work, job, plan):
    """Authenticate records before parsing forces or assigning gate outcomes."""
    for name, expected in (("slab.in",job["input_sha256"]),("goce.bdf",job.get("mesh_sha256",plan.get("mesh_sha256")))):
        verify_digest(work/name,expected)
    if "executable" in job:
        verify_digest(Path(job["executable"]),job["executable_sha256"])
    if "build_receipt" in job:
        verify_digest(Path(job["build_receipt"]),job["build_receipt_sha256"])
    require_equal((work/"run.status").read_text().strip(),"0",f"Native run did not complete at {work}")


def normalize(row, spec, species):
    """Use the selected gas' dynamic pressure and the exact common area."""
    force = np.array(row["force_N"])
    sig = np.array(row["sigma_force_N"])
    factor = 0.5*slab.DENSITY*slab.MASS[species]*float(np.dot(spec["velocity_m_s"],spec["velocity_m_s"])) * spec["projected_area_m2"]
    return dict(c_cartesian=(force/factor).tolist(),sigma_c_cartesian=(sig/factor).tolist(),
                c_drag=row["drag_N"]/factor,sigma_c_drag=row["sigma_drag_N"]/factor)


def carried_gates(audited, original, reason):
    """Retain historical scientific gates and validate their residual magnitudes."""
    require_equal(audited["status"],original["status"],reason)
    for gas in ("total",OXYGEN):
        row, old = audited["species"][gas],original["species"][gas]
        if not np.allclose(row["force_residual_sigma"],old["force_residual_sigma"],rtol=1e-12,atol=1e-12) or not math.isclose(
                row["drag_residual_sigma"],old["drag_residual_sigma"],rel_tol=1e-12,abs_tol=1e-12):
            raise ValueError(f"Original normalized residuals changed: {reason}, {gas}")


def audit_v2(path):
    plan = load(path/"plan.json")
    verify_limits(plan)
    original = load(path/"result-audited.json")
    require_equal(len(plan["cases"]),24,"Unexpected original V2 grid size")
    audits = {}
    for name, case in plan["cases"].items():
        verify_case(path/name,case,plan)
        result = slab.audit(path/name,name,case,plan)
        carried_gates(result,original["cases"][name],name)
        audits[name] = result
    return plan, audits


def audit_startup(path, misses):
    plan = load(path/"plan.json")
    verify_limits(plan)
    original = load(path/"report.json")
    require_equal(set(misses),set(STARTUP_CASES),"The original V2 misses do not match the frozen startup selection")
    require_equal(len(plan["cases"]),18,"Unexpected V2 startup matrix size")
    counts = {w:Counter() for w in plan["outputs"]}
    records = {}
    for name, case in plan["cases"].items():
        verify_case(path/name,case,plan)
        audited = read_windows(path/name,name,case,plan)
        for window, row in audited.items():
            carried_gates(row,original["runs"][name]["windows"][window],name)
            counts[window][row["status"]]+=1
        records[name] = dict(case=case["case"],windows=audited)
    contrasts = {}
    for case in STARTUP_CASES:
        subset = [r["windows"] for r in records.values() if r["case"]==case]
        require_equal(len(subset),3,f"Three fresh V2 exposures expected for {case}")
        contrasts[case] = {}
        for species in ("total",OXYGEN):
            paired = {"late_a_minus_early_200":[],"late_a_minus_earlier_equal_1000":[],"late_b_minus_late_a_equal_1000":[]}
            for history in subset:
                early = history["early_200"]["species"][species]["drag_N"]
                earlier = history["earlier_1000"]["species"][species]["drag_N"]
                a,b = [history[w]["species"][species]["drag_N"] for w in ("late_1000_a","late_1000_b")]
                for name,value in zip(paired,(a-early,a-earlier,b-a)):
                    paired[name].append(value)
            grouped = {}
            for key, vals in paired.items():
                m,se = statistics.mean(vals), statistics.stdev(vals)/math.sqrt(len(vals))
                earlier = original["contrasts"][case][species][key]
                if not math.isclose(m,earlier["mean_N"],rel_tol=1e-12) or not math.isclose(se,earlier["between_seed_se_N"],rel_tol=1e-12):
                    raise ValueError(f"V2 exposure contrast changed: {case}, {species}, {key}")
                grouped[key] = dict(mean_N=m,between_seed_se_N=se,descriptive_z=m/se if se else None)
            contrasts[case][species] = grouped
    return dict(native_runs=len(records),window_dispositions=counts,equal_and_unequal_exposure_contrasts=contrasts)


def audit_v4_mixed(path):
    plan = load(path/"plan.json")
    verify_limits(plan)
    original = load(path/"report.json")
    require_equal(len(plan["cases"]),28,"Unexpected V4 and V5 mixture matrix size")
    audited = {}
    variants = {}
    for name,spec in plan["cases"].items():
        verify_case(path/name,spec,plan)
        # The V6 native reader accepts the complete supplied species set
        # and audits mesh, time step, coefficients and physical state.
        job = dict(spec,name=name,group=list(slab.MASS),grid_sha256=spec["native_grid_sha256"])
        native = native_result(path/name,job,"V6")
        result = slab.audit(path/name,name,spec,dict(plan,windows=spec["windows"]))
        carried_gates(result,original["runs"][name],name)
        if spec["v4"]:
            audited[name] = result
        if spec["v5"]:
            species = spec["target_species"]
            row = next(r for r in native["gases"] if r["name"]==species)
            variants[spec["wall"],species] = normalize(row,spec,species)
    require_equal(len(audited),24,"Expected exactly 24 original V4 mixtures")
    v5 = species_pairs(variants,original["v5"])
    return plan,audited,v5


def species_pairs(variants,historical):
    pairs = {}
    for model in ("dria","cll"):
        for i,a in enumerate(pure.MATCHED):
            for b in pure.MATCHED[i+1:]:
                label = f"{model}-{a}-{b}"
                pair = pure.pair_compare(variants[model,a],variants[model,b],FORCE_LIMIT)
                require_equal(pair["status"],historical[label]["status"],f"Historical species pair changed: {label}")
                if (not np.allclose(pair["cartesian_z"],historical[label]["cartesian_z"],rtol=1e-12,atol=1e-12)
                        or not math.isclose(pair["drag_z"],historical[label]["drag_z"],rel_tol=1e-12,abs_tol=1e-12)):
                    raise ValueError(f"Historical standardized pair changed: {label}")
                pairs[label] = pair
    return pairs


def audit_pure(path, earlier=None):
    plan = load(path/"plan.json")
    verify_limits(plan)
    result = load(path/"report.json")
    columns = result["runs"] if earlier is None else result["new_runs"]
    audited = {}
    for name,job in plan["jobs"].items():
        verify_case(path/name,job,plan)
        row = pure.audit(path/name,name,job,plan)
        require_equal(row,columns[name],f"Pure archived receipt changed: {name}")
        audited[name] = row
    if earlier is None:
        variants = {(job["wall"],job["species"]):audited[n] for n,job in plan["jobs"].items()}
        return audited,species_pairs(variants,result["V5_pure_pairs"])
    for name,spec in plan["controls"].items():
        verify_digest(Path(spec["path"]),spec["sha256"])
        require_equal(earlier[name],result["acquired_controls"][name],f"Reused oxygen state changed: {name}")
        audited[name] = earlier[name]
    require_equal(len(audited),24,"Expected all 24 pure O V4 states")
    return audited


def audit_round3(path,test):
    plan = load(path/"plan.json")
    verify_limits(plan,drag=False)
    expected = 6 if test=="V6" else 36
    require_equal(len(plan["jobs"]),expected,f"Unexpected {test} native campaign size")
    original = load(path/"report.json")
    audits = {}
    for name,job in plan["jobs"].items():
        verify_case(path/name,job,plan)
        audits[name] = native_result(path/name,job,test)
        require_equal(audits[name],original["runs"][name],f"{test} native receipt changed: {name}")
    condensed = mixture_report(plan,audits) if test=="V6" else groove_report(plan,audits)
    require_equal(condensed,original["summary"],f"Historical {test} comparison changed")
    return condensed


def missed_states(plan, audits, advanced=False):
    misses = {}
    for key, audit in audits.items():
        if audit["status"]=="PASS":
            continue
        case = plan["cases"][key]
        checked = ("total",OXYGEN)
        failing = {}
        for species in checked:
            row = audit["species"][species]
            by_axis = [i for i,z in enumerate(row["force_residual_sigma"]) if abs(z)>FORCE_LIMIT]
            bad_drag = abs(row["drag_residual_sigma"])>DRAG_LIMIT
            if bad_drag or by_axis:
                failing[species] = dict(drag_gate_failed=bad_drag,drag_z=row["drag_residual_sigma"],component_axes=by_axis)
        misses[key] = dict(oxygen_speed_ratio=case["oxygen_speed_ratio"],incidence_deg=case["incidence_deg"],wall=case["wall"],
                           scored_slots=case["windows"][-1] if advanced else plan["windows"][-1],
                           burn_in_moves=sum(case["windows"][:-1])-1 if advanced else sum(plan["windows"][:-1])-1,
                           startup_bound=case.get("startup_fraction_bound"), failing_gates=failing)
    return misses


def negative_checks(archive, scratch):
    """Provoked failures use disposable copies of an actual run's files."""
    suite = archive/CAMPAIGNS["v7"]
    source = suite/"diffuse-60-r1"
    plan = load(suite/"plan.json")
    job = plan["jobs"][source.name]
    outputs = {}
    for label in ("changed_deck","missing_late_window","broken_repeat_count","flipped_native_normal"):
        work = scratch/label
        (work/"PT/plots").mkdir(parents=True)
        files = ("slab.in","goce.bdf","run.status","run.log","PT/plots/force.json","PT/plots/force-history.jsonl",
                 "PT/plots/force-components.jsonl","PT/plots/drag-coefficient-test.dat","PT/plots/SurfaceTriangulation.dat")
        normal, = source.glob("amr.sig=*.TriangulationExternalNormalVector.bin")
        for name in (*files,normal.name):
            shutil.copyfile(source/name,work/name)
        # Verify the copy first, then perturb only its selected property.
        verify_case(work,job,plan)
        native_result(work,job,"V7")
        if label=="changed_deck":
            with (work/"slab.in").open("a") as f:
                f.write("\n! Scratch proof that native input digest is enforced.\n")
            expected = "Changed archived input or reference"
        elif label=="missing_late_window":
            history = work/"PT/plots/force-history.jsonl"
            history.write_text("\n".join(history.read_text().splitlines()[:-1])+"\n")
            expected = "frozen sample schedule"
        elif label=="broken_repeat_count":
            log = work/"run.log"
            lines = log.read_text().splitlines()
            i = max(i for i,t in enumerate(lines) if t.startswith("GOCE_GROOVE_REPEAT "))
            row = json.loads(lines[i].split(" ",1)[1]); row["repeat_hits"]+=1
            lines[i] = "GOCE_GROOVE_REPEAT "+json.dumps(row)
            log.write_text("\n".join(lines)+"\n")
            expected = "force or count fails native force closure"
        else:
            norm = np.fromfile(work/normal.name,dtype=np.float64)
            norm[:3]*=-1
            norm.tofile(work/normal.name)
            expected = "mover normals differ from the oracle"
        try:
            verify_case(work,job,plan)
            native_result(work,job,"V7")
        except ValueError as exc:
            if expected not in str(exc):
                raise
            outputs[label] = dict(status="PASS",rejected=True,diagnostic=str(exc))
        else:
            raise ValueError(f"Negative archive integration test accepted {label}")
    return outputs


def manifest(archive):
    """Hash the scientific records and native plans checked by this pass."""
    keys = ("plan.json","report.json","result-audited.json","build.json","result.json","slab.in","goce.bdf","run.status",
            "force.json","force-history.jsonl","force-components.jsonl","drag-coefficient-test.dat","VolumeMesh.dat",
            "SurfaceTriangulation.dat","run.log")
    return {str(p.relative_to(archive)):slab.digest(p) for folder in CAMPAIGNS.values() for p in sorted((archive/folder).rglob("*"))
            if p.is_file() and (p.name in keys or p.name.endswith(".TriangulationExternalNormalVector.bin"))}


def integrate(archive,output):
    output.mkdir(parents=True)
    before = manifest(archive)
    roots = {key:archive/value for key,value in CAMPAIGNS.items()}
    v2p,v2 = audit_v2(roots["v2_original"])
    misses2 = missed_states(v2p,v2)
    startup = audit_startup(roots["v2_startup"],misses2)
    v4p,v4,v5mix = audit_v4_mixed(roots["v4_mixed"])
    v5force,v5 = audit_pure(roots["v5_pure"])
    v4pure = audit_pure(roots["v4_pure_o"],v5force)
    v6 = audit_round3(roots["v6"],"V6")
    v7 = audit_round3(roots["v7"],"V7")
    neg = negative_checks(archive,output/"negative")
    require_equal(manifest(archive),before,"One or more original archived records changed during readback")
    summary = dict(v2_original=Counter(r["status"] for r in v2.values()),v2_startup=startup,
                   v4_mixed=Counter(r["status"] for r in v4.values()),v4_pure_o=Counter(r["oracle_force_status"] for r in v4pure.values()),
                   v5_mixed=Counter(r["status"] for r in v5mix.values()),v5_pure=Counter(r["status"] for r in v5.values()),
                   v6=Counter(r["status"] for r in v6.values()),v7=Counter(r["status"] for r in v7.values()))
    slab.write_json(output/"report.json",dict(status="PASS",mode="read-only archive verification",independent_realizations=0,
                    archive_manifest=before,historical_outcomes=summary,negative_checks=neg,
                    miss_signatures=dict(v2_original=misses2,v4_mixed=missed_states(v4p,v4,advanced=True))))
    print("Read-only GOCE verification archive PASS",len(before),"preserved files",len(neg),"modeled negative checks")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    integrate(args.archive.resolve(),args.output.resolve())
