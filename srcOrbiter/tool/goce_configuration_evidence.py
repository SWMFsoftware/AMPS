#!/usr/bin/env python3
"""Read back corrected GOCE native runs and size a candidate sampling design."""

import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import chi2, t

from goce_burn_in import SCHEDULE
from goce_expanded_convergence import RANKS, WINDOWS, check_hash
from goce_numerical_invariance import write_csv
from goce_sampling_convergence import REPO, RUN_ROOT, read_json, sha256, write_json

PRIMARY=RUN_ROOT/"goce-convergence-mt-20261221"
BURN=RUN_ROOT/"goce-phase3a-burn-in-20261222"
FIRST=RUN_ROOT/"goce-phase3a-round1-analysis-gq7FHbt3"
SECOND=RUN_ROOT/"goce-phase3a-round2-20261222/analysis-final"
INTERIOR=RUN_ROOT/"goce-phase3a-interior-injection-20261222/analysis-final"
BUILD=RUN_ROOT/"goce-convergence-normal-mt-builds-20261221/build-N500.json"
TARGET=0.002  # Fraction of mean deceleration, separately applied to SD, SE and interval.


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def read_native(job,digests,schedule):
    """Bind the audited force histories and verify their native force projection."""
    point=REPO/job["directory"]/job["case"]
    receipt=point/"conditions.json"
    check_hash(receipt,job["conditions_sha256"])
    conditions=read_json(receipt)
    if conditions["cases"]!={job["case"]:job["seed"]}:
        raise ValueError("Case or seed identity changed")
    native=point/job["case"]
    plots=native/"PT/plots"
    for name,digest in digests.items():
        check_hash(plots/name,digest)
    records=[json.loads(line) for line in (plots/"force-history.jsonl").read_text().splitlines()]
    if records[-1]!=read_json(plots/"force.json") or [r["sample_length_iterations"] for r in records]!=list(schedule):
        raise ValueError(f"Incomplete or differently sampled force history at {point}")
    if any(r["mpi_processes"]!=RANKS or r["openmp_threads_per_process"]!=1 or
           r["random_seed"]["run_seed"]!=job["seed"] for r in records):
        raise ValueError(f"Rank layout or seed mismatch at {point}")
    direction=-1e6*np.array(conditions["along_grf"])/conditions["mass_kg"]
    vectors=np.array([r["total"]["force_N"] for r in records],dtype=float)
    cov=np.array([r["total"]["force_covariance_N2"] for r in records],dtype=float)
    if not np.isfinite(vectors).all() or not np.isfinite(cov).all():
        raise ValueError(f"Nonfinite force in {point}")
    return direction,vectors,cov


def replications(relative_sd, confidence):
    """Size an ensemble at fixed run length; Student-t width uses its own df."""
    initial=max(2,math.ceil((relative_sd/TARGET)**2))
    if not confidence:
        return initial
    while float(t.ppf(0.975,initial-1))*relative_sd/math.sqrt(initial)>TARGET:
        initial+=1
    return initial


def group(label,case,level,rows):
    """Keep native impact uncertainty and observed seed covariance separate."""
    vectors=np.array([row["force"] for row in rows])
    means=vectors.mean(axis=0)
    direction=rows[0]["direction"]
    if not all(np.array_equal(row["direction"],direction) for row in rows):
        raise ValueError("Fixed-state replica directions differ")
    n=len(vectors)
    empirical=np.cov(vectors,rowvar=False,ddof=1)
    covariance_mean=empirical/n
    native_mean=np.mean([row["conditional_cov"] for row in rows],axis=0)/n
    decel=float(means@direction)
    std=math.sqrt(float(direction@empirical@direction))
    se=std/math.sqrt(n)
    hit_se=math.sqrt(float(direction@native_mean@direction))
    half=float(t.ppf(0.975,n-1))*se
    high_std=std*math.sqrt((n-1)/float(chi2.ppf(0.05,n-1)))
    timings=np.array([row["wall_s"] for row in rows])
    if not np.isfinite(timings).all() or np.any(timings<=0):
        raise ValueError("Archive has no positive run-time receipt")
    rel=std/abs(decel)
    hi_rel=high_std/abs(decel)
    nse=replications(rel,False)
    n95=replications(rel,True)
    hi_n95=replications(hi_rel,True)
    summary=dict(design=label,case=case,reference_count=level,replicates=n,
                deceleration_um_s2=decel,run_sd_um_s2=std,ensemble_se_um_s2=se,conditional_hit_ensemble_se_um_s2=hit_se,
                pointwise95_lower_um_s2=decel-half,pointwise95_upper_um_s2=decel+half,
                single_run_sd_percent=100*rel,ensemble_se_percent=100*se/abs(decel),
                pointwise95_halfwidth_percent=100*half/abs(decel),one_sided95_upper_sd_percent=100*hi_rel,
                single_run_0p2_status="PASS" if rel<=TARGET else "FAIL",
                ensemble_se_0p2_status="PASS" if se/abs(decel)<=TARGET else "FAIL",
                pointwise95_0p2_status="PASS" if half/abs(decel)<=TARGET else "FAIL",
                repeats_for_0p2_se=nse,repeats_for_0p2_t95=n95,repeats_for_0p2_t95_with_upper_sd=hi_n95,
                wall_s_median=float(np.median(timings)),wall_s_min=float(timings.min()),wall_s_max=float(timings.max()),
                rank_hours_for_0p2_t95=float(np.median(timings))*RANKS*n95/3600,
                rank_hours_for_0p2_t95_with_upper_sd=float(np.median(timings))*RANKS*hi_n95/3600)
    force=dict(design=label,case=case,reference_count=level,frame="GOCE mesh axes",
               mean_N=means.tolist(),empirical_single_run_covariance_N2=empirical.tolist(),
               empirical_mean_covariance_N2=covariance_mean.tolist(),
               conditional_independent_hit_mean_covariance_N2=native_mean.tolist(),
               pointwise_mean_t95_half_width_N=(float(t.ppf(0.975,n-1))*np.sqrt(np.diag(covariance_mean))).tolist())
    return summary,force


def evidence_flags():
    """Preserve actual historical misses independently of the new comparison."""
    paths={
        "primary_scatter":PRIMARY/"analysis-final/group-metrics.csv",
        "primary_windows":PRIMARY/"analysis-final/late-window-contrasts.csv",
        "primary_refinement":PRIMARY/"analysis-final/mean-contrasts.csv",
        "round1_windows":FIRST/"burn-in/window-contrasts.csv",
        "round1_scatter":FIRST/"burn-in/cell-statistics.csv",
        "round1_cross_window_variance":FIRST/"attribution-final/late-window-variance.csv",
        "round2_volume_and_surface":SECOND/"contrasts.csv",
        "round2_interior_source":INTERIOR/"contrasts.csv",
    }
    flags=[]
    filters={
        "primary_scatter":lambda r:r["scatter_criterion"]=="FAIL",
        "primary_windows":lambda r:r["within_two_paired_seed_se"]=="False",
        "primary_refinement":lambda r:r["within_two_seed_se"]=="False",
        "round1_windows":lambda r:r["two_se_screen"]=="FAIL",
        "round1_scatter":lambda r:r["scatter_criterion"]=="FAIL",
        "round1_cross_window_variance":lambda r:True,
        "round2_volume_and_surface":lambda r:r["within_two_se"]=="False" or r["matched_design"]=="False",
        "round2_interior_source":lambda r:True,
    }
    for name,path in paths.items():
        for row in read_csv(path):
            if filters[name](row):
                flags.append(dict(archive=name,**row))
    return flags,paths


def report(output,fine):
    base_plan=read_json(PRIMARY/"plan.json")
    burn_plan=read_json(BURN/"burn-in-plan.json")
    checks=read_csv(PRIMARY/"analysis-final/run-metrics.csv")
    indexed={(r["case"],r["level"],int(r["seed"])):r for r in checks}
    cells=defaultdict(list)
    all_rank_seeds=set()
    for design,plan,schedule,pool in (
            ("primary-1000",base_plan,WINDOWS,1),("long-late-3000",burn_plan,SCHEDULE,3)):
        for job in plan["jobs"]:
            rank_seeds=job["rank_seeds"]
            if (rank_seeds!=list(range(job["seed"],job["seed"]+RANKS))
                    or all_rank_seeds.intersection(rank_seeds)):
                raise ValueError("A control seed block was reused")
            all_rank_seeds.update(rank_seeds)
            if design=="primary-1000":
                audited=indexed[(job["case"],job["level"],job["seed"])]
                if audited["status"]!="AUDITED":
                    raise ValueError("Primary reference must pass native audit")
                hashes={"force.json":audited["force_sha256"],"force-history.jsonl":audited["history_sha256"],
                        "force-components.jsonl":audited["components_sha256"]}
                wall=float(audited["solver_audit_wall_s"])
            else:
                audited=read_json(REPO/job["directory"]/"burn-in-result.json")
                if audited["status"]!="AUDITED":
                    raise ValueError("Long reference must pass native audit")
                hashes=audited["force_files_sha256"]
                wall=audited["wall_s"]
            direction,vectors,cov=read_native(job,hashes,schedule)
            # The conditional estimate combines native independent-impact
            # variances with squared window weights. Empirical covariance below
            # retains each realization's actual correlations and interactions.
            cells[(design,job["case"],job["level"])].append(
                dict(force=np.mean(vectors[-pool:],axis=0),conditional_cov=np.sum(cov[-pool:],axis=0)/pool**2,
                     direction=direction,wall_s=wall))
    scripts,forces=[],[]
    for key,rows in sorted(cells.items()):
        if len(rows)!=8:
            raise ValueError("Expected eight independent seeds in each archived cell")
        summary,components=group(*key,rows)
        scripts.append(summary)
        forces.append(components)
    flags,records=evidence_flags()
    fine_digest=None
    if fine:
        fine_digest=sha256(fine/"contrasts.csv")
        for row in read_csv(fine/"contrasts.csv"):
            flags.append(dict(archive="round3-finer-grid-N125",**row))
    build=read_json(BUILD)
    records.update(primary_plan=PRIMARY/"plan.json",primary_audit=PRIMARY/"analysis-final/run-metrics.csv",
                   long_plan=BURN/"burn-in-plan.json",corrected_reference_build=BUILD)
    output.mkdir()
    write_csv(output/"precision-and-cost.csv",scripts)
    write_json(output/"force-covariance.json",{"groups":forces})
    write_csv(output/"qualification-evidence.csv",flags)
    write_json(output/"candidate.json",{
        "status":"DEVELOPMENT_CANDIDATE_ONLY","production_configuration_frozen":False,
        "reason":"Unresolved 0.2 percent precision and failed V8/V9 diagnostics",
        "build_scope":"Opt-in AMPS_ORBITER_NORMAL_FLUX with independently seeded Mersenne Twister on six MPI ranks",
        "source_revision":build["source_revision"], "reference_build_sha256":sha256(BUILD),
        "reviewed_flux_source_sha256":build["flux_overlay_sha256"],"wall":base_plan["wall"],
        "characteristic_speed_m_s":11000.0,
        "reference_mesh_fields":"Original GOCE BDF, existing outer source and baseline AMR, original projected-area convention",
        "reference_particle_normalization":500,"sample_windows":SCHEDULE,"pooled_final_windows":3,
        "burn_in_moves":2574,"sample_moves":3000,"iterations_requested":burn_plan["iterations_requested"],
        "measured_long_N500_cases":["two-orbits-001","two-orbits-025"],
        "short_reference_grid_cases":["two-orbits-001","two-orbits-013","two-orbits-025","two-orbits-038","two-orbits-050"],
        "precision_fraction":TARGET,
        "planning_scope":"Independent normal-seed design and measured host wall times; no precision extrapolation in particle count or duration",
        "raw_native_trajectories":sum(map(len,cells.values())),"case_level_groups":len(cells),
        "optional_higher_count_fine_report_sha256":fine_digest,
        "archive_sha256":{name:sha256(path) for name,path in records.items()},
    })


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--fine-results",type=Path)
    args=parser.parse_args()
    report(args.output,args.fine_results)


if __name__=="__main__":
    main()
