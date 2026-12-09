"""Bounded native B11 replay and single-branch cascade applicability."""

from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np

from b11_benchmark_contract import (CASCADE_DISPOSITION, CASCADE_EXPOSURES, CASCADE_SEEDS, STORAGE,
                                    cascade_keys, digest, null_cases, replay_cases)
from b11_conditional_replay import audit_clocks, shell_chain


def cascade_reference():
    # This is the B7 analytic wave owner's mass convention. The physical
    # proton mass used in the B9 exchange does not set the wave turnover.
    rho = 4.792267349250855e6*1.66053906660e-27
    rate = 0.8/1e7*math.sqrt(1/(rho*1e15))
    exposure = rate*2400
    return rho, -math.expm1(-exposure), 1-1/(1+exposure/2)**2


def frozen_null(initial, work, deck, grid, shape, window):
    """Verify zero independent mean and a finite-marker work allowance.

    Starting markers have fixed represented weights. Each mark stream
    is independent in the reference law so variances add with squared
    weights. Chebyshev allocates 0.005 to each of the two representations.
    """
    grouped = {}
    for row in initial.values():
        grouped.setdefault(row["primed_momentum"],[]).append((row["pitch"],row["weight"]))
    edges,integrals = grid(deck,128,32)
    expected, variance, scale = 0.,0.,0.
    for p, rows in grouped.items():
        pitch,start = np.unique([mu for mu,_ in rows],return_inverse=True)
        weights = np.array([w for _,w in rows])
        chain,psi,_ = shell_chain(deck,edges,integrals,p,pitch,integrals/integrals.sum(),shape)
        potential = psi.sum(axis=1)
        # P(T) applied to potential and its square computes terminal
        # moments without Monte Carlo or a production rate-table query.
        features = np.column_stack((potential,potential**2))
        change = chain.changes(start,np.zeros(len(start)),window,features)
        expected += weights @ change[:,0]
        mean = change[:,0]+potential[start]
        second = change[:,1]+potential[start]**2
        variance += weights**2 @ np.maximum(0,second-mean**2)
        scale += weights.sum()*np.ptp(potential)
    equilibrium_floor = 256*np.finfo(float).eps*scale
    bound = math.sqrt(variance/.005)+equilibrium_floor
    if abs(expected)>equilibrium_floor or abs(work-expected)>bound:
        raise ArithmeticError("frozen isotropic work disagrees with equilibrium or its statistical allowance")
    return dict(reference_work_j=expected,arithmetic_allowance_j=equilibrium_floor,
                ensemble_sd_j=math.sqrt(variance),native_work_j=work,work_allowance_j=bound)


def run_development(output, executable, args, env, deadline, contract, deck,
                    score_artifacts, grid, shape, native_particles):
    """Return exact named development rows plus the hashed per-case evidence."""
    cases = {}
    config = contract["smoke"]
    for name,(model, seed_bin, steps, enabled) in cascade_keys().items():
        cases[name] = ("B7N01",model,f"srcsep-b7-native-v2 cascade-applicability 1 "
                       f"{seed_bin} {steps} {enabled}",None)
    nulls = {c.key for c in null_cases(contract)}
    for case in (*replay_cases(contract),*null_cases(contract)):
        reseed = case.arm=="feedback-growth-reseed"
        schema = "srcsep-b11-reseed-v1" if reseed else "srcsep-b11-depth-v1"
        arm = "feedback-growth" if reseed else case.arm
        request = (f"{schema} {arm} 1 1 {config['host_step_s']} "
                   f"{config['host_steps']} {case.representatives} {case.seed} {config['density_per_m3']}")
        cases[case.key] = ("B11N01",case.model,request,case)

    def launch(entry):
        name,(test,model,request,case) = entry
        folder = output/name
        folder.mkdir()
        input_path = folder/"request.txt"
        input_path.write_text(request+"\n")
        report = folder/"report"
        command = [args.mpiexec,"-n","1",str(executable),"--test",test,"--test-input",str(input_path),
                   "--test-output",str(report),"--test-output-dir",str(folder/"artifacts"),
                   "--shock-model","analytical","--turbulence-model",model,"--turbulence-source",
                   STORAGE[model],"--coupling","off","--cascade","off","--reflection","off"]
        result = {"key":name,"native_id":test,"request_sha256":digest(input_path),"command":command}
        try:
            seconds = min(args.timeout_s, deadline-time.monotonic())
            if seconds <= 0:
                raise TimeoutError("weekly invocation deadline consumed")
            with tempfile.TemporaryDirectory(dir=folder) as scratch,(folder/"native.log").open("x") as log:
                native = subprocess.run(command,cwd=scratch,env=env,stdout=log,stderr=subprocess.STDOUT,
                                        timeout=seconds,check=False)
            report_path = report/"results.json"
            row, = json.loads(report_path.read_bytes())["results"]
            result["report_sha256"] = digest(report_path)
            result["status"] = row["status"]
            if row["id"]!=test or (native.returncode!=0)!=(row["status"]!="PASS"):
                raise ValueError("unexpected native identity or exit status")
            if row["status"]!="PASS":
                result["reason"] = row["message"]
                return result
            metrics = {m["name"]:m["value"] for m in row["metrics"]}
            artifacts = report/test/"replicate-0"
            if case is None:
                result["data"] = metrics
            else:
                audit = score_artifacts(artifacts,case,metrics,config,contract,deck)
                result["data"] = audit_clocks(artifacts,0,deck,grid,shape,model=="integrated",
                                               config["host_step_s"],audit,frozen=case.arm.endswith("-frozen"))
                if not result["data"]["carried_markers"]:
                    raise ArithmeticError("no carried depths in native replay witness")
                result["trace_sha256"] = {p.name:digest(p) for p in artifacts.glob("*.csv")}
                if name in nulls:
                    result["data"]["null"] = frozen_null(native_particles(artifacts,1)[0],audit["work_j"],
                        deck,grid,shape,config["host_step_s"]*config["host_steps"])
        except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
            result.update(status="ERROR",reason=str(error))
        except ArithmeticError as error:
            result.update(status="FAIL",reason=str(error))
        return result

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        report = {row["key"]:row for row in pool.map(launch,cases.items())}
    for row in report.values():
        row.setdefault("reason","native deterministic predicates passed")
    evidence_path = output/"development.json"
    rho, moved, loss = cascade_reference()
    status = "PASS"
    reason = "single-branch cascade recurrence and three-level convergence; physical comparator has zero transfer"
    try:
        for model, seed_bin in CASCADE_SEEDS:
            prefix = f"cascade-{model}-k{seed_bin}"
            controls = [report[f"{prefix}-n{n}-on{int(enabled)}"]["data"]
                        for n,enabled in CASCADE_EXPOSURES]
            off,*on = controls
            if off["seed_remaining_j"]!=1 or off["dissipation_j"]!=0:
                raise ArithmeticError("cascade-off work changed")
            for metrics in controls:
                if not math.isclose(metrics["wave_mass_density_kg_m3"],rho,rel_tol=1e-12) or metrics["boundary_j"]!=0:
                    raise ArithmeticError("incorrect cascade background or boundary")
            # For bin 30 the finite steps are fewer than the 98 jumps
            # needed for dissipation. Score redistribution independently.
            target = moved if seed_bin==30 else loss
            errors = [abs(1-m["seed_remaining_j"]-target) for m in on]
            if (not (0 < errors[2] < .55*errors[1] < .55**2*errors[0])
                    or any(abs(m["dissipation_j"]-(0 if seed_bin==30 else 1-m["seed_remaining_j"]))>3e-13
                           for m in on)):
                raise ArithmeticError("cascade transfer or continuum refinement disagrees")
    except KeyError:
        failures = [row for row in report.values() if row["native_id"]=="B7N01"
                    and row["status"]!="PASS"]
        status = "FAIL" if failures and all(row["status"]=="FAIL" for row in failures) else "ERROR"
        reason = "cascade native children did not all pass"
    except ArithmeticError as error:
        status,reason = "FAIL",str(error)
    depth = [row for row in report.values() if row["native_id"]=="B11N01" and row["key"] not in nulls]
    replay_status = ("ERROR" if any(r["status"]=="ERROR" for r in depth) else
                     "FAIL" if any(r["status"]!="PASS" for r in depth) else "PASS")
    reseed_changes = {}
    projected_reserves = {}
    if replay_status=="PASS":
        for model in STORAGE:
            baseline,reseed = (r["data"] for r in depth if
                               r["key"].startswith(f"{model}:feedback-growth:") or
                               r["key"].startswith(f"{model}:feedback-growth-reseed:"))
            delta = [b-a for a,b in zip(baseline["history"][0]["conditional_by_bin_j"],
                                       reseed["history"][0]["conditional_by_bin_j"])]
            reseed_changes[model] = delta
            if model=="integrated" and (any(delta) or baseline!=reseed):
                replay_status = "FAIL"
            if model!="integrated" and (abs(delta[39])<=1e-11 or delta[15]!=0):
                replay_status = "FAIL"
            for sign in ("growth","damping"):
                signed = next(r["data"]["reserve"] for r in depth
                              if r["key"].startswith(f"{model}:feedback-{sign}:"))
                # The full reachable pitch primitive is independent of
                # wave intensity and of the number of markers used to
                # represent a fixed population. Scale count only for the
                # two sizing decks. This is a sufficient all-path bound.
                scale = (250 if model=="integrated" else 600)/config["density_per_m3"]
                maximum = [scale*x for x in signed["upper_withdrawal_j"]]
                projected_reserves[f"{model}:{sign}"] = {
                    "density_per_m3":scale*config["density_per_m3"],
                    "maximum_withdrawal_j":maximum,"seed_j":signed["seed_j"],
                    "insufficient_owner_bins":[i for i,(x,y) in
                                               enumerate(zip(maximum,signed["seed_j"])) if x>y]}
    temp = evidence_path.with_suffix(".tmp")
    temp.write_text(json.dumps({"cases":report,"continuous_seed30_redistribution_j":moved,
                                "continuous_seed127_or_integrated_loss_j":loss,
                                "reseed_conditional_bin_work_delta_j":reseed_changes,
                                "sizing_deck_all_path_reserves":projected_reserves},
                               indent=2,allow_nan=False)+"\n")
    temp.replace(evidence_path)
    hashes = {"development_sha256":digest(evidence_path)}
    null_results = {report[key]["status"] for key in nulls}
    null_status = "ERROR" if "ERROR" in null_results else "PASS" if null_results=={"PASS"} else "FAIL"
    decision = json.loads(CASCADE_DISPOSITION.read_text())
    if decision["cascade_enabled"] is not False or set(decision["representations"])!=set(STORAGE):
        raise ValueError("cascade disposition differs from admitted B11 scope")
    return [
        dict(check="B11:cascade-witness",status=status,reason=reason,**hashes),
        dict(check="B11:cascade-disposition",status=status,
             reason="owner-approved stationary one-branch cascade-off scope",
             decision_sha256=digest(CASCADE_DISPOSITION)),
        dict(check="B11:frozen-null",status=null_status,reason="wave-frame equilibrium and 99% joint work allowance",**hashes),
        dict(check="B11:conditional-replay",status=replay_status,
             reason="signed carried-depth work, fixed-total spectral reseeding and innovations",**hashes)
    ]
