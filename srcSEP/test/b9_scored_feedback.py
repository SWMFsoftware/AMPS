"""Preflight and reduce an owner-frozen B9 powered feedback campaign."""

import argparse
import json
import math
from pathlib import Path
import re
import subprocess

import numpy as np
from scipy.stats import beta, t

from b11_benchmark_contract import STORAGE, digest
from b9_feedback_evidence import ARMS, REFUSAL_FAMILY_ALPHA, REFUSAL_LIMIT, read_campaign
from run_b9_feedback_qualification import (BRANCHES, SIGNS, Case, evidence_key, publish,
                                           source_identity)


SCHEMA = "srcsep-b9-feedback-freeze-v1"


def preparation_id(model, branch, sign):
    return f"{model}:b{branch}:{sign}"


def check_file(path, expected):
    if not re.fullmatch(r"[0-9a-f]{64}", expected) or digest(path) != expected:
        raise ValueError(f"manifest input hash differs: {path}")


def check_key_design(preparations):
    """Both signs share a key vector. Distinct directions use independent keys."""
    excluded = {key for prep in preparations.values()
                for field in ("development_keys", "refusal_trial_keys")
                for key in prep.get(field, ())}
    directional = {}
    for prep in preparations.values():
        family = prep["model"], prep["branch"]
        keys = set(prep["keys"])
        if keys & excluded:
            raise ValueError("reused scored keys across qualification preparations")
        if family in directional and directional[family] != keys:
            raise ValueError("growth and damping must use the same scored keys")
        directional[family] = keys
    forward = set().union(*(keys for (_, branch), keys in directional.items() if branch == 1))
    backward = set().union(*(keys for (_, branch), keys in directional.items() if branch == -1))
    if forward & backward:
        raise ValueError("opposite directions reuse scored keys")


def selection_allowance(probability, bounds):
    """Bound conditional-minus-unconditional mean in J by p times range."""
    lower, upper = bounds
    if not all(map(math.isfinite, bounds)) or upper < lower or not 0 <= probability <= 1:
        raise ValueError("invalid refused-path work range")
    return probability * (upper-lower)


def prepare(path, executable, revision):
    """Verify the reviewed case matrix, bounds and immutable launch operands."""
    freeze = json.loads(path.read_text())
    if freeze["schema"] != SCHEMA:
        raise ValueError("unknown scored manifest schema")
    if (not re.fullmatch(r"[0-9a-f]{40}", revision) or freeze["build_revision"] != revision
            or subprocess.run(["git", "rev-parse", "HEAD"], check=True, capture_output=True,
                              text=True).stdout.strip() != revision):
        raise ValueError("scored launch requires the frozen committed revision")
    check_file(executable, freeze["executable_sha256"])
    if freeze["source_sha256"] != source_identity():
        raise ValueError("scored replay, reference or native inputs differ from the signed build")
    # Review is an explicit versioned record, separate from numeric
    # feasibility. A local estimate or a loose ideal-law bound cannot
    # acquire acceptance by being named 'approved' in a pilot report.
    decision_path = path.parent/freeze["decision"]["file"]
    check_file(decision_path, freeze["decision"]["sha256"])
    decision = json.loads(decision_path.read_text())
    if (decision["status"] != "approved" or not decision["owner"] or not decision["date"]
            or decision["contract_sha256"] != digest(path.parent/freeze["contract_file"])):
        raise ValueError("owner decision does not approve this physical contract")
    contract_path = path.parent/freeze["contract_file"]
    config = json.loads(contract_path.read_text())
    if config["statistics"] != "bonferroni-student-work-v1":
        raise ValueError("scored covariance procedure differs from the verified reader")
    reps = config["representations"]
    if not reps or not set(reps) <= set(STORAGE) or len(reps) != len(set(reps)):
        raise ValueError("invalid representation scope")
    expected = {preparation_id(model, branch, sign)
                for model in reps for branch in BRANCHES for sign in SIGNS}
    preparations = config["preparations"]
    if set(preparations) != expected:
        raise ValueError("incomplete signed preparation matrix")
    # Record resource estimates when available. Elapsed time cannot admit
    # or disqualify a run under the scientific agreement and refusal gates.
    measured = config.get("complete_wall_s")
    if measured is not None and (not math.isfinite(measured) or measured <= 0):
        raise ValueError("invalid runtime metadata in the scored manifest")
    reference_alpha = config.get("reference_alpha", 0.)
    if (not 0 < float(config["family_alpha"]) <= .01 or not .9 <= float(config["power"]) < 1
            or not math.isfinite(reference_alpha) or reference_alpha < 0
            or config["family_alpha"] + reference_alpha > .01):
        raise ValueError("invalid frozen confidence or power")
    if not 1 <= int(config["jobs"]) <= 8:
        raise ValueError("invalid slot allocation")
    check_key_design(preparations)
    risk = config["campaign_refusal_risk"]
    if not math.isfinite(risk) or not 0 < risk < 1:
        raise ValueError("invalid campaign refusal allocation")
    if math.fsum(p["refusal_allocation"] for p in preparations.values()) > risk:
        raise ValueError("preparation refusal allocations exceed campaign risk")
    total_refusal_probability = 0.
    empirical_alpha = 0.
    spent_reference_alpha = 0.
    selection_proofs = {}
    for name, prep in preparations.items():
        if name != preparation_id(prep["model"], prep["branch"], prep["sign"]):
            raise ValueError(f"preparation identity differs: {name}")
        if (prep["ranks"] not in (1, 2) or prep["ranks"]*config["jobs"] > 8 or
                prep["orientation"] not in (-1, 1) or prep["step_s"] not in (25, 50, 100) or
                prep["steps"] < 2 or prep["representatives"] not in (3, 12, 15, 30, 60, 80, 120, 240) or
                prep["density_per_m3"] not in (250, 600) or
                prep["step_s"]*prep["steps"] != 2400):
            raise ValueError(f"unsupported scored layout or exposure: {name}")
        keys = prep["keys"]
        exclusions = prep["development_keys"]
        if (len(keys) < 2 or len(keys) != len(set(keys)) or set(keys) & set(exclusions)
                or any(type(key) is not int or key <= 0 for key in keys)):
            raise ValueError(f"missing, duplicate or reused scored keys: {name}")
        reference_path = path.parent/prep["reference"]["file"]
        check_file(reference_path, prep["reference"]["sha256"])
        reference = json.loads(reference_path.read_text())
        if reference["preparation"] != name or reference["mesh"] != prep["mesh"]:
            raise ValueError(f"wrong independent work target: {name}")
        reference_share = reference.get("bias_family_alpha", 0.)
        if not math.isfinite(reference_share) or reference_share < 0:
            raise ValueError("invalid sampled reference confidence allocation")
        spent_reference_alpha += reference_share
        cuts = prep["cuts"]
        if (not cuts or sorted(map(int, cuts)) != sorted(map(int, reference["work_j"])) or
                any(str(int(c)) != c or not 0 < int(c) <= prep["steps"] for c in cuts)):
            raise ValueError(f"incomplete cut references: {name}")
        for cut, rule in cuts.items():
            arms = reference["work_j"][cut]
            if set(arms) != set(ARMS) or not all(math.isfinite(v) for v in arms.values()):
                raise ValueError("invalid signed reference work")
            signal = arms["live"] - arms["frozen"]
            if signal == 0:
                raise ValueError("zero-contrast cut belongs in the independent first-batch check")
            for arm in ARMS:
                margin = rule["margin_j"][arm]
                bias = rule["bias_j"][arm]
                if (not math.isfinite(margin) or not math.isfinite(bias) or not 0 <= bias < margin
                        or margin > abs(signal)/4):
                    raise ValueError("raw-arm agreement has no admissible precision allowance")
                innovation = rule["innovation_allowance_j"][arm]
                innovation_bias = rule["innovation_bias_j"][arm]
                if (not math.isfinite(innovation) or not 0 < innovation <= margin
                        or not 0 <= innovation_bias < innovation):
                    raise ValueError("innovation must fit within the physical work margin")
            if not 0 <= rule["contrast_bias_j"] < abs(signal):
                raise ValueError("feedback direction has no usable bias allowance")
        proof_path = path.parent / prep["refusal"]["file"]
        check_file(proof_path, prep["refusal"]["sha256"])
        proof = json.loads(proof_path.read_text())
        if (proof["preparation"] != name or proof["mesh"] != prep["mesh"]
                or proof["executable_sha256"] != freeze["executable_sha256"]
                or proof["scope"] != "complete-native-live-window" or
                not 0 <= proof["probability_upper"] <= REFUSAL_LIMIT or
                not 0 <= proof["alpha"] <= REFUSAL_FAMILY_ALPHA/8):
            raise ValueError(f"full native refusal certificate unavailable: {name}")
        allocation = prep["refusal_allocation"]
        if not 0 < allocation <= risk or proof["probability_upper"]*len(keys) > allocation:
            raise ValueError(f"native refusal bound exceeds the campaign allocation: {name}")
        if proof["method"] != "mathematical":
            raise ValueError("scored campaign requires a mathematical native refusal certificate")
        require_refusal_bound(proof)
        # Require an explicit continuation/estimand and a bound over
        # refused paths as well as successful paths. A pilot SD or an
        # energy range on completed windows alone cannot bias-expand a score.
        if not isinstance(proof["work_on_refusal"], str) or not proof["work_on_refusal"].strip():
            raise ValueError("undefined work estimand on refused paths")
        frozen_probability = proof["frozen_probability_upper"]
        if not math.isfinite(frozen_probability) or not 0 <= frozen_probability <= 1:
            raise ValueError("invalid frozen-arm refusal probability")
        probability = min(1., proof["probability_upper"] + frozen_probability)
        if probability*len(keys) > allocation:
            raise ValueError(f"joint live/frozen refusal exceeds the campaign allocation: {name}")
        selection_proofs[name] = (set(keys), probability, proof)
        total_refusal_probability += len(keys)*probability
        empirical_alpha += proof["alpha"]
        prep["reference_work_j"] = reference["work_j"]
    for name, prep in preparations.items():
        keys, _, proof = selection_proofs[name]
        # A campaign verdict requires every arm. Conditioning on success
        # also excludes keys that refuse under a sign sharing this stream.
        # Charge the union of those events to each affected coordinate.
        probability = min(1., math.fsum(p for other, p, _ in selection_proofs.values() if keys & other))
        for cut, rule in prep["cuts"].items():
            ranges = proof["unconditional_work_ranges_j"][cut]
            selection = rule["selection_bias_j"]
            for arm in ARMS:
                if not (selection_allowance(probability, ranges[arm]) <= selection[arm]
                        <= rule["bias_j"][arm]):
                    raise ValueError("refusal selection exceeds arm work bias budget")
                innovation = f"{arm}-innovation"
                if not (selection_allowance(probability, ranges[innovation]) <= selection[innovation]
                        <= rule["innovation_bias_j"][arm]):
                    raise ValueError("refusal selection exceeds innovation bias budget")
            if not (selection_allowance(probability, ranges["contrast"]) <= selection["contrast"]
                    <= rule["contrast_bias_j"]):
                raise ValueError("refusal selection exceeds contrast bias budget")
    if empirical_alpha > REFUSAL_FAMILY_ALPHA:
        raise ValueError("familywise refusal confidence budget exceeded")
    if spent_reference_alpha > reference_alpha:
        raise ValueError("sampled reference exceeds the work-family allocation")
    return dict(config=config, freeze_sha256=digest(path), build_revision=revision,
                executable_sha256=freeze["executable_sha256"], measured_wall_s=measured,
                campaign_refusal_upper=min(1., total_refusal_probability))


def require_refusal_bound(proof):
    """Check the proof's risk accounting for the exact declared law."""
    claimed = proof["probability_upper"]
    if proof["method"] == "empirical":
        trials = proof["complete_trials"]
        if not trials or any(type(row["refused"]) is not bool for row in trials) or (
                len(trials) != len({row["key"] for row in trials}) or not 0 < proof["alpha"]):
            raise ValueError("refusal trials must be complete independent windows")
        failures = sum(row["refused"] for row in trials)
        upper = 1. if failures == len(trials) else beta.isf(
            proof["alpha"], failures+1, len(trials)-failures)
    elif proof["method"] == "mathematical":
        bounds = proof["probability_terms"]
        if (set(bounds) != {"owner_energy", "native_bridge", "other_refusals"} or
                any(not math.isfinite(value) or not 0 <= value <= 1 for value in bounds.values())):
            raise ValueError("mathematical refusal receipt omits the native or numerical risk")
        upper = math.fsum(bounds.values())
    else:
        raise ValueError("unknown refusal certificate method")
    if not 0 <= upper <= claimed:
        raise ValueError("refusal certificate understates a probability contribution")


def confidence(sample, alpha, bias=0.):
    """Student intervals on independent complete key vectors in J.

    The frozen coverage review must justify these intervals for the
    declared preparation. The simultaneous allocation is Bonferroni.
    """
    data = np.asarray(sample, dtype=float)
    if data.ndim != 1 or len(data) < 2 or not np.isfinite(data).all():
        raise ValueError("incomplete work coordinate")
    center = float(data.mean())
    half_width = float(t.isf(alpha/2, len(data)-1)*data.std(ddof=1)/math.sqrt(len(data)))+bias
    return [center-half_width, center+half_width]


def stochastic_coordinates(config):
    """Enumerate the coordinates actually emitted by the sampled scorer."""
    return [(name, cut, coordinate)
            for name, prep in config["preparations"].items()
            for cut, target in prep["reference_work_j"].items()
            for coordinate in ("live-agreement", "live-innovation",
                               "frozen-agreement", "frozen-innovation", "direction")
            if coordinate != "direction" or target["live"] != target["frozen"]]


def score(spec, folder):
    """Score raw work, paired direction and innovations without dropping refusals."""
    config = spec["config"]
    frozen, rows = read_campaign(folder)
    if (frozen.get("freeze_sha256") != spec["freeze_sha256"]
            or frozen["executable_sha256"] != spec["executable_sha256"]
            or frozen["build_revision"] != spec["build_revision"]):
        raise ValueError("native outcomes are detached from the signed design")
    preparations = config["preparations"]
    expected = {(name, key, arm) for name, p in preparations.items()
                for key in p["keys"] for arm in ARMS}
    by_key = {}
    for row in rows:
        c = row["case"]
        sign, *frozen_arm = c["arm"].split("-")[1:]
        name = preparation_id(c["model"], c["branch"], sign)
        key = (name, c["seed"], "frozen" if frozen_arm else "live")
        if key in by_key or key not in expected:
            raise ValueError("duplicate, stale, or out-of-scope scored arm")
        prep = preparations[name]
        if (any(c[field] != prep[field] for field in ("ranks", "orientation", "representatives"))
                or (row["status"]=="PASS" and row["mesh"] != prep["mesh"])):
            raise ValueError("scored arm layout differs from frozen scope")
        by_key[key] = row
    if set(by_key) != expected:
        raise ValueError("missing signed scored arms")
    alpha = config["family_alpha"] / len(stochastic_coordinates(config))
    results = []
    verdicts = {}
    for name, prep in preparations.items():
        preparation_rows = [by_key[name, key, arm] for key in prep["keys"] for arm in ARMS]
        fail = {"ERROR" if row["status"]=="ERROR" else "FAIL" for row in preparation_rows
                if row["status"] != "PASS"}
        if fail:
            verdicts[name] = "ERROR" if "ERROR" in fail else "FAIL"
            continue
        begin = len(results)
        for cut, rule in prep["cuts"].items():
            raw, innovations = {}, {}
            expected_work = prep["reference_work_j"][cut]
            for arm in ARMS:
                native = [by_key[name, key, arm]["scores"][cut] for key in prep["keys"]]
                raw[arm] = np.array([value["work_j"] for value in native])
                difference = confidence(raw[arm]-expected_work[arm], alpha, rule["bias_j"][arm])
                innovations[arm] = confidence([value["innovation_j"] for value in native], alpha,
                                              rule["innovation_bias_j"][arm])
                for kind, ci, margin in (
                        ("agreement", difference, rule["margin_j"][arm]),
                        ("innovation", innovations[arm], rule["innovation_allowance_j"][arm])):
                    results.append(dict(preparation=name, cut=cut, coordinate=f"{arm}-{kind}",
                                        interval_j=ci, margin_j=margin,
                                        status="PASS" if max(abs(ci[0]), abs(ci[1])) < margin else "FAIL"))
            signal = expected_work["live"] - expected_work["frozen"]
            if signal:
                ci = confidence(raw["live"]-raw["frozen"], alpha, rule["contrast_bias_j"])
                results.append(dict(preparation=name, cut=cut, coordinate="direction",
                                    interval_j=ci, status="PASS" if min(v*math.copysign(1, signal)
                                                                       for v in ci)>0 else "FAIL"))
        verdicts[name] = "PASS" if all(row["status"]=="PASS" for row in results[begin:]) else "FAIL"
    refusals = sum(row.get("outcome") == "budget-refusal" for row in rows)
    return dict(status=combine_verdicts(verdicts.values()), total_arms=len(rows),
                freeze_sha256=spec["freeze_sha256"], executable_sha256=spec["executable_sha256"],
                build_revision=spec["build_revision"], native_manifest_sha256=digest(folder/"manifest.json"),
                refused_windows=refusals, preparations=verdicts, coordinates=results)


def combine_verdicts(verdicts):
    values = set(verdicts)
    return "ERROR" if "ERROR" in values else "FAIL" if "FAIL" in values else "PASS"


def read_archived_scores(index):
    """Check archived evidence on its recorded revision with no live checkout dependency."""
    reports = {}
    if index.is_file():
        allocated_alpha = 0.
        all_preparations = {}
        entries = json.loads(index.read_text())
        if entries["schema"] != "srcsep-b9-score-index-v1":
            raise ValueError("unknown B9 archived score index")

        def bound(parent, entry):
            path = parent/entry["file"]
            check_file(path, entry["sha256"])
            return path, json.loads(path.read_text())

        for entry in entries["receipts"]:
            freeze_path, freeze = bound(index.parent, entry["freeze"])
            score_path, report = bound(index.parent, entry["score"])
            _, native = bound(index.parent, entry["native_manifest"])
            if (freeze["schema"] != SCHEMA or report["freeze_sha256"] != digest(freeze_path)
                    or report["freeze_sha256"] != native["freeze_sha256"]
                    or report["native_manifest_sha256"] != entry["native_manifest"]["sha256"]
                    or any(freeze[k] != report[k] or freeze[k] != native[k]
                           for k in ("build_revision", "executable_sha256"))):
                raise ValueError("detached archived B9 score identities")
            parent = freeze_path.parent
            _, decision = bound(parent, freeze["decision"])
            contract_path = parent/freeze["contract_file"]
            check_file(contract_path, decision["contract_sha256"])
            contract = json.loads(contract_path.read_text())
            if decision["status"] != "approved" or not decision["owner"] or not decision["date"]:
                raise ValueError("archived B9 score lacks an approved contract")
            reps = contract["representations"]
            expected = {preparation_id(model, branch, sign) for model in reps
                        for branch in BRANCHES for sign in SIGNS}
            if (not reps or len(reps) != len(set(reps)) or not set(reps) <= set(STORAGE)
                    or set(contract["preparations"]) != expected or set(report["preparations"]) != expected
                    or not set(report["preparations"].values()) <= {"PASS", "FAIL", "ERROR"}
                    or report["status"] != combine_verdicts(report["preparations"].values())
                    or native["sources"] != freeze["source_sha256"]):
                raise ValueError("archived score has incomplete preparation or build coverage")
            keys = {evidence_key(Case(prep["model"], f"feedback-{prep['sign']}{suffix}",
                                      prep["branch"], prep["orientation"], prep["ranks"],
                                      prep["representatives"], key), "compact")
                    for prep in contract["preparations"].values() for key in prep["keys"]
                    for suffix in ("", "-frozen")}
            if (len(native["keys"]) != len(keys) or set(native["keys"]) != keys
                    or report["total_arms"] != len(keys)):
                raise ValueError("archived score has incomplete native arm coverage")
            alpha = contract["family_alpha"] + contract.get("reference_alpha", 0.)
            if not math.isfinite(alpha) or not 0 < alpha <= .01:
                raise ValueError("invalid archived confidence allocation")
            allocated_alpha += alpha
            overlap = all_preparations.keys() & contract["preparations"].keys()
            if overlap:
                raise ValueError("duplicate archived B9 representation")
            all_preparations.update(contract["preparations"])
            for prep in contract["preparations"].values():
                bound(parent, prep["reference"])
                bound(parent, prep["refusal"])
            for model in reps:
                if model in reports:
                    raise ValueError("duplicate archived B9 representation")
                reports[model] = dict(
                    status=combine_verdicts(status for name, status in report["preparations"].items()
                                            if name.startswith(model+":")),
                    build_revision=report["build_revision"], receipt_sha256=digest(score_path))
        if allocated_alpha > .01:
            raise ValueError("archived scores exceed the combined work-family allocation")
        check_key_design(all_preparations)
    return [dict(check=f"B9:powered-{model}", **reports.get(
        model, {"status":"SKIP", "reason":"no pinned B9 powered qualification receipt"}))
            for model in STORAGE]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--amps", type=Path)
    parser.add_argument("--build-revision")
    parser.add_argument("--output", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--preflight", action="store_true")
    mode.add_argument("--results", type=Path)
    mode.add_argument("--archive-index", type=Path)
    parser.add_argument("--weekly", action="store_true",
                        help="read completed receipts from the persistent qualification campaign")
    args = parser.parse_args()
    if args.archive_index is not None:
        try:
            rows = read_archived_scores(args.archive_index)
        except (OSError, ValueError, KeyError, TypeError) as error:
            rows = [dict(check=f"B9:powered-{model}", status="ERROR", reason=str(error))
                    for model in STORAGE]
        publish(args.output, dict(results=rows))
        return int(any(row["status"] in ("ERROR", "FAIL") for row in rows))
    if None in (args.manifest, args.amps, args.build_revision):
        parser.error("a native score or preflight needs --manifest, --amps and --build-revision")
    if args.weekly and (not args.manifest.exists() or args.results is None or
                        not (args.results/"results.json").is_file()):
        reason = ("no owner-frozen B9 scoring manifest" if not args.manifest.exists()
                  else "persistent B9 powered campaign has no completed receipts yet")
        results = [dict(check=f"B9:powered-{model}", status="SKIP",
                        reason=reason)
                   for model in STORAGE]
        publish(args.output, dict(results=results))
        for row in results:
            print(row["status"], row["check"], row["reason"])
        return 0
    try:
        spec = prepare(args.manifest, args.amps, args.build_revision)
        if args.weekly:
            verdict = score(spec, args.results)
            rows = []
            for model in STORAGE:
                coordinates = [row for row in verdict.get("coordinates", ())
                               if row["preparation"].startswith(model+":")]
                if model not in spec["config"]["representations"]:
                    result = "SKIP"
                else:
                    result = combine_verdicts(value for name, value in verdict["preparations"].items()
                                              if name.startswith(model+":"))
                rows.append(dict(check=f"B9:powered-{model}", status=result, coordinates=coordinates))
            outcome = dict(verdict, results=rows)
        else:
            outcome = (dict(status="PASS", scope="preflight only", **spec)
                       if args.preflight else score(spec, args.results))
    except (OSError, ValueError, KeyError, TypeError, subprocess.CalledProcessError) as error:
        outcome = dict(status="ERROR", reason=str(error))
        if args.weekly:
            outcome["results"] = [dict(check=f"B9:powered-{model}", status="ERROR", reason=str(error))
                                  for model in STORAGE]
    publish(args.output, outcome)
    print(outcome["status"], outcome.get("reason", args.output), flush=True)
    return int(outcome["status"] != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
