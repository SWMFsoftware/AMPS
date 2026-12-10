"""B12 case inventory and portable evidence reader."""

import hashlib
import json
import math
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[2]
PHYSICS = ROOT / "srcSEP/validation/physics"
FIXTURE = PHYSICS / "b12_paired_model_fixture.json"
NATIVE_DECK = PHYSICS / "b12_native_deck.json"
SOURCE_CASES = ("identity", "conservative-projection", "resolved-readback", "helicity",
                "signed-ledger", "onset-quadrature", "kinetic-history", "evidence-reader",
                "native-deck", "native-domain")
PAIRS = ("resolved", "integrated")
COMMON = ("track-a-native", "stationary-a", "thermal-domain", "paired-deck")
RESERVES = ("reserve-a", "reserve-b-resolved", "reserve-b-integrated")
SOURCE_INPUTS = {"b11_legacy_benchmark_fixture.json", "b11_legacy_benchmark_reference.json",
                 "b12_paired_sizing_receipt.json"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text())


def fixture(path=FIXTURE):
    contract = load(path)
    if (contract["schema"] != 1 or contract["frame"] != "plasma-rest" or
            contract["units"] != {"time": "s", "energy": "magnetic J", "work": "J",
                                  "wavenumber": "rad/m"} or
            contract["native_layouts"] != [1, 2] or set(contract["source_inputs"]) != SOURCE_INPUTS or
            set(contract["prerequisites"]) != set(COMMON) | {"b11-resolved", "b11-integrated",
                                                            "budgeted-feedback"}):
        raise ValueError("invalid B12 fixture version, coordinates or prerequisite catalog")
    for name, sha in contract["source_inputs"].items():
        if digest(PHYSICS / name) != sha:
            raise ValueError(f"B12 input hash differs: {name}")
    native = load(NATIVE_DECK)
    keys = {"native_experiment", "thermal_state", "wave_domain_limits", "physical_margins"}
    if set(native) != keys | {"schema", "refusal_prerequisites"} or native["schema"] != 1:
        raise ValueError("invalid B12 native deck")
    # Keep the independent-history fixture immutable. Its digest is part of
    # existing reference receipts. Bind the native overlay separately.
    contract.update({key: native[key] for key in keys})
    if set(native["refusal_prerequisites"]) != set(RESERVES):
        raise ValueError("B12 requires a full-window reserve for both models of each pairing")
    contract["prerequisites"].update(native["refusal_prerequisites"])
    validate_native_experiment(contract)
    return contract


def validate_native_experiment(contract):
    """Tie the time cuts to host commits under the approved admissions.

    B accepts the 25 s shell only as a 2,400 s request. Early observers
    are read-only and may not shorten that request. At onset the quantity
    in J/s is an expectation of the initialized generator at t=0.
    """
    experiment = contract["native_experiment"]
    shell = experiment["shell"]
    if shell != {"density_per_m3": 250, "host_step_s": 25, "host_steps": 96,
                 "representatives_per_b_node": 60, "audit_cuts_s": [50, 100]}:
        raise ValueError("B12 shell requires the admitted 25 s by 96 schedule")
    controls = experiment["controls"]
    smoke = load(PHYSICS / "b11_legacy_benchmark_fixture.json")["smoke"]
    if controls != {"density_per_m3": smoke["density_per_m3"], "host_step_s": smoke["host_step_s"],
                     "host_steps": smoke["host_steps"], "representatives_per_b_node": smoke["representatives"],
                     "audit_cuts_s": [100, 200], "key": smoke["seed"]}:
        raise ValueError("B12 controls require the pinned B11 smoke schedule and key")
    if (experiment["onset"] != {"density_per_m3": 1, "audit_cuts_s": [0], "relative_margin": .01} or
            experiment["powered"] != {"audit_cuts_s": [2400], "family_alpha": .05, "coordinates": 8} or
            contract["physical_margins"]["onset_relative"] != .01 or
            contract["physical_margins"]["onset_relative_bias"] != .01/3):
        raise ValueError("B12 onset, bias allocation or powered family differs")


def schedule(contract, operator):
    if operator == "onset":
        return contract["native_experiment"]["onset"]
    if operator in ("off", "wave-frame-null"):
        return contract["native_experiment"]["controls"]
    shell = contract["native_experiment"]["shell"]
    if operator == "powered-feedback":
        return {**shell, "audit_cuts_s": contract["native_experiment"]["powered"]["audit_cuts_s"]}
    return shell


def conditions(contract, root=ROOT):
    """Return every open gate and reject purported evidence with invalid scope."""
    pending = {}
    for key, row in contract["prerequisites"].items():
        if row["status"] == "open" and set(row) == {"status", "reason"} and row["reason"]:
            pending[key] = row["reason"]
            continue
        if row["status"] != "qualified" or set(row) != {"status", "path", "sha256"}:
            raise ValueError(f"invalid B12 prerequisite declaration: {key}")
        path = root / row["path"]
        if root.resolve() not in path.resolve().parents or digest(path) != row["sha256"]:
            raise ValueError(f"B12 prerequisite hash or path differs: {key}")
        evidence = load(path)
        if (evidence["schema"] != 1 or evidence["gate"] != key or evidence["status"] != "PASS" or
                evidence["domain"] != contract["domain"] or evidence["layouts"] != contract["native_layouts"] or
                evidence["source_inputs"] != contract["source_inputs"] or
                evidence["native_deck_sha256"] != digest(NATIVE_DECK) or
                not re.fullmatch(r"[0-9a-f]{40}", evidence["revision"]) or not evidence["owner"] or
                not re.fullmatch(r"\d{4}-\d{2}-\d{2}", evidence["date"])):
            raise ValueError(f"B12 prerequisite scope differs: {key}")
        if key.startswith(("b11-", "reserve-")) or key == "budgeted-feedback":
            uncovered = validate_coverage(contract, key, evidence["cases"])
            if uncovered:
                pending[key] = {case: f"{key} has no receipt covering this case" for case in uncovered}
    # A qualified receipt cannot substitute for the actual physical inputs.
    if "thermal-domain" not in pending and any(contract[k] is None for k in
                                               ("thermal_state", "wave_domain_limits")):
        raise ValueError("qualified B12 thermal domain lacks the declared inputs")
    if "paired-deck" not in pending and not contract["native_seeds"]:
        raise ValueError("qualified B12 paired deck lacks the scored key map")
    return pending


def case_matrix(contract, suite, ranks):
    """Key a preparation by physical branch, not by the stored line direction."""
    if suite == "smoke":
        arms = [(branch, orientation, epsilon, arm) for branch in (-1, 1)
                for orientation in (-1, 1) for epsilon in (-0.2, 0.2)
                for arm in ("onset", "live", "frozen")]
        arms += [(1, 1, 0., "off"), (1, 1, 0., "wave-frame-null")]
    elif suite == "weekly":
        arms = [(branch, 1, epsilon, "powered-feedback")
                for branch in (-1, 1) for epsilon in (-0.2, 0.2)]
    else:
        raise ValueError("unknown B12 native suite")
    models = ("four-spectrum", "two-wave")
    cases = {
        f"B12:{pair}:{arm}:b{branch}:o{orientation}:a{epsilon:g}:mpi{rank}": {
            "pairing": pair, "operator": arm, "branch_relative_to_B": branch,
            "line_to_field": orientation, "anisotropy": epsilon, "ranks": rank,
            "omp_threads": 1, "cell": contract["cell"], "matched_models": list(models),
            "schedule": schedule(contract, arm),
            "cuts_s": schedule(contract, arm)["audit_cuts_s"],
            "seed": schedule(contract, arm).get("key"),
        }
        for pair in PAIRS for branch, orientation, epsilon, arm in arms for rank in ranks
    }
    for key, case in cases.items():
        if case["seed"] is None and contract["native_seeds"]:
            case["seed"] = contract["native_seeds"].get(key)
    return cases


def case_gates(case):
    keys = (*COMMON, "b11-"+case["pairing"])
    if case["operator"] in ("live", "powered-feedback"):
        keys += ("reserve-a", "reserve-b-"+case["pairing"])
    if case["operator"] == "powered-feedback":
        keys += ("budgeted-feedback",)
    return keys


def blockers(case, pending, case_key):
    blocked = {}
    for key in case_gates(case):
        reason = pending.get(key)
        if isinstance(reason, dict):
            reason = reason.get(case_key)
        if reason:
            blocked[key] = reason
    return blocked


def validate_coverage(contract, gate, rows):
    """Certify only the operator, representation, layout and window named in evidence.

    An unlisted coordinate stays open. A receipt that asserts an impossible
    or mismatched coordinate is invalid evidence. In particular, an early
    prefix cannot certify reserves for the suffix of the same run.
    """
    matrix = {key: case for suite in ("smoke", "weekly")
              for key, case in case_matrix(contract, suite, contract["native_layouts"]).items()
              if gate in case_gates(case)}
    if not isinstance(rows, dict) or not rows or set(rows) - set(matrix):
        raise ValueError(f"B12 prerequisite coverage differs: {gate}")
    for key, claimed in rows.items():
        if claimed != matrix[key]["schedule"]:
            raise ValueError(f"B12 prerequisite schedule differs: {gate} {key}")
    return set(matrix) - set(rows)


def check_native_report(payload, manifest, suite, revision, ranks):
    """Re-evaluate every prerequisite and verify the entire reported matrix."""
    try:
        contract = fixture(manifest)
        expected = case_matrix(contract, suite, ranks)
        pending = conditions(contract)
        rows = payload["results"]
        keys = [row["check"] for row in rows]
        if (payload["schema"] != 1 or payload["fixture_sha256"] != digest(manifest) or
                payload["native_deck_sha256"] != digest(NATIVE_DECK) or
                payload["build_revision"] != revision or payload["suite"] != suite or
                payload["frame"] != contract["frame"] or payload["units"] != contract["units"] or
                payload["launched"] != 0 or len(keys) != len(set(keys)) or set(keys) != set(expected)):
            raise ValueError("B12 prerequisite report has missing or duplicate keys or a mismatched identity")
        for row in rows:
            case = expected[row["check"]]
            blocked = blockers(case, pending, row["check"])
            if not blocked or row != blocked_row(row["check"], case, blocked):
                raise ValueError(f"invalid B12 prerequisite verdict or case: {row['check']}")
    except (KeyError, AttributeError, TypeError, ValueError, OSError) as error:
        return [("B12:evidence-identity", "ERROR", str(error))]
    return [("B12:evidence-identity", "PASS", "verified exact B12 case keys and named blockers")]


def blocked_row(key, case, blocked):
    return {"check": key, "status": "SKIP", "case": case, "blockers": blocked,
            "reason": "; ".join(blocked.values())}


def report_identity(contract, manifest, suite, revision):
    return {"schema": 1, "suite": suite, "build_revision": revision,
            "native_deck_sha256": digest(NATIVE_DECK),
            "fixture_sha256": digest(manifest), "frame": contract["frame"], "units": contract["units"]}


def equivalence_interval(lower, upper, margin):
    """Classify an evaluated bias-expanded interval, with open acceptance bounds."""
    if not all(map(math.isfinite, (lower, upper, margin))) or lower > upper or margin <= 0:
        raise ValueError("invalid B12 equivalence interval or margin")
    if -margin < lower <= upper < margin:
        return "PASS", "equivalent"
    if upper < -margin or lower > margin:
        return "FAIL", "material-difference"
    return "FAIL", "inconclusive"


def validate_readback_pair(a, b, case, contract):
    """Authenticate the coordinates of both readbacks before comparing data.

    A missing arm, swapped model, mismatched cut or duplicated cell owner
    invalidates the pair even when its aggregate energies happen to agree.
    """
    if a is None or b is None:
        raise ValueError("both B12 readbacks are required")
    a_model = "four-spectrum"
    b_model = "two-wave-"+case["pairing"]
    for report, model in ((a, a_model), (b, b_model)):
        if (report["model"] != model or report["case"] != case or
                report["frame"] != contract["frame"] or report["units"] != contract["units"] or
                report["domain"] != contract["domain"] or report["cell"] != case["cell"]):
            raise ValueError("B12 readback model, coordinates, or owner cell differs")
        if report["outcome"] != "completed":
            raise ValueError("B12 readback contains an incomplete or refused arm")
        cuts = report["cuts"]
        if [cut["time_s"] for cut in cuts] != case["cuts_s"]:
            raise ValueError("B12 published cuts differ")
        for cut in cuts:
            owner = cut["owner_rank"]
            if (type(owner) is not int or not 0 <= owner < case["ranks"] or
                    cut["owner_count"] != 1 or not math.isfinite(cut["time_s"])):
                raise ValueError("B12 readback has an invalid committed owner")


def b_null_cases():
    return [(model, ranks) for model in ("integrated", "wave-number-resolved") for ranks in (1, 2)]


def b_null_name(model, ranks):
    return f"B12:B-frozen-null:{model}:mpi{ranks}"


def check_b_null_report(payload, root, revision, executable):
    """Verify the complete case set before assigning the MPI consistency verdict."""
    try:
        rows = payload["results"]
        expected = {b_null_name(model, ranks) for model, ranks in b_null_cases()}
        if (payload["schema"] != 1 or len(rows) != len(expected) or
                {row["check"] for row in rows} != expected or
                any(row["status"] not in ("PASS", "FAIL", "ERROR") for row in rows) or
                payload["build_revision"] != revision or payload["amps_sha256"] != digest(executable) or
                payload["native_deck_sha256"] != digest(NATIVE_DECK)):
            raise ValueError("B12 B-null manifest, build or case set differs")
        for row in rows:
            folder = root/row["check"]
            if digest(folder/"request.txt") != row["request_sha256"]:
                raise ValueError("B12 null request digest differs")
            if row["status"] == "PASS":
                report = folder/"report/results.json"
                paths = {str(p.relative_to(root)) for p in
                         (folder/"report/B11N01/replicate-0").rglob("*.csv")}
                if (digest(report) != row["native_sha256"] or not paths or
                        set(row["raw_sha256"]) != paths or
                        any(digest(root/path) != sha for path, sha in row["raw_sha256"].items())):
                    raise ValueError("invalid B12 null native report or trace digest")
                metrics = row["metrics"]
                if (metrics["cuts"] != 2 or min(metrics["markers"], metrics["events"],
                                                metrics["carried_markers"]) <= 0 or
                        not math.isfinite(metrics["final_work_j"]) or
                        not re.fullmatch(r"[0-9a-f]{64}", metrics["path_sha256"])):
                    raise ValueError("B12 null report is missing keyed path coverage")
        for model in ("integrated", "wave-number-resolved"):
            one, two = (next(row for row in rows if row["check"] == b_null_name(model, n)) for n in (1, 2))
            if one["status"] == two["status"] == "PASS" and one["metrics"] != two["metrics"]:
                return [("B12:B-null-evidence", "FAIL", "keyed null path or committed work depends on MPI layout")]
    except (OSError, TypeError, KeyError, ValueError) as error:
        return [("B12:B-null-evidence", "ERROR", str(error))]
    return [("B12:B-null-evidence", "PASS", "verified case and artifact identities and compared completed MPI paths")]
