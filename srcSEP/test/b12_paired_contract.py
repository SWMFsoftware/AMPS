"""B12 case inventory and portable evidence reader."""

import hashlib
import json
import math
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[2]
PHYSICS = ROOT / "srcSEP/validation/physics"
FIXTURE = PHYSICS / "b12_paired_model_fixture.json"
SOURCE_CASES = ("identity", "conservative-projection", "resolved-readback", "helicity",
                "signed-ledger", "onset-quadrature", "kinetic-history", "evidence-reader")
PAIRS = ("resolved", "integrated")
COMMON = ("track-a-native", "stationary-a", "thermal-domain", "paired-deck")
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
    return contract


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
                not re.fullmatch(r"[0-9a-f]{40}", evidence["revision"]) or not evidence["owner"] or
                not re.fullmatch(r"\d{4}-\d{2}-\d{2}", evidence["date"])):
            raise ValueError(f"B12 prerequisite scope differs: {key}")
    # A qualified receipt cannot substitute for the actual physical inputs.
    if "thermal-domain" not in pending and any(contract[k] is None for k in
                                               ("thermal_state", "wave_domain_limits")):
        raise ValueError("qualified B12 thermal domain lacks the declared inputs")
    if "paired-deck" not in pending and any(contract[k] is None for k in
                                            ("native_cuts_s", "native_seeds", "physical_margins")):
        raise ValueError("qualified B12 paired deck lacks the declared scoring inputs")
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
    return {
        f"B12:{pair}:{arm}:b{branch}:o{orientation}:a{epsilon:g}:mpi{rank}": {
            "pairing": pair, "operator": arm, "branch_relative_to_B": branch,
            "line_to_field": orientation, "anisotropy": epsilon, "ranks": rank,
            "omp_threads": 1, "cell": contract["cell"], "matched_models": list(models),
            "cuts_s": contract["native_cuts_s"], "seed": contract["native_seeds"],
        }
        for pair in PAIRS for branch, orientation, epsilon, arm in arms for rank in ranks
    }


def blockers(case, pending):
    keys = (*COMMON, "b11-"+case["pairing"])
    if case["operator"] == "powered-feedback":
        keys += ("budgeted-feedback",)
    return {key: pending[key] for key in keys if key in pending}


def check_native_report(payload, manifest, suite, revision, ranks):
    """Re-evaluate every prerequisite and verify the entire reported matrix."""
    try:
        contract = fixture(manifest)
        expected = case_matrix(contract, suite, ranks)
        pending = conditions(contract)
        rows = payload["results"]
        keys = [row["check"] for row in rows]
        if (payload["schema"] != 1 or payload["fixture_sha256"] != digest(manifest) or
                payload["build_revision"] != revision or payload["suite"] != suite or
                payload["frame"] != contract["frame"] or payload["units"] != contract["units"] or
                payload["launched"] != 0 or len(keys) != len(set(keys)) or set(keys) != set(expected)):
            raise ValueError("B12 prerequisite report has missing or duplicate keys or a mismatched identity")
        for row in rows:
            case = expected[row["check"]]
            blocked = blockers(case, pending)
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
            "fixture_sha256": digest(manifest), "frame": contract["frame"], "units": contract["units"]}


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
