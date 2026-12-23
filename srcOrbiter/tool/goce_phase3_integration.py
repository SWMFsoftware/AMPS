#!/usr/bin/env python3
"""Assemble native integration receipts and preserve scientific dispositions."""

import argparse
import hashlib
import json
from pathlib import Path


STATUSES = {"PASS", "FAIL", "ERROR", "SKIPPED", "OPEN"}
NIGHTLY_TESTS = {"GOCE-flight-epoch-042", "GOCE-wall-selection"}
SLAB_REPLAYS = {"dria-v6-mix", "diffuse-60-r1", "diffuse-60-r1-native"}


def load_receipt(path):
    """Hash the same bytes that the report reads to record precise provenance."""
    raw = path.read_bytes()
    return json.loads(raw), {
        "path": str(path.resolve()),
        "sha256": hashlib.sha256(raw).hexdigest(),
    }


def gate_status(receipt, key="status"):
    status = receipt[key]
    if status not in STATUSES:
        raise ValueError(f"Unexpected {key} value in an integration receipt: {status!r}")
    return status


def aggregate(statuses):
    statuses = tuple(statuses)
    if not statuses:
        raise ValueError("Cannot score an empty set of checks")
    for status in ("ERROR", "FAIL", "OPEN", "SKIPPED"):
        if status in statuses:
            return status
    return "PASS"


def assemble(paths):
    provenance = {}
    data = {}
    for name, path in paths.items():
        data[name], provenance[name] = load_receipt(path)

    configuration = data["configuration"]
    sparta = data["sparta"]
    slabs = data["slab_readback"]
    replay = data["slab_replay"]
    nightly = data["nightly"]

    if sparta["schema"] != "goce-phase3-sparta-evidence/1":
        raise ValueError("Unrecognized SPARTA evidence schema")
    if nightly["schema"] != "goce-nightly-integration/1" or set(nightly["tests"]) != NIGHTLY_TESTS:
        raise ValueError("Expected both specific Table regression receipts")
    if not replay["replay_only"] or replay["independent_realizations"] != 0:
        raise ValueError("The slab replay receipt must identify matching, dependent replays")
    if set(replay["runs"]) != SLAB_REPLAYS:
        raise ValueError("Expected V6 DRIA and both V7 diffuse-60 replay runs")
    if not {"v2_original", "v4_mixed", "v6", "v7"}.issubset(slabs["historical_outcomes"]):
        raise ValueError("The slab receipt is missing required historical outcomes")
    production_build = configuration["normal_production_build"]
    if production_build["source_revision"] != nightly["source_revision"]:
        raise ValueError("The corrected and nightly builds were made from different AMPS revisions")
    prefix_identity = configuration["historical_prefix_replay"]["status"]
    # The producer describes a byte comparison. Convert its exact/different
    # decision for aggregation while retaining the native token in the index.
    prefix_status = {"EXACT": "PASS", "DIFFERENT": "FAIL"}[prefix_identity]

    # Evidence integrity and a successful replay are integration results.
    # Neither can change the physical status already recorded by a gate.
    controlled = sparta["controlled_amps_sparta"]
    archived = sparta["archived_goce_sparta"]
    integration = {
        "A.production_build": gate_status(production_build),
        "A.independent_native_control": gate_status(configuration["independent_native_control"]),
        "A.historical_prefix_replay": prefix_status,
        "B.evidence_audit": gate_status(sparta),
        "B.controlled_amps_sparta": gate_status(controlled),
        "B.archival_data_integrity": gate_status(archived, "integrity"),
        "C.native_archive_readback": gate_status(slabs),
        "C.linked_replays": aggregate(gate_status(row) for row in replay["runs"].values()),
        **{f"nightly.{name}": gate_status(row) for name, row in sorted(nightly["tests"].items())},
    }
    if integration["B.controlled_amps_sparta"] == "PASS" and (
        controlled["screens"] != 20 or controlled["screens_passed"] != 20
        or controlled["scored_force_windows"] != 80
        or not controlled["native_amps_force_matches_last_history_window"]
    ):
        raise ValueError("The controlled PASS is inconsistent with the native SPARTA evidence")
    if gate_status(nightly) != aggregate(integration[f"nightly.{name}"] for name in NIGHTLY_TESTS):
        raise ValueError("The nightly aggregate disagrees with its Table tests")

    qualification = configuration["qualification"]
    numerical_status = gate_status(qualification)
    archival_status = gate_status(archived)
    if qualification["production_configuration_frozen"] and numerical_status != "PASS":
        raise ValueError("The qualification receipt freezes a configuration with an unresolved gate")
    if archived["blockers"] and archival_status == "PASS":
        raise ValueError("Archival spacecraft PASS conflicts with unresolved benchmark inputs")
    return dict(
        schema="goce-phase3-integration-index/1",
        source_revision=nightly["source_revision"],
        integration_status=aggregate(integration.values()),
        integration_checks=integration,
        historical_prefix_identity=prefix_identity,
        qualification={
            "production_numerical": numerical_status,
            "production_configuration_frozen": qualification["production_configuration_frozen"],
            "archived_goce_sparta": archival_status,
            "archived_goce_sparta_blockers": archived["blockers"],
            "slab_historical_outcomes": slabs["historical_outcomes"],
        },
        input_receipts=provenance,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New JSON index path")
    names = ("configuration", "sparta", "slab_readback", "slab_replay", "nightly")
    for name in names:
        parser.add_argument("--" + name.replace("_", "-"), type=Path, required=True)
    args = parser.parse_args()
    try:
        report = assemble({name: getattr(args, name) for name in names})
        serialized = json.dumps(report, allow_nan=False, indent=2, sort_keys=True) + "\n"
        with args.output.open("x") as output:
            output.write(serialized)
    except (KeyError, OSError, TypeError, ValueError) as exc:
        parser.exit(2, f"Integration evidence error: {exc}\n")
    print(json.dumps(report["integration_checks"], sort_keys=True))
    return 0 if report["integration_status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
