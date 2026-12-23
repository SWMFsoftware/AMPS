#!/usr/bin/env python3
"""Verify the frozen Phase 3 slab control and the separate GOCE reference gate."""

import argparse
from io import BytesIO
import json
from pathlib import Path
import sys
from zipfile import BadZipFile, ZipFile

from audit_goce_sparta_reference import ARCHIVES, STL, TABLE, digest, read_table
from convert_goce_sparta_mesh import intersections, read_geometry, shell_ready, topology

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "test"))
import goce_sparta_slab as control


# These pins identify the independent, revised four-arm numerical
# control and its canonical archive. A fresh scientific run has its
# own receipt and is not silently substituted in a frozen audit.
FROZEN_PLAN_SHA256 = "0bb6b2b56b3073b47f6b4d78c20a4a92b2d4dc7347b4d4acb63749da31fb289a"
FROZEN_COMPARISON_SHA256 = "59ac1a23007728a50a3ed6309af39bb84e680e91b8004e111a0246f62e630899"
FROZEN_BLOCKS_SHA256 = "7a99150bc4600668f03c535ca9b6e45d6c6108c23ecf0493dfd9d2276548b69e"
SPARTA_EXE_SHA256 = "bf54e1d63fdc99b986810d2be902f4a6b9cf50e86824cb5095f19d873865c313"
SPARTA_REVISION = "d45cd118e48c77190e32be8163a63e692d91a3e0"
AMPS_HISTORY_SHA256 = "66bba97a132fa1914f80dec4d09e47ce6cdc0aae53d15261adc8a1698244005e"
GOCE_ARCHIVE_SHA256 = dict(zip(ARCHIVES, (
    "ae6599143b59f1fab80868cefc8286b3727b57c60b59c36445fd02f9e0f390e2",
    "64464de6cfda7537f7f3d4b3cca547aea663dbfc6cfbef6c9c578f356a5c8b1e",
    "47a6a03e0a2ab23f472f606b77b12a651f6134969ec3caaaf86e304135f21b27",
)))
GOCE_STL_SHA256 = "8c0982b50c694913ef66ae596665ea1e3a15f5eec8e96510679d7530f723c68f"
README_SHA256 = {
    "geometry_version_02_README.txt": "3b23abdff1ec68271dd95adf5d34121c0b34ae6fae237ed0ca8d52ee6fc4b307",
    "repository_README.txt": "e52654e75ec0f6e882027ad61a39d9bd92890e814607e2731cafc49fa0811ef7",
}
BLOCKERS = {
    "simulation_surface": "Original SPARTA mesh, dimensional scale and release-to-simulation correspondence",
    "signed_transform": "Mesh, inflow and coefficient-axis signs, angle rotation sequence and frame",
    "direct_nodes": "Original simulated coordinates and which released values were interpolated or fitted",
    "case_inputs": "Exact direct-node gas mass, density, temperature, drift and re-emission settings",
}


def checked_bytes(path, expected):
    """Read once so the exact validated bytes are the ones used later."""
    blob = path.read_bytes()
    found = digest(blob)
    if found != expected:
        raise ValueError(f"SHA-256 mismatch for {path} (expected {expected}, found {found})")
    return blob


def read_zip_member(path, expected, member):
    blob = checked_bytes(path, expected)
    with ZipFile(BytesIO(blob)) as source:
        failed_member = source.testzip()
        if failed_member is not None:
            raise ValueError(f"ZIP CRC mismatch for {path}/{failed_member}")
        return source.read(member)


def audit_archive(archive_root):
    """Audit released data exactly while preserving the missing-input gate."""
    table, stl_v1, stl_v2 = (read_zip_member(archive_root / name, GOCE_ARCHIVE_SHA256[name], member)
                            for name, member in zip(ARCHIVES, (TABLE, STL, STL)))
    for name, expected in README_SHA256.items():
        checked_bytes(archive_root / name, expected)
    if stl_v1 != stl_v2 or digest(stl_v1) != GOCE_STL_SHA256:
        raise ValueError("The two pinned GOCE geometry releases disagree")
    rows, axes = read_table(table)
    points, faces = read_geometry(stl_v1)
    mesh_topology = topology(points, faces)
    mesh_contacts = intersections(points, faces)
    # Recompute the release's geometric defect from decimal coordinates.
    # A release with different evidence must be separately reviewed, not
    # silently reused as the original matched simulation geometry.
    bad_pairs = mesh_contacts["invalid_intersection_pairs_1_based"]
    if (len(points), len(faces), len(bad_pairs)) != (1242, 2480, 26):
        raise ValueError("Unexpected canonical mesh topology or intersection count")
    if shell_ready(mesh_topology, mesh_contacts):
        raise ValueError("Expected the released mesh to fail the embedded-shell gate")
    return dict(
        status="SKIPPED", integrity="PASS",
        purpose="Archived GOCE direct solver comparison",
        archive_sha256=GOCE_ARCHIVE_SHA256, readme_sha256=README_SHA256,
        table_sha256=digest(table), table_rows=len(rows), table_axes=dict(zip(("S", "ALPHA", "BETA"), axes)),
        table_reference_kind="LOOKUP_VALUES", identified_direct_nodes=0,
        stl_sha256=GOCE_STL_SHA256, topology=mesh_topology, intersections=mesh_contacts,
        blockers=BLOCKERS,
        reference_uncertainty="Unavailable by node in the released table",
    )


def scored_file_keys(plan):
    return {f"{name}/{file}" for name in plan["jobs"]
            for file in ("force-blocks.out", "stdout.log", "run.status")}


def audit_control(control_root, amps, amps_build, sparta, sparta_source, replay):
    """Regenerate decks, validate native force identity and rescore frozen blocks."""
    plan_bytes = checked_bytes(control_root / "plan.json", FROZEN_PLAN_SHA256)
    comparison_bytes = checked_bytes(control_root / "comparison.json", FROZEN_COMPARISON_SHA256)
    blocks_bytes = checked_bytes(control_root / "coefficient-blocks.csv", FROZEN_BLOCKS_SHA256)
    checked_bytes(sparta, SPARTA_EXE_SHA256)
    plan = json.loads(plan_bytes)
    evidence = json.loads(comparison_bytes)
    if (plan["sparta_version"] != SPARTA_REVISION
            or plan["source_sha256"] != control.SPARTA_SOURCE_SHA256
            or plan["executable_sha256"] != SPARTA_EXE_SHA256):
        raise ValueError("SPARTA pin disagrees with the frozen benchmark plan")
    if set(evidence["scored_outputs_sha256"]) != scored_file_keys(plan):
        raise ValueError("Scored output inventory does not cover every planned run")
    native = amps / control.CASE / "PT/plots"
    history_path = native / "force-history.jsonl"
    history = checked_bytes(history_path, AMPS_HISTORY_SHA256)
    if json.loads(history.splitlines()[-1]) != json.loads((native / "force.json").read_bytes()):
        raise ValueError("Final native AMPS force differs from the last force-history window")
    # Rebuild the plan from the native AMPS state, including actual linked
    # executable/geometry hashes, input and receipt consistency and the
    # independently evaluated panel force. This executes neither solver.
    control.prepare(amps, amps_build, sparta, sparta_source, replay)
    replay_plan = replay / "plan.json"
    if replay_plan.read_bytes() != plan_bytes:
        raise ValueError("Reconstructed benchmark plan differs from the frozen control")
    for name, job in plan["jobs"].items():
        for file, expected in job["input_sha256"].items():
            original = checked_bytes(control_root / name / file, expected)
            if (replay / name / file).read_bytes() != original:
                raise ValueError(f"Reconstructed SPARTA input differs for {name}/{file}")
    for file, expected in evidence["scored_outputs_sha256"].items():
        (replay / file).write_bytes(checked_bytes(control_root / file, expected))
    score = control.report(replay)
    if ((replay / "comparison.json").read_bytes() != comparison_bytes
            or (replay / "coefficient-blocks.csv").read_bytes() != blocks_bytes):
        raise ValueError("Recomputed control result differs from the frozen receipt")
    contrasts = evidence["contrast_nominal_minus"]
    return dict(
        status="PASS" if score == 0 else "FAIL", integrity="PASS",
        purpose="Controlled collisionless pure-O CLL convex-slab cross-solver verification",
        sparta_revision=SPARTA_REVISION, sparta_source_sha256=control.SPARTA_SOURCE_SHA256,
        sparta_executable_sha256=SPARTA_EXE_SHA256, plan_sha256=FROZEN_PLAN_SHA256,
        comparison_sha256=FROZEN_COMPARISON_SHA256, coefficient_blocks_sha256=FROZEN_BLOCKS_SHA256,
        native_amps_force_history_sha256=AMPS_HISTORY_SHA256,
        native_amps_force_matches_last_history_window=True,
        native_amps_inputs_and_force_sha256=plan["state"]["file_sha256"],
        cases=len(plan["jobs"]), native_scored_outputs=len(evidence["scored_outputs_sha256"]),
        scored_force_windows=len(blocks_bytes.splitlines())-1,
        screens=sum(len(row["gates"]) for row in contrasts.values()),
        screens_passed=sum(sum(row["gates"]) for row in contrasts.values()),
        targets=evidence["targets"], contrast_nominal_minus=contrasts,
    )


def verify(archive, control_root, amps, amps_build, sparta, sparta_source, output):
    output.mkdir(parents=True)
    # Audit each evidence branch independently. If either is corrupt or
    # missing, keep the other branch and record the error. Archival input
    # audit success never authorizes execution of the GOCE comparison.
    checks = {}
    for name, audit, args in (
        ("archived_goce_sparta", audit_archive, (archive,)),
        ("controlled_amps_sparta", audit_control, (control_root, amps, amps_build, sparta,
                                                  sparta_source, output / "controlled-replay")),
    ):
        try:
            checks[name] = audit(*args)
        except (OSError, ValueError, KeyError, BadZipFile) as error:
            checks[name] = dict(integrity="ERROR",
                                status="SKIPPED" if name == "archived_goce_sparta" else "ERROR",
                                detail=str(error))
            if name == "archived_goce_sparta":
                checks[name]["blockers"] = BLOCKERS
    goce = checks["archived_goce_sparta"]
    slab = checks["controlled_amps_sparta"]
    status = ("ERROR" if any(x["integrity"] == "ERROR" for x in (goce, slab)) else slab["status"])
    data = dict(schema="goce-phase3-sparta-evidence/1", status=status,
                audit_code_sha256=digest(Path(__file__).read_bytes()), **checks)
    (output / "evidence.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    return {"PASS": 0, "FAIL": 1, "ERROR": 2}[status]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "control", "amps", "amps_build", "sparta", "sparta_source", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    return verify(args.archive, args.control, args.amps, args.amps_build, args.sparta,
                  args.sparta_source, args.output)


if __name__ == "__main__":
    raise SystemExit(main())
