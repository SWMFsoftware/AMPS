#!/usr/bin/env python3
"""Self-test the portable AMPS core-test control plane."""

from __future__ import annotations

import argparse
import contextlib
import importlib.util
import io
import json
import os
import signal
import socket
import subprocess
import sys
import threading
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Dict, List


HERE = Path(__file__).resolve()
TEST_ROOT = HERE.parents[3]
sys.path.insert(0, str(TEST_ROOT))
sys.path.insert(0, str(HERE.parent))

from lib.configuration import ConfigurationError, load_configuration  # noqa: E402
from lib.manifest import ManifestError, audit_inventory, load_manifest  # noqa: E402
from lib.runner_support import (case, error_result, load_context, main_guard,  # noqa: E402
                                write_result)
from native_configuration_isolation import test_native_configuration_isolation  # noqa: E402
from coverage_gates import test_coverage_gates  # noqa: E402


def _global_module():
    """Import the executable runner as a module without starting its CLI."""

    spec = importlib.util.spec_from_file_location("amps_core_global_runner", TEST_ROOT / "run_tests.py")
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot import global runner")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_layered_configuration(context: Dict) -> None:
    """Check file < environment < explicit-CLI precedence and path anchoring."""

    repo = Path(context["repo_root"])
    with TemporaryDirectory(prefix="amps-test-config-") as directory:
        overlay = Path(directory) / "machine.json"
        overlay.write_text(json.dumps({
            "schema_version": 1,
            "paths": {
                "output_root": "relative-results",
                "spice_path": "relative-cspice",
                "spice_kernels": "relative-kernels",
            },
            "tools": {"cxx": ["machine-cxx", "--driver"]},
            "execution": {"build_jobs": 3},
        }), encoding="utf-8")
        resolved = load_configuration(
            repo, TEST_ROOT / "config" / "default.json", [overlay],
            environ={
                "AMPS_TEST_BUILD_JOBS": "7", "AMPS_TEST_MPI_RANKS": "2",
                "AMPS_TEST_SPICE_PATH": str(Path(directory) / "env-cspice"),
                "AMPS_TEST_SPICE_KERNELS": str(Path(directory) / "env-kernels"),
            },
            build_jobs=11)
        assert resolved["tools"]["cxx"] == ["machine-cxx", "--driver"]
        assert resolved["execution"]["build_jobs"] == 11
        assert resolved["execution"]["mpi_ranks"] == 2
        assert resolved["paths"]["output_root"] == str((repo / "relative-results").resolve())
        assert resolved["paths"]["spice_path"] == str(
            (Path(directory) / "env-cspice").resolve())
        assert resolved["paths"]["spice_kernels"] == str(
            (Path(directory) / "env-kernels").resolve())

    # Committed qualification-machine profiles are part of the operator
    # contract.  Loading both through the production configuration path proves
    # that Passion's concrete profile and the copy-and-edit template retain the
    # current schema; it does not claim that template placeholder paths exist.
    profile_root = repo / "test" / "qualification-machine"
    passion = load_configuration(
        repo, TEST_ROOT / "config" / "default.json",
        [profile_root / "passion.json"], environ={})
    assert passion["tools"]["cxx"] == ["/usr/bin/g++"]
    assert passion["execution"]["build_jobs"] == 16
    assert passion["execution"]["mpi_ranks"] == 8
    assert passion["paths"]["spice_path"] == "/home/vtenishe/SPICE/cspice"
    load_configuration(
        repo, TEST_ROOT / "config" / "default.json",
        [profile_root / "template.json"], environ={})

    # The CLI must fail before registry selection or filesystem mutation when
    # no explicit machine profile is supplied.  Keep the profile directory and
    # template name in the diagnostic so a new machine can be configured
    # without reading runner source.
    omitted = subprocess.run(
        [sys.executable, str(TEST_ROOT / "run_tests.py"), "--list"],
        cwd=str(repo), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        universal_newlines=True, check=False)
    assert omitted.returncode == 2
    assert "--config is required" in omitted.stdout
    assert "test/qualification-machine" in omitted.stdout
    assert socket.gethostname().split(".", 1)[0] + ".json" in omitted.stdout
    assert "template.json" in omitted.stdout

    # AMPS_TEST_CONFIG remains a useful lower-precedence overlay, but it must
    # not satisfy the explicit CLI requirement.  Otherwise a stale login-shell
    # variable could silently choose the machine identity for a qualification
    # campaign and the command line would no longer be self-describing.
    inherited = dict(os.environ)
    inherited["AMPS_TEST_CONFIG"] = str(profile_root / "passion.json")
    environment_only = subprocess.run(
        [sys.executable, str(TEST_ROOT / "run_tests.py"), "--list"],
        cwd=str(repo), env=inherited, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, universal_newlines=True, check=False)
    assert environment_only.returncode == 2
    assert "--config is required" in environment_only.stdout


def test_schema_extensions(context: Dict) -> None:
    """Exercise backward-compatible capability and schema-version handling."""

    repo = Path(context["repo_root"])
    with TemporaryDirectory(prefix="amps-test-schema-") as directory:
        root = Path(directory)
        capability_file = root / "capabilities.json"
        capability_file.write_text(json.dumps({
            "schema_version": 1,
            "capabilities": {
                "cuda": {"available": False, "policy": "required"},
                "spice": True,
            },
        }), encoding="utf-8")
        resolved = load_configuration(
            repo, TEST_ROOT / "config" / "default.json", [capability_file],
            environ={})
        assert resolved["capabilities"]["cuda"] == {
            "available": False, "policy": "required"}
        assert resolved["capabilities"]["spice"] == {
            "available": True, "policy": "optional"}
        assert resolved["execution"]["default_campaign"] == "smoke"
        profiled = load_configuration(
            repo, TEST_ROOT / "config" / "default.json", [],
            environ={"AMPS_TEST_CAMPAIGN": "profile"})
        assert profiled["execution"]["default_campaign"] == "profile"
        module = _global_module()
        capability_test = {
            "id": "CAPABILITY-FIXTURE", "component": "src/test",
            "level": "unit", "runner": "never-started.py",
            "requires": {"tools": [], "paths": [], "capabilities": ["cuda"]}}
        reasons = module.missing_requirements(capability_test, resolved)
        assert reasons == ["required capability 'cuda' is unavailable"]
        assert module.required_capability_missing(reasons)
        policy_result = module.run_one(
            capability_test, resolved, root / "capability-output", False)
        assert policy_result["status"] == "ERROR"

        bad_version = root / "bad-version.json"
        bad_version.write_text('{"schema_version": 2}', encoding="utf-8")
        try:
            load_configuration(repo, TEST_ROOT / "config" / "default.json",
                               [bad_version], environ={})
        except ConfigurationError:
            pass
        else:
            raise AssertionError("configuration schema_version 2 was accepted")

        manifest_payload = json.loads((TEST_ROOT / "manifest.json").read_text(
            encoding="utf-8"))
        manifest_payload["tests"][1]["expected_cases"][0] = \
            manifest_payload["tests"][0]["expected_cases"][0]
        bad_manifest = root / "duplicate-case.json"
        bad_manifest.write_text(json.dumps(manifest_payload), encoding="utf-8")
        try:
            load_manifest(bad_manifest, repo, TEST_ROOT)
        except ManifestError:
            pass
        else:
            raise AssertionError("globally duplicated case ID was accepted")

        manifest_payload = json.loads((TEST_ROOT / "manifest.json").read_text(
            encoding="utf-8"))
        manifest_payload["schema_version"] = 2
        bad_manifest_version = root / "bad-manifest-version.json"
        bad_manifest_version.write_text(
            json.dumps(manifest_payload), encoding="utf-8")
        try:
            load_manifest(bad_manifest_version, repo, TEST_ROOT)
        except ManifestError:
            pass
        else:
            raise AssertionError("manifest schema_version 2 was accepted")

        # Imported model adapters must validate the *complete* central/local
        # registry before applying an individual selection.  Otherwise a
        # manifest edit could delete an expensive or failing local case and
        # the adapter would report a smaller green suite.  Exercise the shared
        # T11 boundary directly with synthetic identities; no model expected
        # value is duplicated here.
        common_spec = importlib.util.spec_from_file_location(
            "amps_t11_cme_common",
            TEST_ROOT / "tests" / "models" / "cme" / "common.py")
        assert common_spec is not None and common_spec.loader is not None
        common = importlib.util.module_from_spec(common_spec)
        common_spec.loader.exec_module(common)
        complete_rows = [
            {"id": "IMPORTED-A", "status": "PASS", "message": ""},
            {"id": "IMPORTED-B", "status": "SKIP", "message": ""},
        ]
        narrowed = {"test": {
            "expected_cases": ["IMPORTED-A"],
            "selected_cases": ["IMPORTED-A"],
        }}
        try:
            common.selected_rows(narrowed, complete_rows)
        except RuntimeError:
            pass
        else:
            raise AssertionError("narrowed imported model registry was accepted")
        selected = common.selected_rows({"test": {
            "expected_cases": ["IMPORTED-A", "IMPORTED-B"],
            "selected_cases": ["IMPORTED-B"],
        }}, complete_rows)
        assert [row["id"] for row in selected] == ["IMPORTED-B"]


def test_registry_and_inventory(context: Dict) -> None:
    """Ensure the committed registry and coverage ledger agree with this tree."""

    repo = Path(context["repo_root"])
    tests = load_manifest(TEST_ROOT / "manifest.json", repo, TEST_ROOT)
    entries, errors = audit_inventory(TEST_ROOT / "component_inventory.json", repo, tests)
    assert not errors, "; ".join(errors)
    identifiers = {item["id"] for item in tests}
    assert "CORE-HARNESS-001" in identifiers
    assert len(entries) >= 20


def test_selection_contract(context: Dict) -> None:
    """Pin exact-ID selection so future scheduler changes cannot broaden runs."""

    module = _global_module()
    repo = Path(context["repo_root"])
    tests = load_manifest(TEST_ROOT / "manifest.json", repo, TEST_ROOT)
    args = argparse.Namespace(
        test=["CORE-GENERAL-INPUT-001"], match=[], component=[], all=False,
        case=[], campaign="smoke", tier=None)
    selected = module.select_tests(tests, args)
    assert [item["id"] for item in selected] == ["CORE-GENERAL-INPUT-001"]
    case_args = argparse.Namespace(
        test=[], match=[], component=[], all=False, case=["INP-03"],
        campaign="smoke", tier=None)
    selected = module.select_tests(tests, case_args)
    assert [item["id"] for item in selected] == ["CORE-GENERAL-INPUT-001"]
    assert selected[0]["selected_cases"] == ["INP-03"]
    alias_args = argparse.Namespace(
        test=["CORE-PIC-PHYSICS-001"], match=[], component=[], all=False,
        case=[], campaign="smoke", tier=None)
    selected = module.select_tests(tests, alias_args)
    assert [item["id"] for item in selected] == ["CORE-PIC-NATIVE-001"]
    # 36 + 1: T4-BOUNDARY-BORIS-CHORD-001 (Phase 1c, finding F26, 2026-11-29)
    assert len(selected[0]["selected_cases"]) == 37
    assert all(value.startswith(("PHYS-", "T4-"))
               for value in selected[0]["selected_cases"])

    # T10 deliberately exposes three user-facing family selectors while one
    # exclusive owner performs the two checkout-wide builds. Pin each exact
    # alias mapping here so a manifest edit cannot silently broaden an alias,
    # omit a collective case, or create a second native build owner.
    mpi_alias_cases = {
        "CORE-PIC-MPI-HALO-001": [
            "PIC-MPI-HALO-REPLACE-001", "PIC-MPI-HALO-ADD-001",
            "PIC-MPI-SEND-MASK-001", "PIC-MPI-BLOCK-PACK-001"],
        "CORE-PIC-MPI-MIGRATION-001": [
            "PIC-MPI-PARTICLE-EXCHANGE-001",
            "PIC-MPI-PARTICLE-REPARTITION-001",
            "PIC-MPI-OUTER-LOSS-001", "PIC-MPI-PERIODIC-EXCHANGE-001"],
        "CORE-PIC-MPI-RANK-INVARIANCE-001": [
            "PIC-MPI-AFFINITY-DIAGNOSTICS-001",
            "PIC-MPI-RESTART-SAME-001",
            "PIC-MPI-RESTART-REPARTITION-001",
            "PIC-MPI-RANK-INVARIANCE-001"],
    }
    for alias, expected in mpi_alias_cases.items():
        mpi_alias_args = argparse.Namespace(
            test=[alias], match=[], component=[], all=False, case=[],
            campaign="smoke", tier=None)
        selected = module.select_tests(tests, mpi_alias_args)
        assert [item["id"] for item in selected] == [
            "CORE-MESH-MPI-OWNERSHIP-001"]
        assert selected[0]["selected_cases"] == expected

    legacy_tier_args = argparse.Namespace(
        test=[], match=[], component=[], all=False, case=[],
        campaign=None, tier="smoke")
    assert module.select_tests(tests, legacy_tier_args)

    # Full validation is a distinct execution contract rather than a spelling
    # of --all: both select every registered owner, but full validation also
    # propagates qualification intent to application adapters.  Selection must
    # remain complete and cannot be narrowed by a campaign, component, suite,
    # or individual-case selector that would make the label misleading.
    full_args = argparse.Namespace(
        test=[], match=[], component=[], all=False, case=[],
        campaign=None, tier=None, full_validation=True)
    full_selected = module.select_tests(tests, full_args)
    assert [item["id"] for item in full_selected] == [
        item["id"] for item in tests]
    assert sum(len(item["selected_cases"]) for item in full_selected) == sum(
        len(item["expected_cases"]) for item in tests)
    narrowed_full_args = argparse.Namespace(
        test=["CORE-GENERAL-INPUT-001"], match=[], component=[], all=False,
        case=[], campaign=None, tier=None, full_validation=True)
    try:
        module.select_tests(tests, narrowed_full_args)
    except ManifestError as error:
        assert "cannot be combined" in str(error)
    else:
        raise AssertionError("--full-validation accepted a narrowed selection")

    # The complete registry is partitioned into one core stream and one stream
    # per registered application.  The list formatter must expose application
    # totals even for a narrowed selection and then print each selected stream
    # in a separate, unambiguous section.
    streams = module.group_test_streams(full_selected)
    assert [item["id"] for item in streams] == [
        "core", "application-srcEnceladus", "application-srcMoon"]
    # The order-preserving performance owner adds one core suite and thirteen
    # cases; CRC and native signatures add five more cases to existing owners.
    # The shared chemical database adds exactly one source-only suite/case.
    # Pin the new independent totals explicitly rather than deriving expected
    # values from production grouping, which would conceal a lost owner.
    # Moving field lines added five container cases and two native owners;
    # SEP integration adds the 30 numerical, 15 native (including MCP08), and
    # ten material restart IDs. Pin their full inventory independently: do not
    # calculate the expectation from the registry being tested.
    # Stage 7 additionally registers one late material-restore rejection ID
    # and the twenty-case native/operator/thread continuation owner.
    # Stage 8 adds five compatibility/admission and three native rejection
    # cases. Stage 9 adds the three complete 400-step application cases.
    # Stage 11 adds the twenty-case immutable material contract owner.
    # Stage 12 adds ten upstream cases to SWCME, and Stage 14 adds ten
    # background-assembly cases to the existing coronal-CME owner.
    # Moon M3 (e5f2978, 2026-11-23) makes the regression owner import the
    # linked I21-I24 outcomes that srcMoon/test/run_all_test.py already
    # registers: srcMoon grows from 36 + 10 = 46 to 40 + 10 = 50 cases.
    # The Enceladus case-runner/runtime-mesh work (2026-11-13) adds two generic
    # input/digest core cases (INP-06/07) and eight Enceladus cases (U09, U10,
    # N06-N11) on top of the upstream inventory: core 1220 + 2 = 1222 and
    # Enceladus 62 + 8 = 70. The suite counts are unchanged (new cases only).
    # 2026-11-27: the existing CORE-PIC-DEPOSITION-001 owner adds six
    # stand-alone shape-gradient/GC magnetization-current cases (4 -> 10);
    # no suite is added (+6 core cases).
    # 2026-11-27 (gate K1, src/pic/gyro/PHASE1_DESIGN.md): the new stand-alone
    # owner CORE-GYRO-IMPLICIT-RESPONSE-001 adds one nightly/extended suite and
    # ten cases (+1 core suite, +10 core cases).
    # Combined (merged 2026-11-28): core 62 + 1 = 63 suites and
    # 1220 + 2 + 6 + 10 = 1238 cases; Enceladus 3/70; Moon 2/50.
    # 2026-11-29 (Phase 1c, finding F26): the new stand-alone owner
    # CORE-PIC-SPHERE-CONTACT-001 adds one nightly/extended suite and nine
    # cases, and the existing CORE-PIC-NATIVE-001 owner adds the Boris chord
    # wiring case T4-BOUNDARY-BORIS-CHORD-001: core 63 + 1 = 64 suites and
    # 1238 + 9 + 1 = 1248 cases.
    suite_counts = [len(item["tests"]) for item in streams]
    assert suite_counts == [64, 3, 2], "suites per stream: %r" % suite_counts
    case_counts = [sum(len(test["selected_cases"]) for _, test in item["tests"])
                   for item in streams]
    # Phase 2 WI-2 adds one case to the existing CORE-UNITS-001 owner.
    assert case_counts == [1249, 70, 50], "cases per stream: %r" % case_counts
    # srcMoon test IDs are frozen by its roadmap (U01-U26 stand-alone,
    # I01-I46 linked). Pin each owner's exact identities from those ranges,
    # not only their number, so exchanging one ID for another or moving an
    # ID between the regression and M0 owners cannot pass unnoticed.
    moon_cases = {test["id"]: set(test["selected_cases"])
                  for _, test in streams[2]["tests"]}
    expected_moon_cases = {
        "APPLICATION-MOON-REGRESSION-001":
            {"MOON-U%02d" % index for index in range(1, 27)} |
            {"MOON-I%02d" % index for index in range(11, 25)},
        "APPLICATION-MOON-M0-001":
            {"MOON-I%02d" % index for index in range(1, 11)},
    }
    assert moon_cases == expected_moon_cases, "srcMoon ownership differs: %r" % {
        owner: sorted(moon_cases.get(owner, set()) ^ expected)
        for owner, expected in expected_moon_cases.items()}
    listed = io.StringIO()
    with contextlib.redirect_stdout(listed):
        module.print_tests(
            full_selected, registered_tests=tests, stream_jobs=3, suite_jobs=2)
    listing = listed.getvalue()
    assert "REGISTERED APPLICATIONS count=2" in listing
    assert "srcEnceladus" in listing and "srcMoon" in listing
    assert "STREAM 1/3 id=core" in listing
    assert "STREAM 2/3 id=application-srcEnceladus" in listing
    assert "STREAM 3/3 id=application-srcMoon" in listing
    assert "concurrent_limit=3 suites_per_stream=2" in listing

    # Campaign names are operational contracts, not aliases for identical
    # selections. Smoke is dependency-light, nightly is the complete current
    # deterministic registry, distributed selects both the two-rank channel
    # suite and T10's 1/2/4-rank collective matrix, extended adds the optional-
    # provider/interface module to the configured native applications, and
    # profile selects only clean native profiles. T3's mesh owner performs
    # three serial DIM builds internally; T10 performs its rank matrix inside
    # one exclusive owner so the campaign never races two checkout-wide
    # Config.pl/build transitions.
    # Pinning these complete sets makes a campaign-membership edit deliberate:
    # a new suite cannot silently introduce an MPI launch or AMPS rebuild into
    # machine bring-up, nor disappear from the routine nightly campaign.
    def campaign_ids(name: str) -> set:
        campaign_args = argparse.Namespace(
            test=[], match=[], component=[], all=False, case=[],
            campaign=name, tier=None)
        return {item["id"] for item in module.select_tests(tests, campaign_args)}

    assert campaign_ids("smoke") == {
        "CORE-CHEMICAL-DATABASE-001",
        "CORE-HARNESS-001", "CORE-GENERAL-INPUT-001",
        "CORE-GENERAL-CONTAINERS-001", "CORE-GENERAL-NUMERICS-001",
        "CORE-GENERAL-RNG-001", "CORE-GENERAL-LOGGER-001",
        "CORE-UNITS-001", "CORE-SPECIES-RADIATION-001",
        "CORE-COMET-LIBRARIES-001"}
    assert campaign_ids("nightly") == {
        "CORE-CHEMICAL-DATABASE-001",
        "CORE-PIC-PERFORMANCE-001",
        "CORE-HARNESS-001", "CORE-GENERAL-INPUT-001",
        "CORE-GENERAL-CONTAINERS-001", "CORE-GENERAL-NUMERICS-001",
        "CORE-GENERAL-RNG-001", "CORE-GENERAL-MPI-001",
        "CORE-GENERAL-LOGGER-001", "CORE-UNITS-001",
        "CORE-SPECIES-RADIATION-001", "CORE-INTERFACE-ABI-001",
        "CORE-CHEMICAL-SOLVER-001", "CORE-COMET-LIBRARIES-001",
        "CORE-SURFACE-EXOSPHERE-001", "CORE-EXOSPHERE-SPHERE-NATIVE-001",
        "CORE-SPUTTERING-001",
        "CORE-DUST-001", "CORE-DUST-NATIVE-001",
        "CORE-DUST-INJECTION-NATIVE-001",
        "CORE-PIC-NATIVE-001", "CORE-PIC-WEIGHT-TIME-LOCAL-001",
        "CORE-PIC-WEIGHT-TIME-SINGLE-GLOBAL-001",
        "CORE-PIC-SPLIT-MERGE-001",
        "CORE-PIC-PERIODIC-001", "CORE-PIC-COLLISION-VHS-001",
        "CORE-PIC-COLLISION-VSS-001", "CORE-PIC-IDF-ROTZ-Z2-001",
        "CORE-PIC-IDF-ROTZ-Z10-001",
        "CORE-PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-001",
        "CORE-PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-001",
        "CORE-PHOTOCHEM-DAUGHTER-001",
        "CORE-T6-REACTIONS-NATIVE-001", "CORE-MESH-NATIVE-001",
        "CORE-MESH-MPI-OWNERSHIP-001",
        "CORE-ECSIM-OPERATORS-001", "CORE-ECSIM-BOUNDARIES-001",
        "CORE-PIC-DEPOSITION-001", "CORE-GYRO-IMPLICIT-RESPONSE-001",
        "CORE-PIC-SPHERE-CONTACT-001",
        "CORE-PIC-FIELD-SOLVER-001",
        "CORE-PIC-AUXILIARY-001", "CORE-PIC-FIELD-LINE-001",
        "CORE-PIC-CALLBACK-OUTPUT-001", "CORE-PIC-RESTART-001",
        "CORE-PIC-DATAFILE-001", "CORE-PIC-OUTPUT-001"}
    assert campaign_ids("distributed") == {
        "CORE-GENERAL-MPI-001", "CORE-MESH-MPI-OWNERSHIP-001",
        "CORE-PIC-PERFORMANCE-001"}
    assert campaign_ids("extended") == {
        "CORE-CHEMICAL-DATABASE-001",
        "CORE-PIC-PERFORMANCE-001",
        "CORE-COMET-LIBRARIES-001",
        "CORE-INTERFACE-ABI-001", "CORE-PIC-NATIVE-001",
        "CORE-EXOSPHERE-SPHERE-NATIVE-001",
        "CORE-PIC-PERIODIC-001", "CORE-PIC-COLLISION-VHS-001",
        "CORE-PIC-COLLISION-VSS-001", "CORE-PIC-IDF-ROTZ-Z2-001",
        "CORE-PIC-IDF-ROTZ-Z10-001", "CORE-PIC-SPLIT-MERGE-001",
        "CORE-PHOTOCHEM-DAUGHTER-001",
        "CORE-T6-REACTIONS-NATIVE-001", "CORE-DUST-NATIVE-001",
        "CORE-DUST-INJECTION-NATIVE-001", "CORE-MESH-MPI-OWNERSHIP-001",
        "CORE-MESH-NATIVE-001",
        "CORE-ECSIM-OPERATORS-001",
        "CORE-ECSIM-BOUNDARIES-001", "CORE-PIC-DEPOSITION-001",
        "CORE-GYRO-IMPLICIT-RESPONSE-001", "CORE-PIC-SPHERE-CONTACT-001",
        "CORE-PIC-FIELD-SOLVER-001", "CORE-PIC-AUXILIARY-001",
        "CORE-PIC-FIELD-LINE-001", "CORE-PIC-CALLBACK-OUTPUT-001",
        "CORE-PIC-FIELD-LINE-NATIVE-SERIAL-001",
        "CORE-PIC-FIELD-LINE-NATIVE-MPI-001",
        "CORE-PIC-RESTART-001", "CORE-PIC-DATAFILE-001",
        "CORE-PIC-OUTPUT-001",
        "CORE-MODEL-SEP-COMMON-001", "CORE-MODEL-SWCME-001",
        "CORE-MODEL-SEP-CORONAL-CME-001",
        "CORE-MODEL-SEP-CORONA-SWCME-FULL-001",
        "CORE-MODEL-SEP-CORONA-SWCME-REDUCED-001",
        "CORE-SEP-STANDALONE-INTEGRATION-001",
        "CORE-SEP-STANDALONE-NATIVE-001",
        "CORE-SEP-MATERIAL-CHECKPOINT-001",
        "CORE-SEP-STAGE7-CHECKPOINT-001",
        "CORE-SEP-MATERIAL-BACKGROUND-001",
        "CORE-SEP-BACKEND-ADMISSION-001",
        "CORE-SEP-BACKEND-NATIVE-001",
        "CORE-SEP-FULL-APPLICATION-001",
        "CORE-LEGACY-REGISTRY-AUDIT-001",
        "CORE-T12-PORTABILITY-001",
        "APPLICATION-ENCELADUS-FORWARD-001",
        "APPLICATION-ENCELADUS-NATIVE-STARTUP-001",
        "APPLICATION-ENCELADUS-E3-001",
        "APPLICATION-MOON-REGRESSION-001",
        "APPLICATION-MOON-M0-001"}
    # Application smoke is an explicit orchestration boundary.  Pinning the
    # complete set prevents a new application from silently acquiring a
    # checkout-wide build in routine site campaigns, while also ensuring that
    # either imported application cannot disappear from the global procedure.
    assert campaign_ids("application-smoke") == {
        "APPLICATION-ENCELADUS-FORWARD-001",
        "APPLICATION-ENCELADUS-NATIVE-STARTUP-001",
        "APPLICATION-MOON-REGRESSION-001",
        "APPLICATION-MOON-M0-001"}
    assert campaign_ids("profile") == {
        "CORE-PIC-NATIVE-001", "CORE-PIC-WEIGHT-TIME-LOCAL-001",
        "CORE-EXOSPHERE-SPHERE-NATIVE-001",
        "CORE-PIC-WEIGHT-TIME-SINGLE-GLOBAL-001",
        "CORE-PIC-SPLIT-MERGE-001",
        "CORE-PIC-PERIODIC-001", "CORE-PIC-COLLISION-VHS-001",
        "CORE-PIC-COLLISION-VSS-001", "CORE-PIC-IDF-ROTZ-Z2-001",
        "CORE-PIC-IDF-ROTZ-Z10-001",
        "CORE-PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-001",
        "CORE-PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-001",
        "CORE-PHOTOCHEM-DAUGHTER-001",
        "CORE-T6-REACTIONS-NATIVE-001", "CORE-DUST-NATIVE-001",
        "CORE-DUST-INJECTION-NATIVE-001",
        "CORE-MESH-NATIVE-001", "CORE-MESH-MPI-OWNERSHIP-001",
        "CORE-ECSIM-OPERATORS-001"}

    unknown_case_args = argparse.Namespace(
        test=[], match=[], component=[], all=False, case=["UNKNOWN-CASE-001"],
        campaign="smoke", tier=None)
    try:
        module.select_tests(tests, unknown_case_args)
    except ManifestError:
        pass
    else:
        raise AssertionError("unknown exact case ID was accepted")

    ordered = module.order_tests(tests[:3], "shuffle", 1729)
    repeated = module.order_tests(tests[:3], "shuffle", 1729)
    assert [(item["id"], item["selected_cases"]) for item in ordered] == [
        (item["id"], item["selected_cases"]) for item in repeated]
    reversed_tests = module.order_tests(tests[:2], "reverse", 0)
    assert [item["id"] for item in reversed_tests] == [
        tests[1]["id"], tests[0]["id"]]
    assert reversed_tests[-1]["selected_cases"] == list(
        reversed(tests[0]["expected_cases"]))


def test_result_protocol(context: Dict) -> None:
    """Prove that a PASS wrapper cannot conceal a failed individual case."""

    module = _global_module()
    test = {
        "id": "PROTOCOL-TEST", "component": "src/test", "level": "unit",
        "expected_cases": ["CASE-A"],
    }
    payload = {
        "schema_version": 1, "id": "PROTOCOL-TEST", "status": "PASS",
        "message": "ok", "cases": [{"id": "CASE-A", "status": "PASS", "message": "ok"}],
    }
    status, message, cases = module.validate_result(test, payload, 0)
    assert status == "PASS" and len(cases) == 1
    hidden = dict(payload)
    hidden["cases"] = [{"id": "CASE-A", "status": "FAIL", "message": "bad"}]
    status, message, cases = module.validate_result(test, hidden, 0)
    assert status == "ERROR" and "hides" in message
    empty = dict(payload)
    empty["cases"] = []
    status, message, cases = module.validate_result(test, empty, 0)
    assert status == "ERROR" and "without any executed cases" in message
    wrong = dict(payload)
    wrong["cases"] = [{"id": "CASE-B", "status": "PASS", "message": "ok"}]
    status, message, cases = module.validate_result(test, wrong, 0)
    assert status == "ERROR" and "registry mismatch" in message

    # Infrastructure failures must remain visible under the exact requested
    # identities.  Otherwise the global validator can only report a secondary
    # empty-registry error, obscuring the compiler/launcher/parser exception
    # that actually prevented execution.  A selected one-case run reports one
    # ERROR row; it must not invent results for the unrequested sibling.
    with TemporaryDirectory(prefix="amps-test-error-result-") as directory:
        receipt = Path(directory) / "result.json"
        error_context = {
            "test": {
                "id": "PROTOCOL-ERROR-FIXTURE",
                "expected_cases": ["CASE-A", "CASE-B"],
                "selected_cases": ["CASE-B"],
            },
            "result_file": str(receipt),
        }
        assert error_result(error_context, RuntimeError("fixture failure")) == 2
        reported = json.loads(receipt.read_text(encoding="utf-8"))
        assert reported["status"] == "ERROR"
        assert reported["cases"] == [{
            "id": "CASE-B", "status": "ERROR",
            "message": "RuntimeError: fixture failure",
        }]

        # Invalid selections can be the exception's cause. Error publication
        # must not echo an empty, duplicate, foreign, or ill-typed selection,
        # because each would trigger a second registry error in the parent and
        # hide the useful root cause. The complete valid owner registry is the
        # deterministic fallback in all four forms.
        for index, malformed in enumerate((
                [], ["CASE-A", "CASE-A"], ["FOREIGN"], ["CASE-A", 7])):
            malformed_receipt = Path(directory) / "malformed-{}.json".format(index)
            error_context["test"]["selected_cases"] = malformed
            error_context["result_file"] = str(malformed_receipt)
            assert error_result(
                error_context, RuntimeError("selection failure")) == 2
            malformed_result = json.loads(
                malformed_receipt.read_text(encoding="utf-8"))
            assert [row["id"] for row in malformed_result["cases"]] == [
                "CASE-A", "CASE-B"]
            assert all(row["status"] == "ERROR"
                       for row in malformed_result["cases"])


def test_scheduler_barriers(context: Dict) -> None:
    """Prove exclusive suites are isolated without reordering the registry."""

    module = _global_module()
    tests = [
        {"id": "A", "exclusive": False},
        {"id": "B", "exclusive": False},
        {"id": "C", "exclusive": True},
        {"id": "D", "exclusive": False},
        {"id": "E", "exclusive": True},
    ]
    batches = module.execution_batches(tests)
    observed = [[item[1]["id"] for item in batch] for batch in batches]
    assert observed == [["A", "B"], ["C"], ["D"], ["E"]]


def _fixture_config(context: Dict, directory: Path) -> Dict:
    """Return a real normalized profile redirected into a disposable root."""

    config = load_configuration(
        Path(context["repo_root"]), TEST_ROOT / "config" / "default.json",
        environ={})
    config["paths"]["output_root"] = str(directory)
    config["paths"]["temporary_root"] = ""
    config["tools"]["python"] = [sys.executable]
    config["execution"]["keep_work"] = "always"
    return config


def _fixture_test(identifier: str, runner: Path, mode: str,
                  timeout: int = 5) -> Dict:
    return {
        "id": identifier,
        "component": "src/test",
        "level": "unit",
        "tiers": ["smoke"],
        "campaigns": ["smoke"],
        "runner": "fixture.py",
        "runner_path": str(runner),
        "description": "process-control fixture",
        "requires": {"tools": ["python"], "paths": [], "capabilities": []},
        "expected_cases": ["FIXTURE-CASE-001"],
        "selected_cases": ["FIXTURE-CASE-001"],
        "fixture_mode": mode,
        "timeout_seconds": timeout,
        "exclusive": False,
    }


def _write_fixture_runner(path: Path) -> None:
    """Create a hostile child adapter used to exercise the real subprocess path."""

    path.write_text(r'''#!/usr/bin/env python3
import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--context", required=True)
args = parser.parse_args()
context = json.loads(Path(args.context).read_text(encoding="utf-8"))
mode = context["test"].get("fixture_mode")
result = Path(context["result_file"])
if mode == "malformed":
    result.write_text("{not-json", encoding="utf-8")
elif mode == "partial":
    Path(str(result) + ".tmp").write_text('{"schema_version": 1', encoding="utf-8")
elif mode == "missing" or mode == "crash":
    if mode == "crash":
        os._exit(7)
elif mode == "timeout":
    child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"])
    artifact = Path(context["artifact_dir"])
    artifact.mkdir(parents=True, exist_ok=True)
    (artifact / "child.pid").write_text(str(child.pid), encoding="utf-8")
    time.sleep(30)
else:
    payload = {
        "schema_version": 1,
        "id": context["test"]["id"],
        "status": "PASS",
        "message": "fixture pass",
        "cases": [{
            "id": "FIXTURE-CASE-001",
            "status": "FAIL" if mode == "hidden-failure" else "PASS",
            "message": "injected hidden failure" if mode == "hidden-failure" else "ok",
        }],
    }
    result.write_text(json.dumps(payload), encoding="utf-8")
    if mode == "bad-exit":
        sys.exit(1)
''', encoding="utf-8")


def test_subprocess_receipts(context: Dict) -> None:
    """Reject stale, missing, partial, malformed, crashed, and exit-mismatched receipts."""

    module = _global_module()
    with TemporaryDirectory(prefix="amps-test-subprocess-") as directory:
        root = Path(directory)
        runner = root / "fixture_runner.py"
        _write_fixture_runner(runner)
        config = _fixture_config(context, root)
        for mode in ("malformed", "partial", "missing", "crash", "bad-exit",
                     "hidden-failure"):
            output = root / ("output-" + mode)
            test = _fixture_test("FIXTURE-" + mode.upper(), runner, mode)
            if mode == "missing":
                stale = output / "work" / test["id"] / "result.json"
                stale.parent.mkdir(parents=True, exist_ok=True)
                stale.write_text(json.dumps({
                    "schema_version": 1, "id": test["id"], "status": "PASS",
                    "message": "stale", "cases": [{
                        "id": "FIXTURE-CASE-001", "status": "PASS", "message": "stale"}],
                }), encoding="utf-8")
            result = module.run_one(test, config, output, False)
            assert result["status"] == "ERROR", (mode, result)


def test_timeout_cleanup(context: Dict) -> None:
    """Timeout and an actual SIGINT must both reap the complete child tree."""

    module = _global_module()
    with TemporaryDirectory(prefix="amps-test-timeout-") as directory:
        root = Path(directory)
        runner = root / "fixture_runner.py"
        _write_fixture_runner(runner)
        config = _fixture_config(context, root)
        output = root / "output"
        test = _fixture_test("FIXTURE-TIMEOUT", runner, "timeout", timeout=1)
        result = module.run_one(test, config, output, False)
        assert result["status"] == "ERROR" and "timed out" in result["message"]
        pid_file = output / "artifacts" / test["id"] / "child.pid"
        child_pid = int(pid_file.read_text(encoding="utf-8"))
        def descendant_is_gone(child_pid: int) -> bool:
            """Treat a reaped process or a transient zombie as no longer active."""

            proc_stat = Path("/proc") / str(child_pid) / "stat"
            if not proc_stat.exists():
                return True
            fields = proc_stat.read_text(encoding="utf-8", errors="replace").split()
            if len(fields) > 2 and fields[2] == "Z":
                return True
            return False

        deadline = time.monotonic() + 3.0
        while time.monotonic() < deadline and not descendant_is_gone(child_pid):
            time.sleep(0.05)
        if not descendant_is_gone(child_pid):
            raise AssertionError("timed-out descendant {} remains alive".format(child_pid))

        # Exercise run_one's BaseException boundary with a real interrupt, not
        # a monkey-patched exception.  The forked controller is deliberately
        # outside the adapter's new session.  Sending SIGINT only to that
        # controller therefore proves that run_one catches KeyboardInterrupt,
        # kills the adapter-owned process group, waits for it, and then
        # re-raises.  This is the same control path used by Ctrl-C in a nightly
        # driver and is distinct from the timeout path above.
        if os.name != "posix" or not hasattr(os, "fork"):
            raise AssertionError("interrupt cleanup test requires POSIX process groups")
        interrupt_output = root / "interrupt-output"
        interrupt_test = _fixture_test(
            "FIXTURE-INTERRUPT", runner, "timeout", timeout=20)
        controller_pid = os.fork()
        if controller_pid == 0:  # pragma: no cover - assertions run in parent
            signal.signal(signal.SIGINT, signal.default_int_handler)
            try:
                module.run_one(
                    interrupt_test, config, interrupt_output, False)
            except KeyboardInterrupt:
                os._exit(130)
            except BaseException:
                os._exit(2)
            os._exit(3)

        interrupt_child_file = (
            interrupt_output / "artifacts" / interrupt_test["id"] / "child.pid")
        waited = False
        try:
            deadline = time.monotonic() + 5.0
            while time.monotonic() < deadline and not interrupt_child_file.is_file():
                time.sleep(0.05)
            assert interrupt_child_file.is_file(), "interrupt fixture did not start descendant"
            interrupt_child_pid = int(interrupt_child_file.read_text(encoding="utf-8"))
            os.kill(controller_pid, signal.SIGINT)
            _, controller_status = os.waitpid(controller_pid, 0)
            waited = True
            assert os.WIFEXITED(controller_status), controller_status
            assert os.WEXITSTATUS(controller_status) == 130, controller_status
            deadline = time.monotonic() + 3.0
            while (time.monotonic() < deadline and
                   not descendant_is_gone(interrupt_child_pid)):
                time.sleep(0.05)
            if not descendant_is_gone(interrupt_child_pid):
                raise AssertionError(
                    "interrupted descendant {} remains alive".format(
                        interrupt_child_pid))
        finally:
            if not waited:
                try:
                    os.kill(controller_pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                os.waitpid(controller_pid, 0)


def test_scheduler_concurrency(context: Dict) -> None:
    """Bound concurrency and stop scheduling after fail-fast observes failure."""

    module = _global_module()
    lock = threading.Lock()
    active = [0]
    active_exclusive = [0]
    maximum = [0]
    started: List[str] = []
    overlap_violations: List[str] = []

    def fake_run(test, config, output, dry_run, case_prefix="    "):
        with lock:
            if test.get("exclusive", False):
                if active[0] != 0:
                    overlap_violations.append("exclusive-overlap")
                active_exclusive[0] += 1
            elif active_exclusive[0] != 0:
                overlap_violations.append("shared-overlap")
            active[0] += 1
            maximum[0] = max(maximum[0], active[0])
            started.append(test["id"])
        time.sleep(0.01 if test.get("fail") else 0.04)
        with lock:
            active[0] -= 1
            if test.get("exclusive", False):
                active_exclusive[0] -= 1
        status = "FAIL" if test.get("fail") else "PASS"
        return {
            "id": test["id"], "component": "src/test", "level": "unit",
            "status": status, "message": "fixture", "seconds": 0.04,
            "runner": "fixture", "log": "", "work_dir": "",
            "artifact_dir": "", "cases": [], "evidence": [], "metrics": {},
        }

    original = module.run_one
    module.run_one = fake_run
    try:
        tests = [(index, {"id": name, "component": "src/test", "level": "unit",
                          "runner": "fixture", "fail": False})
                 for index, name in enumerate(("A", "B", "C", "D"))]
        completed = module.run_batch(
            tests, 4, {}, Path("."), False, jobs=2, fail_fast=False)
        assert [index for index, _ in completed] == [0, 1, 2, 3]
        assert maximum[0] == 2

        started[:] = []
        active[0] = 0
        active_exclusive[0] = 0
        maximum[0] = 0
        fail_tests = [
            (0, {"id": "FAIL-FIRST", "component": "src/test", "level": "unit",
                 "runner": "fixture", "fail": True}),
            (1, {"id": "IN-FLIGHT", "component": "src/test", "level": "unit",
                 "runner": "fixture", "fail": False}),
            (2, {"id": "MUST-NOT-START", "component": "src/test", "level": "unit",
                 "runner": "fixture", "fail": False}),
        ]
        module.run_batch(
            fail_tests, 3, {}, Path("."), False, jobs=2, fail_fast=True)
        assert set(started) == {"FAIL-FIRST", "IN-FLIGHT"}

        # Three independent streams may overlap their nonexclusive work.  The
        # global checkout gate must nevertheless make an exclusive/native
        # suite run alone, including against nonexclusive suites in a different
        # application stream.  This is the safety property that permits
        # --streams N without racing Config.pl or root build transitions.
        started[:] = []
        active[0] = 0
        maximum[0] = 0
        stream_tests = [
            {"id": "CORE-SHARED", "component": "src/test", "level": "unit",
             "runner": "fixture", "fail": False, "exclusive": False,
             "expected_cases": ["CORE-SHARED-CASE"],
             "selected_cases": ["CORE-SHARED-CASE"]},
            {"id": "ENC-EXCLUSIVE", "component": "srcEnceladus", "level": "system",
             "runner": "fixture", "fail": False, "exclusive": True,
             "expected_cases": ["ENC-EXCLUSIVE-CASE"],
             "selected_cases": ["ENC-EXCLUSIVE-CASE"]},
            {"id": "MOON-SHARED", "component": "srcMoon", "level": "system",
             "runner": "fixture", "fail": False, "exclusive": False,
             "expected_cases": ["MOON-SHARED-CASE"],
             "selected_cases": ["MOON-SHARED-CASE"]},
        ]
        with TemporaryDirectory(prefix="amps-stream-scheduler-") as directory:
            indexed, by_stream = module.run_test_streams(
                module.group_test_streams(stream_tests), len(stream_tests), {},
                Path(directory), False, jobs=1, stream_jobs=3, fail_fast=False)
            assert [item[0] for item in indexed] == [0, 1, 2]
            assert set(by_stream) == {
                "core", "application-srcEnceladus", "application-srcMoon"}
            stream_metadata = module.write_stream_reports(
                Path(directory), module.group_test_streams(stream_tests), by_stream)
            assert [item["id"] for item in stream_metadata] == [
                "core", "application-srcEnceladus", "application-srcMoon"]
            assert all(Path(item["report"]).is_file() for item in stream_metadata)
            assert all(Path(item["log"]).is_file() for item in stream_metadata)
            assert overlap_violations == []
    finally:
        module.run_one = original


def test_final_result_inventory(context: Dict) -> None:
    """Require terminal, JSON, and JUnit views to reconcile exactly."""

    module = _global_module()
    results = [
        {
            "id": "SUITE-A", "component": "src/test", "status": "PASS",
            "message": "ok", "seconds": 0.1, "log": "suite-a.log", "cases": [
                {"id": "CASE-A1", "status": "PASS", "message": "ok"},
                {"id": "CASE-A2", "status": "FAIL", "message": "bad"},
            ],
        },
        {
            "id": "SUITE-B", "component": "src/test", "status": "SKIP",
            "message": "missing tool", "seconds": 0.025,
            "log": "suite-b.log", "cases": [],
        },
    ]
    rows = module.individual_results(results)
    assert [row["id"] for row in rows] == ["CASE-A1", "CASE-A2", "SUITE-B"]
    assert [row["kind"] for row in rows] == ["case", "case", "suite"]
    assert module.counts(rows) == {
        "PASS": 1, "FAIL": 1, "SKIP": 1, "ERROR": 0, "TOTAL": 3}

    # The user's contract is the terminal report, not merely an internal list.
    # Capture the formatter directly so removal of the heading, a case row, or
    # the typed suite-level fallback becomes a deterministic harness failure.
    terminal = io.StringIO()
    with contextlib.redirect_stdout(terminal):
        module.print_final_results(rows)
    report = terminal.getvalue()
    assert report.startswith("FINAL INDIVIDUAL TEST RESULTS\n")
    assert "PASS  CASE-A1" in report
    assert "FAIL  CASE-A2" in report
    assert "SKIP  SUITE-B" in report
    assert "suite-level: no individual case evidence" in report

    # Exercise the actual report writers, not a second implementation of their
    # counting rules.  The JSON normalized rows and JUnit attributes/case names
    # must describe the same three outcomes printed above.
    with TemporaryDirectory(prefix="amps-test-report-") as directory:
        report_root = Path(directory)
        json_path = report_root / "result.json"
        junit_path = report_root / "result.xml"
        module.write_json(json_path, {
            "individual_results": rows,
            "individual_counts": module.counts(rows),
        })
        module.write_junit(junit_path, results, 0.125)
        json_receipt = json.loads(json_path.read_text(encoding="utf-8"))
        assert json_receipt["individual_results"] == rows
        assert json_receipt["individual_counts"] == {
            "PASS": 1, "FAIL": 1, "SKIP": 1, "ERROR": 0, "TOTAL": 3}
        junit = ET.parse(str(junit_path)).getroot()
        assert junit.attrib["tests"] == "3"
        assert junit.attrib["failures"] == "1"
        assert junit.attrib["errors"] == "0"
        assert junit.attrib["skipped"] == "1"
        assert [node.attrib["name"] for node in junit.findall("testcase")] == [
            "SUITE-A/CASE-A1", "SUITE-A/CASE-A2", "SUITE-B/SUITE-B"]


def test_traceability_contract(context: Dict) -> None:
    """Require exhaustive source/mode classification and known case owners."""

    repo = Path(context["repo_root"])
    tests = load_manifest(TEST_ROOT / "manifest.json", repo, TEST_ROOT)
    case_ids = [case_id for test in tests for case_id in test["expected_cases"]]
    assert case_ids and len(case_ids) == len(set(case_ids))
    for test in tests:
        assert test["expected_cases"], test["id"]

    spec = importlib.util.spec_from_file_location(
        "amps_traceability_validator", TEST_ROOT / "validate_traceability.py")
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot import traceability validator")
    validator = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(validator)
    # Compact historical SEP IDs are exact quoted registry literals. This
    # negative control protects source ownership: prose, partial spellings or
    # a longer nonexistent ID must not make an absent compact case look owned.
    compact='\"MCP01\" \'SINT07R\' \"SINT14N\" MCP02 \"MCP100\" \"prefixMCP03\" \"MCP04suffix\" \"CP05C01\" \"CP05OF03\" \"TCR02\" \"CP05C010\" \"CP05CF01\"'
    assert [m.group(1) for m in validator.COMPACT_SEP_ID.finditer(compact)] == [
        'MCP01','SINT07R','SINT14N','CP05C01','CP05OF03','TCR02']
    validation = validator.Validation()
    trace = validator.load_json(TEST_ROOT / "source_traceability.json", validation)
    contracts = validator.load_json(
        TEST_ROOT / "configuration_contracts.json", validation)
    # Feed traceability the same expanded manifest used above.  Imported T11
    # registries live in case_registries.json and are resolved by
    # load_manifest(); reparsing raw manifest JSON here would drop 637 stable
    # cases and create a second, contradictory governance view.
    manifest = {"tests": tests}
    inventory = validator.load_json(
        TEST_ROOT / "component_inventory.json", validation)
    expanded = validator.validate_traceability(
        trace, manifest, inventory, validation)
    contract_counts = validator.validate_contracts(
        contracts, manifest, trace, validation)
    validator.validate_test_catalog(tests, inventory, validation)
    assert not validation.errors, "; ".join(validation.errors)
    assert expanded["translation_unit_count"] > 0
    assert expanded["manifest_case_count"] == len(case_ids)
    assert sum(contract_counts.values()) > 0


def main() -> int:
    context = load_context("Self-test the AMPS core-test runner")
    tests: List[tuple] = [
        ("HARNESS-CONFIG-001", "configuration precedence and path resolution",
         test_layered_configuration),
        ("HARNESS-NATIVE-CONFIG-ISOLATION-001",
         "native adapters pin build mode and reject stale or contradictory configuration",
         test_native_configuration_isolation),
        ("HARNESS-MANIFEST-001", "manifest and component-inventory consistency",
         test_registry_and_inventory),
        ("HARNESS-SELECTION-001", "exact test-selection contract",
         test_selection_contract),
        ("HARNESS-PROTOCOL-001", "result protocol rejects hidden failures",
         test_result_protocol),
        ("HARNESS-SCHEDULER-001", "concurrent scheduler preserves exclusive barriers",
         test_scheduler_barriers),
        ("HARNESS-REPORT-001", "final individual-result inventory and counts reconcile",
         test_final_result_inventory),
        ("HARNESS-SCHEMA-001", "campaign/capability schema and version rejection",
         test_schema_extensions),
        ("HARNESS-SUBPROCESS-001", "hostile subprocess receipt rejection",
         test_subprocess_receipts),
        ("HARNESS-TIMEOUT-001", "timeout/interrupt kill complete process groups",
         test_timeout_cleanup),
        ("HARNESS-CONCURRENCY-001", "bounded concurrency and fail-fast scheduling",
         test_scheduler_concurrency),
        ("HARNESS-TRACEABILITY-001", "global case ownership registry",
         test_traceability_contract),
        ("HARNESS-COVERAGE-GATES-001", "standalone and strict coverage governance with rejection controls",
         test_coverage_gates),
    ]
    by_id = {item[0]: item for item in tests}
    selected = list(context["test"].get(
        "selected_cases", context["test"].get("expected_cases", by_id)))
    results = []
    for identifier in selected:
        if identifier not in by_id:
            results.append(case(identifier, "ERROR", "unknown harness case"))
            continue
        identifier, description, function = by_id[identifier]
        print("[CASE] RUN  {} {}".format(identifier, description), flush=True)
        try:
            function(context)
            results.append(case(identifier, "PASS", "ok"))
        except Exception as error:  # every self-test failure belongs in structured evidence
            results.append(case(identifier, "FAIL", "{}: {}".format(type(error).__name__, error)))
    status = "PASS" if all(item["status"] == "PASS" for item in results) else "FAIL"
    return write_result(context, status,
                        "{} of {} harness checks passed".format(
                            sum(item["status"] == "PASS" for item in results), len(results)),
                        cases=results)


if __name__ == "__main__":
    main_guard(main)
