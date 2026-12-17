#!/usr/bin/env python3
"""Build srcSEP or srcSEP3D natively, run all of its test procedures, and
report how many tests ran, passed, failed, and were skipped, with the list of
failed tests (name, runner, message, and test-log location).

This is the shared implementation behind ``srcSEP/test/run_all_test.sh`` and
``srcSEP3D/test/run_all_test.sh`` (each wrapper calls it with ``--app``).

Design
------
* A *step* is one command (or the native build) from the application's step
  table.  Steps are either ``test`` steps, which run many tests and write a
  report, or ``check`` steps (the build, initialization previews), which are a
  single pass/fail outcome taken from the exit status.
* After a test step finishes, its *result reader* converts the report that
  step's runner already writes (JSON where available, otherwise the runner's
  stable text format) into uniform :class:`TestRecord` objects with a status
  in PASS/FAIL/SKIP/ERROR, the runner's name, the message, and a test-log
  location.  Runners are not re-implemented; the reader only interprets them.
* Every failed test gets a log location, in this order of preference:
  1. the runner's own per-test log or diagnostic file;
  2. the test's section copied from a shared runner log, or its captured
     output, into ``OUTPUT_DIR/failed-tests/<step>/<test>.log`` (each copied
     file starts with a header naming its source and line range);
  3. the step log and the line holding the test's failure line (used where a
     runner genuinely cannot separate tests, e.g. one MPI process running
     several native tests).
* Fail-safe accounting: a test step whose report is missing or unreadable
  contributes one ERROR record ``<step>:results-unavailable``; a step that
  exits nonzero although its report contains no failing test contributes one
  ERROR record ``<step>:exit-status``.  A failure therefore cannot look green.
* Counting: "test executions" is the sum over all steps.  "Unique tests"
  de-duplicates records that carry the same (namespace, test ID); only steps
  that genuinely run the same tests share a namespace (for srcSEP3D, the
  stage-1 registry tests that both run-tests-all and pd-mover execute).  The
  worst status wins (FAIL > ERROR > SKIP > PASS).

Outputs (OUTPUT_DIR defaults to test_output/run_all_test/<app>-<UTC time>)
-------
* ``NN-<step>.log``: complete terminal output of each step;
* ``run_all_test.log`` (or ``--log``): everything printed to the terminal;
* ``run_all_test.json``: all steps, counts, and every test record;
* ``failed_tests.txt``: the failed-test list in plain text;
* ``failed-tests/<step>/<test>.log``: copied per-test logs (see above);
* optional JUnit XML (``--junit FILE``).

Exit status: 0 when every executed check passed and no test FAILed or
ERRORed; 1 otherwise; 2 for usage or preflight errors.

Requires Python 3.8 or newer and only the standard library.
"""

from __future__ import annotations

import argparse
import itertools
import ast
import datetime as _datetime
import hashlib
import importlib.util
import json
import os
import re
import shlex
import subprocess
import sys
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Sequence, TextIO, Tuple
from xml.sax.saxutils import escape as _xml_escape

AMPS_ROOT = Path(__file__).resolve().parents[1]

STATUSES = ("PASS", "FAIL", "SKIP", "ERROR")
# Worst status wins when the same test is seen more than once.
SEVERITY = {"PASS": 0, "SKIP": 1, "ERROR": 2, "FAIL": 3}


# ---------------------------------------------------------------------------
# Data model
# ---------------------------------------------------------------------------

@dataclass
class TestRecord:
    """One test (or check) outcome in the uniform vocabulary.

    test_id    name as the runner reports it (scoped runners use scope/ID)
    status     PASS, FAIL, SKIP, or ERROR (normalized by normalize_status)
    message    runner message or failure reason, single line
    step       step that ran it; runner = command/script that produced it
    log, line  test-log location; line is 1-based, 0 = whole file
    evidence   other per-test files (JSON/XML reports, artifact directories)
    namespace  de-duplication scope for "unique tests" (see module docstring)
    kind       "test" or "check"
    """
    test_id: str
    status: str
    message: str
    step: str
    runner: str
    log: str = ""
    line: int = 0
    evidence: List[str] = field(default_factory=list)
    namespace: str = ""
    kind: str = "test"


class ResultsUnavailable(Exception):
    """Raised by a reader when its step's report is missing or unreadable."""


@dataclass
class StepContext:
    """What a result reader needs to know about one finished step."""
    step: "Step"
    output_dir: Path          # OUTPUT_DIR of the whole run
    step_log: Path            # complete terminal output of this step
    exit_code: int
    started: float           # time.time() when the step started
    failed_dir: Path          # OUTPUT_DIR/failed-tests/<step>

    def record(self, test_id: str, status: str, message: str = "", *,
               log: str = "", line: int = 0, evidence: Sequence[str] = (),
               runner: str = "") -> TestRecord:
        """Build a TestRecord with this step's defaults filled in."""
        return TestRecord(
            test_id=test_id, status=normalize_status(status),
            message=one_line(message), step=self.step.name,
            runner=runner or self.step.runner, log=log or str(self.step_log),
            line=line, evidence=[str(item) for item in evidence],
            namespace=self.step.namespace or self.step.name,
            kind=self.step.kind)


Reader = Callable[[StepContext], List[TestRecord]]


@dataclass
class Step:
    """One entry of an application's step table.

    commands  argv lists run in order from the AMPS root; the first nonzero
              exit stops the step.  ``pre`` (optional) runs first with the
              step log and returns an exit code (used for the build preflight).
    reader    converts the step's report into TestRecords (test steps only).
    runner    label shown for this step's tests (script or command name).
    long      skipped by --quick.
    extended run only when explicitly selected with --only.
    make_dirs directories created before the step (native --test-json parents).
    """
    name: str
    description: str
    commands: List[List[str]]
    kind: str = "test"
    reader: Optional[Reader] = None
    runner: str = ""
    namespace: str = ""
    long: bool = False
    env: Dict[str, str] = field(default_factory=dict)
    pre: Optional[Callable[[TextIO], int]] = None
    make_dirs: List[Path] = field(default_factory=list)
    extended: bool = False


@dataclass
class StepRun:
    step: Step
    status: str               # PASS/FAIL for checks and test steps, SKIP, DRY
    exit_code: Optional[int]
    seconds: float
    log: str
    records: List[TestRecord] = field(default_factory=list)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def normalize_status(raw: object) -> str:
    """Map the runners' spellings onto PASS/FAIL/SKIP/ERROR.

    passed/pass/ok -> PASS; failed/fail/failure -> FAIL; skipped/skip ->
    SKIP; errors/error/MISSING (pd-mover) -> ERROR.  Anything unknown is an
    ERROR, so an unexpected runner state is never counted as a pass."""
    text = str(raw).strip().upper()
    if text in ("PASS", "PASSED", "OK"):
        return "PASS"
    if text in ("FAIL", "FAILED", "FAILURE"):
        return "FAIL"
    if text in ("SKIP", "SKIPPED"):
        return "SKIP"
    return "ERROR"


def one_line(text: object, limit: int = 300) -> str:
    """Collapse whitespace and bound the length of a message for reports."""
    value = " ".join(str(text or "").split())
    return value if len(value) <= limit else value[:limit - 3] + "..."


def utc_stamp() -> str:
    return _datetime.datetime.now(_datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def read_json(path: Path) -> dict:
    """Load a report; any problem becomes ResultsUnavailable for the step."""
    if not path.is_file():
        raise ResultsUnavailable(f"report not found: {path}")
    try:
        return json.loads(path.read_text(encoding="utf-8", errors="replace"))
    except (OSError, ValueError) as error:
        raise ResultsUnavailable(f"cannot read report {path}: {error}")


def find_line(path: Path, pattern: str) -> int:
    """1-based number of the first line matching regex pattern (0 if none)."""
    try:
        with path.open(encoding="utf-8", errors="replace") as stream:
            regex = re.compile(pattern)
            for number, line in enumerate(stream, start=1):
                if regex.search(line):
                    return number
    except OSError:
        pass
    return 0


def safe_name(test_id: str) -> str:
    """File-system-safe name for a copied per-test log."""
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", test_id) or "test"


def write_test_log(ctx: StepContext, test_id: str, body: str, *,
                   source: str, first: int = 0, last: int = 0) -> str:
    """Write OUTPUT_DIR/failed-tests/<step>/<test>.log and return its path.

    The header names the test, step, runner, and the source the body was
    copied from (with its line range when it is a section of a shared log),
    so the extracted file can always be traced back."""
    ctx.failed_dir.mkdir(parents=True, exist_ok=True)
    target = ctx.failed_dir / (safe_name(test_id) + ".log")
    span = f" lines {first}-{last}" if first else ""
    header = (f"# test:   {test_id}\n# step:   {ctx.step.name}\n"
              f"# runner: {ctx.step.runner}\n# source: {source}{span}\n\n")
    target.write_text(header + body, encoding="utf-8")
    return str(target)


def worst(records: Iterable[TestRecord]) -> Dict[Tuple[str, str], TestRecord]:
    """De-duplicate by (namespace, test_id), keeping the worst status."""
    merged: Dict[Tuple[str, str], TestRecord] = {}
    for record in records:
        key = (record.namespace, record.test_id)
        if key not in merged or SEVERITY[record.status] > SEVERITY[merged[key].status]:
            merged[key] = record
    return merged


def count(records: Iterable[TestRecord]) -> Dict[str, int]:
    totals = {status: 0 for status in STATUSES}
    for record in records:
        totals[record.status] += 1
    totals["TOTAL"] = sum(totals[status] for status in STATUSES)
    return totals


# ---------------------------------------------------------------------------
# Result readers (one per runner report format)
# ---------------------------------------------------------------------------

def read_check(ctx: StepContext) -> List[TestRecord]:
    """Check steps (build, init previews): one outcome from the exit code."""
    status = "PASS" if ctx.exit_code == 0 else "FAIL"
    message = "" if ctx.exit_code == 0 else f"exit code {ctx.exit_code}"
    return [ctx.record(ctx.step.name, status, message)]


def reader_srcsep_run_tests(report_dir: Path) -> Reader:
    """srcSEP/test/run_tests.py: report_dir/srcsep-tests.json.

    results[] = {id, status, message, artifacts}.  All tests share one
    report_dir/test-run.log in which each test starts with a timestamped
    ``] RUN ... --test ID`` (native registry) or ``--case ID`` (validation
    case) line; a failed test's sections are copied to its own log.  Its
    report_dir/individual/<ID>/<ID>.json or the linked portfolio's
    srcsep-tests.json is listed as evidence."""
    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(report_dir / "srcsep-tests.json")
        shared = report_dir / "test-run.log"
        lines: List[str] = []
        if shared.is_file():
            lines = shared.read_text(encoding="utf-8", errors="replace").splitlines(True)
        records = []
        for item in payload.get("results", []):
            test_id = str(item.get("id", "?"))
            status = normalize_status(item.get("status"))
            case_directory = report_dir / "individual" / test_id
            # Registered portfolio cases such as Extended IV06 use the
            # validation runner's aggregate filename. Link its labeled result
            # and metrics alongside the nightly record in the same way as
            # native per-ID reports.
            evidence = [str(path) for path in (
                case_directory / f"{test_id}.json",
                case_directory / "srcsep-tests.json",
            ) if path.is_file()]
            log, line = str(shared), 0
            if status in ("FAIL", "ERROR"):
                log, line = extract_marked_sections(ctx, test_id, shared, lines)
            records.append(ctx.record(test_id, status, item.get("message", ""),
                                      log=log, line=line, evidence=evidence))
        return records
    return read


def extract_marked_sections(ctx: StepContext, test_id: str, shared: Path,
                            lines: List[str]) -> Tuple[str, int]:
    """Copy every ``] RUN ... --test|--case ID`` section of a shared log.

    A section runs from its RUN line to the line before the next RUN line.
    Returns the copied file (or the shared log and 0 when no marker exists)."""
    start = re.compile(r"\] RUN .*--(?:test|case) " + re.escape(test_id) + r"(?:\s|$)")
    any_run = re.compile(r"^\[[^\]]+\] RUN ")
    sections: List[Tuple[int, int]] = []
    index = 0
    while index < len(lines):
        if start.search(lines[index]):
            end = index + 1
            while end < len(lines) and not any_run.search(lines[end]):
                end += 1
            sections.append((index, end))
            index = end
        else:
            index += 1
    if not sections:
        return str(shared), 0
    body = "".join("".join(lines[a:b]) + "\n" for a, b in sections)
    path = write_test_log(ctx, test_id, body, source=str(shared),
                          first=sections[0][0] + 1, last=sections[-1][1])
    return path, 0


def reader_srcsep3d_run_tests(report_dir: Path) -> Reader:
    """srcSEP3D/test/run_tests.py: report_dir/srcsep3d-tests.json.

    results[] = {test_id, status, message, log}; ``log`` is the runner's own
    per-test log (report_dir/logs/<ID>.log).  Reports from runner versions
    without it fall back to the step log line ``[ID] FAIL|ERROR``."""
    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(report_dir / "srcsep3d-tests.json")
        records = []
        for item in payload.get("results", []):
            test_id = str(item.get("test_id", "?"))
            log, line = str(item.get("log") or ""), 0
            if not log:
                log = str(ctx.step_log)
                line = find_line(ctx.step_log, r"^\[" + re.escape(test_id) + r"\] (FAIL|ERROR)")
            evidence = [str(path) for path in (report_dir / f"{test_id}.json",)
                        if path.is_file()]
            records.append(ctx.record(test_id, item.get("status"),
                                      item.get("message", ""), log=log,
                                      line=line, evidence=evidence))
        return records
    return read


def reader_pd_mover(report: Path, script: str,
                    namespaces: Optional[Dict[str, str]] = None) -> Reader:
    """run_parallel_diffusion_mover_tests.py --json REPORT.

    suites[].results[] = {test_id, status (incl. MISSING), suite, detail,
    log, line}; ``log`` is the saved suite output and ``line`` the result
    line.  The runner label names the suite; ``namespaces`` maps suites that
    re-run tests counted elsewhere (e.g. stage-1) onto a shared namespace."""
    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(report)
        records = []
        for suite in payload.get("suites", []):
            for item in suite.get("results", []):
                suite_name = str(item.get("suite") or suite.get("name") or "")
                record = ctx.record(
                    str(item.get("test_id", "?")), item.get("status"),
                    item.get("detail", ""), log=str(item.get("log") or ""),
                    line=int(item.get("line") or 0),
                    runner=f"{script} [{suite_name}]")
                record.namespace = (namespaces or {}).get(
                    suite_name, f"{ctx.step.name}/{suite_name}")
                records.append(record)
        return records
    return read


def reader_native_json(report: Path) -> Reader:
    """Native ``amps --test ... --test-json REPORT``: results[] = {id, status,
    message, artifacts}.  All selected tests share one MPI process, so their
    output is the step log; the test's own ``[ID]`` line is located there and
    its artifacts are listed as evidence."""
    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(report)
        records = []
        for item in payload.get("results", []):
            test_id = str(item.get("id", "?"))
            line = find_line(ctx.step_log, r"\[" + re.escape(test_id) + r"\]")
            evidence = [str(path) for path in item.get("artifacts", []) or []]
            evidence.insert(0, str(report))
            records.append(ctx.record(test_id, item.get("status"),
                                      item.get("message", ""), line=line,
                                      evidence=evidence))
        return records
    return read


def reader_required_native_json(report: Path, required_ids: Sequence[str]) -> Reader:
    """A configured native qualification step must actually run every case.

    Preserve SKIP in the child artifact, but surface it as a step ERROR: an
    explicitly requested native layout prerequisite was not exercised.
    """
    native = reader_native_json(report)
    def read(ctx: StepContext) -> List[TestRecord]:
        records = native(ctx)
        found = {record.test_id for record in records}
        for record in records:
            if record.test_id in required_ids and record.status == "SKIP":
                record.status = "ERROR"
                record.message = "configured native prerequisite was not exercised: " + record.message
        for identifier in required_ids:
            if identifier not in found:
                records.append(ctx.record(identifier, "ERROR", "required native case did not report",
                                          evidence=[str(report)]))
        return records
    return read


def reader_native_cli_campaign(report: Path,
                               schema: str = "srcsep-native-cli-campaign-v1",
                               required_ids: Sequence[str] = ()) -> Reader:
    """Infrastructure jobs have stable NCLI IDs and their own process logs.

    A deliberately failing child is PASS only when its expected exit and all
    postchecks passed. Preserve failures recorded before runner exceptions.
    """
    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(report)
        if payload.get("schema") != schema:
            raise ResultsUnavailable("unsupported native CLI campaign schema: " + str(report))
        records = []
        # Check opted-in compatibility rows even if an older runner returns
        # a well-formed summary that never ran the newly registered cases.
        result_ids = [item.get("id") for item in payload.get("results", [])]
        for required in required_ids:
            if result_ids.count(required) != 1:
                records.append(ctx.record(required, "ERROR",
                                          "required CLI result is missing or duplicated"))
        for item in payload.get("results", []):
            status = normalize_status(item.get("status"))
            failed = [check for check in item.get("postchecks", [])
                      if normalize_status(check.get("status")) in ("FAIL", "ERROR")]
            message = str(item.get("message", ""))
            if failed and status == "PASS":
                status = "ERROR"
                message = "runner reported PASS with failed postcheck: " + str(failed[0].get("message", ""))
            records.append(ctx.record(str(item.get("id", "?")), status, message,
                                      log=str(item.get("log", "")),
                                      evidence=[str(report)] + [str(path) for path in item.get("artifacts", [])]))
        return records
    return read


def reader_fresh_process_checkpoint(report: Path) -> Reader:
    """Verify both retained native roles and their actual continuation bytes.

    The version-1 runner's summary is an index into the owned evidence, not a
    second authority for a native PASS. In particular, a stale/edited summary
    cannot replace a missing child report, a nonzero MPI exit, a changed linked
    executable, or unequal uninterrupted/resumed final-state bytes. This is a
    fixed analytic diagnostic API checkpoint gate, not production-resume or
    material-grid/four-spectrum qualification.
    """
    required = ("CP05F01", "CP05F02", "CP05F03")

    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(report)
        if not isinstance(payload, dict) or payload.get("schema") != "srcsep-fresh-process-checkpoint-v1":
            raise ResultsUnavailable("unsupported fresh-process checkpoint schema: " + str(report))
        # Rehash the actual executable once for this reader. The runner also
        # checks after each role; a role status alone is insufficient evidence
        # when an archived report outlives or disagrees with its pinned binary.
        binary_problem = ""
        executable = Path(str(payload.get("executable", "")))
        expected_hash = str(payload.get("executable_sha256", ""))
        try:
            if not re.fullmatch(r"[0-9a-f]{64}", expected_hash):
                raise ValueError("missing or malformed initial executable SHA-256")
            digest = hashlib.sha256()
            with executable.open("rb") as stream:
                for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                    digest.update(chunk)
            if digest.hexdigest() != expected_hash:
                raise ValueError("linked executable changed since the paired run began")
        except (OSError, ValueError) as error:
            binary_problem = str(error)
        items = payload.get("results", [])
        if not isinstance(items, list) or any(not isinstance(item, dict) for item in items):
            raise ResultsUnavailable("malformed fresh-process checkpoint results: " + str(report))
        records = []
        for identifier in required:
            matches = [item for item in items if item.get("id") == identifier]
            problems = [binary_problem] if binary_problem else []
            evidence = [str(report), str(executable)]
            status, message, log = "ERROR", "", ""
            if len(matches) != 1:
                problems.append("required paired case must report exactly once")
            else:
                item = matches[0]
                status = normalize_status(item.get("status"))
                message = str(item.get("message", ""))
                if status != "PASS":
                    problems.append("paired case did not PASS: " + status)
                roles = item.get("roles", [])
                # Exact role multiplicity/order is part of the protocol:
                # resume must be a fresh process following one successful write.
                if not isinstance(roles, list) or any(not isinstance(role, dict) for role in roles):
                    roles = []
                if [role.get("role") for role in roles] != ["write", "resume"]:
                    problems.append("both write and resume roles are required exactly once in order")
                for role in roles:
                    name = str(role.get("role", "?"))
                    child_report = Path(str(role.get("report", "")))
                    evidence.append(str(child_report))
                    if role.get("log"):
                        evidence.append(str(role["log"]))
                        log = str(role["log"])
                    if role.get("status") != "PASS" or type(role.get("exit_code")) is not int or role.get("exit_code") != 0:
                        problems.append(name + " role must PASS with integer exit code zero")
                    try:
                        child_payload = read_json(child_report)
                        children = child_payload.get("results", []) if isinstance(child_payload, dict) else []
                        if (not isinstance(children, list) or len(children) != 1 or
                                not isinstance(children[0], dict) or children[0].get("id") != identifier or
                                children[0].get("status") != "PASS"):
                            problems.append(name + " native child report must contain exactly the requested PASS")
                    except ResultsUnavailable as error:
                        problems.append(name + " native report unavailable: " + str(error))
                expected = report.parent / identifier / "physics.expected"
                resumed = report.parent / identifier / "physics.resumed"
                evidence.extend((str(expected), str(resumed)))
                try:
                    equal = expected.read_bytes() == resumed.read_bytes()
                    if not equal:
                        problems.append("uninterrupted and resumed final bytes differ")
                except OSError as error:
                    problems.append("final continuation artifact unavailable: " + str(error))
                if item.get("final_artifact_equality") is not True:
                    problems.append("runner did not establish final artifact equality")
            if problems:
                # A child FAIL remains FAIL. SKIP, missing data, and contradictory
                # PASS summaries become ERROR, never an unexercised green gate.
                status = "FAIL" if status == "FAIL" else "ERROR"
                message = "; ".join(filter(None, [message] + problems))
            records.append(ctx.record(identifier, status, message, log=log, evidence=evidence))
        for item in items:
            if item.get("id") not in required:
                records.append(ctx.record(str(item.get("id", "?")), "ERROR",
                                          "unexpected paired checkpoint case", evidence=[str(report)]))
        return records
    return read


def _verify_native_file_identity(path: Path, expected: object) -> None:
    """Check retained evidence against its initial SHA, including large AMPS.

    A summary is only an index: changing the executable or explicit input after
    a run must not leave an independently reread PASS. Streaming avoids loading
    the entire linked executable while several campaign readers are active.
    """
    if not isinstance(expected, str) or not re.fullmatch(r"[0-9a-f]{64}", expected):
        raise ValueError("missing/malformed initial SHA-256 for " + str(path))
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    if digest.hexdigest() != expected:
        raise ValueError("native executable/input identity changed: " + str(path))


def _read_one_native_pass(report: Path, identifier: str) -> dict:
    """No missing, duplicate, extra or SKIP child can qualify an explicit job."""
    payload = read_json(report)
    rows = payload.get("results", []) if isinstance(payload, dict) else []
    if (not isinstance(rows, list) or len(rows) != 1 or not isinstance(rows[0], dict) or
            rows[0].get("id") != identifier or rows[0].get("status") != "PASS"):
        raise ValueError("native report must contain exactly the requested PASS: " + str(report))
    return rows[0]


def reader_native_coefficient_radius(report: Path, identifier: str = "RADIUSN01") -> Reader:
    """Verify the immutable-input radius diagnostic, never PREPARED as PASS.

    This uses the tagged real schema6 startup pipeline and one read-only
    coefficient accessor. It is separate from a host/source campaign and does
    not supply an imported radial origin or qualify transport convergence.
    """
    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(report)
        if not isinstance(payload, dict) or payload.get("schema") != "srcsep-native-coefficient-radius-v1":
            raise ResultsUnavailable("unsupported native coefficient-radius schema: " + str(report))
        status, message = normalize_status(payload.get("status")), str(payload.get("message", ""))
        evidence = [str(report)]
        try:
            if payload.get("id") != identifier or status != "PASS":
                raise ValueError("required radius job did not PASS")
            if type(payload.get("exit_code")) is not int or payload["exit_code"] != 0 or ctx.exit_code != 0:
                raise ValueError("native radius job and runner must exit zero")
            for key in ("executable", "template", "owned_input"):
                path = Path(str(payload.get(key, "")));evidence.append(str(path))
                _verify_native_file_identity(path, payload.get(key + "_sha256"))
            child = Path(str(payload.get("report", "")));evidence.append(str(child))
            row = _read_one_native_pass(child, identifier)
            metrics = {item.get("name"): item.get("value") for item in row.get("metrics", [])}
            if type(metrics.get("assertion_failures")) not in (int, float) or metrics["assertion_failures"] != 0:
                raise ValueError("native radius assertions were not established")
        except (OSError, ValueError, TypeError, AttributeError, ResultsUnavailable) as error:
            status = "FAIL" if status == "FAIL" else "ERROR"
            message = "; ".join(filter(None, [message, str(error)]))
        return [ctx.record(identifier, status, message, log=str(payload.get("log", "")), evidence=evidence)]
    return read


def reader_native_host_step(report: Path) -> Reader:
    """Recheck every fresh host job, guard and actual retained per-rank trace.

    The source-owned runner owns the trace checker. Reuse that exact software
    timing contract rather than inventing a second shock law or accepting an
    aggregate PASS as proof of a real PIC step. PIC private state remains inside
    one child process per mover, and these diagnostics never enable production.
    """
    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(report)
        if not isinstance(payload, dict) or payload.get("schema") != "srcsep-native-host-step-campaign-v1":
            raise ResultsUnavailable("unsupported native host-step schema: " + str(report))
        source = AMPS_ROOT / "srcSEP" / "test"
        specification = importlib.util.spec_from_file_location("srcsep_host_trace_checker", source / "run_native_host_step_tests.py")
        if specification is None or specification.loader is None:
            raise ResultsUnavailable("native host trace checker unavailable")
        checker = importlib.util.module_from_spec(specification)
        sys.path.insert(0, str(source))
        try:
            specification.loader.exec_module(checker)
        finally:
            sys.path.pop(0)
        common, values, ranks = [], {}, 0
        try:
            if ctx.exit_code != 0:
                raise ValueError("native host campaign runner did not exit zero")
            for key in ("executable", "fixture", "protocol_input"):
                _verify_native_file_identity(Path(str(payload.get(key, ""))), payload.get(key + "_sha256"))
            values = checker.load_fixture(Path(payload["fixture"]))
            if Path(payload["protocol_input"]).read_text(encoding="utf-8") != checker.fixture_protocol(values):
                raise ValueError("actual native protocol does not serialize the pinned explicit host fixture")
            ranks = payload.get("mpi_ranks")
            if type(ranks) is not int or ranks < 1:
                raise ValueError("invalid host MPI layout")
            guards = payload.get("preflight_checks", [])
            if not isinstance(guards, list) or [guard.get("name") for guard in guards] != ["single-case", "repeat-one"]:
                raise ValueError("both ordered fresh-process guard negatives are required")
            for guard, expected, diagnostic in zip(guards, (1, 2),
                    ("end-to-end test input requires exactly one explicit --test ID", "fresh process")):
                text = Path(str(guard.get("log", ""))).read_text(encoding="utf-8")
                if (guard.get("status") != "PASS" or type(guard.get("exit_code")) is not int or
                        guard["exit_code"] != expected or diagnostic not in text or "The mesh is generated" in text):
                    raise ValueError("host exclusivity negative did not prove its declared pre-mesh rejection")
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
            common.append(str(error))
        items = payload.get("results", [])
        if not isinstance(items, list) or any(not isinstance(item, dict) for item in items):
            raise ResultsUnavailable("malformed host-step results")
        records = []
        for identifier, mover in checker.CASES.items():
            matches = [item for item in items if item.get("id") == identifier]
            status, message, log, evidence = "ERROR", "", "", [str(report)]
            problems = list(common)
            if len(matches) != 1:
                problems.append("required host case must report exactly once")
            else:
                item = matches[0];status = normalize_status(item.get("status"))
                message = str(item.get("message", ""));log = str(item.get("log", ""))
                try:
                    if status != "PASS" or type(item.get("exit_code")) is not int or item["exit_code"] != 0:
                        raise ValueError("actual host child must PASS and exit zero")
                    child = Path(str(item.get("report", "")));evidence.append(str(child))
                    row = _read_one_native_pass(child, identifier)
                    metrics = {metric.get("name"): metric.get("value") for metric in row.get("metrics", [])}
                    if (type(metrics.get("assertion_failures")) not in (int, float) or metrics["assertion_failures"] != 0 or
                            metrics.get("completed_host_steps") != values["steps"] or
                            type(metrics.get("global_first_birth_moves")) not in (int, float) or metrics["global_first_birth_moves"] <= 0):
                        raise ValueError("native host metrics do not establish actual completed steps/first births")
                    checks = item.get("postchecks", [])
                    if not checks or any(check.get("status") != "PASS" for check in checks):
                        raise ValueError("native host postchecks missing or failed")
                    trace_checks = checker.inspect_traces(child.parent / "artifacts", identifier, mover, ranks, values["steps"])
                    evidence.extend(str(check["artifact"]) for check in trace_checks if "artifact" in check)
                except (OSError, ValueError, KeyError, TypeError, AttributeError, ResultsUnavailable) as error:
                    problems.append(str(error))
            if problems:
                status = "FAIL" if status == "FAIL" else "ERROR"
                message = "; ".join(filter(None, [message] + problems))
            records.append(ctx.record(identifier, status, message, log=log, evidence=evidence))
        for item in items:
            if item.get("id") not in checker.CASES:
                records.append(ctx.record(str(item.get("id", "?")), "ERROR", "unexpected host case", evidence=[str(report)]))
        return records
    return read


def reader_coupled(output_dir: Path) -> Reader:
    """run_coupled_sep_corona.py --output-dir DIR: DIR/summary.json.

    results[] = {id, scope, status, message, output}; the runner already
    writes run_directory/failures/<scope>/<id>.log for each failed case, which
    is used directly; otherwise the captured output is copied."""
    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(output_dir / "summary.json")
        run_dir = Path(str(payload.get("run_directory") or output_dir))
        records = []
        for item in payload.get("results", []):
            scope, raw_id = str(item.get("scope", "")), str(item.get("id", "?"))
            test_id = f"{scope}/{raw_id}" if scope else raw_id
            status = normalize_status(item.get("status"))
            log = ""
            if status in ("FAIL", "ERROR"):
                diagnostic = run_dir / "failures" / scope / f"{raw_id}.log"
                if diagnostic.is_file():
                    log = str(diagnostic)
                elif item.get("output"):
                    log = write_test_log(ctx, test_id, str(item["output"]),
                                         source=f"{output_dir / 'summary.json'} (captured output)")
            records.append(ctx.record(test_id, status, item.get("message", ""),
                                      log=log, evidence=item.get("artifacts") or []))
        return records
    return read


def reader_reduced_front(output_dir: Path) -> Reader:
    """run_reduced_shock_front.py --output-dir DIR: DIR/summary.json.
    results[] = {scope, test_id, status, message, log, report}; ``log`` is the
    runner's phase log for that test and ``report`` its report, if any."""
    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(output_dir / "summary.json")
        records = []
        for item in payload.get("results", []):
            scope, raw_id = str(item.get("scope", "")), str(item.get("test_id", "?"))
            records.append(ctx.record(
                f"{scope}/{raw_id}" if scope else raw_id, item.get("status"),
                item.get("message", ""), log=str(item.get("log") or ""),
                evidence=[item["report"]] if item.get("report") else []))
        return records
    return read


def reader_standalone_integration(output_dir: Path, native: bool = False) -> Reader:
    """Require the complete stable stage catalog, even after a child crash.

    A partial JSON file or a runner that printed only successful cases cannot
    turn a crashed numerical test into a passing orchestration step.
    """
    expected = (["SINT08", "SINT09", "SINT13N", "SINT14N", "SINT15N", "SINT16N",
                 "SINT25N", "SINT26N", "SINT27N", "SINT28N", "SINT29N", "SINT30N", "SINT31N", "SINT32N", "MCP08"] if native else
                ["SINT01", "SINT02", "SINT03", "SINT04", "SINT05", "SINT06", "SINT07", "SINT07R",
                 "SINT10", "SINT11", "SINT12", "SINT13", "SINT14", "SINT15", "SINT16",
                 "SINT17", "SINT18", "SINT19", "SINT20", "SINT21", "SINT22", "SINT23", "SINT24", "SINT26", "SINT27", "SINT28", "SINT29", "SINT30", "SINT31", "SINT32"])
    def read(ctx: StepContext) -> List[TestRecord]:
        payload=read_json(output_dir / "summary.json")
        schema="srcsep-native-standalone-integration-v1" if native else "srcsep-standalone-integration-v1"
        rows=payload.get("results", [])
        if payload.get("schema")!=schema or [row.get("test_id") for row in rows]!=expected:
            raise ResultsUnavailable("standalone integration report is incomplete or has foreign case identities")
        if any(row.get("status") not in {"PASS", "FAIL", "ERROR", "SKIP"} for row in rows):
            raise ResultsUnavailable("standalone integration report has unknown result status")
        return reader_reduced_front(output_dir)(ctx)
    return read


def reader_material_background(output_dir: Path) -> Reader:
    """Import the complete contract catalog; an unrelated PASS hides no error.

    These software/canonical-adapter checks qualify availability and rejection,
    independently of the full native propagation and sampling gates.
    """
    def read(ctx: StepContext) -> List[TestRecord]:
        payload=read_json(output_dir/'summary.json')
        rows=payload.get('results',[])
        expected=[f'MBC{i:02d}' for i in range(1,21)]
        if payload.get('schema')!='srcsep-material-background-v1' or [r.get('test_id') for r in rows]!=expected:
            raise ResultsUnavailable('material background report has missing/foreign/duplicate cases')
        if any(r.get('status') not in {'PASS','FAIL','ERROR','SKIP'} for r in rows):
            raise ResultsUnavailable('material background report has unknown status')
        return [ctx.record(r['test_id'],r['status'],r.get('message',''),
                log=r.get('log',''),evidence=[str(output_dir/'summary.json')]) for r in rows]
    return read


def reader_backend_admission(output_dir: Path, native: bool = False) -> Reader:
    """Keep rejection evidence distinct from successful backend propagation."""
    def read(ctx: StepContext) -> List[TestRecord]:
        payload=read_json(output_dir/'summary.json')
        expected=[f'SBACK{i:02d}' for i in (range(6,9) if native else range(1,6))]
        rows=payload.get('results',[])
        if payload.get('schema')!='srcsep-backend-admission-v1' or payload.get('native') is not native or [r.get('test_id') for r in rows]!=expected:
            raise ResultsUnavailable('backend admission report has missing/foreign/duplicate cases')
        if any(r.get('status') not in {'PASS','FAIL','SKIP','ERROR'} for r in rows):
            raise ResultsUnavailable('backend admission report has unknown status')
        return [ctx.record(r['test_id'],r['status'],r.get('message',''),log=r.get('log',''),
                           evidence=[str(output_dir/'summary.json')]) for r in rows]
    return read


def reader_standalone_application(output_dir: Path) -> Reader:
    """A complete output window is required for every actual production mover.

    Preparation receipts and short/native fixtures have different schemas and
    cannot satisfy this gate. Preserve each original numerical FAIL or runtime
    ERROR; an unrelated successful mover cannot hide the missing case.
    """
    def read(ctx: StepContext) -> List[TestRecord]:
        payload=read_json(output_dir/'verified-results.json')
        rows=payload.get('results',[])
        if payload.get('schema')!='srcsep-stage6-application-v1' or [r.get('test_id') for r in rows]!=['SAPP01','SAPP02','SAPP03']:
            raise ResultsUnavailable('full application report is incomplete or has foreign case identities')
        if [r.get('mode') for r in rows]!=['parker','fte-dmumu','fte-mfp']:
            raise ResultsUnavailable('full application mover catalog differs from the maintained gate')
        for row in rows:
            if row.get('status') not in {'PASS','FAIL','SKIP','ERROR'}:
                raise ResultsUnavailable('full application report has unknown status')
            if row['status']=='PASS' and (row.get('physical_steps')!=400 or row.get('physical_dt_s')!=300.0 or row.get('acceptance_relative_budget_bound')!=1e-10):
                raise ResultsUnavailable('full application PASS lacks the unchanged physical window/budget gate')
        return [ctx.record(r['test_id'],r['status'],r.get('message','complete 400-step application window'),
            log=r.get('log',''),evidence=[str(output_dir/'verified-results.json')]) for r in rows]
    return read


def material_checkpoint_rows(output_dir: Path) -> List[dict]:
    """Require every material mover, MPI count and separate-process role.

    A successful subset cannot establish continuation or repartition. Identity
    includes the role and receiving rank count; the two repartitions also
    require their explicit donor counts. MCP08 is the separate native merger
    gate, not an alias for a successful checkpoint. This reader imports actual
    collector results and never infers PASS from an empty/malformed report.
    """
    payload=read_json(output_dir / "summary.json")
    expected=set()
    for index in range(1,4):
        for ranks in (1,2,4,8):
            for role in ("continuous","write","resume"):
                expected.add((f"MCP{index:02d}",ranks,role,0))
            expected.add((f"MCP{index+8:02d}",ranks,"topology",0))
        for writer,reader in ((1,8),(8,1)):
            expected.add((f"MCP{index+3:02d}",reader,"repartition",writer))
    for ranks in (1,8):
        expected.add(("MCP07",ranks,"reject",0))
        expected.add(("MCP12",ranks,"late-reject",0))
    rows=payload.get("results",[])
    keys=[(r.get("id"),r.get("ranks"),r.get("role"),r.get("writer_ranks",0)) for r in rows]
    if payload.get("schema")!="srcsep-material-checkpoint-v1" or len(keys)!=len(expected) or set(keys)!=expected:
        raise ResultsUnavailable("material checkpoint report is incomplete or has foreign/duplicate roles")
    if any(r.get("status") not in {"PASS","FAIL","SKIP","ERROR"} for r in rows):
        raise ResultsUnavailable("material checkpoint report has unknown result status")
    return rows


def reader_material_checkpoint(output_dir: Path) -> Reader:
    """Retain per-role failure logs and the independent balance metrics."""
    def read(ctx: StepContext) -> List[TestRecord]:
        return [ctx.record(f"{row['id']}/ranks{row['ranks']}/{row['role']}",row['status'],
            row.get('message','') or json.dumps(row.get('metrics',{}),sort_keys=True),
            log=str(Path(row['cwd'])/'native.rank0.log'),evidence=[str(output_dir/'summary.json')])
            for row in material_checkpoint_rows(output_dir)]
    return read


def stage7_checkpoint_rows(output_dir: Path) -> List[dict]:
    """Require the full combined native/operator/thread restart campaign.

    Writer-only or worker-only reports cannot qualify continuation. The exact
    independent catalog retains every mover, both worker counts and the site's
    eight-rank combined case. A prepared/subset report remains unavailable.
    """
    payload=read_json(output_dir/'summary.json')
    native=('CP05C01','CP05C02','CP05C03','CP05C04','CP05C05')
    operators=('CP05O01','CP05O02','CP05O03','CP05O04','CP05O05')
    fresh=('CP05F01','CP05F02','CP05F03','CP05OF01','CP05OF02','CP05OF03')
    keys={(i,'routine',0,2) for i in native+operators}
    keys.update((i,r,0,2) for i in fresh for r in ('write','resume'))
    keys.add(('MCP13','missing-fixture',0,2))
    for i in ('TCR01','TCR02','TCR03'):
        for count in (2,4):
            for ranks in ((1,8) if i=='TCR02' and count==4 else (1,)):
                keys.update((i,r,count,ranks) for r in ('continuous','write','resume'))
    rows=payload.get('results',[])
    actual=[(r.get('id'),r.get('role'),r.get('threads'),r.get('ranks')) for r in rows]
    if payload.get('schema')!='srcsep-stage7-checkpoint-v1' or payload.get('fixtures_only') is not False or len(actual)!=len(keys) or set(actual)!=keys:
        raise ResultsUnavailable('stage7 checkpoint report omits required native/operator/thread roles or contains duplicates')
    if any(r.get('status') not in {'PASS','FAIL','SKIP','ERROR'} for r in rows):
        raise ResultsUnavailable('stage7 checkpoint report has unknown result status')
    return rows


def reader_stage7_checkpoint(output_dir: Path) -> Reader:
    """Expose each executed role and preserve its real failure evidence."""
    def read(ctx: StepContext) -> List[TestRecord]:
        return [ctx.record(f"{r['id']}/{Path(r['cwd']).name}",r['status'],
            r.get('message','') or json.dumps(r.get('metrics',{}),sort_keys=True),
            log=str(Path(r['cwd'])/('application.rank0.log' if r['threads'] else 'native.rank0.log')),
            evidence=[str(output_dir/'summary.json'),str(Path(r['cwd'])/'process-result.json')])
            for r in stage7_checkpoint_rows(output_dir)]
    return read


def reader_positive_shock(output_dir: Path) -> Reader:
    """validate_positive_shock_example.py --output-root DIR: DIR/summary.json.
    checks[] = {run, name, status, detail, log}; ``log`` is that run's
    execution.log.  Each check is one test, named run/check."""
    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(output_dir / "summary.json")
        return [ctx.record(f"{item.get('run', '')}/{item.get('name', '?')}",
                           item.get("status"), item.get("detail", ""),
                           log=str(item.get("log") or ""))
                for item in payload.get("checks", [])]
    return read


def reader_coronal_cme(results_json: Path) -> Reader:
    """src/models/sep_coronal_cme ``make test``: build/test-results/results.json.

    tests[] = {id, status, message, output}.  The report lives at a fixed
    path, so a report older than this step is stale (e.g. the build failed
    before the tests ran) and is treated as unavailable.  A failed test's
    captured output is copied to its own log."""
    def read(ctx: StepContext) -> List[TestRecord]:
        if results_json.is_file() and results_json.stat().st_mtime < ctx.started - 1:
            raise ResultsUnavailable(f"report is older than this step: {results_json}")
        payload = read_json(results_json)
        records = []
        for item in payload.get("tests", []):
            test_id = str(item.get("id", "?"))
            status = normalize_status(item.get("status"))
            log = ""
            if status in ("FAIL", "ERROR") and item.get("output"):
                log = write_test_log(ctx, test_id, str(item["output"]),
                                     source=f"{results_json} (captured output)")
            records.append(ctx.record(test_id, status, item.get("message", ""),
                                      log=log, evidence=[str(results_json)]))
        return records
    return read


_UNITTEST_NAME = re.compile(r"^(test\w*) \(([^)]+)\)")
_UNITTEST_VERDICT = re.compile(
    r"\.\.\. (ok|FAIL|ERROR|skipped|expected failure|unexpected success)\b")
_UNITTEST_BLOCK = re.compile(r"^(FAIL|ERROR): (test\w*) \(([^)]+)\)")


def _unittest_identity(method: str, qualified: str) -> str:
    """Keep case IDs stable across Python's two verbose unittest formats.

    Older Python prints module.Class; newer Python includes the method in
    module.Class.method. Remove only that exact terminal method, rather than
    interpreting it as the class and losing the original case identity. The
    same mapping must attach failure blocks to their previously parsed case.
    """
    if qualified.endswith("." + method):
        qualified = qualified[:-(len(method) + 1)]
    return f"{qualified.split('.')[-1]}.{method}" if "." in qualified else method


def read_unittest(ctx: StepContext) -> List[TestRecord]:
    """Python unittest with verbosity 2 (step log text).

    Each test prints ``test_x (module.Class)`` and, possibly after a
    docstring line, ``... ok|FAIL|ERROR|skipped``.  Failure details follow in
    blocks that start with ``FAIL: test_x (...)`` after a ``=====`` line;
    each block is copied to that test's log."""
    lines = ctx.step_log.read_text(encoding="utf-8", errors="replace").splitlines()
    records: Dict[str, TestRecord] = {}
    pending: Optional[Tuple[str, int]] = None
    for number, line in enumerate(lines, start=1):
        name = _UNITTEST_NAME.match(line)
        if name:
            pending = (_unittest_identity(name.group(1), name.group(2)), number)
        verdict = _UNITTEST_VERDICT.search(line)
        if verdict and pending:
            word = verdict.group(1)
            status = {"ok": "PASS", "expected failure": "PASS", "FAIL": "FAIL",
                      "ERROR": "ERROR", "skipped": "SKIP",
                      "unexpected success": "FAIL"}[word]
            records[pending[0]] = ctx.record(pending[0], status, line.strip(),
                                             line=pending[1])
            pending = None
    # Copy each failure block and attach it to its test.
    for number, line in enumerate(lines):
        block = _UNITTEST_BLOCK.match(line)
        if not block:
            continue
        end = number + 1
        while end < len(lines) and not lines[end].startswith(("=" * 20, "-" * 20)):
            end += 1
        key = _unittest_identity(block.group(2), block.group(3))
        path = write_test_log(ctx, key, "\n".join(lines[number:end]) + "\n",
                              source=str(ctx.step_log), first=number + 1, last=end)
        record = records.get(key) or ctx.record(key, block.group(1))
        record.log, record.line = path, 0
        records[key] = record
    if not records:
        raise ResultsUnavailable("no unittest result lines in the step log")
    return list(records.values())


def reader_required_unittest(required_ids: Sequence[str]) -> Reader:
    """Require the declared bounded study checks without launching its scan.

    Reuse verbose-unittest parsing so class/test IDs and real failure blocks
    retain their source logs. Explicitly requested numerical prerequisites may
    not turn a skipped or missing check into a green study gate.
    """
    def read(ctx: StepContext) -> List[TestRecord]:
        records = read_unittest(ctx)
        found = {record.test_id for record in records}
        for record in records:
            if record.test_id in required_ids and record.status == "SKIP":
                record.status = "ERROR"
                record.message = "required bounded study check was skipped: " + record.message
        for identifier in required_ids:
            if identifier not in found:
                records.append(ctx.record(identifier, "ERROR", "required bounded study check did not report"))
        return records
    return read


_BRACKET = re.compile(r"^\[([A-Za-z0-9_.:/-]+)\] (PASS|FAIL|SKIP|ERROR)\b(.*)$")
_NAMED = re.compile(r"^([A-Za-z0-9_.-]+) (PASS|FAIL|SKIP|ERROR): (.*)$")


def read_bracket_text(ctx: StepContext) -> List[TestRecord]:
    """Text suites (sep_corona_swcme ``make test``): ``[ID] STATUS ...`` lines
    and ``NAME STATUS: ...`` verdict lines (``BG3D-4 FAIL: ...``).  These
    binaries share the step log; each record points to its own line there."""
    records: Dict[str, TestRecord] = {}
    with ctx.step_log.open(encoding="utf-8", errors="replace") as stream:
        for number, line in enumerate(stream, start=1):
            line = line.rstrip("\n")
            match = _BRACKET.match(line) or _NAMED.match(line)
            if not match:
                continue
            record = ctx.record(match.group(1), match.group(2),
                                match.group(3).strip(), line=number)
            previous = records.get(record.test_id)
            if previous is None or SEVERITY[record.status] > SEVERITY[previous.status]:
                records[record.test_id] = record
    if not records:
        raise ResultsUnavailable("no [ID] STATUS result lines in the step log")
    return list(records.values())


def reader_required_bracket_text(required_ids: Sequence[str]) -> Reader:
    """Retain each source callback verdict and reject incomplete execution.

    Sanitizer/compiler failures already propagate through the outer process.
    This additional coverage guard prevents a truncated successful child log
    or SKIP from satisfying a newly declared complete source-family step.
    """
    def read(ctx: StepContext) -> List[TestRecord]:
        records = read_bracket_text(ctx)
        found = {record.test_id for record in records}
        for record in records:
            if record.test_id in required_ids and record.status == "SKIP":
                record.status = "ERROR"
                record.message = "required source callback was not exercised: " + record.message
        for identifier in required_ids:
            if identifier not in found:
                records.append(ctx.record(identifier, "ERROR", "required source callback did not report"))
        return records
    return read


def reader_finite_wave_reports(layout: Dict[str, Sequence[str]], *,
                               extended_fail_fast: bool = False) -> Reader:
    """Read each declared FWE report and retain the strict/sanitizer verdicts.

    The shell runner prints its fresh evidence directory once. Follow that
    run's files directly so a skipped or missing case in one build cannot be
    covered by PASS in the other build or by an older result on disk.
    """
    def read(ctx: StepContext) -> List[TestRecord]:
        prefix = "Finite-wave-energy reports: "
        lines = ctx.step_log.read_text().splitlines()
        directories = [Path(line[len(prefix):]) for line in lines
                       if line.startswith(prefix)]
        if len(directories) != 1:
            raise ResultsUnavailable("expected one fresh finite-wave-energy report directory")
        root = directories[0]
        records = []
        for build, identifiers in layout.items():
            path = root / build / "results.json"
            # A verified strict FAIL or ERROR aborts Extended before the
            # sanitizer can consume the same keyed ensemble. Preserve that
            # verdict while distinguishing the deliberate unlaunched layout
            # from a missing report after an otherwise successful run.
            if (extended_fail_fast and build == "extended-sanitized" and ctx.exit_code
                    and not path.exists() and any(record.status in ("FAIL", "ERROR") for record in records)
                    and "Extended FWE22 stopped before sanitized build" in lines):
                records.extend(ctx.record(identity, "SKIP", f"{build}: strict prerequisite failed")
                               for identity in identifiers)
                continue
            try:
                rows = read_json(path)["results"]
                by_id = {row["id"]: row for row in rows}
                if len(rows) != len(by_id) or not by_id.keys() <= set(identifiers):
                    raise ResultsUnavailable(f"duplicate or unexpected ID in {path}")
            except (ResultsUnavailable, KeyError, TypeError) as error:
                for identity in identifiers:
                    records.append(ctx.record(identity, "ERROR", f"{build}: {error}"))
                continue
            for identity in identifiers:
                row = by_id.get(identity, {})
                status = normalize_status(row.get("status"))
                message = row.get("message", "required source callback did not report")
                artifacts = row.get("artifacts", [])
                if not isinstance(artifacts, list):
                    status, message, artifacts = "ERROR", "invalid artifact list in report", []
                if status == "SKIP":
                    status = "ERROR"
                    message = "required source callback was not exercised: " + str(message)
                records.append(ctx.record(identity, status, f"{build}: {message}",
                                          evidence=[str(path), *artifacts]))
        return records
    return read


_MAKE_IGNORED = re.compile(r"^make(?:\[\d+\])?: \[.*\] Error (\d+) \(ignored\)")


def reader_make_recipe(binary_pattern: str) -> Reader:
    """``make -i ... test`` whose recipe runs several test binaries in turn.

    A make recipe stops at its first failing command and ``-k`` does not
    change that, so the step runs make with ``-i`` (ignore recipe errors):
    every binary then runs.  make echoes each recipe command before running
    it; lines matching ``binary_pattern`` (e.g. ``build/test_bg3d1``) split
    the step log into per-binary segments.  Within a segment the
    ``[ID] STATUS`` / ``NAME STATUS:`` lines become records (see
    read_bracket_text).  Because -i hides failures from the exit status, a
    segment that ends in make's ``Error N (ignored)`` without any FAIL/ERROR
    record becomes one ERROR record named after the binary; a segment with
    no result lines and no error counts as one PASS for that binary.  Every
    binary is therefore counted at least once and no failure is lost."""
    echo = re.compile(binary_pattern)

    def read(ctx: StepContext) -> List[TestRecord]:
        records: Dict[str, TestRecord] = {}
        segments: List[Tuple[str, int, List[TestRecord], int]] = []
        current: Optional[List] = None  # [binary, line, records, error_code]
        with ctx.step_log.open(encoding="utf-8", errors="replace") as stream:
            for number, raw in enumerate(stream, start=1):
                line = raw.rstrip("\n")
                started = echo.match(line)
                if started:
                    if current:
                        segments.append(tuple(current))
                    current = [started.group(1) if started.groups() else line,
                               number, [], 0]
                    continue
                ignored = _MAKE_IGNORED.match(line)
                if ignored and current:
                    current[3] = int(ignored.group(1))
                    continue
                match = _BRACKET.match(line) or _NAMED.match(line)
                if match:
                    record = ctx.record(match.group(1), match.group(2),
                                        match.group(3).strip(), line=number)
                    if current:
                        current[2].append(record)
                    else:
                        # Result lines before the first binary (e.g. an
                        # architecture check run as a prerequisite).
                        segments.append(("", number, [record], 0))
        if current:
            segments.append(tuple(current))
        for binary, line, found, error in segments:
            if binary and not found:
                found = [ctx.record(binary, "ERROR" if error else "PASS",
                                    f"exited with status {error}" if error
                                    else "exited 0 without per-test result lines",
                                    line=line)]
            elif binary and error and not any(r.status in ("FAIL", "ERROR") for r in found):
                found = found + [ctx.record(binary, "ERROR",
                                            f"exited with status {error}", line=line)]
            for record in found:
                previous = records.get(record.test_id)
                if previous is None or SEVERITY[record.status] > SEVERITY[previous.status]:
                    records[record.test_id] = record
        if not records:
            raise ResultsUnavailable("no test binaries or result lines in the step log")
        return list(records.values())
    return read


# ---------------------------------------------------------------------------
# Track A/B stage campaigns of SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md
# ---------------------------------------------------------------------------

# Source suites of the legacy stages print one verdict per check as
# ``PASS text`` (``FAIL``/``SKIP``/``ERROR`` likewise) with the numbers of
# that check in the text, e.g. ``PASS B8 512 particles at fixed density ...``.
_VERDICT = re.compile(r"^(PASS|FAIL|SKIP|ERROR)\b:?\s*(.*)$")

# (test ID, regex matched at the start of the verdict text, minimum number
# of verdict lines).  A minimum of 2 is used where the same callbacks run in
# a strict and an ASan/UBSan build, so a sanitizer build that stops before
# its verdicts cannot hide behind the strict PASS.
Requirement = Tuple[str, str, int]


def reader_required_verdict_lines(required: Sequence[Requirement], *, exact: bool = False) -> Reader:
    """``STATUS text`` verdict lines of a source suite with a fixed catalog.

    Each requirement keeps the worst status of the verdict lines it matches.
    Too few matching lines is an ERROR (an incomplete or truncated suite);
    a FAIL/ERROR/SKIP line that matches no requirement is kept as its own
    record, so a failure the catalog does not yet name is never dropped.
    Every record points to its line in the step log."""
    patterns = [(test_id, re.compile(pattern), minimum)
                for test_id, pattern, minimum in required]

    def read(ctx: StepContext) -> List[TestRecord]:
        matched: Dict[str, List[TestRecord]] = {test_id: [] for test_id, _, _ in patterns}
        unlisted: List[TestRecord] = []
        with ctx.step_log.open(encoding="utf-8", errors="replace") as stream:
            for number, raw in enumerate(stream, start=1):
                verdict = _VERDICT.match(raw.rstrip("\n"))
                if not verdict:
                    continue
                status, text = verdict.group(1), verdict.group(2).strip()
                owners = [test_id for test_id, pattern, _ in patterns if pattern.match(text)]
                if not owners:
                    if exact or status != "PASS":
                        unlisted.append(ctx.record(f"{ctx.step.name}:line-{number}",
                                                   "ERROR" if status == "PASS" else status,
                                                   text, line=number))
                    continue
                for test_id in owners:
                    matched[test_id].append(ctx.record(test_id, status, text, line=number))
        records = []
        for test_id, _, minimum in patterns:
            found = matched[test_id]
            if len(found) < minimum or (exact and len(found) != minimum):
                records.append(ctx.record(
                    test_id, "ERROR",
                    f"{len(found)} of {minimum} required verdict line(s) found"))
                continue
            records.append(max(found, key=lambda record: SEVERITY[record.status]))
        return records + unlisted
    return read


Extra = Callable[[dict], List[Tuple[str, str, str]]]


def reader_campaign_json(report: Path, *, expected: Optional[int],
                         rows: Callable[[object], list] = lambda payload: payload["results"],
                         ident: Callable[[dict], str] = lambda row: row["check"],
                         status: Callable[[dict], str] = lambda row: row["status"],
                         message: Callable[[dict], str] = lambda row: row.get("reason", ""),
                         extra: Optional[Extra] = None) -> Reader:
    """A campaign runner's ``results.json`` (or ``summary.json``).

    The B6-B9 native runners, the compiled-mutation runners and the weekly
    native controls each write one row per launched case.  ``expected`` is
    the size of the declared matrix: a different number of rows is an ERROR
    record, so a runner that silently drops a case or a layout cannot pass.
    ``extra`` turns the report's own cross-case checks (one- versus
    two-rank comparisons, layout agreement, unchanged executables) into
    records.  A row's ``log`` (absolute, or relative to the report) is its
    test log; the report itself is listed as evidence."""
    def read(ctx: StepContext) -> List[TestRecord]:
        payload = read_json(report)
        try:
            items = rows(payload)
            if not isinstance(items, list):
                raise TypeError("rows are not a list")
            records = []
            for row in items:
                log = str(row.get("log") or "") if isinstance(row, dict) else ""
                if log and not Path(log).is_absolute():
                    log = str(report.parent / log)
                records.append(ctx.record(str(ident(row)), str(status(row)),
                                          str(message(row) or ""), log=log,
                                          evidence=[str(report)]))
            added = extra(payload) if extra else []
        except (KeyError, TypeError, AttributeError) as error:
            raise ResultsUnavailable(f"malformed campaign report {report}: {error}")
        for test_id, verdict, text in added:
            records.append(ctx.record(test_id, verdict, text, evidence=[str(report)]))
        if expected is not None and len(items) != expected:
            records.append(ctx.record(f"{ctx.step.name}:case-count", "ERROR",
                                      f"report has {len(items)} cases, the declared "
                                      f"matrix has {expected}", evidence=[str(report)]))
        return records
    return read


def compared_pairs(key: str) -> Extra:
    """``{label: {"status": ...}}`` one- versus two-rank comparisons."""
    def extra(payload: dict) -> List[Tuple[str, str, str]]:
        comparisons = payload.get(key)
        if not isinstance(comparisons, dict) or not comparisons:
            return [(f"{key}:missing", "ERROR", f"report has no {key} comparisons")]
        return [(f"{label}:{key}", str(item.get("status")),
                 "" if item.get("status") == "PASS" else
                 f"layouts differ: {sorted(item.get('differences') or item.get('different_metrics') or {})}")
                for label, item in sorted(comparisons.items())]
    return extra


def true_flags(*keys: str) -> Extra:
    """Report fields that must be exactly ``true`` (e.g. unchanged binaries)."""
    def extra(payload: dict) -> List[Tuple[str, str, str]]:
        return [(f"report:{key}", "PASS" if payload.get(key) is True else "FAIL",
                 "" if payload.get(key) is True else f"{key} is {payload.get(key)!r}")
                for key in keys]
    return extra


def combine(*extras: Extra) -> Extra:
    return lambda payload: [record for extra in extras for record in extra(payload)]


def b10_restart_evidence(payload: dict) -> List[Tuple[str, str, str]]:
    """A passing B10 case requires all processes and exact state comparisons."""
    required = {"writer_cut", "save_noninvasive", "reader_cut",
                "writer_final", "reader_final", "checkpoint_unchanged"}
    models = ("integrated", "wave-number-resolved")
    modes = ("coupled-b1-o1", "coupled-b-1-o-1", "growth-b1-o1", "damping-b-1-o1",
             "frozen-b1-o1", "off-b1-o1", "gap-b1-o1", "historical-b1-o1")
    pairs = {f"{model}-{mode}" for model in models for mode in modes if not mode.startswith("historical")}
    pairs.add("wave-number-resolved-edge-b1-o1")
    positive = {f"{model}-{mode}-n{rank}-w1" for model in models for mode in modes for rank in (1, 2)}
    positive.update(f"wave-number-resolved-edge-b1-o1-n{rank}-w1" for rank in (1, 2))
    positive.update(f"{model}-both-owners-b1-o1-n2-w1" for model in models)
    expected = set(positive)
    expected.update(f"{model}-{kind}-n{rank}" for model in models
                    for kind in ("rank-refusal", "late-refusal", "crc-refusal", "duplicate-refusal",
                                 "pitch-refusal", "depth-refusal", "missing-refusal", "submode-refusal",
                                 "save-refusal", "flux-refusal", "open-window-refusal", "pending-queue-refusal",
                                 "moving-list-refusal", "failed-batch-refusal", "orphan-refusal", "grid-refusal",
                                 "branch-refusal", "derived-refusal", "topology-refusal", "purpose-refusal",
                                 "abi-refusal", "numeric-format-refusal") for rank in (1, 2))
    expected.update(f"{model}-replica-refusal-n2" for model in models)
    checks = [row["check"] for row in payload["results"]]
    matrix = len(set(checks)) == len(checks) and set(checks) == expected
    records = [("b10:matrix", "PASS" if matrix else "ERROR",
                "requires the declared cases and rank layouts")]
    for row in payload["results"]:
        if row.get("status") != "PASS":
            continue
        if row["check"] not in positive:
            save_probe = any(f"-{kind}-refusal-" in row["check"] for kind in (
                "save", "open-window", "pending-queue", "moving-list", "failed-batch"))
            if not save_probe and row.get("retry_matches_cut") is not True:
                records.append((row["check"]+":retry", "ERROR", "missing exact valid-cut retry"))
            continue
        roles = row.get("roles", [])
        comparisons = row.get("comparisons", {})
        required_for_case = required | ({"rate_witness"} if (
            "-coupled-" in row["check"] or "-both-owners-" in row["check"]) else set())
        if "-both-owners-" in row["check"]:
            required_for_case.add("owner_witness")
        if ([role.get("role") for role in roles] != ["continuous", "write", "resume"] or
                set(comparisons) != required_for_case or not all(value is True for value in comparisons.values()) or
                any(role.get("status") != "PASS" for role in roles) or
                len(row.get("checkpoint_sha256", "")) != 64):
            records.append((row["check"]+":receipt", "ERROR",
                            "missing restart role or matched cut/final comparison"))
    layouts = payload.get("layout_comparisons", {})
    records.append(("b10:cross-layout", "PASS" if set(layouts) == pairs and
                    all(value is True for value in layouts.values()) else "FAIL",
                    "requires all 15 matched physical layout pairs"))
    return records


def b10_build_evidence(revision: str, executable: Path) -> Extra:
    """Bind the triplet report to the executable and revision for this run."""
    def extra(payload: dict) -> List[Tuple[str, str, str]]:
        try:
            if payload.get("revision") != revision:
                raise ValueError("B10 report revision differs from the requested source")
            if Path(payload.get("executable", "")).resolve() != executable.resolve():
                raise ValueError("B10 report names a different linked executable")
            actual = hashlib.sha256(executable.read_bytes()).hexdigest()
            if payload.get("executable_sha256") != actual or payload.get("executable_unchanged") is not True:
                raise ValueError("B10 report does not match the linked executable hash")
            fixture = AMPS_ROOT / "srcSEP/test/b10/restart_fixture.json"
            if payload.get("fixture_sha256") != hashlib.sha256(fixture.read_bytes()).hexdigest():
                raise ValueError("B10 report does not match the frozen restart fixture")
        except (OSError, ValueError, TypeError) as error:
            return [("b10:build-identity", "ERROR", str(error))]
        return [("b10:build-identity", "PASS", "")]
    return extra


def b8_layouts(payload: dict) -> List[Tuple[str, str, str]]:
    """run_b8_native_rates.py: ``{layout: {check: bool}}``."""
    layouts = payload.get("layouts")
    if not isinstance(layouts, dict) or not layouts:
        return [("layouts:missing", "ERROR", "report has no layout comparisons")]
    return [(f"{name}:layout", "PASS" if checks and all(checks.values()) else "FAIL",
             "" if checks and all(checks.values()) else
             f"failed {[check for check, ok in checks.items() if not ok]}")
            for name, checks in sorted(layouts.items())]


def b9_layouts(payload: dict) -> List[Tuple[str, str, str]]:
    """run_b9_native_exchange.py: ``layout_mismatches`` must be an empty list."""
    mismatches = payload.get("layout_mismatches")
    if not isinstance(mismatches, list):
        return [("layout-agreement", "ERROR", "report has no layout_mismatches list")]
    return [("layout-agreement", "FAIL" if mismatches else "PASS",
             f"metrics differ across layouts: {mismatches}" if mismatches else "")]


def declared_count(script: Path, name: str) -> int:
    """Number of entries of the literal list/tuple/dict ``name`` in a runner.

    Read with ``ast`` (nothing is executed), so adding a mutant to a runner
    updates the matrix size this orchestrator requires without a second edit."""
    tree = ast.parse(script.read_text(encoding="utf-8"), filename=str(script))
    for node in tree.body:
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and isinstance(node.targets[0], ast.Name) and node.targets[0].id == name):
            if isinstance(node.value, (ast.List, ast.Tuple)):
                return len(node.value.elts)
            if isinstance(node.value, ast.Dict):
                return len(node.value.keys)
    raise ValueError(f"{script}: no literal {name} declaration")


def source_revision() -> str:
    """Commit of the checkout, recorded by the native campaign runners."""
    try:
        head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(AMPS_ROOT),
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                              universal_newlines=True, timeout=30)
        dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"],
                               cwd=str(AMPS_ROOT), stdout=subprocess.PIPE,
                               stderr=subprocess.DEVNULL, universal_newlines=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    revision = head.stdout.strip() or "unknown"
    return revision + ("+modified" if dirty.stdout.strip() else "")


# Verdict catalogs of the legacy source suites (make -C srcSEP test-b<N>-...).
# Strict and ASan/UBSan builds print the same callback verdicts (minimum 2).
B6_SOURCE: Sequence[Requirement] = (
    ("B6:candidate-reference", r"B6 candidate reference verify", 1),
    ("B6:slab-reference", r"B6 slab candidate verify", 1),
    ("B6:closure-reference", r"B6 closure reference verify", 1),
)
B7_SOURCE: Sequence[Requirement] = (
    ("B7:reference-receipt", r"B7 independent receipt", 1),
    *((f"B7:{model}-{orientation}-transport",
       rf"{model}-{orientation} independent transport and signed-flux refinement", 1)
      for model in ("integrated", "resolved") for orientation in ("aligned", "reversed")),
    ("B7:integrated-reflection", r"integrated reflection", 1),
    ("B7:integrated-cascade", r"integrated cascade and immediate sink", 1),
    ("B7:integrated-cap-flux", r"integrated cap fixed-reservoir flux", 1),
    ("B7:resolved-reflection", r"resolved reflection", 1),
    ("B7:resolved-cascade", r"resolved cascade and terminal loss", 1),
    ("B7:resolved-cap-flux", r"resolved cap fixed-reservoir flux", 1),
)
B8_SOURCE: Sequence[Requirement] = (
    ("B8:reference-receipt", r"B8 rate reference verify", 1),
    ("B8:integrated-wave-clock", r"B8 45-digit integrated wave clock", 1),
    ("B8:bin-40-wave-clock", r"B8 45-digit bin 40 wave clock", 1),
    ("B8:signs-null-support", r"B8 signs, null, support", 2),
    ("B8:residence-clock", r"B8 residence clock", 2),
    ("B8:edge-neighbors", r"B8 support and internal-edge neighbors", 2),
    ("B8:even-harmonic-rejection", r"B8 even harmonic rejection", 2),
    ("B8:mixed-harmonic-rejection", r"B8 mixed harmonic rejection", 2),
    ("B8:frozen-histories", r"B8 frozen-distribution growth and damping histories", 2),
    ("B8:fixed-density-256", r"B8 256 particles at fixed density", 2),
    ("B8:fixed-density-512", r"B8 512 particles at fixed density", 2),
    ("B8:fixed-density-768", r"B8 768 particles at fixed density", 2),
    ("B8:mutant-omit-wave-clock", r"B8 omit-wave-clock mutation detected", 1),
    ("B8:mutant-omit-represented-count", r"B8 omit-represented-count mutation detected", 1),
    ("B8:mutant-admit-by-positivity", r"B8 admit-by-positivity mutation detected", 1),
    # run_b8_native_rates.py replaced math.ulp (absent on the Python 3.8
    # nightly) by binary64_ulp; srcSEP/test/test_b8_native_rates_ulp.py
    # requires bit-for-bit equality, so no ulp allowance changes silently.
    ("B8:native-scorer-ulp", r"B8 native-rate scorer binary64 ulp equals math\.ulp$", 1),
)
B9_SOURCE: Sequence[Requirement] = (
    ("SO:mixed-frame-rates", r"SO mixed-frame marks and work", 2),
    ("B9:reference-receipt", r"B9 independent exchange receipt", 1),
    ("B9:archived-pair-accounting", r"B9 archived refusal accounting, frozen law and window$", 1),
    ("B9:exchange-capacity-gap-rates", r"B9 independent signed exchange, capacity, gap", 2),
    *((f"B9:mutant-{name}", rf"B9 {name} detected by", 1)
      for name in ("wrong-payment", "fixed-host-momentum", "missing-particle-clock",
                   "missing-wave-clock", "closed-open-endpoint", "missing-gap-wall",
                   "foreign-frame-sign", "duplicate-magnetic-payment", "missing-carried-clock-guard")),
    *((f"B9:qualification-{name}", rf"B9 qualification test_{name}$", 1)
      for name in ("effective_clock", "freeze_key_and_selection_controls", "integrated_native_clock_preflight",
                   "keyed_replay_exact_cut", "keyed_replay_changed_rate_cut", "keyed_replay_transition_rows",
                   "reduced_occupancy_enclosure", "reduced_key_and_wall_domains", "reduced_receipt_controls",
                   "native_case_timing", "precision_and_exact_matrix", "probability_bounds",
                   "resolved_bias_separates_common_native_fault", "resolved_compact_archive_uses_signed_interval_innovation",
                   "resolved_payments_and_refusal", "small_deck_occupancy_and_refusal",
                   "terminal_and_clock", "signed_gate")),
)
# run_a5_reference_tests.sh (A5.1 continuum R and A5.7 simulator checks).
A5_SOURCE: Sequence[Requirement] = (
    ("A5:continuum-strict", r"A5\.1 continuum reference R, strict build", 1),
    ("A5:continuum-sanitized", r"A5\.1 continuum reference R, ASan/UBSan build", 1),
    ("A5:continuum-mesh-comparison", r"A5\.1 independent F2 mesh comparison", 1),
    ("A5:orbit-histories", r"A5\.1 independent R1, W1 and E1 orbit solutions", 1),
    ("A5:x1-strict", r"A5\.7 X1 standalone replay, strict build", 1),
    ("A5:x1-sanitized", r"A5\.7 X1 standalone replay, ASan/UBSan build", 1),
    ("A5:x1-precision", r"A5\.7 X1 independent 256-bit sequence", 1),
    ("A5:x1-full-width-seed", r"A5\.7 X1 full-width effective seed", 1),
    ("A5:simulator-exact-laws", r"A5\.7 simulator exact-law and depletion checks", 1),
    ("A5:simulator-reference-decks", r"A5\.7 simulator case explicit-decks", 1),
    ("A5:g4-manifest", r"A5\.9 G4 candidate on independent simulator paths", 1),
)
SWCME_MATERIAL_ROUTINE = ("R1CFG01", "R1D01", "R3D01", "R13D01",
                          *(f"MAT1D{number:02d}" for number in range(1, 11)))
SWCME_MATERIAL_CASES = tuple(f"MAT1D{number:02d}" for number in range(1, 11))

# Declared native matrices of the B6-B9 runners in their nightly selection.
# B7: 5 modes x 2 models x 2 orientations x 2 layouts, plus the 8 one-rank
# Alfven-speed controls. B9: growth/damping in 4 branch/orientation signs,
# coupled, frozen, off, peer refusal, two branches and gap occupants in both
# models, and the resolved-only rounded internal edge, on 1 and 2 ranks.
B6_NATIVE_WITNESS_CASES = 15
B6_NATIVE_GUARD_CASES = 4
B7_NATIVE_CASES = 48
B8_NATIVE_CASES = 76
B9_NATIVE_CASES = 58


def stage_contract(name: str):
    """Import a stdlib-only campaign manifest for step discovery."""
    if name not in sys.modules:
        path = AMPS_ROOT / "srcSEP" / "test" / (name + ".py")
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
    return sys.modules[name]


def b11_contract():
    return stage_contract("b11_benchmark_contract")


def b11_report(suite: str, directory: Path, revision: str) -> Reader:
    return reader_campaign_json(directory / "results.json", expected=None,
        extra=lambda payload: b11_contract().campaign_evidence(
            payload, suite, revision, AMPS_ROOT / "amps", directory=directory))


def b12_readiness_step(out: Path, suite: str, revision: str) -> Step:
    name = f"b12-{suite}-readiness"
    directory = out / name
    contract = stage_contract("b12_paired_contract")
    runner = "srcSEP/test/run_b12_paired_models.py"
    return Step(name, f"B12 {suite} prerequisite and exact case inventory",
                [[sys.executable, "-B", runner, "--suite", suite, "--build-revision", revision,
                  "--output-dir", str(directory)]],
                reader=reader_campaign_json(directory / "results.json", expected=None,
                    extra=lambda payload: contract.check_native_report(
                        payload, contract.FIXTURE, suite, revision, [1, 2])),
                runner=runner, long=suite == "weekly", extended=suite == "weekly")


def b12_weekly_reference_step(out: Path) -> Step:
    name = "b12-weekly-reference"
    runner = "srcSEP/test/run_b12_paired_models.py"
    return Step(name, "B12 full-window independent wave-grid and work comparison",
                [["/usr/bin/python3", "-B", runner, "--suite", "source",
                  "--case", "full-window-reference", "--output-dir", str(out / name)]],
                reader=reader_required_verdict_lines(
                    (("B12:full-window-reference", "B12 full-window-reference$", 1),), exact=True),
                runner=runner, long=True, extended=True, env={"OPENBLAS_NUM_THREADS": "1"})


def b12_slab_demo_step(out: Path, smoke: bool) -> Step:
    name = "b12-compiled-slab-smoke" if smoke else "b12-compiled-slab-demo"
    runner = "srcSEP/test/run_b12_slab_demo.py"
    command = ["/usr/bin/python3", "-B", runner, "--output-dir", str(out / name)]
    if smoke:
        command.append("--smoke")
    return Step(name, "B12 same-condition compiled Track A and B stationary slab",
                [command], reader=reader_required_verdict_lines(
                    ((f"B12:{name[4:]}", "B12 compiled-slab-demo$", 1),), exact=True),
                runner=runner, long=True, extended=True, env={"OPENBLAS_NUM_THREADS": "1"})


def b12_b_null_step(out: Path, revision: str) -> Step:
    directory = out / "b12-b-keyed-null"
    executable = AMPS_ROOT / "amps"
    runner = "srcSEP/test/b12_b_null.py"
    contract = stage_contract("b12_paired_contract")
    return Step("b12-b-keyed-null", "B12 legacy frozen-wave null keyed paths on one and two MPI ranks",
                [[os.environ.get("B11_PYTHON", "/usr/bin/python3"), "-B", runner,
                  "--amps", str(executable), "--build-revision", revision,
                  "--jobs", "4", "--timeout-s", "180", "--output-dir", str(directory)]],
                reader=reader_campaign_json(directory / "results.json", expected=4,
                    extra=lambda payload: contract.check_b_null_report(
                        payload, directory, revision, executable)),
                runner=runner, env={"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})


def stage_source_steps(out: Path) -> List[Step]:
    """Nightly source-level Track A/B checks (no AMPS executable needed)."""
    tests = AMPS_ROOT / "srcSEP/test"
    a3 = tests / "run_fwe_a3_mutations.py"
    a4 = tests / "run_fwe_a4_mutations.py"
    b7_core = tests / "run_b7_core_mutations.py"
    b7_transport = tests / "run_b7_transport_mutations.py"
    material_mutations = AMPS_ROOT / "src/models/swcme/test/run_material_upstream_mutations.py"
    sanitized_material = out / "swcme-material-sanitized" / "test_material_upstream"
    def legacy_source(stage: str, target: str, required: Sequence[Requirement], *,
                      exact: bool = False) -> Step:
        return Step(target[len("test-"):],
                    f"{stage} independent reference receipts and source callbacks "
                    f"(make -C srcSEP {target}); see srcSEP/test/README.md",
                    [["make", "-C", "srcSEP", target]],
                    reader=reader_required_verdict_lines(required, exact=exact),
                    runner=f"srcSEP/makefile {target}",
                    env={"TMPDIR": str(out / "tmp")}, make_dirs=[out / "tmp"])
    return [
        Step("fwe22-layout-checker",
             "A4: unit tests of the FWE22 cross-layout byte-identity checker used by the long routine",
             [[sys.executable, "-B", "-m", "unittest", "-v", "srcSEP/test/test_check_fwe22_layout.py"]],
             reader=read_unittest, runner="srcSEP/test/test_check_fwe22_layout.py"),
        Step("fwe-a3-mutations",
             "A3: compiled sharp-interface kernel defects must FAIL the named FWE10-FWE16 assertion",
             [["python3", "-B", str(a3), str(out / "fwe-a3-mutations"), "--jobs", "4"]],
             reader=reader_campaign_json(
                 out / "fwe-a3-mutations" / "summary.json",
                 expected=1 + declared_count(a3, "MUTATIONS"),
                 rows=lambda payload: payload, ident=lambda row: row["name"],
                 status=lambda row: "PASS" if row.get("detected") is True else "FAIL",
                 message=lambda row: row.get("summary", "")),
             runner="srcSEP/test/run_fwe_a3_mutations.py"),
        Step("fwe-a4-mutations",
             "A4: compiled shared-cell engine defects must FAIL the named FWE17-FWE23 assertion",
             [["python3", "-B", str(a4), str(out / "fwe-a4-mutations"), "--jobs", "4"]],
             reader=reader_campaign_json(
                 out / "fwe-a4-mutations" / "summary.json",
                 expected=1 + declared_count(a4, "MUTATIONS"),
                 rows=lambda payload: payload, ident=lambda row: row["name"],
                 status=lambda row: "PASS" if row.get("detected") is True else "FAIL",
                 message=lambda row: row.get("evidence") or row.get("reason", "")),
             runner="srcSEP/test/run_fwe_a4_mutations.py"),
        Step("a5-reference",
             "A5.1 continuum reference R (strict and ASan/UBSan, independent F2 mesh "
             "comparison) and A5.7 finite-process simulator exact laws; no sizing pilot",
             [["sh", "srcSEP/test/run_a5_reference_tests.sh", str(out / "a5-reference")]],
             reader=reader_required_verdict_lines(A5_SOURCE),
             runner="srcSEP/test/run_a5_reference_tests.sh",
             # The orchestrator itself needs only the standard library.
             # The A5 runner selects the scientific Python (SciPy, NumPy,
             # mpmath) from SRCSEP_A5_PYTHON or its documented default.
             env={"OPENBLAS_NUM_THREADS": "1"}),
        Step("a5-lattice-development",
             "A5.2 production A3 rates and integrated histories on separate one- and two-bin development decks",
             [["sh", "srcSEP/test/run_a5_lattice_development.sh", str(out / "a5-lattice-development")]],
             reader=reader_required_verdict_lines((
                 ("A5:lattice-strict", r"A5\.2 strict independent rates and histories", 1),
                 ("A5:lattice-sanitized", r"A5\.2 sanitized independent rates and histories", 1),
                 ("A5:lattice-replay", r"A5\.2 strict and sanitized replay", 1))),
             runner="srcSEP/test/run_a5_lattice_development.sh", env={"OPENBLAS_NUM_THREADS": "1"}),
        Step("a5-reviewed-lattice",
             "A5.2 reviewed W1/E1 continuum limits, signed rates and arithmetic-mean control on both source builds",
             [["sh", "srcSEP/test/run_a5_reviewed_lattice.sh", str(out / "a5-reviewed-lattice")]],
             reader=reader_required_verdict_lines((
                 ("A5:reviewed-lattice-strict", r"A5\.2 reviewed strict W1/E1/C1", 1),
                 ("A5:reviewed-lattice-sanitized", r"A5\.2 reviewed sanitized W1/E1/C1", 1),
                 ("A5:registered-fwe25-strict", r"FWE25 registered callback strict", 1),
                 ("A5:registered-fwe25-sanitized", r"FWE25 registered callback sanitized", 1),
                 ("A5:reviewed-lattice-replay", r"A5\.2 reviewed CSV replay", 1))),
             runner="srcSEP/test/run_a5_reviewed_lattice.sh", env={"OPENBLAS_NUM_THREADS": "1"}),
        Step("a5-g4-chronology", "FWE27 exact shared-wave event laws, rates and compression at every cut",
             [["sh", "srcSEP/test/run_a5_g4_tests.sh", str(out / "a5-g4-chronology")]],
             reader=reader_required_verdict_lines((
                 ("A5:g4-strict", r"FWE27 strict exact chronology", 1),
                 ("A5:g4-sanitized", r"FWE27 sanitized exact chronology", 1),
                 ("A5:g4-K8", r"FWE27 K8 binomial class", 2),
                 ("A5:g4-K10", r"FWE27 K10 binomial class", 2),
                 ("A5:g4-K14", r"FWE27 K14 binomial class", 2),
                 ("A5:g4-K15", r"FWE27 K15 rate identity", 2),
                 ("A5:g4-compression", r"FWE27 double-compression compression identity", 2),
                 ("A5:g4-control-replay", r"FWE27 replay of 17 control CSVs on 2 layouts", 1),
                 ("A5:g4-replay", r"FWE27 strict and sanitized scientific replay", 1)), exact=True),
             runner="srcSEP/test/run_a5_g4_tests.sh", long=True, extended=True),
        Step("a5-g4-denominator", "Verify that the G4 moment denominator uses every keyed path",
             [["python3", "-B", "srcSEP/test/run_a5_fwe27_denominator_control.py",
               str(out / "a5-g4-denominator")]],
             reader=reader_required_verdict_lines((
                 ("A5:g4-denominator", r"nominal denominator and conditional-mean mutation$", 1),)),
             runner="srcSEP/test/run_a5_fwe27_denominator_control.py"),
        Step("a6-stage12-reference", "Independent Stage 12 WKB and material-step reference sizing",
             [["/usr/bin/python3", "-B", "srcSEP/validation/physics/a6_stage12_reference.py",
               "--output", str(out / "a6-stage12-reference.json")]],
             reader=reader_required_verdict_lines((
                 ("A6:stage12-reference-sizing", r"A6 Stage 12 independent reference sizing$", 1),)),
             runner="srcSEP/validation/physics/a6_stage12_reference.py"),
        Step("a5-rebase-development", "A5 collision clocks, budget reseeding and atomic rollback",
             [["sh", "srcSEP/test/run_a5_rebase_tests.sh", str(out / "a5-rebase-development")]],
             reader=reader_required_verdict_lines(tuple(
                 ("A5:rebase-" + mode, "A5 rebase " + mode, 1) for mode in ("strict", "sanitized"))),
             runner="srcSEP/test/run_a5_rebase_tests.sh"),
        Step("a5-migration-development", "A5 two-cell migration, ownership and signed energy receipts",
             [["sh", "srcSEP/test/run_a5_migration_tests.sh", str(out / "a5-migration-development")]],
             reader=reader_required_verdict_lines(tuple(
                 ("A5:migration-" + mode, "A5 migration " + mode, 1) for mode in ("strict", "sanitized"))),
             runner="srcSEP/test/run_a5_migration_tests.sh"),
        Step("a5-material-development", "A5 focused material map and strict/sanitized replay",
             [["sh", "srcSEP/test/run_a5_material_development.sh", str(out / "a5-material-development")]],
             reader=reader_required_verdict_lines(tuple(
                 ("A5:material-" + key, "A5 material " + key, 1)
                 for key in ("static streaming", "expansion and strain", "refusals"))),
             runner="srcSEP/test/run_a5_material_development.sh"),
        Step("a5-fwe29-ledgers", "Bounded FWE29 outer energy ledgers",
             [["sh", "srcSEP/test/run_fwe29_cases.sh", str(out / "a5-fwe29-ledgers")]],
             reader=reader_required_verdict_lines(tuple(
                 ("A5:ledger-" + mode + "-" + case, "FWE29 " + mode + " " + case + "$", 1)
                 for mode in ("strict", "sanitized") for case in ("L1-P", "L1-PI", "L1-X", "L1-S", "P1"))
                 + (("A5:ledger-replay", "FWE29 eight ledger tables identical$", 1),)
                 + tuple(("A5:ledger-controls-" + mode, "FWE29 " + mode + " expansion fault controls$", 1)
                         for mode in ("strict", "sanitized"))
                 + tuple(("A5:ledger-L1-X-controls-" + mode, "FWE29 " + mode + " L1-X fault controls$", 1)
                         for mode in ("strict", "sanitized")), exact=True),
             runner="srcSEP/test/run_fwe29_cases.sh"),
        Step("a5-fwe31-transactions", "FWE31 replay, cut ordering, rollback and migration",
             [["sh", "srcSEP/test/run_fwe31_cases.sh", str(out / "a5-fwe31-transactions")]],
             reader=reader_required_verdict_lines(tuple(
                 ("A5:transaction-" + mode + "-" + case, "FWE31 " + mode + " " + case + "$", 1)
                 for mode in ("strict", "sanitized") for case in ("replay", "transitions", "X1", "exact-cuts"))
                 + tuple(("A5:transaction-K9-" + mode, "FWE31 " + mode + " K9 residual detector$", 1)
                         for mode in ("strict", "sanitized"))
                 + (("A5:transaction-replay", "FWE31 four chronology tables identical$", 1),), exact=True),
             runner="srcSEP/test/run_fwe31_cases.sh"),
        Step("a5-chronology-development", "A5 assembled material, WKB, collision and migration transaction",
             [["sh", "srcSEP/test/run_a5_chronology_development.sh", str(out / "a5-chronology-development")]],
             reader=reader_required_verdict_lines((
                 ("A5:assembled-clocks", "A5 assembled half-open tied clocks, ordered observer and suspended replay", 1),
                 ("A5:assembled-ledger", "A5 assembled P spectral, P full and X full affine/WKB ledgers", 1),
                 ("A5:assembled-rollback", "A5 assembled two-cell face flux, migration receipts and final-half cap rollback", 1))),
             runner="srcSEP/test/run_a5_chronology_development.sh"),
        Step("swcme-material-routine",
             "A6.1: SWCME routine R1/R3/R13 and MATERIAL1D provider cases (strict build)",
             [["python3", "-B", "src/models/swcme/test/run_tests.py", "--routine",
               "--output-dir", str(out / "swcme-material-routine")]],
             reader=reader_required_bracket_text(SWCME_MATERIAL_ROUTINE),
             runner="src/models/swcme/test/run_tests.py --routine"),
        Step("swcme-material-sanitized",
             "A6.1: MATERIAL1D provider cases MAT1D01-MAT1D10 under ASan/UBSan",
             [["g++", "-std=c++17", "-O1", "-g", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
               "-fsanitize=address,undefined", "-fno-omit-frame-pointer", "-fno-pie", "-no-pie",
               "-isystem", "src/models/swcme", "-Isrc/models/swcme/test/core",
               "src/models/swcme/test/core/test_material_upstream.cpp",
               "src/models/swcme/swcme3d.cpp", "-o", str(sanitized_material)],
              [str(sanitized_material), "--all"]],
             reader=reader_required_bracket_text(SWCME_MATERIAL_CASES),
             runner="src/models/swcme/test/core/test_material_upstream.cpp (ASan/UBSan)",
             env={"ASAN_OPTIONS": "detect_leaks=0:halt_on_error=1",
                  "UBSAN_OPTIONS": "halt_on_error=1"},
             make_dirs=[sanitized_material.parent]),
        Step("swcme-material-mutations",
             "A6.1: compiled MATERIAL1D provider defects must FAIL their named case",
             [["python3", "-B", str(material_mutations), "--output",
               str(out / "swcme-material-mutations"), "--jobs", "4"]],
             reader=reader_campaign_json(
                 out / "swcme-material-mutations" / "summary.json",
                 expected=declared_count(material_mutations, "MUTATIONS"),
                 ident=lambda row: row["id"],
                 message=lambda row: f"{row.get('native_id', '')} {row.get('reason', '')}".strip(),
                 extra=lambda payload: [("summary:status", str(payload.get("status")),
                                         "" if payload.get("status") == "PASS" else
                                         "the mutation campaign did not PASS as a whole")]),
             runner="src/models/swcme/test/run_material_upstream_mutations.py"),
        Step("material-background-sanitized",
             "A6.1: SEP material adapter controls of material-background under ASan/UBSan",
             [["python3", "srcSEP/test/run_material_background_tests.py", "--sanitizers",
               "--output-dir", str(out / "material-background-sanitized")]],
             reader=reader_material_background(out / "material-background-sanitized"),
             runner="srcSEP/test/run_material_background_tests.py --sanitizers"),
        legacy_source("B6", "test-b6-legacy-reference", B6_SOURCE),
        legacy_source("B7", "test-b7-legacy-transport", B7_SOURCE),
        legacy_source("B8", "test-b8-legacy-rates", B8_SOURCE),
        legacy_source("B9", "test-b9-legacy-exchange", B9_SOURCE),
        legacy_source("B10", "test-b10-legacy-workflow",
                      (("B10:extended-codec", r"B10 strict and sanitized codec", 1),
                       ("B10:rounded-codec-mutation", r"B10 rounded codec detected", 1))),
        legacy_source("B11", "test-b11-legacy-benchmark",
                      tuple((f"B11:{case}", rf"B11 {case}$", 1)
                            for case in b11_contract().SOURCE_CASES), exact=True),
        legacy_source("SolarOrbiter", "test-solar-orbiter-wave-observer",
                      (("SolarOrbiter:masked-wave-observer", r"SolarOrbiter masked-wave-observer$", 1),),
                      exact=True),
        legacy_source("SolarOrbiter", "test-solar-orbiter-onset",
                      (("SolarOrbiter:wall-fitted-onset", r"SolarOrbiter wall-fitted-onset$", 1),
                       ("SolarOrbiter:first-interval-bin-payments", r"SolarOrbiter first-interval bin payments$", 1)),
                      exact=True),
        legacy_source("SolarOrbiter", "test-solar-orbiter-marked-history",
                      tuple((f"SolarOrbiter:marked-history-{case.replace(' ', '-')}",
                             rf"SO two-branch marked history {case}$", 1)
                            for case in ("strict", "sanitized", "stale-rate control",
                                         "publication control", "compensator control")), exact=True),
        legacy_source("SolarOrbiter", "test-solar-orbiter-common-grid",
                      tuple((f"SolarOrbiter:energy-grid-{case.replace(' ', '-')}",
                             rf"SO common-grid {case}$", 1)
                            for case in ("strict", "sanitized", "matched work", "sampled distribution",
                                         "finite-weight covariance","planted clock","planted empty-bin",
                                         "planted final-residence")) +
                      tuple((f"SolarOrbiter:energy-grid-{case.replace(' ', '-')}",
                             rf"SO common energy {case}$", 2)
                            for case in ("graph and clock", "work and rollback", "intersection")) +
                      (("SolarOrbiter:energy-grid-one-branch-reduction", r"SO common energy one-branch reduction$", 1),
                       ("SolarOrbiter:energy-grid-translated-bound", r"SO translated energy-grid rate envelope$", 1)),
                      exact=True),
        legacy_source("SolarOrbiter", "test-solar-orbiter-joint-continuum",
                      (("SolarOrbiter:joint-continuum", r"SolarOrbiter joint-continuum$", 1),),
                      exact=True),
        legacy_source("SolarOrbiter", "test-solar-orbiter-joint-live",
                      (("SolarOrbiter:joint-live", r"SolarOrbiter joint-live$", 1),), exact=True),
        legacy_source("SolarOrbiter", "test-solar-orbiter-single-branch",
                      tuple((f"SolarOrbiter:{case.replace(' ', '-')}", rf"SO {case}$", 1)
                            for case in ("one-branch equilibrium and preparation",
                                         "one-branch finite-time refinement",
                                         "sparse preparation control")), exact=True),
        legacy_source("SolarOrbiter", "test-solar-orbiter-pitch-exit",
                      tuple((f"SolarOrbiter:compiled-pitch-exit-{case.replace(' ', '-')}",
                             rf"SO compiled pitch first exit {case}$", 1)
                            for case in ("strict", "sanitized", "midpoint control")), exact=True),
        legacy_source("SolarOrbiter", "test-solar-orbiter-qualification",
                      tuple((f"SolarOrbiter:{case}", rf"SolarOrbiter {case}$", 1)
                            for case in ("deck_and_keys", "input_admission", "shell_measure", "decision_projection", "joint_onset", "pitch_exit", "doppler", "tagged_orbit", "moving_face",
                                         "response")), exact=True),
        Step("b12-paired-models", "B12 independent kinetic references and compiled RC probes",
             [["make", "-C", "srcSEP", "test-b12-paired-models",
               f"B12_REPORT_DIR={out / 'b12-paired-models'}"]],
             reader=reader_required_verdict_lines(tuple((f"B12:{case}", rf"B12 {case}$", 1)
                for case in (*stage_contract("b12_paired_contract").SOURCE_CASES,
                             "rc-strict", "rc-sanitized", "rc-swap", "rc-cell-onset",
                             "rc-a-normalization", "rc-b-half", "rc-b-clock")), exact=True),
             runner="srcSEP/makefile test-b12-paired-models"),
        Step("b7-core-mutations",
             "B7: compiled turbulence-core defects must FAIL their named transport assertion",
             [["python3", "-B", str(b7_core), str(out / "b7-core-mutations"), "--jobs", "4"]],
             reader=reader_campaign_json(
                 out / "b7-core-mutations" / "results.json",
                 expected=1 + declared_count(b7_core, "MUTATIONS"),
                 ident=lambda row: row["case"],
                 message=lambda row: row.get("reason") or ", ".join(row.get("detected_assertions", []))),
             runner="srcSEP/test/run_b7_core_mutations.py"),
        Step("b7-transport-mutations",
             "B7: independent transport reference defects must FAIL its witness",
             [["python3", "-B", str(b7_transport), "--output-dir",
               str(out / "b7-transport-mutations")]],
             reader=reader_campaign_json(
                 out / "b7-transport-mutations" / "results.json",
                 expected=declared_count(b7_transport, "MUTANTS"),
                 ident=lambda row: row["mutant"], message=lambda row: row.get("witness", "")),
             runner="srcSEP/test/run_b7_transport_mutations.py"),
    ]


def stage_native_steps(out: Path) -> List[Step]:
    """Nightly native legacy matrices against ./amps on one and two MPI ranks."""
    revision = source_revision()
    env = {"OMP_NUM_THREADS": "1"}
    def native(name: str, script: str, description: str, reader: Reader,
               *options: str) -> Step:
        return Step(name, description,
                    [["python3", "-B", f"srcSEP/test/{script}", "--amps", "./amps",
                      "--build-revision", revision, "--output-dir", str(out / name), *options]],
                    reader=reader, runner=f"srcSEP/test/{script}", env=env)
    b11_name = "b11-native-benchmark"
    b11_dir = out / b11_name
    b9_feedback_keys = {
        f"{model}:feedback-{sign}{arm}:b{branch}:o1:mpi{ranks}:rep1:seed{seed}:{observer}"
        for model in ("integrated", "wave-number-resolved")
        for sign, seed in (("growth", 881271), ("damping", 881272))
        for arm in ("", "-frozen") for branch in (1, -1) for ranks in (1, 2)
        for observer in (("plain", "depth", "compact") if ranks == 1 else ("plain", "depth"))
    } | {"B9:observer-layout-identity"}

    def wall_evidence(payload):
        names = [r["check"] for r in payload["results"]]
        expected = {f"wall-{model}-b{branch}-growth-{arm}-k{781100001+i}-n1"
                    for i,(model,branch,arm) in enumerate(itertools.product(
                        ("integrated","resolved"),(1,-1),("live","frozen")))}
        return [] if len(names)==8 and set(names)==expected else [
            ("B9:wall-matrix","ERROR","wrong reduced native wall case set")]

    def b9_feedback_evidence(payload):
        rows = payload.get("results", ())
        names = [row.get("check") for row in rows]
        if len(names) != len(b9_feedback_keys) or set(names) != b9_feedback_keys:
            return [("B9:observer-matrix", "ERROR", "missing, duplicate or unexpected B9 replay case")]
        return []

    return [
        native("b6-native-witness", "run_b6_native_witness.py",
               "B6N01 historical legacy physics witness on 1 and 2 ranks",
               reader_campaign_json(out / "b6-native-witness" / "results.json",
                                    expected=B6_NATIVE_WITNESS_CASES,
                                    extra=compared_pairs("one_vs_two_rank")),
               "--ranks", "1", "2"),
        native("b6-native-guards", "run_b6_native_guards.py",
               "B6 production preflight and four-spectrum owner admission guards",
               reader_campaign_json(out / "b6-native-guards" / "results.json",
                                    expected=B6_NATIVE_GUARD_CASES)),
        native("b7-native-transport", "run_b7_native_transport.py",
               "B7N01 stationary transport, cap, reflection, cascade and speed controls",
               reader_campaign_json(out / "b7-native-transport" / "results.json",
                                    expected=B7_NATIVE_CASES,
                                    extra=combine(compared_pairs("one_vs_two_rank"),
                                                  true_flags("executable_unchanged"))),
               "--ranks", "1", "2", "--jobs", "4", "--timeout-s", "420"),
        native("b8-native-rates", "run_b8_native_rates.py",
               "B8N01 particle-driven rates, typed admission refusals and layouts",
               reader_campaign_json(out / "b8-native-rates" / "results.json",
                                    expected=B8_NATIVE_CASES, extra=b8_layouts),
               "--ranks", "1", "2", "--jobs", "4", "--timeout-s", "420"),
        native("b9-native-exchange", "run_b9_native_exchange.py",
               "B9N01 finite exchange, coupled/frozen/off controls, refusals, gap and edge states",
               reader_campaign_json(out / "b9-native-exchange" / "results.json",
                                    expected=B9_NATIVE_CASES, extra=b9_layouts),
               "--ranks", "1", "2", "--jobs", "4", "--timeout-s", "420"),
        native("b9-reduced-walls", "run_b9_reduced.py",
               "B9 both resonance-wall departures in eight native control arms",
               reader_campaign_json(out / "b9-reduced-walls" / "results.json", expected=8, extra=wall_evidence),
               "--suite", "wall", "--jobs", "4", "--timeout-s", "120"),
        native("b9-feedback-replay", "run_b9_feedback_qualification.py",
               "B9 conditional work, observer and MPI identity at matched cuts",
               reader_campaign_json(out / "b9-feedback-replay" / "results.json",
                                    expected=len(b9_feedback_keys), extra=b9_feedback_evidence),
               "--suite", "smoke", "--jobs", "4", "--timeout-s", "120", "--budget-s", "480"),
        native("b10-native-restart", "run_b10_legacy_workflow.py",
               "B10 stationary legacy save-and-continue and fresh-process restart",
               reader_campaign_json(out / "b10-native-restart" / "results.json", expected=126,
                                    extra=combine(b10_restart_evidence,
                                                  b10_build_evidence(revision, AMPS_ROOT / "amps"))),
               "--ranks", "1", "2", "--jobs", "4", "--timeout-s", "420"),
        Step(b11_name, "B11 native bounded one-branch proton shell and FTE controls",
             [[os.environ.get("B11_PYTHON", "/usr/bin/python3"), "-B", "srcSEP/test/run_b11_legacy_benchmark.py",
               "--amps", "./amps", "--build-revision", revision, "--output-dir", str(b11_dir),
               "--ranks", "1", "2", "--jobs", "4", "--timeout-s", "420"]],
             reader=b11_report("smoke", b11_dir, revision),
             runner="srcSEP/test/run_b11_legacy_benchmark.py", env=env),
        b12_readiness_step(out, "smoke", revision),
        b12_b_null_step(out, revision),
    ]


def legacy_native_controls_step(out: Path) -> Step:
    """Weekly: native controls that need their own AMPS builds (long routine)."""
    report = out / "legacy-native-controls"

    def native_control_matrix(payload):
        errors = []
        expected = {f"b11-native-faults/{key}" for key in b11_contract().fault_control_keys()}
        expected.add("b11-native-faults:report")
        actual = [row["check"] for row in payload["results"]
                  if row["check"].startswith("b11-native-faults")]
        if set(actual)!=expected or len(actual)!=len(expected):
            errors.append(("b11-native-faults:matrix", "ERROR", "missing, duplicate or unexpected B11 fault control"))
        expected = {f"b9-480-prefix/wave-number-resolved:feedback-{sign}{suffix}:b1:o1:mpi1:rep480:seed882500:compact"
                    for sign in ("growth", "damping") for suffix in ("", "-frozen")}
        expected.add("b9-480-prefix:report")
        actual = [row["check"] for row in payload["results"] if row["check"].startswith("b9-480-prefix")]
        if set(actual) != expected or len(actual) != len(expected):
            errors.append(("b9-480-prefix:matrix", "ERROR", "wrong or incomplete 480-marker prefix matrix"))
        return errors

    return Step("legacy-native-controls",
                "B7, B9, B10 and B11 compiled defects, B9/B10 OpenMP layouts, "
                "and B10 restart from a pinned schema-5 writer",
                [["python3", "-B", "srcSEP/test/run_legacy_native_controls.py",
                  "--amps", "./amps", "--build-revision", source_revision(),
                  "--output-dir", str(report), "--jobs", "4"]],
                reader=reader_campaign_json(report / "summary.json", expected=None, extra=native_control_matrix),
                runner="srcSEP/test/run_legacy_native_controls.py",
                long=True, extended=True, env={"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})


def b11_weekly_step(out: Path) -> Step:
    """Full B11 numerical refinement and capped, unscored native sizing."""
    name = "b11-weekly-benchmark"
    directory = out / name
    revision = source_revision()
    return Step(name, "B11 independent kinetic refinement and native finite-weight study",
                [[os.environ.get("B11_PYTHON", "/usr/bin/python3"), "-B", "srcSEP/test/run_b11_legacy_benchmark.py",
                  "--amps", "./amps", "--build-revision", revision, "--output-dir", str(directory),
                  "--suite", "controls", "--jobs", "8", "--timeout-s", "420"]],
                reader=b11_report("controls", directory, revision),
                runner="srcSEP/test/run_b11_legacy_benchmark.py",
                long=True, extended=True, env={"OMP_NUM_THREADS": "1"})


def b9_reduced_weekly_step(out: Path) -> Step:
    """Recheck the two finite-deck receipts against their immutable native archive."""
    directory = out / "b9-reduced-receipts"
    # The repository pointer records the accepted archive hash. The
    # campaign itself lives outside Git, so use a host-local pointer or an
    # explicit override. A configured pointer with missing evidence still
    # fails the archive reader's integrity checks.
    pointer = os.environ.get("SRCSEP_B9_REDUCED_INDEX", str(
        AMPS_ROOT / "test_output/srcSEP/b9-reduced-score-index.json"))
    expected = {"B9:reduced-integrated", "B9:reduced-resolved"}

    def evidence(payload):
        names = [r["check"] for r in payload["results"]]
        return [] if len(names)==2 and set(names)==expected else [
            ("B9:reduced-matrix", "ERROR", "missing, duplicated or unexpected reduced storage receipt")]

    script = "srcSEP/test/b9_reduced_receipt.py"
    report = directory / "results.json"
    return Step("b9-reduced-receipts", "B9 four-marker finite-key and ideal-law evidence",
                [[os.environ.get("B11_PYTHON","/usr/bin/python3"), "-B", script,
                  "--archive-pointer", pointer, "--output", str(report)]],
                reader=reader_campaign_json(report, expected=2, extra=evidence), runner=script,
                long=True, extended=True, env={"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"})


def b9_weekly_feedback_step(out: Path) -> Step:
    """Read persistent B9 receipts without placing its run under the weekly deadline."""
    name = "b9-weekly-feedback"
    report = out / name / "results.json"
    index = os.environ.get("SRCSEP_B9_SCORE_INDEX", str(
        AMPS_ROOT / "srcSEP/validation/physics/b9_score_index.json"))
    expected = {"B9:powered-integrated", "B9:powered-wave-number-resolved"}

    def evidence(payload):
        names = [row.get("check") for row in payload.get("results", ())]
        return [] if len(names) == len(expected) and set(names) == expected else [
            ("B9:powered-matrix", "ERROR", "wrong B9 powered verdict keys")]

    commands = [[os.environ.get("B11_PYTHON", "/usr/bin/python3"), "-B",
                 "srcSEP/test/b9_scored_feedback.py", "--archive-index", index,
                 "--output", str(report)]]
    return Step(name, "B9 powered matched-batch feedback and refusal qualification",
                commands, reader=reader_campaign_json(report, expected=len(expected), extra=evidence),
                runner="srcSEP/test/b9_scored_feedback.py",
                long=True, extended=True, env={"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})


# ---------------------------------------------------------------------------
# Native build (AGENTS.md preflight + the user-specified sequence)
# ---------------------------------------------------------------------------

def running_processes_in_checkout() -> List[str]:
    """make/amps/mpiexec processes of this user whose cwd is inside AMPS_ROOT.

    A native rebuild removes build/ and ./amps, so it must not start while
    another build or run uses this checkout."""
    found = []
    uid = os.getuid()
    for entry in os.listdir("/proc"):
        if not entry.isdigit() or int(entry) == os.getpid():
            continue
        try:
            if os.stat(f"/proc/{entry}").st_uid != uid:
                continue
            name = Path(f"/proc/{entry}/comm").read_text().strip()
            if name not in ("make", "amps", "mpiexec", "mpirun"):
                continue
            cwd = os.readlink(f"/proc/{entry}/cwd")
        except OSError:
            continue
        if cwd == str(AMPS_ROOT) or cwd.startswith(str(AMPS_ROOT) + os.sep):
            found.append(f"pid {entry} {name} in {cwd}")
    return found


def build_preflight(log: TextIO) -> int:
    """Confirm the root, refuse while the checkout is in use, rm -rf build."""
    log.write(f"preflight: AMPS root {AMPS_ROOT}\n")
    busy = running_processes_in_checkout()
    if busy:
        log.write("preflight: refusing to remove build/ while running:\n  "
                  + "\n  ".join(busy) + "\n")
        return 2
    completed = subprocess.run(["rm", "-rf", "--", "build"], cwd=str(AMPS_ROOT),
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                               universal_newlines=True)
    log.write(f"$ rm -rf -- build\n{completed.stdout}[exit {completed.returncode}]\n")
    return completed.returncode


def build_step(application: str) -> Step:
    return Step(
        name="build", kind="check", runner="native build",
        description=(f"clean native build: preflight, rm -rf -- build, "
                     f"./Config.pl -application={application}, make -j"),
        commands=[["./Config.pl", f"-application={application}"], ["make", "-j"]],
        pre=build_preflight)


# ---------------------------------------------------------------------------
# Application step tables
# ---------------------------------------------------------------------------

SELFTEST = "tools/test_sep_test_orchestrator.py"


def amps_input_step() -> Step:
    """Grammar test of the generic AMPS runtime-input reader (src/INPUT_FILE.md),
    shared by srcSEP, srcSEP3D and the SEP model libraries.  The test binary
    prints one "[INP-xx] PASS|FAIL message" line per case (read_bracket_text)
    and exits nonzero on failure."""
    return Step("amps-input",
                "generic runtime-input grammar test (src/general/input): blocks, "
                "comments, continuation, includes, diagnostics, ownership helpers",
                [["make", "-C", "src/general/input", "test"]],
                reader=read_bracket_text,
                runner="src/general/input/test_amps_input.cpp")


def srcsep_steps(out: Path, args: argparse.Namespace) -> List[Step]:
    """srcSEP: steps from the srcSEP section of srcSEP3D/LOG.md.  New srcSEP
    test procedures must be added here (with a reader) when developed."""
    run_tests = out / "run-tests"
    # The registry sweep discovers cases from today's executable, so the
    # outer step list alone cannot reproduce the nightly's earlier coverage.
    selection = getattr(args, "nightly_selection", None)
    registry_selection = ["--nightly-selection", str(selection)] if selection else []
    pd_json = out / "pd-mover.json"
    finite_wave_layout = read_json(
        AMPS_ROOT / "srcSEP/test/finite_wave_a4_report_layouts.json")["source"]
    return [
        build_step("test/sep_reduced_front__field_line"),
        Step("bastille-absorbing-accelerator",
             "confined planar shock profile, finite-age accelerator and conservative loss benchmarks",
             [["make", "-C", "src/models/sep_coronal_cme", "test-absorbing-shock-accelerator"]],
             reader=reader_required_verdict_lines(tuple(
                 (f"BDAY:absorbing-shock-{name}", rf"absorbing-shock-{name}(?:$|[ :])", 1)
                 for name in ("plane", "age-budget", "history", "refusal"))),
             long=True, runner="shared coronal CME library"),
        Step("bastille-matched-plane",
             "conservative shock transport, spherical diffusion, smooth work and DSA convergence",
             [["make", "-C", "src/models/sep_coronal_cme", "test-matched-shock-transport"]],
             reader=reader_required_bracket_text(tuple(f"BDAY-P{i:02d}" for i in range(1, 13))),
             long=True, runner="shared coronal CME library"),
        Step("bastille-regular-front",
             "conditional Bastille fast-shock branch across activation and background variants",
             [["/usr/bin/python3", "-B",
               "srcSEP/validation/physics/bastille_moving_shock/check_front.py",
               str(out / "bastille-regular-front")]],
             reader=reader_required_bracket_text(("BDAY-RH01", "BDAY-RH02")),
             long=True, runner="shared coronal CME and Corona-SWCME providers"),
        Step("bastille-moving-tube",
             "conditional moving tube, downstream boundary controls and conservative source-off transport",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/run_tube_pilot.py",
               str(out / "bastille-moving-tube"), "--suite", "smoke", "--jobs", "2", "--passive-hours", "0.5"]],
             reader=reader_required_bracket_text(("BDAY-T01", "BDAY-T02")),
             long=True, runner="shared coronal CME and Corona-SWCME providers"),
        Step("bastille-beyond-1au",
             "conditional active shock beyond 1 AU, cohort superposition and zero-compression transport",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/run_beyond_1au.py",
               str(out / "bastille-beyond-1au"), "--suite", "smoke", "--jobs", "2"]],
             reader=reader_required_bracket_text(("BDAY-T03",)),
             long=True, runner="shared coronal CME and Corona-SWCME providers"),
        Step("bastille-beyond-1au-restart",
             "restore both cohorts and hourly sampling at an active beyond-1-AU UTC checkpoint",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/run_beyond_segments.py",
               "smoke", str(out / "bastille-beyond-1au-restart")]],
             reader=reader_required_bracket_text(("BDAY-T04",)),
             long=True, runner="shared coronal CME and Corona-SWCME providers"),
        Step("bastille-post-passage-scattering",
             "published precursor ratio, independent pitch integral and distance interpolation",
             [["c++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
               "srcSEP/validation/physics/bastille_moving_shock/check_post_passage_scattering.cpp",
               "-o", str(out / "bastille-post-passage-scattering")],
              [str(out / "bastille-post-passage-scattering")]],
             reader=reader_required_bracket_text(("BDAY-T05",)),
             extended=True, runner="standalone prescribed precursor"),
        Step("bastille-material-line",
             "conditional Bastille material line and swept proton supply on one and four ranks",
             [["python3", "-B",
               "srcSEP/validation/physics/bastille_moving_shock/check_line_geometry.py",
               str(out / "bastille-material-line")]],
             reader=reader_required_bracket_text(("BDAY-G01", "BDAY-G04", "BDAY-G05")),
             long=True, runner="srcSEP reduced material geometry kernels"),
        Step("bastille-finite-cap",
             "finite front kinematics, local jump, material intersections and prefix-preserving continuation",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/check_finite_cap.py",
               str(out / "bastille-finite-cap")]],
             reader=reader_required_bracket_text(("BDAY-C301", "BDAY-C302", "BDAY-C303",
                                                  "BDAY-ABCD-A101")),
             long=True, runner="shared coronal shock provider and srcSEP reduced material geometry"),
        Step("bastille-front-projection",
             "offline C3 orthographic projection, finite angular coverage and LASCO edge integrity",
             [[sys.executable, "-B", "srcSEP/test/event_2000_07_14/test_front_projection.py", "-v"]],
             reader=reader_required_unittest(tuple(f"BastilleFrontProjection.test_{name}" for name in (
                 "on_axis_and_limb_limits", "tangency_wrapping_and_rear_ray",
                 "receipt_preserves_pick_clock_and_refuses_changed_bytes"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-lasco-rim-screen",
             "finite-distance LASCO rim projection, sector holdout and reference sensitivity",
             [["/usr/bin/python3", "-B", "srcSEP/test/event_2000_07_14/test_lasco_rim_screen.py", "-v"]],
             reader=reader_required_unittest(tuple(f"LascoRimScreen.test_{name}" for name in (
                 "finite_perspective_and_pa", "peak_coverage_and_quiet_controls",
                 "sweep_holds_out_sector_and_masks", "clock_interpolation_and_ordered_prefix"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-c3-independent-edges",
             "independent LASCO brightness edge, double rim and mask controls",
             [[sys.executable, "-B", "srcSEP/test/event_2000_07_14/test_trace_c3_edges.py", "-v"]],
             reader=reader_required_unittest(tuple(f"TraceC3Edges.test_{name}" for name in (
                 "double_edge_and_brightness_order", "missing_independent_background_edge",
                 "mask_cannot_generate_an_edge"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-lasco-full-circle",
             "LASCO full-circle triplets, independent confirmation sectors and displacement controls",
             [[sys.executable, "-B", "srcSEP/test/event_2000_07_14/test_lasco_full_circle.py", "-v"]],
             reader=reader_required_unittest(tuple(f"LascoFullCircle.test_{name}" for name in (
                 "displacement_and_stencil_masks", "wrap_and_disjoint_angular_sectors"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-lasco-thomson",
             "finite-disk Thomson brightness, shell projection and held-out sectors",
             [[sys.executable, "-B", "srcSEP/test/event_2000_07_14/test_lasco_thomson_fit.py", "-v"]],
             reader=reader_required_unittest(tuple(f"LascoThomsonFit.test_{name}" for name in (
                 "uniform_disk_total_brightness", "homothetic_shell_on_axis_and_off_axis",
                 "holdout_untouched_and_nonnegative"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-sheath-inventory",
             "swept mass per magnetic flux versus curved tube or piston volume",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/check_sheath_inventory.py",
               str(out / "bastille-sheath-inventory")]],
             reader=reader_required_bracket_text(("BDAY-SHEATH01", "BDAY-SHEATH02")),
             long=True, runner="srcSEP material geometry and shared piston solver"),
        Step("bastille-particle-branches",
             "controlled 64-minute shared prefix restart, source intervention and superposition",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/check_particle_branches.py",
               str(out / "bastille-particle-branches")]],
             reader=reader_required_bracket_text(("BDAY-BRANCH01", "BDAY-BRANCH02")),
             long=True, runner="shared coronal CME tube transport kernels"),
        Step("bastille-curved-particle-branches",
             "curved moving-tube continuation with spacecraft exposure and cohort ledgers",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/check_particle_branches.py",
               str(out / "bastille-curved-particle-branches"), "--curved"]],
             reader=reader_required_bracket_text(("BDAY-CURVED-BRANCH01",
                                                  "BDAY-CURVED-BRANCH02",
                                                  "BDAY-CURVED-BRANCH03")),
             long=True, runner="shared coronal CME tube transport and curved spacecraft operator"),
        Step("bastille-candidate-piston",
             "controlled spherical piston profiles for both Bastille candidate contacts",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/run_candidate_piston.py",
               str(out / "bastille-candidate-piston"), "--verify"]],
             reader=reader_required_bracket_text(("BDAY-PISTON-B01",)),
             long=True, runner="shared Corona-SWCME spherical piston solver"),
        Step("bastille-piston-shock-readback",
             "one-sided spherical piston shock state limits and independent jump residuals",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/run_shock_state_readback.py",
               str(out / "bastille-piston-shock-readback"), "--verify"]],
             reader=reader_required_bracket_text(("BDAY-READBACK01", "BDAY-READBACK02")),
             long=True, runner="shared Corona-SWCME spherical piston solver"),
        Step("bastille-piston-prehistory",
             "spherical piston shared continuation versus the ambient initialization control",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/run_piston_prehistory.py",
               str(out / "bastille-piston-prehistory"), "--verify", "--diagnostics"]],
             reader=reader_required_bracket_text(("BDAY-PREHISTORY01",)),
             long=True, runner="shared Corona-SWCME spherical piston solver"),
        Step("bastille-piston-acceleration",
             "piston forcing sensitivities with fixed optical positions and unchanged prefix",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/test_piston_acceleration_sensitivity.py", "-v"]],
             reader=reader_required_unittest(("AccelerationSensitivity.test_trial_keeps_prefix_and_position_knots",
                                              "AccelerationSensitivity.test_invalid_or_reversing_rate_is_refused")),
             long=True, runner="shared Corona-SWCME piston driver"),
        Step("bastille-compression-tracks",
             "compression-region identities, jump states and refusals for ambiguous tracking",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/test_piston_compression_tracks.py", "-v"]],
             reader=reader_required_unittest(tuple(f"PistonCompressionTracks.test_{name}" for name in (
                 "independent_nonuniform_speed_and_known_mhd_jump", "refuses_split_merge_and_missing_cut",
                 "resolves_disjoint_regions_and_crowded_stencil", "timeline_join_does_not_replace_a_missing_cut"))),
             long=True, runner="spherical piston compression-region diagnostics"),
        Step("bastille-piston-sep",
             "moving-piston Parker transport, cohort ledgers and matched-scattering control",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/run_piston_sep.py",
               str(out / "bastille-piston-sep"), "--verify"]],
             reader=reader_required_bracket_text(("BDAY-PISTON-SEP01", "BDAY-PISTON-SEP02")),
             long=True, runner="shared coronal CME tube transport"),
        Step("bastille-shock-resolvent",
             "analytic shock transport resolvent with thin and intentionally wide shock cells",
             [["c++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
               "-I", "src/models/sep_coronal_cme/include", "-I", "src/models/sep_common",
               "srcSEP/validation/physics/bastille_moving_shock/check_shock_resolvent.cpp",
               "src/models/sep_coronal_cme/src/matched_shock_transport.cpp", "-o",
               str(out / "bastille-shock-resolvent")],
              [str(out / "bastille-shock-resolvent")]],
             reader=reader_required_bracket_text(("BDAY-SHOCK-RESOLVENT01",)),
             long=True, runner="shared coronal CME tube transport"),
        Step("bastille-planar-mhd",
             "conservative planar MHD fast shocks and moving material contact",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/check_planar_mhd.py",
               str(out / "bastille-planar-mhd")]],
             reader=reader_required_bracket_text(
                 ("BDAY-PMHD01", "BDAY-PMHD02", "BDAY-PMHD03", "BDAY-PMHD04")),
             long=True, runner="finite-volume planar MHD verification"),
        Step("bastille-piston-cap-columns",
             "solid-angle integration of spherical piston sheath histories",
             [["/usr/bin/python3", "-B",
               "srcSEP/validation/physics/bastille_moving_shock/run_piston_cap_columns.py",
               str(out / "bastille-piston-cap-columns"), "--verify", "--cells", "640"]],
             reader=reader_required_bracket_text(("BDAY-PISTONCAP01", "BDAY-PISTONCAP02")),
             long=True, runner="shared Corona-SWCME piston driver"),
        Step("bastille-radio-ips",
             "Wind WAVES repeated-sample handling and Nagoya IPS native fill semantics",
             [[sys.executable, "-B", "srcSEP/test/event_2000_07_14/test_prepare_radio_ips.py", "-v"]],
             reader=reader_required_unittest(tuple(f"RadioIPS.test_{name}" for name in (
                 "fixed_width_ips_fills_are_not_disturbance_gaps", "freeze_duplicates_and_clock_resets"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-radio-density",
             "plasma frequency, receiver clocks, coverage and separate type-II candidates",
             [["/usr/bin/python3", "-B", "srcSEP/test/event_2000_07_14/test_compare_radio_density.py", "-v"]],
             reader=reader_required_unittest(tuple(f"RadioDensity.test_{name}" for name in (
                 "plasma_frequency_composition_and_degeneracy", "vacuum_arrival_with_moving_receiver",
                 "gaps_and_second_burst_stay_separate"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-independent-reconstruction",
             "external reconstruction scope, catalogue pairing and native radio constraints",
             [[sys.executable, "-B",
               "srcSEP/test/event_2000_07_14/test_audit_independent_reconstruction.py", "-v"]],
             reader=reader_required_unittest(tuple(f"IndependentReconstruction.test_{name}" for name in (
                 "catalog_pairing_and_clock", "archive_coverage_and_integrity",
                 "radio_density_and_time_cells"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-external-constraints",
             "Cassini reception clock, partial archive inventory and piston Thomson projection",
             [["/usr/bin/python3", "-B",
               "srcSEP/test/event_2000_07_14/test_bastille_external_constraints.py", "-v"]],
             reader=reader_required_unittest(tuple(f"BastilleExternalConstraints.test_{name}" for name in (
                 "pds_channel_receive_times", "receive_envelope_and_missing_samples",
                 "prefix_inventory_truncation", "signed_layer_electron_conservation",
                 "thomson_linear_profile"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-dual-radio-geometry",
             "dual-receiver differential light time, common coverage and metadata checks",
             [["/usr/bin/python3", "-B",
               "srcSEP/test/event_2000_07_14/test_bastille_dual_radio_geometry.py", "-v"]],
             reader=reader_required_unittest(tuple(f"BastilleDualRadioGeometry.test_{name}" for name in (
                 "bounds_enclose_exact_paths", "frame_and_offsets",
                 "common_coverage_preserves_gaps", "input_metadata_refuses_mismatch"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-finite-age-return",
             "native Parker step and absorbing bridge against the finite-time return law",
             [["c++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
               "-I", "srcSEP/util", "-I", "src/models/sep_common",
               "srcSEP/validation/physics/bastille_moving_shock/check_finite_age_return.cpp",
               "srcSEP/util/sep_parker_core.cpp", "srcSEP/util/sep_absorbing_bridge.cpp",
               "src/models/sep_common/sep_transport_common.cpp", "-o",
               str(out / "bastille-finite-age-return")],
              [str(out / "bastille-finite-age-return")]],
             reader=reader_required_bracket_text(("BDAY-ABCD-C301",)),
             long=True, runner="srcSEP constant-coefficient Parker and first-passage kernels"),
        Step("bastille-coronal-transport",
             "coronal material geometry, local sheath and passive candidate rollback",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/check_coronal_transport.py",
               str(out / "bastille-coronal-transport")]],
             reader=reader_required_bracket_text(tuple(f"BDAY-C40{i}" for i in range(1, 6))+
                                                  ("BDAY-ABCD-A301", "BDAY-ABCD-A401", "BDAY-ABCD-D304")),
             long=True, runner="shared coronal CME transport and srcSEP reduced material geometry"),
        Step("bastille-source-deck",
             "separate matched seed and legacy release deck controls",
             [["make", "-C", "srcSEP", "test-initialization-unit"]],
             reader=reader_required_bracket_text(("INIT01", "INIT02", "INIT03")),
             long=True, runner="shared srcSEP initialization contract"),
        Step("bastille-spacecraft-observer",
             "curved and radial moving-face exposure integration and legacy observer replay",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/check_observer.py",
               str(out / "bastille-spacecraft-observer")]],
             reader=reader_required_bracket_text(tuple(f"BDAY-O{i:02d}" for i in range(1, 8))+
                                                  tuple(f"BDAY-ABCD-D30{i}" for i in range(1, 4))),
             long=True, runner="Bastille radial Parker pilot"),
        Step("bastille-observer-comparison",
             "archive exposure inventory, conservative energy integration and reference count folding",
             [[sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/test_observer_comparison.py", "-v"],
              [sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/test_detector_response.py", "-v"],
              [sys.executable, "-B",
               "srcSEP/validation/physics/bastille_moving_shock/test_observation_inventory.py", "-v"]],
             reader=reader_required_unittest(tuple(f"ObserverComparison.test_{name}" for name in (
                 "exact_exposure_and_energy_band", "partial_and_unknown_timing_preserve_records",
                 "spectrum_rejects_inconsistent_bins", "timing_start_window_and_gap",
                 "timing_declines_shifted_or_flat_series", "shock_side_fluence_projection",
                 "outside_model_energy_support_preserves_observations"))+
                 tuple(f"DetectorResponse.test_{name}" for name in (
                     "directional_beam_and_axis_mismatch", "energy_edges_and_power_law_bin_means",
                     "isotropic_count_rate_and_live_intervals", "missing_support_and_live_overlap",
                     "response_changes_inside_live_exposure"))+
                 tuple(f"ObservationInventory.test_{name}" for name in (
                     "fill_gap_zero_and_passage", "unqualified_tags_and_cadence_refusal"))),
             long=True, runner="Bastille C7 EPS comparison"),
        Step("bastille-event-preparation",
             "offline Bastille Day archive integrity, timing and exposure tests",
             [["python3", "-B", "srcSEP/test/event_2000_07_14/test_prepare_event.py", "-v"]],
             reader=reader_required_unittest(tuple(
                 f"BastillePreparation.test_{name}" for name in (
                     "fixed_exposure_trends", "full_exposure_mask", "hourly_spectrum_operator",
                     "manifest_integrity", "manifest_refuses_parent_escape",
                     "ramp_projection", "supplemental_spectrum_exposures"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-coronal-inputs",
             "offline C1 coronal archive, provenance and parser tests",
             [["python3", "-B", "srcSEP/test/event_2000_07_14/test_prepare_coronal_inputs.py", "-v"]],
             reader=reader_required_unittest(tuple(
                 f"BastilleCoronalInputs.test_{name}" for name in (
                     "asset_integrity", "catalog", "early_exposure_clock", "eit_header_and_dh_calendar",
                     "emitter_density", "lasco_sky_coordinates", "missing_coverage",
                     "wso_native_blocks"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-lasco-continuation",
             "offline LASCO C3 continuation association, WCS and common pixel support",
             [["/usr/bin/python3", "-B",
               "srcSEP/test/event_2000_07_14/test_lasco_continuation.py", "-v"]],
             reader=reader_required_unittest(tuple(
                 f"LascoContinuation.test_{name}" for name in (
                     "detector_roll_and_reference_pixel", "fits_clock_and_filter_rejection",
                     "frozen_adjacent_sequence_and_catalog_gaps", "quantization_and_padding_masks",
                     "world_ramp_and_common_coverage"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-coronal-background",
             "offline C2 magnetogram conventions, ephemeris, plasma quality and radio screening",
             [[sys.executable, "-B",
               "srcSEP/test/event_2000_07_14/test_coronal_background.py", "-v"]],
             reader=reader_required_unittest(tuple(
                 f"BastilleCoronalBackground.test_{name}" for name in (
                     "wso_phase_and_longitude", "ephemeris_wrap_and_single_light_time",
                     "wind_quality_mask_and_units", "radio_screen_and_unavailable_patch",
                     "level1_fits_scaling_and_blank", "polarizer_sequence_keeps_reception_clock",
                     "radio_density_floor_and_fast_threshold"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("bastille-coronal-pb-profile",
             "offline finite-disk Thomson response and calibrated radial density inversion",
             [["/usr/bin/python3", "-B",
               "srcSEP/test/event_2000_07_14/test_coronal_pb_profile.py", "-v"]],
             reader=reader_required_unittest(tuple(
                 f"CoronalPolarizedBrightness.test_{name}" for name in (
                     "absolute_uniform_disk_response", "limb_darkened_response_and_refinement",
                     "density_and_slope_recovery", "reject_nonphysical_input"))),
             long=True, runner="srcSEP/test/event_2000_07_14"),
        Step("material-background",
             "immutable material capabilities, explicit units/species/full derivatives, canonical reduced owner and rejection/rollback controls",
             [["python3","srcSEP/test/run_material_background_tests.py","--output-dir",str(out/'material-background')]],
             reader=reader_material_background(out/'material-background'), runner="srcSEP/test/run_material_background_tests.py"),
        Step("backend-admission",
             "existing core diagnostic equivalence and explicit unsupported material-backend rejection; no propagation claim",
             [["python3","srcSEP/test/run_backend_admission_tests.py","--output-dir",str(out/'backend-admission')]],
             reader=reader_backend_admission(out/'backend-admission'), runner="srcSEP/test/run_backend_admission_tests.py"),
        Step("backend-admission-native",
             "all three standalone movers reject unsupported SWCME material transport before allocation on two real MPI ranks",
             [["python3","srcSEP/test/run_backend_admission_tests.py","--native","--amps","./amps","--output-dir",str(out/'backend-admission-native')]],
             reader=reader_backend_admission(out/'backend-admission-native',native=True), runner="srcSEP/test/run_backend_admission_tests.py --native"),
        Step("standalone-application-runner",
             "software controls require immutable complete launch plans, matching receipts, explicit preparation and complete error reports",
             [["python3", "-B", "srcSEP/test/test_standalone_application_runner.py"]],
             # A successful subset must not conceal a lost evidence/error-path
             # control. These software checks do not certify particle motion.
             reader=reader_required_unittest([
                 "ApplicationPlan.test_exact_complete_catalog",
                 "ApplicationPlan.test_missing_mover_rejects",
                 "ApplicationPlan.test_short_run_rejects",
                 "ApplicationPlan.test_changed_source_rejects",
                 "ApplicationPlan.test_foreign_receipt_rejects",
                 "ApplicationPlan.test_preflight_errors_preserve_all_movers",
                 "ApplicationPlan.test_paths_are_shell_quoted",
                 "ApplicationPlan.test_preparation_is_not_execution",
                 "ApplicationPlan.test_existing_application_evidence_is_immutable",
                 "ApplicationPlan.test_existing_backend_evidence_is_immutable",
                 "ApplicationPlan.test_malformed_backend_plan_reports_each_required_error"]),
             runner="srcSEP/test/test_standalone_application_runner.py"),
        Step("standalone-full-application",
             "all three production movers complete 400 fixed 300-s steps, material sampling output and independent signed-ledger checks",
             [["python3","srcSEP/test/run_standalone_application.py","--build-root",".","--output-dir",str(out/'standalone-full-application')]],
             reader=reader_standalone_application(out/'standalone-full-application'),
             runner="srcSEP/test/run_standalone_application.py",long=True),
        Step("standalone-core-integration",
             "reduced core state, material trajectories, finite SSE connectivity and three-solver numerical qualification",
             [["python3", "srcSEP/test/run_standalone_integration_tests.py", "--output-dir", str(out / "standalone-core-integration")]],
             reader=reader_standalone_integration(out / "standalone-core-integration"),
             runner="srcSEP/test/run_standalone_integration_tests.py"),
        Step("standalone-core-native",
             "actual native reduced material owner, finite SSE connectivity and three production movers; real MPI ranks 1 and 4",
             [["python3", "srcSEP/test/run_native_standalone_integration.py", "--build-root", ".", "--output-dir", str(out / "standalone-core-native")]],
             reader=reader_standalone_integration(out / "standalone-core-native", native=True),
             runner="srcSEP/test/run_native_standalone_integration.py"),
        Step("material-checkpoint-native",
             "real MPI 1/2/4/8 material sampling/topology restart and 1<->8 particle-history repartition; three production movers",
             [["python3","srcSEP/test/run_native_standalone_integration.py","--build-root",".",
               "--output-dir",str(out/"material-checkpoint-native"/"native"),"--ranks","1","2","4","8","--prepare-only"],
              ["python3","srcSEP/test/run_material_checkpoint_tests.py","--native-prepared",
               str(out/"material-checkpoint-native"/"native"/"prepared.json"),"--output",str(out/"material-checkpoint-native"/"campaign")]],
             reader=reader_material_checkpoint(out/"material-checkpoint-native"/"campaign"),
             runner="srcSEP/test/run_material_checkpoint_tests.py"),
        # Bounded software control of the identity gate that opens the Stage-7
        # campaign below: a generated build/main checkpoint source must equal
        # the checkout after removing only exact CheckMacro guard blocks. Each
        # control is required, so a missing or skipped case is an ERROR.
        Step("stage7-generated-source-identity",
             "Stage-7 build identity ignores only exact CheckMacro guard blocks; real CheckMacro.pl output and rejected edits",
             [["python3", "-B", "srcSEP/test/test_stage7_generated_source_identity.py"]],
             reader=reader_required_unittest([
                 "GeneratedSourceIdentity.test_real_checkmacro_output_recovers_each_checked_out_file",
                 "GeneratedSourceIdentity.test_indented_multi_macro_and_crlf_blocks_are_removed_exactly",
                 "GeneratedSourceIdentity.test_whitespace_or_code_change_outside_a_block_is_still_a_mismatch",
                 "GeneratedSourceIdentity.test_code_or_mismatched_macro_inside_markers_is_refused",
                 "GeneratedSourceIdentity.test_build_identity_rejects_marker_text_in_checked_out_source"]),
             runner="srcSEP/test/test_stage7_generated_source_identity.py"),
        Step("stage7-checkpoint-native",
             "material CP05 compatibility, isolated wave/codec assertions, and two-/four-thread fresh production restart; real MPI including eight ranks",
             [["python3","srcSEP/test/run_stage7_checkpoint_tests.py","--build-root",".",
               "--output",str(out/'stage7-checkpoint-native')]],
             reader=reader_stage7_checkpoint(out/'stage7-checkpoint-native'),
             runner="srcSEP/test/run_stage7_checkpoint_tests.py"),
        Step("rng-lifecycle",
             "persistent stochastic state: repeated mover calls, full normal "
             "cache/checkpoint restoration, and MFP event partitioning",
             [["make", "-C", "srcSEP", "test-rng-lifecycle-unit"]],
             reader=read_bracket_text,
             runner="srcSEP/test/run_rng_lifecycle_tests.sh",
             namespace="srcsep-registry"),
        Step("background-derivatives",
             "provider-defined radial/tensor velocity derivatives: steady "
             "expansion, curved-field strain, and invalid-input rejection",
             [["make", "-C", "srcSEP", "test-background-derivatives-unit"]],
             reader=read_bracket_text,
             runner="srcSEP/test/run_background_derivative_tests.sh",
             namespace="srcsep-registry"),
        Step("analytic-radial",
             "explicit translated-origin radial U and Cartesian tensor, atomic invalid-input rejection and geometry-only Parker construction",
             [["make", "-C", "srcSEP", "test-analytic-radial-background-unit"]],
             reader=reader_required_bracket_text(["ARB01", "ARB02", "ARB03", "ARB04", "ARB05", "ARB06"]),
             runner="srcSEP/test/run_analytic_radial_background_tests.sh",
             namespace="srcsep-registry"),
        Step("analytic-radial-native",
             "actual two-rank fixed analytic startup B/U/n history, translated configured generator, preserved imported list U and atomic native-history rejection",
             [["python3", "-B", "srcSEP/test/run_tests.py", "--amps", "./amps",
               "--group", "analytic-radial-native", "--mpi-np", "2",
               "--output-dir", str(out / "analytic-radial-native"), "--plot", "none"]],
             reader=reader_required_native_json(out / "analytic-radial-native" / "srcsep-tests.json",
                                               ["ARBN01", "ARBN02", "ARBN03", "ARBN04"]),
             runner="srcSEP/test/run_tests.py --group analytic-radial-native (isolated native cwd)",
             namespace="srcsep-registry"),
        Step("analytic-shock-epoch",
             "immutable explicit source-departure radius/speed with independent constant and linear-speed references; no native host qualification",
             [["make", "-C", "srcSEP", "test-analytic-shock-epoch-unit"]],
             reader=reader_required_bracket_text(["ASE01", "ASE02", "ASE03", "ASE04", "ASE05"]),
             runner="srcSEP/test/run_analytic_shock_epoch_tests.sh",
             namespace="srcsep-registry"),
        Step("host-step-native",
             "three fresh actual PIC/host processes with explicit controlled source fixture, one-step birth timing and completed analytic shock geometry",
             [["python3", "-B", "srcSEP/test/run_native_host_step_tests.py", "--amps", "./amps",
               "--fixture", "srcSEP/test/fixtures/host_step_smoke.json", "--mpi-ranks", "2",
               "--output", str(out / "host-step-native")]],
             reader=reader_native_host_step(out / "host-step-native" / "summary.json"),
             runner="srcSEP/test/run_native_host_step_tests.py (one fresh native process per mover)",
             namespace="srcsep-registry"),
        Step("coefficient-radius-native",
             "actual immutable translated-origin runtime input and read-only QLT1 radius/provenance consumer; imported unmapped radius rejects",
             [["python3", "-B", "srcSEP/test/run_native_coefficient_radius_tests.py", "--amps", "./amps",
               "--mpi-ranks", "2", "--output", str(out / "coefficient-radius-native")]],
             reader=reader_native_coefficient_radius(out / "coefficient-radius-native" / "summary.json"),
             runner="srcSEP/test/run_native_coefficient_radius_tests.py (tagged actual schema6 initialization)",
             namespace="srcsep-registry"),
        Step("coefficient-radius-library-native",
             "actual immutable configured parallel-diffusion input uses provider-owned translated heliocentric position; no invented imported coordinate frame",
             [["python3", "-B", "srcSEP/test/run_native_coefficient_radius_tests.py", "--amps", "./amps",
               "--case", "RADIUSN02", "--mpi-ranks", "2", "--output", str(out / "coefficient-radius-library-native")]],
             reader=reader_native_coefficient_radius(out / "coefficient-radius-library-native" / "summary.json", "RADIUSN02"),
             runner="srcSEP/test/run_native_coefficient_radius_tests.py --case RADIUSN02 (real parallel-diffusion input)",
             namespace="srcsep-registry"),
        Step("material-tube-kinematics",
             "controlled material deformation Cauchy induction, Nanson caps and geometric conservation references; no native material-grid publication",
             [["make", "-C", "srcSEP", "test-material-tube-kinematics-unit"]],
             reader=reader_required_bracket_text(["MTG01", "MTG02", "MTG03", "MTG04", "MTG05", "MTG06"]),
             runner="srcSEP/test/run_material_tube_kinematics_tests.sh",
             namespace="srcsep-registry"),
        Step("material-tube-native",
             "packaged native registry execution of six mathematical material-tube value contracts; no PIC material-grid integration claim",
             [["python3", "-B", "srcSEP/test/run_tests.py", "--amps", "./amps",
               "--group", "material-tube", "--mpi-np", "2",
               "--output-dir", str(out / "material-tube-native"), "--plot", "none"]],
             reader=reader_required_native_json(out / "material-tube-native" / "srcsep-tests.json",
                                               ["MTG01", "MTG02", "MTG03", "MTG04", "MTG05", "MTG06"]),
             runner="srcSEP/test/run_tests.py --group material-tube (value callbacks in native registry)",
             namespace="srcsep-registry"),
        Step("standard-batsrus-waves",
             "declared standard BATSRUS total-to-magnetic Alfven energy and B-directed branch view, with provenance and numerical rejection controls",
             [["make", "-C", "srcSEP", "test-standard-batsrus-wave-unit"]],
             reader=reader_required_bracket_text(["SBW01", "SBW02", "SBW03", "SBW04", "SBW05"]),
             runner="srcSEP/test/run_standard_batsrus_wave_tests.sh",
             namespace="srcsep-registry"),
        Step("standard-batsrus-waves-native",
             "controlled native two-wave buffers retain imported ownership and standard BATSRUS magnetic-energy contract; full SWMF provider/polarizations excluded",
             [["python3", "-B", "srcSEP/test/run_tests.py", "--amps", "./amps",
               "--group", "standard-batsrus-waves-native", "--mpi-np", "2",
               "--output-dir", str(out / "standard-batsrus-waves-native"), "--plot", "none"]],
             reader=reader_required_native_json(out / "standard-batsrus-waves-native" / "srcsep-tests.json",
                                               ["SBWN01", "SBWN02"]),
             runner="srcSEP/test/run_tests.py --group standard-batsrus-waves-native (controlled imported buffers)",
             namespace="srcsep-registry"),
        Step("wave-normalization",
             "magnetic energy density and integrated spectral-bin amplitude "
             "conversion, with independent coefficient normalization checks",
             [["make", "-C", "srcSEP", "test-wave-normalization-unit"]],
             reader=read_bracket_text,
             runner="srcSEP/test/run_wave_normalization_tests.sh",
             namespace="srcsep-registry"),
        Step("real-wave-normalization",
             "independent Lorentz/Kubo calibration of magnetic coefficient normalization",
             [["make", "-C", "srcSEP", "test-real-wave-normalization-unit"]],
             reader=read_bracket_text,
             runner="srcSEP/test/run_real_wave_normalization_tests.sh",
             namespace="srcsep-registry"),
        Step("polarized-wave-state",
             "four nonnegative directional/helicity spectra and finite-volume spectral grid contracts",
             [["make", "-C", "srcSEP", "test-polarized-wave-state-unit"]],
             reader=read_bracket_text,
             runner="srcSEP/test/run_polarized_wave_state_tests.sh",
             namespace="srcsep-registry"),
        Step("flux-tube-state",
             "explicit conserved magnetic-flux owner values, SI area normalization and atomic checkpoint codec rejection",
             [["make", "-C", "srcSEP", "test-flux-tube-state-unit"]],
             reader=reader_required_bracket_text(["FLCP01", "FLCP02", "FLCP03", "FLCP04"]),
             runner="srcSEP/test/run_flux_tube_state_tests.sh",
             namespace="srcsep-registry"),
        Step("polarized-wkb",
             "controlled ideal-MHD four-spectrum reservoirs, WKB/ALE work and ray transport, refinement and exact external-account arithmetic; no native publication",
             [["make", "-C", "srcSEP", "test-polarized-wkb-unit"]],
             reader=reader_required_bracket_text(["WKB01", "WKB02", "WKB03", "WKB04", "WKB05", "WKB06", "WKB07", "WKB08"]),
             runner="srcSEP/test/run_polarized_wkb_tests.sh",
             namespace="srcsep-registry"),
        Step("maxwell-juttner-flux",
             "relativistic full-particle material-plane flux normalization, sampled phase and staged six-draw RNG; native guiding-center source bridge excluded",
             [["make", "-C", "srcSEP", "test-maxwell-juttner-flux-unit"]],
             reader=reader_required_bracket_text(["MJ01", "MJ02", "MJ03", "MJ04", "MJ05", "MJ06"]),
             runner="srcSEP/test/run_maxwell_juttner_flux_tests.sh",
             namespace="srcsep-registry"),
        Step("polarized-wave-native",
             "actual two-rank native four-spectrum moment, publication and restore checks with explicitly registered spectral storage",
             # Reuse the native runner's owned cwd and absolute path adapter.
             # Launching amps directly from the orchestrator's AMPS_ROOT would
             # otherwise share PIC PT/mesh caches with unrelated campaigns.
             [["python3", "-B", "srcSEP/test/run_tests.py", "--amps", "./amps",
               "--group", "polarized-wave-native", "--mpi-np", "2",
               "--output-dir", str(out / "polarized-wave-native"), "--plot", "none", "--",
               "--shock-model", "swcme1d",
               "--turbulence-model", "wave-number-resolved",
               "--turbulence-source", "self-consistent-spectral",
               "--coupling", "off", "--cascade", "off", "--reflection", "off"]],
             reader=reader_required_native_json(out / "polarized-wave-native" / "srcsep-tests.json",
                                               ["PNW01", "PNW02", "PNW03", "PNW04"]),
             runner="amps --test-group polarized-wave-native (spectral configuration)",
             namespace="srcsep-registry"),
        Step("birth-window",
             "exact positive source birth remainder, staged first movement, immutable interval and adaptive terminal-step contracts",
             [["make", "-C", "srcSEP", "test-birth-window-unit"]],
             reader=read_bracket_text,
             runner="srcSEP/test/run_birth_window_tests.sh",
             namespace="srcsep-registry"),
        Step("birth-window-native",
             "actual two-rank fixed-startup Birth operator/control groups, source-window migration, genuine reduced checkpoint refusal and exact seed provenance",
             [["python3", "-B", "srcSEP/test/run_tests.py", "--amps", "./amps",
               "--group", "birth-window-native", "--mpi-np", "2",
               "--output-dir", str(out / "birth-window-native"), "--plot", "none"]],
             reader=reader_required_native_json(out / "birth-window-native" / "srcsep-tests.json",
                                               ["BIRTHN01", "BIRTHN02", "BIRTHN03", "BIRTHN04", "BIRTHN05", "BIRTHN06"]),
             runner="srcSEP/test/run_tests.py --group birth-window-native (complete fixed-step role groups; all six native IDs required)",
             namespace="srcsep-registry"),
        Step("warm-parallel-study",
             "independent validation-only parallel Maxwellian dispersion: Landau contour, cold/MHD limits, uncertainty and winding negative controls",
             [["make", "-C", "srcSEP", "test-warm-parallel-study-unit"]],
             reader=read_unittest,
             runner="srcSEP/test/run_warm_parallel_study_tests.sh",
             namespace="srcsep-warm-parallel-mathematics"),
        Step("finite-amplitude-study",
             "sixteen bounded real-Lorentz mathematical/provenance tests; no broad finite-amplitude scan or production-domain recommendation",
             [["make", "-C", "srcSEP", "test-finite-amplitude-study-unit"]],
             reader=reader_required_unittest([
                 "LorentzReferences.test_uniform_field_exact_gyro_and_fourth_order",
                 "LorentzReferences.test_analytic_force_integral_resonance_and_wrong_helicity",
                 "LorentzReferences.test_weak_full_orbit_recovers_finite_time_linear_response",
                 "LorentzReferences.test_finite_amplitude_dop853_and_exact_energy_momentum_invariant",
                 "LorentzReferences.test_phase_and_mode_quadrature_are_separate_ensembles",
                 "LorentzReferences.test_gap_has_no_k_floor_or_implicit_bridge",
                 "LorentzReferences.test_decimal_underflow_rejects_without_zero_substitution",
                 "LorentzReferences.test_both_branches_charges_and_helicities",
                 "LorentzReferences.test_zero_momentum_pitch_is_unresolved_without_normalization",
                 "ProtocolChecks.test_prepare_is_explicit_and_archived_replay_is_portable",
                 "ProtocolChecks.test_tampered_source_and_coordinates_reject",
                 "ProtocolChecks.test_unknown_physics_and_nonaligned_observation_grid_reject",
                 "ProtocolChecks.test_resource_failure_preserves_complete_unresolved_coverage",
                 "ProtocolChecks.test_nonzero_analytic_response_underflow_stays_unresolved",
                 "ProtocolChecks.test_archived_plot_and_coordinate_binding",
                 "ProtocolChecks.test_plot_positive_underflow_rejects"]),
             runner="srcSEP/test/run_finite_amplitude_study_tests.sh (bounded unittest protocol)",
             namespace="srcsep-finite-amplitude-mathematics"),
        Step("native-cli-campaign",
             "native two-rank CLI infrastructure: actual seeds, repeats, independent writers and collective failure controls",
             [["python3", "srcSEP/test/run_native_cli_campaign_tests.py", "--amps", "./amps",
               "--output", str(out / "native-cli-campaign")]],
             reader=reader_native_cli_campaign(out / "native-cli-campaign" / "summary.json"),
             runner="srcSEP/test/run_native_cli_campaign_tests.py",
             namespace="srcsep-cli-infrastructure"),
        Step("production-cli-compatibility",
             "native applied production globals plus fresh help/errors and limited coupled callsite ownership; production/SWMF gates remain explicit",
             [["python3", "srcSEP/test/run_native_production_cli_tests.py", "--amps", "./amps",
               "--output", str(out / "production-cli-compatibility")]],
             reader=reader_native_cli_campaign(out / "production-cli-compatibility" / "summary.json",
                                               "srcsep-production-cli-compatibility-v1",
                                               tuple(f"PCLISC{i:02d}" for i in range(1, 4))),
             runner="srcSEP/test/run_native_production_cli_tests.py",
             namespace="srcsep-registry"),
        Step("population-native",
             "actual PIC field-line exact splitting, lineage/RNG lifecycle, "
             "and byte-exact migration clone preservation",
             [["python3", "srcSEP/test/run_tests.py", "--amps", "./amps",
               "--group", "population-native", "--output-dir",
               str(out / "population-native")]],
             reader=reader_srcsep_run_tests(out / "population-native"),
             runner="srcSEP/test/run_tests.py", namespace="srcsep-registry"),
        Step("conservative-resampling",
             "positive weight resampling with relativistic and pitch moments, "
             "conditional unbiasedness and dimensional SI rejection controls",
             [["make", "-C", "srcSEP", "test-conservation-resampling-unit"]],
             reader=read_bracket_text,
             runner="srcSEP/test/run_conservation_resampling_tests.sh",
             namespace="srcsep-registry"),
        Step("resonant-collision",
             "polarized finite-band joint collision kernel: wave-frame "
             "invariant, conservative diffusion and event-clock refinement",
             [["make", "-C", "srcSEP", "test-resonant-collision-unit"]],
             reader=read_bracket_text,
             runner="srcSEP/test/run_resonant_collision_tests.sh",
             namespace="srcsep-registry"),
        Step("finite-wave-energy",
             "stopped references, constrained one-particle jumps and shared "
             "cell scheduling checks in strict and ASan/UBSan builds",
             [["make", "-C", "srcSEP", "test-finite-wave-energy-unit"]],
             reader=reader_finite_wave_reports(finite_wave_layout),
             runner="srcSEP/test/run_finite_wave_energy_tests.sh",
             namespace="srcsep-registry",
             env={"SRCSEP_REPORT_DIR": str(out / "finite-wave-energy")}),
        Step("finite-wave-energy-extended",
             "FWE22 finite-weight convergence with frozen independent W1 evidence",
             [["make", "-C", "srcSEP", "test-finite-wave-energy-extended"]],
             reader=reader_finite_wave_reports({
                 "extended-strict": ("FWE22",), "extended-sanitized": ("FWE22",),
             }, extended_fail_fast=True),
             runner="srcSEP/test/run_finite_wave_energy_tests.sh",
             namespace="srcsep-registry", long=True, extended=True,
             env={"SRCSEP_REPORT_DIR": str(out / "finite-wave-energy-extended")}),
        Step("frozen-collision-transaction",
             "prepare-only frozen-wave accepted proposal batching, canonical provenance, nonnegative magnetic budgets and total/roundoff ledgers; no PIC commit or coupled-CTMC claim",
             [["make", "-C", "srcSEP", "test-frozen-collision-transaction-unit"]],
             reader=read_bracket_text,
             runner="srcSEP/test/run_frozen_collision_transaction_tests.sh",
             namespace="srcsep-registry"),
        # Track A/B stage campaigns (SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md
        # section 2: every stage adds its executed tests here or to the long
        # routine before it closes). Source-level checks need no executable.
        *stage_source_steps(out),
        # CP05C01--05 now require explicit material startup data. Their full
        # native coverage is owned by stage7-checkpoint-native above, together
        # with the isolated operator assertions that the old fixed-line group
        # combined with particle transport. Do not launch a second bare group:
        # missing material ownership is correctly an initialization ERROR.
        Step("fresh-process-checkpoint",
             "paired two-rank material write/fresh-resume API roles, unchanged linked executable and byte-exact final continuation; prescribed reduced-front transport",
             # Each child role creates its own private PIC working directory.
             # The runner exchanges only named checkpoint artifacts, and its
             # reader rechecks the retained child reports and final bytes.
             [["python3", "-B", "srcSEP/test/run_fresh_process_checkpoint_tests.py",
               "--amps", "./amps", "--mpi-ranks", "2",
               "--output", str(out / "fresh-process-checkpoint")]],
             reader=reader_fresh_process_checkpoint(out / "fresh-process-checkpoint" / "summary.json"),
             runner="srcSEP/test/run_fresh_process_checkpoint_tests.py",
             namespace="srcsep-registry"),
        Step("source-native",
             "typed unsupported-source preflight and actual native field-line "
             "birth lifecycle/geometry invariants",
             [["python3", "srcSEP/test/run_tests.py", "--amps", "./amps",
               "--group", "source-native", "--output-dir",
               str(out / "source-native")]],
             reader=reader_srcsep_run_tests(out / "source-native"),
             runner="srcSEP/test/run_tests.py", namespace="srcsep-registry"),
        # Native B6-B9 matrices. Their B<N>N01 descriptors are Extended and
        # need these runners' fixtures: run-tests below reports them as SKIP.
        *stage_native_steps(out),
        # FWE22, FWE26, FWE27 and FWE30 are scheduled qualification ensembles. Their
        # same-build predecessors, frozen inputs and full stochastic sample
        # sizes are supplied by the long-job runners. run_tests.py refuses
        # to exclude a Routine ID, so this cannot drop a nightly gate.
        Step("run-tests",
             "srcSEP/test/run_tests.py --all against the new executable: every "
             "test in the linked registry plus the CV/IV/XM/OV/EV validation "
             "cases, each in an isolated process (does not rebuild AMPS); "
             "FWE22, FWE26, FWE27 and FWE30 run as long qualification jobs",
             [["python3", "srcSEP/test/run_tests.py", "--amps", "./amps", "--all",
               "--exclude", "FWE22", "--exclude", "FWE26", "--exclude", "FWE27",
               "--exclude", "FWE30", *registry_selection, "--output-dir", str(run_tests)]],
             reader=reader_srcsep_run_tests(run_tests),
             runner="srcSEP/test/run_tests.py", namespace="srcsep-registry"),
        Step("pd-mover",
             "parallel-diffusion / mover runner: library PD13-*, PDB01-PDB05, "
             "CLI01-CLI06, COEF01-COEF06",
             [["python3", "srcSEP/test/run_parallel_diffusion_mover_tests.py",
               "--json", str(pd_json)]],
             reader=reader_pd_mover(pd_json,
                                    "srcSEP/test/run_parallel_diffusion_mover_tests.py",
                                    {"library": "parallel-diffusion-library"}),
             runner="srcSEP/test/run_parallel_diffusion_mover_tests.py"),
        amps_input_step(),
        # Weekly long routine only (runners.long.json, --only): six extra
        # native builds for compiled defects and the OpenMP worker layouts.
        legacy_native_controls_step(out),
        Step("a5-g4-native-weekly", "FWE27 full ensembles and controls on one and two MPI ranks",
             [["python3", "-B", "srcSEP/test/run_fwe27_weekly_native.py", "--amps", "./amps",
               "--build-revision", source_revision(),
               "--source", str(out / "a5-g4-chronology"), "--output", str(out / "a5-g4-native-weekly")]],
             reader=reader_required_verdict_lines((
                 ("A5:g4-native-replay", r"FWE27: 22 scientific CSVs identical across 5 rank/build outputs$", 1),)),
             runner="srcSEP/test/run_fwe27_weekly_native.py", long=True, extended=True),
        b9_weekly_feedback_step(out),
        b9_reduced_weekly_step(out),
        b11_weekly_step(out),
        b12_weekly_reference_step(out),
        b12_readiness_step(out, "weekly", source_revision()),
        b12_slab_demo_step(out, smoke=True),
        b12_slab_demo_step(out, smoke=False),
        Step("orchestrator-selftest",
             "self-test of this orchestrator's result readers and log extraction",
             [["python3", SELFTEST]], reader=read_unittest, runner=SELFTEST),
    ]


def srcsep3d_steps(out: Path, args: argparse.Namespace) -> List[Step]:
    """srcSEP3D: steps from srcSEP3D/LOG.md.  New srcSEP3D test procedures
    must be added here (with a reader) when developed."""
    ranks = str(args.ranks)
    large = str(args.ranks_large)
    stage1 = "srcsep3d-registry"   # stage-1 tests are run by several steps
    pd_json = out / "pd-mover.json"
    coronal = AMPS_ROOT / "src/models/sep_coronal_cme/build/test-results/results.json"

    def native(name: str, description: str, nranks: str, test_args: List[str],
               long: bool = False) -> Step:
        report = out / name / "native.json"
        return Step(name, description,
                    [["mpiexec", "-n", nranks, "./amps", *test_args,
                      "--expect-mpi-ranks", nranks, "--test-json", str(report),
                      "--artifact-directory", str(out / name / "artifacts")]],
                    reader=reader_native_json(report), runner="./amps (native)",
                    long=long, make_dirs=[out / name])

    def init(name: str, deck: str) -> Step:
        return Step(name, f"initialization-only run of {deck} ({large} ranks); "
                    "writes the mesh/Parker-line preview products",
                    [["mpiexec", "-n", large, "./amps", "--input", deck,
                      "--initialization-only", "--initialization-output-dir",
                      str(out / name)]], kind="check", runner="./amps (native)")

    return [
        build_step("sep3d"),
        # SWCME is not ready (user decision 2026-10-12): every
        # '#begin physics: swcme' stops srcSEP3D with a typed diagnosis.  The
        # steps that ran the SWCME decks -- init-full, init-tube, sccm3d,
        # sep-corona-suite, coupled-runner, swcme-coupled (their native
        # SCCM3D/RSH gates need the SWCME shock stage) -- are replaced by this
        # rejection check until the model is released; the init()/native()
        # helpers above remain for their reinstatement.
        Step("swcme-not-ready",
             "check_swcme_not_ready.py: every SWCME example deck stops at its "
             "physics: swcme line with 'the SWCME model is not ready yet to "
             "be used' (initialization-only, 1 rank)",
             [["python3", "srcSEP3D/test/check_swcme_not_ready.py", "--amps",
               "./amps", "--output-dir", str(out / "swcme-not-ready")]],
             reader=read_bracket_text,
             runner="srcSEP3D/test/check_swcme_not_ready.py"),
        Step("run-tests-all",
             "srcSEP3D/test/run_tests.py --all: standalone, R0-R2, C01-C05, "
             "M/B/T/P/A/O/V and production-build tests (rebuilds only test/stage1)",
             [["python3", "srcSEP3D/test/run_tests.py", "--all", "--amps-source", ".",
               "--make-config", "Makefile.conf", "--rebuild",
               "--output-dir", str(out / "run-tests-all")]],
             env={"MAKEFLAGS": "-j16"},
             reader=reader_srcsep3d_run_tests(out / "run-tests-all"),
             runner="srcSEP3D/test/run_tests.py", namespace=stage1),
        Step("pd-mover",
             "parallel-diffusion / mover runner --all: library PD13-*, CFG3D17, "
             "R3D01, BLDL3D05, full stage-1 suite",
             [["python3", "srcSEP3D/test/run_parallel_diffusion_mover_tests.py",
               "--all", "--json", str(pd_json)]],
             reader=reader_pd_mover(
                 pd_json, "srcSEP3D/test/run_parallel_diffusion_mover_tests.py",
                 {"library": "parallel-diffusion-library", "stage1": stage1,
                  "stage1-all": stage1, "bldl3d05": stage1}),
             runner="srcSEP3D/test/run_parallel_diffusion_mover_tests.py"),
        Step("reduced-front",
             "run_reduced_shock_front.py: reduced shock-front shared, portable "
             "and native tests (uses this build; no --rebuild-native)",
             [["python3", "srcSEP3D/test/run_reduced_shock_front.py", "--amps", "./amps",
               "--output-dir", str(out / "reduced-front")]],
             reader=reader_reduced_front(out / "reduced-front"),
             runner="srcSEP3D/test/run_reduced_shock_front.py", long=True),
        Step("positive-shock",
             "validate_positive_shock_example.py (~13 min): 1-/4-rank positive "
             "1-AU reduced-front qualification",
             [["python3", "srcSEP3D/test/validate_positive_shock_example.py",
               "--amps", "./amps", "--output-root", str(out / "positive-shock")]],
             reader=reader_positive_shock(out / "positive-shock"),
             runner="srcSEP3D/test/validate_positive_shock_example.py", long=True),
        Step("point-sampling",
             "run_point_sampling_native.py: AMPS-synchronized point sampling "
             "(sampling: points) on 1 and 4 ranks -- file index/sampling "
             "length sync, fluence, cells.csv density cross-check, rank "
             "agreement (PSN01-PSN06)",
             [["python3", "srcSEP3D/test/run_point_sampling_native.py",
               "--amps", "./amps", "--output-dir", str(out / "point-sampling")]],
             reader=read_bracket_text,
             runner="srcSEP3D/test/run_point_sampling_native.py", long=True),
        Step("pitch-angle-native",
             "run_pitch_angle_native.py: focused-diffusion mover with the "
             "pitch-angle library on 1 and 4 ranks (model installed, zero mover "
             "failures, rank-independent ledger, start-up refusals; PAN01-PAN06)",
             [["python3", "srcSEP3D/test/run_pitch_angle_native.py",
               "--amps", "./amps", "--output-dir", str(out / "pitch-angle-native")]],
             reader=read_bracket_text,
             runner="srcSEP3D/test/run_pitch_angle_native.py", long=True),
        Step("pitch-angle-library",
             "pitch_angle_diffusion/run_all_tests.py: pitch-angle library unit "
             "tests (PAD01-PAD12), independent references (PAR01-PAR11) and the "
             "statistical acceptance campaign (AP-*; reused when the acceptance "
             "binary is unchanged; otherwise ~2.3 h on 16 idle cores, 4 h and "
             "more on a shared node)",
             [["python3", "src/models/sep_common/pitch_angle_diffusion/run_all_tests.py",
               "--json", str(out / "pitch-angle-library.json")]],
             reader=read_bracket_text,
             runner="src/models/sep_common/pitch_angle_diffusion/run_all_tests.py",
             long=True),
        Step("pitch-angle-nightly",
             "pitch_angle_diffusion/run_all_tests.py --nightly-acceptance: the "
             "library unit tests (PAD01-PAD12), independent references "
             "(PAR01-PAR11) and the campaign's nightly regression tier (10 AP-* "
             "cases of the released kernel/step pairs, 1/8 particles, ~7 min on 8 "
             "threads); the full campaign is the [long] step pitch-angle-library",
             [["python3", "src/models/sep_common/pitch_angle_diffusion/run_all_tests.py",
               "--nightly-acceptance", "--threads", "8",
               "--json", str(out / "pitch-angle-nightly.json")]],
             reader=read_bracket_text,
             runner="src/models/sep_common/pitch_angle_diffusion/run_all_tests.py"),
        Step("viewer-tests", "test_shock_front_viewer.py unit tests (no AMPS run)",
             [["python3", "srcSEP3D/test/test_shock_front_viewer.py"]],
             reader=read_unittest, runner="srcSEP3D/test/test_shock_front_viewer.py"),
        Step("corona-swcme",
             "make -i -C src/models/sep_corona_swcme test: shared Corona-SWCME "
             "model tests incl. BG3D-4 (UNQUALIFIED; its FAIL is expected "
             "evidence); -i runs every test binary of the recipe even after "
             "one fails, and the reader attributes failures per binary",
             [["make", "-i", "-C", "src/models/sep_corona_swcme", "-j16", "test"]],
             reader=reader_make_recipe(r"^build/(test_\w+)$"),
             runner="src/models/sep_corona_swcme make test",
             # test_bg3d4_piston_refinement alone runs longer than 10 minutes.
             long=True),
        Step("coronal-cme",
             "make -C src/models/sep_coronal_cme test: coronal-CME regression",
             [["make", "-C", "src/models/sep_coronal_cme", "-j16", "test"]],
             reader=reader_coronal_cme(coronal),
             runner="src/models/sep_coronal_cme make test"),
        amps_input_step(),
        Step("orchestrator-selftest",
             "self-test of this orchestrator's result readers and log extraction",
             [["python3", SELFTEST]], reader=read_unittest, runner=SELFTEST),
    ]


APPS = {
    "srcsep": ("srcSEP", srcsep_steps),
    "srcsep3d": ("srcSEP3D", srcsep3d_steps),
}


# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------

class Console:
    """Terminal output that is also appended to the run log."""

    def __init__(self, run_log: Optional[Path]):
        self.stream = None
        if run_log is not None:
            run_log.parent.mkdir(parents=True, exist_ok=True)
            self.stream = run_log.open("a", encoding="utf-8")

    def write(self, text: str) -> None:
        sys.stdout.write(text)
        sys.stdout.flush()
        if self.stream:
            self.stream.write(text)
            self.stream.flush()

    def line(self, text: str = "") -> None:
        self.write(text + "\n")


def run_command(argv: List[str], log: TextIO, console: Console, stream: bool,
                env: Dict[str, str]) -> int:
    """Run one command from the AMPS root; its stdout+stderr go to the step
    log and, with --stream, live to the console (and so the run log)."""
    log.write(f"$ {shlex.join(argv)}\n")
    log.flush()
    environment = dict(os.environ, **env)
    try:
        process = subprocess.Popen(argv, cwd=str(AMPS_ROOT), env=environment,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                   universal_newlines=True, errors="replace", bufsize=1)
    except OSError as error:
        log.write(f"cannot start command: {error}\n")
        return 127
    assert process.stdout is not None
    # "with process" closes the pipe and reaps the child on every path.
    with process:
        try:
            for text in process.stdout:
                log.write(text)
                if stream:
                    console.write(text)
            return process.wait()
        except KeyboardInterrupt:
            process.terminate()
            raise


def execute(step: Step, index: int, out: Path, console: Console,
            args: argparse.Namespace) -> StepRun:
    """Run one step, then read its results (see module docstring)."""
    log_path = out / f"{index:02d}-{step.name}.log"
    console.line(f"==> [{step.name}] " + " && ".join(shlex.join(c) for c in step.commands))
    for directory in step.make_dirs:
        directory.mkdir(parents=True, exist_ok=True)
    started_wall, started = time.monotonic(), time.time()
    code = 0
    with log_path.open("w", encoding="utf-8") as log:
        if step.pre is not None:
            code = step.pre(log)
            if args.stream:
                console.write(log_path.read_text(encoding="utf-8", errors="replace"))
        for argv in step.commands:
            if code != 0:
                break
            code = run_command(argv, log, console, args.stream, step.env)
            log.write(f"[exit {code}]\n")
    seconds = time.monotonic() - started_wall
    ctx = StepContext(step, out, log_path, code, started,
                      out / "failed-tests" / step.name)
    if step.kind == "check":
        records = read_check(ctx)
    else:
        try:
            records = step.reader(ctx) if step.reader else read_check(ctx)
        except ResultsUnavailable as error:
            records = [ctx.record(f"{step.name}:results-unavailable", "ERROR",
                                  f"{error}; exit code {code}")]
        if code != 0 and not any(r.status in ("FAIL", "ERROR") for r in records):
            records.append(ctx.record(
                f"{step.name}:exit-status", "ERROR",
                f"step exited {code} but its report shows no failing test"))
    failed = any(r.status in ("FAIL", "ERROR") for r in records)
    run = StepRun(step, "FAIL" if failed else "PASS", code, seconds,
                  str(log_path), records)
    totals = count(records)
    if step.kind == "check":
        console.line(f"    {run.status} ({seconds:.0f}s)  log: {log_path}")
    else:
        console.line(f"    {run.status} ({seconds:.0f}s) tests={totals['TOTAL']} "
                     f"pass={totals['PASS']} fail={totals['FAIL']} "
                     f"skip={totals['SKIP']} error={totals['ERROR']}  log: {log_path}")
    return run


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------

def failure_lines(record: TestRecord) -> List[str]:
    """Plain-text entry for one failed test (used on screen and in files)."""
    location = record.log + (f":{record.line}" if record.line else "")
    lines = [f"  {record.status:<5}  {record.test_id}",
             f"         runner:  {record.runner} [step {record.step}]",
             f"         message: {record.message or '(none)'}",
             f"         log:     {location or '(none)'}"]
    for item in record.evidence[:3]:
        lines.append(f"         report:  {item}")
    return lines


def summarize(app_label: str, runs: List[StepRun], console: Console, out: Path,
              args: argparse.Namespace, started_utc: str) -> int:
    """Print and write the summary; return the process exit status."""
    tests = [r for run in runs for r in run.records if r.kind == "test"]
    checks = [r for run in runs for r in run.records if r.kind == "check"]
    executions = count(tests)
    unique = count(worst(tests).values())
    check_totals = count(checks)

    console.line()
    console.line(f"=== {app_label} run_all_test summary ===")
    console.line(f"  {'step':<22}{'result':<7}{'tests':>6}{'pass':>6}{'fail':>6}"
                 f"{'skip':>6}{'error':>7}{'time':>8}")
    for run in runs:
        if run.status in ("SKIP", "DRY"):
            reason = "--quick" if run.status == "SKIP" else "dry run"
            console.line(f"  {run.step.name:<22}{run.status:<7}  ({reason})")
            continue
        if run.step.kind == "check":
            console.line(f"  {run.step.name:<22}{run.status:<7}{'(check)':>6}"
                         f"{'':>31}{run.seconds:>7.0f}s")
            continue
        totals = count(run.records)
        console.line(f"  {run.step.name:<22}{run.status:<7}{totals['TOTAL']:>6}"
                     f"{totals['PASS']:>6}{totals['FAIL']:>6}{totals['SKIP']:>6}"
                     f"{totals['ERROR']:>7}{run.seconds:>7.0f}s")
    console.line()
    console.line(f"  test executions: total={executions['TOTAL']} "
                 f"pass={executions['PASS']} fail={executions['FAIL']} "
                 f"skip={executions['SKIP']} error={executions['ERROR']}")
    console.line(f"  unique tests:    total={unique['TOTAL']} pass={unique['PASS']} "
                 f"fail={unique['FAIL']} skip={unique['SKIP']} error={unique['ERROR']}")
    console.line(f"  checks:          total={check_totals['TOTAL']} "
                 f"pass={check_totals['PASS']} fail={check_totals['FAIL']}")

    failed = [r for r in checks + tests if r.status in ("FAIL", "ERROR")]
    text = [f"Failed tests and checks ({len(failed)}):"]
    for record in failed:
        text.extend(failure_lines(record))
    if not failed:
        text.append("  none")
    console.line()
    for line in text:
        console.line(line)
    if any(r.step == "build" and r.status != "PASS" for r in checks):
        console.line("NOTE: the native build failed; native steps used a stale or missing ./amps.")

    if not args.dry_run:
        (out / "failed_tests.txt").write_text("\n".join(text) + "\n", encoding="utf-8")
        report = {
            "schema": "sep-run-all-test-v1", "application": app_label,
            "amps_root": str(AMPS_ROOT), "started_utc": started_utc,
            "completed_utc": utc_stamp(), "output_dir": str(out),
            "counts": {"test_executions": executions, "unique_tests": unique,
                       "checks": check_totals},
            "steps": [{"name": run.step.name, "kind": run.step.kind,
                       "status": run.status, "exit_code": run.exit_code,
                       "seconds": round(run.seconds, 3), "log": run.log,
                       "commands": run.step.commands,
                       "counts": count(run.records)} for run in runs],
            "records": [asdict(r) for run in runs for r in run.records],
        }
        (out / "run_all_test.json").write_text(json.dumps(report, indent=2) + "\n",
                                               encoding="utf-8")
        console.line(f"\nreports: {out / 'run_all_test.json'}  {out / 'failed_tests.txt'}")
        if args.junit:
            write_junit(args.junit, app_label, runs)
            console.line(f"junit:   {args.junit}")
    return 1 if failed else 0


def write_junit(path: Path, app_label: str, runs: List[StepRun]) -> None:
    """Minimal JUnit XML: one testsuite per step, one testcase per record."""
    parts = [f'<?xml version="1.0" encoding="UTF-8"?>\n<testsuites name="{_xml_escape(app_label)}">']
    for run in runs:
        totals = count(run.records)
        parts.append(f'  <testsuite name="{_xml_escape(run.step.name)}" tests="{totals["TOTAL"]}" '
                     f'failures="{totals["FAIL"]}" errors="{totals["ERROR"]}" '
                     f'skipped="{totals["SKIP"]}" time="{run.seconds:.3f}">')
        for record in run.records:
            parts.append(f'    <testcase classname="{_xml_escape(record.runner)}" '
                         f'name="{_xml_escape(record.test_id)}">')
            detail = _xml_escape(f"{record.message} (log: {record.log})")
            if record.status == "FAIL":
                parts.append(f'      <failure message="{detail}"/>')
            elif record.status == "ERROR":
                parts.append(f'      <error message="{detail}"/>')
            elif record.status == "SKIP":
                parts.append("      <skipped/>")
            # A successful software diagnostic still carries its evidence
            # scope, including when an operator reads only the nightly XML.
            if record.message:
                parts.append(f"      <system-out>{detail}</system-out>")
            parts.append("    </testcase>")
        parts.append("  </testsuite>")
    parts.append("</testsuites>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(parts) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------

def make_parser(app: Optional[str]) -> argparse.ArgumentParser:
    epilog = ""
    if app:
        label, factory = APPS[app]
        placeholder = argparse.Namespace(ranks="$SEP3D_TEST_RANKS",
                                         ranks_large="$SEP3D_TEST_RANKS_LARGE")
        steps = factory(Path("OUTPUT_DIR"), placeholder)
        epilog = f"{label} steps (in order; [long] = skipped by --quick):\n" + "".join(
            f"  {s.name:<22}{'[long] ' if s.long else ''}{'[check] ' if s.kind == 'check' else ''}"
            f"{s.description}\n" for s in steps)
        epilog += ("\nNew tests must be added to this step table "
                   "(tools/sep_test_orchestrator.py) with a result reader.\n")
    parser = argparse.ArgumentParser(
        prog=f"{APPS[app][0]}/test/run_all_test.sh" if app else None,
        description=__doc__.split("\n\n")[0], epilog=epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--app", choices=sorted(APPS), required=app is None,
                        default=app, help=argparse.SUPPRESS if app else "application")
    parser.add_argument("--skip-build", action="store_true",
                        help="reuse the existing ./amps and build/ (must match the app)")
    parser.add_argument("--quick", action="store_true", help="skip [long] steps")
    parser.add_argument("--only", action="append", default=[], metavar="STEP",
                        help="run only this step (repeatable; see --list)")
    parser.add_argument("--nightly-selection", type=Path, metavar="FILE",
                        help="limit srcSEP to the recorded steps and linked case IDs in FILE")
    parser.add_argument("--list", action="store_true",
                        help="list the steps and their commands, then exit")
    parser.add_argument("--dry-run", action="store_true",
                        help="print the commands without running anything")
    parser.add_argument("--output-dir", type=Path,
                        help="logs and products (default: "
                             "test_output/run_all_test/<app>-<UTC time>)")
    parser.add_argument("--stream", action="store_true",
                        help="also show each step's complete output live")
    parser.add_argument("--log", type=Path, metavar="FILE",
                        help="run log of all terminal output "
                             "(default: OUTPUT_DIR/run_all_test.log)")
    parser.add_argument("--junit", type=Path, metavar="FILE",
                        help="also write JUnit XML")
    parser.add_argument("--ranks", type=int,
                        default=int(os.environ.get("SEP3D_TEST_RANKS", "4")),
                        help="MPI ranks for 4-rank cases (env SEP3D_TEST_RANKS)")
    parser.add_argument("--ranks-large", type=int,
                        default=int(os.environ.get("SEP3D_TEST_RANKS_LARGE", "10")),
                        help="MPI ranks for large cases (env SEP3D_TEST_RANKS_LARGE)")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    invoked = time.monotonic()
    argv = list(sys.argv[1:] if argv is None else argv)
    # Pre-scan --app so --help can describe that application's steps.
    app = None
    for index, item in enumerate(argv):
        if item.startswith("--app="):
            app = item.split("=", 1)[1]
        elif item == "--app" and index + 1 < len(argv):
            app = argv[index + 1]
    parser = make_parser(app if app in APPS else None)
    args = parser.parse_args(argv)
    if args.nightly_selection:
        if args.app != "srcsep":
            parser.error("--nightly-selection requires --app srcsep")
        args.nightly_selection = args.nightly_selection.expanduser().resolve()
    label, factory = APPS[args.app]
    started_utc = utc_stamp()
    out = (args.output_dir or AMPS_ROOT / "test_output" / "run_all_test"
           / f"{args.app}-{started_utc}").expanduser().resolve()
    steps = factory(out, args)
    if args.nightly_selection:
        # Check membership against the current step table so a renamed or
        # removed baseline step cannot silently reduce the nightly coverage.
        try:
            selection = read_json(args.nightly_selection)
        except ResultsUnavailable as error:
            parser.error(str(error))
        names = selection.get("steps") if isinstance(selection, dict) else None
        if (not isinstance(names, list) or not names
                or not all(isinstance(name, str) for name in names)
                or len(set(names)) != len(names)):
            parser.error(f"{args.nightly_selection}: expected a nonempty list of unique step names")
        missing = set(names) - {step.name for step in steps if not step.extended}
        if missing:
            parser.error(f"{args.nightly_selection}: unavailable nightly steps: {', '.join(sorted(missing))}")
        steps = [step for step in steps if step.name in names]
    known = {step.name for step in steps}
    unknown = [name for name in args.only if name not in known]
    if unknown:
        print(f"unknown step(s): {', '.join(unknown)}; known: {', '.join(sorted(known))}",
              file=sys.stderr)
        return 2
    if args.list:
        for step in steps:
            flags = (("[long] " if step.long else "")
                     + ("[extended] " if step.extended else "")
                     + ("[check] " if step.kind == "check" else ""))
            print(f"{step.name:<22}{flags}" + " && ".join(shlex.join(c) for c in step.commands))
        return 0

    selected = [s for s in steps if (s.name in args.only if args.only else not s.extended)]
    if args.skip_build:
        selected = [s for s in selected if s.name != "build"]
    console = Console(None if args.dry_run else
                      (args.log or out / "run_all_test.log").expanduser().resolve())
    if not args.dry_run:
        out.mkdir(parents=True, exist_ok=True)
    console.line(f"{label} run_all_test: AMPS root {AMPS_ROOT}")
    console.line(f"output: {out}")
    runs: List[StepRun] = []
    index = 0
    for step in selected:
        if step.long and args.quick:
            runs.append(StepRun(step, "SKIP", None, 0.0, ""))
            continue
        if args.dry_run:
            console.line(f"==> [{step.name}] "
                         + " && ".join(shlex.join(c) for c in step.commands))
            runs.append(StepRun(step, "DRY", None, 0.0, ""))
            continue
        index += 1
        if step.name == "b11-weekly-benchmark":
            step.env["SRCSEP_B11_INVOCATION_START"] = str(invoked)
        runs.append(execute(step, index, out, console, args))
    return summarize(label, runs, console, out, args, started_utc)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        print("\ninterrupted", file=sys.stderr)
        sys.exit(130)
