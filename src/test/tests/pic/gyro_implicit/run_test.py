#!/usr/bin/env python3
"""Compile and execute the guiding-centre implicit-response kernel tests (gate K1).

test_gc_implicit_response.cpp verifies the header-only production kernel
src/pic/gyro/gc_implicit_response.h (PHASE1_DESIGN.md sections 2 and 5, gate
K1) against independent oracles: a direct long-double evaluation of the
section 2.2 equations and its truncation-free Jacobian, the exact energy
identity, the closed-form relation to ECSIM's full-orbit alpha, analytic and
complex-step field geometry, the uniform-field limit, and the typed Status
contract.  The test translation unit and native/test_main.cpp are linked into
one private executable below work_dir; no AMPS configuration, generated header
or root build is touched.  The SHA-256 of the kernel header is recorded as a
metric so every result names the exact kernel it qualifies.
"""

from __future__ import annotations

import hashlib
import re
import sys
from pathlib import Path

TEST_ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(TEST_ROOT))
from lib.runner_support import (RunnerError,case,command,error_result, # noqa: E402
    load_context,main_guard,run_command,write_result)

EXPECTED_CASES=[
    "GYRO-IMPLICIT-JACOBIAN-FD-001",
    "GYRO-IMPLICIT-ENERGY-IDENTITY-001",
    "GYRO-IMPLICIT-ECSIM-ALPHA-001",
    "GYRO-IMPLICIT-GEOMETRY-ANALYTIC-001",
    "GYRO-IMPLICIT-UNIFORM-LIMIT-001",
    "GYRO-IMPLICIT-REJECT-FIELD-001",
    "GYRO-IMPLICIT-REJECT-ARGUMENT-001",
    "GYRO-IMPLICIT-REJECT-NONFINITE-INPUT-001",
    "GYRO-IMPLICIT-REJECT-NONFINITE-OUTPUT-001",
    "GYRO-IMPLICIT-EVALUATE-001",
]

KERNEL=Path("src")/"pic"/"gyro"/"gc_implicit_response.h"

def main() -> int:
    context=load_context("Test the guiding-centre implicit-response kernel")
    repo=Path(context["repo_root"]); work=Path(context["work_dir"])
    artifacts=Path(context["artifact_dir"])
    timeout=int(context["test"].get("timeout_seconds",120))
    requested=list(context["test"].get("selected_cases",
        context["test"].get("expected_cases",EXPECTED_CASES)))
    executable=work/"test_gc_implicit_response"
    try:
        # The complete ordered manifest registry must equal this adapter's, so
        # a deleted or reordered manifest/local case cannot hide behind a
        # selected subset.  Both checks are control-plane ERRORs.
        if context["test"].get("expected_cases",EXPECTED_CASES)!=EXPECTED_CASES:
            raise RunnerError("manifest registry differs from the adapter registry: {}".format(
                context["test"].get("expected_cases")))
        if (not requested or len(set(requested))!=len(requested) or
                any(value not in EXPECTED_CASES for value in requested)):
            raise RunnerError("invalid gyro implicit-response case selection: {}".format(requested))
        kernel_sha256=hashlib.sha256((repo/KERNEL).read_bytes()).hexdigest()
        compile_argv=command(context,"cxx")+[
            "-std=c++17","-O2","-Wall","-Wextra","-Wpedantic","-Werror",
            "-I",str(repo/"src"/"pic"/"gyro"),"-I",str(TEST_ROOT/"native"),
            str(TEST_ROOT/"native"/"test_main.cpp"),
            str(Path(__file__).with_name("test_gc_implicit_response.cpp")),
            "-o",str(executable)]
        built=run_command(compile_argv,repo,timeout=timeout)
        metrics={"kernel": str(KERNEL),"kernel_sha256": kernel_sha256,
                 "compile_argv": compile_argv}
        if built.returncode!=0:
            return write_result(context,"FAIL","gyro implicit-response fixture did not compile",
                cases=[case(value,"FAIL","compiler exit {}".format(built.returncode))
                       for value in requested],metrics=metrics)
        argv=[str(executable),"--order","normal"]
        for value in requested: argv.extend(["--case",value])
        run=run_command(argv,work,timeout=timeout)
        artifacts.mkdir(parents=True,exist_ok=True)
        transcript=artifacts/"gyro-implicit-output.txt"
        transcript.write_text("kernel {} sha256 {}\n{}".format(KERNEL,kernel_sha256,
            run.stdout or ""),encoding="utf-8")
        records=re.findall(r"^\[([A-Z0-9-]+)\]\s+(PASS|FAIL)\s*(.*)$",
                           run.stdout or "",flags=re.MULTILINE)
        observed=[value for value,_,_ in records]
        results=[]
        for value in requested:
            exact=[record for record in records if record[0]==value]
            results.append(case(value,exact[0][1] if len(exact)==1 else "FAIL",
                (exact[0][2] or "ok") if len(exact)==1 else
                "expected one exact record; observed {}".format(len(exact))))
        if observed!=requested or len(set(observed))!=len(observed):
            results[0]=case(results[0]["id"],"FAIL",
                "record contract violation: expected {} observed {}".format(
                    requested,observed))
        passed=run.returncode==0 and all(item["status"]=="PASS" for item in results)
        return write_result(context,"PASS" if passed else "FAIL",
            "{}/{} gyro implicit-response cases passed".format(
                sum(item["status"]=="PASS" for item in results),len(results)),
            cases=results,evidence=[str(transcript)],metrics=metrics)
    except Exception as error:
        return error_result(context,error)

if __name__=="__main__": main_guard(main)
