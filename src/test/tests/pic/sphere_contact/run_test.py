#!/usr/bin/env python3
"""Compile and execute the segment/sphere contact kernel tests (finding F26, Phase 1c).

test_sphere_contact.cpp verifies the header-only production kernel
src/pic/pic_sphere_contact.h (PIC::SphereContact::FirstContact), which every
particle mover uses to decide a sphere interaction, against closed-form chord
geometry evaluated in long double: chords with both end points outside, grazing
chords on both sides of tangency, the entry point versus the radial projection
of an inside end point, outward motion from the surface, steps that start
inside, zero-length steps, misses, a lunar-radius scale case and the Invalid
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
    "PIC-SPHERE-CONTACT-CHORD-001",
    "PIC-SPHERE-CONTACT-GRAZING-001",
    "PIC-SPHERE-CONTACT-ENTRY-NOT-PROJECTION-001",
    "PIC-SPHERE-CONTACT-OUTWARD-001",
    "PIC-SPHERE-CONTACT-START-INSIDE-001",
    "PIC-SPHERE-CONTACT-NO-MOTION-001",
    "PIC-SPHERE-CONTACT-MISS-001",
    "PIC-SPHERE-CONTACT-SCALE-001",
    "PIC-SPHERE-CONTACT-INVALID-001",
]

KERNEL=Path("src")/"pic"/"pic_sphere_contact.h"

def main() -> int:
    context=load_context("Test the segment/sphere contact kernel")
    repo=Path(context["repo_root"]); work=Path(context["work_dir"])
    artifacts=Path(context["artifact_dir"])
    timeout=int(context["test"].get("timeout_seconds",120))
    requested=list(context["test"].get("selected_cases",
        context["test"].get("expected_cases",EXPECTED_CASES)))
    executable=work/"test_sphere_contact"
    try:
        # The complete ordered manifest registry must equal this adapter's, so
        # a deleted or reordered manifest/local case cannot hide behind a
        # selected subset.  Both checks are control-plane ERRORs.
        if context["test"].get("expected_cases",EXPECTED_CASES)!=EXPECTED_CASES:
            raise RunnerError("manifest registry differs from the adapter registry: {}".format(
                context["test"].get("expected_cases")))
        if (not requested or len(set(requested))!=len(requested) or
                any(value not in EXPECTED_CASES for value in requested)):
            raise RunnerError("invalid sphere-contact case selection: {}".format(requested))
        kernel_sha256=hashlib.sha256((repo/KERNEL).read_bytes()).hexdigest()
        compile_argv=command(context,"cxx")+[
            "-std=c++17","-O2","-Wall","-Wextra","-Wpedantic","-Werror",
            "-I",str(repo/"src"/"pic"),"-I",str(TEST_ROOT/"native"),
            str(TEST_ROOT/"native"/"test_main.cpp"),
            str(Path(__file__).with_name("test_sphere_contact.cpp")),
            "-o",str(executable)]
        built=run_command(compile_argv,repo,timeout=timeout)
        metrics={"kernel": str(KERNEL),"kernel_sha256": kernel_sha256,
                 "compile_argv": compile_argv}
        if built.returncode!=0:
            return write_result(context,"FAIL","sphere-contact fixture did not compile",
                cases=[case(value,"FAIL","compiler exit {}".format(built.returncode))
                       for value in requested],metrics=metrics)
        argv=[str(executable),"--order","normal"]
        for value in requested: argv.extend(["--case",value])
        run=run_command(argv,work,timeout=timeout)
        artifacts.mkdir(parents=True,exist_ok=True)
        transcript=artifacts/"sphere-contact-output.txt"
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
            "{}/{} sphere-contact cases passed".format(
                sum(item["status"]=="PASS" for item in results),len(results)),
            cases=results,evidence=[str(transcript)],metrics=metrics)
    except Exception as error:
        return error_result(context,error)

if __name__=="__main__": main_guard(main)
