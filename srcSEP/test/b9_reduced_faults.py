"""B9 reduced-deck controls for rarely visited links and a mover-only rate error.

Only development-key timing cases are used here. All edits are made to a
private configured copy or to a temporary CSV, never to the nominal binary,
frozen prediction or published scientific readback.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time
from types import SimpleNamespace

from b11_benchmark_contract import digest
from b9_reduced_paths import EPS, link_radius
from run_b9_reduced import audit, audit_table, cases, check, launch, name, records
from run_b9_feedback_qualification import publish
import run_legacy_native_controls as native_build


def csv_controls(case, table, scratch):
    original = records(table)
    rows = []
    # Growth starts with every marker at the upper wall. Corrupt exactly
    # the bottom outgoing link at that occupancy, where a mean-work
    # observable would be particularly insensitive to a kernel defect.
    i = next(i for i,r in enumerate(original) if
             (r["n3"],r["node"],r["right"]) == ("4","0","1"))
    for column, replacement, assertion in (
            ("rate_per_s", str(float(original[i]["rate_per_s"])*1.01), "per-link rate"),
            ("bin", "39", "per-link payment bin")):
        data = [dict(r) for r in original]
        data[i][column] = replacement
        path = scratch/f"wrong-{column}.csv"
        with path.open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=original[0])
            writer.writeheader()
            writer.writerows(data)
        try:
            audit_table(path,case)
        except ArithmeticError as exc:
            check(assertion in str(exc), f"unexpected {column} rejection: {exc}")
            rows.append(dict(check=assertion, status="PASS", reason=str(exc), mutant_sha256=digest(path)))
        else:
            raise ArithmeticError(f"incorrect {column} passed the link gate")
    return rows


def execute(d):
    d = d.resolve(strict=True)
    start = time.monotonic()
    tree = d/"build-tree"
    nominal = tree/"amps"
    freeze = json.loads((d/"freeze.json").read_text())
    check(digest(nominal)==freeze["executable_sha256"], "wrong nominal binary")
    out = d/"reduced-faults"
    out.mkdir()
    c = next(iter(cases("pilot")))
    nominal_case = d/"pilot"/name("pilot",c)
    refs = json.loads((nominal_case/"prediction.json").read_text())
    table = "report/B11N01/replicate-0/b9-reduced-links-0.csv"
    rows = csv_controls(c,nominal_case/table,out)
    # A single late mark could lie inside the 64-key mean margin. Prove
    # the individual path has an independent veto on any extra mark.
    wrong = dict(refs,events=[*refs["events"],dict(refs["events"][-1])])
    try:
        audit(nominal_case,c,"pilot",wrong)
    except ArithmeticError as exc:
        check(str(exc)=="event count differs","path fault reached a different assertion")
        publish(out/"extra-mark.json",dict(status="PASS",assertion=str(exc),development_key=c[4]))
    else:
        raise ArithmeticError("single extra mark survived")
    # Send two otherwise identical malformed requests through the actual
    # process entry. A parse error, MPI failure, or unrelated assertion is
    # insufficient. There must be no particle/wave history on either run.
    original=(nominal_case/"request.txt").read_text().split()
    original_cmd=json.loads((nominal_case/"result.json").read_text())["command"]
    for index,value,label in ((-1,"0"*64,"unknown-fixture"),(4,"unsupported","unknown-role")):
        control=out/label
        control.mkdir()
        request=original.copy()
        request[index]=value
        requestfile=control/"request.txt"
        requestfile.write_text(" ".join(request)+"\n")
        cmd=original_cmd.copy()
        for flag,path in (("--test-input",requestfile),("--test-output",control/"report"),
                          ("--test-output-dir",control/"artifacts")):
            cmd[cmd.index(flag)+1]=str(path)
        tick=time.monotonic()
        with (control/"native.log").open("x") as log, tempfile.TemporaryDirectory(dir=control) as cwd:
            proc=subprocess.run(cmd,cwd=cwd,stdout=log,stderr=subprocess.STDOUT,timeout=120)
        rejected,=json.loads((control/"report/results.json").read_text())["results"]
        check(rejected["id"]=="B11N01" and rejected["status"] in ("FAIL","ERROR") and
              "requires an empty controlled analytic proton executable and a valid request" in rejected["message"]
              and proc.returncode!=0 and not list((control/"report").rglob("b11-clocks-*.csv")),
              f"unsupported native request admitted or failed at wrong guard: {label}")
        publish(control/"control.json",dict(status="PASS",assertion=rejected["message"],
                                            process_wall_s=time.monotonic()-tick))
    # The same Q is read by ExportReducedLinks and the mover, then only
    # the mover copy is perturbed AFTER its first-particle diagnostic.
    # This leaves both exported coefficients and the first-rate diagnostic
    # correct. Observed propensity at a realized mark must still fail.
    anchor = "    const auto stepped=E::Scatter(frame,mesh,rates,pitch,"
    change = "    for (auto& r : rates) { r.leftPerS *= 1.000001L; r.rightPerS *= 1.000001L; }\n"+anchor
    with tempfile.TemporaryDirectory(dir=d/"scratch") as tmp:
        workspace = Path(tmp)/"configured"
        native_build.ROOT = tree
        native_build.copy_workspace(workspace)
        native_build.edit_both_copies(workspace, "legacy_b9_exchange.cpp", anchor, change)
        with (out/"build.log").open("x") as build:
            subprocess.run(["make","-j6",f"PTDIR={workspace}",f"MYDIR={workspace}","amps"],
                           cwd=workspace,stdout=build,stderr=subprocess.STDOUT,check=True)
        mutant = workspace/"amps"
        check(digest(mutant)!=freeze["executable_sha256"],"mover mutant executable unchanged")
        args = SimpleNamespace(mpiexec="mpiexec",amps=mutant,timeout_s=120)
        result = launch(args,out,"pilot",c)
        check(result["status"]=="FAIL",f"mover perturbation returned {result['status']}")
        changed = out/name("pilot",c)
        audit_table(changed/table,c)
        check(digest(changed/table)==digest(nominal_case/table),"mover fault changed the rate export")
        actual = records(changed/"report/B11N01/replicate-0/b11-events-0.csv")
        reference = refs["events"][0]
        first = actual[0]
        check(int(first["id"])==90010+reference["marker"] and int(first["interval"])==reference["cut"]
              and int(first["reported_bin"])==reference["bin"],"wrong first mark for rate fault")
        field = "left" if reference["left"] else "right"
        expected = reference[field]
        measured = float(first[field+"_per_s"])
        check(abs(measured-expected)>link_radius(expected) and
              abs(measured/expected-1.000001)<64*EPS,"mover-only rate fault missed its named assertion")
        rows.append(dict(check="published-link-versus-actual-mark-rate",status="PASS",
                         expected_per_s=expected,observed_per_s=measured,radius_per_s=link_radius(expected),
                         development_key=c[4],nominal_table_sha256=digest(nominal_case/table),
                         mutant_table_sha256=digest(changed/table),mutant_sha256=digest(mutant),
                         mutant_source_sha256=digest(workspace/"srcSEP/legacy_b9_exchange.cpp"),
                         mutant_arm_status=result["status"],failure=result["reason"]))
    publish(out/"results.json",dict(results=rows, elapsed_s=time.monotonic()-start,
                                    executable_sha256=digest(nominal)))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign",type=Path,required=True)
    execute(parser.parse_args().campaign)
