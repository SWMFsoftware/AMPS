#!/usr/bin/env python3
"""Plant migration, rollback and half-open-cut defects in scratch source copies.

The science scorer, 256-bit default trajectory and independent A5.7 oracle
remain identical in every case. Require the named assertion, not merely a
nonzero exit or crash. Each mutated object replaces exactly one normal TU.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
from fwe29_expansion_mutations import FILES, CHRON, SRC, TEST, sha

ENGINE=SRC/"util/sep_finite_wave_a4_engine.cpp"
CUT="CUT"
X1="X1"
HI="for(double v:receipt->signedFaceMagneticJ[i+1][a])Add(2.L*v,l.externalJ,l);"
FAIL="auto done=Material(s,tr->endS,tr->endS,tr->endS,tr->second,probe);\n  if(!done.status.ok())return Reject(*tr,done);"
# A leak is staged only on the actual failure branch, even when the caller's
# outer image otherwise remains its pre-step image.
def leak(operation):
    return [(FAIL,FAIL.replace("if(!done.status.ok())return Reject(*tr,done);",
            "if(!done.status.ok()){"+operation+"return Reject(*tr,done);}"))]

MUTANTS={
  "K16-source-clock-at-destination":(ENGINE,X1,"fixed_destination/rate/0",[
    ("if (status.ok()) status = RerateClock(p,cutTimeS);",
     "if(status.ok() && p.arrivalNeedsPreparation && p.totalRatePerS>0){"
     "const auto scale=p.clock.ratePerS/p.totalRatePerS;for(auto& q:p.ratesPerS)q*=scale;"
     "p.totalRatePerS=p.clock.ratePerS;}\n      if (status.ok()) status = RerateClock(p,cutTimeS);")]),
  "migration-receipt-reversed":(CHRON,X1,"per-cell operand bound",[
    ("Add(m.CellAccountJ(i),l.migrationJ,l);","Add(-m.CellAccountJ(i),l.migrationJ,l);")]),
  "shared-face-missing-in-first-cell":(CHRON,X1,"per-cell operand bound",[
    (HI,HI.replace("Add(2.L*v", "Add(i+1<s.engines.size()?0:2.L*v"))]),
  "shared-face-reversed-in-first-cell":(CHRON,X1,"per-cell operand bound",[
    (HI,HI.replace("Add(2.L*v", "Add((i+1<s.engines.size()?-2.L:2.L)*v"))]),
  "duplicate-cross-cell-owner":(CHRON,X1,"driver admitted duplicate key",[
    ("auto keys=ValidateMigrationCells(s.engines);if(!keys.status.ok())return keys;","/* global ownership check omitted */")]),
  "ignore-arrival-and-departure":(ENGINE,X1,"identical numeric spectrum hid",[
    ("cell->departuresSinceRebase != 0 || !SamePhysics","!SamePhysics"),
    ("full = full || p.arrivalNeedsPreparation ||","full = full ||")]),
  "rollback-leaves-debited-bin":(CHRON,X1,"rejected transaction changed a budget limb",leak(
     "if(s.engines.size()==2)state->engines[1].budgets=s.engines[1].budgets;")),
  "rollback-leaves-event-index":(CHRON,X1,"rejected transaction changed an authoritative momentum",leak(
     "if(s.engines.size()==2)for(auto& old:state->engines[1].particles)for(const auto& staged:s.engines[1].particles)"
     "if(old.input.key==staged.input.key)old.eventIndex=staged.eventIndex;")),
  "closed-instead-of-half-open":(CHRON,CUT,"deadline equal to the cutoff fired",[
    ("p.clock.deadlineS<tr->endS&&","p.clock.deadlineS<=tr->endS&&"),
    ("p.clock.deadlineS==earliest&&p.input.key<key","p.clock.deadlineS==earliest&&(selected==s.engines.size()||p.input.key<key)"),
    ("A4::AdvanceBefore(&cell,tr->endS)","A4::Advance(&cell,tr->endS)")]),
  "missing-cut-due-normalization":(ENGINE,CUT,"half-open advance lost due normalization",[
    ("if (halfOpen && selected != NoIndex && deadline == cutoffS)","if (false && halfOpen && selected != NoIndex && deadline == cutoffS)")]),
}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("objects",type=Path,help="matching FWE31 objects against the current source tree")
    p.add_argument("output",type=Path,help="new directory")
    p.add_argument("--jobs",type=int,default=2)
    p.add_argument("--sanitized",action="store_true")
    a=p.parse_args()
    if a.jobs<1:p.error("jobs must be positive")
    out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    fixednames=("fwe31_x1","fwe31_exact_cuts","fwe31_image","sep_a5_chronology_x1_probe","sep_finite_wave_a5_simulator")
    fixed=[a.objects.resolve()/(s+".o") for s in fixednames]
    common={s:a.objects.resolve()/(s.stem+".o") for s in FILES}
    flags=[os.environ.get("CXX","c++"),"-std=c++11","-Wall","-Wextra","-Wpedantic","-Werror",
           "-I"+str(SRC.parent),"-I"+str(TEST),"-I"+str(SRC/"util")]
    flags+=(["-O1","-g","-fsanitize=address,undefined","-fno-sanitize-recover=all","-fno-omit-frame-pointer",
           "-fno-pie","-no-pie"] if a.sanitized else ["-O2"])
    env=dict(os.environ,ASAN_OPTIONS="detect_leaks=0:halt_on_error=1",UBSAN_OPTIONS="halt_on_error=1")
    def run(cmd,folder,check=True):
        with (folder/"commands.jsonl").open("a") as log:log.write(json.dumps([str(x) for x in cmd])+"\n")
        with (folder/"run.log").open("a") as log:
            return subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=check,env=env)
    driver=out/"main.cpp"
    driver.write_text("""#include "fwe31_cases.h"
#include <iostream>
#include <exception>
int main(int argc,char**argv){
 if(argc!=3)return 2;
 try{return std::string(argv[1])=="CUT"?RunFwe31ExactCuts(20261129,argv[2]):RunFwe31X1(20261129,argv[2]);}
 catch(const std::exception& e){std::cerr<<"FAIL "<<e.what()<<'\\n';return 1;}
}
""")
    obj=out/"main.o";run([*flags,"-c",driver,"-o",obj],out);fixed.append(obj)
    baseline=out/"baseline";baseline.mkdir()
    run([*flags,*fixed,*common.values(),"-o",baseline/"probe"],baseline)
    for m in (CUT,X1):run([baseline/"probe",m,baseline],baseline)
    def exercise(name):
        src,arm,detector,edits=MUTANTS[name]
        folder=out/name;folder.mkdir()
        body=src.read_text()
        for old,new in edits:
            required=2 if name=="closed-instead-of-half-open" and old.startswith("A4::AdvanceBefore") else 1
            if body.count(old)!=required:raise ValueError(f"{name} source anchor changed")
            body=body.replace(old,new)
        changed=folder/src.name;changed.write_text(body)
        exe=folder/"probe";run([*flags,changed,*fixed,*(o for s,o in common.items() if s!=src),"-o",exe],folder)
        ret=run([exe,arm,folder],folder,False)
        message=(folder/"run.log").read_text().splitlines()[-1]
        return dict(name=name,expected=detector,observed=message,
                    detected=ret.returncode==1 and message.startswith("FAIL ") and detector in message,
                    source_sha256=sha(src),mutant_sha256=sha(changed),binary_sha256=sha(exe))
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:rows=list(pool.map(exercise,MUTANTS))
    passed=all(r["detected"] for r in rows)
    (out/"result.json").write_text(json.dumps(dict(status="PASS" if passed else "FAIL",cases=rows,
        baseline_sha256=sha(baseline/"probe"),objects={o.name:sha(o) for o in [*fixed,*common.values()]}),
        indent=2)+"\n")
    for r in rows:print("PASS" if r["detected"] else "FAIL",r["name"],r["observed"])
    return 0 if passed else 1

if __name__=="__main__":raise SystemExit(main())
