#!/usr/bin/env python3
"""Cross-check all C++ FWE27 scores from the independent A5.7 simulator."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess

from check_a5_g4_manifest import audit_case

ROOT=Path(__file__).resolve().parents[1]
PHYSICS=ROOT/"validation/physics"

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary",type=Path)
    p.add_argument("samples",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    deck=json.loads((PHYSICS/"a5_g4_fixture.json").read_text())["fixtures"]
    law=json.loads((PHYSICS/"a5_g4_statistics_candidate.json").read_text())
    processor=subprocess.Popen([str(args.binary.resolve()),str(ROOT),str(args.output)],stdin=subprocess.PIPE,text=True)
    try:
        for family,name in enumerate(("G4","G4-2")):
            wp,wm=deck[name]["initial_plus_minus_magnetic_J"]
            for cuts in (2,4):
                path=args.samples/(("g4" if family==0 else "pair")+f"-{cuts}.csv")
                with path.open() as source:
                    for row in csv.DictReader(source):
                        # The simulator stores W_final/W_initial. The scoring
                        # API consumes each branch's *absolute* magnetic J.
                        values=(family,cuts,row["id"],row["events"],row["plus_events"],
                                float(row["plus_T"])*wp,float(row["minus_T"])*wm)
                        print(*values,file=processor.stdin)
        processor.stdin.close()
        if processor.wait()!=0: raise ValueError("C++ G4 scorer refused independent samples")
    finally:
        if processor.poll() is None:
            processor.kill()
            processor.wait()
    largest=0
    total=0
    for family,name in enumerate(("G4","G4-2")):
        for cuts in (2,4):
            case=law["cases"][f"{name}/K{cuts}"]
            path=args.samples/(("g4" if family==0 else "pair")+f"-{cuts}.csv")
            independent=audit_case(case,deck[name],path,law["replicas"])["checks"]
            with (args.output/f"FWE27-{name}-K{cuts}.csv").open() as f:
                rows=[r for r in csv.DictReader(f) if r["row"] in ("class","moment")]
            if len(rows)!=len(independent): raise ValueError("wrong number of scored coordinates")
            for actual,expected in zip(rows,independent):
                total+=1
                if actual["id"]!=expected["id"] or (actual["verdict"]=="PASS")!=expected["passed"]:
                    raise ValueError("C++ differs from independent class or verdict")
                difference=abs(float(actual["z"])-expected["z"])
                if not math.isfinite(difference) or difference>1e-9:
                    raise ValueError("C++ differs from independent standardized score")
                largest=max(largest,difference)
    if total!=90: raise ValueError("incomplete G4 family")
    print(f"PASS all 90 C++ scores vs independent simulator replay; max z difference {largest:.5g}")
if __name__=="__main__":main()
