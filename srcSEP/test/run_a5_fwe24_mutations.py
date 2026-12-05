#!/usr/bin/env python3
"""Plant FWE24 defects in isolated copies of the R numerical module.

Build the unchanged scorer separately and run its real public entry point.
Validate the detecting physics assertion for each defect. The manifest
continues to read the authentic, reviewed reference inputs.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parents[2]
UTIL=ROOT/"srcSEP/util"
R=UTIL/"sep_finite_wave_a5_reference.cpp"
SCORER=UTIL/"sep_finite_wave_a5_reference_checks.cpp"
MAIN=ROOT/"srcSEP/test/test_finite_wave_a5_reference.cpp"
DEFECTS={
    # K(h) is the inverse integrated resistance; evaluating (1-z²)/|z|
    # at the arithmetic midpoint destroys the exact scale hitting probability.
    "midpoint-resistance":("return 2 * a0 / logRatio;",
        "(void)logRatio; const Real z=(lo+hi)/2; return a0*(1-z*z)/(z*(hi-lo));",
        "exact resistance hit probability"),
    # Use the wrong dual measure only in the reflecting two-bin preparation;
    # R1's absorbing exit-time checks cannot mask the intended I5 failure.
    "unweighted-reflecting-measure":("(hi - lo) * pSlope * eMid / c2, eSlope * pitch[i]",
        "(hi-lo)*pSlope*(lowerStop ? eMid : orbit.gamma*orbit.waveEnergyJ)/c2, eSlope * pitch[i]",
        "two-bin equilibrium"),
    "whole-wave-magnetic-debit":("rhs[w] -= (weight / 2)", "rhs[w] -= weight", "face total energy"),
    "missing-chart-energy":("phaseFactor * p.energy, p.offset", "phaseFactor, p.offset","direct d^3 p"),
    # Give each occupied node a tiny unbalanced sink. The outgoing probability
    # derivative has the Metzler sign pattern, yet a negative column sum.
    # Apply the defect to full chart generators only; the face-by-face control
    # deliberately isolates a different conservation question.
    "negative-column-sum":("    rhs[face.right] += flux;",
        "    rhs[face.right] += flux; if (n>6000) "
        "rhs[face.left]-=1e-12L*state[w]*face.conductancePerJ*density[face.left];",
        "generator column mass"),
    "reversed-chart-branch":("mesh.waveSpeeds = {va, -va};","mesh.waveSpeeds = {-va, va};",
        "face canonical momentum"),
    "missing-angular-measure":("2 * Pi * tensor.energyStepJ[branch] * kappa",
        "tensor.energyStepJ[branch] * kappa","independent initial moment rate"),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--cxx",default="g++")
    a=p.parse_args()
    if not 1<=a.jobs<=len(DEFECTS): p.error("invalid jobs")
    out=a.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    flags=[a.cxx,"-std=c++11","-O2","-Wall","-Wextra","-Wpedantic","-Werror",
           "-I",str(ROOT),"-I",str(UTIL)]
    for src,name in ((SCORER,"scorer.o"),(MAIN,"main.o")):
        subprocess.run(flags+["-c",str(src),"-o",str(out/name)],check=True)
    def run(item):
        name,(old,new,assertion)=item
        path=out/name
        path.mkdir(exist_ok=False)
        content=R.read_text()
        if content.count(old)!=1: raise ValueError(f"mutation point changed: {name}")
        mutated=path/R.name
        mutated.write_text(content.replace(old,new))
        binary=path/"reference"
        subprocess.run(flags+[str(mutated),str(out/"scorer.o"),str(out/"main.o"),"-o",str(binary)],check=True)
        r=subprocess.run([str(binary),"--fwe24",str(ROOT/"srcSEP"),str(path)],stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT,text=True)
        (path/"run.log").write_text(r.stdout)
        detected=r.returncode==1 and r.stdout.rstrip().endswith(assertion)
        return dict(defect=name,source_sha256=sha(mutated),intended_assertion=assertion,
                    detecting_message=r.stdout.splitlines()[-1] if r.stdout else "",detected=detected)
    with ThreadPoolExecutor(a.jobs) as pool: rows=list(pool.map(run,DEFECTS.items()))
    (out/"results.json").write_text(json.dumps(rows,indent=2,sort_keys=True)+"\n")
    for row in rows: print("PASS" if row["detected"] else "FAIL",row["defect"],row["detecting_message"])
    return int(any(not row["detected"] for row in rows))

if __name__=="__main__": raise SystemExit(main())
