#!/usr/bin/env python3
"""Plant L1-X strain and cap-work faults in isolated copies of native kernels.

The trajectory, scored SI table, and real solver stack stay identical across
all arms. Accept a control only on the declared independent scientific test.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
from fwe29_expansion_mutations import FILES, MAP, WKB, TEST, SRC, sha
from run_a5_l1x_cap_controls import FAULTS as CAPS

CASES = {
    "wrong-strain": (MAP, "bg.fieldAlignedStrainPerS = ratePerS/midFactor;",
                     "bg.fieldAlignedStrainPerS = -ratePerS/midFactor;", "L1-X half 4 parallel_strain_error:"),
    "reduced-mode": (MAP, "bg.equationMode = T::FocusedEquationMode::FullGyrotropic;",
                     "bg.equationMode = T::FocusedEquationMode::ReducedFieldAligned1D;",
                     "L1-X half 4 parallel_strain_error:"),
    **{name:(WKB, *values) for name, values in CAPS.items()},
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("objects", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--sanitized", action="store_true")
    p.add_argument("--jobs", type=int, default=2)
    args = p.parse_args()
    if args.jobs <= 0:
        p.error("--jobs must be positive")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    flags = [os.environ.get("CXX", "c++"), "-std=c++11", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
             "-I"+str(SRC.parent), "-I"+str(TEST), "-I"+str(SRC/"util")]
    flags += (["-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all",
               "-fno-omit-frame-pointer", "-fno-pie", "-no-pie"] if args.sanitized else ["-O2"])
    env = dict(os.environ, ASAN_OPTIONS="detect_leaks=0:halt_on_error=1", UBSAN_OPTIONS="halt_on_error=1")
    def run(command, folder, check=True):
        with (folder/"commands.jsonl").open("a") as f:
            f.write(json.dumps([str(x) for x in command])+"\n")
        with (folder/"log.txt").open("a") as f:
            return subprocess.run(command, stdout=f, stderr=subprocess.STDOUT, env=env, check=check)
    driver = out/"main.cpp"
    driver.write_text("""#include <exception>
#include <iostream>
#include <string>
int RunFwe29L1X(const std::string&);
int main(int argc,char** argv) {
  if(argc!=2)return 2;
  try{return RunFwe29L1X(argv[1]);}
  catch(const std::exception& e){std::cerr<<"FAIL "<<e.what()<<'\\n';return 1;}
}
""")
    common = {s:args.objects.resolve()/(s.stem+".o") for s in FILES}
    fixed = []
    for src in (driver, TEST/"fwe29_l1x.cpp", TEST/"sep_a5_chronology_l1x_probe.cpp"):
        obj = out/(src.stem+".o")
        run([*flags, "-c", src, "-o", obj], out)
        fixed.append(obj)
    baseline=out/"baseline"; baseline.mkdir()
    run([*flags, *fixed, *common.values(), "-o", baseline/"probe"], baseline)
    run([baseline/"probe", baseline], baseline)
    def control(name):
        src, old, new, detector = CASES[name]
        d = out/name
        d.mkdir()
        original = src.read_text()
        if original.count(old) != 1:
            raise ValueError(f"{name} anchor changed")
        mutant = d/src.name
        mutant.write_text(original.replace(old,new))
        run([*flags, mutant, *fixed, *(o for s,o in common.items() if s!=src), "-o", d/"probe"], d)
        ret = run([d/"probe", d], d, check=False)
        message = (d/"log.txt").read_text().splitlines()[-1]
        return dict(name=name, detected=ret.returncode==1 and message.startswith("FAIL "+detector),
                    expected=detector, message=message, source_sha256=sha(src), mutant_sha256=sha(mutant),
                    binary_sha256=sha(d/"probe"))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        rows=list(pool.map(control, CASES))
    passed=all(r["detected"] for r in rows)
    (out/"results.json").write_text(json.dumps(dict(status="PASS" if passed else "FAIL", cases=rows,
                      baseline_sha256=sha(baseline/"probe"), common_objects={s.name:sha(o) for s,o in common.items()}),
                      indent=2)+"\n")
    for row in rows:
        print("PASS" if row["detected"] else "FAIL", row["name"], row["message"])
    return 0 if passed else 1


if __name__=="__main__":
    raise SystemExit(main())
