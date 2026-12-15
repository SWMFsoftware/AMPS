"""Rebuild and qualify the regular shock branch for the conditional pilot."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import time

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="new directory for builds and evidence")
    args = parser.parse_args()
    out = args.out.resolve()
    source = Path(__file__).resolve().parent
    root = source.parents[3]
    out.mkdir(parents=True)
    os.environ["MPLCONFIGDIR"] = str(out/"mpl")
    from inspect_front import run
    from size_variants import size
    build = time.monotonic()

    def command(argv, log):
        # Keep all input/command failures distinct from physical queries.
        with (out/log).open("w") as stream:
            stream.write(json.dumps([str(arg) for arg in argv])+"\n")
            stream.flush()
            subprocess.run(argv, cwd=root, stdout=stream, stderr=stream, check=True)

    for model, directory in (("sep_coronal_cme", "coronal"), ("sep_corona_swcme", "front")):
        command(["make", "-C", f"src/models/{model}", "lib", f"BUILD={out/directory}"],
                f"{directory}.log")
    command([os.environ.get("CXX","g++"), "-O2", "-std=c++17", "-Wall", "-Wextra",
             "-Wpedantic", "-Werror", "-Isrc/models/sep_corona_swcme",
             "-Isrc/models/sep_corona_swcme/include", "-Isrc/models/sep_coronal_cme/include",
             "-Isrc/models/sep_common", source/"front_sizing.cpp",
             out/"front/libsep_corona_swcme.a", out/"coronal/libsep_coronal_cme.a",
             "-o", out/"front-sizing"], "build.log")
    print(f"front check build wall_s={time.monotonic()-build:.3f} evidence={out}")
    started = time.monotonic()
    outcome = {}
    for name, extra in (("minute", []), ("onset", ["--first-hour"])):
        with (out/f"{name}.csv").open("w") as rows, (out/f"{name}.log").open("w") as log:
            result = subprocess.run([out/"front-sizing", source, *extra],
                                    stdout=rows, stderr=log)
        if result.returncode not in (0, 2):
            raise RuntimeError(f"front executable failed for {name}; see {out}")
        outcome[name] = result.returncode
    report = run(out)
    (out/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    onset = report["first_hour"]
    passed = (outcome == {"minute": 0, "onset": 0} and onset["subfast"] == 1498
              and onset["missing_jump"] == onset["downstream_subalfvenic"] == 0
              and report["largest_remaining_absolute_compression_difference"] < 1e-8)
    print(f"[BDAY-RH01] {'PASS' if passed else 'FAIL'} "
          f"subfast={onset['subfast']} unresolved={onset['missing_jump']} "
          f"wrong_branch={onset['downstream_subalfvenic']} "
          f"max_abs_compression_error={report['largest_remaining_absolute_compression_difference']:.5g} "
          f"wall_s={time.monotonic()-started:.3f}")
    started = time.monotonic()
    variants = size(out)
    (out/"variants.json").write_text(json.dumps(variants,indent=2,allow_nan=False)+"\n")
    # These are gates on the actual native readback, including the independent
    # one- and two-hour roots. Never replace a rejected state with its oracle.
    cases = variants["cases"]
    all_variants = len(cases) == 7 and all(row["probe_exit"] == 0 and
        all("compression" in cut and abs(cut["compression"]-cut["independent_compression"]) < 1e-8
            for cut in row["at_elapsed_s"].values()) for row in cases.values())
    print(f"[BDAY-RH02] {'PASS' if all_variants else 'FAIL'} cases={len(cases)} "
          f"wall_s={time.monotonic()-started:.3f} evidence={out/'variants.json'}")
    return 0 if passed and all_variants else 1


if __name__ == "__main__":
    raise SystemExit(main())
