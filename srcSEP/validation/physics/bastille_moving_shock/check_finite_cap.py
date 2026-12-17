#!/usr/bin/env python3
"""Build and replay the prescribed finite-cap geometry verification."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
IDS = ("BDAY-C301", "BDAY-C302", "BDAY-C303", "BDAY-ABCD-A101")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    out = parser.parse_args().output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    app = ROOT / "srcSEP"
    models = ROOT / "src/models"
    front = models / "sep_corona_swcme"
    coronal = models / "sep_coronal_cme"
    deck = HERE / "finite_cap_conditional.event"
    exe = out / "finite-cap-case"
    sources = [HERE / "finite_cap_case.cpp", app / "util/sep_reduced_geometry.cpp",
               app / "adapters/reduced_shock_background_adapter.cpp"]
    provider_inputs = subprocess.check_output(
        ["git", "ls-files", "--", str(front), str(coronal), str(models / "sep_common"),
         str(models / "swcme"), str(ROOT / "src/general/input")],
        cwd=ROOT, text=True).splitlines()
    inputs = [*sources, Path(__file__).resolve(), deck, HERE / "analytic_quadrupole.csv",
              app / "util/sep_reduced_geometry.h", app / "util/sep_geometric_spacing.h",
              app / "util/sep_common_header_path.h", ROOT / "src/pic/pic_field_line_geometry.h",
              app / "adapters/reduced_shock_background_adapter.h",
              *(ROOT / name for name in provider_inputs
                if Path(name).suffix in {".cpp", ".h", ".hpp"} or Path(name).name == "makefile")]
    compiler = os.environ.get("CXX", "c++")
    receipt = {
        "scope": "Manufactured HCI finite-cap geometry and plasma-frame jump verification",
        "event_admission": "SKIP",
        "revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in sorted(set(inputs))},
        "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
        "commands": [],
    }

    def run(argv, log_name):
        argv = list(map(str, argv))
        start = time.monotonic()
        path = out / log_name
        with path.open("w") as log:
            result = subprocess.run(argv, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=False)
        receipt["commands"].append({"argv": argv, "log": log_name, "sha256": sha(path),
                                    "wall_s": time.monotonic() - start, "exit_code": result.returncode})
        result.check_returncode()

    def save():
        pending = out / "finite-cap.json.tmp"
        pending.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
        pending.replace(out / "finite-cap.json")

    try:
        run(["make", "-C", coronal, "-j4", f"BUILD={out / 'coronal'}", f"CXX={compiler}", "lib"],
            "coronal.log")
        run(["make", "-C", front, "-j4", f"BUILD={out / 'front'}", f"CXX={compiler}", "lib"],
            "provider.log")
        run([compiler, "-std=c++17", "-O2", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
             *("-I" + str(path) for path in (front / "shock_front", front / "include",
                                              coronal / "include", models / "sep_common",
                                              ROOT / "src/pic", app / "util")),
             *sources, out / "front/libsep_corona_swcme.a", out / "coronal/libsep_coronal_cme.a",
             "-o", exe], "build.log")
    except (OSError, subprocess.CalledProcessError):
        receipt["status"] = "ERROR"
        save()
        raise
    receipt["executable_sha256"] = sha(exe)
    try:
        run([exe, deck, out], "verification.log")
    except (OSError, subprocess.CalledProcessError) as error:
        receipt["status"] = "FAIL" if getattr(error, "returncode", None) == 1 else "ERROR"
        save()
        print((out / "verification.log").read_text(), end="")
        raise
    lines = (out / "verification.log").read_text().splitlines()
    if len(lines) != len(IDS) or any(not line.startswith(f"[{case}] PASS ")
                                    for case, line in zip(IDS, lines)):
        receipt["status"] = "ERROR"
        save()
        raise ValueError("finite-cap runner did not produce the expected evidence rows")
    receipt["status"] = "PASS"
    receipt["evidence"] = lines
    receipt["output_sha256"] = {name: sha(out / name) for name in
                                ("preactivation.json", "surface.json", "surface.csv", "verification.log")}
    save()
    print("\n".join(lines))


if __name__ == "__main__":
    main()
