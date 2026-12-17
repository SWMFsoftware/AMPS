"""Verify the sheath mass audit against exact controls and a planar piston."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
SOURCES = (
    HERE / "check_sheath_inventory.cpp",
    ROOT / "srcSEP/util/sep_sheath_inventory.cpp",
    ROOT / "src/models/sep_corona_swcme/src/piston_solver.cpp",
)
HEADERS = (
    ROOT / "srcSEP/util/sep_sheath_inventory.h",
    ROOT / "srcSEP/adapters/reduced_shock_background_adapter.h",
    ROOT / "src/models/sep_corona_swcme/include/sep_corona_swcme/piston_solver.h",
    ROOT / "src/models/sep_corona_swcme/include/sep_corona_swcme/spherical_shell.h",
)
REQUIRED = ("BDAY-SHEATH01", "BDAY-SHEATH02")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sanitize", action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    binary = out / "sheath-inventory"
    dependencies = out / "fixture.d"
    model = ROOT / "src/models"
    cmd = [os.environ.get("CXX", "c++"), "-std=c++17", "-O2", "-Wall", "-Wextra",
           "-Wpedantic", "-Werror"]
    if args.sanitize:
        cmd += ["-fsanitize=address,undefined", "-fno-omit-frame-pointer", "-fno-pie", "-no-pie"]
    includes = (
        model / "sep_corona_swcme/include", model / "sep_corona_swcme/shock_front",
        model / "sep_coronal_cme/include", model / "sep_common", ROOT / "srcSEP/util",
    )
    cmd += ["-I" + str(p) for p in includes]
    receipt = {
        "schema": "sep-bastille-sheath-inventory-v1",
        "scope": "synthetic analytic and shared AMPS planar piston verification",
        "status": "ERROR",
        "sanitize": args.sanitize,
        "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "compiler_version": subprocess.check_output([cmd[0], "--version"], cwd=ROOT, text=True).splitlines()[0],
        "inputs_sha256": {
            str(p.relative_to(ROOT)): sha256(p) for p in (*SOURCES, *HEADERS, Path(__file__).resolve())
        },
        "limits": {"oblique_relative_mass": 1e-12, "piston_final_relative_mass": 0.01,
                   "piston_final_relative_position": 0.01, "piston_cells": [300, 600, 1200]},
        "runs": {},
    }

    def run(name, arguments, env=None):
        log = out / (name + ".log")
        begin = time.monotonic()
        with log.open("w") as stream:
            process = subprocess.run(list(map(str, arguments)), cwd=ROOT, env=env, text=True,
                                     stdout=stream, stderr=subprocess.STDOUT, timeout=120)
        receipt["runs"][name] = {
            "command": list(map(str, arguments)), "wall_s": time.monotonic() - begin,
            "exit_code": process.returncode, "stdout_sha256": sha256(log),
        }
        return process.returncode, log

    try:
        # Obtain the actual dependency closure of each production and fixture
        # translation unit. This records changes to headers behind the local
        # include list, including the solver and core status definitions.
        for index, source in enumerate(SOURCES):
            code, _ = run(f"dependencies-{index}", [*cmd, "-MM", "-MF", dependencies, source])
            if code:
                raise RuntimeError("dependency discovery failed")
            dependencies_text = dependencies.read_text().replace("\\\n", " ")
            for name in dependencies_text.split(":", 1)[1].split():
                path = (ROOT / name).resolve()
                receipt["inputs_sha256"][str(path.relative_to(ROOT))] = sha256(path)
        compile_status, _ = run("build", [*cmd, *SOURCES, "-o", binary])
        if compile_status:
            raise RuntimeError("strict sheath inventory build failed")
        receipt["executable_sha256"] = sha256(binary)
        environment = dict(os.environ)
        if args.sanitize:
            environment.update(ASAN_OPTIONS="detect_leaks=0", UBSAN_OPTIONS="halt_on_error=1")
        code, log = run("fixture", [binary], environment)
        lines = log.read_text()
        print(lines, end="")
        if code:
            receipt["status"] = "FAIL" if "verification FAIL" in lines else "ERROR"
            return 1
        if re.findall(r"^\[(BDAY-SHEATH\d+)\] PASS ", lines, re.MULTILINE) != list(REQUIRED):
            raise RuntimeError("missing or duplicate sheath verification case")
        for name, digest in receipt["inputs_sha256"].items():
            if sha256(ROOT / name) != digest:
                raise RuntimeError(f"compiled source changed during verification: {name}")
        receipt["status"] = "PASS"
        return 0
    finally:
        (out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
