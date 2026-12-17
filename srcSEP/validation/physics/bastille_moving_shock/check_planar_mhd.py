"""Build and score conservative planar MHD using exact translating waves."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
INCLUDE = ROOT / "src/models/sep_coronal_cme/include"
CASES = ("BDAY-PMHD01", "BDAY-PMHD02", "BDAY-PMHD03", "BDAY-PMHD04")
COLUMNS = ("profile_l1", "position_error_cells", "conservation_residual",
           "exact_boundary_error", "plateau_error", "contact_pressure_defect", "steps")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_cases(output, resolutions):
    """Require all four verdicts and exactly the expected three levels per wave."""
    rows, evidence = {}, {}
    for line in output.splitlines():
        if line.startswith("EVIDENCE "):
            _, case, mesh, *values = line.split()
            mesh = int(mesh)
            key = (case, mesh)
            if key in evidence or len(values) != len(COLUMNS):
                raise ValueError(f"duplicate or malformed evidence row {key}")
            evidence[key] = dict(zip(COLUMNS, map(float, values)))
            if not all(math.isfinite(v) for v in evidence[key].values()):
                raise ValueError(f"nonfinite evidence row {key}")
        elif line.startswith("[BDAY-PMHD"):
            label, status, *metrics = line.split()
            case = label[1:-1]
            if case in rows or status not in ("PASS", "FAIL"):
                raise ValueError(f"unexpected verification verdict {line}")
            row = dict(value.split("=", 1) for value in metrics)
            row["process_wall_s"] = float(row["process_wall_s"])
            rows[case] = dict(status=status, **row)
    if set(rows) != set(CASES) or set(evidence) != {
            (name, n) for name in CASES[:3] for n in resolutions}:
        raise ValueError("missing, extra or unexpected planar MHD evidence")
    for case in CASES[:3]:
        rows[case]["mesh_levels"] = [dict(cells=n, **evidence[(case, n)]) for n in resolutions]
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir", type=Path, help="new directory for build, logs and receipt")
    parser.add_argument("--plateau-probe", action="store_true",
                        help="deep meshes and explicit one-sided support tolerance")
    parser.add_argument("--sanitize", action="store_true", help="use ASan and UBSan")
    args = parser.parse_args()
    out = args.output_dir.resolve()
    out.mkdir(parents=True)
    source = HERE / "check_planar_mhd.cpp"
    binary = out / "check_planar_mhd"
    compiler = shlex.split(os.environ.get("CXX", "c++"))
    flags = ["-std=c++17", "-Wall", "-Wextra", "-Werror", "-pedantic", "-O2"]
    if args.sanitize:
        flags.extend(("-g", "-fno-omit-frame-pointer", "-fsanitize=address,undefined,bounds",
                      "-fno-sanitize-recover=all"))
    build = [*compiler, *flags, "-I", str(INCLUDE), str(source), "-o", str(binary)]
    run = [str(binary)] + (["--plateau-probe"] if args.plateau_probe else [])
    resolutions = [1600, 3200, 6400] if args.plateau_probe else [400, 800, 1600]
    identity = (source, HERE / "planar_mhd.h", Path(__file__),
                INCLUDE / "sep_coronal_cme/constants.h")
    receipt = {
        "status": "ERROR",
        "scope": "manufactured SI planar ideal MHD waves",
        "score": "pointwise support and integral" if args.plateau_probe else "integral and refusal",
        "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                                                   text=True).strip(),
        "source_sha256": {str(path.resolve().relative_to(ROOT)): sha256(path) for path in identity},
        "limits": dict(finest_profile_l1=0.025, successive_l1_ratio=0.95,
                       position_error_cells=4., conservation_residual=3e-12,
                       exact_boundary_error=3e-9, finest_plateau_error=0.015,
                       contact_pressure_defect=5e-13),
        "compiler": subprocess.check_output([*compiler, "--version"], text=True).splitlines()[0],
        "build": build,
        "run": run,
        "configuration": {"mesh_levels": resolutions, "normal_interval_m": [0., 2.e9],
                          "initial_discontinuity_m": 7.e8, "duration_s": 180.,
                          "gamma": 5./3., "cfl": 0.35, "processes": 1, "threads": 1},
    }
    status = 2
    started = time.monotonic()
    try:
        with (out / "build.log").open("w") as log:
            subprocess.run(build, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)
        receipt["executable_sha256"] = sha256(binary)
        simulated = subprocess.run(run, cwd=ROOT, capture_output=True, text=True)
        (out / "stdout.log").write_text(simulated.stdout)
        (out / "stderr.log").write_text(simulated.stderr)
        print(simulated.stdout, end="")
        if simulated.stderr:
            print(simulated.stderr, end="")
        rows = parse_cases(simulated.stdout, resolutions)
        receipt["cases"] = rows
        failed = any(row["status"] == "FAIL" for row in rows.values())
        if simulated.returncode != int(failed):
            raise ValueError(f"solver exit and scored cases disagree: {simulated.returncode}")
        status = simulated.returncode
        receipt["status"] = "FAIL" if failed else "PASS"
    except (OSError, subprocess.SubprocessError, ValueError) as exc:
        receipt["error"] = str(exc)
        print(f"ERROR {exc}")
    finally:
        receipt["wall_seconds"] = time.monotonic() - started
        temporary = out / "receipt.json.tmp"
        temporary.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
        temporary.replace(out / "receipt.json")
    return status


if __name__ == "__main__":
    raise SystemExit(main())
