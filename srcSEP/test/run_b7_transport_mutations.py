#!/usr/bin/env python3
"""Compile isolated B7 transport defects and require named oracle failures."""

import argparse
from hashlib import sha256
from difflib import unified_diff
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time

SEP = Path(__file__).resolve().parents[1]
COMMON = SEP.parent / "src" / "models" / "sep_common"
CORE = SEP / "util" / "sep_turbulence_core.cpp"

# An oracle assertion must detect every fault. Reaching a core input
# error, a compiler error or crashing cannot qualify a scientific mutant.
REPROJECT = (
    "        state->configuration.outerBoundary = savedOuter;\n"
    "        result.status = SynchronizeDerivedRepresentation(state);"
)
MUTANTS = {
    "branch_sign_reversed": (
        "const double sign = plus ? 1.0 : -1.0;",
        "const double sign = plus ? -1.0 : 1.0;",
        "FAIL integrated-aligned independent transport and signed-flux refinement",
    ),
    "omitted_face_area": (
        "return speed * area;",
        "(void)area;\n  return speed;",
        "FAIL integrated-aligned independent transport and signed-flux refinement",
    ),
    "reproject_transported_bins": (
        REPROJECT,
        REPROJECT + """
        for (auto& cell : state->cells) {
          ProjectBranch(cell.ePlusJ,state->configuration,&cell.spectralEnergyJ,0);
          ProjectBranch(cell.eMinusJ,state->configuration,&cell.spectralEnergyJ,bins);
        }""",
        "FAIL resolved-aligned independent transport and signed-flux refinement",
    ),
    "cascade_interior_transfer_as_heat": (
        "if (k + 1 < bins)\n              cell.spectralEnergyJ[offset + k + 1] += transfer;\n            else\n              result.ledger.physicalDissipationJ += transfer;",
        "result.ledger.physicalDissipationJ += transfer;",
        "FAIL resolved cascade and terminal loss",
    ),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    source = CORE.read_text()
    compiler = os.environ.get("CXX", "c++")
    flags = ["-std=c++11", "-O2", "-Wall", "-Wextra", "-Werror", "-pedantic",
             f"-I{SEP / 'util'}", f"-I{COMMON}"]
    results = []
    with tempfile.TemporaryDirectory(prefix="srcsep-b7-transport-mutants-") as temp:
        build = Path(temp)
        common_obj, test_obj = build / "common.o", build / "test.o"
        with (output / "setup.log").open("x") as log:
            for original, obj in ((COMMON / "sep_transport_common.cpp", common_obj),
                                  (SEP / "test" / "b7" / "test_legacy_transport.cpp", test_obj)):
                subprocess.run([compiler, *flags, "-c", str(original), "-o", str(obj)],
                               stdout=log, stderr=subprocess.STDOUT, check=True)
        for name, (before, after, witness) in MUTANTS.items():
            start = time.monotonic()
            if source.count(before) != 1:
                raise ValueError(f"mutant {name} has no single stable source site")
            modified = source.replace(before, after, 1)
            mutant = build / "sep_turbulence_core.cpp"
            mutant.write_text(modified)
            (output / f"{name}.patch").write_text("".join(unified_diff(
                source.splitlines(keepends=True), modified.splitlines(keepends=True),
                fromfile=str(CORE), tofile=name)))
            executable = build / name
            with (output / f"{name}.build.log").open("x") as log:
                command = [compiler, *flags, str(mutant), str(common_obj), str(test_obj),
                           "-o", str(executable)]
                compiled = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False)
            if compiled.returncode == 0:
                run = subprocess.run([str(executable)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                     text=True, check=False, timeout=45)
                (output / f"{name}.test.log").write_text(run.stdout)
                status = "PASS" if run.returncode == 1 and witness in run.stdout else "FAIL"
                test_code = run.returncode
            else:
                status, test_code = "ERROR", None
            results.append({"mutant": name, "status": status, "witness": witness,
                            "seconds": time.monotonic()-start, "compiler_exit": compiled.returncode,
                            "test_exit": test_code, "build_command": command})
            print(status, name, witness)
    (output / "results.json").write_text(json.dumps({
        "schema": 1, "core_sha256": sha256(CORE.read_bytes()).hexdigest(), "results": results,
    }, indent=2) + "\n")
    return int(any(row["status"] != "PASS" for row in results))


if __name__ == "__main__":
    raise SystemExit(main())
