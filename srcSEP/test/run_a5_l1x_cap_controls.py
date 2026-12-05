#!/usr/bin/env python3
"""Plant both plan §8 cap-work defects in production's WKB step on private copies.

Use the source and strict compiler arguments recorded by the chronology runner.
The nominal executable must first pass the same L1-X scorer. A crash, build
failure, refusal or failure on a different assertion cannot detect a mutant.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
WKB = HERE.parent / "util" / "sep_polarized_wkb_transport.cpp"
FAULTS = {
    "lower-cap-reversed": (
        "result.flux.outwardPressureWorkJ[c].push_back(pressure);",
        "result.flux.outwardPressureWorkJ[c].push_back(reservoir.side == Side::Lower ? -pressure : pressure);",
        "L1-X half 0 1/Plo/0:",
    ),
    "upper-cap-omitted": (
        "total.pressureWorkBoundaryOutJ+=boundary->outwardPressureWorkJ[c][j];",
        "if (boundary == &lower.flux) total.pressureWorkBoundaryOutJ+=boundary->outwardPressureWorkJ[c][j];",
        "L1-X half 0 1/Pcap:",
    ),
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command, directory, name):
    with (directory / (name + ".stdout")).open("w") as out, (directory / (name + ".stderr")).open("w") as err:
        return subprocess.run(command, stdout=out, stderr=err, check=False).returncode


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chronology_build", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build = args.chronology_build.resolve()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    recorded = (build / "strict-compile.argv").read_text().splitlines()
    compiler = recorded[0]
    inputs = recorded[1:recorded.index("-o")]
    sources = [Path(item) for item in inputs if item.endswith(".cpp")]
    flags = [item for item in inputs if not item.endswith(".cpp")]
    if sources.count(WKB) != 1 or len({p.stem for p in sources}) != len(sources):
        raise ValueError("invalid source inventory in strict-compile.argv")
    scorer = [sys.executable, "-B", str(HERE / "check_a5_assembled_l1x.py")]
    if run(scorer + [str(build / "strict"), str(output / "baseline")], output, "baseline"):
        raise ValueError("the same scorer must pass on the strict executable before testing faults")
    # Compile invariant translation units once. Both mutants call all normal
    # geometry, material, collision and audit code; only the WKB object differs.
    objects = []
    for src in sources:
        if src == WKB:
            continue
        obj = output / (src.stem + ".o")
        subprocess.run([compiler, *flags, "-c", str(src), "-o", str(obj)], check=True)
        objects.append(str(obj))
    baseline = WKB.read_text()
    rows = []
    for name, (old, replacement, assertion) in FAULTS.items():
        if baseline.count(old) != 1:
            raise ValueError("mutation anchor changed for " + name)
        folder = output / name
        folder.mkdir()
        mutated = folder / WKB.name
        mutated.write_text(baseline.replace(old, replacement))
        executable = folder / "probe"
        subprocess.run([compiler, *flags, str(mutated), *objects, "-o", str(executable)], check=True)
        code = run(scorer + [str(executable), str(folder / "readback")], folder, "score")
        last_line = (folder / "score.stderr").read_text().splitlines()
        detector = last_line[-1] if last_line else ""
        rows.append(dict(case=name, expected=assertion, detector=detector,
                         detected=code == 1 and detector.startswith("ValueError: " + assertion),
                         mutated_source_sha256=digest(mutated), executable_sha256=digest(executable)))
    with (output / "results.json").open("x") as out:
        json.dump(dict(scope="FWE29 item 5 L1-X cap pressure", nominal_sha256=digest(build / "strict"),
                       source_sha256={str(src): digest(src) for src in sources}, cases=rows), out, indent=2)
        out.write("\n")
    if not all(row["detected"] for row in rows):
        raise ValueError("one or more production faults missed the named detector")
    print("PASS FWE29 L1-X reversed lower cap and missing upper-cap sum detected independently")


if __name__ == "__main__":
    main()
