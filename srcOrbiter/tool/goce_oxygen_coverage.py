#!/usr/bin/env python3
"""Compare modeled oxygen coverage along a frozen GOCE two-orbit campaign.

Use the archived NRLMSIS 2.1 storm inputs to drive NRLMSISE-00 at exactly
the same points. Report only oxygen pressures and coverage weights. The
NRLMSIS 2.1 branch measures sensitivity to transferring each prescription
to that atmosphere. Neither branch prescribes GOCE material properties.
"""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

from oxygen_coverage import (MEHTA_SOURCE, PILINSKI_SOURCE, WALKER_RSM_SOURCE,
                             sesam_coverage, walker_coverage)

NRL_SOURCE = "https://map.nrl.navy.mil/map/pub/nrl/NRLMSIS/NRLMSISE-00/NRLMSISE-00.FOR"
NRL_SOURCE_SHA256 = "cce0420e90781c256bc6705c4cc8056b054812d6308adccb7081bf09af0d44cb"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compile_msise00(source, output):
    if sha256(source) != NRL_SOURCE_SHA256:
        raise ValueError(f"Expected the original NRL source from {NRL_SOURCE}")
    raw = source.read_text(encoding="ascii")
    # Remove NRL's standalone test main and change the two date and model
    # name DATA labels to the equivalent four-character Hollerith literals
    # accepted by gfortran -std=legacy. All model equations are unchanged.
    library, _, _ = raw.partition("C      TEST DRIVER FOR GTD7 (ATMOSPHERIC MODEL)")
    library = library.replace(
        "DATA ISDATE/'01-F','EB-0','2   '/,ISTIME/'15:4','9:27'/",
        "DATA ISDATE/4H01-F,4HEB-0,4H2   /,ISTIME/4H15:4,4H9:27/")
    library = library.replace("DATA NAME/'MSIS','E-00'/", "DATA NAME/4HMSIS,4HE-00/")
    compiled_source = output / "NRLMSISE-00.f"
    compiled_source.write_text(library, encoding="ascii")
    wrapper = Path(__file__).with_name("msise00_points.f90").resolve()
    executable = (output / "msise00_points").resolve()
    command = ["gfortran", "-O2", "-std=legacy", "-ffixed-line-length-none",
               "-fdefault-real-8", "-fdefault-double-8",
               str(compiled_source.resolve()), str(wrapper), "-o", str(executable)]
    with (output / "msise00-build.log").open("w") as log:
        subprocess.run(["gfortran", "--version"], stdout=log, stderr=subprocess.STDOUT,
                       check=True)
        log.write("\n" + " ".join(command) + "\n")
        log.flush()
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    return executable


def run(campaign, msise00_source, output):
    manifest_path = campaign / "campaign.json"
    manifest = json.loads(manifest_path.read_text())
    # Use one immutable member of the audited D2 comparison. Its condition
    # files include the full model driver vector and archived force state.
    run_record = next(run for run in manifest["runs"]
                      if run["wall"] == "folded-e0" and run["replicate"] == 1)
    run_path = campaign / run_record["path"]
    epochs_path = run_path / "epochs.csv"
    if sha256(epochs_path) != run_record["epochs_sha256"]:
        raise ValueError(f"Unexpected epoch table hash for {epochs_path}")
    with epochs_path.open(newline="") as stream:
        epochs = list(csv.DictReader(stream))
    if [epoch["case"] for epoch in epochs] != [f"two-orbits-{i:03d}" for i in range(1, 51)]:
        raise ValueError("Expected the 50 ordered two-orbit cases")

    cases = []
    for epoch in epochs:
        case = epoch["case"]
        path = run_path / case / "conditions.json"
        if sha256(path) != run_record["conditions_sha256"][case]:
            raise ValueError(f"Unexpected conditions hash for {path}")
        state = json.loads(path.read_text())
        speed = math.sqrt(math.fsum(c * c for c in state["flow_grf_m_s"]))
        if (state["utc"] != epoch["utc"] or case not in state["cases"]
                or not math.isclose(speed, float(epoch["relative_speed_m_s"]), rel_tol=1e-12)):
            raise ValueError(f"Epoch or flow mismatch for {path}")
        inputs = state["msis_input"]
        if len(inputs) != 14 or not all(math.isfinite(v) for v in inputs):
            raise ValueError(f"Invalid archived MSIS driver vector for {path}")
        cases.append((case, state, speed, inputs))

    input_text = "".join(
        " ".join([str(int(inputs[0])), *(repr(v) for v in inputs[1:])]) + "\n"
        for _, _, _, inputs in cases)
    output.mkdir()
    msise00_executable = compile_msise00(msise00_source, output)
    legacy = subprocess.run([str(msise00_executable)], input=input_text,
                            capture_output=True, text=True, check=True)
    legacy_rows = [[float(value) for value in line.split()]
                   for line in legacy.stdout.splitlines()]
    if (len(legacy_rows) != len(cases)
            or any(len(row) != 11 or any(not math.isfinite(v) or v <= 0 for v in row)
                   for row in legacy_rows)):
        raise ValueError("Invalid NRLMSISE-00 output for the GOCE orbit")

    rows = []
    for (case, state, speed, _), legacy_state in zip(cases, legacy_rows):
        # GTD7 columns are He, O, N2, O2, Ar, aggregate mass, H, N,
        # anomalous O, exospheric temperature, neutral temperature.
        # Preserve the native legacy output separately, including Ar.
        for atmosphere, n_o, temperature in (
                ("NRLMSISE-00", legacy_state[1], legacy_state[10]),
                ("NRLMSIS 2.1", state["msis_result"]["O"], state["msis_result"]["Tn"])):
            diagnostics = [("sesam-pilinski-2013", sesam_coverage(n_o, temperature, speed))]
            diagnostics.extend((model, walker_coverage(model, n_o, temperature, isotherm))
                               for model, isotherm in (
                                   ("walker-rsm-cll", "langmuir"),
                                   ("walker-rsm-cll", "freundlich"),
                                   ("walker-mehta-dria", "langmuir"),
                                   ("walker-mehta-cll", "langmuir")))
            for model, result in diagnostics:
                rows.append({
                    "case": case, "utc": state["utc"], "atmosphere": atmosphere,
                    "model": model, "isotherm": result.get("isotherm", "langmuir"),
                    "oxygen_number_density_m-3": n_o, "neutral_temperature_k": temperature,
                    "relative_speed_m_s": speed, "oxygen_pressure_pa": result["pressure_pa"],
                    "langmuir_constant_pa_inv": result.get("langmuir_constant_pa_inv", ""),
                    "sticking_fraction": result.get("sticking_fraction", ""),
                    "modeled_covered_fraction": result["covered_fraction"],
                })

    (output / "msise00-input.txt").write_text(input_text)
    (output / "msise00-native.txt").write_text(legacy.stdout)
    (output / "msise00-stderr.log").write_text(legacy.stderr)
    with (output / "oxygen-coverage.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    sources = [Path(__file__).resolve(), Path(__file__).with_name("oxygen_coverage.py").resolve(),
               Path(__file__).with_name("msise00_points.f90").resolve(), manifest_path.resolve(),
               epochs_path.resolve(), msise00_source.resolve(), msise00_executable]
    record = {
        "cases": len(cases), "rows": len(rows),
        "scope": "Oxygen-only diagnostic. No material or scattering inputs inferred.",
        "msise00": "NRL GTD7, storm Ap array, STL = UT/3600 + longitude/15, longitude in [0, 360)",
        "msise00_source_url": NRL_SOURCE,
        "msis21": "Frozen NRLMSIS 2.1 output. Diagnostic transfer, no recalibration.",
        "reference": [PILINSKI_SOURCE, WALKER_RSM_SOURCE, MEHTA_SOURCE],
        "sha256": {str(path): sha256(path) for path in sources},
    }
    (output / "manifest.json").write_text(json.dumps(record, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path, help="Audited D2 campaign directory")
    parser.add_argument("msise00_source", type=Path, help="Original NRLMSISE-00.FOR")
    parser.add_argument("output", type=Path, help="Fresh output directory")
    args = parser.parse_args()
    run(args.campaign, args.msise00_source, args.output)


if __name__ == "__main__":
    main()
