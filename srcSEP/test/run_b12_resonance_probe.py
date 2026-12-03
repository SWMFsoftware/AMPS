"""Compare the compiled RC and B9 coefficient kernels and plant faults."""

import argparse
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


SEP = Path(__file__).resolve().parents[1]
CORE = SEP / "util/sep_resonant_collision.cpp"
LEGACY = SEP / "util/sep_b9_legacy_exchange.cpp"


def build_and_run(directory, core, legacy, mode):
    binary = directory / mode
    flags = ["-std=c++11", "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-O1", "-g"]
    if mode == "sanitized":
        flags += ["-fsanitize=address,undefined", "-fno-omit-frame-pointer", "-no-pie"]
    command = [os.environ.get("CXX", "c++"), *flags, "-I"+str(SEP.parent),
               "-I"+str(SEP / "util"), str(core), str(legacy),
               str(SEP / "util/sep_b8_legacy_rates.cpp"),
               str(SEP.parent / "src/models/sep_common/sep_transport_common.cpp"),
               str(SEP / "test/test_b12_resonance.cpp"), "-o", str(binary)]
    subprocess.run(command, check=True)
    return binary, subprocess.run([str(binary)], stdout=subprocess.PIPE, text=True,
                                  env={**os.environ, "ASAN_OPTIONS": "detect_leaks=0",
                                       "UBSAN_OPTIONS": "halt_on_error=1"})


def plant(directory, mode, source, anchor, replacement):
    text = source.read_text()
    if text.count(anchor) != 1:
        raise ValueError(f"{mode} production fault anchor differs")
    mutant = directory / (mode+"-"+source.name)
    mutant.write_text(text.replace(anchor, replacement))
    return mutant


def cell_onset(binary, directory):
    """Compare compiled RC onset with the independent finite-cell integral."""
    sys.path.insert(0, str(SEP / "validation/physics"))
    from b11_legacy_benchmark_reference import read_contract
    from b12_paired_contract import fixture, load, PHYSICS
    from b12_paired_reference import polarized_cell_onset, projected_bands, shell_ordinates
    contract = fixture()
    cfg = contract["reference"]
    shell, deck = read_contract()
    edges, areas = projected_bands(deck, contract["candidate_bins"], True)
    seed = areas/areas.sum()*shell["initial_magnetic_j"]/2
    momentum, density = shell_ordinates(deck, shell, cfg)
    levels = cfg["rc_pitch_cells"]
    mu0 = deck.field**2/(deck.rho*deck.alfven**2)
    epsilon = shell["anisotropy"]
    # Pass the same represented numbers into the two independent evaluations.
    inputs = directory / "cell-onset.dat"
    inputs.write_text("\n".join(" ".join(str(x) for x in row) for row in (
        (len(seed), len(momentum), len(levels), deck.field, deck.alfven, deck.volume, mu0,
         deck.mass, deck.charge, epsilon), edges, seed, *zip(momentum, density), levels)))
    result = subprocess.run([str(binary), "--cell-onset", str(inputs)], capture_output=True, text=True)
    if result.returncode:
        raise ValueError("compiled RC cell onset refused: "+result.stderr.strip())
    rows = []
    continuum = (load(PHYSICS / "b12_paired_sizing_receipt.json")["candidate_onset"]
                 ["four_spectrum_candidate"]["mean_fractional_energy_rate_per_s"]*
                 shell["initial_magnetic_j"])
    for line in result.stdout.splitlines():
        count, branch, power = line.split()
        count, branch, power = int(count), int(branch), float(power)
        expected = polarized_cell_onset(deck, epsilon, edges, seed, momentum, density, count, branch)
        if not math.isclose(power, expected, rel_tol=cfg["rc_onset_relative_allowance"]):
            raise AssertionError(f"RC cell onset differs on {count} cells, branch {branch}: "
                                 f"{power} vs {expected} J/s")
        rows.append({"requested_cells": count, "branch": branch, "compiled_power_j_per_s": power,
                     "cell_reference_j_per_s": expected, "continuum_fractional_deficit": 1-power/continuum})
    if [(r["requested_cells"], r["branch"]) for r in rows] != [
            (count, branch) for count in levels for branch in (-1, 1)]:
        raise ValueError("missing or misordered RC cell-onset rows")
    for branch in (-1, 1):
        bias = [r["continuum_fractional_deficit"] for r in rows if r["branch"] == branch]
        if not all(a > b > 0 for a, b in zip(bias, bias[1:])):
            raise AssertionError(f"RC cell onset does not refine to the continuum on branch {branch}: {bias}")
    for row in rows:
        print("B12 RC cell onset", row, flush=True)
    return {"continuum_j_per_s": continuum, "cases": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    results = []

    def report(mode, status, **fields):
        results.append({"check": "B12:rc-"+mode, "status": status, **fields})
        print(f"{status} B12 rc-{mode}", flush=True)

    with tempfile.TemporaryDirectory(prefix="srcsep-b12-resonance-") as temporary:
        directory = Path(temporary)
        mutations = {
            "swap": (CORE, "?Helicity::Right:Helicity::Left;", "?Helicity::Left:Helicity::Right;", "helicity"),
            "a-normalization": (CORE, "result.frequencyPerS=Pi*", "result.frequencyPerS=2*Pi*", "coefficient"),
            "b-half": (LEGACY, "(2 * gammaPrime * plasma.massDensityKgPerM3",
                       "(gammaPrime * plasma.massDensityKgPerM3", "coefficient"),
            "b-clock": (LEGACY, "band.shapeIntegralPerM / frame.gamma;",
                        "band.shapeIntegralPerM;", "coefficient"),
        }
        for mode in ("strict", "sanitized", *mutations):
            try:
                core, legacy, fault = CORE, LEGACY, ""
                if mode in mutations:
                    source, anchor, replacement, fault = mutations[mode]
                    mutant = plant(directory, mode, source, anchor, replacement)
                    core = mutant if source == CORE else CORE
                    legacy = mutant if source == LEGACY else LEGACY
                binary, run = build_and_run(directory, core, legacy, mode)
                checks = [line for line in run.stdout.splitlines() if line.startswith(("PASS ", "FAIL "))]
                expected = [f"{'FAIL' if check == fault else 'PASS'} {check} branch={branch}"
                            for branch in (-1, 1) for check in ("helicity", "coefficient")]
                passed = run.returncode == bool(fault) and checks == expected
                for line in run.stdout.splitlines():
                    print("B12 kernel", line)
                report(mode, "PASS" if passed else "FAIL", returncode=run.returncode, checks=checks)
                if mode == "strict":
                    try:
                        report("cell-onset", "PASS", metrics=cell_onset(binary, directory))
                    except AssertionError as error:
                        report("cell-onset", "FAIL", reason=str(error))
                        print(error, file=sys.stderr)
            except (OSError, ValueError, subprocess.CalledProcessError) as error:
                print(error, file=sys.stderr)
                failed = "cell-onset" if results and mode == "strict" else mode
                report(failed, "ERROR", reason=str(error))
    if args.output_dir:
        from run_b12_paired_models import write_report
        write_report(args.output_dir, {"schema": 1, "results": results})
    return int(any(row["status"] != "PASS" for row in results))


if __name__ == "__main__":
    sys.exit(main())
