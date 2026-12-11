#!/usr/bin/env python3
"""Gate T3 for the Hot C model library: runtime-input selection and rejection.

Every check derives a deck from input/test/mars-hot-carbon.in, runs the
production executable with --check-input on one rank, and compares the exit
status and message with the expectation fixed below. Positive checks select
library elements that have no frozen reference (another season, another EID
channel, an inline spectrum); they verify resolution only and produce no
science result. Negative checks must fail before the mesh is built, with a
message naming the problem.

    python3 -B srcMars/test/hot_carbon/check_library_inputs.py AMPS_EXECUTABLE OUTDIR

Status per check: PASS (expectation met), FAIL (wrong status or message),
ERROR (launcher failure). The suite passes only if every check passes.
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
BASE = (ROOT / "input/test/mars-hot-carbon.in").read_text()
END_SPECIES = "  #end species\n"


def add_to_species(text, block):
    assert text.count(END_SPECIES) == 1
    return text.replace(END_SPECIES, block + END_SPECIES)


def replace_once(text, old, new):
    assert text.count(old) == 1, old
    return text.replace(old, new)


def table_hash(name):
    match = re.search(r"#begin table: " + re.escape(name) + r"\n.*?sha256 = (\w+)", BASE, re.S)
    return match.group(1)


INLINE_OK = """    #begin case: inline-spectrum
      environment = legacy-c-aeqmin
      reaction = co-photodissociation
      source_atmosphere = AEQMIN
      spectrum = two-bin
      #begin table: two-bin
        kind = photon-spectrum
        source = illustrative input-check fixture, not physical data
        total_frequency_s-1 = 1.0e-06
        wavelength_nm = 85.0, 95.0
        frequency_s-1 = 4.0e-07, 6.0e-07
        excess_energy_eV = 2.0, 1.0
      #end table
    #end case
"""

# (name, case, deck, expected exit zero?, message that must appear)
CHECKS = [
    *[(f"reference-{case}", case, BASE, True, f"Mars replay C/{case} configuration SHA-256")
      for case in ("pdco", "pdco2", "pico", "copdr", "eidco2-permax-1561a", "eidco2-permax-1657a")],
    ("season-switch-pdco-permax", "pdco-permax", add_to_species(BASE, """    #begin case: pdco-permax
      environment = legacy-c-permax
      reaction = co-photodissociation
      source_atmosphere = PERMAX
      spectrum = PDCO-PERMAX
    #end case
"""), True, "Mars replay C/pdco-permax"),
    ("channel-switch-eid-aphmin-1279a", "eid-aphmin-1279a", add_to_species(BASE, """    #begin case: eid-aphmin-1279a
      environment = legacy-c-permax
      reaction = co2-electron-impact-dissociation
      source_atmosphere = PERMAX
      spectrum = EIDCO2-APHMIN-1279A
    #end case
"""), True, "Mars replay C/eid-aphmin-1279a"),
    ("inline-spectrum", "inline-spectrum", add_to_species(BASE, INLINE_OK), True, "Mars replay C/inline-spectrum"),
    ("unused-table-file-absent", "pdco", add_to_species(BASE, """    #begin table: never-used
      kind = photon-spectrum
      file = tables/absent-on-purpose.tbl
      sha256 = """ + "0" * 64 + """
    #end table
"""), True, "Mars replay C/pdco"),
    ("unknown-reaction", "pdco", replace_once(BASE, "reaction = co-photodissociation\n      source_atmosphere = AEQMIN\n      spectrum = PDCO-EQUMIN",
                                              "reaction = co-photo-typo\n      source_atmosphere = AEQMIN\n      spectrum = PDCO-EQUMIN"),
     False, "unknown reaction 'co-photo-typo'"),
    ("spectrum-names-no-table", "pdco", replace_once(BASE, "spectrum = PDCO-EQUMIN", "spectrum = PDCO-NOSUCH"),
     False, "names no #begin table: PDCO-NOSUCH"),
    ("spectrum-wrong-kind", "pdco", replace_once(BASE, "spectrum = PDCO-EQUMIN", "spectrum = EIDCO2-PERMAX-1561A"),
     False, "needs a table of kind photon-spectrum"),
    ("table-hash-mismatch", "pdco", replace_once(BASE, "sha256 = " + table_hash("PDCO-EQUMIN"),
                                                 "sha256 = " + ("1" if table_hash("PDCO-EQUMIN")[0] != "1" else "2")
                                                 + table_hash("PDCO-EQUMIN")[1:]),
     False, "Table SHA-256 mismatch"),
    ("table-file-missing", "pdco", replace_once(BASE, "file = tables/PDCO-EQUMIN.tbl", "file = tables/PDCO-EQUMIN-missing.tbl"),
     False, "Missing table"),
    ("file-kind-differs", "eidco2-permax-1561a", add_to_species(
        replace_once(BASE, "spectrum = EIDCO2-PERMAX-1561A", "spectrum = photon-file-as-eid"),
        f"""    #begin table: photon-file-as-eid
      kind = eid-spectrum
      file = tables/PDCO-EQUMIN.tbl
      sha256 = {table_hash("PDCO-EQUMIN")}
    #end table
"""), False, "file holds kind 'photon-spectrum'"),
    ("inline-total-differs", "inline-spectrum", add_to_species(BASE, INLINE_OK.replace("total_frequency_s-1 = 1.0e-06",
                                                                                     "total_frequency_s-1 = 1.1e-06")),
     False, "differs from the bin sum"),
    ("inline-unknown-key", "inline-spectrum", add_to_species(BASE, INLINE_OK.replace("excess_energy_eV = 2.0, 1.0",
                                                                                   "excess_energy_eV = 2.0, 1.0\n        energy_keV = 1, 2")),
     False, "key energy_keV is not part of an inline photon-spectrum table"),
    ("inline-bad-literal", "inline-spectrum", add_to_species(BASE, INLINE_OK.replace("wavelength_nm = 85.0, 95.0",
                                                                                   "wavelength_nm = 85.0, 95.0nm")),
     False, "invalid numeric literal '95.0nm'"),
    ("inline-length-mismatch", "inline-spectrum", add_to_species(BASE, INLINE_OK.replace("wavelength_nm = 85.0, 95.0",
                                                                                       "wavelength_nm = 85.0")),
     False, "photon-spectrum arrays must have equal lengths"),
    ("inline-with-sha256", "inline-spectrum", add_to_species(BASE, INLINE_OK.replace("kind = photon-spectrum\n        source",
                                                                                   "kind = photon-spectrum\n        sha256 = " + "0" * 64 + "\n        source")),
     False, "sha256 applies to a table file"),
    ("unknown-table-kind", "pdco", add_to_species(BASE, """    #begin table: odd
      kind = photon-spectra
      file = tables/PDCO-EQUMIN.tbl
      sha256 = """ + table_hash("PDCO-EQUMIN") + """
    #end table
"""), False, "unknown kind 'photon-spectra'"),
    ("spectrum-on-recombination", "copdr", replace_once(BASE, "      rate_model = Rosen\n", "      rate_model = Rosen\n      spectrum = PDCO-EQUMIN\n"),
     False, "spectrum does not apply to cop-electron-recombination"),
    ("rate-model-on-photon", "pdco", replace_once(BASE, "spectrum = PDCO-EQUMIN", "spectrum = PDCO-EQUMIN\n      rate_model = Rosen"),
     False, "rate_model applies only to recombination cases"),
    ("collision-table-missing-key", "pdco", replace_once(BASE, "    collision_o = C-O-BopGacesa\n", ""),
     False, "missing collision_o"),
    ("collision-table-wrong-kind", "pdco", replace_once(BASE, "collision_co2 = C-CO2-Gacesa", "collision_co2 = C-O-BopGacesa"),
     False, "collision_co2 needs a table of kind dcs-c-co2"),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    results = {}
    for name, case, deck, success, message in CHECKS:
        work = args.output / name
        (work / "PT/plots").mkdir(parents=True)
        (work / "mars.in").write_text(deck)
        try:
            run = subprocess.run(["mpirun", "-np", "1", str(args.executable.resolve()), "-i", "mars.in", "-case", case,
                                  "--check-input"], cwd=work, capture_output=True, text=True, timeout=600)
        except Exception as error:  # launcher problems are infrastructure errors
            results[name] = {"status": "ERROR", "reason": str(error)}
            print(f"ERROR {name}: {error}")
            continue
        output = run.stdout + run.stderr
        (work / "run.log").write_text(output)
        met = (run.returncode == 0) == success and message in output
        results[name] = {"status": "PASS" if met else "FAIL", "case": case, "expected_success": success,
                         "expected_message": message, "exit": run.returncode}
        shown = next((line for line in output.splitlines() if "Mars input:" in line), "")
        print(f"{results[name]['status']:5s} {name:34s} exit={run.returncode} {shown[:150]}")
    statuses = {entry["status"] for entry in results.values()}
    status = "ERROR" if "ERROR" in statuses else "FAIL" if "FAIL" in statuses else "PASS"
    (args.output / "result.json").write_text(json.dumps({"gate": "T3 Hot C library input checks",
                                                         "executable": str(args.executable.resolve()),
                                                         "status": status, "checks": results}, indent=2) + "\n")
    print(status)
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
