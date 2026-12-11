#!/usr/bin/env python3
"""Gate T1 for the Hot C library tables: runtime values equal compiled values.

For each of the 36 tables written by srcMars/C/tools/import_hotc_handoff.py,
compile table_bitwise.cpp against the original handoff header (never copied
or patched) and the production reader srcMars/C/Tables.cpp, load the table
through that reader and compare every element bit for bit. The photon tables
of the three seasons the frozen references use are also compared with the
total frequencies formerly compiled into Carbon.cpp.

Status: PASS when all 36 match; FAIL on the first mismatch; ERROR when a
compile or load fails; SKIPPED when the handoff or the tables are absent.

    python3 -B srcMars/test/hot_carbon/check_tables.py HANDOFF TABLES OUTDIR
"""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SEASONS = ("APHMIN", "APHMAX", "PERMIN", "PERMAX", "EQUMIN", "EQUMAX")
EID_CHANNELS = [(season, channel) for season in ("APHMIN", "APHMAX", "PERMIN", "PERMAX")
                for channel in ("1279A", "1329A", "1561A", "1657A")]
# Totals formerly compiled into srcMars/C/Carbon.cpp (revision 1e9ba84).
LEGACY_TOTALS = {"PDCO-EQUMIN": "1.231405400000e-06", "PDCO2-EQUMAX": "8.419412540000e-08",
                 "CO_PI-EQUMIN": "9.055472976413e-09"}


def checks(handoff):
    for prefix, folder, header in (("PDCO", "srcMars_PDCO", "PDCO_freq.h"),
                                   ("PDCO2", "srcMars_PDCO2", "PDCO2_freq.h"),
                                   ("CO_PI", "srcMars_PICO", "CO_PI_freq.h")):
        for season in SEASONS:
            name = f"{prefix}-{season}"
            flags = ["-DCHECK_PHOTON", f"-DHANDOFF_HEADER=\"{header}\"",
                     f"-D{prefix}_ACTIVE_CASE={prefix}_CASE_{season}",
                     f"-DPHOTON_DATA=_{prefix}_FREQ_TABLE_DATA_", f"-DPHOTON_LENGTH=_{prefix}_FREQ_TABLE_LENGTH_",
                     f"-I{handoff / folder}"]
            if name in LEGACY_TOTALS:
                flags.append(f"-DPHOTON_TOTAL={LEGACY_TOTALS[name]}")
            yield name, flags, []
    for season, channel in EID_CHANNELS:
        # The handoff .cpp includes "freq_data.h", which a compiler looks up
        # first next to the including file. The handoff directory holds a
        # generic freq_data.h (equal to PERMAX 1561A), so the .cpp is reached
        # through a link in the work directory, where a one-line forwarding
        # header names the channel's own header.
        stem = f"freq_data_{season}_{channel}"
        forward = f'#include "{handoff}/srcMars_EIDCO2/{stem}.h"\n'
        links = [("freq_data.h", forward), (f"{stem}.cpp", handoff / f"srcMars_EIDCO2/{stem}.cpp")]
        yield f"EIDCO2-{season}-{channel}", ["-DCHECK_EID", f"-DHANDOFF_SOURCE=\"{stem}.cpp\""], links
    yield "C-O-BopGacesa", ["-DCHECK_CO", f"-I{handoff / 'srcMars_PDCO'}"], []
    yield "C-CO2-Gacesa", ["-DCHECK_CO2", f"-I{handoff / 'srcMars_PDCO'}"], []


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("handoff", type=Path)
    parser.add_argument("tables", type=Path)
    parser.add_argument("output", type=Path, help="new work directory for binaries and result.json")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    result = {"gate": "T1 Hot C table bitwise equality", "handoff": str(args.handoff.resolve()),
              "tables": str(args.tables.resolve()), "cases": {}}
    if not args.handoff.is_dir() or not args.tables.is_dir():
        result["status"] = "SKIPPED"
        result["reason"] = "handoff or table directory absent"
    else:
        for name, flags, forwards in checks(args.handoff.resolve()):
            work = args.output / name
            work.mkdir()
            for filename, content in forwards:
                if isinstance(content, Path): (work / filename).symlink_to(content)
                else: (work / filename).write_text(content)
            table = args.tables / f"{name}.tbl"
            entry = {"table": str(table)}
            if table.is_file():
                entry["table_sha256"] = hashlib.sha256(table.read_bytes()).hexdigest()
            build = subprocess.run(["g++", "-std=c++17", "-O0", *flags, f"-I{work}", f"-I{ROOT / 'srcMars/C'}",
                                    str(ROOT / "srcMars/test/hot_carbon/table_bitwise.cpp"),
                                    str(ROOT / "srcMars/C/Tables.cpp"), "-o", str(work / "table_bitwise")],
                                   capture_output=True, text=True)
            if build.returncode:
                entry.update(status="ERROR", output=build.stderr[-2000:])
            else:
                run = subprocess.run([str(work / "table_bitwise"), str(table)], capture_output=True, text=True)
                entry["output"] = run.stdout.strip()
                entry["status"] = {0: "PASS", 1: "FAIL"}.get(run.returncode, "ERROR")
            result["cases"][name] = entry
            print(f"{entry['status']:7s} {name:22s} {entry['output'].splitlines()[-1] if entry['output'] else ''}")
        statuses = {entry["status"] for entry in result["cases"].values()}
        result["status"] = "ERROR" if "ERROR" in statuses else "FAIL" if "FAIL" in statuses else "PASS"
    (args.output / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result["status"])
    return {"PASS": 0, "SKIPPED": 0}.get(result["status"], 1)


if __name__ == "__main__":
    sys.exit(main())
