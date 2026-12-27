#!/usr/bin/env bash
# Replay a pair of completed two-step reference decks without an AMPS
# installation. Use the same C++ standard library as the MPI executable.
# std::poisson_distribution and std::normal_distribution need not consume
# the same random draws across implementations. Never replace the expected
# receipts with this program's own output.
set -euo pipefail
if (( $# < 2 || $# > 3 )); then
    echo "usage: $0 REFERENCE2_DIR FRESH_OUTPUT_DIR [GROUPED_DIR]" >&2
    exit 2
fi
root=$(cd "$(dirname "$0")/../.." && pwd)
ref=$(realpath -e "$1")
out=$(realpath -m "$2")
mkdir "$out"
args=("$ref")
if (( $# == 3 )); then args+=("$(realpath -e "$3")"); fi

# The digests alone do not attest to which physics branch ran. Verify
# launch provenance for each solver and temperature before the numerical
# comparison. Save exactly the input checksums needed by this replay.
python3 -B - "${args[@]}" > "$out/receipts.sha256" <<'PY'
import hashlib
import itertools
import json
from pathlib import Path
import sys

for i, base in enumerate(sys.argv[1:]):
    arms = ("uniform-control",) if i else ("ordinary", "uniform")
    for solver, thermal, arm in itertools.product(("native", "nodal"), ("cold", "warm"), arms):
        folder = Path(base) / f"{solver}-{thermal}-8301-{arm}"
        hashes = dict(reversed(line.split("  ", 1))
                      for line in (folder/"SHA256SUMS").read_text().splitlines())
        for name in ("run_manifest.json", "exit.json", "stdout.log", "run.in"):
            actual = hashlib.sha256((folder / name).read_bytes()).hexdigest()
            if hashes.get(name) != actual:
                raise SystemExit(f"ERROR changed receipt {folder/name}")
            print(f"{actual}  {folder/name}")
        record = json.loads((folder/"run_manifest.json").read_text())
        status = json.loads((folder/"exit.json").read_text())
        deck = (folder/"run.in").read_text().splitlines()
        if (status["returncode"] or status["mpi_processes"] != record["ranks"]
                or record["input_sha256"] != hashes["run.in"]
                or (record["solver"], record["thermal"], record["arm"],
                    record["seed"], record["steps"]) != (solver, thermal, arm, 8301, 2)
                or ("mode = uniform-control" in deck) != bool(i)
                or ("base_cells = 16" if arm == "ordinary" else "base_cells = 32") not in deck):
            raise SystemExit(f"ERROR wrong case or failed MPI exit {folder}")
PY
source_file="$root/test/particle_population/phase5_wind_inlet.cpp"
sha256sum "$source_file" "$root/src/pic/ecsim/rectangular_reservoir.h" "$0" > "$out/sources.sha256"
"${CXX:-g++}" --version > "$out/compiler.log"
"${CXX:-g++}" -std=c++17 -O3 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror \
    -I"$root/src/pic" "$source_file" -o "$out/inlet"
"$out/inlet" "${args[@]}" 2>&1 | tee "$out/inlet.log"
