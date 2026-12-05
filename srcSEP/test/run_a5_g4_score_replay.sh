#!/bin/sh
# Reuse the four independent simulator sample tables already present in
# the nightly source step. This path never launches additional replicas.
set -eu
if [ "$#" -ne 2 ]; then
    echo "usage: $0 SAMPLE_DIRECTORY OUTPUT_DIRECTORY" >&2
    exit 2
fi
src=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
samples=$1
out=$2
mkdir -p "$out"
cxx=${CXX:-g++}
python=${SRCSEP_A5_PYTHON:-/usr/bin/python3}

# Keep the earlier Python-only report (including sample hashes) and compare
# each signed z-score with the exact same accumulator used by native FWE27.
"$python" -B "$src/test/check_a5_g4_manifest.py" "$samples" "$out/g4-manifest.json"
"$cxx" -std=c++11 -O2 -Wall -Wextra -Wpedantic -Werror -I "$src/.." \
  "$src/util/sep_finite_wave_a5_g4_score.cpp" "$src/test/a5_g4_score_replay.cpp" \
  -o "$out/g4-score-replay"
"$python" -B "$src/test/replay_a5_g4_score.py" "$out/g4-score-replay" "$samples" "$out/g4-score-tables"
