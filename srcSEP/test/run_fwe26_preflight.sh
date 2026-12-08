#!/bin/sh
# Reproducible Extended engineering preflight. Keep it out of the nightly:
# this checks full replica paths from a separate, bounded seed, never power.
set -eu
root=$(CDPATH= cd -- "$(dirname "$0")/../.." && pwd)
base=${1:-"$root/test_output/srcSEP"}
mkdir -p "$base"
dir=$(mktemp -d "$(cd "$base" && pwd)/fwe26-preflight.XXXXXXXX")
cd "$root"
python=${SRCSEP_A5_PYTHON:-/usr/bin/python3}
echo "FWE26 bounded preflight artifacts in $dir"
for layout in strict sanitized; do
  target="$dir/$layout/fwe26"
  mkdir -p "$dir/$layout"
  make -j"${JOBS:-4}" -f srcSEP/test/fwe26_cases.mk MODE="$layout" OUT="$dir/$layout" "$target" > "$dir/$layout/build.log" 2>&1
  "$python" -B srcSEP/test/run_fwe26_engine.py predecessor "$dir/$layout/predecessor" --binary "$target" --layout "$layout"
  for count in 1 2 8; do
    "$python" -B srcSEP/test/run_fwe26_engine.py bounded "$dir/$layout/s$count" --binary "$target" --layout "$layout" --shards "$count"
  done
done
"$python" -B srcSEP/test/compare_fwe26_partitions.py "$dir" --output "$dir/partitions.json"
