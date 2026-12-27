#!/bin/sh
# tests/verify_lagrangian_sudden.sh -- proposal §9.3 item 1: "Verify its
# sudden-start shock trajectory and integrated work analytically before using
# its smooth solution."
#
# Usage: verify_lagrangian_sudden.sh PISTON_EXE CHECK_EXE OUT_DIR
#
# Runs the independent Lagrangian reference with a sudden start (ramp 0) at the
# coarsest ladder resolution (25,600 mass intervals per 2e9 m) to 180 s, then
# checks it with amhd-reference-check-piston --mode sudden (front speed over
# 135-180 s within 0.1% of the exact M a1, wall work within 0.1% of p2 U t,
# budgets, geometry and causal buffer).
#
# On success it writes OUT_DIR/sudden_25600.verified holding the SHA-256 of the
# verified output; amhd-piston --role ramp refuses to qualify the ramp
# reference without a marker that matches that file.  Earlier outputs and
# markers are renamed with a timestamp, never overwritten or reused.
#
# Exit status (mapped by amhd-receipt --wrap): 0 verified (PASS); 1 the
# checker ran and a criterion failed (FAIL); 2 run or checker error (ERROR).
set -u
if [ $# -ne 3 ]; then
  echo "usage: $0 PISTON_EXE CHECK_EXE OUT_DIR" >&2
  exit 2
fi
exe=$1
check=$2
dir=$3
mkdir -p "$dir" || exit 2
out="$dir/sudden_25600.txt"
marker="$dir/sudden_25600.verified"
stamp=$(date +%Y%m%dT%H%M%S)
for f in "$out" "$out.partial" "$marker"; do
  if [ -e "$f" ]; then mv "$f" "$f.previous-$stamp" || exit 2; fi
done
"$exe" --intervals-per-2e9 25600 --dt-factor 1 --ramp-s 0 --t-end 180 --output "$out.partial" || {
  echo "reference sudden-start run failed" >&2
  exit 2
}
mv "$out.partial" "$out" || exit 2
"$check" --input "$out" --mode sudden
rc=$?
if [ "$rc" -eq 0 ]; then
  sha256sum "$out" | cut -d' ' -f1 > "$marker" || exit 2
  echo "verified: $out (marker $marker)"
  exit 0
fi
if [ "$rc" -eq 1 ]; then exit 1; fi
exit 2
