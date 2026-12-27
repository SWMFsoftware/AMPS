#!/bin/sh
# tests/run_cap_campaign.sh -- makes the runs of the cap campaign of part 2,
# stage B (DECISIONS.md item 30, run matrix; item 31, reading y).  It only
# starts the program amhd-run once for every case; it judges nothing.  The
# decks and the list of cases are written by
#   amhd-test-solar-campaign --write-decks <deck-dir> --examples <examples>
# and the archives are scored afterwards by the CTest test solar.cap-campaign
# (tests/test_solar_campaign.cpp).
#
# THE STOP RULE of item 30 is not checked here.  Whoever starts this script
# has to know that every predecessor of the campaign has a PASS row and that
# the timing pilot is inside its budget; the formal stage B script does both
# before it calls this one.
#
# usage: run_cap_campaign.sh <amhd-run> <deck-dir> <campaign-dir> [<cores>]
#   <amhd-run>      the program
#   <deck-dir>      directory with cases.tsv and the decks
#   <campaign-dir>  case <case> is run into <campaign-dir>/<case>
#   <cores>         list of processor numbers separated by commas (default
#                   "0"): one case runs on each at a time (taskset).  Every
#                   run is serial; the cases are independent of each other.
#
# A case whose directory already holds a manifest of a complete run
# (exit_status=0 and run_complete=true) is left alone, so the script can be
# started again after an interruption.  A case directory in any other state
# stops the script before anything is started: nothing is ever deleted or
# overwritten here (amhd-run itself refuses an output directory that exists).
#
# Files: <campaign-dir>/logs/<case>.log (output of the run) and
# <campaign-dir>/logs/campaign.tsv (case, exit status, wall seconds).
# Exit status: 0 when every case is complete; 1 when a run ended with another
# status; 2 for a usage error or a case directory in an unknown state.
set -u
if [ $# -lt 3 ] || [ $# -gt 4 ]; then
  echo "usage: run_cap_campaign.sh <amhd-run> <deck-dir> <campaign-dir> [<cores>]" >&2
  exit 2
fi
amhd_run=$1; deck_dir=$2; campaign_dir=$3; cores=${4:-0}
[ -x "$amhd_run" ] || { echo "not a program: $amhd_run" >&2; exit 2; }
[ -f "$deck_dir/cases.tsv" ] || { echo "no cases.tsv in $deck_dir" >&2; exit 2; }
mkdir -p "$campaign_dir/logs" || exit 2

complete() {  # true when the case directory holds a complete run
  [ -f "$1/manifest.txt" ] && grep -q '^exit_status=0$' "$1/manifest.txt" && grep -q '^run_complete=true$' "$1/manifest.txt"
}

# What is still to run.  The first line of cases.tsv is its header.
todo="$campaign_dir/logs/todo.$$"
: > "$todo"
tail -n +2 "$deck_dir/cases.tsv" | while IFS="$(printf '\t')" read -r name deck compare; do
  [ -n "$name" ] || continue
  [ -f "$deck_dir/$deck" ] || { echo "the deck $deck_dir/$deck does not exist" >&2; echo "bad" >> "$todo.bad"; continue; }
  if [ -e "$campaign_dir/$name" ]; then
    if complete "$campaign_dir/$name"; then
      echo "complete, left alone: $name"
    else
      echo "the directory $campaign_dir/$name exists and does not hold a complete run; move it away first" >&2
      echo "bad" >> "$todo.bad"
    fi
    continue
  fi
  printf '%s\t%s\t%s\n' "$name" "$deck" "$compare" >> "$todo"
done
if [ -f "$todo.bad" ]; then rm -f "$todo" "$todo.bad"; exit 2; fi

run_case() {  # <core> <name> <deck> <compare>
  option=""
  [ "$4" = "1" ] && option="--compare-columns"
  start=$(date +%s)
  # shellcheck disable=SC2086
  taskset -c "$1" "$amhd_run" --input "$deck_dir/$3" --output "$campaign_dir/$2" $option > "$campaign_dir/logs/$2.log" 2>&1
  status=$?
  printf '%s\t%s\t%s\n' "$2" "$status" "$(( $(date +%s) - start ))" >> "$campaign_dir/logs/campaign.tsv"
  echo "case $2 ended with status $status"
}

# One worker per core: each takes the lines of the list that fall to it.
count=$(printf '%s' "$cores" | tr ',' '\n' | grep -c .)
[ "$count" -ge 1 ] || { echo "no cores given" >&2; rm -f "$todo"; exit 2; }
[ -f "$campaign_dir/logs/campaign.tsv" ] || printf 'case\texit_status\twall_s\n' > "$campaign_dir/logs/campaign.tsv"
worker=0
for core in $(printf '%s' "$cores" | tr ',' ' '); do
  (
    line=0
    while IFS="$(printf '\t')" read -r name deck compare; do
      if [ $(( line % count )) -eq "$worker" ]; then run_case "$core" "$name" "$deck" "$compare"; fi
      line=$(( line + 1 ))
    done < "$todo"
  ) &
  worker=$(( worker + 1 ))
done
wait
rm -f "$todo"

# Every case of the list must now be complete.
failed=0
tail -n +2 "$deck_dir/cases.tsv" | while IFS="$(printf '\t')" read -r name deck compare; do
  [ -n "$name" ] || continue
  complete "$campaign_dir/$name" || { echo "not complete: $name" >&2; echo "bad" >> "$campaign_dir/logs/incomplete.$$"; }
done
if [ -f "$campaign_dir/logs/incomplete.$$" ]; then rm -f "$campaign_dir/logs/incomplete.$$"; failed=1; fi
exit $failed
