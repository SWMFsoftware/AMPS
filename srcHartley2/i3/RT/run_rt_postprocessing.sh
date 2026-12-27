#!/bin/bash
# I3 RT post-processing chain for cases 3 and 5 after an AMPS run (2026-12-26): both RT models, the checks, the new
# reference JSON, Figure 4 with thin / old RT / new RT / IUVS, the regime check and the photolysis-shielding audit.
# Nothing in srcHartley2/ is written; every product goes to OUT. See MANUAL.md, section 5.5.
#
# Submit from the AMPS root (the directory that holds srcHartley2/):
#   sbatch -o /path/to/slurm_%j.out srcHartley2/i3/RT/run_rt_postprocessing.sh CAMPAIGN OUT [common options ...]
#   CAMPAIGN  directory with sa1982_vh/case{1..6}_np<NP>/production: converged SA1982_VH runs (all six cases are
#             read by the figure loader; the RT itself uses cases 3 and 5)
#   OUT       new output directory (refused if it exists)
#   common options, passed to every script: --np N (run directory names, default 128), --user-table FILE (Q(H2O)
#             and g; default ../tools/inputs/user_q_h2o_and_g_20261224.csv), --obs FILE (IUVS profiles)
#   --no-reference-check is added (a rerun is not the stored campaign) unless REFERENCE_CHECK=1.
# Environment (optional):
#   NAMES        rt_full feature sets, comma-separated (default: all 27; the reference needs "full", K4 needs
#                "legacy", K2/K3 need check_thin_limit_full, check_M256_full, check_M512_full; about 1/4 of the cost:
#                NAMES=legacy,full,check_thin_limit_full,check_M256_full,check_M512_full)
#   N_H, N_O     samples per entry (default 2560000 each, as the 2026-12-26 production)
#   OLD_RT_JSON  an existing rt_thick_correction.py output of the same runs and Q table: skips step 1
#   RT_DATE      date in the reference file name (default: today)
#   PROCS        worker processes (default: SLURM_CPUS_PER_TASK or nproc)
# Steps (logs in OUT/logs/<step>.log, times in OUT/logs/steps.txt):
#   1 rt_old     rt_thick_correction.py, 11 processes, in parallel with step 2      -> OUT/rt_old/data/rt_correction.json
#   2 rt_new     rt_full.py, the other processes                                     -> OUT/rt_new/data/rt_full_all.json
#   3 reference  make_rt_reference.py (K4 against step 1)       -> OUT/reference/{rt_reference_build,rt_correction_DATE}.json
#   4 figures    make_figure4_rt_compare.py (new RT x thin-model factors, 2026-12-27) -> OUT/figure4_compare/
#   5 regime     regime_check.py                                                     -> OUT/regime/
#   6 audit      audit_photolysis_shielding.py (FISM2 files of the case epochs)      -> OUT/audit/
# Run time with 128 CPUs on node001-024 and all sets: about 50 min (steps 1-2), 5 min (steps 3-6).
# Exit status: 0 if every step ran; 1 if a step failed (the logs say which); 2 for a usage error.
#SBATCH --job-name=i3_rt_post
#SBATCH --account=general
#SBATCH --nice=1000
#SBATCH --partition=normal128cores
#SBATCH --exclude=node[025-032]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=04:00:00
set -uo pipefail

if [ $# -lt 2 ]; then
  sed -n '6,15p' "$0"; exit 2
fi
CAMP=$(realpath "$1"); OUT=$2; shift 2
EXTRA=("$@")
cd "${SLURM_SUBMIT_DIR:-$PWD}" || exit 2
RT=srcHartley2/i3/RT
[ -f "$RT/rt_full.py" ] || { echo "run (submit) from the AMPS root: $RT/rt_full.py not found"; exit 2; }
[ -d "$CAMP/sa1982_vh" ] || { echo "$CAMP has no sa1982_vh/ directory"; exit 2; }
[ -e "$OUT" ] && { echo "$OUT exists; choose a new OUT"; exit 2; }
mkdir -p "$OUT/logs" && OUT=$(realpath "$OUT")
COMMON=(--campaign "$CAMP" "${EXTRA[@]}")
[ "${REFERENCE_CHECK:-0}" = 1 ] || COMMON+=(--no-reference-check)
PROCS=${PROCS:-${SLURM_CPUS_PER_TASK:-$(nproc)}}
DATE=${RT_DATE:-$(date +%Y%m%d)}
export MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
LOG=$OUT/logs/steps.txt

{
  echo "date_utc $(date -u +%FT%TZ)"; echo "host $(hostname)"; grep -m1 "model name" /proc/cpuinfo
  echo "slurm_job ${SLURM_JOB_ID:-none} procs $PROCS"
  echo "python $(python3 -c 'import sys,numpy,scipy,matplotlib;print(sys.version.split()[0],numpy.__version__,scipy.__version__,matplotlib.__version__)')"
  echo "amps_git_head $(GIT_OPTIONAL_LOCKS=0 git rev-parse HEAD 2>/dev/null)"
  echo "campaign $CAMP"; echo "common ${COMMON[*]}"
  echo "NAMES=${NAMES:-all} N_H=${N_H:-default} N_O=${N_O:-default} OLD_RT_JSON=${OLD_RT_JSON:-} RT_DATE=$DATE"
  sha256sum "$RT"/*.py "$RT"/tests/*.py
} > "$OUT/logs/env.txt"

step() {          # step NAME command ...: runs the command, log in OUT/logs/NAME.log, returns its exit status
  local name=$1; shift
  local t0=$SECONDS
  echo "[$(date +%T)] start $name: $*" >> "$LOG"
  "$@" > "$OUT/logs/$name.log" 2>&1
  local rc=$?
  echo "[$(date +%T)] end   $name: exit $rc after $((SECONDS - t0)) s" >> "$LOG"
  return $rc
}

# 1 + 2: the two RT models (in parallel)
PID_OLD=""
if [ -n "${OLD_RT_JSON:-}" ]; then
  OLD=$(realpath "$OLD_RT_JSON"); P_NEW=$PROCS
  echo "[$(date +%T)] rt_old: given $OLD" >> "$LOG"
else
  P_NEW=$((PROCS > 22 ? PROCS - 11 : PROCS))
  step rt_old python3 -B "$RT/rt_thick_correction.py" "${COMMON[@]}" --out "$OUT/rt_old" --processes 11 &
  PID_OLD=$!
  OLD=$OUT/rt_old/data/rt_correction.json
fi
NEWARGS=(--out "$OUT/rt_new" --tag all --processes "$P_NEW")
[ -n "${NAMES:-}" ] && NEWARGS+=(--names "$NAMES")
[ -n "${N_H:-}" ] && NEWARGS+=(--n-h "$N_H")
[ -n "${N_O:-}" ] && NEWARGS+=(--n-o "$N_O")
step rt_new python3 -B "$RT/rt_full.py" "${COMMON[@]}" "${NEWARGS[@]}"; RC_NEW=$?
RC_OLD=0
[ -n "$PID_OLD" ] && { wait "$PID_OLD"; RC_OLD=$?; }
if [ $RC_NEW -ne 0 ] || [ $RC_OLD -ne 0 ]; then
  echo "RT step failed (rt_new $RC_NEW, rt_old $RC_OLD); see $OUT/logs" | tee -a "$LOG"; exit 1
fi

# 3 checks and reference, 4 figures
step reference python3 -B "$RT/make_rt_reference.py" "${COMMON[@]}" --prod "$OUT/rt_new/data/rt_full_all.json" \
     --out "$OUT/reference" --old-reference "$OLD" --install --install-dir "$OUT/reference" --date "$DATE" || exit 1
step figures python3 -B "$RT/make_figure4_rt_compare.py" "${COMMON[@]}" --out "$OUT/figure4_compare" \
     --rt-old "$OLD" --rt-new "$OUT/reference/rt_correction_$DATE.json" || exit 1

# 5, 6 supporting diagnostics
RC=0
step regime python3 -B "$RT/regime_check.py" "${COMMON[@]}" --out "$OUT/regime" || RC=1
step audit python3 -B "$RT/audit_photolysis_shielding.py" "${COMMON[@]}" --out "$OUT/audit" || RC=1
grep -h "PASS\|FAIL\|SKIPPED" "$OUT/logs/reference.log" | sed 's/^/checks: /' >> "$LOG"
echo "[$(date +%T)] done (exit $RC); products in $OUT" >> "$LOG"
exit $RC
