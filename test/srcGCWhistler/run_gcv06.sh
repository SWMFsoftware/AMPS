#!/bin/bash
# GCV-06 (provisional label) -- build, run and check the k||B0 whistler test with implicit GC electrons.
# Specification and frozen acceptance criteria: README.md (same directory).
#
# Sub-commands
#   run_gcv06.sh validate <out.json>
#       oracle self-tests V1-V8 (README section 5.3); exit 2 if any fails
#   run_gcv06.sh build <amps_tree> <norm|si> <exe_out> <build_log>
#       rm -rf build; ./Config.pl -application=test/gc-whistler-<mode> $GCV06_CONFIG_KEYS; make -j$GCV06_JOBS amps
#   run_gcv06.sh run <exe> <case_id> <np> <rundir>
#       oracle make-case into <rundir> (gcv06.params, oracle.json), then mpirun -np <np> <exe> in <rundir>
#       (<rundir> must not exist: results are never overwritten)
#   run_gcv06.sh check <rundir>
#       gcv06_check.py -> <rundir>/result.json
#   run_gcv06.sh campaign
#       provenance, oracle validation and predictions, NORM and SI builds of $GCV06_TREE, all runs of
#       $GCV06_SETS at np 1 (at most $GCV06_PARALLEL concurrent single-rank runs) and $GCV06_NP4_CASES at np 4,
#       checks, summary.json.  Variables:
#         GCV06_TREE          AMPS tree to build (required; must contain this test's files)
#         GCV06_OUT           artifact directory (default <AMPS root of this script>/test_output/gc_pic/GCV-06/<UTC>)
#         GCV06_JOBS          make -j (default 8)
#         GCV06_PARALLEL      concurrent np-1 runs (default 4)
#         GCV06_SETS          case sets of oracle/gcv06_oracle.py (default "gc fo_control supp")
#         GCV06_NP4_CASES     cases repeated with mpirun -np 4 (default: README section 6.4)
#         GCV06_UNITS         unit modes to build/run (default "norm si")
#         GCV06_MPIRUN        launcher (default mpirun)
#         GCV06_CONFIG_KEYS   extra Config.pl options (default "-spice-path=nospice -spice-kernels=nospice")
#         GCV06_PREDECESSORS  JSON file {"GCV-05": "PASS", ...} recorded in summary.json (optional)
#         GCV06_DEFINITION    v2 (default: README sections 1-12), v3 (README section 14 as amended by 14.12:
#                             primary, gated; no preconditioner, tau rule, amplitude 5e-6 at |Omega_e| dt >= 10,
#                             true-residual F7) or v3b (secondary, reported only: BlockJacobiMass, NORM subset)
#
# v3 needs the Phase-1b production solver API (ECSIM::LinearSolverSettings / LinearSolverReport) in the tree;
# when it is present the build adds -compiler-option=-D_GCV06_SOLVER_V3_API_, otherwise every run is SKIPPED.
#
# Status semantics (README section 9): PASS / FAIL / ERROR / SKIPPED, one result.json per run.

set -u
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY=/usr/bin/python3
ORACLE="$SCRIPT_DIR/oracle/gcv06_oracle.py"
CHECK="$SCRIPT_DIR/oracle/gcv06_check.py"
SUMMARY="$SCRIPT_DIR/oracle/gcv06_summary.py"
JOBS="${GCV06_JOBS:-8}"
PARALLEL="${GCV06_PARALLEL:-4}"
MPIRUN="${GCV06_MPIRUN:-mpirun}"
CONFIG_KEYS="${GCV06_CONFIG_KEYS:--spice-path=nospice -spice-kernels=nospice}"
DEF="${GCV06_DEFINITION:-v2}"
case "$DEF" in v2|v3|v3b) ;; *) echo "run_gcv06.sh: GCV06_DEFINITION must be v2, v3 or v3b" >&2; exit 2 ;; esac
if [ "$DEF" = v2 ]; then
  NP4_DEFAULT="norm_gc_r100_k0.3_w1_polon_eig_a2e-05 norm_gc_r10_k0.1_w100_polon_eig_a2e-05 si_gc_r100_k0.3_w1_polon_eig_a2e-05 si_gc_r10_k0.1_w100_polon_eig_a2e-05"
else
  NP4_DEFAULT="$($PY -I "$ORACLE" list-cases --set np4 --definition "$DEF" | tr '\n' ' ')"
fi

die() { echo "run_gcv06.sh: $*" >&2; exit 2; }

cmd_validate() {
  $PY -I "$ORACLE" validate --definition "$DEF" --out "$1"
}

# Phase-1b solver API present in a tree? (README 14.2; v3 runs are SKIPPED otherwise)
solver_api_present() {
  local tree="$1"
  grep -q "LinearSolverSettings" "$tree/src/pic/pic.h" 2>/dev/null &&
  grep -q "LinearSolverReport" "$tree/src/pic/pic.h" 2>/dev/null
}

# Phase-1 GC capability present in a tree? (README section 10: GC cases are SKIPPED otherwise)
phase1_present() {
  local tree="$1"
  grep -q "Mover_ECSIM_Implicit" "$tree/src/pic/gyro/gyro_mover.h" 2>/dev/null &&
  grep -q "PolarizationEnabled" "$tree/src/pic/gyro/gyro_mover.cpp" 2>/dev/null &&
  grep -q "ComputeImplicitResponse" "$tree/src/pic/pic_field_solver_ecsim.cpp" 2>/dev/null
}

cmd_build() {
  local tree="$1" mode="$2" exe_out="$3" log="$4"
  [ -d "$tree/src/pic" ] || die "not an AMPS tree: $tree"
  [ -f "$tree/input/test/gc-whistler-$mode.input" ] || die "missing input/test/gc-whistler-$mode.input in $tree"
  [ -d "$tree/test/srcGCWhistler" ] || die "missing test/srcGCWhistler in $tree"
  mkdir -p "$(dirname "$exe_out")" "$(dirname "$log")"
  (
    cd "$tree" || exit 2
    echo "# GCV-06 build: tree=$tree mode=$mode jobs=$JOBS config_keys='$CONFIG_KEYS' start=$(date -u +%FT%TZ)"
    rm -rf build amps
    ./Config.pl -application=test/gc-whistler-$mode $CONFIG_KEYS || exit 10
    make -j"$JOBS" amps || exit 11
    [ -x amps ] || exit 12
    echo "# GCV-06 build: done $(date -u +%FT%TZ)"
  ) > "$log" 2>&1
  local rc=$?
  if [ $rc -ne 0 ]; then echo "build FAILED (rc=$rc), see $log" >&2; return $rc; fi
  cp "$tree/amps" "$exe_out" || return 13
  sha256sum "$exe_out" >> "$log"
  return 0
}

cmd_run() {
  local exe="$1" cid="$2" np="$3" rundir="$4"
  [ -x "$exe" ] || die "no executable $exe"
  [ -e "$rundir" ] && die "run directory exists (results are never overwritten): $rundir"
  mkdir -p "$rundir/PT/plots" || return 2
  if ! $PY -I "$ORACLE" make-case --definition "$DEF" --case "$cid" --out "$rundir" > "$rundir/oracle.log" 2>&1; then
    echo 99 > "$rundir/exit_code"
    echo '{"status":"ERROR","reason":"oracle make-case failed, see oracle.log"}' > "$rundir/result.json"
    return 0
  fi
  local t0 t1 rc
  t0=$(date -u +%FT%TZ)
  # stdin from /dev/null: mpirun must not consume the job list of the calling loop
  ( cd "$rundir" && OMP_NUM_THREADS=1 $MPIRUN -np "$np" "$exe" > stdout.log 2> stderr.log < /dev/null )
  rc=$?
  t1=$(date -u +%FT%TZ)
  echo "$rc" > "$rundir/exit_code"
  $PY -I - "$rundir/run_manifest.json" "$exe" "$cid" "$np" "$t0" "$t1" "$rc" "$MPIRUN" <<'EOF'
import json, sys, hashlib, socket, platform, os
out, exe, cid, np_, t0, t1, rc, mpirun = sys.argv[1:]
d = os.path.dirname(out)
h = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
json.dump({"test": "GCV-06 (provisional)", "case": cid, "executable": exe, "executable_sha256": h(exe),
           "mpi_ranks": int(np_), "omp_threads": 1, "command": "%s -np %s %s" % (mpirun, np_, exe),
           "start_utc": t0, "end_utc": t1, "exit_code": int(rc), "host": socket.gethostname(),
           "platform": platform.platform(), "params_sha256": h(os.path.join(d, "gcv06.params")),
           "oracle_json_sha256": h(os.path.join(d, "oracle.json")),
           "random_seed": "rnd_seed(100); no random numbers are used (quiet start)",
           "definition": os.environ.get("GCV06_DEFINITION", "v2"),
           "external_data": "none"}, open(out, "w"), indent=1)
EOF
  return 0
}

cmd_check() {
  local rundir="$1"
  if ! $PY -I -c "import numpy" 2>/dev/null; then
    echo '{"status":"SKIPPED","reason":"python3 -I cannot import numpy"}' > "$rundir/result.json"; return 0
  fi
  [ -f "$rundir/result.json" ] && grep -q '"oracle make-case failed' "$rundir/result.json" && return 0
  $PY -I "$CHECK" --rundir "$rundir" > "$rundir/check.log" 2>&1 \
    || echo '{"status":"ERROR","reason":"checker failed, see check.log"}' > "$rundir/result.json"
  # compress the bulky profile file after the check (kept, never deleted)
  [ -f "$rundir/gcv06_prof.dat" ] && gzip -9 "$rundir/gcv06_prof.dat"
  return 0
}

skip_run() {  # rundir reason
  mkdir -p "$1"
  $PY -I -c 'import json,sys; json.dump({"status":"SKIPPED","reason":sys.argv[2],"case":sys.argv[3]},open(sys.argv[1],"w"),indent=1)' \
    "$1/result.json" "$2" "$(basename "$1")"
}

record_tree() {  # tree outdir
  local tree="$1" out="$2"
  {
    echo "tree: $tree"
    echo "HEAD: $(git -C "$tree" rev-parse HEAD 2>/dev/null)"
    echo "--- git status --short"; git -C "$tree" status --short 2>/dev/null
    echo "--- git diff --stat"; git -C "$tree" diff --stat 2>/dev/null
  } > "$out/tree.txt"
  git -C "$tree" diff > "$out/tree.diff" 2>/dev/null
  ( cd "$tree" && sha256sum src/pic/pic_field_solver_ecsim.cpp src/pic/pic_mover_boris.cpp src/pic/pic_mover.cpp \
      src/pic/pic_gyrokinetic.cpp src/pic/gyro/gyro_mover.cpp src/pic/gyro/gyro_mover.h src/pic/gyro/gc_implicit_response.h \
      src/pic/pic.h src/pic/ecsim/get_stencil.cpp src/pic/ecsim/update_rhs.cpp src/pic/pic_time_step.cpp \
      src/pic/units/pic_units_normalization.h src/pic/units/units.cpp src/pic/picGlobal.dfn \
      src/general/constants.h src/general/constants.AtomicData.h input/species.input \
      srcInterface/LinearSystemCornerNode.h share/Library/src/linear_solver_wrapper.f90 \
      input/test/gc-whistler-norm.input input/test/gc-whistler-si.input \
      test/srcGCWhistler/*.cpp test/srcGCWhistler/*.dfn test/srcGCWhistler/makefile ) > "$out/tree_sha256.txt" 2>&1
}

cmd_campaign() {
  [ -n "${GCV06_TREE:-}" ] || die "set GCV06_TREE"
  local root; root="$(cd "$SCRIPT_DIR/../.." && pwd)"
  local OUT="${GCV06_OUT:-$root/test_output/gc_pic/GCV-06/$(date -u +%Y%m%dT%H%M%SZ)}"
  [ -e "$OUT" ] && die "artifact directory exists: $OUT"
  mkdir -p "$OUT/provenance" "$OUT/build" "$OUT/runs" "$OUT/bin" "$OUT/oracle" || die "cannot create $OUT"
  echo "artifacts: $OUT"
  command -v "$MPIRUN" >/dev/null || { echo '{"status":"SKIPPED","reason":"no mpirun"}' > "$OUT/summary.json"; return 0; }
  $PY -I -c "import numpy" 2>/dev/null || { echo '{"status":"SKIPPED","reason":"no numpy"}' > "$OUT/summary.json"; return 0; }

  record_tree "$GCV06_TREE" "$OUT/provenance"
  ( cd "$SCRIPT_DIR" && sha256sum README.md main.cpp main_lib.cpp makefile *.dfn run_gcv06.sh oracle/*.py ) > "$OUT/provenance/test_files_sha256.txt"
  { echo "host: $(hostname)"; uname -a; echo "nproc: $(nproc)"; uptime
    echo "--- mpicxx"; mpicxx --version 2>&1 | head -2; mpicxx --showme 2>&1 | head -1
    echo "--- mpif90"; mpif90 --version 2>&1 | head -1
    echo "--- mpirun"; $MPIRUN --version 2>&1 | head -2
    echo "--- python"; $PY -I -c "import sys,numpy; print(sys.version); print('numpy', numpy.__version__)"
  } > "$OUT/provenance/env.txt" 2>&1
  [ -n "${GCV06_PREDECESSORS:-}" ] && cp "$GCV06_PREDECESSORS" "$OUT/provenance/predecessors.json"

  # oracle self-validation: an oracle failure makes every run an ERROR
  if ! cmd_validate "$OUT/oracle/validate.json" > "$OUT/oracle/validate.log" 2>&1; then
    echo '{"status":"ERROR","reason":"oracle self-validation failed, see oracle/validate.log"}' > "$OUT/summary.json"
    return 0
  fi
  $PY -I "$ORACLE" predict --definition "$DEF" --out "$OUT/oracle/predictions.json" > /dev/null 2>&1

  local gcok=1
  phase1_present "$GCV06_TREE" || gcok=0
  echo "phase1_gc_present $gcok" > "$OUT/provenance/capability.txt"
  echo "definition $DEF" >> "$OUT/provenance/capability.txt"
  local solverok=1
  if [ "$DEF" != v2 ]; then
    if solver_api_present "$GCV06_TREE"; then
      CONFIG_KEYS="$CONFIG_KEYS -compiler-option=-D_GCV06_SOLVER_V3_API_"
    else
      solverok=0
    fi
    echo "phase1b_solver_api_present $solverok" >> "$OUT/provenance/capability.txt"
  fi

  local units="${GCV06_UNITS:-norm si}"
  local sets_default="gc fo_control supp"
  [ "$DEF" = v3b ] && sets_default="v3b_subset"
  local sets="${GCV06_SETS:-$sets_default}"
  local np4="${GCV06_NP4_CASES:-$NP4_DEFAULT}"
  local u
  for u in $units; do
    cmd_build "$GCV06_TREE" "$u" "$OUT/bin/amps_$u" "$OUT/build/$u.log" || echo "$u" >> "$OUT/build/FAILED"
  done

  # job list: "<exe-or-SKIP> <case> <np> <rundir>"
  local jobs="$OUT/jobs.txt"; : > "$jobs"
  local set cid unit
  for set in $sets; do
    for cid in $($PY -I "$ORACLE" list-cases --set "$set" --definition "$DEF"); do
      unit="${cid%%_*}"
      case " $units " in *" $unit "*) ;; *) continue ;; esac
      echo "$cid 1" >> "$jobs.raw"
    done
  done
  for cid in $np4; do
    unit="${cid%%_*}"
    case " $units " in *" $unit "*) echo "$cid 4" >> "$jobs.np4" ;; esac
  done
  sort -u "$jobs.raw" > "$jobs"; rm -f "$jobs.raw"

  local line np rundir
  run_one() {  # cid np
    local cid="$1" np="$2" unit="${1%%_*}" rundir="$OUT/runs/${1}_np$2"
    if [ -f "$OUT/build/FAILED" ] && grep -qx "$unit" "$OUT/build/FAILED"; then
      mkdir -p "$rundir"; echo '{"status":"ERROR","reason":"build failed"}' > "$rundir/result.json"; return 0
    fi
    case "$cid" in
      *_gc_*) if [ "$gcok" != 1 ]; then skip_run "$rundir" "Phase-1 GC capability (Mover_ECSIM_Implicit, PolarizationEnabled, GC ProcessCell response) not present in $GCV06_TREE"; return 0; fi ;;
    esac
    if [ "$solverok" != 1 ]; then skip_run "$rundir" "Phase-1b solver API (ECSIM::LinearSolverSettings / LinearSolverReport) not present in $GCV06_TREE (definition v3)"; return 0; fi
    cmd_run "$OUT/bin/amps_$unit" "$cid" "$np" "$rundir"
    cmd_check "$rundir"
  }
  export -f run_one cmd_run cmd_check skip_run die
  export OUT gcok solverok GCV06_TREE PY ORACLE CHECK MPIRUN DEF GCV06_DEFINITION="$DEF"
  # np-1 runs, PARALLEL at a time
  awk '{print $1}' "$jobs" | xargs -P "$PARALLEL" -I{} bash -c 'run_one {} 1'
  # np-4 runs, one at a time
  [ -f "$jobs.np4" ] && while read -r cid np; do run_one "$cid" "$np"; done < "$jobs.np4"

  $PY -I "$SUMMARY" --runs "$OUT/runs" --definition "$DEF" ${GCV06_PREDECESSORS:+--predecessors "$GCV06_PREDECESSORS"} --out "$OUT/summary.json"
}

case "${1:-}" in
  validate) shift; cmd_validate "$@" ;;
  build)    shift; cmd_build "$@" ;;
  run)      shift; cmd_run "$@" ;;
  check)    shift; cmd_check "$@" ;;
  campaign) shift; cmd_campaign "$@" ;;
  *) sed -n 2,30p "$0"; exit 2 ;;
esac
