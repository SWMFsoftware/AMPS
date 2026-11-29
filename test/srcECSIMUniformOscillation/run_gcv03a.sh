#!/bin/bash
# GCV-03a (provisional) -- build, run and check the uniform ECSIM oscillation test.
# See README.md (same directory) for the specification and the frozen acceptance criteria.
#
# Sub-commands
#   run_gcv03a.sh build <amps_tree> <norm|si> <exe_out> <build_log>
#       rm -rf build; ./Config.pl -application=test/ecsim-uniform-oscillation-<mode>; make -j$GCV03A_JOBS amps
#       (the tree must contain test/srcECSIMUniformOscillation and input/test/ecsim-uniform-oscillation-*.input)
#   run_gcv03a.sh run <exe> <norm|si> <np> <rundir>
#       runs the executable with mpirun -np <np> in <rundir> (created; must not exist)
#   run_gcv03a.sh check <rundir> <norm|si> <label>
#       oracle + checker -> <rundir>/oracle.json, <rundir>/result.json
#   run_gcv03a.sh all
#       full campaign: two trees (pristine, fixed) x {norm,si} builds, np 1 and 4 runs, checks,
#       bit-wise NORM comparison, summary.json.  Variables:
#         GCV03A_PRISTINE_TREE, GCV03A_FIXED_TREE  AMPS checkouts to build (required)
#         GCV03A_PATCH        patch applied to the fixed tree (optional, hashed for provenance)
#         GCV03A_OUT          artifact directory (default <AMPS root of this script>/test_output/gc_pic/GCV-03a/<UTC timestamp>)
#         GCV03A_BIN          directory for the executables (default $GCV03A_OUT/bin)
#         GCV03A_JOBS         make -j per build (default 4; the two trees build concurrently)
#         GCV03A_NPLIST       MPI layouts (default "1 4")
#         GCV03A_MPIRUN       launcher (default mpirun)
#         GCV03A_CONFIG_KEYS  extra Config.pl options of every build (default none), e.g.
#                             "-spice-path=nospice -spice-kernels=nospice" in the nightly (README section 13)
#
# Status semantics (README section 9): PASS / FAIL / ERROR / SKIPPED, one result.json per run.

set -u
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY=/usr/bin/python3
ORACLE="$SCRIPT_DIR/oracle/gcv03a_oracle.py"
CHECK="$SCRIPT_DIR/oracle/gcv03a_check.py"
JOBS="${GCV03A_JOBS:-4}"
MPIRUN="${GCV03A_MPIRUN:-mpirun}"

die() { echo "run_gcv03a.sh: $*" >&2; exit 2; }

params_of() {  # mode -> parameter file of this script's directory
  case "$1" in
    norm) echo "$SCRIPT_DIR/gcv03a_params_norm.txt" ;;
    si)   echo "$SCRIPT_DIR/gcv03a_params_si.txt" ;;
    *) die "unknown mode $1" ;;
  esac
}

cmd_build() {
  local tree="$1" mode="$2" exe_out="$3" log="$4"
  [ -d "$tree/src/pic" ] || die "not an AMPS tree: $tree"
  [ -f "$tree/input/test/ecsim-uniform-oscillation-$mode.input" ] || die "missing input/test/ecsim-uniform-oscillation-$mode.input in $tree"
  [ -d "$tree/test/srcECSIMUniformOscillation" ] || die "missing test/srcECSIMUniformOscillation in $tree"
  mkdir -p "$(dirname "$exe_out")" "$(dirname "$log")"
  (
    cd "$tree" || exit 2
    echo "# GCV-03a build: tree=$tree mode=$mode jobs=$JOBS config_keys='${GCV03A_CONFIG_KEYS:-}' start=$(date -u +%FT%TZ)"
    rm -rf build amps
    # GCV03A_CONFIG_KEYS (default empty): extra Config.pl options, e.g. the nightly's SPICE-free configuration
    ./Config.pl -application=test/ecsim-uniform-oscillation-$mode ${GCV03A_CONFIG_KEYS:-} || exit 10
    make -j"$JOBS" amps || exit 11
    [ -x amps ] || exit 12
    echo "# GCV-03a build: done $(date -u +%FT%TZ)"
  ) > "$log" 2>&1
  local rc=$?
  if [ $rc -ne 0 ]; then echo "build FAILED (rc=$rc), see $log" >&2; return $rc; fi
  cp "$tree/amps" "$exe_out" || return 13
  sha256sum "$exe_out" >> "$log"
  return 0
}

cmd_run() {
  local exe="$1" mode="$2" np="$3" rundir="$4"
  [ -x "$exe" ] || die "no executable $exe"
  [ -e "$rundir" ] && die "run directory exists (results are never overwritten): $rundir"
  mkdir -p "$rundir/PT/plots" || return 2
  cp "$(params_of "$mode")" "$rundir/gcv03a.params"
  local t0 t1 rc
  t0=$(date -u +%FT%TZ)
  ( cd "$rundir" && OMP_NUM_THREADS=1 $MPIRUN -np "$np" "$exe" > stdout.log 2> stderr.log )
  rc=$?
  t1=$(date -u +%FT%TZ)
  echo "$rc" > "$rundir/exit_code"
  $PY -I - "$rundir/run_manifest.json" "$exe" "$mode" "$np" "$t0" "$t1" "$rc" "$MPIRUN" <<'EOF'
import json, sys, hashlib, socket, platform, os
out, exe, mode, np_, t0, t1, rc, mpirun = sys.argv[1:]
h = hashlib.sha256(open(exe, "rb").read()).hexdigest()
ph = hashlib.sha256(open(os.path.join(os.path.dirname(out), "gcv03a.params"), "rb").read()).hexdigest()
json.dump({"test": "GCV-03a (provisional)", "executable": exe, "executable_sha256": h,
           "unit_mode": mode, "mpi_ranks": int(np_), "omp_threads": 1,
           "command": "%s -np %s %s" % (mpirun, np_, exe), "start_utc": t0, "end_utc": t1,
           "exit_code": int(rc), "host": socket.gethostname(), "platform": platform.platform(),
           "params_sha256": ph, "random_seed": "rnd_seed(100); no random numbers used",
           "external_data": "none"}, open(out, "w"), indent=1)
EOF
  return 0
}

cmd_check() {
  local rundir="$1" mode="$2" label="$3"
  local rc
  rc=$(cat "$rundir/exit_code" 2>/dev/null || echo 99)
  if ! $PY -I -c "import numpy" 2>/dev/null; then
    echo '{"status":"SKIPPED","reason":"python3 -I cannot import numpy"}' > "$rundir/result.json"; return 0
  fi
  $PY -I "$ORACLE" "$rundir/gcv03a.params" "$rundir/oracle.json" > "$rundir/oracle.log" 2>&1
  if [ $? -ne 0 ]; then
    echo '{"status":"ERROR","reason":"oracle failed, see oracle.log"}' > "$rundir/result.json"; return 0
  fi
  $PY -I "$CHECK" --params "$rundir/gcv03a.params" --oracle "$rundir/oracle.json" --rundir "$rundir" \
      --label "$label" --exit-code "$rc" --out "$rundir/result.json" > "$rundir/check.log" 2>&1 \
    || echo '{"status":"ERROR","reason":"checker failed, see check.log"}' > "$rundir/result.json"
  return 0
}

record_tree() {  # tree name outdir
  local tree="$1" name="$2" out="$3"
  {
    echo "tree: $tree"
    echo "HEAD: $(git -C "$tree" rev-parse HEAD 2>/dev/null)"
    echo "--- git status --short"; git -C "$tree" status --short 2>/dev/null
    echo "--- git diff --stat"; git -C "$tree" diff --stat 2>/dev/null
  } > "$out/tree_$name.txt"
  git -C "$tree" diff > "$out/tree_$name.diff" 2>/dev/null
  ( cd "$tree" && sha256sum src/pic/pic_field_solver_ecsim.cpp src/pic/pic_mover_boris.cpp src/pic/pic_mover.cpp \
      src/pic/ecsim/get_stencil.cpp src/pic/ecsim/update_rhs.cpp src/pic/pic_time_step.cpp \
      src/pic/units/pic_units_normalization.h src/pic/units/units.cpp src/pic/picGlobal.dfn \
      src/general/constants.h src/general/constants.AtomicData.h src/general/global.h input/species.input \
      srcInterface/LinearSystemCornerNode.h share/Library/src/linear_solver_wrapper.f90 \
      input/test/ecsim-uniform-oscillation-norm.input input/test/ecsim-uniform-oscillation-si.input \
      test/srcECSIMUniformOscillation/*.cpp test/srcECSIMUniformOscillation/*.dfn ) > "$out/tree_${name}_sha256.txt" 2>&1
}

cmd_all() {
  [ -n "${GCV03A_PRISTINE_TREE:-}" ] && [ -n "${GCV03A_FIXED_TREE:-}" ] || die "set GCV03A_PRISTINE_TREE and GCV03A_FIXED_TREE"
  local root; root="$(cd "$SCRIPT_DIR/../.." && pwd)"
  local OUT="${GCV03A_OUT:-$root/test_output/gc_pic/GCV-03a/$(date -u +%Y%m%dT%H%M%SZ)}"
  [ -e "$OUT" ] && die "artifact directory exists: $OUT"
  local BIN="${GCV03A_BIN:-$OUT/bin}"
  mkdir -p "$OUT/provenance" "$OUT/build" "$OUT/runs" "$BIN" || die "cannot create $OUT"
  echo "artifacts: $OUT"

  command -v "$MPIRUN" >/dev/null || { echo '{"status":"SKIPPED","reason":"no mpirun"}' > "$OUT/summary.json"; return 0; }

  # provenance
  record_tree "$GCV03A_PRISTINE_TREE" pristine "$OUT/provenance"
  record_tree "$GCV03A_FIXED_TREE" fixed "$OUT/provenance"
  [ -n "${GCV03A_PATCH:-}" ] && { sha256sum "$GCV03A_PATCH" > "$OUT/provenance/patch_sha256.txt"; cp "$GCV03A_PATCH" "$OUT/provenance/"; }
  ( cd "$SCRIPT_DIR" && sha256sum README.md main.cpp main_lib.cpp makefile *.dfn *.txt run_gcv03a.sh oracle/*.py ) > "$OUT/provenance/test_files_sha256.txt"
  { echo "host: $(hostname)"; uname -a; echo "nproc: $(nproc)"; uptime
    echo "--- mpicxx"; mpicxx --version 2>&1 | head -2; mpicxx --showme 2>&1 | head -1
    echo "--- mpif90"; mpif90 --version 2>&1 | head -1
    echo "--- mpirun"; $MPIRUN --version 2>&1 | head -2
    echo "--- python"; $PY -I -c "import sys,numpy; print(sys.version.split()[0], 'numpy', numpy.__version__)"
  } > "$OUT/provenance/tools.txt" 2>&1
  for t in "$GCV03A_PRISTINE_TREE" "$GCV03A_FIXED_TREE"; do
    for f in $(cd "$SCRIPT_DIR" && ls README.md main.cpp main_lib.cpp makefile *.dfn *.txt run_gcv03a.sh oracle/*.py); do
      cmp -s "$SCRIPT_DIR/$f" "$t/test/srcECSIMUniformOscillation/$f" || die "tree $t has a different copy of $f"
    done
  done

  # builds: one chain per tree, the two chains concurrently
  local variant tree mode
  for variant in pristine fixed; do
    [ $variant = pristine ] && tree="$GCV03A_PRISTINE_TREE" || tree="$GCV03A_FIXED_TREE"
    (
      for mode in norm si; do
        cmd_build "$tree" "$mode" "$BIN/amps_${variant}_${mode}" "$OUT/build/${variant}_${mode}.log"
        echo $? > "$OUT/build/${variant}_${mode}.rc"
      done
    ) &
  done
  wait

  # runs and checks
  local np rundir label
  for variant in pristine fixed; do
    for mode in norm si; do
      for np in ${GCV03A_NPLIST:-1 4}; do
        label="${variant}_${mode}_np${np}"
        rundir="$OUT/runs/$label"
        if [ "$(cat "$OUT/build/${variant}_${mode}.rc")" != 0 ]; then
          mkdir -p "$rundir"; echo '{"status":"ERROR","reason":"build failed"}' > "$rundir/result.json"; continue
        fi
        echo "running $label"
        cmd_run "$BIN/amps_${variant}_${mode}" "$mode" "$np" "$rundir"
        cmd_check "$rundir" "$mode" "$label"
      done
    done
  done

  # summary
  $PY -I - "$OUT" <<'EOF'
import json, os, sys, filecmp, glob
out = sys.argv[1]
expected = {"pristine_norm": "PASS", "pristine_si": "FAIL", "fixed_norm": "PASS", "fixed_si": "PASS"}
runs = {}
for d in sorted(glob.glob(os.path.join(out, "runs", "*"))):
    lab = os.path.basename(d)
    try:
        r = json.load(open(os.path.join(d, "result.json")))
    except Exception as e:
        r = {"status": "ERROR", "reason": "no result.json: %s" % e}
    key = lab.rsplit("_np", 1)[0]
    runs[lab] = {"status": r.get("status"), "expected": expected.get(key),
                 "as_expected": r.get("status") == expected.get(key),
                 "first_failing_criterion": r.get("first_failing_criterion"),
                 "metrics": {k: v for k, v in r.get("metrics", {}).items() if not isinstance(v, list)},
                 "errors": r.get("errors", r.get("reason"))}
bitwise = {}
for mode in ("norm", "si"):
    nps = sorted({lab.rsplit("_np", 1)[1] for lab in runs if lab.startswith("pristine_%s_" % mode)})
    for np_ in nps:
        a = os.path.join(out, "runs", "pristine_%s_np%s" % (mode, np_), "gcv03a_diag.dat")
        b = os.path.join(out, "runs", "fixed_%s_np%s" % (mode, np_), "gcv03a_diag.dat")
        if os.path.isfile(a) and os.path.isfile(b):
            bitwise["pristine_vs_fixed_%s_np%s" % (mode, np_)] = filecmp.cmp(a, b, shallow=False)
counts = {}
for v in runs.values():
    counts[v["status"]] = counts.get(v["status"], 0) + 1
s = {"test": "GCV-03a (provisional)", "artifact_dir": out, "counts": counts, "runs": runs,
     "bitwise_identical_diag": bitwise,
     "all_as_expected": all(v["as_expected"] for v in runs.values()) and bitwise.get("pristine_vs_fixed_norm_np1", False)}
json.dump(s, open(os.path.join(out, "summary.json"), "w"), indent=1)
print(json.dumps({"counts": counts, "bitwise": bitwise,
                  "statuses": {k: (v["status"], v["expected"]) for k, v in runs.items()}}, indent=1))
EOF
}

case "${1:-}" in
  build) shift; [ $# -eq 4 ] || die "usage: build <tree> <norm|si> <exe_out> <log>"; cmd_build "$@" ;;
  run)   shift; [ $# -eq 4 ] || die "usage: run <exe> <norm|si> <np> <rundir>"; cmd_run "$@" ;;
  check) shift; [ $# -eq 3 ] || die "usage: check <rundir> <norm|si> <label>"; cmd_check "$@" ;;
  all)   cmd_all ;;
  *) sed -n '2,30p' "$0"; exit 2 ;;
esac
