#!/bin/bash
# GCV-05 / GCV-03 (provisional) -- build, run and check the uniform GC-electron / full-orbit-ion ECSIM test.
# See README.md (same directory) for the specification and the frozen acceptance criteria.
#
# Sub-commands
#   run_gcv05.sh build <amps_tree> <norm|si> <exe_out> <build_log>
#       rm -rf build srcTemp amps; ./Config.pl -application=test/gc-uniform-oscillation-<mode> $GCV05_CONFIG_KEYS;
#       make -j$GCV05_JOBS amps   (the tree must contain test/srcGCUniformOscillation and the two input files)
#   run_gcv05.sh run <exe> <params_file> <on|off> <np> <rundir>
#       copies <params_file> to <rundir>/gcv05.params with the line 'polarization on' replaced by
#       'polarization <on|off>' (exactly one such line must exist), runs mpirun -np <np> in <rundir>
#       (created; must not exist), writes run_manifest.json
#   run_gcv05.sh check <rundir> <label> [v1|v2|v3]
#       oracle + checker of the test definition (default v1; v2 = README section 18; v3 = README section 21)
#       -> oracle.json, result.json
#   run_gcv05.sh all
#       full campaign: NORM and SI builds of $GCV05_TREE; for each test definition in $GCV05_DEFINITIONS
#       (v1: gcv05_params_*, oracle/gcv05_check.py; v2: gcv05v2_params_*, oracle/gcv05_check_v2.py;
#       v3: gcv05v3_params_*, oracle/gcv05_check_v3.py), unit mode,
#       case C1-C4 and polarization on/off a run with np 1, and with np 4 for polarization on, in
#       runs/<def>_<mode>_<case>_pol<on|off>_np<N>; checks; np1-vs-np4 comparison; summary.json.
#       Variables:
#         GCV05_TREE         AMPS checkout to build (required; Config.pl reconfigures it)
#         GCV05_OUT          artifact directory (default <AMPS root of this script>/test_output/gc_pic/GCV-05/<UTC>)
#         GCV05_JOBS         make -j (default 8)
#         GCV05_NP4_POL      polarization values that also run with np 4 (default "on")
#         GCV05_CASES        cases (default "c1 c2 c3 c4")
#         GCV05_DEFINITIONS  test definitions (default "v1 v2 v3"; "v3c" = v3 runs checked by v3 and by the
#                            Phase-1c item A7, README section 23, result_a7.json per run)
#         GCV05_REFERENCE    optional earlier campaign directory: the v1/v2 output files of runs with the same label
#                            are compared byte by byte (information: the solver defaults must reproduce them)
#       summary.json also holds "phase1_gate": the GCV-05 Phase-1 gate of README 21.7 (user decision) over the 24 v3
#       runs (C1-C3 all criteria; C4 G1, G2, A3, A6; excluded C4 items listed as ERROR, not decidable)
#         GCV05_MPIRUN       launcher (default mpirun)
#         GCV05_CONFIG_KEYS  extra Config.pl options (default "-spice-path=nospice")
#
# Status semantics (README section 9): PASS / FAIL / ERROR / SKIPPED, one result.json per run.

set -u
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY=/usr/bin/python3
ORACLE="$SCRIPT_DIR/oracle/gcv05_oracle.py"
CHECK="$SCRIPT_DIR/oracle/gcv05_check.py"
CHECK_V2="$SCRIPT_DIR/oracle/gcv05_check_v2.py"
CHECK_V3="$SCRIPT_DIR/oracle/gcv05_check_v3.py"
CHECK_A7="$SCRIPT_DIR/oracle/gcv05_check_energy_p1c.py"
JOBS="${GCV05_JOBS:-8}"
MPIRUN="${GCV05_MPIRUN:-mpirun}"
CONFIG_KEYS="${GCV05_CONFIG_KEYS:--spice-path=nospice}"

die() { echo "run_gcv05.sh: $*" >&2; exit 2; }

cmd_build() {
  local tree="$1" mode="$2" exe_out="$3" log="$4"
  [ -d "$tree/src/pic" ] || die "not an AMPS tree: $tree"
  [ -f "$tree/input/test/gc-uniform-oscillation-$mode.input" ] || die "missing input/test/gc-uniform-oscillation-$mode.input in $tree"
  [ -d "$tree/test/srcGCUniformOscillation" ] || die "missing test/srcGCUniformOscillation in $tree"
  mkdir -p "$(dirname "$exe_out")" "$(dirname "$log")"
  (
    cd "$tree" || exit 2
    echo "# GCV-05 build: tree=$tree mode=$mode jobs=$JOBS config_keys='$CONFIG_KEYS' start=$(date -u +%FT%TZ)"
    rm -rf build srcTemp amps
    ./Config.pl -application=test/gc-uniform-oscillation-$mode $CONFIG_KEYS || exit 10
    make -j"$JOBS" amps || exit 11
    [ -x amps ] || exit 12
    echo "# GCV-05 build: done $(date -u +%FT%TZ)"
  ) > "$log" 2>&1
  local rc=$?
  if [ $rc -ne 0 ]; then echo "build FAILED (rc=$rc), see $log" >&2; return $rc; fi
  cp "$tree/amps" "$exe_out" || return 13
  sha256sum "$exe_out" >> "$log"
  return 0
}

cmd_run() {
  local exe="$1" params="$2" pol="$3" np="$4" rundir="$5"
  [ -x "$exe" ] || die "no executable $exe"
  [ -f "$params" ] || die "no parameter file $params"
  case "$pol" in on|off) ;; *) die "polarization must be on or off" ;; esac
  [ -e "$rundir" ] && die "run directory exists (results are never overwritten): $rundir"
  [ "$(grep -c '^polarization on$' "$params")" = 1 ] || die "$params must contain exactly one line 'polarization on'"
  mkdir -p "$rundir/PT/plots" || return 2
  sed "s/^polarization on\$/polarization $pol/" "$params" > "$rundir/gcv05.params"
  [ "$(grep -c "^polarization $pol\$" "$rundir/gcv05.params")" = 1 ] || die "polarization line not set in $rundir/gcv05.params"
  cp "$params" "$rundir/params_source.txt"
  local t0 t1 rc
  t0=$(date -u +%FT%TZ)
  ( cd "$rundir" && OMP_NUM_THREADS=1 $MPIRUN -np "$np" "$exe" > stdout.log 2> stderr.log )
  rc=$?
  t1=$(date -u +%FT%TZ)
  echo "$rc" > "$rundir/exit_code"
  $PY -I - "$rundir/run_manifest.json" "$exe" "$params" "$pol" "$np" "$t0" "$t1" "$rc" "$MPIRUN" <<'EOF'
import json, sys, hashlib, socket, platform, os
out, exe, src, pol, np_, t0, t1, rc, mpirun = sys.argv[1:]
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
rd = os.path.dirname(out)
json.dump({"test": "GCV-05 / GCV-03 (provisional)", "executable": exe, "executable_sha256": sha(exe),
           "params_source": src, "params_source_sha256": sha(src), "polarization": pol,
           "params_used_sha256": sha(os.path.join(rd, "gcv05.params")),
           "mpi_ranks": int(np_), "omp_threads": 1, "command": "OMP_NUM_THREADS=1 %s -np %s %s" % (mpirun, np_, exe),
           "start_utc": t0, "end_utc": t1, "exit_code": int(rc), "host": socket.gethostname(),
           "platform": platform.platform(), "random_seed": "rnd_seed(100); the fixture uses no random numbers",
           "external_data": "none"}, open(out, "w"), indent=1)
EOF
  return 0
}

cmd_check() {
  local rundir="$1" label="$2" defn="${3:-v1}"
  local rc chk
  case "$defn" in v1) chk="$CHECK" ;; v2) chk="$CHECK_V2" ;; v3|v3c) chk="$CHECK_V3" ;; *) die "unknown test definition $defn" ;; esac
  rc=$(cat "$rundir/exit_code" 2>/dev/null || echo 99)
  if ! $PY -I -c "import numpy" 2>/dev/null; then
    echo '{"status":"SKIPPED","reason":"python3 -I cannot import numpy"}' > "$rundir/result.json"; return 0
  fi
  $PY -I "$ORACLE" "$rundir/gcv05.params" "$rundir/oracle.json" > "$rundir/oracle.log" 2>&1
  if [ $? -ne 0 ]; then
    echo '{"status":"ERROR","reason":"oracle failed or its self-check failed, see oracle.log"}' > "$rundir/result.json"; return 0
  fi
  $PY -I "$chk" --params "$rundir/gcv05.params" --oracle "$rundir/oracle.json" --rundir "$rundir" \
      --label "$label" --exit-code "$rc" --out "$rundir/result.json" > "$rundir/check.log" 2>&1 \
    || echo '{"status":"ERROR","reason":"checker failed, see check.log"}' > "$rundir/result.json"
  if [ "$defn" = "v3c" ]; then
    # Phase-1c item A7 (README section 23): production particle-energy identity, in addition to v3
    local np; np=$(grep -o '"mpi_ranks": *[0-9]*' "$rundir/run_manifest.json" 2>/dev/null | grep -o '[0-9]*$')
    [ -n "$np" ] || np=$(basename "$rundir" | sed -n 's/.*_np\([0-9]*\)$/\1/p')
    $PY -I "$CHECK_A7" --params "$rundir/gcv05.params" --oracle "$rundir/oracle.json" --rundir "$rundir" \
        --label "$label" --exit-code "$rc" --np "${np:-1}" --out "$rundir/result_a7.json" > "$rundir/check_a7.log" 2>&1 \
      || echo '{"status":"ERROR","reason":"A7 checker failed, see check_a7.log"}' > "$rundir/result_a7.json"
  fi
  return 0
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
      src/pic/pic.h src/pic/pic_gyrokinetic.cpp src/pic/gyro/gc_implicit_response.h src/pic/gyro/gyro_mover.cpp \
      src/pic/gyro/gyro_mover.h src/pic/gyro/drift_velocity.cpp src/pic/gyro/drift_velocity.h \
      src/pic/ecsim/get_stencil.cpp src/pic/ecsim/update_rhs.cpp src/pic/pic_time_step.cpp \
      src/pic/units/pic_units_normalization.h src/pic/units/units.cpp src/pic/picGlobal.dfn \
      src/general/constants.h src/general/constants.AtomicData.h src/general/global.h input/species.input \
      srcInterface/LinearSystemCornerNode.h share/Library/src/linear_solver_wrapper.f90 share/Library/src/ModLinearSolver.f90 \
      input/test/gc-uniform-oscillation-norm.input input/test/gc-uniform-oscillation-si.input \
      test/srcGCUniformOscillation/*.cpp test/srcGCUniformOscillation/*.dfn test/srcGCUniformOscillation/makefile ) > "$out/tree_sha256.txt" 2>&1
}

cmd_all() {
  [ -n "${GCV05_TREE:-}" ] || die "set GCV05_TREE"
  local root; root="$(cd "$SCRIPT_DIR/../.." && pwd)"
  local OUT="${GCV05_OUT:-$root/test_output/gc_pic/GCV-05/$(date -u +%Y%m%dT%H%M%SZ)}"
  [ -e "$OUT" ] && die "artifact directory exists: $OUT"
  mkdir -p "$OUT/provenance" "$OUT/build" "$OUT/runs" "$OUT/bin" || die "cannot create $OUT"
  echo "artifacts: $OUT"

  command -v "$MPIRUN" >/dev/null || { echo '{"status":"SKIPPED","reason":"no mpirun"}' > "$OUT/summary.json"; return 0; }

  record_tree "$GCV05_TREE" "$OUT/provenance"
  ( cd "$SCRIPT_DIR" && sha256sum README.md main.cpp main_lib.cpp makefile *.dfn gcv05_params_*.txt gcv05v2_params_*.txt gcv05v3_params_*.txt run_gcv05.sh oracle/*.py ) > "$OUT/provenance/test_files_sha256.txt"
  { echo "host: $(hostname)"; uname -a; echo "nproc: $(nproc)"; uptime
    echo "--- mpicxx"; mpicxx --version 2>&1 | head -2; mpicxx --showme 2>&1 | head -1
    echo "--- mpif90"; mpif90 --version 2>&1 | head -1
    echo "--- mpirun"; $MPIRUN --version 2>&1 | head -2
    echo "--- python"; $PY -I -c "import sys,numpy; print(sys.version.split()[0], 'numpy', numpy.__version__)"
  } > "$OUT/provenance/tools.txt" 2>&1
  local f
  for f in $(cd "$SCRIPT_DIR" && ls README.md main.cpp main_lib.cpp makefile *.dfn gcv05_params_*.txt gcv05v2_params_*.txt gcv05v3_params_*.txt run_gcv05.sh oracle/*.py); do
    cmp -s "$SCRIPT_DIR/$f" "$GCV05_TREE/test/srcGCUniformOscillation/$f" || die "tree $GCV05_TREE has a different copy of $f"
  done

  local mode cs pol np label rundir defn pfx
  for mode in norm si; do
    cmd_build "$GCV05_TREE" "$mode" "$OUT/bin/amps_$mode" "$OUT/build/$mode.log"
    echo $? > "$OUT/build/$mode.rc"
    # keep the generated configuration of the build for provenance
    cp "$GCV05_TREE/input/test/gc-uniform-oscillation-$mode.input" "$OUT/build/" 2>/dev/null
  done

  for defn in ${GCV05_DEFINITIONS:-v1 v2 v3}; do
  case "$defn" in v1) pfx=gcv05_params ;; v2) pfx=gcv05v2_params ;; v3|v3c) pfx=gcv05v3_params ;; *) die "unknown test definition $defn" ;; esac
  for mode in norm si; do
    for cs in ${GCV05_CASES:-c1 c2 c3 c4}; do
      for pol in on off; do
        for np in 1 4; do
          if [ "$np" = 4 ] && ! echo " ${GCV05_NP4_POL:-on} " | grep -q " $pol "; then continue; fi
          label="${defn}_${mode}_${cs}_pol${pol}_np${np}"
          rundir="$OUT/runs/$label"
          if [ "$(cat "$OUT/build/$mode.rc")" != 0 ]; then
            mkdir -p "$rundir"; echo '{"status":"ERROR","reason":"build failed"}' > "$rundir/result.json"; continue
          fi
          echo "running $label"
          cmd_run "$OUT/bin/amps_$mode" "$SCRIPT_DIR/${pfx}_${mode}_${cs}.txt" "$pol" "$np" "$rundir"
          cmd_check "$rundir" "$label" "$defn"
        done
      done
    done
  done
  done

  $PY -I - "$OUT" "${GCV05_REFERENCE:-}" <<'EOF'
import json, os, sys, glob, math, filecmp
out = sys.argv[1]
ref = sys.argv[2] if len(sys.argv) > 2 else ""
runs = {}
for d in sorted(glob.glob(os.path.join(out, "runs", "*"))):
    lab = os.path.basename(d)
    try:
        r = json.load(open(os.path.join(d, "result.json")))
    except Exception as e:
        r = {"status": "ERROR", "reason": "no result.json: %s" % e}
    runs[lab] = {"status": r.get("status"), "gate_status": r.get("gate_status"),
                 "failing_criteria": r.get("failing_criteria"),
                 "phase1_gate_scope": ({k: r["phase1_gate_scope"].get(k) for k in ("case", "status", "included_criteria",
                                        "excluded_criteria", "failing_included", "error_included")}
                                       if isinstance(r.get("phase1_gate_scope"), dict) else None),
                 "criterion_status": ({k: v.get("status") for k, v in r["criterion_status"].items()}
                                      if isinstance(r.get("criterion_status"), dict) else None),
                 "metrics": {k: v for k, v in r.get("metrics", {}).items() if not isinstance(v, list)},
                 "errors": r.get("errors", r.get("reason"))}
# np1 vs np4 (information): largest difference of the means of E, v_par, V', v_i, each divided by the
# maximum of its magnitude over the np 1 run
cross = {}
for lab in runs:
    if lab.endswith("_np4"):
        a = os.path.join(out, "runs", lab[:-1] + "1", "gcv05_diag.dat")
        b = os.path.join(out, "runs", lab, "gcv05_diag.dat")
        try:
            ra = [[float(v) for v in l.split()] for l in open(a) if not l.startswith("#")]
            rb = [[float(v) for v in l.split()] for l in open(b) if not l.startswith("#")]
            r = {}
            for name, cols in (("E", (2, 3, 4)), ("v_par", (8,)), ("Vprime", (11, 12, 13)), ("v_ion", (15, 16, 17))):
                sc = max(math.sqrt(sum(x[c] ** 2 for c in cols)) for x in ra)
                r[name] = max(math.sqrt(sum((x[c] - y[c]) ** 2 for c in cols)) for x, y in zip(ra, rb)) / sc
            cross[lab[:-4]] = {"max_diff_over_max_np1": r, "rows": len(ra) == len(rb)}
        except Exception as e:
            cross[lab[:-4]] = {"error": str(e)}
# solver report of every run that has one (README 21.4; information for v1/v2, decision input for v3)
solver = {}
for d in sorted(glob.glob(os.path.join(out, "runs", "*"))):
    f = os.path.join(d, "gcv05_solver.dat")
    if os.path.isfile(f):
        try:
            rows = [[float(v) for v in l.split()] for l in open(f) if l.strip() and not l.startswith("#")]
            if rows:
                solver[os.path.basename(d)] = {
                    "steps": len(rows), "max_rho_true": max(r[1] for r in rows),
                    "median_rho_true": sorted(r[1] for r in rows)[len(rows) // 2],
                    "steps_not_converged": sum(1 for r in rows if int(r[4]) != 1),
                    "max_calls": max(int(r[2]) for r in rows), "steps_with_restarts": sum(1 for r in rows if int(r[2]) > 1),
                    "max_iterations": max(int(r[3]) for r in rows), "mean_iterations": sum(r[3] for r in rows) / len(rows),
                    "max_rho_first_call": max((r[5] for r in rows if r[5] >= 0.0), default=None)}
        except Exception as e:
            solver[os.path.basename(d)] = {"error": str(e)}
# optional: byte-identity of the v1/v2 outputs with an earlier campaign (information; solver defaults unchanged)
ident = {}
if ref:
    for lab in runs:
        if lab.split("_", 1)[0] in ("v1", "v2"):
            r = {}
            for fn in ("gcv05_diag.dat", "gcv05_gcv03.dat", "gcv05_gcv03_v2.dat"):
                a, b = os.path.join(ref, "runs", lab, fn), os.path.join(out, "runs", lab, fn)
                r[fn] = (filecmp.cmp(a, b, shallow=False) if os.path.isfile(a) and os.path.isfile(b) else None)
            ident[lab] = r
# GCV-05 Phase-1 gate (README 21.7, user decision): every included item of the 24 v3 runs must PASS
expected_v3 = ["v3_%s_%s_pol%s_np%s" % (m, c, pl, n) for m in ("norm", "si") for c in ("c1", "c2", "c3", "c4")
               for pl, n in (("on", 1), ("on", 4), ("off", 1))]
items, missing = [], []
for lab in expected_v3:
    sc = (runs.get(lab) or {}).get("phase1_gate_scope")
    if lab not in runs or not sc:
        missing.append(lab)
        continue
    for k in sc.get("included_criteria") or []:
        items.append((lab, k, ((runs[lab].get("criterion_status") or {}).get(k)) or "ERROR"))
st = [x[2] for x in items]
p1 = {"definition": "README 21.7 (user decision 2026-11-28): C1-C3 all criteria A1-A6, G1, G2; C4 G1, G2, A3, A6; "
                    "C4 A1, A2, A4, A5 excluded (ERROR, not decidable at double precision)",
      "status": ("ERROR" if (missing or "ERROR" in st) else ("FAIL" if "FAIL" in st else "PASS")),
      "runs_without_gate_evaluation": missing, "n_included_items": len(items),
      "included_item_counts": {s_: st.count(s_) for s_ in sorted(set(st))},
      "failing_items": [[l, k] for l, k, s_ in items if s_ == "FAIL"],
      "error_items": [[l, k] for l, k, s_ in items if s_ == "ERROR"],
      "excluded_items": [[lab, k, ((runs[lab].get("criterion_status") or {}).get(k))]
                         for lab in expected_v3 if lab in runs and (runs[lab].get("phase1_gate_scope") or {})
                         for k in (runs[lab]["phase1_gate_scope"].get("excluded_criteria") or [])]}
counts, gates = {}, {}
for lab, v in runs.items():
    d = lab.split("_", 1)[0]
    counts.setdefault(d, {})
    counts[d][v["status"]] = counts[d].get(v["status"], 0) + 1
    gates.setdefault(d, {"GCV-05": {}, "GCV-03": {}})
    for g in ("GCV-05", "GCV-03"):
        s = (v.get("gate_status") or {}).get(g, v["status"])
        gates[d][g][s] = gates[d][g].get(s, 0) + 1
s = {"test": "GCV-05 / GCV-03 (provisional)", "artifact_dir": out, "counts_per_definition": counts,
     "gate_counts_per_definition": gates, "runs": runs, "np1_vs_np4_information": cross,
     "solver_report_information": solver, "reference_campaign": ref or None, "byte_identity_vs_reference": ident,
     "phase1_gate": p1}
json.dump(s, open(os.path.join(out, "summary.json"), "w"), indent=1)
print(json.dumps({"counts": counts, "gate_counts": gates, "phase1_gate": {k: p1[k] for k in ("status", "runs_without_gate_evaluation",
                  "included_item_counts", "failing_items", "error_items")},
                  "statuses": {k: (v["status"], v["gate_status"], v["failing_criteria"]) for k, v in runs.items()}}, indent=1))
EOF
}

case "${1:-}" in
  build) shift; [ $# -eq 4 ] || die "usage: build <tree> <norm|si> <exe_out> <log>"; cmd_build "$@" ;;
  run)   shift; [ $# -eq 5 ] || die "usage: run <exe> <params> <on|off> <np> <rundir>"; cmd_run "$@" ;;
  check) shift; [ $# -eq 2 ] || [ $# -eq 3 ] || die "usage: check <rundir> <label> [v1|v2|v3|v3c]"; cmd_check "$@" ;;
  all)   cmd_all ;;
  *) sed -n '2,38p' "$0"; exit 2 ;;
esac
