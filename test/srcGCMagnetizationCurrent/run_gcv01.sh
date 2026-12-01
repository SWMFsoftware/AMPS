#!/bin/bash
# GCV-01 (provisional label): configure, build, run and evaluate one build of the GC magnetization-current
# production-path test.  Specification: test/srcGCMagnetizationCurrent/README.md.
#
# Usage:
#   run_gcv01.sh --tree <AMPS checkout> --label <name> --build <norm|si|norm-moments|si-moments>
#                --out <artifact root> [--np "1 4"] [--jobs 8] [--python python3] [--no-build]
#                [--stage build|run|all] [--guard]
#   run_gcv01.sh ... --build <amr-norm|amr-norm-moments|amr-si> ... [--probe] [--probe-np "1 4"]
#                AMR-interface case (README section 19): evaluated by gcv01_amr_oracle.py
#
#   --stage all    (default) configure + build + runs + evaluation, the procedure of README section 9
#   --stage build  configure + build only: the executable, logs and build manifest are kept in the
#                  configuration directory (used by the nightly compile stage, README section 18)
#   --stage run    runs + evaluation with the executable kept by an earlier '--stage build' of the same
#                  --out/--label/--build (the nightly run stage); the tree is not reconfigured
#   --guard        (only with --build norm; stages run/all) after the regular runs, also run the
#                  run-time guard cases G1 (negative) and G2 (positive) of README section 17 with the
#                  same executable -> <cfg>/guard/{negative_np1,positive_np1,result.json}
#   --probe        (only with an amr-* build; stages run/all) after the regular runs, run the executable once
#                  more per rank count of --probe-np (default "1 4") with -probe-field-matrix: the driver then
#                  calls ECSIM::BuildMatrix() on the AMR mesh -> <cfg>/probe_np<P>/{stdout.txt,stderr.txt,
#                  run_manifest.json,probe.json}.  Information only (README section 19.13), never PASS.
#
# The checkout given by --tree is reconfigured with Config.pl (use a checkout dedicated to this test).
# Artifacts:  <out>/<label>_<build>/{config.log,build.log,build_manifest.json,config_status.json,
#                                    np<P>/{stdout.txt,stderr.txt,*.dat,*.meta.json,result.json,run_manifest.json},
#                                    cross_np.json[,guard/]}
# Status semantics (README section 16): configure/build/run failures are written as ERROR into
# config_status.json and never as PASS.  Exit code: 0 when the requested stage completed (the science status
# is in the json files), 1 on a configure/build/run error, 2 on a usage error.

set -u

TREE="" ; LABEL="" ; BUILD="" ; OUT="" ; NPLIST="1 4" ; JOBS=8 ; PY=python3 ; DOBUILD=1 ; STAGE=all ; GUARD=0
PROBE=0 ; PROBENP="1 4"
MAGNETIC_PAIR=phase1
while [ $# -gt 0 ]; do
  case "$1" in
    --tree) TREE="$2"; shift 2;;
    --label) LABEL="$2"; shift 2;;
    --build) BUILD="$2"; shift 2;;
    --out) OUT="$2"; shift 2;;
    --np) NPLIST="$2"; shift 2;;
    --jobs) JOBS="$2"; shift 2;;
    --python) PY="$2"; shift 2;;
    --no-build) DOBUILD=0; shift;;
    --stage) STAGE="$2"; shift 2;;
    --guard) GUARD=1; shift;;
    --probe) PROBE=1; shift;;
    --probe-np) PROBENP="$2"; shift 2;;
    --magnetic-pair) MAGNETIC_PAIR="$2"; shift 2;;
    *) echo "unknown argument $1"; exit 2;;
  esac
done

if [ -z "$TREE" ] || [ -z "$LABEL" ] || [ -z "$BUILD" ] || [ -z "$OUT" ]; then
  echo "usage: $0 --tree DIR --label NAME --build norm|si|norm-moments|si-moments --out DIR [--np \"1 4\"] [--jobs N] [--stage build|run|all] [--guard]"; exit 2
fi
case "$BUILD" in norm|si|norm-moments|si-moments|amr-norm|amr-norm-moments|amr-si) ;; *) echo "bad --build $BUILD"; exit 2;; esac
AMR=0
case "$BUILD" in amr-*) AMR=1;; esac
case "$STAGE" in build|run|all) ;; *) echo "bad --stage $STAGE"; exit 2;; esac
case "$MAGNETIC_PAIR" in phase1|s2) ;; *) echo "bad --magnetic-pair $MAGNETIC_PAIR"; exit 2;; esac
export AMPS_GCV01_MAGNETIC_PAIR="$MAGNETIC_PAIR"
if [ $GUARD = 1 ] && [ "$BUILD" != norm ]; then echo "--guard requires --build norm (README section 17)"; exit 2; fi
if [ $PROBE = 1 ] && [ $AMR = 0 ]; then echo "--probe requires an amr-* build (README section 19.13)"; exit 2; fi

TREE=$(cd "$TREE" && pwd)
APP="gc-magnetization-$BUILD"
CFG="$OUT/${LABEL}_${BUILD}"
mkdir -p "$CFG"
CFG=$(cd "$CFG" && pwd)
ORACLE="$TREE/test/srcGCMagnetizationCurrent/gcv01_oracle.py"
CHECKS="$TREE/test/srcGCMagnetizationCurrent/gcv01_checks.py"
# evaluation: the frozen oracle of sections 6-12 for the regular builds, the AMR oracle (section 19) for amr-*
EVAL="$ORACLE"
[ $AMR = 1 ] && EVAL="$TREE/test/srcGCMagnetizationCurrent/gcv01_amr_oracle.py"

status_json() { # $1=status $2=message
  printf '{\n  "test": "GCV-01",\n  "configuration": "%s_%s",\n  "status": "%s",\n  "message": "%s"\n}\n' \
    "$LABEL" "$BUILD" "$1" "$2" > "$CFG/config_status.json"
}

for f in "input/test/$APP.input" "test/srcGCMagnetizationCurrent/main.cpp" "test/srcGCMagnetizationCurrent/gcv01_oracle.py" "${EVAL#$TREE/}"; do
  if [ ! -f "$TREE/$f" ]; then status_json ERROR "missing $f in tree"; echo "ERROR: missing $TREE/$f"; exit 1; fi
done

cd "$TREE" || exit 1

# =========================================== build stage ===========================================
if [ "$STAGE" != run ]; then
  # ---- snapshot of the inputs and the source state -----------------------------------------------
  mkdir -p "$CFG/input_snapshot"
  cp "$TREE/input/test/$APP.input" "$CFG/input_snapshot/"
  cp "$TREE"/test/srcGCMagnetizationCurrent/{main.cpp,main_lib.cpp,GCMagnetizationCurrent.dfn,makefile,gcv01_oracle.py,gcv01_checks.py,run_gcv01.sh,README.md} "$CFG/input_snapshot/" 2>/dev/null
  [ $AMR = 1 ] && cp "$TREE"/test/srcGCMagnetizationCurrent/{gcv01_amr.h,gcv01_amr_oracle.py} "$CFG/input_snapshot/" 2>/dev/null
  ( cd "$TREE" && git rev-parse HEAD > "$CFG/source_revision.txt" 2>&1 ; git status --short > "$CFG/git_status.txt" 2>&1 ; \
    git diff -- src > "$CFG/src_diff.patch" 2>&1 )

  if [ "$DOBUILD" = 1 ]; then
    echo "[GCV-01] configure $APP in $TREE"
    ./Config.pl -application=test/$APP -spice-path=nospice > "$CFG/config.log" 2>&1
    if [ $? -ne 0 ]; then status_json ERROR "Config.pl failed"; echo "ERROR: Config.pl failed (see $CFG/config.log)"; exit 1; fi
    echo "[GCV-01] build ($JOBS jobs)"
    T0=$(date +%s)
    make -j"$JOBS" amps > "$CFG/build.log" 2>&1
    RC=$?
    T1=$(date +%s)
    echo "build_seconds=$((T1-T0)) rc=$RC" >> "$CFG/build.log"
    if [ $RC -ne 0 ] || [ ! -x "$TREE/amps" ]; then status_json ERROR "build failed (rc=$RC)"; echo "ERROR: build failed (see $CFG/build.log)"; exit 1; fi
  fi

  if [ ! -x "$TREE/amps" ]; then status_json ERROR "no executable"; exit 1; fi
  cp "$TREE/amps" "$CFG/amps.exe"

  # ---- build manifest --------------------------------------------------------------------------------
  CXXV=$(mpicxx --version 2>&1 | head -1)
  MPIV=$(mpirun --version 2>&1 | head -1)
  # generated macro file (the input-file 'define' lines are appended at its end); the compiled values of the
  # relevant macros are also written by the driver into every <case>.meta.json ("macros")
  cp "$TREE/build/pic/picGlobal.dfn" "$CFG/generated_picGlobal.dfn" 2>/dev/null
  "$PY" "$ORACLE" manifest --out "$CFG/build_manifest.json" \
    --hash "$CFG/amps.exe" --hash "$CFG/input_snapshot/*" --hash "$CFG/src_diff.patch" --hash "$CFG/generated_picGlobal.dfn" \
    "tree=$TREE" "label=$LABEL" "build=$BUILD" "application=test/$APP" \
    "source_revision=$(cat "$CFG/source_revision.txt")" "compiler=$CXXV" "mpi=$MPIV" \
    "host=$(hostname)" "date_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
    "openmp=off (COMPILATION_MODE MPI)" "external_data=none"

  if [ "$STAGE" = build ]; then
    status_json BUILT "build stage completed; the runs are made by --stage run"
    echo "[GCV-01] build stage done: $CFG"
    exit 0
  fi
fi

# ============================================ run stage ============================================
if [ ! -x "$CFG/amps.exe" ] || [ ! -f "$CFG/source_revision.txt" ]; then
  status_json ERROR "no executable or source revision from the build stage in $CFG"
  echo "ERROR: $CFG/amps.exe from the build stage is missing"; exit 1
fi

# ---- runs ---------------------------------------------------------------------------------------------
RUNOK=1
for NP in $NPLIST; do
  RD="$CFG/np$NP"
  mkdir -p "$RD"
  echo "[GCV-01] run np=$NP -> $RD"
  T0=$(date +%s)
  ( cd "$RD" && OMP_NUM_THREADS=1 mpirun -np "$NP" "$CFG/amps.exe" -out "$RD" > "$RD/stdout.txt" 2> "$RD/stderr.txt" )
  RC=$?
  T1=$(date +%s)
  "$PY" "$ORACLE" manifest --out "$RD/run_manifest.json" --hash "$CFG/amps.exe" \
    "command=OMP_NUM_THREADS=1 mpirun -np $NP $CFG/amps.exe -out $RD" "mpi_ranks=$NP" "omp_threads=1" \
    "exit_code=$RC" "wall_seconds=$((T1-T0))" "random_seed=100 (rnd_seed; fixture deterministic)" \
    "source_revision=$(cat "$CFG/source_revision.txt")" "configuration=${LABEL}_${BUILD}" "external_data=none" \
    "magnetic_pair=$MAGNETIC_PAIR" \
    "date_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  if [ $RC -ne 0 ]; then
    RUNOK=0
    printf '{\n  "test": "GCV-01",\n  "status": "ERROR",\n  "error": "driver exit code %s",\n  "cases": {}\n}\n' "$RC" > "$RD/result.json"
    echo "ERROR: run np=$NP exit code $RC"
  else
    "$PY" "$EVAL" evaluate --run "$RD" --out "$RD/result.json"
  fi
done

set -- $NPLIST
if [ $# -ge 2 ] && [ $RUNOK = 1 ]; then
  "$PY" "$EVAL" cross --a "$CFG/np$1" --b "$CFG/np$2" --out "$CFG/cross_np.json"
fi

# ---- ECSIM::BuildMatrix() probe on the AMR mesh (README section 19.13), information only ----------------
if [ $PROBE = 1 ]; then
  for NP in $PROBENP; do
    RD="$CFG/probe_np$NP"
    rm -rf "$RD"
    mkdir -p "$RD"
    echo "[GCV-01] AMR probe: -probe-field-matrix, np=$NP -> $RD"
    T0=$(date +%s)
    ( cd "$RD" && OMP_NUM_THREADS=1 mpirun -np "$NP" "$CFG/amps.exe" -out "$RD" -probe-field-matrix > "$RD/stdout.txt" 2> "$RD/stderr.txt" )
    RC=$?
    T1=$(date +%s)
    "$PY" "$ORACLE" manifest --out "$RD/run_manifest.json" --hash "$CFG/amps.exe" \
      "command=OMP_NUM_THREADS=1 mpirun -np $NP $CFG/amps.exe -out $RD -probe-field-matrix" "mpi_ranks=$NP" "omp_threads=1" \
      "exit_code=$RC" "wall_seconds=$((T1-T0))" "random_seed=100 (rnd_seed; fixture deterministic)" \
      "source_revision=$(cat "$CFG/source_revision.txt")" "configuration=${LABEL}_${BUILD}" "external_data=none" \
      "purpose=information only: does ECSIM::BuildMatrix() return on the AMR mesh (README section 19.13)" \
      "date_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    "$PY" "$EVAL" probe --dir "$RD" --out "$RD/probe.json"
  done
fi

# ---- run-time guard cases G1/G2 (README section 17) ---------------------------------------------------
# Both cases use the NORM executable of this configuration with -no-gc-override (the driver does not set
# ECSIM::AllowExperimentalGuidingCenterCoupling) and one MPI rank; they differ only in the environment:
#   G1 negative: AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM removed  -> the run must stop (nonzero exit + guard text)
#   G2 positive: AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM=1        -> the run must complete and the frozen A0-A6 PASS
# The output of the programs goes to files only (the nightly scans the make output for aborts).
# The guard directory is recreated on every run stage (as the np<P> directories are overwritten).
if [ $GUARD = 1 ]; then
  GD="$CFG/guard"
  rm -rf "$GD"
  mkdir -p "$GD/negative_np1" "$GD/positive_np1"
  for CASE in negative positive; do
    RD="$GD/${CASE}_np1"
    if [ $CASE = negative ]; then
      ENVCMD="env -u AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM"; ENVDESC="AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM unset"
    else
      ENVCMD="env AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM=1"; ENVDESC="AMPS_ALLOW_EXPERIMENTAL_GC_ECSIM=1"
    fi
    echo "[GCV-01] guard case $CASE ($ENVDESC, -no-gc-override, np=1) -> $RD"
    T0=$(date +%s)
    ( cd "$RD" && $ENVCMD OMP_NUM_THREADS=1 mpirun -np 1 "$CFG/amps.exe" -out "$RD" -no-gc-override \
        > "$RD/stdout.txt" 2> "$RD/stderr.txt" )
    RC=$?
    T1=$(date +%s)
    "$PY" "$ORACLE" manifest --out "$RD/run_manifest.json" --hash "$CFG/amps.exe" \
      "command=$ENVCMD OMP_NUM_THREADS=1 mpirun -np 1 $CFG/amps.exe -out $RD -no-gc-override" \
      "guard_case=$CASE" "environment=$ENVDESC" "mpi_ranks=1" "omp_threads=1" \
      "exit_code=$RC" "wall_seconds=$((T1-T0))" "random_seed=100 (rnd_seed; fixture deterministic)" \
      "source_revision=$(cat "$CFG/source_revision.txt")" "configuration=${LABEL}_${BUILD}" "external_data=none" \
      "date_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    if [ $CASE = positive ]; then
      if [ $RC -eq 0 ]; then
        "$PY" "$ORACLE" evaluate --run "$RD" --out "$RD/result.json"
      else
        printf '{\n  "test": "GCV-01",\n  "status": "ERROR",\n  "error": "driver exit code %s",\n  "cases": {}\n}\n' "$RC" > "$RD/result.json"
      fi
    fi
  done
  "$PY" "$CHECKS" guard --dir "$GD" --out "$GD/result.json"
fi

if [ $RUNOK = 1 ]; then status_json COMPLETE "build and runs completed; see np*/result.json and cross_np.json"; else status_json ERROR "a run failed"; fi
echo "[GCV-01] done: $CFG"
