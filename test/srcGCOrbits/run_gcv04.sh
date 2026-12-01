#!/bin/bash
# GCV-04 (provisional label): configure, build, run and evaluate one build (NORM or SI) of the single-marker GC orbit
# test of the production push PIC::GYROKINETIC::Mover_ECSIM_Implicit.  Specification: test/srcGCOrbits/README.md.
#
# Usage:
#   run_gcv04.sh --tree <AMPS checkout> --build norm|si --out <artifact root>
#                [--jobs 8] [--python /usr/bin/python3] [--no-build] [--stage build|run|all] [--quick]
#                [--matrix all|base|sphere] [--magnetic-pair phase1|s2]
#
#   --stage all    (default) configure + build + the run matrix of README section 9 + evaluation
#   --stage build  configure + build only (executable, logs and build manifest kept in <out>/<build>/)
#   --stage run    runs + evaluation with the executable of an earlier --stage build of the same --out/--build
#   --quick        only the np 1 direct runs (no np 4 and no dispatch diagnostic); for development, never for a record
#   --matrix all   (default) the run matrix of README section 9 (cases a-d, -> gcv04_status.json) and case s of
#                  addendum A2 (absorbing internal sphere, -> gcv04_sphere_status.json); 'base' or 'sphere' runs one
#                  of the two.  The base matrix, its evaluation and gcv04_status.json are unchanged by addendum A2.
#
# The checkout given by --tree is reconfigured with Config.pl (use a checkout dedicated to this test).
# Artifacts:  <out>/<build>/{config.log,build.log,build_manifest.json,config_status.json,amps.exe,input_snapshot/,
#                            source_revision.txt,git_status.txt,src_diff.patch,generated_picGlobal.dfn,
#                            reference_validation.json,plan.json,
#                            runs/<case>_L<k>_np<P>_<path>/{stdout.txt,stderr.txt,meta.json,traj.dat,result.json,run_manifest.json},
#                            groups/{c,d1,d2}.json, cross/*.json, gcv04_status.json,
#                            sphere_reference_validation.json, sphere_plan.json, runs/s*_L0_np<P>_<path>/sphere.json,
#                            gcv04_sphere_status.json}
# Status semantics (README section 16): configure/build/run failures are ERROR, never PASS.  Exit code: 0 when the
# requested stage completed (the science status is in the json files), 1 on a configure/build/run error, 2 on usage.

set -u

TREE="" ; BUILD="" ; OUT="" ; JOBS=8 ; PY=/usr/bin/python3 ; DOBUILD=1 ; STAGE=all ; QUICK=0 ; MATRIX=all
MAGNETIC_PAIR=phase1
while [ $# -gt 0 ]; do
  case "$1" in
    --tree) TREE="$2"; shift 2;;
    --build) BUILD="$2"; shift 2;;
    --out) OUT="$2"; shift 2;;
    --jobs) JOBS="$2"; shift 2;;
    --python) PY="$2"; shift 2;;
    --no-build) DOBUILD=0; shift;;
    --stage) STAGE="$2"; shift 2;;
    --quick) QUICK=1; shift;;
    --matrix) MATRIX="$2"; shift 2;;
    --magnetic-pair) MAGNETIC_PAIR="$2"; shift 2;;
    *) echo "unknown argument $1"; exit 2;;
  esac
done

if [ -z "$TREE" ] || [ -z "$BUILD" ] || [ -z "$OUT" ]; then
  echo "usage: $0 --tree DIR --build norm|si --out DIR [--jobs N] [--python PY] [--no-build] [--stage build|run|all] [--quick]"; exit 2
fi
case "$BUILD" in norm|si) ;; *) echo "bad --build $BUILD"; exit 2;; esac
case "$STAGE" in build|run|all) ;; *) echo "bad --stage $STAGE"; exit 2;; esac
case "$MATRIX" in all|base|sphere) ;; *) echo "bad --matrix $MATRIX"; exit 2;; esac
case "$MAGNETIC_PAIR" in phase1|s2) ;; *) echo "bad --magnetic-pair $MAGNETIC_PAIR"; exit 2;; esac
export AMPS_GCV04_MAGNETIC_PAIR="$MAGNETIC_PAIR"
if [ "$JOBS" -gt 8 ]; then echo "--jobs is limited to 8"; exit 2; fi

TREE=$(cd "$TREE" && pwd)
APP="gc-orbits-$BUILD"
CFG="$OUT/$BUILD"
mkdir -p "$CFG"
CFG=$(cd "$CFG" && pwd)
SRCDIR="$TREE/test/srcGCOrbits"
ORACLE="$SRCDIR/gcv04_oracle.py"
PYI="$PY -I"

status_json() { # $1=status $2=message
  printf '{\n  "test": "GCV-04",\n  "configuration": "%s",\n  "status": "%s",\n  "message": "%s"\n}\n' \
    "$BUILD" "$1" "$2" > "$CFG/config_status.json"
}

for f in "input/test/$APP.input" "test/srcGCOrbits/main.cpp" "test/srcGCOrbits/gcv04_oracle.py"; do
  if [ ! -f "$TREE/$f" ]; then status_json ERROR "missing $f in tree"; echo "ERROR: missing $TREE/$f"; exit 1; fi
done

cd "$TREE" || exit 1

# =========================================== build stage ===========================================
if [ "$STAGE" != run ]; then
  mkdir -p "$CFG/input_snapshot"
  cp "$TREE/input/test/$APP.input" "$CFG/input_snapshot/"
  cp "$SRCDIR"/{main.cpp,main_lib.cpp,GCOrbits.dfn,makefile,gcv04_oracle.py,run_gcv04.sh,README.md} "$CFG/input_snapshot/" 2>/dev/null
  cp "$TREE/src/pic/gyro/PHASE1_DESIGN.md" "$TREE/src/pic/gyro/gc_implicit_response.h" "$CFG/input_snapshot/" 2>/dev/null
  ( cd "$TREE" && git rev-parse HEAD > "$CFG/source_revision.txt" 2>&1 ; git status --short > "$CFG/git_status.txt" 2>&1 ; \
    git diff -- src > "$CFG/src_diff.patch" 2>&1 )

  if [ "$DOBUILD" = 1 ]; then
    echo "[GCV-04] configure $APP in $TREE"
    ./Config.pl -application=test/$APP -spice-path=nospice > "$CFG/config.log" 2>&1
    if [ $? -ne 0 ]; then status_json ERROR "Config.pl failed"; echo "ERROR: Config.pl failed (see $CFG/config.log)"; exit 1; fi
    echo "[GCV-04] build ($JOBS jobs)"
    T0=$(date +%s)
    make -j"$JOBS" amps > "$CFG/build.log" 2>&1
    RC=$?
    T1=$(date +%s)
    echo "build_seconds=$((T1-T0)) rc=$RC" >> "$CFG/build.log"
    if [ $RC -ne 0 ] || [ ! -x "$TREE/amps" ]; then status_json ERROR "build failed (rc=$RC)"; echo "ERROR: build failed (see $CFG/build.log)"; exit 1; fi
  fi

  if [ ! -x "$TREE/amps" ]; then status_json ERROR "no executable"; exit 1; fi
  cp "$TREE/amps" "$CFG/amps.exe"

  CXXV=$(mpicxx --version 2>&1 | head -1)
  MPIV=$(mpirun --version 2>&1 | head -1)
  cp "$TREE/build/pic/picGlobal.dfn" "$CFG/generated_picGlobal.dfn" 2>/dev/null
  $PYI "$ORACLE" manifest --out "$CFG/build_manifest.json" \
    --hash "$CFG/amps.exe" --hash "$CFG/input_snapshot/*" --hash "$CFG/src_diff.patch" --hash "$CFG/generated_picGlobal.dfn" \
    "tree=$TREE" "build=$BUILD" "application=test/$APP" \
    "source_revision=$(cat "$CFG/source_revision.txt")" "compiler=$CXXV" "mpi=$MPIV" \
    "host=$(hostname)" "date_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)" \
    "openmp=off (COMPILATION_MODE MPI)" "external_data=none"

  if [ "$STAGE" = build ]; then
    status_json BUILT "build stage completed; the runs are made by --stage run"
    echo "[GCV-04] build stage done: $CFG"
    exit 0
  fi
fi

# ============================================ run stage ============================================
if [ ! -x "$CFG/amps.exe" ] || [ ! -f "$CFG/source_revision.txt" ]; then
  status_json ERROR "no executable or source revision from the build stage in $CFG"
  echo "ERROR: $CFG/amps.exe from the build stage is missing"; exit 1
fi

# independent reference validation and a-priori plan (README 6.4, 11): recorded with every campaign
$PYI "$ORACLE" validate --out "$CFG/reference_validation.json" > "$CFG/reference_validation.txt" 2>&1
$PYI "$ORACLE" plan --out "$CFG/plan.json" > "$CFG/plan.txt" 2>&1

RUNOK=1
run_one() { # $1=case $2=level $3=np $4=path [$5=run tag (default: case)] [$6...=extra driver arguments]
  local C=$1 K=$2 NP=$3 P=$4
  local TAG=${5:-$1}
  shift 4; [ $# -gt 0 ] && shift
  local EXTRA="$*"
  local RD="$CFG/runs/${TAG}_L${K}_np${NP}_${P}"
  rm -rf "$RD"; mkdir -p "$RD"
  echo "[GCV-04] run case=$C level=$K np=$NP path=$P -> $RD"
  local T0=$(date +%s)
  ( cd "$RD" && OMP_NUM_THREADS=1 mpirun -np "$NP" "$CFG/amps.exe" -case "$C" -level "$K" -push-path "$P" -out "$RD" $EXTRA \
      > "$RD/stdout.txt" 2> "$RD/stderr.txt" )
  local RC=$?
  local T1=$(date +%s)
  # case s (addendum A2): its own evaluator and the callback record sphere.json
  local EVAL=evaluate SPH=""
  case "$C" in sa|sb|sc|sd|sdp|se1|se2) EVAL=sphere-evaluate; SPH="--hash $RD/sphere.json";; esac
  $PYI "$ORACLE" manifest --out "$RD/run_manifest.json" --hash "$CFG/amps.exe" --hash "$RD/meta.json" --hash "$RD/traj.dat" $SPH \
    "command=OMP_NUM_THREADS=1 mpirun -np $NP $CFG/amps.exe -case $C -level $K -push-path $P -out $RD $EXTRA" \
    "mpi_ranks=$NP" "omp_threads=1" "exit_code=$RC" "wall_seconds=$((T1-T0))" \
    "random_seed=100 (rnd_seed; the fixture is deterministic, no random numbers are drawn)" \
    "source_revision=$(cat "$CFG/source_revision.txt")" "configuration=$BUILD" "external_data=none" \
    "magnetic_pair=$MAGNETIC_PAIR" \
    "date_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  rm -f "$RD/mesh.msh"
  if [ $RC -ne 0 ]; then
    RUNOK=0
    printf '{\n  "test": "GCV-04",\n  "status": "ERROR",\n  "error": "driver exit code %s"\n}\n' "$RC" > "$RD/result.json"
    echo "ERROR: run $C L$K np$NP $P exit code $RC"
  else
    $PYI "$ORACLE" $EVAL --run "$RD" --out "$RD/result.json"
  fi
}

if [ $MATRIX != sphere ]; then
# ---- run matrix (README section 9 and addendum A1) ----------------------------------------------------------
# case c (gated): start solved so that the R1 transport point X* is the frozen lattice corner (addendum A1)
c_x0() { $PYI "$ORACLE" startpoint --level $1 --unit $BUILD --out "$CFG/startpoints/c_L$1.json"; }
mkdir -p "$CFG/startpoints"
for C in a1 a2 a3 b1 b2; do run_one $C 0 1 direct; done
for K in 0 1 2 3; do run_one c $K 1 direct c -x0 $(c_x0 $K); done
for C in d1 d2; do for K in 0 1 2 3; do run_one $C $K 1 direct; done; done
# case c with the original (table) start: UNGATED extra item (addendum A1)
for K in 0 1 2 3; do run_one c $K 1 direct corig; done

mkdir -p "$CFG/groups" "$CFG/cross"
for G in c d1 d2; do
  $PYI "$ORACLE" group --group $G --runs "$CFG"/runs/${G}_L[0-3]_np1_direct --out "$CFG/groups/$G.json"
done
$PYI "$ORACLE" group --group c --runs "$CFG"/runs/corig_L[0-3]_np1_direct --out "$CFG/groups/c_original_start.json"

if [ $QUICK = 0 ]; then
  # decomposition independence (gated): np 4 vs np 1
  for CK in "a1 0" "a3 0" "b2 0" "c 1" "d2 0"; do
    set -- $CK
    if [ $1 = c ]; then run_one c $2 4 direct c -x0 $(c_x0 $2); else run_one $1 $2 4 direct; fi
    $PYI "$ORACLE" cross --a "$CFG/runs/${1}_L${2}_np1_direct" --b "$CFG/runs/${1}_L${2}_np4_direct" \
      --out "$CFG/cross/${1}_L${2}_np1_vs_np4.json"
  done
  # dispatch diagnostic (NOT gated): the production ECSIM mover loop MoveParticles() vs the direct call
  for CK in "a3 0" "c 1"; do
    set -- $CK
    if [ $1 = c ]; then run_one c $2 1 moveparticles c -x0 $(c_x0 $2); else run_one $1 $2 1 moveparticles; fi
    $PYI "$ORACLE" cross --a "$CFG/runs/${1}_L${2}_np1_direct" --b "$CFG/runs/${1}_L${2}_np1_moveparticles" \
      --out "$CFG/cross/${1}_L${2}_direct_vs_moveparticles.json"
  done
fi

$PYI "$ORACLE" buildstatus --dir "$CFG" --out "$CFG/gcv04_status.json" $( [ $QUICK = 1 ] && echo --quick )
fi

if [ $MATRIX != base ]; then
# ---- case s (README addendum A2): absorbing internal sphere -------------------------------------------------
# oracle validation and the a-priori plan (decidability), then the gated np 1 runs, np 4 for sa and sb (gated) and
# the dispatch diagnostic sb through PIC::Mover::MoveParticles() (NOT gated)
$PYI "$ORACLE" sphere-validate --out "$CFG/sphere_reference_validation.json" > "$CFG/sphere_reference_validation.txt" 2>&1
$PYI "$ORACLE" sphere-plan --out "$CFG/sphere_plan.json" > "$CFG/sphere_plan.txt" 2>&1
for C in sa sb sc sd sdp se1 se2; do run_one $C 0 1 direct; done
if [ $QUICK = 0 ]; then
  for C in sa sb; do run_one $C 0 4 direct; done
  run_one sb 0 1 moveparticles
fi
$PYI "$ORACLE" sphere-status --dir "$CFG" --out "$CFG/gcv04_sphere_status.json" $( [ $QUICK = 1 ] && echo --quick )
fi

if [ $RUNOK = 1 ]; then status_json COMPLETE "build and runs completed (matrix $MATRIX); see gcv04_status.json and gcv04_sphere_status.json"; else status_json ERROR "a run failed (see runs/*/result.json)"; fi
echo "[GCV-04] done: $CFG"
