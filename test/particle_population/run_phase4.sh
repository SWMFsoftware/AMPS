#!/usr/bin/env bash
# Four concurrent disabled-policy baselines. Run in the foreground on a
# persistent workstation allocation. The live Table config stays untouched.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
cd "$root"
out=$(realpath -m "${1:?usage: run_phase4.sh NEW_OUTPUT_ROOT}")
mkdir "$out"
mkdir "$out"/{A,build-info,runs,tree}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=${PYTHON:-/usr/bin/python3}
t=test/particle_population
tree="$out/tree"
echo "Phase 4 results in $out"
git rev-parse HEAD > "$out/revision"
git -C share rev-parse HEAD >> "$out/revision"
g++ --version > "$out/compiler"
mpiexec --version >> "$out/compiler"
"$py" -V >> "$out/compiler"
# Config.pl regenerates several files. Scope it to a snapshot including
# the currently configured SHARE installation and AMPS test makefiles.
# Normal builds start from the user's configured checkout, with no edits
# to generated physics sources or replacement of the nightly test input.
rsync -a --exclude=.git --exclude=__pycache__ src srcInterface test srcMoonPlasma input util \
  MakefileTest utility Scripts share other Config.pl ampsConfig.pl ampsConfigLib.pm exosphere.pl \
  sputtering.pl Makefile Makefile.def.amps Makefile.def Makefile.test Makefile.test.long \
  Makefile.conf Makefile.local PARAM.XML .amps.conf .general.conf DiffNum.pl "$tree/"
sed -i "s|$root|$tree|g" "$tree"/Makefile.{local,def,conf,test,test.long}
sha256sum "$t"/phase4_* "$t"/{charge_campaign.py,run_wind_observer.py,charge_replay.cpp,replay_transport.h} \
  srcMoonPlasma/tools/{run_wake_nightly.py,analyze_wake_campaign.py} > "$out/A/analysis.sha256"
(
  cd "$tree"
  sha256sum --quiet -c "$out/A/analysis.sha256"
  sha256sum src/pic/particle_population/*.{h,cpp} src/pic/ecsim/{amr_population_input.h,amr_policies.cpp,bounded_composite_nodal.cpp} \
    test/srcGCUniformOscillation/bounded_wind_comparison.h srcMoonPlasma/{main.cpp,population_observer.h,lunar_wind_parameters.h} \
    input/test/moon-plasma-nightly.in > "$out/sources"
  make test_moon-plasma-native_compile TESTCOMPILEJOBS="${TESTCOMPILEJOBS:-10}"
  sha256sum amps build/libAMPS.a share/lib/libSHARE.a > "$out/build.sha256"
) > "$out/build-info/compile.log" 2>&1
exe=$(bash "$t/phase4_charge_compile.sh" "$out/build-info/charge")
(cd "$tree" && sha256sum --quiet -c "$out/build-info/charge/sources.sha256")
"$py" -B "$tree/$t/phase4_keys.py" > "$out/A/keys.json"
"$py" -B "$tree/$t/phase4_pipeline_test.py" > "$out/A/preflight.log" 2>&1
"$py" -B "$tree/$t/phase4_statistics_test.py" > "$out/A/statistics.log" 2>&1
# Establish a single initial launcher PID. The consumer checks this PID
# while waiting for successful MPI exits and complete ordinary-data seals.
"$py" -B "$tree/$t/phase4_launch.py" "$out" --initial > "$out/initial.log" 2>&1 &
first=$!
echo "$first" > "$out/initial.pid"
rc=0
"$py" -B "$tree/$t/phase4_pipeline.py" "$out" --executable "$exe" \
   --workers "${REPLAY_WORKERS:-8}" > "$out/pipeline.log" 2>&1 || rc=$?
wait "$first" || rc=1
exit "$rc"
