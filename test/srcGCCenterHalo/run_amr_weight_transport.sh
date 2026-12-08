#!/usr/bin/env bash
# Reproduce B-AMR-1/2 and the equal-weight portion of B-AMR-3. Both binaries
# are linked to the normal mover. The periodic deck selects the policy in
# #General; the bounded deck defaults to legacy and selects it through the API.
set -euo pipefail
if [[ $# != 3 ]]; then
  echo "Usage: $0 BOUNDED_AMPS PERIODIC_AMPS NEW_CAMPAIGN_DIRECTORY" >&2
  exit 2
fi
bounded=$(realpath "$1")
periodic=$(realpath "$2")
out=$(realpath -m "$3")
mkdir "$out"
export OMP_NUM_THREADS=1
source_dir=$(cd "$(dirname "$0")" && pwd)
runner=${MPIEXEC:-mpiexec}
python=${AMR_PYTHON:-python3}
run() {
  local path=$1 n=$2 executable=$3 option=$4
  shift 4
  mkdir -p "$path/PT/plots"
  # Preserve expected errors as well as successful raw receipts. A timeout
  # or process crash can never satisfy a typed refusal without its message.
  ( cd "$path"
    set +e
    timeout "${AMR_TIMEOUT:-120}" env -u AMPS_AMR_CROSSING_LOCAL_WEIGHTS "$@" "$runner" -n "$n" "$executable" "$option" >run.log 2>&1
    echo "$?" >exit.status
  )
}
for ranks in 1 4; do
  for orbit in straight gyro-base gyro-half; do
    for arm in legacy owner poison reverse; do
      run "$out/$arm/r$ranks-$orbit" "$ranks" "$bounded" --amr-crossing-mixed \
        AMPS_AMR_CROSSING_CASE="$orbit" AMPS_AMR_CROSSING_LOCAL_WEIGHTS=1 AMPS_AMR_WEIGHT_TEST="$arm"
    done
    for mesh in mixed uniform; do
      for arm in legacy owner; do
        run "$out/equal/$arm/$mesh-$ranks-$orbit" "$ranks" "$bounded" "--amr-crossing-$mesh" \
          AMPS_AMR_CROSSING_CASE="$orbit" AMPS_AMR_WEIGHT_TEST="$arm"
      done
    done
  done
  for arm in pair guards; do
    run "$out/$arm/r$ranks-straight" "$ranks" "$bounded" --amr-crossing-mixed \
      AMPS_AMR_CROSSING_CASE=straight AMPS_AMR_CROSSING_LOCAL_WEIGHTS=1 AMPS_AMR_WEIGHT_TEST="$arm"
  done
  run "$out/birth-deposit/r$ranks" "$ranks" "$bounded" --amr-crossing-uniform \
    AMPS_AMR_CROSSING_CASE=straight AMPS_AMR_WEIGHT_TEST=birth-deposit
  run "$out/periodic/r$ranks" "$ranks" "$periodic" --periodic-weight-crossing
done
for arm in stale unroutable wrong-mover late gc-species remote-unroutable wrong-owner; do
  ranks=1
  if [[ $arm == remote-unroutable || $arm == wrong-owner ]]; then ranks=4; fi
  run "$out/$arm/r$ranks-straight" "$ranks" "$bounded" --amr-crossing-mixed \
    AMPS_AMR_CROSSING_CASE=straight AMPS_AMR_CROSSING_LOCAL_WEIGHTS=1 AMPS_AMR_WEIGHT_TEST="$arm"
done
for arm in legacy owner poison reverse pair; do
  "$python" "$source_dir/check_amr_weight_transport.py" "$out/$arm" --arm "$arm" --output "$out/$arm-result.json"
done
for arm in legacy owner; do
  "$python" "$source_dir/check_amr_particle_crossing.py" "$out/equal/$arm" --output "$out/equal-$arm.json"
done
"$python" "$source_dir/check_amr_weight_transport.py" "$out" --arm controls --output "$out/controls.json"
