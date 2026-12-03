#!/bin/sh
set -eu

src_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
build_dir=$(mktemp -d "${TMPDIR:-/tmp}/srcsep-b8.XXXXXX")
trap 'rm -rf "$build_dir"' EXIT HUP INT TERM
common_dir="$src_dir/../src/models/sep_common"
reference="$src_dir/validation/physics/b8_legacy_rates_reference.py"

# The receipt and pitch-space reference are independent of the production
# C++ rate code. The test compares before rounding a new native wave energy.
python3 -B "$reference" verify
python3 -B "$src_dir/validation/physics/b8_wave_clock_audit.py"
python3 -B "$reference" packet > "$build_dir/fixture"
python3 -B "$src_dir/test/b8/particle_population_reference.py" >> "$build_dir/fixture"

build_probe() {
    source=$1
    shift
    ${CXX:-c++} -std=c++11 -Wall -Wextra -Werror -pedantic -O2 \
        -I"$src_dir/util" -I"$common_dir" \
        "$source" "$common_dir/sep_transport_common.cpp" \
        "$src_dir/test/b8/test_legacy_rates.cpp" "$@"
}

build_probe "$src_dir/util/sep_b8_legacy_rates.cpp" -o "$build_dir/rates"
"$build_dir/rates" < "$build_dir/fixture"

build_probe "$src_dir/util/sep_b8_legacy_rates.cpp" \
    -fsanitize=address,undefined -fno-omit-frame-pointer -no-pie -o "$build_dir/rates-sanitized"
ASAN_OPTIONS=detect_leaks=0 "$build_dir/rates-sanitized" < "$build_dir/fixture"

run_mutant() {
    name=$1
    patch=$2
    assertion=$3
    source="$src_dir/util/sep_b8_legacy_rates.cpp"
    sed "$patch" "$source" > "$build_dir/$name.cpp"
    if cmp -s "$source" "$build_dir/$name.cpp"; then
        echo "ERROR B8 $name mutation did not modify the source"
        exit 1
    fi
    build_probe "$build_dir/$name.cpp" -o "$build_dir/$name"
    if "$build_dir/$name" < "$build_dir/fixture" > "$build_dir/$name.log" 2>&1; then
        echo "FAIL B8 $name mutant survived"
        exit 1
    fi
    if ! grep -Fq "$assertion" "$build_dir/$name.log"; then
        cat "$build_dir/$name.log"
        exit 1
    fi
    echo "PASS B8 $name mutation detected by $assertion"
}

# Omit the explicit wave-clock conversion from Eq. (10) while retaining
# the resonance shift and trajectory clock. Score the dimensional raw rate.
run_mutant omit-wave-clock \
    's/background.magneticFieldT \* frame.waveClock \//background.magneticFieldT \//' \
    'same-panel replay mismatch before energy write'

# A particle contributes its represented count times its accepted proper
# duration. Using unit counts violates independently predicted panel moments.
run_mutant omit-represented-count \
    's/piece.representedCount \* primedDuration/primedDuration/' \
    'count does not cancel the host-slice and orbit-clock factors'

# Removing the distribution-domain check leaves the positivity tests in
# place. The P3 fixture shares the positive two moments and must reach this
# specific independent rejection assertion.
run_mutant admit-by-positivity \
    's/if (domain != PopulationDomain::ControlledLinearPitch)/if (false \&\& domain != PopulationDomain::ControlledLinearPitch)/' \
    'admitted nonempty input solely by nonnegative reconstructed distribution'

# The native-rate scorer (run_b8_native_rates.py) also runs on Python 3.8,
# which lacks math.ulp. Its replacement must equal math.ulp bit for bit, so
# no ulp allowance is widened or narrowed. A failing case prints "FAIL:" and
# set -e stops here; keep this last so it cannot hide the verdicts above.
python3 -B "$src_dir/test/test_b8_native_rates_ulp.py"
echo "PASS B8 native-rate scorer binary64 ulp equals math.ulp"
