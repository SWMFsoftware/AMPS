#!/bin/sh
set -eu
src_dir=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
build_dir=$(mktemp -d "${TMPDIR:-/tmp}/srcsep-b9.XXXXXX")
trap 'rm -rf "$build_dir"' EXIT HUP INT TERM
common="$src_dir/../src/models/sep_common"
source="$src_dir/util/sep_b9_legacy_exchange.cpp"
python3 -B "$src_dir/validation/physics/b9_exchange_reference.py" verify
python3 -B "$src_dir/validation/physics/b9_exchange_reference.py" packet > "$build_dir/packet"

build_probe() {
    input=$1
    shift
    ${CXX:-c++} -std=c++11 -Wall -Wextra -Werror -pedantic -O2 -I"$src_dir/util" -I"$common" \
        "$input" "$src_dir/util/sep_b8_legacy_rates.cpp" "$common/sep_transport_common.cpp" \
        "$src_dir/test/b9/test_legacy_exchange.cpp" "$@"
}

build_probe "$source" -o "$build_dir/exchange"
"$build_dir/exchange" < "$build_dir/packet"
build_probe "$source" -fsanitize=address,undefined -fno-omit-frame-pointer -no-pie -o "$build_dir/exchange-san"
ASAN_OPTIONS=detect_leaks=0 "$build_dir/exchange-san" < "$build_dir/packet"

run_mutant() {
    name=$1
    edit=$2
    assertion=$3
    sed "$edit" "$source" > "$build_dir/$name.cpp"
    if cmp -s "$source" "$build_dir/$name.cpp"; then
        echo "ERROR B9 $name mutant did not modify the source"
        exit 1
    fi
    build_probe "$build_dir/$name.cpp" -o "$build_dir/$name"
    if "$build_dir/$name" < "$build_dir/packet" > "$build_dir/$name.log" 2>&1; then
        echo "FAIL B9 $name mutant survived"
        exit 1
    fi
    if ! grep -q -F "$assertion" "$build_dir/$name.log"; then
        cat "$build_dir/$name.log"
        exit 1
    fi
    echo "PASS B9 $name detected by $assertion"
}

# Plant faults in the actual proposal arithmetic and rate builder.
run_mutant wrong-payment 's/waveJ + requestTotalJ \/ 2/waveJ + requestTotalJ/' \
    'signed transfer failed the independent orbit oracle'
run_mutant fixed-host-momentum '/const Velocity next = Encode(frame, orbit.momentum, pitch);/c\  Velocity next = Encode(frame, orbit.momentum, pitch);\n  const double fix = std::hypot(before.parallel,before.normal)/std::hypot(next.parallel,next.normal);\n  next.parallel *= fix; next.normal *= fix;' \
    'signed transfer failed the independent orbit oracle'
run_mutant missing-particle-clock 's/conductance \* clock(lo)/conductance * (clock(lo) > 0 ? 1.0L : 0.0L)/' \
    'link rate disagrees with independent physical clocks'
run_mutant missing-wave-clock 's/band.shapeIntegralPerM \/ frame.gamma/band.shapeIntegralPerM/' \
    'link rate disagrees with independent physical clocks'
run_mutant closed-open-endpoint 's/nearGap, farGap, band.upperIncluded, true/nearGap, farGap, true, true/' \
    'open spectral pitch endpoint'
run_mutant missing-gap-wall '/proposed\[j+1\].leftPerS = conductance /a\    if (j > 0 \&\& mesh.linkBin[j-1] < 0) proposed[j].leftPerS = proposed[j].rightPerS;' \
    'gap wall has nonzero outward or missing inward rate'
# Unlike the prescribed-transfer fault above these two mutate the
# chronological Scatter path that B11 uses during every coupled host step.
run_mutant shifted-resolved-debit 's/result.magneticChangeJ\[mesh.linkBin\[link\]\]/result.magneticChangeJ[(mesh.linkBin[link]+1)%result.magneticChangeJ.size()]/' \
    'B9 independent resolved terminal bin work'
run_mutant missing-scatter-equipartition 's/slope \* (mesh.pitch\[next\]-mesh.pitch\[i\])\/2/slope * (mesh.pitch[next]-mesh.pitch[i])/' \
    'B9 telescoping energy and bin attribution'
run_mutant reversed-propagation 's/frame->branch = branch;/frame->branch = -branch;/' \
    'B9 frame changed prescribed propagation or line orientation'
# Reversing the boost into the nonfiring orbit changes its local diffusion
# coefficient; the test decodes that orbit independently through plasma SI.
run_mutant foreign-frame-sign 's/const long double parallel=-((2\*gamma2/const long double parallel=((2*gamma2/' \
    'two-frame mark rate or resonant bin'
run_mutant duplicate-magnetic-payment 's/mark.magneticJ=-weight\*frame.gamma/mark.magneticJ=-2*weight*frame.gamma/' \
    'two-frame independent work readback'
# A positive optical residual can be much smaller than a fresh open
# uniform permits. Plant a missing guard in the single-branch host clock.
run_mutant missing-carried-clock-guard 's/if (!(remaining-wait < remaining))/if (wait < 0)/' \
    'non-advancing carried clock did not refuse before consuming a mark'
