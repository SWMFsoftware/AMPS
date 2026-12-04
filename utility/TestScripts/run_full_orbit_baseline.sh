#!/usr/bin/env bash
# Pinned ECSIM full-orbit baseline. Execute with bash, from any directory.
# The scratch path must be outside the checkout. Receipts and the script SHA
# identify the harness separately from the pinned source used for both builds.
# The wind comparison replays matched particle streams to separate source
# changes from sampling noise. Its signed energy diagnostic integrates
# dt*sum_g V_g E_theta,g . (J_lab,g-J_Maxwell,g); it is zero by construction
# for the laboratory source. Agreement with a stored trajectory tests code
# equivalence even when that trajectory exceeds the physical heating limit.
# The independent Table sweep uses each case's own numerical tolerances.
# A complete comparison that differs is FAIL; absent data, corrupt output
# or an unexecuted DiffNum comparison is ERROR. Preserve every case receipt.
if [[ ${BASH_SOURCE[0]} != "$0" ]]; then
    echo "Execute this launcher with bash instead of sourcing it." >&2
    return 2
fi
set -euo pipefail
launcher=$(realpath "${BASH_SOURCE[0]}")
repo=$(realpath "$(dirname "$launcher")/../..")

table_results() {
    /usr/bin/python3 -B - "$@" <<'PY'
import csv
import hashlib
import re
import shutil
import subprocess
import sys
from pathlib import Path

def classify(name, make_exit, make_log, diffs):
    """Table runs can ignore a failing DiffNum subprocess and still print completion."""
    completion = re.compile(rb"Test .+has finished:")
    # Stage breadcrumbs in a diff mean that its final comparison never finished.
    # These same breadcrumbs are ordinary progress in make.log.
    incomplete = re.compile(rb"is missing|_compile\.\.\.$|_run\.\.\.$|ERROR: ", re.M)
    tool_error = b"ERROR in DiffNum"
    finished = False
    broken = make_exit != 0 or not any(p.name.startswith("test_" + name) for p in diffs)
    with make_log.open("rb") as log:
        for line in log:  # a comparison error may also appear after the completion line
            finished |= bool(completion.search(line))
            broken |= tool_error in line
    different = False
    for path in diffs:
        data = path.read_bytes()
        broken |= bool(incomplete.search(data)) or tool_error in data
        different |= bool(data)
    if broken or not finished:
        return "ERROR"
    return "FAIL" if different else "PASS"


def check_scorer(diffnum):
    """Exercise actual DiffNum diagnostics without an MPI build or a reference edit."""
    import tempfile
    with tempfile.TemporaryDirectory(prefix="amps-diffnum-") as directory:
        work = Path(directory)
        output = work / "computed.dat"
        output.write_text("1.0\n")
        missing = subprocess.run(["perl", "-s", str(diffnum), str(output), "absent.ref"],
                                 cwd=work, capture_output=True)
        bad_args = subprocess.run(["perl", "-s", str(diffnum), str(output)],
                                  cwd=work, capture_output=True)
        sentinel = b"ERROR in DiffNum"
        if not (missing.returncode and sentinel in missing.stdout and bad_args.returncode
                and not bad_args.stdout and sentinel in bad_args.stderr):
            raise RuntimeError("DiffNum fault controls did not exercise the requested streams")
        done = b"Test test_probe has finished:\n"
        tests = [
            ("empty difference", 0, done, b"", "PASS"),
            ("suffixed numerical difference", 0, done, b"1 != 2\n", "FAIL"),
            ("compile marker", 0, done, b"test_probe_compile...\n", "ERROR"),
            ("missing diff", 0, done, None, "ERROR"),
            ("missing completion", 0, b"", b"", "ERROR"),
            ("failed make", 2, done, b"", "ERROR"),
            ("missing reference in diff alone", 0, done, missing.stdout, "ERROR"),
            ("stderr-only DiffNum after completion", 0, done + bad_args.stderr, b"", "ERROR"),
        ]
        log, diff = work / "make.log", work / "test_probe[6].diff"
        for label, rc, transcript, contents, expected in tests:
            log.write_bytes(transcript)
            if contents is not None:
                diff.write_bytes(contents)
            verdict = classify("probe", rc, log, [] if contents is None else [diff])
            if verdict != expected:
                raise RuntimeError(f"{label}: expected {expected}, got {verdict}")
            print(f"{label}: {verdict}")


if sys.argv[1] == "--check-scorer":
    check_scorer(Path(sys.argv[2]).resolve())
    sys.exit(0)

tree, out = map(Path, sys.argv[1:])
sys.path.insert(0, str(tree / "utility/nightly"))
from amps_nightly.makefile_runner import config_restore, config_snapshot, workspace_table

targets = [t.name for t in workspace_table(tree) if t.family == "pic-field-solver"]
if len(targets) != 26 or len(set(targets)) != 26:
    sys.exit(f"Expected 26 distinct field-solver Table targets, found {targets}")
(out / "targets.txt").write_text("\n".join(targets) + "\n")
saved = config_snapshot(tree)
passed = True
with (out / "results.tsv").open("w") as results:
    writer = csv.writer(results, delimiter="\t", lineterminator="\n")
    writer.writerow(("target", "verdict", "diffs", "make_exit"))
    for name in targets:
        config_restore(tree, saved)
        row = out / name
        row.mkdir()
        if any(tree.glob("test_*.diff")):
            sys.exit("Unattributed diff before " + name)
        with (row / "make.log").open("wb") as log:
            rc = subprocess.run(["make", "test_" + name, "TESTCOMPILEJOBS=4"],
                                cwd=tree, stdin=subprocess.DEVNULL, stdout=log,
                                stderr=subprocess.STDOUT).returncode
        diffs = sorted(tree.glob("test_*.diff"))
        verdict = classify(name, rc, row / "make.log", diffs)
        for path in diffs:
            shutil.move(str(path), str(row / path.name))
        with (row / "executables.sha256").open("w") as hashes:
            for exe in sorted((tree / ("run_test_" + name)).rglob("*")):
                if exe.name in ("amps", "amps.exe") and exe.is_file():
                    digest = hashlib.sha256(exe.read_bytes()).hexdigest()
                    print(digest, exe.relative_to(tree), file=hashes)
        writer.writerow((name, verdict, len(diffs), rc))
        results.flush()
        passed &= verdict == "PASS"
sys.exit(0 if passed else 1)
PY
}

case "${1:-}" in
    --check-scorer)
        [[ $# == 1 ]] || exit 2
        table_results --check-scorer "$repo/DiffNum.pl"
        exit ;;
    "") [[ $# == 0 ]] || exit 2 ;;
    *) echo "Usage: bash $launcher [--check-scorer]" >&2; exit 2 ;;
esac
src=$(realpath "${AMPS_BASELINE_SOURCE:-$repo}")
test "$(git -C "$src" rev-parse --show-toplevel)" = "$src"
rev=4979d02b2945c82255642caefb1880fda6214d2f
share_rev=b86ad2884b14c1649b5e4ac1f9da2b8ad036723a
util_rev=ddb96a4c9a8beb087e3dc9bf6822e1bc4fbe36c0
data_rev=25a52f24765c44073f33a80a187a4f465e802590
scratch=$(realpath -e "${AMPS_BASELINE_SCRATCH:-$(dirname "$src")}")
case "$scratch/" in "$src/"*) echo "Use scratch outside the AMPS checkout" >&2; exit 2;; esac
private=$(mktemp -d "$scratch/fo-4979d02.XXXXXXXX")
mkdir -p "$src/test_output/gc_pic"
campaign=$(mktemp -d "$src/test_output/gc_pic/fo-current-baseline.XXXXXXXX")
printf '%s\n' "$private" "$rev" "$share_rev" "$util_rev" "$data_rev" >"$campaign/provenance.txt"
# Hash the source before copying. Name the archived file in the manifest so
# verification still checks the evidence after moving it to another machine.
(
    cd "$campaign"
    launcher_path=${launcher#"$repo"/}
    archive_name=run_full_orbit_baseline.sh
    source_sum=$(sha256sum <"$launcher")
    printf '%s  %s\n' "${source_sum%% *}" "$archive_name" >launcher.sha256
    cp -- "$launcher" "$archive_name"
    sha256sum --check --strict --status launcher.sha256

    # The harness can be untracked or locally edited even when the simulation
    # sources are pinned. Attribute it to HEAD only for an exact blob match.
    launcher_revision=uncommitted
    if harness_head=$(git -C "$repo" rev-parse --verify HEAD 2>/dev/null) &&
        git -C "$repo" cat-file blob "$harness_head:$launcher_path" 2>/dev/null | cmp -s - "$archive_name"; then
        launcher_revision=$harness_head
    fi
    printf 'launcher_path=%s\nlauncher_revision=%s\n' "$launcher_path" "$launcher_revision" >>provenance.txt
    cat launcher.sha256 >>provenance.txt
)
mkdir "$private/SWMF_data"
git -C "$src/SWMF_data" archive "$data_rev" PT/AMPS/data | tar -xf - -C "$private/SWMF_data"
git -C "$src/SWMF_data" rev-parse "$data_rev:PT/AMPS/data" >>"$campaign/provenance.txt"
# Both builds share this private reference export. Include each pathname, file's
# contents, and symlink target so additions and removals also change the manifest.
reference_manifest() (
    set -eo pipefail
    cd "$private/SWMF_data"
    export LC_ALL=C
    find . -type f -print0 | sort -z | xargs -0 -r sha256sum --zero || return 1
    find . -type l -printf 'link %p -> %l\0' | sort -z
)
reference_manifest >"$campaign/references.before"
pinned_clone() {
    local tree=$1
    git clone --quiet --no-local --no-checkout "$src" "$tree"
    git -C "$tree" checkout --quiet --detach "$rev"
    test "$(git -C "$tree" rev-parse HEAD)" = "$rev"
    test -z "$(git -C "$tree" status --porcelain)"
    mkdir "$tree/share" "$tree/util"
    git -C "$src/share" archive "$share_rev" | tar -xf - -C "$tree/share"
    git -C "$src/util" archive "$util_rev" | tar -xf - -C "$tree/util"
    ln -s "$private/SWMF_data" "$tree/SWMF_data"
    ln -s "$private/SWMF_data/PT/AMPS/data" "$tree/data"
}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
printf 'Receipts in %s\nPrivate build trees in %s\n' "$campaign" "$private"

# Verify the classifier before running expensive simulations.
git -C "$src" show "$rev:DiffNum.pl" >"$private/DiffNum.pl"
table_results --check-scorer "$private/DiffNum.pl" >"$campaign/scorer-controls.log"
set +e  # collect independent wind and Table campaign exit codes
(
set -euo pipefail
ws="$private/wind"
pinned_clone "$ws"
cd "$ws"
# Match the installed GNU/Open MPI configuration used by the comoving nightly.
printf '%s\n' 'wind: ./Config.pl -install -compiler=gfortran,gcc_mpicc' \
    'wind: ./Config.pl -f-link-option=-lmpi_cxx' >>"$campaign/provenance.txt"
./Config.pl -install -compiler=gfortran,gcc_mpicc >"$campaign/install.log" 2>&1
./Config.pl -f-link-option=-lmpi_cxx >>"$campaign/install.log" 2>&1
sha256sum "$ws/Makefile.conf" >>"$campaign/provenance.txt"
make share_lib >"$campaign/share-build.log" 2>&1
./Config.pl -application=test/gc-application-screen-norm -amps-test=off \
    -spice-path=nospice -spice-kernels=nospice -link-option=./share/lib/libSHARE.a \
    >"$campaign/config.log" 2>&1
make -j12 amps >"$campaign/build.log" 2>&1
sha256sum "$ws/amps" "$ws/share/lib/libSHARE.a" >"$campaign/binary.sha256"
oracle="$ws/test/srcGCUniformOscillation/oracle"
packet="$src/test_output/gc_pic/production-comoving.uWccq95w/seed101/predictions.json"
echo "926a30bec539419fbbbf725dcce92b8912a65c5addfc37ff380155126db0cf7d  $packet" | sha256sum -c -
echo "e97bb9e7311d4ffd59f3d4ec85d3ff4e7f864b82e28b86099363a59478547cc7  $src/test_output/gc_pic/production-comoving.uWccq95w/compare.py" | sha256sum -c -
nightly_rc=0
/usr/bin/python3 -B "$oracle/run_application_nightly.py" \
    "$ws/amps" "$campaign/comoving" --comoving-only --launcher mpiexec \
    >"$campaign/comoving-nightly.log" 2>&1 || nightly_rc=$?
printf '%s\n' "$nightly_rc" >"$campaign/comoving-nightly.exit"
for arm in laboratory comoving; do
    extra=()
    if [[ $arm == comoving ]]; then extra=(--comoving-current); fi
    for frame in moving rest; do
        case_dir="$campaign/$arm-$frame"
        launch_rc=0; score_rc=0
        /usr/bin/python3 -B "$oracle/application_screen.py" run \
            "$ws/amps" "$packet" "smoke-$frame" "$case_dir" \
            --ranks 4 --ppc 64 --full-orbit --revision "$rev" "${extra[@]}" \
            >"$case_dir.launch.log" 2>&1 || launch_rc=$?
        /usr/bin/python3 -B "$oracle/application_screen.py" score \
            "$case_dir" --out "$case_dir/score.json" >"$case_dir.score.log" 2>&1 || score_rc=$?
        printf '%s %s\n' "$launch_rc" "$score_rc" >"$case_dir.exit"
    done
done
/usr/bin/python3 -B - "$src" "$campaign" "$oracle" <<'PY'
import json
import runpy
import sys
from pathlib import Path

src, campaign, oracle = map(Path, sys.argv[1:])
sys.path.insert(0, str(oracle))
import application_screen   # use the pinned clone's scorer in the archived comparison
archive = src / "test_output/gc_pic"
compare = runpy.run_path(str(archive / "production-comoving.uWccq95w/compare.py"))["compare"]
refs = archive / "sw1-periodic-charge.MpwNsWLg/attribution"
reports = []
for arm in ("laboratory", "comoving"):
    for frame in ("moving", "rest"):
        active = arm == "comoving"
        prefix = "local" if active else "laboratory"
        ref = refs / f"{prefix}-{frame}-ppc64-stride8192-baseline"
        name = f"{arm}-{frame}"
        try:
            codes = (campaign / f"{name}.exit").read_text().split()
            if codes != ["0", "0"]:
                raise ValueError(f"launch/score exit codes {codes}")
            report = compare(campaign / name, ref, active, frame, False)
        except Exception as exc:
            report = dict(run=name, implementation_status="ERROR", reason=str(exc))
        reports.append(report)
(campaign / "equivalence.json").write_text(json.dumps(reports, indent=2, allow_nan=False) + "\n")
sys.exit(any(row["implementation_status"] != "PASS" for row in reports))
PY
test "$nightly_rc" -eq 0
)
wind_rc=$?
printf '%s\n' "$wind_rc" >"$campaign/wind.exit"

(
set -euo pipefail
tw="$private/table"
out="$campaign/table"
mkdir "$out"
# Detect contamination by the wind build before comparing any Table case.
reference_manifest >"$campaign/references.before-table"
cmp "$campaign/references.before" "$campaign/references.before-table"
pinned_clone "$tw"
cd "$tw"
# Reproduce the four-rank 26-target reference campaign's Table install.
printf '%s\n' 'table: ./Config.pl -install -compiler=gfortran -spice-path=nospice' >>"$campaign/provenance.txt"
./Config.pl -install -compiler=gfortran -spice-path=nospice >"$out/install.log" 2>&1
printf 'TESTMODE=on\nLINK_SWMF_SHARED_LIB=on\nMPIRUN=mpirun -np 4\nEXTRACOMPILEROPTIONS+=-I%s/share/Library/src/\n' \
    "$tw" >>Makefile.local
test "$(realpath -e data)" = "$private/SWMF_data/PT/AMPS/data"
test "$(realpath -e output)" = "$private/SWMF_data/PT/AMPS/data/output"
sha256sum MakefileTest/Table Makefile.test Makefile.local >"$out/config.sha256"
cp Makefile.local "$out/"
sha256sum "$tw/Makefile.conf" >>"$campaign/provenance.txt"
table_results "$tw" "$out"
)
table_rc=$?
printf '%s\n' "$table_rc" >"$campaign/table.exit"
# Preserve individual verdicts if shared reference integrity fails. The whole
# campaign is then ERROR, including when a previous build/test already failed.
set -e
integrity=PASS
if ! reference_manifest >"$campaign/references.after" ||
   ! cmp "$campaign/references.before" "$campaign/references.after" ||
   ! cmp "$campaign/references.before" "$campaign/references.before-table"; then
    integrity=ERROR
fi
launcher_integrity=PASS
if ! (cd "$campaign" && sha256sum --check --strict --status launcher.sha256); then
    launcher_integrity=ERROR
fi
printf 'wind=%s table=%s reference_integrity=%s launcher_integrity=%s\n' \
    "$wind_rc" "$table_rc" "$integrity" "$launcher_integrity" \
    >"$campaign/baseline.status"
cat "$campaign/baseline.status"
[[ $wind_rc == 0 && $table_rc == 0 && $integrity == PASS && $launcher_integrity == PASS ]]
