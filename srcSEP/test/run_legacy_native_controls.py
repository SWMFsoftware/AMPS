#!/usr/bin/env python3
"""Weekly native controls of the legacy Track B stages that need their own builds.

Run from a configured and built AMPS workspace (the srcSEP orchestrator's
``build`` step, application ``test/sep_reduced_front__field_line``)::

    python3 -B srcSEP/test/run_legacy_native_controls.py --amps ./amps \
        --build-revision REV --output-dir DIR [--jobs 4] [--make-jobs 4]

The nightly srcSEP runner runs the nominal B6-B9 native matrices against the
single nightly executable. The controls here change production code, so each
needs a separate native build, and the nightly build is MPI-only. They run in
the weekly long routine (utility/nightly/runners.long.json, runner
``sep-legacy-native-controls``) through the orchestrator step
``legacy-native-controls``. Each variant is built in a private copy of the
configured workspace (``make PTDIR=... MYDIR=... amps``), never in place:

* ``b7-integrated`` / ``b7-resolved``: the one-line cap-overwrite removal of
  srcSEP/test/README.md "Reproduce the B7 cap overwrite controls". The
  unchanged B7N01 boundary fixture must fail its whole-line ledger and cap
  readback (run_b7_native_transport.py --overwrite-mutants, 12 cases).
* ``fixed-host-momentum``, ``velocity-only-edge``, ``missing-particle-clock``:
  srcSEP/test/b9/plant_native_mutant.py. Each B9N01 launch must reach its
  named assertion (run_b9_native_exchange.py --expect-mutant).
* ``openmp``: the unmodified sources reconfigured with ``Config.pl
  -openmp=on``. The B9 coupled, frozen and peer-refusal fixtures must agree
  exactly between one and two OpenMP workers and one and two MPI ranks
  (24 cases), which exercises the per-thread proposal queues.

``summary.json`` has one row per variant build and per launched case, plus
one row per campaign for its runner exit status (which includes the runners'
own one-/two-rank and layout comparisons) and a case-count row when a
campaign's report does not have its declared size. Exit status 0 only when
every row PASSes.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
TESTS = ROOT / "srcSEP" / "test"
APPLICATION = "test/sep_reduced_front__field_line"

# README recipe: replace the cap writer's assignment with this comment.
B7_COMMENT = "// B7 mutant: retain the cap's pre-enforcement energy."
B7_EDITS = {
    "b7-integrated": ("turbulence_advection_kolmogorov.cpp",
                      "wave_data[1] = RightBoundaryInitialEminus[field_line_idx];"),
    "b7-resolved": ("turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp",
                    "spectrum[OffsetMinus(j)] = "
                    "RightBoundaryInitialWminusSpectrum[field_line_idx][j]*volume_last;"),
}
# plant_native_mutant.py name -> (edited source relative to srcSEP, B9 mode,
# expected number of launches on 1 and 2 ranks).
B9_MUTANTS = {
    "fixed-host-momentum": ("legacy_b9_exchange.cpp", "coupled", 4),
    "velocity-only-edge": ("legacy_b9_exchange.cpp", "edge", 2),
    "missing-particle-clock": ("util/sep_b9_legacy_exchange.cpp", "coupled", 4),
}
B7_OVERWRITE_CASES = 12
OPENMP_LAYOUT_CASES = 24
# Not copied into a variant workspace: evidence and generated test output.
SKIP = {"test_output", ".git"}


def digest(path: Path) -> str:
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            sha.update(chunk)
    return sha.hexdigest()


def run_logged(command, log: Path, cwd: Path = ROOT, env=None) -> int:
    with log.open("a") as stream:
        stream.write("$ " + " ".join(map(str, command)) + "\n")
        stream.flush()
        return subprocess.run([str(part) for part in command], cwd=str(cwd), env=env,
                              stdout=stream, stderr=subprocess.STDOUT).returncode


def copy_workspace(target: Path) -> None:
    """Copy the configured workspace without its evidence directories."""
    target.mkdir(parents=True)
    for entry in sorted(ROOT.iterdir()):
        if entry.name in SKIP or entry.name.startswith("run_test_"):
            continue
        subprocess.run(["cp", "-a", "--reflink=auto", str(entry), str(target / entry.name)],
                       check=True)


def edit_both_copies(target: Path, relative: str, old: str, new: str) -> None:
    """Change srcSEP/<relative> and its configured copy build/main/<relative>."""
    paths = [target / "srcSEP" / relative, target / "build" / "main" / relative]
    texts = [path.read_text() for path in paths]
    if texts[0] != texts[1] or texts[0].count(old) != 1:
        raise RuntimeError(f"{relative}: expected one anchor in identical configured copies")
    for path in paths:
        path.write_text(texts[0].replace(old, new, 1))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--amps", type=Path, required=True, help="nominal configured build")
    parser.add_argument("--build-revision", required=True)
    parser.add_argument("--output-dir", type=Path, required=True, help="fresh evidence directory")
    parser.add_argument("--jobs", type=int, default=4, help="parallel variant builds and cases")
    parser.add_argument("--make-jobs", type=int, default=4, help="make -j of each variant build")
    parser.add_argument("--keep", action="store_true", help="keep the variant workspaces")
    args = parser.parse_args()
    if args.jobs < 1 or args.make_jobs < 1:
        parser.error("--jobs and --make-jobs must be positive")
    nominal = args.amps.resolve(strict=True)
    if not (ROOT / "build" / "main").is_dir():
        parser.error("run from a configured workspace with build/main")
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    scratch = Path(tempfile.mkdtemp(prefix="srcsep-legacy-controls."))
    # Each variant build gets an explicit -j; an inherited MAKEFLAGS (the
    # nightly sets -j16) would oversubscribe the parallel builds.
    env = {key: value for key, value in os.environ.items() if key != "MAKEFLAGS"}
    env["OMP_NUM_THREADS"] = "1"
    rows, variants = [], {}

    def build(name: str):
        workspace = scratch / name
        log = output / f"build-{name}.log"
        try:
            copy_workspace(workspace)
            if name in B7_EDITS:
                relative, statement = B7_EDITS[name]
                edit_both_copies(workspace, relative, statement, B7_COMMENT)
            elif name in B9_MUTANTS:
                relative = B9_MUTANTS[name][0]
                code = run_logged([sys.executable, "-B", TESTS / "b9" / "plant_native_mutant.py",
                                   name, workspace], log, env=env)
                if code:
                    raise RuntimeError(f"plant_native_mutant.py exited {code}")
            else:
                relative = None
                # A clean reconfiguration: the OpenMP compiler flags and the
                # hybrid compilation-mode macro apply to every object.
                shutil.rmtree(workspace / "build")
                stale = workspace / "amps"
                if stale.exists() or stale.is_symlink():
                    stale.unlink()
                for command in (["./Config.pl", f"-application={APPLICATION}"],
                                ["./Config.pl", "-openmp=on"]):
                    code = run_logged(command, log, cwd=workspace, env=env)
                    if code:
                        raise RuntimeError(f"{' '.join(command)} exited {code}")
            if relative is not None and digest(workspace / "srcSEP" / relative) == digest(ROOT / "srcSEP" / relative):
                raise RuntimeError(f"{relative} is unchanged in the variant")
            code = run_logged(["make", "-C", workspace, f"-j{args.make_jobs}",
                               f"PTDIR={workspace}", f"MYDIR={workspace}", "amps"], log, env=env)
            if code:
                raise RuntimeError(f"make exited {code}")
            executable = output / f"amps-{name}"
            shutil.copy2(workspace / "amps", executable)
            variants[name] = {
                "modified_source": f"srcSEP/{relative}" if relative else None,
                "source_sha256": digest(workspace / "srcSEP" / relative) if relative else None,
                "executable_sha256": digest(executable), "build_log": log.name}
            return {"check": f"build:{name}", "status": "PASS", "reason": "", "log": log.name}
        except (OSError, RuntimeError, subprocess.SubprocessError) as error:
            return {"check": f"build:{name}", "status": "ERROR", "reason": str(error), "log": log.name}
        finally:
            if not args.keep:
                shutil.rmtree(workspace, ignore_errors=True)

    names = [*B7_EDITS, *B9_MUTANTS, "openmp"]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        builds = dict(zip(names, pool.map(build, names)))
    rows.extend(builds.values())

    def campaign(name: str, command, expected: int, needs):
        report = output / name / "results.json"
        if any(builds[item]["status"] != "PASS" for item in needs):
            rows.append({"check": f"{name}:report", "status": "ERROR",
                         "reason": f"not run: build failed for {needs}"})
            return
        log = output / f"{name}.log"
        code = run_logged([sys.executable, "-B", *command, "--build-revision", args.build_revision,
                           "--output-dir", output / name], log, env=env)
        try:
            cases = json.loads(report.read_text())["results"]
        except (OSError, ValueError, KeyError) as error:
            rows.append({"check": f"{name}:report", "status": "ERROR",
                         "reason": f"runner exit {code}, no report: {error}", "log": log.name})
            return
        for case in cases:
            case_log = case.get("log", "")
            rows.append({"check": f"{name}/{case['check']}", "status": case["status"],
                         "reason": case.get("reason", ""),
                         "log": str(Path(name) / case_log) if case_log and not Path(case_log).is_absolute()
                         else case_log})
        rows.append({"check": f"{name}:report", "status": "PASS" if code == 0 else "FAIL",
                     "reason": "" if code == 0 else
                     f"runner exit {code} (case, comparison or unchanged-executable check)",
                     "log": log.name})
        if len(cases) != expected:
            rows.append({"check": f"{name}:case-count", "status": "ERROR",
                         "reason": f"{len(cases)} cases, declared {expected}"})

    b9 = TESTS / "run_b9_native_exchange.py"
    campaign("b7-cap-overwrite",
             [TESTS / "run_b7_native_transport.py", "--amps", nominal, "--ranks", "1", "2",
              "--modes", "boundary", "--jobs", str(args.jobs), "--timeout-s", "420",
              "--overwrite-mutants", output / "amps-b7-integrated", output / "amps-b7-resolved"],
             B7_OVERWRITE_CASES, ("b7-integrated", "b7-resolved"))
    for name, (_, mode, expected) in B9_MUTANTS.items():
        campaign(f"b9-mutant-{name}",
                 [b9, "--amps", output / f"amps-{name}", "--ranks", "1", "2", "--jobs", "2",
                  "--modes", mode, "--expect-mutant", name],
                 expected, (name,))
    campaign("b9-openmp-layouts",
             [b9, "--amps", output / "amps-openmp", "--ranks", "1", "2", "--workers", "1", "2",
              "--modes", "coupled", "frozen", "peer-refusal", "--jobs", str(args.jobs),
              "--timeout-s", "420"],
             OPENMP_LAYOUT_CASES, ("openmp",))

    summary = {"schema": "srcsep-legacy-native-controls-v1",
               "build_revision": args.build_revision, "nominal_executable": str(nominal),
               "nominal_executable_sha256": digest(nominal), "variants": variants,
               "results": rows}
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if not args.keep:
        shutil.rmtree(scratch, ignore_errors=True)
    for row in rows:
        print(f"{row['status']} {row['check']} {row.get('reason', '')}".rstrip(), flush=True)
    return 0 if all(row["status"] == "PASS" for row in rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
