#!/usr/bin/env python3
"""Weekly native controls of the legacy Track B stages that need their own builds.

Run from a configured and built AMPS workspace (the srcSEP orchestrator's
``build`` step, application ``test/sep_reduced_front__field_line``)::

    python3 -B srcSEP/test/run_legacy_native_controls.py --amps ./amps \
        --build-revision REV --output-dir DIR [--jobs 4] [--make-jobs 4]

The nightly srcSEP runner runs the nominal B6-B10 native matrices against
one MPI-only executable. The weekly controls change build configuration or
plant faults in production code. They run in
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
  (24 cases), which exercises the per-thread proposal queues. B10 adds
  eight uninterrupted and checkpoint-refusal cases on those layouts.
* ``b9-480-prefix``: four resolved 480-marker initialization and
  two-batch work checks on the existing MPI-only executable.
* ``B10_MUTANTS``: 36 cases compare live save state, restored particle and
  wave state, known rate and energy observables, and the late-veto boundary.
* ``schema5-writer`` / ``schema5-reader``: linked operator drivers from the
  pinned previous source and the current build, respectively. The saved
  schema-5 image and the continued state must agree byte for byte across
  the writer/reader boundary on one and two MPI ranks.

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
import re
import shutil
import subprocess
import sys
import tempfile

from b9.plant_native_mutant import EDITS as B9_EDITS
from b11_benchmark_contract import fault_control_keys

ROOT = Path(__file__).resolve().parents[2]
TESTS = ROOT / "srcSEP" / "test"
APPLICATION = "test/sep_reduced_front__field_line"
SCHEMA5_PREDECESSOR = "1b0921dc63c470bb1ee6c1d446a6017981744b50"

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
# Plant the save side effect after file publication. The reader then loads
# a valid image while the writer's live particle RNG has advanced. Reset
# depth or the consumed marker in the detached replacement for independent
# restore-side controls.
B10_MUTANTS = {
    "save-rng": ("physics_checkpoint.cpp",
                 "  return Agreed(local);\n}\n\nstatic T::Status LoadCollectiveImpl",
                 "  status=Agreed(local);\n"
                 "  if(image.legacy==LegacyMode::Exchange && status.ok())\n"
                 "    for(auto* cell=FL::FieldLinesAll[0].GetFirstSegment();cell;cell=cell->GetNext())\n"
                 "      if(cell->Thread==PIC::ThisThread)\n"
                 "        for(long p=cell->FirstParticleIndex;p!=-1;p=PB::GetNext(p)) {\n"
                 "          T::OperatorRandomState state;\n"
                 "          auto* at=PB::GetParticleDataPointer(p)+SEP::Offset::OperatorRandomStates+\n"
                 "              static_cast<int>(A::StochasticOperator::Dmumu)*sizeof(state);\n"
                 "          std::memcpy(&state,at,sizeof state);\n"
                 "          // Advance the live Dmumu draw state by one SplitMix64 increment after publication.\n"
                 "          state.stream.integerState+=UINT64_C(0x9e3779b97f4a7c15);\n"
                 "          std::memcpy(at,&state,sizeof state);\n"
                 "        }\n"
                 "  return status;\n}\n\nstatic T::Status LoadCollectiveImpl"),
    "reset-depth": ("physics_checkpoint.cpp",
                    "entry->opticalDepth=saved.depth;", "entry->opticalDepth=0;"),
    "stale-waves": ("legacy_b9_exchange.cpp",
                    "std::copy_n(branch,count,waves.magneticJ.begin());",
                    "std::copy_n(branch,count,waves.magneticJ.begin());\n"
                    "    if (selected->restartEnabled && selected->completed>0)\n"
                    "      for (std::size_t j=0;j<count;++j)\n"
                    "        waves.magneticJ[j]=spectral ? LegacyRates::SupportedSlabBand(j).shapeIntegralPerM/\n"
                    "            LegacyRates::SupportedSlabBand(-1).shapeIntegralPerM : 1.0;"),
    "replay-request": ("legacy_b9_exchange.cpp",
                       "const long double requestJ=found->requestConsumed ? 0 : found->requestTotalJ;",
                       "const long double requestJ=found->requestTotalJ;"),
    "consumed-not-restored": ("physics_checkpoint.cpp",
                              "entry->requestConsumed=saved.consumed;",
                              "entry->requestConsumed=false;"),
    "early-commit": ("physics_checkpoint.cpp",
                     "  status=Agreed(local);\n  if(!status.ok()){DiscardReplacement(&staged);return status;}",
                     "  if(probe)Commit(&staged);\n"
                     "  status=Agreed(local);\n  if(!status.ok()){DiscardReplacement(&staged);return status;}"),
    "rounded-edge": ("physics_checkpoint.cpp", "entry->pitchState=saved.pitch;",
        "const auto& records=image->lines[0].segments.at(saved.segment).particles;\n"
        "      const auto record=std::find_if(records.begin(),records.end(),[&](const std::string& row) {\n"
        "        return Word<std::uint64_t>(row,SEP::Offset::StableParticleId)==saved.id;\n"
        "      });\n"
        "      auto* bytes=reinterpret_cast<PB::byte*>(const_cast<char*>(record->data()));\n"
        "      SEP::Turbulence::LegacyExchange::Orbit orbit;\n"
        "      SEP::Turbulence::LegacyExchange::Decode(TurbOwner::B9CheckpointOwner()->frame,\n"
        "          {PB::GetVParallel(bytes),PB::GetVNormal(bytes)},&orbit);\n"
        "      const auto cut=std::upper_bound(entry->mesh.pitch.begin(),entry->mesh.pitch.end(),orbit.pitch);\n"
        "      entry->pitchState=cut==entry->mesh.pitch.begin()?0:cut-entry->mesh.pitch.begin()-1;"),
    "other-owner-history": ("physics_checkpoint.cpp",
        "entry->opticalDepth=saved.depth;", "entry->opticalDepth=PIC::ThisThread==0?saved.depth:0;"),
    "double-payment": ("legacy_b9_exchange.cpp",
        "MPI_Allreduce(MPI_IN_PLACE,next.data(),cells*count,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);",
        "MPI_Allreduce(MPI_IN_PLACE,next.data(),cells*count,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);\n"
        "  if(selected->restartEnabled && !frozen)\n"
        "    for(int cell=0;cell<cells;++cell)\n"
        "      for(int j=0;j<count;++j)\n"
        "        next[cell*count+j]+=next[cell*count+j]-Waves(line.GetSegment(cell),spectral)[active*count+j];"),
}
B7_OVERWRITE_CASES = 12
OPENMP_LAYOUT_CASES = 24
HOST_WEIGHT = "radial[i]/radialTotal*dualWidth*(1+anisotropy*mu)*jacobian/(2*replicasPerNode)"
B11_MUTANTS = {
    "double-host-weight": ("util/sep_b9_native_validation.cpp", HOST_WEIGHT,
                           HOST_WEIGHT.replace("/(2*replicasPerNode)","/replicasPerNode")),
    "omit-host-jacobian": ("util/sep_b9_native_validation.cpp", HOST_WEIGHT,
                          HOST_WEIGHT.replace("*jacobian", "")),
    "stale-live-waves": ("legacy_b9_exchange.cpp", "std::copy_n(branch,count,waves.magneticJ.begin());",
        "std::copy_n(branch,count,waves.magneticJ.begin());\n"
        "    if (selected->completed>0)\n"
        "      for (std::size_t j=0;j<count;++j)\n"
        "        waves.magneticJ[j]=spectral ? LegacyRates::SupportedSlabBand(j).shapeIntegralPerM/\n"
        "            LegacyRates::SupportedSlabBand(-1).shapeIntegralPerM : 1.0;"),
}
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
    # Clean native builds can insert CheckMacro.pl's declaration checks.
    # Verify the actual source after excluding just those marked blocks,
    # and retain each build's own checks when applying the mutation.
    guard = r"/\* AMPS_CHECKMACRO_BEGIN \*/.*?/\* AMPS_CHECKMACRO_END \*/\n"
    normalized = [re.sub(guard, "", source, flags=re.DOTALL) for source in texts]
    if normalized[0] != normalized[1] or any(source.count(old) != 1 for source in texts):
        raise RuntimeError(f"{relative}: expected one anchor in identical configured copies")
    for path, source in zip(paths, texts):
        path.write_text(source.replace(old, new, 1))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--amps", type=Path, required=True, help="nominal configured build")
    parser.add_argument("--build-revision", required=True)
    parser.add_argument("--output-dir", type=Path, required=True, help="fresh evidence directory")
    parser.add_argument("--b10-only", action="store_true",
                        help="run the B10 fault and OpenMP cases, reusing the weekly build workflow")
    parser.add_argument("--schema5-writer", type=Path,
                        help="reuse an independently built operator executable from the pinned predecessor")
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
            if name=="schema5-reader" or (name=="schema5-writer" and args.schema5_writer):
                executable=output/f"amps-{name}"
                if name=="schema5-reader":
                    code=link_operator(ROOT,executable,log)
                    if code:
                        raise RuntimeError(f"B10 checkpoint operator link exited {code}")
                else:
                    shutil.copy2(args.schema5_writer.resolve(strict=True),executable)
                    log.write_text(f"Supplied pinned writer: {args.schema5_writer.resolve()}\n")
                variants[name]={"executable_sha256":digest(executable),"build_log":log.name,
                                "source_revision":args.build_revision if name=="schema5-reader"
                                else SCHEMA5_PREDECESSOR}
                return {"check":f"build:{name}","status":"PASS","reason":"","log":log.name}
            copy_workspace(workspace)
            if name in B7_EDITS:
                relative, statement = B7_EDITS[name]
                edit_both_copies(workspace, relative, statement, B7_COMMENT)
            elif name in B9_MUTANTS:
                relative, old, new = B9_EDITS[name]
                edit_both_copies(workspace, relative, old, new)
            elif name in B10_MUTANTS:
                relative, old, new = B10_MUTANTS[name]
                edit_both_copies(workspace, relative, old, new)
            elif name in B11_MUTANTS:
                relative, old, new = B11_MUTANTS[name]
                edit_both_copies(workspace, relative, old, new)
            else:
                relative = None
                # A clean reconfiguration: the OpenMP compiler flags and the
                # hybrid compilation-mode macro apply to every object.
                shutil.rmtree(workspace / "build")
                stale = workspace / "amps"
                if stale.exists() or stale.is_symlink():
                    stale.unlink()
                if name=="schema5-writer":
                    # Rebuild the predecessor PIC and application sources
                    # with the site's matching compiler and layout. Reading
                    # an image made by this checkout would not test a
                    # previous writer. Use a local git object, never a
                    # generated stand-in for the old schema or physics.
                    archive=scratch/"schema5-source.tar"
                    with archive.open("wb") as stream, log.open("a") as errors:
                        subprocess.run(["git","archive",SCHEMA5_PREDECESSOR,"src","srcSEP","srcInterface"],
                                       cwd=ROOT,env=env,stdout=stream,stderr=errors,check=True)
                    source_digest=digest(archive)
                    for directory in ("src","srcSEP","srcInterface"):
                        shutil.rmtree(workspace/directory)
                    if run_logged(["tar","-xf",archive,"-C",workspace],log,env=env):
                        raise RuntimeError("cannot extract pinned schema-5 sources")
                for command in (["./Config.pl", f"-application={APPLICATION}"],
                                ["./Config.pl", "-openmp=on" if name=="openmp" else "-openmp=off"]):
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
            if name=="schema5-writer":
                code=link_operator(workspace,executable,log)
                if code:
                    raise RuntimeError(f"predecessor checkpoint operator link exited {code}")
            else:
                shutil.copy2(workspace / "amps", executable)
            variants[name] = {
                "modified_source": f"srcSEP/{relative}" if relative else None,
                "source_sha256": digest(workspace / "srcSEP" / relative) if relative else None,
                "executable_sha256": digest(executable), "build_log": log.name}
            if name=="schema5-writer":
                variants[name].update(source_revision=SCHEMA5_PREDECESSOR,archive_sha256=source_digest)
            return {"check": f"build:{name}", "status": "PASS", "reason": "", "log": log.name}
        except (OSError, RuntimeError, subprocess.SubprocessError) as error:
            return {"check": f"build:{name}", "status": "ERROR", "reason": str(error), "log": log.name}
        finally:
            if not args.keep:
                shutil.rmtree(workspace, ignore_errors=True)

    def link_operator(workspace, executable, log):
        operator_env=dict(env,AMPS_INTEGRATION_REPO=str(workspace),AMPS_INTEGRATION_OUTPUT=str(executable))
        return run_logged(["make","-f",workspace/"srcSEP/test/native_standalone_integration.mk",
                           f"PTDIR={workspace}",f"MYDIR={workspace}","native-checkpoint-operators"],
                          log,cwd=workspace,env=operator_env)

    b10_builds=[*B10_MUTANTS,"openmp","schema5-reader","schema5-writer"]
    names = b10_builds if args.b10_only else [*B7_EDITS, *B9_MUTANTS, *b10_builds, *B11_MUTANTS]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        builds = dict(zip(names, pool.map(build, names)))
    rows.extend(builds.values())

    def campaign(name: str, command, expected: int, needs, *, interpreter=sys.executable):
        report = output / name / "results.json"
        if any(builds[item]["status"] != "PASS" for item in needs):
            rows.append({"check": f"{name}:report", "status": "ERROR",
                         "reason": f"not run: build failed for {needs}"})
            return
        log = output / f"{name}.log"
        code = run_logged([interpreter, "-B", *command, "--build-revision", args.build_revision,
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
    if not args.b10_only:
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
        campaign("b9-480-prefix",
                 [TESTS / "run_b9_feedback_qualification.py", "--amps", nominal, "--suite", "pilot",
                  "--model", "wave-number-resolved", "--density", "600", "--host-step-s", "25",
                  "--host-steps", "2", "--representatives", "480", "--branches", "1",
                  "--first-key", "882500", "--keys", "1", "--jobs", str(min(4, args.jobs)),
                  "--timeout-s", "360"],
                 4, (), interpreter=env.get("B11_PYTHON", "/usr/bin/python3"))
        campaign("b11-native-faults",
                 [TESTS / "b11_native_fault_controls.py", "--amps", nominal,
                  "--double-host-weight", output / "amps-double-host-weight",
                  "--omit-host-jacobian", output / "amps-omit-host-jacobian",
                  "--stale-live-waves", output / "amps-stale-live-waves"],
                 len(fault_control_keys()), tuple(B11_MUTANTS),
                 interpreter=env.get("B11_PYTHON", "/usr/bin/python3"))
    campaign("b10-openmp-layouts",
             [TESTS / "run_b10_legacy_workflow.py", "--amps", output / "amps-openmp",
              "--ranks", "1", "2", "--workers", "1", "2", "--openmp",
              "--jobs", str(args.jobs), "--timeout-s", "420"],
             8, ("openmp",))
    for name in B10_MUTANTS:
        layout = ["--ranks", "1", "2"]
        expected = 4
        if name=="rounded-edge":
            layout += ["--models", "wave-number-resolved"]
            expected = 2
        if name=="other-owner-history":
            layout = ["--ranks", "2"]
            expected = 2
        if name=="consumed-not-restored":
            expected = 8
        campaign(f"b10-mutant-{name}",
                 [TESTS / "run_b10_legacy_workflow.py", "--amps", output / f"amps-{name}",
                  *layout, "--expect-defect", name],
                 expected, (name,))

    for ranks in (1,2):
        name=f"b10-schema5-n{ranks}"
        log=output/f"{name}.log"
        if any(builds[role]["status"]!="PASS" for role in ("schema5-writer","schema5-reader")):
            rows.append({"check":name,"status":"ERROR","reason":"missing linked schema-5 writer or reader"})
            continue
        code=run_logged([sys.executable,"-B",TESTS/"run_fresh_process_checkpoint_tests.py",
                         "--amps",output/"amps-schema5-reader","--writer-amps",output/"amps-schema5-writer",
                         "--writer-revision",SCHEMA5_PREDECESSOR,"--operator-only","--mpi-ranks",str(ranks),
                         "--output",output/name],log,env=env)
        try:
            report=json.loads((output/name/"summary.json").read_text())
            cases=report["results"]
            valid={row["id"] for row in cases}=={"CP05OF01","CP05OF02","CP05OF03"} and len(cases)==3
            passed=valid and all(row["status"]=="PASS" and row["cut_sha256"] and
                                 row["final_artifact_equality"] for row in cases)
            rows.append({"check":name,"status":"PASS" if passed and code==0 else "FAIL",
                         "reason":"three pinned schema-5 cuts and exact continued state",
                         "log":log.name})
        except (OSError,ValueError,KeyError) as error:
            rows.append({"check":name,"status":"ERROR","reason":str(error),"log":log.name})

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
