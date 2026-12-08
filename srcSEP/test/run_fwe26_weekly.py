#!/usr/bin/env python3
"""Resume one frozen FWE26 qualification within the weekly runner's remaining allocation.

The checkpoint directory is machine-local and outside the disposable weekly
worktree. Only complete per-shard receipts contribute to a later merge.
The weekly table publishes SKIP while evidence is partial and surfaces any
scientific refusal immediately. Each source lane and both native MPI layouts
use the same keyed replica IDs and keep their originally linked executable.
"""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time

from run_fwe26_engine import REFERENCE_SHA, digest, save

ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT / "srcSEP/test"
ASSETS = ROOT / "srcSEP/validation/physics/a5_reference"
LAYOUTS = ("strict", "sanitized", "native-1", "native-2")
# At 47.64 s per strict N=256 replica, a 1/128 shard takes ~25 min.
# Shorter shards allow progress even when earlier long tests use most of the window.
SHARDS = 128
CONFIG = ["-install", "-compiler=gfortran,gcc_mpicc", "-f-link-option=-lmpi_cxx",
          "-application=test/sep_reduced_front__field_line", "-spice-path=nospice", "-openmp=on"]
PINNED = HERE / "fwe26_weekly_inputs.txt"


class WindowEnd(Exception):
    """The remaining science work retains its original inputs and replica IDs."""


class ScienceVerdict(Exception):
    def __init__(self, status, path):
        super().__init__(f"Retained {status} in {path}")
        self.status = status


def inspect_score(path):
    if path.is_file():
        status = read(path)["status"]
        if status in ("FAIL", "ERROR"):
            raise ScienceVerdict(status, path)
        if status != "PASS":
            raise ValueError("unknown stored verdict: " + str(path))


def read(path):
    return json.loads(path.read_text())


def names():
    return {s for s in PINNED.read_text().splitlines() if s and not s.startswith("#")}


def inputs(root, paths):
    return {k: digest(root/k) for k in sorted(paths)}


def identity(manifest):
    return hashlib.sha256(json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def immutable(path, value):
    if path.exists():
        if read(path) != value:
            raise ValueError("frozen weekly record changed: " + str(path))
    else:
        save(path,value)


def run(command, cwd, log, deadline):
    """Give child MPI launchers their own group, leaving no unowned workers at cutoff."""
    budget = deadline-time.time()
    if budget < 1:
        raise WindowEnd()
    with log.open("a") as stream:
        print(command, file=stream, flush=True)
        task = subprocess.Popen(list(map(str,command)), cwd=cwd, stdout=stream,
                                stderr=subprocess.STDOUT, start_new_session=True,
                                env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"))
        try:
            status = task.wait(timeout=budget)
        except BaseException as error:
            try:
                os.killpg(task.pid,signal.SIGTERM)
                task.wait(timeout=8)
            except (ProcessLookupError,subprocess.TimeoutExpired):
                try:
                    os.killpg(task.pid,signal.SIGKILL)
                except ProcessLookupError:
                    pass
                task.wait()
            if isinstance(error,subprocess.TimeoutExpired):
                raise WindowEnd() from error
            raise
        if status:
            raise ValueError(f"exit {status} from {command}; evidence in {log}")


def git_head(repo):
    return subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip()


def snapshot(repo, dest, log, end):
    # Archive only committed files in each already installed local worktree.
    # Native objects embed their build paths, so use this stable directory for
    # its entire life. Source and native entry points always read this image.
    dest.mkdir(parents=True,exist_ok=True)
    archive=dest.parent/(dest.name+".tar")
    run(["git","-C",repo,"archive","-o",archive,"HEAD"],ROOT,log,end)
    run(["tar","-xf",archive,"-C",dest],ROOT,log,end)
    archive.unlink()


def expose_common_build_records(native):
    """Bind the generated native manifest paths to the objects actually linked.

    make lib compiles the common module in src/models/sep_common and flattens
    those objects into build/main/mainlib.a. The generated sources in build/
    have the same layout, which the native FWE26 dependency reader uses.
    Authenticate both archives and every relative dependency before exposing
    the canonical compiler records there. No object or source is regenerated.
    """
    source = native / "src/models/sep_common"
    generated = native / "build/models/sep_common"
    build = source / "build"
    members = ("sep_test_registry", "sep_transport_common")
    archives = (source / "sep_common.a", native / "build/main/mainlib.a")
    for archive in archives:
        contents = subprocess.check_output(["ar", "t", archive], text=True).splitlines()
        for unit in members:
            name = unit + ".o"
            if contents.count(name) != 1:
                raise ValueError(f"{archive} must contain one {name}")
            payload = subprocess.check_output(["ar", "p", archive, name])
            if payload != (build / name).read_bytes():
                raise ValueError(f"linked archive member differs from compiler output: {name}")
    for unit in members:
        dep = (build / (unit + ".d")).read_text().replace("\\\n", " ")
        for entry in dep.splitlines()[0].split(":", 1)[1].split():
            if digest(source / entry) != digest(generated / entry):
                raise ValueError(f"generated common dependency differs: {entry}")
    links = generated / "build"
    if not links.exists():
        links.symlink_to(os.path.relpath(build, generated), target_is_directory=True)
    for unit in members:
        for ext in (".d", ".o"):
            name = unit + ext
            if digest(links / name) != digest(build / name):
                raise ValueError(f"native evidence path differs from canonical object build: {name}")


def execute(args, deadline):
    flow_cache=args.store.resolve()
    flow_cache.mkdir(parents=True,exist_ok=True)
    with (flow_cache/"campaign.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return dispatch(args,deadline,flow_cache)


def dispatch(args, deadline, flow_cache):
    cfg=dict(options=CONFIG,shards=SHARDS,
             build_environment={k:os.environ.get(k,"") for k in
                                ("CC","CXX","FC","CFLAGS","CXXFLAGS","FFLAGS","LDFLAGS")},
             toolchain={s:digest(Path(shutil.which(s)).resolve())
                        for s in ("g++","gfortran","mpicxx","mpiexec","make")},
             companions={s:git_head(ROOT/s) for s in ("share",)})
    # A compiler can discover a project header introduced in a later source
    # revision. The sealed job records its path so the next weekly scan can
    # invalidate a stale job even when none of its top-level TUs changed.
    extras_file=flow_cache/"observed-input-paths.json"
    paths=names()|{s for s in (read(extras_file) if extras_file.exists() else []) if (ROOT/s).is_file()}
    spec=dict(inputs=inputs(ROOT,paths),environment=cfg)
    key=identity(spec)
    active=flow_cache/"active.json"
    # A source edit can make a replay due, but cannot erase a scored failure
    # and start another scientific trial using the same seeds. Check the
    # outstanding signed reference even when the input digest has changed.
    # A genuinely new attempt has its own reviewed reference and error spend.
    if active.exists():
        previous = flow_cache / read(active)["campaign"]
        for layout in LAYOUTS:
            score = previous / layout / "full/score.json"
            if score.is_file() and read(score).get("reference_sha256") == REFERENCE_SHA:
                inspect_score(score)
    # The initial campaign was named before compiling. After dependency
    # discovery allow its expanded identity to resolve to the original image.
    campaign=flow_cache/key
    if active.exists() and read(active)["identity"]==key:
        campaign=flow_cache/read(active)["campaign"]
    campaign.mkdir(exist_ok=True)
    log=campaign/"weekly.log"; image=campaign/"source"; native=campaign/"native"
    index=campaign/"frozen-inputs.json"
    if index.exists() and read(index)!=spec:
        raise ValueError("persistent campaign inputs differ")
    if not index.exists():
        immutable(index,spec)
    for layout in LAYOUTS:
        result=campaign/layout/"full"/"score.json"
        inspect_score(result)
    def command(*argv,cwd=image):
        run(argv,cwd,log,deadline)
    def py(script,*argv):
        command(sys.executable,"-B",image/"srcSEP/test"/script,*argv)
    if not (image/".snapshot-complete").exists():
        snapshot(ROOT,image,log,deadline)
        for folder in cfg["companions"]:
            snapshot(ROOT/folder,image/folder,log,deadline)
        # A clean weekly checkout is required. Refuse local modified parents or
        # uncommitted scorer code before drawing any replicas.
        if inputs(image,spec["inputs"])!=spec["inputs"]:
            raise ValueError("source image differs from weekly input manifest")
        immutable(image/".snapshot-complete",dict(revision=git_head(ROOT),companions=cfg["companions"]))
    if inputs(image,spec["inputs"])!=spec["inputs"]:
        raise ValueError("retained source image changed")
    audit=campaign/"four-layout.json"
    if audit.exists():
        # Re-run the full coverage/digest comparator against all preserved raw
        # rows, including both MPI publications, before reusing a cached PASS.
        py("compare_fwe26_native.py","full",*[campaign/l/"full" for l in LAYOUTS],"--output",audit)
        if read(audit)["physics_status"]!="PASS":
            raise ValueError("stored four-layout science verdict failed")
        return "PASS",str(audit)
    if not (native/".built").exists():
        native.mkdir(exist_ok=True)
        # Use a dedicated second tree because native configuration modifies source
        # files. The immutable independent source image must survive native setup.
        shutil.copytree(image,native,dirs_exist_ok=True)
        command("./Config.pl",*CONFIG,cwd=native)
        command("make","-j"+str(args.jobs),"share_lib",cwd=native)
        command("make","-j"+str(args.jobs),"amps",cwd=native)
        immutable(native/".built",dict(binary=digest(native/"amps")))
    elif read(native/".built")["binary"]!=digest(native/"amps"):
        raise ValueError("retained native executable changed")
    expose_common_build_records(native)
    commands={}
    for layout in LAYOUTS:
        folder=campaign/layout
        folder.mkdir(exist_ok=True)
        if layout.startswith("native"):
            binary=native/"amps"; ranks=int(layout[-1]); workers=max(1,args.jobs//ranks)
            predecessor=folder/"predecessor"/"FWE24.json"
            if not predecessor.exists():
                directory=folder/f"prerequisite-{time.time_ns()}"
                py("run_fwe26_native_predecessor.py",directory,"--binary",binary,"--ranks",ranks)
                predecessor.parent.mkdir(exist_ok=True)
                save(predecessor,read(directory/"FWE24.json"))
            program="run_fwe26_native.py"
            fixed=["--binary",binary,"--ranks",ranks,"--predecessor",predecessor]
            seal="--freeze-only"
        else:
            binary=folder/"fwe26";workers=args.jobs
            if not binary.with_suffix(".build.json").exists():
                command("make","-j"+str(args.jobs),"-f","srcSEP/test/fwe26_cases.mk",
                        "MODE="+layout,"OUT="+str(folder),str(binary))
            predecessor=folder/"predecessor"/"result.json"
            if not predecessor.exists():
                directory=folder/f"prerequisite-{time.time_ns()}"
                py("run_fwe26_engine.py","predecessor",directory,"--binary",binary,"--layout",layout)
                # The source verifier expects all 11 tables next to result.json.
                if not predecessor.parent.exists():
                    predecessor.parent.symlink_to(directory,target_is_directory=True)
            program="run_fwe26_engine.py"
            fixed=["--binary",binary,"--layout",layout]
            seal="--seal-only"
        for splits in (1,2,8):
            d=folder/f"s{splits}"
            if not (d/"coverage.json").exists():
                py(program,"bounded",d,*fixed,"--workers",min(workers,splits),"--shards",splits)
        args_full=[program,"qualification",folder/"full",*fixed,"--workers",workers,"--shards",SHARDS,
                   "--reference",image/ASSETS.relative_to(ROOT)/"fwe26-reference.json","--sha256",REFERENCE_SHA,
                   "--qualification",image/ASSETS.relative_to(ROOT)/"fwe26-continuum-qualification"]
        if not layout.startswith("native"):
            args_full.extend(["--predecessor",predecessor])
        py(*args_full,seal)
        commands[layout]=args_full
    py("compare_fwe26_native.py","bounded",campaign,campaign,"--output",campaign/"bounded-all.json")
    derived=set()
    for layout in LAYOUTS:
        sample=read(campaign/layout/"full"/"attempt.json")
        derived.update(k for k in sample["input_sha256"] if (ROOT/k).is_file() and (image/k).is_file())
    expanded=paths|derived
    if expanded !=paths:
        spec=dict(inputs=inputs(ROOT,expanded),environment=cfg)
        save(extras_file,sorted(expanded-names()))
        save(index,spec)
    save(active,dict(identity=identity(spec),campaign=campaign.name))
    if args.seal_only:
        return "SKIP", "Four layouts sealed before nominal sampling at " + str(campaign)
    for layout,argv in commands.items():
        complete="publication.json" if layout.startswith("native") else "score.json"
        if not (campaign/layout/"full"/complete).exists():
            try:
                py(*argv)
            except ValueError:
                inspect_score(campaign/layout/"full"/"score.json")
                raise
    py("compare_fwe26_native.py","full",*[campaign/l/"full" for l in LAYOUTS],"--output",audit)
    if read(audit)["physics_status"]!="PASS":
        raise ValueError("four-layout physics verdict failed")
    return "PASS", str(audit)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--store",type=Path,required=True)
    p.add_argument("--report",type=Path,required=True)
    p.add_argument("--jobs",type=int,required=True,choices=range(2,17))
    p.add_argument("--seal-only",action="store_true",help="build and verify the four-layout preflight without sampling nominal seeds")
    args=p.parse_args()
    args.jobs=min(args.jobs,int(os.environ.get("AMPS_NIGHTLY_MAX_RANKS",args.jobs)))
    # The nightly scheduler computes this from both the routine's actual
    # remaining window AND the runner's own limit, including workspace setup.
    # The parent scheduler can also request early shutdown. Raising from the
    # handler lets run() reap its whole MPI subprocess group before exiting.
    def interrupted(signum, frame):
        raise WindowEnd()
    signal.signal(signal.SIGTERM,interrupted)
    signal.signal(signal.SIGINT,interrupted)
    start = time.time()
    outer_deadline = float(os.environ["AMPS_NIGHTLY_RUNNER_DEADLINE_UNIX"])
    deadline = outer_deadline-30
    try:
        args.report.parent.mkdir(parents=True,exist_ok=True)
        controls=args.report.parent/"fwe26-protocol-tests.log"
        for test in (HERE/"test_fwe26_ensemble_scoring.py",
                     ROOT/"utility/nightly/tests/test_fwe26_weekly.py"):
            run([sys.executable,"-B",test,"-v"],ROOT,controls,deadline)
        if args.jobs < 2:
            status,reason="SKIP","The scheduled allocation cannot launch the required two-rank MPI layout"
        else:
            status,reason=execute(args,deadline)
    except ScienceVerdict as error:
        status,reason=error.status,str(error)
    except WindowEnd:
        status,reason="SKIP","Weekly window exhausted; the next available window resumes from "+str(args.store)
    except (OSError,ValueError,KeyError,subprocess.SubprocessError) as error:
        status,reason="ERROR",str(error)
    args.report.parent.mkdir(parents=True,exist_ok=True)
    save(args.report,dict(remaining_window_seconds_at_entry=max(0,outer_deadline-start),
                          elapsed_seconds=time.time()-start, jobs=args.jobs, allocated_slots=args.jobs,
                          records=[dict(test_id="FWE26",step="qualification",kind="case",
                                        status=status,message=reason)]))
    print(status,reason,flush=True)
    return int(status in ("FAIL","ERROR"))


if __name__=="__main__":
    sys.exit(main())
