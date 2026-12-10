"""B9 matched-host qualification evidence, with bounded native and pilot modes."""

import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import asdict
import fcntl
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time

from b11_benchmark_contract import Case, STORAGE, digest, native_hashes
from b11_conditional_replay import audit_clocks
from run_b11_legacy_benchmark import grid, rank_dir, read_contract, records, score_artifacts, shape


SIGNS = ("growth", "damping")
BRANCHES = (1, -1)
REFUSAL = re.compile(r"B9 batch exceeds available wave energy cell=(\d+) bin=(\d+) "
                     r"old_J=(\S+) delta_J=(\S+) proposed_J=([-+.eE0-9]+)")


def publish(path, value):
    """Atomic report publication. Each completed or refused arm is durable."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as stream:
        json.dump(value, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
        temporary = Path(stream.name)
    temporary.replace(path)


def smoke_cases():
    cases = [Case(model, f"feedback-{sign}{'-frozen' if frozen else ''}",
                  branch, 1, ranks, 1, seed)
             for model in STORAGE for sign, seed in zip(SIGNS, (881271, 881272))
             for branch in BRANCHES for frozen in (False, True) for ranks in (1, 2)]
    return [(case, mode) for case in cases
            for mode in (("plain", "depth", "compact") if case.ranks == 1 else ("plain", "depth"))]


def evidence_key(case, mode):
    return case.key + ":" + mode


def smoke_keys():
    return {evidence_key(case, mode) for case, mode in smoke_cases()} | {"B9:observer-layout-identity"}


def source_identity():
    root = Path(__file__).resolve().parents[1]
    sources = ("test/run_b9_feedback_qualification.py", "test/b11_conditional_replay.py",
               "test/b9_count_replay.py", "test/b9_keyed_replay.py", "test/b11_frozen_shadow.py",
               "test/b9_scored_feedback.py", "test/b9_feedback_evidence.py",
               "validation/physics/b9_batch_reference.py", "validation/physics/b9_refusal_bounds.py",
               "validation/physics/b11_legacy_benchmark_fixture.json")
    return {**native_hashes(), **{name: digest(root / name) for name in sources}}


def arm_timeout(timeout_s, deadline, now):
    """An absent timeout leaves an individual launch or the campaign unrestricted."""
    limits = [limit for limit in (timeout_s, None if deadline is None else deadline-now)
              if limit is not None]
    if not limits:
        return None
    seconds = min(limits)
    if seconds <= 0:
        raise TimeoutError("campaign deadline before launch")
    return seconds


def audit_launch(args, executable, output, contract, deck, deadline, case, mode, cfg):
    """Run the existing B11N01 entry point, decoding native work in SI."""
    key = evidence_key(case, mode)
    folder = output / key
    folder.mkdir()
    report = folder / "report"
    request = folder / "request.txt"
    schema = {"plain":"srcsep-b11-native-v1", "depth":"srcsep-b11-depth-v1",
              "compact":"srcsep-b9-qualification-v1"}[mode]
    request.write_text(f"{schema} {case.arm} {case.branch} {case.orientation} "
                       f"{cfg['host_step_s']} {cfg['host_steps']} {case.representatives} "
                       f"{case.seed} {cfg['density_per_m3']}\n")
    command = [args.mpiexec, "-n", str(case.ranks), str(executable), "--test", "B11N01",
               "--test-input", str(request), "--test-output", str(report),
               "--test-output-dir", str(folder / "artifacts"), "--shock-model", "analytical",
               "--turbulence-model", case.model, "--turbulence-source", STORAGE[case.model],
               "--coupling", "off", "--cascade", "off", "--reflection", "off"]
    row = dict(check=key, status="ERROR", case=asdict(case), observer=mode,
               request_sha256=digest(request), command=command)
    start = time.monotonic()
    try:
        seconds = arm_timeout(args.timeout_s, deadline, start)
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        env.setdefault("OMPI_MCA_hwloc_base_binding_policy", "none")
        with (folder/"native.log").open("x") as log, tempfile.TemporaryDirectory(dir=folder) as scratch:
            process = subprocess.run(command, cwd=scratch, env=env, stdout=log, stderr=subprocess.STDOUT,
                                     timeout=seconds, check=False)
        path = report / "results.json"
        refusal = {match for match in REFUSAL.findall((folder/"native.log").read_text())}
        if process.returncode and not path.exists() and len(refusal) == 1:
            cell, bin_index, old, change, proposed = next(iter(refusal))
            if float(proposed) >= 0:
                raise ValueError("wave budget refusal lacks a negative proposed balance")
            row.update(status="FAIL", outcome="budget-refusal",
                       first_owner=dict(cell=int(cell), bin=int(bin_index), before_j=float(old),
                                        debit_j=-float(change), proposed_j=float(proposed)))
            if mode == "compact":
                owner = case.ranks-1
                art = rank_dir(report/"B11N01"/"replicate-0", owner)
                prefix = art/f"b9-work-prefix-{owner}.csv"
                count = len(records(prefix)) if prefix.exists() else 0
                row["last_committed_cut"] = count
        else:
            native, = json.loads(path.read_text())["results"]
            if native["id"] != "B11N01" or process.returncode or native["status"] != "PASS":
                raise ValueError(f"linked B11N01 did not pass: {native['message']}")
            metrics = {item["name"]: item["value"] for item in native["metrics"]}
            artifacts = report/"B11N01"/"replicate-0"
            audit = score_artifacts(artifacts, case, metrics, cfg, contract, deck)
            owner = case.ranks - 1
            owner_dir = rank_dir(artifacts, owner)
            if mode == "depth":
                row["clock"] = audit_clocks(owner_dir, owner, deck, grid, shape,
                                            case.model == "integrated", cfg["host_step_s"], audit,
                                            frozen=case.arm.endswith("-frozen"))
                if not row["clock"]["carried_markers"]:
                    raise ArithmeticError("native witness omitted carried clocks")
            for rank in range(owner):
                # The other rank has replicated wave state and zero
                # local markers in this particular stationary fixture.
                if mode == "depth" and len((rank_dir(artifacts, rank)/f"b11-clocks-{rank}.csv").read_text().splitlines()) != 1:
                    raise ArithmeticError("nonowner emitted a local particle clock")
            names = [f"b11-particles-{owner}.csv", f"b9-native-rank-{owner}.csv",
                     f"b9-native-bins-rank-{owner}.csv"]
            if mode == "depth":
                names.append(f"b11-clocks-{owner}.csv")
            if mode == "compact":
                # Import after defining the native launcher: the reducer
                # shares the same B11 artifact parser as the smoke suite.
                from b9_count_replay import count_replay
                row["scores"], row["mesh"] = count_replay(
                    artifacts, case, cfg["host_steps"], cfg["host_step_s"], deck, audit)
                if "mesh" in cfg and cfg["mesh"] != row["mesh"]:
                    raise ArithmeticError("native occupied mesh differs from the signed independent reference")
                for prefix, original in (("work", "rank"), ("wave", "bins-rank")):
                    if records(owner_dir/f"b9-{prefix}-prefix-{owner}.csv") != records(
                            owner_dir/f"b9-native-{original}-{owner}.csv"):
                        raise ArithmeticError("persisted transaction prefix differs from the completed ledger")
            row.update(status="PASS", outcome="completed", work=audit,
                       owner_images={name.rsplit("-", 1)[0]: digest(owner_dir/name) for name in names})
    except ArithmeticError as error:
        row.update(status="FAIL", reason=str(error))
    except (TimeoutError, subprocess.TimeoutExpired) as error:
        row.update(reason=str(error), outcome="deadline")
    except (OSError, ValueError, TypeError, KeyError) as error:
        row.update(reason=str(error))
    row["process_wall_s"] = time.monotonic() - start
    row["evidence"] = {str(path.relative_to(folder)): digest(path)
                       for path in folder.rglob("*") if path.is_file()}
    publish(folder/"trial.json", row)
    return row


def verify_identity(rows):
    """Compare all common observable bytes across rank layouts and hooks."""
    identical = 0
    families = {}
    for row in rows:
        if row["status"] != "PASS":
            return dict(check="B9:observer-layout-identity", status="FAIL", comparisons=0)
        case = row["case"]
        families.setdefault((case["model"], case["branch"], case["arm"]), []).append(row)
    for group in families.values():
        plain = None
        depth = None
        for row in group:
            current = dict(row["owner_images"])
            clock = current.pop("b11-clocks", None)
            if (plain is not None and plain != current or
                    clock is not None and depth is not None and depth != clock):
                return dict(check="B9:observer-layout-identity", status="FAIL", comparisons=identical)
            plain = current
            if clock is not None:
                depth = clock
            identical += 1
    return dict(check="B9:observer-layout-identity", status="PASS", comparisons=identical)


def read_trial(folder):
    trial = json.loads((folder/"trial.json").read_text())
    if any(digest(folder/name) != expected for name, expected in trial["evidence"].items()):
        raise ValueError(f"retained native evidence changed: {folder.name}")
    return trial


def native_campaign(args):
    output = args.output_dir.resolve()
    executable = args.amps.resolve(strict=True)
    contract, deck = read_contract()
    spec_extra = {}
    if args.suite == "smoke":
        cfg = dict(contract["smoke"])
        tasks = [(case, mode, cfg) for case, mode in smoke_cases()]
    elif args.suite == "scored":
        from b9_scored_feedback import prepare
        spec = prepare(args.manifest, executable, args.build_revision)
        spec_extra = {"freeze_sha256":spec["freeze_sha256"]}
        cfg = spec["config"]
        args.jobs = cfg["jobs"]
        tasks = [(Case(prep["model"], f"feedback-{prep['sign']}{suffix}", prep["branch"],
                       prep["orientation"], prep["ranks"], prep["representatives"], key), "compact",
                  dict(host_step_s=prep["step_s"], host_steps=prep["steps"],
                       density_per_m3=prep["density_per_m3"], mesh=prep["mesh"]))
                 for prep in cfg["preparations"].values()
                 for key in prep["keys"] for suffix in ("", "-frozen")]
    else:
        cfg = dict(host_step_s=args.host_step_s, host_steps=args.host_steps or 2400//args.host_step_s,
                   density_per_m3=args.density)
        tasks = [(Case(args.model, f"feedback-{sign}{'-frozen' if frozen else ''}",
                       branch, 1, 1, args.representatives, key), "compact", cfg)
                 for branch in args.branches for key in range(args.first_key, args.first_key+args.keys)
                 for sign in SIGNS for frozen in (False, True)]
    keys = {evidence_key(case, mode) for case, mode, _ in tasks}
    if len(keys) != len(tasks) or args.jobs * max(case.ranks for case, _, _ in tasks) > 8:
        raise ValueError("duplicate cases or more than eight allocated MPI slots")
    # Smoke automation can request a resource limit. Powered qualification
    # and sizing have no implicit campaign or per-arm deadline.
    deadline = None if args.budget_s is None else time.monotonic()+args.budget_s
    spec = dict(schema="srcsep-b9-feedback-native-v1", suite=args.suite, config=cfg,
                sources=source_identity(), executable_sha256=digest(executable),
                build_revision=args.build_revision, keys=sorted(keys), **spec_extra)
    output.mkdir(parents=True, exist_ok=True)
    with (output/".campaign.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return run_campaign(args, executable, output, contract, deck, deadline, spec, tasks)


def run_campaign(args, executable, output, contract, deck, deadline, spec, tasks):
    manifest = output/"manifest.json"
    if manifest.exists():
        if json.loads(manifest.read_text()) != spec:
            raise ValueError("existing campaign has a different executable, sources or case matrix")
    else:
        publish(manifest, spec)
    bound = digest(manifest)
    retained = []
    pending = []
    for case, mode, cfg in tasks:
        key = evidence_key(case, mode)
        folder = output/key
        if (folder/"trial.json").exists():
            row = read_trial(folder)
            if row["check"] != key or row["case"] != asdict(case) or row["observer"] != mode:
                raise ValueError(f"wrong retained trial identity: {key}")
            if row.get("outcome") != "deadline":
                retained.append(row)
                continue
        if folder.exists():
            # Preserve an interrupted or timed-out attempt before retrying
            # the exact same case on the same input hashes and executable.
            folder.rename(folder.with_name(folder.name+f".interrupted-{time.time_ns()}"))
        pending.append((case, mode, cfg))
    rows = retained[:]
    # Keep the in-flight queue and progress writes bounded even when
    # confidence requires thousands of arms. Each completed arm has its
    # own atomic receipt. A killed launcher can reconstruct the progress.
    remaining = iter(pending)
    counts = {status: sum(row["status"] == status for row in retained)
              for status in ("PASS", "FAIL", "SKIP", "ERROR")}

    def progress():
        publish(output/"progress.json", dict(manifest_sha256=bound, total_arms=len(tasks),
                                             completed_arms=len(rows), statuses=counts))

    progress()
    # Each worker also decodes and verifies large per-marker CSVs in Python.
    # Separate processes keep those CPU-bound audits on the allocated slots.
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        def submit(task):
            return pool.submit(audit_launch, args, executable, output, contract, deck, deadline, *task)

        jobs = {submit(task) for task in (next(remaining, None) for _ in range(args.jobs)) if task}
        while jobs:
            completed, jobs = wait(jobs, return_when=FIRST_COMPLETED)
            for job in completed:
                row = job.result()
                rows.append(row)
                counts[row["status"]] += 1
                task = next(remaining, None)
                if task is not None:
                    jobs.add(submit(task))
            progress()
    if args.suite == "smoke":
        rows.append(verify_identity(rows))
    if digest(executable) != spec["executable_sha256"] or source_identity() != spec["sources"]:
        raise ValueError("native evidence inputs changed during execution")
    rows.sort(key=lambda row: row["check"])
    publish(output/"results.json", dict(manifest_sha256=bound, results=rows))
    for row in rows:
        print(row["status"], row["check"], row.get("reason", ""), flush=True)
    return int(any(row["status"] != "PASS" for row in rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("smoke", "pilot", "scored"), required=True)
    parser.add_argument("--amps", type=Path, required=True)
    parser.add_argument("--build-revision", required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--timeout-s", type=int, help="optional per-arm timeout, normally only for smoke")
    parser.add_argument("--budget-s", type=int, help="optional invocation limit, normally only for smoke")
    parser.add_argument("--keys", type=int, default=4)
    parser.add_argument("--first-key", type=int, default=881300)
    parser.add_argument("--model", choices=tuple(STORAGE), default="integrated")
    parser.add_argument("--branches", type=int, choices=BRANCHES, nargs="+", default=list(BRANCHES))
    parser.add_argument("--density", type=int, choices=(250, 600), default=250)
    parser.add_argument("--host-step-s", type=int, choices=(25, 50, 100), default=100)
    parser.add_argument("--host-steps", type=int, choices=(2,), help="short 480-marker admission pilot")
    parser.add_argument("--representatives", type=int, choices=(3, 12, 15, 30, 60, 80, 120, 240, 480),
                        default=60)
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    required = (args.jobs, args.keys, args.first_key)
    optional = (args.timeout_s, args.budget_s)
    if min(required) <= 0 or any(value is not None and value <= 0 for value in optional):
        parser.error("campaign bounds and starting key must be positive")
    if args.suite == "scored" and args.manifest is None:
        parser.error("scored work requires an owner-frozen manifest")
    if args.representatives == 480 and (args.suite, args.model, args.density, args.host_step_s) != (
            "pilot", "wave-number-resolved", 600, 25):
        parser.error("480 representatives require the resolved 600 m^-3, 25 s development pilot")
    if args.host_steps is not None and args.representatives != 480:
        parser.error("--host-steps is scoped to the 480-marker admission pilot")
    return native_campaign(args)


if __name__ == "__main__":
    raise SystemExit(main())
