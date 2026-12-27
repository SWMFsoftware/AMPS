#!/usr/bin/env python3
"""Hand freed physical CPU groups to the sealed GOCE development campaign."""

import argparse
from pathlib import Path
import subprocess
import sys
import time

import goce_publication_round4a_campaign as campaign
from goce_publication_round2a import atomic_json, claim, stamp, utc


def released(path):
    """A held native lock, including one inherited by MPI, reserves its CPU group."""
    if not path.is_file():
        return False
    with claim(path) as owner:
        return owner is not None


def handoff(root, halfstep, replay):
    _, digest, _ = campaign.verified_plan(root)
    campaign.require_preflight(root, digest)
    half_plan = campaign.read_json(halfstep / "plan.json")
    half_jobs = tuple(half_plan["jobs"])
    if half_jobs != tuple(f"amps-{i:02d}" for i in range(1, 9)):
        raise ValueError("Unexpected half-step prerequisite roster")
    state_path = root / "handoff-status.json"
    with claim(root / "handoff.lock") as lock:
        if lock is None:
            raise ValueError("The campaign already has a CPU handoff supervisor")
        launched = {} if not state_path.is_file() else campaign.read_json(state_path)["launched"]
        while len(launched) != 3:
            done = {
                "halfstep": all((halfstep / name / "run.status").is_file() for name in half_jobs)
                            and released(halfstep / "supervisor.lock"),
                "replay": (replay / "worker-exit.json").is_file() and released(replay / "replay.lock"),
                "transition": ((root / "jobs" / "dria" / "two-orbits-001" / "result.json").is_file()
                               and released(root / "lane-transition.lock")),
            }
            deps = {"1": {"halfstep"}, "2": {"halfstep", "replay"}, "3": {"replay", "transition"}}
            for lane, prerequisites in deps.items():
                if lane in launched or not all(done[p] for p in prerequisites):
                    continue
                # The archived native locks are free and all overlapping
                # standalone solver attempts have a terminal receipt.
                # Per-lane and per-case locks govern the new workers.
                campaign.start(root, lane, False)
                launched[lane] = dict(started_utc=utc(), logical_cpus=list(campaign.LANES[lane]))
                atomic_json(state_path, dict(plan_sha256=digest, released=done, launched=launched))
            atomic_json(state_path, dict(plan_sha256=digest, released=done, launched=launched))
            if len(launched) != 3:
                time.sleep(20)
    print("All three nonoverlapping physical MPI lanes dispatched", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("start", "work"))
    parser.add_argument("campaign", type=Path)
    parser.add_argument("halfstep", type=Path)
    parser.add_argument("replay", type=Path)
    args = parser.parse_args()
    root, halfstep, replay = (p.resolve() for p in (args.campaign, args.halfstep, args.replay))
    if args.mode == "work":
        handoff(root, halfstep, replay)
    else:
        run = [sys.executable, "-B", str(Path(__file__).resolve()), "work",
               str(root), str(halfstep), str(replay)]
        prefix = root / ("handoff-" + stamp())
        with prefix.with_suffix(".log").open("x") as log:
            process = subprocess.Popen(run, cwd=campaign.REPO, start_new_session=True,
                                       stdin=subprocess.DEVNULL, stdout=log, stderr=log)
        atomic_json(prefix.with_suffix(".json"), dict(pid=process.pid, command=run, started_utc=utc()))
        print(f"Started detached campaign CPU handoff worker {process.pid}", flush=True)


if __name__ == "__main__":
    main()
