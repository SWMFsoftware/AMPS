"""Resume a registered FWE30 campaign inside the remaining weekly allocation.

The campaign directory holds the reviewed build receipts, source snapshot,
reference and immutable manifests. A window ending during a shard leaves
completed receipts available for the next run.
"""
import argparse
import os
from pathlib import Path
import signal
import sys

from run_fwe26_weekly import WindowEnd, run
from run_fwe30_campaign import LAYOUTS, read, require
from run_fwe30_reference_ensemble import PER_SHARD, digest, save


def compare(store):
    """Check the revalidated full score and ordered physical bytes for all builds."""
    anchor = None
    status = "PASS"
    hashes = {}
    for layout in LAYOUTS:
        directory = store/f"nominal-{layout}"
        outcome = read(directory/"result.json")
        require(outcome["layout"]==layout and outcome["case"]=="FWE30" and
                outcome["replicas"]==PER_SHARD and
                outcome["manifest_sha256"]==digest(directory/"attempt.json"),
                f"wrong FWE30 score for {layout}")
        if outcome["status"] in ("FAIL", "ERROR"):
            return outcome["status"], str(directory/"result.json")
        if outcome["status"]=="SKIP":
            return "SKIP", "Independent FWE30 reference still collecting"
        require(outcome["status"]=="PASS" and set(outcome["checks"])=={"plus_T","minus_T"},
                f"incomplete FWE30 score in {layout}")
        science = {key:outcome[key] for key in
                   ("data_sha256","checks","reference_manifest_sha256","reference_shards","mean_kinetic_J")}
        require(anchor is None or anchor==science, f"FWE30 physical histories differ in {layout}")
        anchor=science
        hashes[layout]=digest(directory/"result.json")
    report=store/"four-layout.json"
    result=dict(case="FWE30",status=status,layout_score_sha256=hashes,**anchor)
    if report.exists():
        require(read(report)==result,"retained four-layout score changed")
    else:
        save(report,result)
    return status,str(report)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store",required=True,type=Path)
    parser.add_argument("--report",required=True,type=Path)
    parser.add_argument("--jobs",required=True,type=int)
    args=parser.parse_args()
    os.environ.setdefault("ASAN_OPTIONS", "detect_leaks=0")
    jobs=min(args.jobs,int(os.environ.get("AMPS_NIGHTLY_MAX_RANKS",args.jobs)))
    deadline=float(os.environ["AMPS_NIGHTLY_RUNNER_DEADLINE_UNIX"])-30
    store=args.store.resolve()
    setup=store/"campaign.json"

    def interrupt(signum, frame):
        raise WindowEnd()

    signal.signal(signal.SIGTERM,interrupt)
    signal.signal(signal.SIGINT,interrupt)
    args.report.parent.mkdir(parents=True,exist_ok=True)
    try:
        if jobs < 2 or not setup.exists():
            status, message="SKIP", "FWE30 needs a prepared campaign and at least two MPI process slots"
        else:
            launch=read(setup)
            image=Path(launch["runner"]).resolve()
            require(digest(image)==launch["runner_sha256"],"prepared FWE30 runner changed")
            for layout in LAYOUTS:
                lane=launch["layouts"][layout]
                ranks=2 if layout=="native-2" else 1
                command=[sys.executable,"-B",image,store/f"nominal-{layout}",
                         "--layout",layout,"--binary",lane["binary"],"--build-record",lane["build_record"],
                         "--workers",min(16,jobs//ranks),"--pilot",launch["pilot"],
                         "--reference",launch["reference"]]
                for parent in launch["predecessors"]:
                    command.extend(("--predecessor",parent))
                try:
                    run(command,image.parents[2],args.report.parent/"fwe30-qualification.log",deadline)
                except ValueError:
                    result=store/f"nominal-{layout}"/"result.json"
                    if result.exists() and read(result)["status"] in ("FAIL","ERROR"):
                        status,message=read(result)["status"],str(result)
                        break
                    raise
            else:
                status,message=compare(store)
    except WindowEnd:
        status,message="SKIP",f"Weekly window ended. Resume retained FWE30 shards at {store}"
    except (OSError,ValueError,KeyError) as error:
        status,message="ERROR",str(error)
    save(args.report,dict(records=[dict(test_id="FWE30",step="qualification",kind="case",
                                        status=status,message=message)]))
    print(status,message,flush=True)
    return int(status in ("FAIL","ERROR"))


if __name__=="__main__":
    raise SystemExit(main())
