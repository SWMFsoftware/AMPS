"""Run the approved 25 s resolved-storage diagnostic on disjoint fresh keys."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import tempfile
import time

from b11_benchmark_contract import Case, digest
from b11_clock_window import audit_window
from run_b11_legacy_benchmark import grid, native_particles, read_contract, records, score_artifacts, shape


FIRST_KEY = 271207300
MARKERS = 283680
HOST_LIMIT_S = 10800
CASES = ("growth","damping")
ARMS = ("live","frozen")
CONFIG = {"host_steps":96,"host_step_s":25,"density_per_m3":600}
REFUSAL = re.compile(r"B9 batch exceeds available wave energy cell=(\d+) bin=(\d+) "
                     r"old_J=(\S+) delta_J=(\S+) proposed_J=([-+.eE0-9]+)")


def save(path, data):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    temporary.replace(path)


def file_digest(path):
    hasher = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(2**20),b""):
            hasher.update(block)
    return hasher.hexdigest()


def completed_parent(parent, matrix, executable, archive_sha256, jobs):
    """Bind retained arms to the sealed campaign and retry only deadline interruptions."""
    manifest = parent/"manifest.json"
    result = parent/"results.json"
    planned = json.loads(manifest.read_text())
    outcome = json.loads(result.read_text())
    if (planned["cases"]!=[list(case) for case in matrix] or planned["config"]!=CONFIG or
            planned["executable_sha256"]!=executable or planned["archive_sha256"]!=archive_sha256 or
            planned["jobs"]!=jobs or planned["layout"]!="MPI-1/OMP-1" or
            outcome["manifest_sha256"]!=digest(manifest)):
        raise ValueError("parent campaign differs from the declared continuation")
    rows, seen = [], set()
    for row in outcome["results"]:
        key = row["sign"],row["seed"],row["arm"]
        if key in seen or key not in matrix:
            raise ValueError("duplicate or undeclared parent trial")
        seen.add(key)
        trial = parent/f"{key[0]}-{key[1]}-{key[2]}"
        receipt = Path(row.get("inherited_trial",trial/"trial.json"))
        trial = receipt.parent
        original = {name:value for name,value in row.items() if name!="inherited_trial"}
        if original!=json.loads(receipt.read_text()) or row["request_sha256"]!=digest(trial/"request.txt"):
            raise ValueError(f"parent trial receipt or request differs for {key}")
        if row["status"]=="ERROR" and row["reason"]=="approved per-sign native deadline":
            continue
        if row["status"] not in ("PASS","REFUSED"):
            raise ValueError(f"parent trial {key} needs diagnosis before continuation")
        if row["status"]=="PASS":
            report = trial/"report"
            tape = report/"B11N01/replicate-0/b11-clock-window-v1.bin"
            if (row["native_report_sha256"]!=digest(report/"results.json") or
                    row["clock_bytes"]!=tape.stat().st_size or row["clock_sha256"]!=file_digest(tape)):
                raise ValueError(f"parent native artifacts differ for {key}")
        else:
            refusal = REFUSAL.findall((trial/"native.log").read_text())
            if len(refusal)!=1 or list(refusal[0])!=row["first_refused_owner"] or float(refusal[0][-1])>=0:
                raise ValueError(f"parent refusal readback differs for {key}")
        rows.append(dict(row,inherited_trial=str(receipt)))
    skipped = [tuple(case) for case in outcome["unlaunched"]]
    if len(set(skipped))!=len(skipped) or seen.intersection(skipped) or seen.union(skipped)!=set(matrix):
        raise ValueError("parent results do not cover the frozen matrix")
    return rows, {"manifest_sha256":digest(manifest),"results_sha256":digest(result),"directory":str(parent)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amps",required=True,type=Path)
    parser.add_argument("--output-dir",required=True,type=Path)
    parser.add_argument("--archive-replay",required=True,type=Path)
    parser.add_argument("--jobs",type=int,choices=range(1,9),default=8)
    parser.add_argument("--pairs",type=int,choices=range(1,33),default=32)
    parser.add_argument("--continue-from",type=Path,
                        help="sealed earlier campaign with the same keys, build and layout")
    parser.add_argument("--wait-seconds",type=int,default=0,
                        help="time to wait for the parent to publish its final result")
    parser.add_argument("--growth-limit-s",type=int,default=HOST_LIMIT_S)
    parser.add_argument("--damping-limit-s",type=int,default=HOST_LIMIT_S)
    args = parser.parse_args()
    limits = dict(growth=args.growth_limit_s,damping=args.damping_limit_s)
    if min(limits.values())<=0 or args.wait_seconds<0:
        parser.error("sign budgets must be positive and waiting time nonnegative")
    output,exe = args.output_dir.resolve(),args.amps.resolve(strict=True)
    archive = json.loads(args.archive_replay.read_text())
    if len(archive["arms"])!=32:
        parser.error("audit all 32 archived arms before the fresh diagnostic")
    fixture,deck = read_contract()
    matrix = [(sign,key,arm) for sign in CASES for key in range(FIRST_KEY,FIRST_KEY+args.pairs) for arm in ARMS]
    executable = digest(exe)
    archive_sha256 = digest(args.archive_replay)
    rows, parent_evidence = [], None
    if args.continue_from:
        parent = args.continue_from.resolve(strict=True)
        until = time.monotonic()+args.wait_seconds
        print("Waiting for sealed parent campaign",parent,flush=True)
        while not (parent/"results.json").is_file() and time.monotonic()<until:
            time.sleep(min(10,max(0,until-time.monotonic())))
        rows,parent_evidence = completed_parent(parent,matrix,executable,archive_sha256,args.jobs)
        print(f"Retained {len(rows)} completed parent arms",flush=True)
    output.mkdir(parents=True,exist_ok=False)
    manifest = output/"manifest.json"
    save(manifest,dict(scope="resolved bias diagnosis, no powered verdict",cases=matrix,layout="MPI-1/OMP-1",
                       jobs=args.jobs,limit_seconds_per_sign=limits,config=CONFIG,parent=parent_evidence,
                       executable=str(exe),executable_sha256=executable,archive_sha256=archive_sha256,
                       sources={p.name:digest(p) for p in (Path(__file__),Path(__file__).with_name("b11_clock_window.py"),
                                Path(__file__).with_name("b11_conditional_replay.py"))}))

    def run(sign, key, arm, deadline):
        name = f"{sign}-{key}-{arm}"
        start = time.monotonic()
        destination = output/name
        destination.mkdir()
        row = dict(sign=sign,seed=key,arm=arm,status="ERROR")
        mode = f"feedback-{sign}"+("-frozen" if arm=="frozen" else "")
        request = destination/"request.txt"
        request.write_text(f"srcsep-b11-clock-window-v1 {mode} 1 1 25 96 240 {key} 600\n")
        report = destination/"report"
        command = ["mpiexec","-n","1","/usr/bin/time","-f","%M","-o",str(destination/"peak-rss-kib.txt"),
                   str(exe),"--test","B11N01","--test-input",str(request),"--test-output",str(report),
                   "--test-output-dir",str(destination/"artifacts"),"--shock-model","analytical",
                   "--turbulence-model","wave-number-resolved","--turbulence-source","self-consistent-spectral",
                   "--coupling","off","--cascade","off","--reflection","off"]
        env = dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",OMPI_MCA_hwloc_base_binding_policy="none")
        row.update(command=command,request_sha256=digest(request))
        try:
            with tempfile.TemporaryDirectory(dir=destination) as cwd,(destination/"native.log").open("x") as log:
                native = subprocess.Popen(command,stdout=log,stderr=subprocess.STDOUT,cwd=cwd,env=env,
                                          start_new_session=True)
                try:
                    code = native.wait(timeout=max(deadline-time.monotonic(),0))
                except subprocess.TimeoutExpired:
                    os.killpg(native.pid,signal.SIGTERM)
                    try:
                        native.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(native.pid,signal.SIGKILL)
                        native.wait()
                    raise TimeoutError("approved per-sign native deadline")
            row["native_s"] = time.monotonic()-start
            observed = report/"B11N01/replicate-0"
            if code:
                refusal = REFUSAL.findall((destination/"native.log").read_text())
                if arm=="live" and len(refusal)==1 and float(refusal[0][-1])<0:
                    row.update(status="REFUSED",first_refused_owner=refusal[0])
                else:
                    row["reason"] = f"unclassified native exit {code}"
                return row
            native_row, = json.loads((report/"results.json").read_text())["results"]
            if native_row["status"]!="PASS" or native_row["id"]!="B11N01":
                raise ArithmeticError("native diagnostic predicate failed")
            metrics = {m["name"]:m["value"] for m in native_row["metrics"]}
            if metrics["particles"]!=MARKERS:
                raise ValueError("resolved timing arm changed the frozen marker count")
            case = Case("wave-number-resolved",mode,1,1,1,240,key)
            endpoint = score_artifacts(observed,case,metrics,CONFIG,fixture,deck)
            orbit = native_particles(observed,1)
            tape = observed/"b11-clock-window-v1.bin"
            with tape.open("rb") as clock:
                replay = audit_window(clock,orbit[0],orbit[96],
                                      records(observed/"b9-native-rank-0.csv"),
                                      records(observed/"b9-native-bins-rank-0.csv"),
                                      deck,grid,shape,25,arm=="frozen")
            if abs(sum(x["work_j"] for x in replay)-endpoint["work_j"])>3e-14:
                raise ArithmeticError("full window work differs from velocity endpoint")
            peak = int((destination/"peak-rss-kib.txt").read_text())
            row.update(status="PASS",peak_rss_kib=peak,history=replay,clock_bytes=tape.stat().st_size,
                       clock_sha256=file_digest(tape),native_report_sha256=digest(report/"results.json"))
        except ArithmeticError as error:
            row.update(status="FAIL",reason=str(error))
        except (OSError,ValueError,KeyError) as error:
            row["reason"] = str(error)
        finally:
            row["elapsed_s"] = time.monotonic()-start
            save(destination/"trial.json",row)
        return row

    inherited = rows.copy()
    retained = {(r["sign"],r["seed"],r["arm"]):r for r in inherited}
    save(output/"progress.json",dict(results=rows))
    reason = "completed"
    for sign in CASES:
        cases = [item for item in matrix if item[0]==sign and item not in retained]
        if not cases:
            continue
        deadline = time.monotonic()+limits[sign]
        timing = retained.get((sign,FIRST_KEY,"live"))
        if timing is None:
            timing = run(*cases.pop(0),deadline)
            rows.append(timing)
            save(output/"progress.json",dict(results=rows))
        if timing["status"]=="PASS":
            available = int(next(line.split()[1] for line in Path("/proc/meminfo").read_text().splitlines()
                                 if line.startswith("MemAvailable:")))
            # Cover the observed full scan and every planned output even
            # if parallel file generation is delayed. Reserve the stated
            # per-sign allocation before starting the remaining queue.
            timing_trial = (Path(timing["inherited_trial"]).parent if "inherited_trial" in timing
                            else output/f"{timing['sign']}-{timing['seed']}-{timing['arm']}")
            required_disk = 2*sum(p.stat().st_size for p in timing_trial.rglob("*")
                                  if p.is_file())*(len(matrix)-len(rows))
            sufficient = (timing["peak_rss_kib"]*args.jobs<available
                          and required_disk<shutil.disk_usage(output).free
                          and timing["elapsed_s"]*((len(cases)+args.jobs-1)//args.jobs) < deadline-time.monotonic())
            if not sufficient:
                reason = "timing or capacity preflight exceeds approved allocation"
                break
        elif timing["status"]!="REFUSED":
            reason = f"timing arm {timing['status']}"
            break
        # Every submitted job checks the same monotonic deadline. Refusals
        # keep their original keys and do not get replacement runs.
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            pending = {pool.submit(run,*item,deadline):item for item in cases}
            for future in as_completed(pending):
                result = future.result()
                rows.append(result)
                save(output/"progress.json",dict(results=rows))
                if result["status"] in ("FAIL","ERROR"):
                    reason = f"{sign} diagnostic incomplete"
                    for task in pending:
                        task.cancel()
                    break
        if reason!="completed":
            # Already launched processes preserve their own immutable trial
            # records. Reconcile those arms after the worker pool joins.
            rows = inherited+[json.loads(path.read_text()) for path in sorted(output.glob("*/trial.json"))]
            break
    save(output/"results.json",dict(scope="development only",reason=reason,manifest_sha256=digest(manifest),
                                   results=rows,unlaunched=[k for k in matrix if k not in
                                       {(r["sign"],r["seed"],r["arm"]) for r in rows}]))
    print(reason,output,flush=True)
    return int(reason!="completed")


if __name__=="__main__":
    raise SystemExit(main())
