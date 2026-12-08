"""Score compiled faults in the linked B11 initializer and rate publisher."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import tempfile

from b11_benchmark_contract import Case, STORAGE, digest, fault_control_keys
from b11_conditional_replay import audit_clocks
from run_b11_legacy_benchmark import grid, read_contract, score_artifacts, shape


REASONS = {"double-host-weight":"independent equal-host-time particle weight mismatch",
           "omit-host-jacobian":"independent equal-host-time particle weight mismatch",
           "stale-live-waves":"native first-particle rate differs from committed waves"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("amps", "output-dir", *REASONS):
        parser.add_argument(f"--{option}",type=Path,required=True)
    parser.add_argument("--build-revision",required=True)
    args = parser.parse_args()
    output = args.output_dir.resolve()
    output.mkdir(parents=True)
    fixture, deck = read_contract()
    config = fixture["smoke"]
    env = dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
    executables = {name:getattr(args,name.replace("-","_")).resolve(strict=True)
                   for name in REASONS}
    executables["nominal"] = args.amps.resolve(strict=True)
    identities = {name:digest(path) for name,path in executables.items()}
    if len(set(identities.values())) != len(executables):
        raise ValueError("compiled B11 controls must use distinct executable hashes")

    def run(task):
        variant, model = task
        key = f"{variant}:{model}"
        folder = output/key
        folder.mkdir()
        request = folder/"request.txt"
        case = Case(model,"feedback-growth",1,1,1,1,1111201)
        request.write_text(f"srcsep-b11-depth-v1 {case.arm} 1 1 {config['host_step_s']} "
                           f"{config['host_steps']} 1 {case.seed} {config['density_per_m3']}\n")
        report = folder/"report"
        command = ["mpiexec","-n","1",str(executables[variant]),"--test","B11N01",
                   "--test-input",str(request),"--test-output",str(report),"--test-output-dir",
                   str(folder/"artifacts"),"--shock-model","analytical","--turbulence-model",
                   model,"--turbulence-source",STORAGE[model],"--coupling","off","--cascade","off",
                   "--reflection","off"]
        row = dict(check=key,status="ERROR",log=str(Path(key)/"native.log"),
                   request_sha256=digest(request),executable_sha256=identities[variant],command=command)
        try:
            with tempfile.TemporaryDirectory(dir=folder) as scratch,(folder/"native.log").open("x") as log:
                native = subprocess.run(command,cwd=scratch,env=env,stdout=log,stderr=subprocess.STDOUT,
                                        timeout=180,check=False)
            path = report/"results.json"
            linked, = json.loads(path.read_text())["results"]
            row["report_sha256"] = digest(path)
            expected_native = (native.returncode!=0 and linked["status"]=="FAIL" and
                               linked["message"]=="B9 native link rate disagrees with independent physical clocks"
                               if variant=="stale-live-waves" else native.returncode==0 and linked["status"]=="PASS")
            if not expected_native or linked["id"]!="B11N01":
                raise ValueError("native B11 control did not reach its expected linked result")
            metrics = {m["name"]:m["value"] for m in linked["metrics"]}
            try:
                artifacts = report/"B11N01/replicate-0"
                audit = score_artifacts(artifacts,case,metrics,config,fixture,deck)
                audit_clocks(artifacts,0,deck,grid,shape,model=="integrated",config["host_step_s"],audit)
            except (ArithmeticError, ValueError) as error:
                passed = str(error)==REASONS.get(variant)
                row.update(status="PASS" if passed else "FAIL",reason=str(error))
            else:
                row.update(status="PASS" if variant=="nominal" else "FAIL",
                           reason="independent native weights and committed-wave rates agree")
        except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as error:
            row["reason"] = str(error)
        return row

    with ThreadPoolExecutor(max_workers=4) as workers:
        rows = list(workers.map(run,(key.split(":",1) for key in fault_control_keys())))
    (output/"results.json").write_text(json.dumps(dict(results=rows,build_revision=args.build_revision,
                                                    executables=identities),indent=2)+"\n")
    for row in rows:
        print(row["status"],row["check"],row["reason"],flush=True)
    return int(any(row["status"]!="PASS" for row in rows))


if __name__=="__main__":
    raise SystemExit(main())
