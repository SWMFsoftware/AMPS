"""Reconcile and re-read the four-marker B9 scientific qualification receipts.

The two probability laws have separate identifiers. The ideal arm is a
35-occupancy master equation with independent exponential optical depths.
The native arm is a uniform finite population of exactly 64 declared keys
per direction. Its mean and refusal fraction are computed by enumeration.
"""
import argparse
from collections import defaultdict
import itertools
import json
import math
import os
import subprocess
import sys
import shutil
from pathlib import Path
import time

import numpy as np

from b11_benchmark_contract import digest
from b9_reduced_paths import EPS, chain, fixture, link_radius, plasma, rates_and_work
from b9_reduced_reference import certify, seed_vector
from b9_reduced_score import ROOT, read, validated_rows, verify_entry
from run_b11_legacy_benchmark import rank_dir, records
from run_b9_reduced import cases, check, name
from run_b9_feedback_qualification import publish

SCOPE = "stationary-four-marker/finite-native-64-per-direction-and-independent-exponential-law"
IDEAL = "independent-exponential-clocks/35-occupancies/100s-staged"
FINITE = "uniform-on-frozen-64-keys-per-direction"
MODELS = ("integrated", "resolved")
STAGES = {"b6-native-witness", "b6-native-guards", "b7-native-transport",
          "b8-native-rates", "b9-native-exchange", "b10-native-restart"}


def outward(lo, hi):
    return [float(np.nextafter(lo,-np.inf)), float(np.nextafter(hi,np.inf))]


def compare_means(native, replay, radii, margin):
    """Bound the signed arithmetic difference for the complete finite law.

    Summing the per-key differences preserves the native/replay pairing.
    The radii are operand-based and deterministic, so their average is an
    upper bound even if all rounding errors have the same sign.
    """
    check(len(native)==len(replay)==len(radii)==64, "incomplete finite population")
    check(all(math.isfinite(x) for x in (*native,*replay,*radii,margin)) and
          min(radii)>=0 and margin>0, "invalid mean operand")
    difference = math.fsum(x-y for x,y in zip(native,replay))/64
    radius = math.fsum(radii)/64 + 8*EPS*max(map(abs,(*native,*replay)))
    interval = outward(difference-radius,difference+radius)
    fraction = max(map(abs,interval))/margin
    check(radius<=margin/4 and fraction<1, "finite mean exceeds error allocation")
    return dict(native_mean_j=math.fsum(native)/64, replay_mean_j=math.fsum(replay)/64,
                native_minus_replay_interval_j=interval, margin_j=margin,
                enclosure_radius_j=radius, maximum_absolute_error_fraction_of_margin=fraction)


def decoded(folder, rank, pred):
    root = rank_dir(folder/"report/B11N01/replicate-0",rank)
    _, c, mass = plasma()
    kinetic = defaultdict(list)
    for r in records(root/f"b11-particles-{rank}.csv"):
        cut = int(r["cut"])
        if cut not in (0,12,24):
            continue
        speed2 = float(r["v_line_m_per_s"])**2+float(r["v_normal_m_per_s"])**2
        # gamma - 1 = (v/c)^2 / [sqrt(1-v²/c²)(1+sqrt(1-v²/c²))].
        # Decode the measured plasma-frame velocities without subtracting
        # two near-equal rest energies. The independent replay uses the
        # wave-frame momentum times signed pitch displacement instead.
        inverse_gamma = math.sqrt(1-speed2/c**2)
        kinetic[cut].append(float(r["weight"])*mass*speed2/(inverse_gamma*(1+inverse_gamma)))
    check(all(len(kinetic[cut])==4 for cut in (0,12,24)),"missing kinetic operand")
    initial = math.fsum(kinetic[0])
    result = {}
    for cut in (12,24):
        final = math.fsum(kinetic[cut])
        ref = pred["cuts"][cut]
        # The native audit allows 256 binary64 epsilons on the two kinetic
        # operands and the 1 J seed. Each of the three signed net crossing
        # potentials has its frozen per-link radius. A sum of absolute
        # radii bounds replay work even when opposite crossings cancel.
        radius = 256*EPS*(initial+final+1)+link_radius(math.fsum(map(abs,ref["net"])))
        result[100*cut] = (final-initial,ref["work"],float(radius))
    return result


def first_batch(folder, rank):
    root=rank_dir(folder/"report/B11N01/replicate-0",rank)
    events = records(root/f"b11-events-{rank}.csv")
    clocks = records(root/f"b11-clocks-{rank}.csv")
    ledger = records(root/f"b9-native-rank-{rank}.csv")[0]
    # Native mark receipt numbers its completed intervals from one and
    # the interval ledger numbers its starting cuts from zero.
    return ([r for r in events if int(r["interval"])==1],
            [r for r in clocks if int(r["cut"])==1],
            ledger["particle_change_total_j"],ledger["first_particle_rate_per_s"])


def capacity(model, sign):
    """Bound worst full-window withdrawal over ALL reachable occupancies.

    A birth/death path can only cross a particular link once more in one
    direction than the other per marker. The net signed payment is thus
    an endpoint potential in each bin and independent of past visit count.
    """
    initial = np.array([0,0,0,4] if sign=="growth" else [4,0,0,0])
    _, bins, _, _, _, _, speed = chain()
    seed = np.array([1.]) if model=="integrated" else seed_vector()
    affected = [0] if model=="integrated" else list(bins)
    minima = seed.copy()
    for state in itertools.product(range(5), repeat=4):
        if sum(state)!=4:
            continue
        _, _, _, net = rates_and_work(model,initial,np.array(state),True)
        energy = seed.copy()
        if model=="integrated":
            energy[0]-=math.fsum(net)/2
        else:
            energy[affected]-=net/2
        check(np.all(energy>=0) and np.all(energy[seed==0]==0), "unphysical reachable wave owner")
        minima = np.minimum(minima,energy)
    va,c,_=plasma()
    speed_bound = (speed+va)/(1+speed*va/c**2)
    reserve = min(minima[j]-link_radius(seed[j]) for j in affected)
    clearance = 1e10 - 2400*speed_bound
    check(reserve>0 and clearance>0, "reachable state can exhaust an owner or leave the cell")
    return dict(occupancies=35,minimum_reachable_owner_after_rounding_j=float(reserve),
                minimum_by_bin_j=list(minima),maximum_host_speed_m_per_s=speed_bound,
                minimum_cell_clearance_m=clearance,ideal_absorbing_refusal_mass=0)


def verify_layout(d):
    rows=validated_rows(d/"layout","layout")
    checks={}
    for case in cases("layout"):
        single=(*case[:-1],1)
        one=d/"census"/name("census",single)/"report/B11N01/replicate-0"
        two=d/"layout"/name("layout",case)/"report/B11N01/replicate-0"
        owner=rank_dir(two,1)
        # Each file below has rank-neutral content and only its filename
        # changes with ownership. The non-owner has an empty particle
        # table and a complete synchronized wave snapshot.
        joined={}
        for stem in ("b11-clocks","b11-particles","b11-events","b9-native-bins-rank","b9-native-rank"):
            a=digest(one/f"{stem}-0.csv")
            b=digest(owner/f"{stem}-1.csv")
            check(a==b, f"{name('layout',case)}: {stem} differs between one and two ranks")
            joined[stem]=a
        check(not records(two/"b11-particles-0.csv") and
              digest(two/"b9-native-bins-rank-0.csv")==joined["b9-native-bins-rank"],
              "unexpected non-owner particles or replica waves")
        checks[name("layout",case)]=joined
    return checks


def source_verification(d):
    """Run the registered regression targets with single-threaded numerical libraries."""
    commands = {
        "b6-b8":["make","-C","srcSEP","test-b6-legacy-reference","test-b7-legacy-transport","test-b8-legacy-rates"],
        "b9":["make","-C","srcSEP","test-b9-legacy-exchange"],
        "orchestrator":[sys.executable,"-B","tools/test_sep_test_orchestrator.py"],
    }
    record = d/"source-verification.json"
    origin = (d/"base-revision").stat().st_mtime
    report = read(record) if record.exists() else {}
    for stage, command in commands.items():
        if stage in report and report[stage]["status"]=="PASS" and digest(d/report[stage]["log"])==report[stage]["sha256"]:
            continue
        path = d/f"qualification-source-{stage}-{time.time_ns()}.log"
        start = time.monotonic()
        seconds = int(origin+12*3600-time.time()-300)
        check(seconds>0,"campaign expired before source regressions")
        with path.open("x") as log:
            proc=subprocess.run(["timeout","--kill-after=10s",f"{seconds}s",*command],cwd=ROOT,
                                env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",B11_PYTHON=sys.executable),
                                stdout=log,stderr=subprocess.STDOUT)
        report[stage]=dict(command=command,exit_code=proc.returncode,elapsed_s=time.monotonic()-start,
                           status="PASS" if not proc.returncode else "ERROR",log=path.name,sha256=digest(path))
        publish(record,report)
    check(all(r["status"]=="PASS" for r in report.values()),"failed source regression")


def regression_evidence(d):
    phases=read(d/"regression-phases.json")
    required={"layout","predecessors","cv-fixtures","controls","reduced-faults"}
    latest={row["name"]:row for row in phases["phases"]}
    check(set(latest)==required and all(row["status"]=="PASS" and row["elapsed_s"]>0
          and digest(d/row["log"])==row["log_sha256"] for row in latest.values()),
          "missing or incomplete regression phases")
    steps=read(d/"predecessors/run_all_test.json")["steps"]
    check(len(steps)==len(STAGES) and {s["name"] for s in steps}==STAGES
          and all(s["status"]=="PASS" for s in steps),"predecessor or B10 regression incomplete")
    cv=read(d/"cv-fixtures/srcsep-tests.json")["results"]
    check(len(cv)==7 and {r["id"] for r in cv}=={f"CV{i:02d}" for i in range(6,13)}
          and all(r["status"]=="PASS" for r in cv),"CV06–CV12 incomplete")
    controls=read(d/"controls/summary.json")
    check(controls["nominal_executable_sha256"]==phases["executable_sha256"] and
          all(r["status"]=="PASS" for r in controls["results"]) and len(controls["results"])>=100,
          "native variant control matrix incomplete")
    faults=read(d/"reduced-faults/results.json")["results"]
    check(len(faults)==3 and {r["check"] for r in faults}==
          {"per-link rate","per-link payment bin","published-link-versus-actual-mark-rate"}
          and all(r["status"]=="PASS" for r in faults),"named reduced fault escaped")
    return dict(native_stages={s["name"]:s["seconds"] for s in steps}, CV={r["id"]:r["status"] for r in cv},
                native_controls=len(controls["results"]), reduced_faults=faults,
                elapsed_s={k:r["elapsed_s"] for k,r in latest.items()})


def scope_identifiers(receipt, model):
    check(receipt["scope"]==SCOPE and receipt["storage"]==model and
          receipt["ideal_law"]==IDEAL and receipt["finite_law"]==FINITE and
          receipt["fixture_sha256"]==fixture_digest() and receipt["status"]=="PASS",
          "incorrect law, scope or storage in B9 receipt")
    expected={f"{model}/b{direction}/{sign}" for direction in (1,-1) for sign in ("growth","damping")}
    check(set(receipt["preparations"])==expected, "missing or duplicated direction or preparation")
    for label, prep in receipt["preparations"].items():
        direction = label.split("/")[1][1:]
        first = fixture()["census_first_key_by_direction"][direction]
        required_keys = list(range(first,first+64))
        check(set(prep["cuts"])=={"1200","2400"} and set(prep["keys_by_arm"])=={"live","frozen"},
              "incomplete cut or arm set")
        for arm in ("live","frozen"):
            check(prep["keys_by_arm"][arm]==required_keys and
                  prep["refused_by_arm"][arm]==0, "missing key or refused full window")


def fixture_digest():
    from b9_reduced_paths import FIXTURE_SHA
    return FIXTURE_SHA


def verify_ideal_routes(archive, independently_rebuilt):
    for arm,data in independently_rebuilt["arms"].items():
        for source in ("exported","independent"):
            check(archive["arms"][arm][source]==data[source],f"{arm}: wrong {source} generator")
    check(archive==independently_rebuilt, "changed ideal contrast, seed or refinement")


def reconcile(d):
    clock = time.monotonic()
    freeze,witness=verify_entry(d,d/"build-tree/amps")
    check(freeze["scope"]==SCOPE,"wrong campaign scope")
    regression=regression_evidence(d)
    source_verification(d)
    source=read(d/"source-verification.json")
    check(set(source)=={"b6-b8","b9","orchestrator"} and all(
        r["status"]=="PASS" and r["exit_code"]==0 and digest(d/r["log"])==r["sha256"]
        for r in source.values()),"source tests or registration missing")
    layout=verify_layout(d)
    summaries={}
    for role,directory in (("wall","walls-mpi"),("pilot","pilot"),("census","census"),("layout","layout")):
        path=d/directory
        readback=read(path/"results.json")
        check(readback["executable_sha256"]==freeze["executable_sha256"],"mixed native executable")
        if role in ("census","layout"):
            check(readback["status"]=="PASS" and readback["freeze_sha256"]==digest(d/"freeze.json"),
                  "dispatch incomplete or wrong freeze")
        counts=validated_rows(path,role)
        summaries[role] = dict(cases=len(counts), elapsed_s=readback["elapsed_s"],
                               longest_arm_s=max(r["process_wall_s"] for r in counts))
    ideal=read(d/"ideal-certificate.json")
    verify_ideal_routes(ideal,json.loads(json.dumps(certify(d/"pilot"))))
    manifests=["build-inputs.json","freeze.json","ideal-certificate.json","witnesses.json","case-inventory.json",
               "historical-key-inventory.json","build.log","source-verification.json","regression-phases.json",
               "predecessors/run_all_test.json","controls/summary.json","cv-fixtures/srcsep-tests.json",
               "reduced-faults/results.json","census/resource-gate.json","layout/resource-gate.json"]
    manifests.extend(v["log"] for v in source.values())
    manifests.extend(v["log"] for v in read(d/"regression-phases.json")["phases"])
    for role,path in (("wall","walls-mpi"),("pilot","pilot"),("census","census"),("layout","layout")):
        manifests.append(path+"/results.json")
        for case in cases(role):
            relative=Path(path)/name(role,case)
            row=read(d/relative/"result.json")
            manifests.extend(str(relative/f) for f in [*row["hashes"],"native.log","result.json"])
    for p in sorted((d/"predicted").glob("*.json")):
        manifests.append(str(p.relative_to(d)))
    for path in ("predecessors","cv-fixtures","controls","reduced-faults"):
        manifests.extend(str(p.relative_to(d)) for p in (d/path).rglob("*.json"))
    grouped=defaultdict(dict)
    first={}
    for case in cases("census"):
        model,branch,sign,live,key,_=case
        label=name("census",case)
        folder=d/"census"/label
        predfile=folder/"prediction.json"
        check(witness["prediction_sha256"][label+".json"]==digest(predfile),"prediction changed after freeze")
        pred=read(predfile)
        arm="live" if live else "frozen"
        prefix=f"{model}/b{branch}/{sign}"
        cutwork=decoded(folder,0,pred)
        grouped[prefix,arm][key]=cutwork
        batch=first_batch(folder,0)
        join=(prefix,key)
        if join in first:
            check(first.pop(join)==batch, f"first native batch differs between arms for {join}")
        else:
            first[join]=batch
    check(not first,"unpaired first batch")
    frozen_hash=digest(d/"freeze.json")
    archive_dir=d/"receipts"
    archive_dir.mkdir(exist_ok=True)
    reports={}
    for model in MODELS:
        verdict={}
        for branch,sign in itertools.product((1,-1),("growth","damping")):
            prefix=f"{model}/b{branch}/{sign}"
            keys=sorted(grouped[prefix,"live"])
            firstkey=fixture()["census_first_key_by_direction"][str(branch)]
            check(keys==list(range(firstkey,firstkey+64)) and keys==sorted(grouped[prefix,"frozen"]),
                  "incorrect direction-specific key set")
            wc=witness["witnesses"][prefix]
            check(set(wc)=={"fired","cutoff","starting_wall","changed_hazard","feedback"} and
                  all(row[0] in keys for row in wc.values()),"native witness has no certified key")
            cuts={}
            for cut in (1200,2400):
                contrast=ideal["contrasts"][f"{prefix}/{cut}"]
                margin=freeze["margins_j"][f"{prefix}/{cut}"]
                check(contrast["margin_j"]==margin,"changed frozen margin")
                byarm={}
                for arm in ("live","frozen"):
                    values=[grouped[prefix,arm][k][cut] for k in keys]
                    score=compare_means(*zip(*values),margin)
                    exact=ideal["arms"][prefix+"/"+arm]["independent"][str(cut)]
                    offset=score["replay_mean_j"]-exact[0]
                    diff=score["native_minus_replay_interval_j"]
                    interval=outward(diff[0]+offset-exact[1],diff[1]+offset+exact[1])
                    score.update(finite_replay_minus_ideal_j=offset, native_minus_ideal_interval_j=interval,
                                 native_minus_ideal_within_margin=max(map(abs,interval))<margin)
                    byarm[arm]=score
                cuts[str(cut)]=dict(arms=byarm, ideal_contrast_j=contrast,
                                   native_contrast_j=byarm["live"]["native_mean_j"]-byarm["frozen"]["native_mean_j"],
                                   replay_contrast_j=byarm["live"]["replay_mean_j"]-byarm["frozen"]["replay_mean_j"])
            verdict[prefix]=dict(cuts=cuts, keys_by_arm={a:keys for a in ("live","frozen")},
                                 independent_capacity=capacity(model,sign),refused_by_arm={"live":0,"frozen":0},
                                 finite_refusal_probability=0, finite_selection_bias_j=0,
                                 native_verified_witnesses=wc)
        report=dict(storage=model,status="PASS",scope=SCOPE,ideal_law=IDEAL,finite_law=FINITE,
                    owner_disposition="awaiting final owner review",fixture_sha256=fixture_digest(),
                    freeze_sha256=frozen_hash,executable_sha256=freeze["executable_sha256"],
                    base_revision=freeze["base_revision"],preparations=verdict,suites=summaries,
                    regression=regression,layout={k:v for k,v in layout.items() if f"-{model}-" in k})
        scope_identifiers(report,model)
        path=archive_dir/(model+".json")
        publish(path,report)
        reports[model]=dict(path=str(path.relative_to(d)),sha256=digest(path))
    # Preserve the actual audit code next to the data. A later checkout can
    # verify the archive even if the tool or the repository HEAD changes.
    tools_dir=archive_dir/"tooling"
    tools_dir.mkdir(exist_ok=True)
    for path in (ROOT/"srcSEP/test/b9_reduced_score.py",ROOT/"srcSEP/test/b9_reduced_faults.py",
                 ROOT/"srcSEP/test/b9_reduced_regressions.py",Path(__file__).resolve(),
                 ROOT/"tools/sep_test_orchestrator.py",ROOT/"tools/test_sep_test_orchestrator.py",
                 ROOT/"srcSEP/test/test_b9_feedback_qualification.py"):
        copy=tools_dir/path.name
        shutil.copyfile(path,copy)
        manifests.append(str(copy.relative_to(d)))
    for filename,expected in freeze["source_sha256"].items():
        source=ROOT/filename
        check(digest(source)==expected, "frozen input changed during reconciliation")
        copy=tools_dir/filename
        copy.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(source,copy)
        manifests.append(str(copy.relative_to(d)))
    artifact=d/"receipts/artifacts.json"
    publish(artifact,{n:digest(d/n) for n in sorted(set(manifests))})
    total=time.time()-(d/"base-revision").stat().st_mtime
    check(total<=12*3600,"campaign exceeded 12 hours before evidence finalization")
    index=dict(schema="srcsep-b9-reduced-archive-v1",scope=SCOPE,freeze_sha256=frozen_hash,
               representations=reports,artifacts_sha256=digest(artifact),elapsed_s=total,
               reconciliation_wall_s=time.monotonic()-clock)
    publish(archive_dir/"index.json",index)
    return archive_dir/"index.json"


def verify_archive(pointer):
    if not pointer.exists():
        return [dict(check=f"B9:reduced-{m}",status="SKIP",reason="archive pointer unavailable") for m in MODELS]
    locator=read(pointer)
    indexfile=(pointer.parent/locator["path"]).resolve(strict=True)
    check(digest(indexfile)==locator["sha256"],"reduced archive index digest changed")
    index=read(indexfile)
    check(index["schema"]=="srcsep-b9-reduced-archive-v1" and index["scope"]==SCOPE and
          set(index["representations"])==set(MODELS),"incorrect reduced archive scope or storage")
    root=indexfile.parent.parent
    check(digest(root/"freeze.json")==index["freeze_sha256"],"archive freeze mismatch")
    artifact=indexfile.parent/"artifacts.json"
    check(digest(artifact)==index["artifacts_sha256"],"changed artifact list")
    for path,expected in read(artifact).items():
        child=Path(path)
        check(not child.is_absolute() and ".." not in child.parts and digest(root/child)==expected,
              f"changed campaign artifact {path}")
    rows=[]
    for model, entry in index["representations"].items():
        path=root/entry["path"]
        check(digest(path)==entry["sha256"],"changed storage receipt")
        report=read(path)
        scope_identifiers(report,model)
        check(report["freeze_sha256"]==index["freeze_sha256"],"storage receipt freeze mismatch")
        rows.append(dict(check=f"B9:reduced-{model}",status="PASS",reason=report["owner_disposition"],
                         receipt_sha256=digest(path),scope=SCOPE))
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--campaign",type=Path)
    mode.add_argument("--archive-pointer",type=Path)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--after-regressions",action="store_true",help="wait for the queued native regression receipts")
    args=parser.parse_args()
    if args.campaign:
        d=args.campaign.resolve(strict=True)
        if args.after_regressions:
            while True:
                phase=d/"regression-phases.json"
                if phase.exists() and {r["name"] for r in read(phase)["phases"]} >= {
                        "layout","predecessors","cv-fixtures","controls","reduced-faults"}:
                    break
                if time.time()>(d/"base-revision").stat().st_mtime+12*3600 or (
                        (d/"census/results.json").exists() and
                        read(d/"census/results.json")["status"] not in ("RUNNING","PASS")):
                    raise RuntimeError("campaign stopped before regression completion")
                time.sleep(30)
        index=reconcile(d)
        print(index,digest(index))
        return 0
    if args.output is None:
        parser.error("--archive-pointer requires --output")
    start=time.monotonic()
    try:
        rows=verify_archive(args.archive_pointer.resolve())
    except (OSError,ValueError,ArithmeticError,KeyError,TypeError) as exc:
        rows=[dict(check=f"B9:reduced-{m}",status="ERROR",reason=str(exc)) for m in MODELS]
    publish(args.output,dict(results=rows,elapsed_s=time.monotonic()-start,scope=SCOPE))
    return int(any(r["status"]=="ERROR" for r in rows))


if __name__=="__main__":
    raise SystemExit(main())
