"""Independent Decimal audit of the frozen 16R reference, before engine scoring.

Read raw CSV tokens as decimals. Compute moments about an arbitrary origin and
translate them algebraically to the sample mean; the scoring implementation
instead uses binary64 arrays and direct centred reductions. This program never
reads an engine trajectory.
"""
import argparse
import csv
from decimal import Decimal as D, getcontext
from hashlib import sha256
import json
from pathlib import Path

getcontext().prec=48
ROOT=Path(__file__).resolve().parents[2]
TABLE="7abbef9bb65d8a4150c551c31f80ff8fbde026a69110be20c101bbfb3741a513"
def hash_file(p):
    return sha256(p.read_bytes()).hexdigest()
def read(p):
    return json.loads(p.read_text(),parse_float=D)
def insist(ok,msg):
    if not ok:raise ValueError(msg)
def review(root,qual):
    table=root/"reference.json"
    insist(hash_file(table)==TABLE,"different reference")
    ref=read(table);spec=read(root/"attempt.json")
    insist(hash_file(root/"attempt.json")==ref["reference_attempt_sha256"] and
           hash_file(qual/"attempt.json")==ref["qualification_attempt_sha256"] and
           hash_file(qual/"result.json")==ref["qualification_sha256"],"foreign provenance")
    result=read(qual/"result.json")
    insist(result["status"]=="PASS" and len(result["checks"])==30 and
           all(r["passes"] for r in result["checks"]),"continuum predecessor")
    limit_path=ROOT/"srcSEP/validation/physics/a5_reference/FWE24.limits"
    limits={a[1]:D(a[2]) for s in limit_path.read_text().splitlines()
            if (a:=s.split())[0]=="value"}
    insist(hash_file(limit_path)==ref["si_sha256"],"wrong reference deck")
    w=limits["si.wplus"]
    diffs={};mde_differences={};solver_budget_fractions={}
    parents=read(qual/"attempt.json")["input_sha256"]
    mesh={}
    for side in (161,321):
        path,= [Path(k) for k in parents if k.endswith("/f2-"+str(side)+"-comparison.csv")]
        insist(parents[str(path)]==hash_file(path),"stale independent chart")
        with path.open() as data:
            mesh[side]={r["quantity"]:r for r in csv.DictReader(data) if r["time"]=="2T"}
    published={a[1]:D(a[3]) for s in limit_path.read_text().splitlines()
               if (a:=s.split())[0]=="value"}
    def verify(name,x,y,bound=D('2e-13')):
        fraction=abs(x-y)/abs(x)
        insist(fraction<bound,f"{name} discrepancy {fraction}")
        return float(fraction)
    for q,unit,start in [("plus","plus_ratio",1),("minus","minus_ratio",1),("dvar","delta_var_j2",0)]:
        # The FWE24 table already contains independent mesh histories.
        # Extrapolate O(delta²) from 161 to 321 chart nodes; MDE is 20%
        # of each coordinate's *own* resulting two-T displacement.
        ext=(4*limits["f2.321.2T."+unit]-limits["f2.161.2T."+unit])/3
        label={"plus":"W+/W+0","minus":"W-/W-0","dvar":"DeltaVar(E)"}[q]
        expected=(4*D(mesh[321][label]["python"])-D(mesh[161][label]["python"]))/3
        mde_differences[q]=verify(q,abs(expected-start)/5,ref["mde_means"][q])
        # These independently advanced temporal histories are different ODE
        # integrations. Propagate each frozen FWE24 absolute per-operand
        # allowance through the same linear extrapolant to compare them.
        bound=(4*published["f2.321.2T."+unit]+published["f2.161.2T."+unit])/3
        solver_budget_fractions[q]=float(abs(ext-expected)/bound)
        insist(abs(ext-expected)<=bound,"compiled/independent chart discrepancy "+q)
    for n,engine_r in [(64,14043),(256,3928)]:
        data=ref["ensembles"][str(n)]; total=16*engine_r
        keys=["plus_T","minus_T","dvar_T","plus_2T","minus_2T","dvar_2T"]
        moments={k:[D(0)]*4 for k in keys}
        means={t:D(0) for t in ("T","2T")}
        counts={k:0 for k in ("events","plus_events","fallback","depletions","redraws")}
        cursor=0
        jobs=sorted([j for j in spec['jobs'] if j['n']==n],key=lambda j:j['begin'])
        insist(len(jobs)==16,"wrong number of shards")
        for job in jobs:
            b=job['begin']; path=root/f"h256-N{n}-{b}.csv"; receipt=path.with_suffix(".json")
            insist(b==cursor and job["h"]==256 and job["seed"]==0x4657452600000000+n,"foreign shard")
            meta=read(receipt)
            insist(hash_file(receipt)==ref["shards_sha256"][receipt.name] and
                   meta["csv_sha256"]==hash_file(path) and meta["job"]==job and
                   meta["manifest_sha256"]==ref["reference_attempt_sha256"],"unbound shard")
            with path.open() as stream:
                for row in csv.DictReader(stream):
                    insist(int(row["id"])==cursor,"missing/duplicated replica")
                    cursor+=1
                    for k in keys:
                        x=D(row[k])-(0 if k.startswith('dvar') else 1)
                        acc=moments[k]
                        acc[0]+=x; acc[1]+=x*x
                        if k.startswith('plus'):
                            acc[2]+=x*x*x; acc[3]+=(x*x)*(x*x)
                    for t in means:means[t]+=D(row["delta_mean_"+t+"_J"])
                    for k in counts:counts[k]+=int(row[k])
            insist(cursor==b+job["count"],"wrong shard length")
        insist(cursor==total==data["replicas"] and counts==data["counters"]
               and counts["depletions"]==0,"wrong size, counters or depletion")
        for k,acc in moments.items():
            m,Q,S,C=(a/total for a in acc)
            variance=Q-m*m
            mean=m+(0 if k.startswith("dvar") else 1)
            tab=data["stats"][k]
            diffs[f"{n}.{k}.mean"]=verify(k,mean,tab["value"])
            diffs[f"{n}.{k}.se"]=verify(k,(variance/(total-1)).sqrt(),tab["se"])
            if k.startswith("plus"):
                # Central fourth moment via translation about x=W/W₀−1.
                mu4=C-4*m*S+6*m*m*Q-3*(m**4)
                scale=n*w*w
                v=scale*variance*total/(total-1)
                sv=scale*((mu4-D(total-3)/(total-1)*variance**2)/total).sqrt()
                target=data["stats"]["N_var_"+k]
                diffs[f"{n}.{k}.variance"]=verify(k,v,target["value"])
                diffs[f"{n}.{k}.variance_se"]=verify(k,sv,target["se"])
        for t,value in means.items():
            diffs[f"{n}.{t}.delta_mean_J"]=verify(t,value/total,data["delta_mean_j"][t])
    return dict(status="PASS",reviewer="independent engine-implementation agent",
                scope="decimal reference-only moment, MDE, SHA and coverage audit; no engine sample",
                reference_sha256=TABLE,script_sha256=hash_file(Path(__file__)),
                qualification_sha256=ref["qualification_sha256"],
                per_size_replicas={"64":224688,"256":62848},
                tolerance_relative="2e-13 arithmetic; separate compiled R check uses propagated FWE24 limits",
                independent_chart_budget_fraction=solver_budget_fractions,
                mde_relative=mde_differences,relative_difference=diffs)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("source","qualification","output"):p.add_argument(key,type=Path)
    a=p.parse_args()
    r=review(a.source,a.qualification)
    with a.output.open("x") as out:json.dump(r,out,indent=2,sort_keys=True);out.write("\n")
    print("PASS independent FWE26 Decimal audit of all 32 reference shards")
