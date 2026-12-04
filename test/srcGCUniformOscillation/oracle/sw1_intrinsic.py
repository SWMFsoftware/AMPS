"""Check and reduce the SW-1 cellwise intrinsic-temperature and GC guard witnesses."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from application_screen import moments, read_packet, sha, write_json

FORCES = ("initial_electric", "fluctuating_parallel_electric", "bstar_electric",
          "mirror", "direction_rate")


def close(a, b, scale, name):
    # Independent long-double reductions are serialized to decimal, then
    # regrouped here in binary64. Bound this diagnostic comparison using
    # the physical moment scale, including near-zero mean and Jacobian.
    if not abs(a-b) <= 256*np.finfo(float).eps*scale:
        raise ValueError(f"{name}: {a} disagrees with {b} (scale {scale})")


def cell_variances(rows, cells, markers, reference, raw, mass, thermal):
    """Use one disjoint physical-cell row per time level from every owner."""
    cell_id, count, weight, mean, m2 = rows.T
    if (len(rows)!=cells or not np.array_equal(np.sort(cell_id), np.arange(cells))
            or not np.all(np.isfinite(rows)) or np.any(count<0) or np.any(count!=np.floor(count))
            or count.sum()!=markers or np.any(weight<0) or np.any(m2<0)
            or np.any((weight==0)!=(count==0)) or np.any((count==0)&((m2!=0)|(mean!=0)))):
        raise ValueError("invalid cell coverage, particle counts, weights or variance")
    w, s1, s2 = raw                  # sum w, sum w(v-vref), sum w(v-vref)^2
    total = weight.sum()
    if not 0 < total or not 0 < w:
        raise ValueError("zero total electron weight")
    close(total, w, w, "electron weight")
    u = mean @ weight / total
    close(u, reference+s1/w, thermal+abs(u), "electron mean")
    # Total variance = mean within-cell variance + variance of cell means.
    # Weigh by the physical marker population rather than by the number of
    # occupied cells. Multiplication by mass gives temperature in energy units.
    within = m2.sum()/total
    between = weight @ ((mean-u)**2)/total
    variance = s2/w - (s1/w)**2
    close(within+between, variance, thermal**2+abs(s2/w), "intrinsic variance")
    return dict(mean_v_parallel=u, intrinsic=mass*variance, within=mass*within, between=mass*between)


def temperature_work(values, previous, current, reference, weight, mass, thermal):
    """Convert push impulses and work in the launch frame to changes in m Var(v)."""
    impulse, peculiar_work = np.asarray(values).reshape(2,len(FORCES))
    mean_midpoint = (previous["mean_v_parallel"]+current["mean_v_parallel"])/2
    # The mean changes during the step. Subtract its work separately for
    # each force so their sum measures the change in variance exactly.
    change = 2*(peculiar_work-(mean_midpoint-reference)*impulse)/weight
    du = current["mean_v_parallel"]-previous["mean_v_parallel"]
    close(impulse.sum()/(mass*weight),du,thermal+abs(mean_midpoint),"parallel impulse")
    close(change.sum(),current["intrinsic"]-previous["intrinsic"],
          mass*thermal**2+abs(current["intrinsic"])+np.abs(change).sum(),"parallel temperature work")
    return dict(zip(FORCES,change))


def score(directory):
    receipt = json.loads((directory/"run_manifest.json").read_text())
    path = directory/"predictions.json"
    packet, config = read_packet(path, receipt["case"])
    if (sha(path)!=receipt["prediction_sha256"] or sha(directory/"application-screen.params")!=config["params_sha256"]
            or receipt.get("diagnostics",{}).get("AMPS_SCREEN_INTRINSIC_MOMENTS")!="1"):
        raise ValueError("missing diagnostic configuration or mismatched input")
    lines=(directory/"stdout.log").read_text().splitlines()
    setup, = [list(map(float,s.split()[1:])) for s in lines if s.startswith("APP_SETUP ")]
    cells=math.prod(map(int,setup[:3]))
    markers=int(receipt["diagnostics"].get("AMPS_SCREEN_MARKERS_PER_SPECIES",16))*cells
    if int(setup[3])!=config["steps"] or int(setup[4])!=receipt["ranks"]:
        raise ValueError("wrong horizon or layout")
    charge, mass, thermal = setup[10], setup[12], setup[15]
    angle=math.radians(config["angle_deg"])
    axis=np.array([math.cos(angle),0.,math.sin(angle)])
    intrinsic, projected, guards, work, failures, complete = {}, {}, {}, {}, [], []
    lines.extend((directory/"stderr.log").read_text().splitlines())
    for s in lines:
        word=s.split()
        if not word:
            continue
        if word[0]=="APP_COMPLETE":
            complete.append(int(word[1]))
        elif word[0]=="SW1_INTRINSIC":
            n=int(word[1])
            if len(word)!=6 or n in intrinsic:
                raise ValueError("invalid global GC moment record")
            intrinsic[n]=tuple(map(float,word[2:]))
        elif word[0]=="SW1_PARALLEL_WORK":
            n=int(word[1])
            values=list(map(float,word[2:]))
            if len(values)!=2*len(FORCES) or not np.all(np.isfinite(values)) or n in work:
                raise ValueError("invalid GC parallel force record")
            work[n]=values
        elif word[0]=="APP_MOMENTS" and word[2]=="0":
            n=int(word[1])
            if n in projected:
                raise ValueError("duplicate electron moment")
            projected[n]=np.array(word[3:],float)
        elif word[0] in ("SW1_GUARD_MIN","SW1_GUARD_FAILURE"):
            failed=word[0]=="SW1_GUARD_FAILURE"
            n,site=int(word[1]),word[2]
            offset=4 if failed else 5
            ratio,vpar,b,tau,*x=map(float,word[offset:])
            if (site not in ("deposit","predictor") or b<=0 or len(x)!=3 or
                    not np.all(np.isfinite([ratio,vpar,b,tau,*x])) or failed!=(ratio<=0)):
                raise ValueError("invalid GC guard record")
            correction=mass*vpar*tau/(charge*b)
            close(ratio,1+correction,1+abs(correction),"GC Jacobian")
            event=dict(step=n,site=site,ratio=ratio,v_parallel=vpar,abs_B=b,torsion=tau,x=x)
            if failed:
                event["rank"]=int(word[3])
                failures.append(event)
            else:
                key=(n,site,int(word[3]))
                if key in guards or int(word[4])!=markers:
                    raise ValueError("duplicate guard generation or incomplete GC population")
                guards[key]=event
    if not projected or sorted(projected)!=list(range(max(projected)+1)) or intrinsic.keys()!=projected.keys():
        raise ValueError("missing completed electron states")
    last=max(projected)
    if sorted(work)!=list(range(1,last+1)):
        raise ValueError("missing or unexpected completed push work")
    if receipt["returncode"]==0:
        if complete!=[config["steps"]] or last!=config["steps"] or failures:
            raise ValueError("missing horizon or failed guard on successful run")
    elif complete or not failures or any(f["step"]!=last+1 for f in failures):
        raise ValueError("incomplete run without matching typed GC failure evidence")
    for step in range(1,last+1):
        if {site for n,site,_ in guards if n==step}!={"predictor","deposit"}:
            raise ValueError(f"missing GC guard samples for step {step}")
    data=np.concatenate([np.loadtxt(directory/f"application-intrinsic-{r}.dat",ndmin=2)
                         for r in range(receipt["ranks"])])
    if not np.array_equal(np.unique(data[:,0]),np.arange(last+1)):
        raise ValueError("missing or unexpected cell time level")
    history=[]
    for n in range(last+1):
        ref,*raw=intrinsic[n]
        close(projected[n][1],raw[0],raw[0],"independent represented weight")
        row=cell_variances(data[data[:,0]==n,1:],cells,markers,ref,raw,mass,thermal)
        if n:
            row["temperature_change_by_force"]=temperature_work(work[n],history[-1],row,ref,raw[0],mass,thermal)
        row["projected"]=moments(projected[n],axis,mass,True)[1][0]
        history.append(row)
    if not config["seed_amplitude_over_b0"]:
        initial=mass*thermal**2
        close(history[0]["within"],initial,initial,"quiet cell thermal loading")
        close(history[0]["between"],0,initial,"initial cell drift spread")
    return dict(diagnostic_status="PASS",runtime_status="ERROR" if failures else "PASS",
                last_completed_step=last,case=receipt["case"],filter=receipt.get("filter","off"),
                temperatures=history,guard_minima=list(guards.values()),guard_failures=failures)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",type=Path)
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args()
    try:
        result=score(args.case)
    except (ValueError, OSError, IndexError, KeyError) as exc:
        result=dict(diagnostic_status="ERROR",reason=str(exc))
    write_json(args.out,result)
    raise SystemExit(int(result["diagnostic_status"]!="PASS"))
