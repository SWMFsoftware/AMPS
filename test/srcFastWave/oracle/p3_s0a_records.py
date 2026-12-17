#!/usr/bin/env python3
"""Independently reduce and audit AMPS S0a diagnostic records.

Launch and inlet checks compare the raw draws of OFF and L/C for the same
seed. The inlet computes the canonical donor separately, and counts the
matched linked birth and rim events. Export regional and cohort statistics
from the long-double diagnostic sums in Gaussian NORM. Independent charged
field, source and work certificates are still needed by the S0a scorer.
"""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import re

import numpy as np

from p3_s0a_score import CHECKS, METRICS, digest


N0 = 35.3987853357466
SPEED_KM_S = 3000.
TEMPERATURE_FACTOR = 1.67262192369e-27 * (1000*SPEED_KM_S)**2 / (3 * 1.380649e-23)
MASSES = (1/16,1.)
METRIC_UNITS = {"speed":"km/s","temperature":"K","density":"cm^-3"}


def demand(condition, reason):
    if not condition:
        raise ValueError(reason)


def tuple_records(case):
    launch,inlet = {},{}
    for path in sorted(case.glob("s0a-tuples-r*.tsv")):
        for row in path.read_text().splitlines():
            kind,*data = row.split()
            if kind=="LAUNCH":
                species,octant = map(int,data[:2])
                q,*xyz,width = map(float,data[2:7])
                point = tuple(map(float,data[7:10]))
                raw = tuple(map(float,data[10:13]))
                after = tuple(map(float,data[13:16]))
                key = (*xyz,width,species,octant)
                demand(key not in launch,f"duplicate launch key {key}")
                launch[key] = (q,point,raw,after)
            elif kind=="INLET":
                key = tuple(map(int,data[:4]))
                weight,age = map(float,data[4:6])
                face = tuple(map(float,data[6:9]))
                raw = tuple(map(float,data[9:12]))
                after = tuple(map(float,data[12:15]))
                endpoint = tuple(map(float,data[15:18]))
                owner = int(data[18])
                demand(key not in inlet,f"duplicate raw inlet key {key}")
                inlet[key] = (weight,age,face,raw,after,endpoint,owner)
            else:
                raise ValueError(f"unknown S0a tuple category {kind}")
    demand(bool(launch),"no linked launch tuple evidence")
    return launch,inlet


def validate_routing(case,inlet):
    """Actual source receipts identify final owning rank and unique event ID."""
    source_records=Counter()
    for path in case.glob("b1-sources-*.tsv"):
        rank=int(path.stem.rsplit("-",1)[1])
        for row in path.read_text().splitlines():
            parts=row.split()
            if parts and parts[0] in ("INLET","RIM"):
                tag,step,_,charge,*remaining=parts
                face,endpoint,velocity,age=(tuple(map(float,remaining[:3])),
                    tuple(map(float,remaining[3:6])),tuple(map(float,remaining[6:9])),float(remaining[9]))
                # The source chart is centred in the linked ledger. Apply
                # the same algebra to the uncentred diagnostic witnesses.
                owner=rank if tag=="INLET" else -1
                source_records[(int(step),float(charge),face,endpoint,velocity,age,owner)]+=1
    replay=Counter()
    for (step,s,_,_), (w,age,face,_,velocity,endpoint,owner) in inlet.items():
        shift=lambda x:tuple(value-2. for value in x)
        replay[(step,-w if s==0 else w,shift(face),shift(endpoint),velocity,age,owner)]+=1
    demand(source_records==replay,"inlet draw disposition differs from linked event/owner ledger")


def audit_null(off_path,null_path,mode):
    off_launch,off_inlet=tuple_records(off_path)
    launch,inlet=tuple_records(null_path)
    demand(off_launch.keys()==launch.keys() and off_inlet.keys()==inlet.keys(),"changed raw tuple keys")
    groups=Counter()
    altered=0
    for key,record in launch.items():
        q,x,v,assigned=record
        octant=key[-1]
        demand(record[:3]==off_launch[key][:3] and off_launch[key][3]==v,"changed raw launch tuple")
        donor=7-octant if octant in (0,7) else octant
        other=launch[(*key[:-1],donor)]
        demand(other[0]==q and other[2]==assigned,"invalid launch donor or represented weight")
        groups[key[:-1]]+=1
        altered+=v!=assigned
    demand(all(value==8 for value in groups.values()) and altered>0,"inactive or incomplete launch null")

    donated={}
    pairs=Counter()
    groups={}
    for key in sorted(inlet):
        groups.setdefault(key[:2],[]).append(key)
    for window,draws in groups.items():
        if mode=="C":
            for i in range(len(draws)):
                donor=i^1
                donated[draws[i]]=draws[donor] if donor<len(draws) else draws[i]
                pairs[window[0]]+=donor<len(draws)
        else:
            donated.update((key,key) for key in draws)
    changed=Counter()
    for key,draw in inlet.items():
        weight,age,face,v,assigned,endpoint,owner=draw
        demand(draw[:4]==off_inlet[key][:4] and off_inlet[key][4]==v,"altered preflight inlet draw")
        donor=inlet[donated[key]]
        demand(donor[0]==weight and donor[3]==assigned,"wrong canonical donor or unequal draw weight")
        expected=tuple(x+age*u for x,u in zip(face,assigned))
        demand(expected==endpoint,"inlet endpoint assigned before permutation")
        rim=any(x<0. or x>=4. for x in endpoint[1:])
        demand(rim==(owner<0),"stale rim or invalid owner")
        changed[key[0]]+=assigned!=v

    validate_routing(off_path,off_inlet)
    validate_routing(null_path,inlet)
    reported={}
    for line in (null_path/"run.log").read_text().splitlines():
        if line.startswith("S0A_DRAW_PAIRS "):
            push,paired,reported_changed=map(int,line.split()[1:])
            demand(push not in reported,"duplicate S0a inlet-pair witness")
            reported[push]=paired,reported_changed
    push_count=max(reported,default=0)
    demand(push_count>0 and set(reported)==set(range(1,push_count+1)),
           "incomplete S0a inlet pairing receipt")
    for push,(paired,altered_this_push) in reported.items():
        demand(paired==pairs[push] and altered_this_push==changed[push],
               f"reported inlet pairing differs from independent replay at push {push}")
    if mode=="C":
        for start in range(1,push_count-8,10):
            demand(sum(changed[k] for k in range(start,start+10))>0,
                   f"no continuing null change in complete bin beginning at push {start}")
    # A full run also reports how many cycles actually changed in each
    # ten-push bin. Match that receipt to the law replay. Retain the mean
    # arrival age separately from the represented charge and flight test.
    if mode=="C":
        receipted_bins={}
        for line in (null_path/"run.log").read_text().splitlines():
            if line.startswith("S0A_PERTURBED_CYCLES "):
                end, count = map(int,line.split()[1:])
                demand(end not in receipted_bins,"duplicate continuing-null bin receipt")
                receipted_bins[end]=count
        expected_bins={end:sum(changed[k]>0 for k in range(end-9,end+1))
                       for end in range(10,push_count+1,10)}
        demand(receipted_bins==expected_bins,"continuing null cycle counts differ from raw replay")
    ages=np.array([row[1] for row in inlet.values()])
    return dict(null_law="PASS",null_active="PASS",mode=mode,launch_pairs_altered=altered,
                linked_inlet_draws=len(inlet), paired_by_push=dict(pairs),inlet_altered_by_push=dict(changed),
                normal_arrival_age=[float(ages.min()),float(ages.mean()),float(ages.max())] if len(ages) else None)


def moments(log):
    table={}
    lines=log.read_text().splitlines()
    for line in lines:
        if line.startswith("S0A_MOMENTS "):
            _,push,region,cohort,species,*data=line.split()
            key=tuple(map(int,(push,region,cohort,species)))
            values=np.array(data,dtype=np.longdouble)
            demand(key not in table and len(values)==10 and np.all(np.isfinite(values)),
                   f"missing, repeated or invalid moment sample {key}")
            table[key]=values
    setup=[dict(re.findall(r"(\w+)=([^ ]+)",line)) for line in lines if line.startswith("S0A_OPTIONS ")]
    demand(len(setup)==1 and bool(table),"missing S0a options or moment history")
    return setup[0],table


def summarize(values,species):
    """One represented-number mean with an arithmetic allowance.

    At most N summands are rounded in a local long-double accumulation.
    Use N across all ranks, plus extra arithmetic for a sum across up to
    the fixture rank guard. The 64-bit input/serialization allowance also
    covers the conversion to a reduced double-precision JSON metric.
    """
    volume,n,weight,*rest=values
    if weight==0.:
        return None
    demand(weight>0. and n>0. and volume>0.,"invalid represented number or volume")
    sumwv=np.array(rest[:3])
    sumwvv=rest[3]
    abswv=np.array(rest[4:7])
    u=sumwv/weight
    mean_square=sumwvv/weight
    variance=mean_square-u@u
    gamma=(int(n)+16384+24)*np.finfo(np.longdouble).eps + 10*np.finfo(float).eps
    du=gamma*(abswv/weight+abs(u))
    dv2=2*gamma*abs(mean_square)+sum((2*abs(u)+du)*du)
    demand(variance>=-dv2,"negative thermal moment beyond its bound")
    temp_scale=TEMPERATURE_FACTOR*MASSES[species]
    vals=[float(-SPEED_KM_S*u[0]),float(temp_scale*max(0.,variance)),float(2.*weight/(N0*volume))]
    error=[float(SPEED_KM_S*du[0]),float(temp_scale*dv2),float(2.*gamma*abs(vals[2]))]
    return {"values":vals,"absolute_error":error,"marker_count":int(n)}


def reduce_moments(case, certificate, configuration, mode):
    log=case/"run.log"
    setup,data=moments(log)
    step_count=max(k[0] for k in data)
    expect={"OFF":"off","split":"off","L":"launch","C":"continual"}[mode]
    demand(expect==setup["mode"],"mismatched diagnostic mode")
    with (case/"b1-loaded.tsv").open() as field:
        effective=field.readline().split()
    source="split" if mode=="split" else "relative"
    demand(len(effective)==7 and effective[0]=="META" and effective[-1]==source,
           "mismatched effective source in linked field receipt")
    cert=json.loads(certificate.read_text())
    demand(cert["mode"]==mode and cert["seed"]==int(setup["wind_seed"]),"wrong independent certificate scope")
    demand(cert["log_sha256"]==digest(log),"certificate does not name the actual run.log")
    for name in CHECKS+(("null_law","null_active") if mode in ("L","C") else ()):
        demand(cert["checks"].get(name)=="PASS",f"missing independent certificate {name}")
    reduced=[]
    diagnostics=[]
    for step in range(1,step_count+1):
        group={}
        net={}
        for region in range(3):
            for species in range(2):
                buckets=[data[(step,region,cohort,species)] for cohort in range(2)]
                demand(buckets[0][0]==buckets[1][0],"different volume between cohorts")
                group[f"{region}:{species}"]=[summarize(v,species) for v in buckets]
                merged=buckets[0]+buckets[1]
                merged[0]=buckets[0][0]
                net[region,species]=summarize(merged,species)
        def decision_series(which):
            values=[]
            for region in range(2):
                ion,electron=(net[region,s] for s in (1,0))
                values.extend([ion[which][0],electron[which][0],electron[which][1],ion[which][1]])
            values.append(sum(net[1,s][which][2] for s in range(2)))
            return dict(zip(METRICS,values))
        errors=decision_series("absolute_error")
        # The independent certificate supplies non-arithmetic error
        # allocations per observed metric. No field error is guessed here.
        more=cert["external_absolute_error"][str(step)]
        for key in METRICS:
            demand(math.isfinite(more[key]) and more[key]>=0.,"invalid external error allowance")
            errors[key]+=more[key]
        reduced.append(dict(push=step,metrics=decision_series("values"),absolute_error=errors))
        diagnostics.append(dict(push=step,cohorts=group,combined={f"{r}:{s}":v for (r,s),v in net.items()}))
    return dict(mode=mode,seed=int(setup["wind_seed"]),checks=cert["checks"],
                samples=reduced,configuration=json.loads(configuration.read_text()),
                cohort_diagnostics=diagnostics,units=METRIC_UNITS,
                run_log_sha256=digest(log),certificate_sha256=digest(certificate))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest="command",required=True)
    null=commands.add_parser("null")
    null.add_argument("off",type=Path)
    null.add_argument("variant",type=Path)
    null.add_argument("mode",choices=("L","C"))
    reduce=commands.add_parser("reduce")
    reduce.add_argument("case",type=Path)
    reduce.add_argument("certificate",type=Path)
    reduce.add_argument("configuration",type=Path)
    reduce.add_argument("mode",choices=("OFF","L","C","split"))
    args=parser.parse_args()
    result=(audit_null(args.off,args.variant,args.mode) if args.command=="null" else
            reduce_moments(args.case,args.certificate,args.configuration,args.mode))
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
