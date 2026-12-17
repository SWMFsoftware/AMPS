#!/usr/bin/env python3
"""Join a linked S0a run to its independent completed-owner audit.

The interval covers arithmetic of the recorded discrete trajectory.
Mobility, spatial/time truncation and the spread of independent wind
realizations are separate effects. The independent W2 field, source and
work checks must all pass before this arithmetic can be used for S0a.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shlex
import sys

import numpy as np

from p3_s0a_records import MASSES, N0, SPEED_KM_S, TEMPERATURE_FACTOR, audit_null, moments, tuple_records
from p3_s0a_score import METRICS, PUSHES, SEEDS


EXPECTED_NORM_STEP = .1*3000000./3396000.
CENSUS = ((0, 64.), (1, 452/512), (2, 1728/512))
MODES = dict(OFF="off", L="launch", C="continual", split="off")
CHECK_KEYS = {
    "fields": ("gather_B", "gather_E", "velocity", "ampere_scalar", "constraint", "faraday"),
    "work": ("field_work", "particle_work"),
    "sources": ("independent_source_epoch", "signed_source", "charge_recurrence"),
    "drift": ("relative_shift", "current_used", "current_lab"),
    "inventory": ("signed_event_inventory", "admitted", "escaped", "rim"),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(8*1024**2), b''):
            h.update(block)
    return h.hexdigest()


def effective_configuration(case, label, mode, observed_pushes):
    cmd = shlex.split((case/'command.txt').read_text())
    n, steps, dt, population, seed = cmd[-5:]
    require(cmd[-6] == 'mixed-wind' and '--bounded-wind' in cmd, "wrong wind chart")
    require(int(n) == 16 and int(steps) == observed_pushes and float(dt) == .1,
            "driver resolution, timestep or completed-window mismatch")
    declared = 8054 if label == 8054 else SEEDS[label]
    require(int(seed) == declared and population in ('original', 'fine'), "invalid seed or load")
    with (case/'b1-loaded.tsv').open() as stream:
        key, solver, ranks, dt_norm, _, _, current = stream.readline().split()
    require(key == 'META' and solver in ('native', 'composite') and int(ranks) == 4,
            "wrong linked route or MPI layout")
    require(float(dt_norm) == EXPECTED_NORM_STEP and current == ('split' if mode == 'split' else 'relative'),
            "wrong effective field source or normalized step")
    hashes = [(line.split()[0],line.split(maxsplit=1)[1].lstrip('* '))
              for line in (case/'inputs.sha256').read_text().splitlines()]
    require(len(hashes) == 2 and hashes[1][1] == 'wind.in', "missing frozen build and deck receipt")
    exe = Path(hashes[0][1])
    require(exe.is_absolute() and str(exe) in cmd and sha(exe) == hashes[0][0],
            "effective executable differs from launch receipt")
    deck = case/'wind.in'
    require(sha(deck) == hashes[1][0], "effective deck changed")
    settings = deck.read_text()
    # The null mode and candidate source encode the difference within a
    # pair. All remaining settings must come from the same frozen deck.
    canonical = []
    block = ''
    for line in settings.splitlines():
        if line.strip().startswith('#begin'):
            block = line.strip()[len('#begin '):]
        if block == 'p3_s0a: ecsim' and line.strip().startswith('mode ='):
            line = '  mode = off'
        if block == 'bounded_field_space: ecsim' and line.strip().startswith('source ='):
            line = '  source = bounded-relative'
        if line.strip().startswith('#end'):
            block = ''
        canonical.append(line)
    return dict(solver=solver,mesh='mixed-16',population=population,clock='staggered',
                step_s=.1,field_space='enriched-divergence',wall='scalar-lift',body=False,
                relocation='OFF',ranks=4,executable_sha256=hashes[0][0],
                common_deck_sha256=hashlib.sha256('\n'.join(canonical).encode()).hexdigest())


def compare_owner(sample, reference, ranks):
    """Compare all stored moments to a separate reduction of complete IDs.

    Weight is observed both as a binary64 represented charge and as the
    long-double product of the owner weight and multiplier. Bound that
    conversion, products and serial sums separately from the linear solve.
    The absolute momentum is the majorant for cancellation of its signed
    components. Use a count-based bound independent of reduction order.
    """
    c = np.asarray(sample,dtype=np.longdouble)
    r = np.asarray(reference,dtype=np.longdouble)
    require(c.shape == r.shape == (10,) and np.all(np.isfinite(c+r)) and
            np.array_equal(c[:2],r[:2]),
            "owner moment volume or marker census differs")
    count = int(c[1])
    require(count >= 0 and count == c[1] and np.all(c[[0,2,6,7,8,9]]>=0) and
            np.all(r[[0,2,6,7,8,9]]>=0), "invalid count or positive moment")
    ld = np.finfo(np.longdouble).eps/2
    eps = np.finfo(float).eps/2
    rounds = (4*count + 8*ranks + 32)*ld + 16*eps
    require(rounds < .01, "unresolved owner moment arithmetic")
    gamma = rounds/(1.-rounds)
    # Format conversion of a represented weight and MPI/sorted-order
    # accumulation both enter on each side of the comparison.
    majorant = np.maximum(abs(c[2:]),abs(r[2:]))
    majorant[1:4] = np.maximum(majorant[1:4],majorant[5:8])
    individual = gamma*majorant
    difference = abs(c[2:]-r[2:])
    slack = 2*individual
    require(np.all(difference <= slack),
            f"independent completed-owner moment mismatch {difference.tolist()} beyond {slack.tolist()}")
    fraction = np.divide(difference,slack,out=np.zeros_like(slack),where=slack>0)
    return list(c), list(individual), float(np.max(fraction))


def interval_summary(stat, errors, species, population):
    """Propagate count/velocity moments through density, speed and temperature."""
    volume, count, weight, *moment = np.asarray(stat,dtype=np.longdouble)
    if weight == 0:
        require(count == 0 and not any(moment), "nonempty zero-weight population")
        return None
    error = np.asarray(errors,dtype=np.longdouble)
    werr = error[0]
    require(weight > werr and volume > 0, "empty represented population")
    u = np.asarray(moment[:3])/weight
    # For a mean p/w and its perturbed moments, use the minimum denominator.
    uncertainty_u = (error[1:4]+abs(u)*werr)/(weight-werr)
    u2 = moment[3]/weight
    u2_uncertainty = (error[4]+abs(u2)*werr)/(weight-werr)
    mean_energy = u2-u@u
    energy_bound = u2_uncertainty+(2*abs(u)+uncertainty_u)@uncertainty_u
    require(mean_energy >= -energy_bound, "negative thermal moment exceeds arithmetic")
    # The conservation check makes the initial and inlet represented
    # weights follow each marker. Infer the class census from the two
    # allowed weights to publish the effective sample size. Refuse an
    # inconsistent census instead of guessing a third population.
    fine_weight = (N0*(1/8)**3/8)
    nc = 0 if population == 'fine' else round((weight/fine_weight-count)/7)
    recovered = fine_weight*(count+7*nc)
    require(0 <= nc <= count and abs(recovered-weight) <= werr + 8*np.finfo(float).eps*weight,
            "unresolved represented-weight class census")
    effective = float((count+7*nc)**2/(count+63*nc))
    k = TEMPERATURE_FACTOR*MASSES[species]
    values = np.array([-SPEED_KM_S*u[0], k*max(0.,mean_energy), 2*weight/(N0*volume)])
    bounds = np.array([SPEED_KM_S*uncertainty_u[0],k*energy_bound,2*werr/(N0*volume)])
    # Include conversion constants and the final binary64 serialization.
    bounds += 16*np.finfo(float).eps*(abs(values)+bounds)
    return dict(values=list(map(float,values)),absolute_error=list(map(float,bounds)),
                marker_count=int(count),effective_sample_size=effective)


def compare_moments(production, audit, population, ranks):
    data, cohort, maximum = [], [], 0.
    for step_record in audit:
        push = step_record["step"]
        independent=step_record["completed_owner_moments"]
        require(len(independent)==12,"missing completed-owner cohort moments")
        compound={}
        diagnostics={}
        for region,volume in CENSUS:
            for species in range(2):
                s0, s1 = (independent[(region*2+c)*2+species] for c in range(2))
                compared = []
                for index,ref in enumerate((s0,s1)):
                    sample = production[push,region,index,species]
                    require(sample[0] == volume, "incorrect regional integral volume")
                    total,error,ratio = compare_owner(sample,ref,ranks)
                    maximum = max(maximum,ratio)
                    compared.append((np.array(total),np.array(error)))
                diagnostics[f"{region}:{species}"]=[interval_summary(*item,species,population)
                                                     for item in compared]
                total,error=map(np.add,*compared)
                total[0]=volume
                error+=4*np.finfo(np.longdouble).eps*abs(total[2:])
                compound[region,species]=interval_summary(total,error,species,population)
        series = {}
        for field in ("values","absolute_error"):
            values=[]
            for region in range(2):
                ion,electron=(compound[region,s] for s in (1,0))
                require(ion is not None and electron is not None, "empty decision population")
                values.extend([ion[field][0],electron[field][0],electron[field][1],ion[field][1]])
            density=sum(compound[1,s][field][2] for s in range(2))
            if field=="absolute_error":
                density+=2*np.finfo(float).eps*sum(compound[1,s]["values"][2] for s in range(2))
            series["metrics" if field=="values" else field]=dict(zip(METRICS, values+[density]))
        data.append(dict(push=push,**series))
        cohort.append(dict(push=push,cohorts=diagnostics,
                           combined={f"{r}:{s}":v for (r,s),v in compound.items()}))
    return data,cohort,maximum


def physical_supply(steps):
    """Check consecutive complete physical 1 s bins against the frozen inlet."""
    rate = []
    for spread in (.0296727031,.007418175775):
        mean = .1
        rate.append(16*N0*(.5*mean*(1+math.erf(mean/(math.sqrt(2)*spread)))+
                           spread*math.exp(-.5*(mean/spread)**2)/math.sqrt(2*math.pi)))
    threshold = .1*10*EXPECTED_NORM_STEP*np.array(rate)
    previous = np.zeros(2,dtype=bool)
    bins = []
    retained = True
    for first in range(0,len(steps)-9,10):
        amount = np.sum([rec["incoming_by_sign"] for rec in steps[first:first+10]],axis=0)
        low = amount < threshold
        bins.append(dict(pushes=[first+1,first+10],incoming=amount.tolist(),low=low.tolist()))
        if np.any(previous&low):
            retained = False
        previous = low
    return bins, retained


def field_certificate(step):
    trial = step.get("vector_projection_diagnostic",{})
    relative = trial.get("relative")
    return (trial.get("method")=="unshifted-sparse-lu" and relative is not None and relative<=1e-10 and
            trial.get("normal_bound_fraction",math.inf)<=1 and
            trial.get("rhs_normal_bound_fraction",math.inf)<=1)


def perturbation_receipt(case, off_case, production, pushes):
    """Check that the velocity permutation reached nodal moments and evolution."""
    from score_p3_wind_sources import SparseMesh

    launch,_ = tuple_records(case)
    mesh = SparseMesh(case/"b1-chart.tsv",16,2.)
    nodal_signal = []
    maximum_fraction = 0.
    for species in range(2):
        selected = [row for key,row in launch.items() if key[-2] == species]
        weight,position,original,permuted = map(np.asarray,zip(*selected))
        leaf,shape,_ = mesh.shape(position-2.)
        weight = weight*MASSES[species]
        v0,v1 = original*weight[:,None],permuted*weight[:,None]
        change = np.column_stack([mesh.deposit(leaf,shape*(v1[:,d]-v0[:,d])[:,None])
                                  for d in range(3)])
        majorant = np.column_stack([mesh.deposit(leaf,shape*(abs(v0[:,d])+abs(v1[:,d]))[:,None])
                                    for d in range(3)])
        # A global count bound is conservative for each local scatter.
        # No dependence on the order of the raw MPI source receipts.
        epsilon = (len(weight)+64)*np.finfo(float).eps
        allowance = majorant*epsilon/(1.-epsilon)
        ratio = np.divide(abs(change),allowance,out=np.zeros_like(change),where=allowance>0)
        maximum_fraction = max(maximum_fraction,float(ratio.max()))
        nodal_signal.append(float(np.max(abs(change))))
    _,base = moments(off_case/"run.log")
    first = None
    for push in range(1,pushes+1):
        evolved = False
        for region,_ in CENSUS:
            for cohort in range(2):
                for species in range(2):
                    key = (push,region,cohort,species)
                    a,b = production[key],base[key]
                    if a[1]!=b[1]:
                        evolved = True
                        continue
                    a_certified,ea,_ = compare_owner(a,a,4)
                    b_certified,eb,_ = compare_owner(b,b,4)
                    should_differ = (abs(np.asarray(a_certified[2:7])-np.asarray(b_certified[2:7]))>
                                     np.asarray(ea[:5])+np.asarray(eb[:5]))
                    evolved |= bool(np.any(should_differ))
        if evolved:
            first = push
            break
    return dict(activity_status="PASS" if maximum_fraction>1 and first is not None else "SKIPPED",
                nodal_momentum_signal=nodal_signal,nodal_rounding_fraction=maximum_fraction,
                first_resolved_evolved_push=first)


def certify(case, audit_path, label, mode, off_case=None):
    options,production = moments(case/"run.log")
    seed = 8054 if label==8054 else SEEDS[label]
    require(options==dict(mode=MODES[mode],wind_seed=str(seed)),"wrong S0a options in run log")
    require((case/"status").read_text().strip()=="0","launch did not finish successfully")
    audit = json.loads(audit_path.read_text())
    require(audit.get("status")=="PASS","independent W2 audit did not pass")
    steps=audit["steps"]
    pushes=len(steps)
    require([r["step"] for r in steps]==list(range(1,pushes+1)) and
            not any(r.get("failed") for r in steps),
            "noncontiguous or failing independent owner audit")
    config = effective_configuration(case,label,mode,pushes)
    raw = audit["raw_hashes"]
    names = ["b1-chart.tsv","b1-loaded.tsv","b1-ledger.tsv"]+[f"b1-sources-{r}.tsv" for r in range(config["ranks"])]
    require(set(raw)==set(names) and all(sha(case/n)==raw[n] for n in names),
            "independent source/field audit refers to another run")
    require(len(production)==12*(pushes+1),"unexpected count of complete per-step moment records")
    samples,cohort_diagnostics,fraction=compare_moments(production,steps,config["population"],config["ranks"])
    supplied,adequate=physical_supply(steps)
    checks={key:("PASS" if all(all(name in row for name in keys) for row in steps) else "SKIPPED")
            for key,keys in CHECK_KEYS.items()}
    if not all(map(field_certificate,steps)):
        checks["fields"]="SKIPPED"
    checks["independent"]="PASS"
    checks["supply"]="PASS" if pushes==PUSHES and adequate else "SKIPPED"
    null_audit=None
    if mode in ("L","C"):
        require(off_case is not None,"null lacks its paired unperturbed trajectory")
        require(config==effective_configuration(off_case,label,"OFF",pushes),"null baseline configuration differs")
        null_audit=audit_null(off_case,case,mode)
        null_audit.update(perturbation_receipt(case,off_case,production,pushes))
        checks["null_law"]="PASS"
        checks["null_active"]=null_audit["activity_status"]
    full=(pushes==PUSHES and label!=8054 and adequate and all(status=="PASS" for status in checks.values()))
    return dict(status="PASS" if full else "SKIPPED", mode=mode,seed=seed,configuration=config,
                checks=checks,certificate_scope="arithmetic of recorded discrete trajectories",
                complete_decision_window=pushes==PUSHES, samples=samples,
                owner_comparison=dict(status="PASS", pushes=pushes, maximum_fraction=fraction),
                cohort_diagnostics=cohort_diagnostics, supply=supplied,null_audit=null_audit,
                raw_audit_sha256=sha(audit_path), run_log_sha256=sha(case/"run.log"),
                raw_hashes=raw)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",type=Path)
    parser.add_argument("audit",type=Path)
    parser.add_argument("label",type=int,choices=(8054,*SEEDS))
    parser.add_argument("mode",choices=tuple(MODES))
    parser.add_argument("--off",type=Path)
    args=parser.parse_args()
    try:
        result=certify(args.case,args.audit,args.label,args.mode,args.off)
    except FileNotFoundError as error:
        result=dict(status="SKIPPED",reason=str(error))
    except (ValueError,KeyError,IndexError) as error:
        result=dict(status="ERROR",reason=str(error))
    print(json.dumps(result,indent=2,allow_nan=False))
    return 2 if result["status"]=="ERROR" else 0


if __name__=="__main__":
    sys.exit(main())
