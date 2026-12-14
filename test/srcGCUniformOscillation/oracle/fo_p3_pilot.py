#!/usr/bin/env python3
"""Score the uniform-sphere P3 tests with independently deposited charge.

The physical push, position relocation and charge history run inside AMPS.
These calculations use the physical endpoints, never reordering or changing
the evidence. The estimated reachable intervals allow a different endpoint
for every row. They can exclude a request, but cannot certify feasibility.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from fo_cloud_transport import Mesh, OFFSETS as CORNERS, markers, need, read_array, read_log
from fo_gauss_padded_pilot import (admission, check_field_solves, exposure_end,
                                 snapshot, transport)
from fo_gauss_bounded import decrease
from fo_gauss_linear_audit import basis, deposit, jacobian
from fo_sphere_box_direction import bounds, fit, protected

N, H, V, GAMMA = 32, 0.5, 0.125, 0.51
CENTRE = np.array((8.125, 7.875, 8.125))
RADIUS = 1.0625
OFFSETS = np.array(list(product(range(3), repeat=3)), dtype=int)
SPECIES = {"electrons": [0], "ions": [1], "electrons-and-ions": [0, 1]}


def request_off(path, push, eta):
    """Convert symmetric full residual after a physical OFF push to R_gamma."""
    prior, now = [snapshot(path, "rho", t, N) for t in (push - 1, push)]
    g = snapshot(path, "G", push, N)
    return eta / GAMMA * (g / (4 * np.pi * H) + (0.5 - GAMMA) * (now - prior))


def selected(particles, species):
    p = particles[np.isin(particles[:, 1], species)]
    p = p[~protected(p[:, 3:6])]
    return p[:, 3:6], (2 * p[:, 1] - 1) * p[:, 2]


def envelope(x, q, cap):
    """Signed centre-CIC density intervals over individual displacement boxes."""
    t = x / H - 0.5
    f = np.floor(t).astype(int)
    need(np.all(t != f), "initial knot has no unique shape derivative")
    # u<1/2 in this fixture, so the union of nonzero hats touches
    # at most three centres per axis. Include trailing zero hats.
    idx = np.floor(t-cap).astype(int)[:, None] + OFFSETS[None]
    need(np.all((idx >= 0) & (idx < N)), "envelope requires interior support")
    keys = idx @ np.array((1, N, N*N))
    r = np.abs(t[:, None] - idx)
    zero = np.maximum(1 - r, 0).prod(axis=2)
    live = zero > 0
    low = np.maximum(1 - r - cap, 0).prod(axis=2)
    high = np.clip(1 - r + cap, 0, 1).prod(axis=2)
    low, high = (low - zero) * q[:, None] / V, (high - zero) * q[:, None] / V
    return (np.bincount(keys[live], minlength=N**3),
            np.bincount(keys.ravel(), np.minimum(low, high).ravel(), minlength=N**3),
            np.bincount(keys.ravel(), np.maximum(low, high).ravel(), minlength=N**3))


def norm(x):
    return float(np.linalg.norm(x) * np.sqrt(V))


def support_counts(x):
    count = np.zeros(N**3,int)
    for keys, _, _ in basis(x,N,H):
        count += np.bincount(keys,minlength=len(count))
    return count


def field_divergence(path,k,mesh):
    field=read_array(path/f"cloud-E-{k}-0.bin",3)
    need(len(field)==mesh.side**3,"truncated stored corner field")
    # Unit V scaling is applied only when scoring volume norms. Averaging
    # the four face corners is the dual of the tensor-product interpolation.
    return sum((1 if corner[d] else -1)*field[mesh.cell_corner[corner],d]
               for d in range(3) for corner in CORNERS)/(16*np.pi*H)


def rows(mask, b, gap):
    rhs = norm(b[mask])
    return dict(count=int(mask.sum()), signed_request=float(b[mask].sum() * V),
                request_norm=rhs, squared_gap=norm(gap[mask])**2,
                ratio=norm(gap[mask])/rhs if rhs > 0 else None)


def classes(count, prev, ever, always):
    active = count > 0
    return dict(active=active, sparse=active & (count <= 2),
                nonsparse=count > 2, entering=active & ~prev,
                first=active & ~ever, returning=active & ~prev & ever,
                retained=active & prev, continuous=active & always,
                excluding_first=active & ever, inactive=~active)


def scan(path, ranks, eta, cap, pushes, stride, budget, include_threshold=False):
    """Freeze OFF predictions with physical support before any ON trajectory."""
    histories = {s: (np.zeros(N**3, bool), np.zeros(N**3, bool), np.ones(N**3, bool),
                     np.zeros(N**3)) for s in SPECIES}
    first = {s: dict(accumulated=None, increment=None, ideal=None) for s in SPECIES}
    threshold = {}
    positive_ever = {s: np.zeros(N**3,bool) for s in SPECIES}
    if include_threshold:
        threshold = {s: [np.zeros(N**3,bool),np.zeros(N**3),None] for s in SPECIES}
    records = []
    prev_b = np.zeros(N**3)
    for k in range(stride, pushes+1, stride):
        b = request_off(path, k, eta)
        p = markers(path, k, ranks, 16)
        x, q = selected(p, [0,1])
        e, i = [envelope(x[select],q[select],cap) for select in (q<0,q>0)]
        packet_ranges = dict(electrons=e, ions=i)
        packet_ranges["electrons-and-ions"] = [a+b for a,b in zip(e,i)]
        for species in SPECIES:
            prev, ever, always, carried = histories[species]
            count, low, high = packet_ranges[species]
            if include_threshold and threshold[species][2] is None:
                counted, carry, _ = threshold[species]
                restricted = count>=3
                target = b - eta/GAMMA*carry
                candidate_gap=np.maximum(0,np.maximum(low-target,target-high))
                observed=rows(restricted,target,candidate_gap)
                if observed["ratio"] is not None and observed["ratio"]>.05:
                    entering=restricted & ~counted
                    first_positive=entering & ~positive_ever[species]
                    threshold[species][2]=dict(push=k,full=observed,
                        new_eligibility=rows(entering,target,candidate_gap),
                        new_positive_support=rows(first_positive,target,candidate_gap))
                else:
                    counted|=restricted
                    carry[restricted]+=target[restricted]
                positive_ever[species]|=count>0
            sets = classes(count, prev, ever, always)
            mask = sets["active"]
            recent = (GAMMA/eta)*(b-prev_b) if k > stride else b
            targets = dict(accumulated=b, increment=recent)
            if first[species]["ideal"] is None:
                targets["ideal"] = b - (eta/GAMMA)*carried
            for name, rhs in targets.items():
                gap = np.maximum(0, np.maximum(low-rhs, rhs-high))
                ordinary = rows(mask, rhs, gap)
                if ordinary["ratio"] is not None and ordinary["ratio"] > .05 and first[species][name] is None:
                    first[species][name] = k
                # Offline widening matches the archived endpoint screen.
                # Rounding of the OFF reconstructed driving history is
                # not certified here. These are diagnostics only.
                widened = np.maximum(gap-1e-9, 0)
                allowed = min(.05*ordinary["request_norm"], budget)
                report = dict(push=k, species=species, forecast=name,
                              classes={key: rows(m, rhs, gap) for key, m in sets.items()},
                              limit=allowed, widened_lower=norm(widened[mask]),
                              entry_lower=norm(widened[sets["entering"]]))
                if first[species][name]==k:
                    report["entries"] = np.flatnonzero(sets["entering"]).tolist()
                    report["counts"] = count[sets["entering"]].tolist()
                    report["first_value"] = rhs[sets["entering"]].tolist()
                    report["previous_request"] = prev_b[sets["entering"]].tolist()
                records.append(report)
                if name=="ideal" and first[species][name] is None:
                    carried[mask] += rhs[mask]
            histories[species] = mask, ever | mask, always & mask, carried
        prev_b = b
    return dict(first_raw_exclusion=first, records=records,
                threshold_three_first_exclusion={s:fields[2] for s,fields in threshold.items()})


def scratch(path, ranks, budget, pushes, off=False):
    """Compare the frozen gates and exact-deposit descent on shared trials.

    All archived inputs and the A3 OFF forecasts use eta=0.5 here.
    A saved OFF request is an accumulated delayed-start request.
    """
    requested = {1, 2, 3, 4, 5, 6, 7, 8, 16, 32, 64, 88, 128}
    requested = {k for k in requested if k <= pushes}
    histories = {s: (np.zeros(N**3, bool), np.zeros(N**3, bool), np.ones(N**3, bool))
                 for s in SPECIES}
    reports = []
    for k in range(1, max(requested)+1):
        p = markers(path,k,ranks,16,physical=not off)
        if off:
            req=request_off(path,k,.5)
            electron_x,_=selected(p,[0])
            electron_mask=support_counts(electron_x)>0
        else:
            req = snapshot(path, "gauss-request", k, N)
            electron_mask = snapshot(path, "gauss-supported", k, N).astype(bool)
        for s,species in SPECIES.items():
            x, q = selected(p,species)
            count = support_counts(x)
            before = histories[s]
            mask = count > 0
            histories[s] = mask, before[1] | mask, before[2] & mask
            if s=="electrons":
                need(np.array_equal(mask,electron_mask), "independent electron mask disagrees")
            if k not in requested:
                continue
            classified = classes(count,*before)
            a = jacobian(x,q,N,H,mask)[mask]
            initial = deposit(x,q,N,H)
            b = req[mask]
            allowed = min(.05*np.linalg.norm(b),budget/np.sqrt(V))
            for u in (1/64,1/32,1/16,.1):
                cap = H*u
                low, high = bounds(x, mask, cap)
                dx, _, _, iters, _ = fit(a, b, low, high, 1024, allowed, cap=cap)
                dx = dx.reshape(-1,3)
                need(np.max(np.abs(dx),initial=0)<=cap, "fit exceeds cumulative cap")
                _, el, eu = envelope(x,q,u)
                gap = np.maximum(0,np.maximum(el-req,req-eu))
                tangent = np.zeros(N**3)
                tangent[mask] = a @ dx.ravel()
                nonlinear = deposit(x+dx,q,N,H) - initial
                contact = x - CENTRE
                square = np.einsum("ij,ij->i",dx,dx)
                where = np.divide(-np.einsum("ij,ij->i",contact,dx),square,
                                  out=np.zeros(len(x)),where=square>0)
                closest = contact + dx*np.clip(where,0,1)[:,None]
                legal = not protected(x+dx).any() and np.all(np.linalg.norm(closest,axis=1)>RADIUS)
                # Conservative offline scale from the archived scorer.
                # Distinguish an admissible measured trial from an
                # official decision on the controller's live trajectory.
                enclosure=1e-10+16*np.finfo(float).eps*len(x)*norm(initial)
                sqrt_volume=np.sqrt(V)
                prediction=decrease(sqrt_volume*b,sqrt_volume*tangent[mask],enclosure,enclosure)
                endpoint=decrease(sqrt_volume*b,sqrt_volume*nonlinear[mask],enclosure,enclosure)
                full=decrease(sqrt_volume*req/.5,sqrt_volume*nonlinear,enclosure,enclosure)
                benefit=bool(legal and endpoint[0]>0 and full[0]>0)
                gate=min(.05*max(0,norm(b)-enclosure),budget)
                strict=bool(benefit and prediction[0]>0 and endpoint[0]>.25*prediction[1] and
                            max(norm(b-tangent[mask]),norm(b-nonlinear[mask]))+enclosure<=gate)
                reports.append(dict(push=k,species=s,cap=u,iterations=iters,legal=bool(legal),
                                    strict_trial=strict,decrease_only=benefit,
                                    classes={tag:rows(m,req,gap) for tag,m in classified.items()},
                                    tangent=norm(b-tangent[mask]), endpoint=norm(b-nonlinear[mask]),
                                    common_mask=rows(mask & electron_mask,req,gap), limit=gate))
    return dict(results=reports)


def rescue(path,ranks,budget,species):
    """Rerun only certified tangent-admissible refusals with repeated fits.

    The first fit starts at the physical endpoint with zero displacement.
    The fit on pass k uses the original request minus the accumulated
    exact density change. The feasible box is translated by the fitted
    displacement, so an update cannot renew the original h/64 allowance.
    Every proposal is scored against the original tangent and the exact
    re-deposit from the original physical state.
    """
    lines=(path/"run.log").read_text().splitlines()
    trials=[]
    for line in lines:
        if not line.startswith("FO_GAUSS_EVENT ") or "status=line-search-refusal" not in line:
            continue
        meta=dict(token.split("=",1) for token in line.split()[1:])
        k=int(meta["step"])
        req=snapshot(path,"gauss-request",k,N)
        mask=snapshot(path,"gauss-supported",k,N).astype(bool)
        p=markers(path,k,ranks,16,physical=True)
        x,q=selected(p,SPECIES[species])
        need(np.array_equal(mask,support_counts(x)>0),"rescue needs original active set")
        cap=H/64
        b=req[mask]
        v=np.sqrt(V)
        allowance=min(.05*np.linalg.norm(b),budget/v)
        lo,hi=bounds(x,mask,cap)
        origin_j=jacobian(x,q,N,H,mask)[mask]
        origin=deposit(x,q,N,H)
        numerical=1e-10+16*np.finfo(float).eps*len(x)*norm(origin)
        d=np.zeros_like(x)
        stages=[]
        for linearisations in (1,2,3):
            at=x+d
            delta=deposit(at,q,N,H)-origin
            j=jacobian(at,q,N,H,mask)[mask] if linearisations>1 else origin_j
            dl,_,_,it,_=fit(j,b-delta[mask],lo-d.ravel(),hi-d.ravel(),1024,allowance,
                            cap=cap)
            d=np.clip(d.ravel()+dl,lo,hi).reshape(-1,3)
            end=x+d
            closest_parameter=np.clip(np.divide(-np.sum((x-CENTRE)*d,axis=1),
                np.sum(d*d,axis=1),out=np.zeros(len(x)),where=np.sum(d*d,axis=1)>0),0,1)
            safe=np.all(np.linalg.norm(x-CENTRE+closest_parameter[:,None]*d,axis=1)>RADIUS)
            safe=bool(safe and not protected(end).any() and np.max(np.abs(d))<=cap)
            image=origin_j @ d.ravel()
            delta=deposit(end,q,N,H)-origin
            predicted=decrease(v*b,v*image,numerical,numerical)
            actual=decrease(v*b,v*delta[mask],numerical,numerical)
            full=decrease(v*req/.5,v*delta,numerical,numerical)
            old_tangent=norm(b-image)
            error=norm(b-delta[mask])
            passed=bool(safe and norm(delta[~mask])<=numerical and predicted[0]>0 and
                        actual[0]>.25*predicted[1] and full[0]>0 and
                        max(old_tangent,error)+1.05*numerical<=v*allowance)
            stages.append(dict(pass_number=linearisations,linear_iterations=it,safe=safe,
                original_tangent=old_tangent,true_endpoint=error,limit=v*allowance,
                original_tangent_ratio=old_tangent/norm(b),endpoint_ratio=error/norm(b),
                max_cumulative_fraction=float(np.max(np.abs(d))/H),passed=passed))
            if passed:
                break
        trials.append(dict(push=k,production_tangent=float(meta["unsupported"]),stages=stages,
                           requires_relinearization=stages[-1]["passed"] and len(stages)>1))
    return {"trials":trials}


def certify(off, on, dt, pushes, ranks, stride, eta, cap, species, passes):
    """Check the real trajectory and independently verify the charge clock."""
    packs = [markers(run,0,ranks,16) for run in (off,on)]
    need(np.array_equal(*packs),"matched arms start on different particles")
    headers = [read_log(run/"run.log",padded=True)[0] for run in (off,on)]
    need([h[1] for h in headers]==["native","relocate-box"],"incorrect matched modes")
    ledger = [transport(run,dt,pushes,ranks,None) for run in (off,on)]
    exposure = exposure_end(*ledger,dt=dt,pushes=pushes)
    events = admission(on,exposure,dt,pushes,stride)
    report = [check_field_solves(run,pushes) for run in (off,on)]
    lines = (on/"run.log").read_text().splitlines()
    expected_history = [f"FO_CLOUD_HISTORY_V1 push={step} scheduled={int(step%stride==0)}"
                        for step in range(1,pushes+1)]
    need([x for x in lines if x.startswith("FO_CLOUD_HISTORY_V1 ")]==expected_history,
         "missing or incorrect history state on physical push")
    configs = [dict(w.split("=",1) for w in l.split()[1:]) for l in lines
               if l.startswith("FO_CLOUD_RELOCATION_V1 ")]
    need(len(configs)==1 and configs[0]["movable"]==species and int(configs[0].get("passes",1))==passes,
         "wrong species or pass-count receipt")
    retries = [dict(w.split("=",1) for w in l.split()[1:]) for l in lines
               if l.startswith("FO_GAUSS_RELINEARIZE ")]
    seen = {}
    for record in retries:
        push, trial, work = (int(record[k]) for k in ("step","pass","iterations"))
        need(push in range(stride,pushes+1,stride) and trial==seen.get(push,1)+1 and
             trial<=passes and 0<=work<=1024,"invalid rescue sequencing or work limit")
        seen[push]=trial
    policies = [dict(w.split("=",1) for w in l.split()[1:]) for l in lines
                if l.startswith("FO_GAUSS_CONFIG_V1 ")]
    need(len(policies)==1 and all(float(policies[0][key])==value for key,value in
        dict(eta=eta,gamma=GAMMA,cadence=stride*dt,cap=cap,compatible=.05,iterations=1024).items()),
        "wrong correction configuration")
    mesh=Mesh(N,H,False)
    event_rows={int(a[1]): (a[2],float(a[4]))
                for l in lines if l.startswith("FO_CLOUD_ADMISSION ")
                for a in [l.split()]}
    empty=np.zeros(N**3,bool)
    launch_x,_=selected(packs[1],SPECIES[species])
    launch_support=support_counts(launch_x)>0
    physically_ever=launch_support.copy()
    previous_physical_mask=launch_support.copy()
    event_ever=empty.copy()
    continuously_supported=~empty
    previous_event_mask=empty.copy()
    last_supported=np.zeros(N**3,int)
    last_committed=np.zeros(N**3,int)
    previous_request=np.zeros(N**3)
    support_log=[]
    centre=mesh.h*(np.array(np.unravel_index(np.arange(N**3),(N,N,N))).T[:,::-1]+.5)
    protected_rows=np.linalg.norm(np.maximum(np.abs(centre-CENTRE)-H,0),axis=1)<=RADIUS
    need(protected_rows.sum()==172,"unexpected protected row census")
    requests = []
    motion = 0.
    last_drive=None
    worst_history=0.
    previous = [snapshot(on,"final-"+f,0,N) for f in ("plasma","retained")]
    for k in range(1,pushes+1):
        old = [snapshot(on,"old-"+f,k,N) for f in ("plasma","retained")]
        need(all(np.array_equal(x,y) for x,y in zip(old,previous)),f"stale charge at {k}")
        result = [snapshot(on,"final-"+f,k,N) for f in ("plasma","retained")]
        initial = markers(on,k,ranks,16,physical=True)
        final = markers(on,k,ranks,16)
        need(np.array_equal(initial[:,:3],final[:,:3]) and np.array_equal(initial[:,6:],final[:,6:]),
             f"relocation altered particle attributes at {k}")
        d = final[:,3:6]-initial[:,3:6]
        taken=np.isin(initial[:,1],SPECIES[species]) & ~protected(initial[:,3:6])
        need(np.max(np.abs(d),initial=0)<=cap*H+1e-14 and np.all(d[~taken]==0),
             f"illegal species, support or motion at {k}")
        move = float(np.sum(initial[:,2]*np.linalg.norm(d,axis=1)))
        motion += move
        occupied=support_counts(initial[:,3:6])>0
        x, q=selected(initial,SPECIES[species])
        count=support_counts(x)
        active=count>0
        support_log.append(dict(push=k,physical_occupied=int(occupied.sum()),
            physical_eligible=int(active.sum()),
            physical_first=int(np.count_nonzero(active & ~physically_ever)),
            physical_returning=int(np.count_nonzero(active & physically_ever & ~previous_physical_mask))))
        def rho(records):
            raw=mesh.scatter(records[:,3:6], records[:,2], records[:,1].astype(int), True)
            return (raw[1]-raw[0])/V
        pre=rho(initial)
        post=rho(final)
        need(norm(post-result[0])<=1e-12,f"independent plasma re-deposit mismatches at {k}")
        q0=sum(old)
        q1=pre+result[1]
        q2=post+result[1]
        g=snapshot(on,"G",k,N)
        a=field_divergence(on,k,mesh)
        need(norm(a-.5*(q0+q2)-g/(4*np.pi*H))<=1e-12,
             f"symmetric residual differs from stored field and charges at {k}")
        physical=q1-q0
        physical_residual=a-q0-GAMMA*physical
        change=post-pre
        if last_drive is not None:
            prior_r,prior_a,prior_p,prior_d=last_drive
            predicted=prior_r-prior_d+a-prior_a-(1-GAMMA)*prior_p-GAMMA*physical
            mismatch=norm(predicted-physical_residual)
            need(mismatch<=1e-12,f"driven physical-step recurrence mismatches at {k}")
            worst_history=max(mismatch,worst_history)
        last_drive=physical_residual,a,physical,change
        if k % stride == 0:
            b=eta/GAMMA*physical_residual
            observed=snapshot(on,"gauss-request",k,N)
            need(norm(b-observed)<=1e-12,f"independent charge recurrence mismatches at {k}")
            mask=snapshot(on,"gauss-supported",k,N).astype(bool)
            need(np.array_equal(mask,active),f"independent mask disagrees at {k}")
            r=observed*GAMMA/eta
            selected_r=r[mask]
            denom=selected_r@selected_r
            eligible_count, low, high=envelope(x,q,cap)
            need(np.array_equal(eligible_count,count),f"interval support mismatches at {k}")
            gap=np.maximum(0,np.maximum(low-observed,observed-high))
            groups=classes(count,previous_event_mask,event_ever,continuously_supported)
            groups.update(protected=protected_rows, unsupported=~(active | protected_rows))
            entered=groups["entering"]
            status,error=event_rows[k]
            need(move==0 if status!="applied" else move>0,f"invalid status or motion at {k}")
            approx_entry_lower=max(0.,norm(np.maximum(gap[entered]-1e-9,0))-error)
            allowance=min(.05*(norm(observed[active])+error),float(policies[0]["abs_budget"]))
            entry_ids=np.flatnonzero(entered)
            requests.append(dict(push=k, initialization=k==stride, motion=move,
                full=norm(r), active=norm(selected_r),
                active_delivery=GAMMA*float(selected_r@change[mask])/denom if denom>1e-30 else None,
                full_delivery=GAMMA*float(r@change)/(r@r) if r@r>1e-30 else None,
                refusal_status=status, endpoint_gap_norm=norm((observed-change)[active]),
                passes=seen.get(k,1),
                classes={tag:rows(m,observed,gap) for tag,m in groups.items()},
                front_only_exclusion=approx_entry_lower>allowance,
                entry_gap_lower=approx_entry_lower, allowance=allowance,
                entry_ids=entry_ids.tolist(), count=count[entered].tolist(),
                first_physical_now=int(np.count_nonzero(entered & ~physically_ever)),
                last_supported_push=last_supported[entered].tolist(),
                last_commit_push=last_committed[entered].tolist(),
                pre_entry_request=previous_request[entered].tolist(),
                current_request=observed[entered].tolist()))
            previous_event_mask=mask
            event_ever|=mask
            continuously_supported&=mask
            previous_request=observed
            if status=="applied":
                last_committed[np.abs(change)>1e-12]=k
        else:
            need(move==0,f"numerical correction on unscheduled push {k}")
        last_supported[active]=k
        physically_ever|=active
        previous_physical_mask=active
        previous = result
    windows=[]
    if pushes==256 and stride==1:
        for first,last in ((1,128),(129,256)):
            subset=[event_rows[k] for k in range(first,last+1)]
            # Every logged request norm and enclosure must be evaluated
            # even after depletion. Physical efficacy still uses the
            # common supplied interval separately.
            active_events=[k for k in range(first,last+1)
                           if norm(snapshot(on,"gauss-request",k,N))>event_rows[k][1]]
            windows.append(dict(first_push=first,last_push=last,
                                requests=len(active_events),
                                applied=sum(s=="applied" for s,_ in subset),
                                supplied_requests=sum(k*dt<=exposure for k in active_events),
                                supplied_applied=sum(k*dt<=exposure and event_rows[k][0]=="applied"
                                                     for k in active_events)))
    return dict(exposure=events, transport=ledger, maxwell_residual=report,
                launch_supported_rows=np.flatnonzero(launch_support).tolist(),
                cumulative_charge_weighted_motion=motion, requests=requests,
                physical_support=support_log,relinearization=retries,
                max_physical_step_history_discrepancy=worst_history,
                disjoint_windows=windows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action",choices=["scratch","scan","certify","calibrate","rescue"])
    ap.add_argument("path",type=Path)
    ap.add_argument("--on",type=Path)
    ap.add_argument("--dt",type=float,default=.125)
    ap.add_argument("--pushes",type=int,default=128)
    ap.add_argument("--ranks",type=int,default=4)
    ap.add_argument("--stride",type=int,default=1)
    ap.add_argument("--eta",type=float,default=.5)
    ap.add_argument("--cap",type=float,default=1/64)
    ap.add_argument("--budget",type=float)
    ap.add_argument("--species",choices=list(SPECIES),default="electrons-and-ions")
    ap.add_argument("--passes",choices=(1,3),type=int,default=1)
    ap.add_argument("--frozen-off",action="store_true",help="score archived native endpoints in scratch")
    ap.add_argument("--include-threshold",action="store_true",
                    help="add the diagnostic three-contributor OFF forecast")
    args=ap.parse_args()
    if args.action in ("scratch","scan","rescue"):
        need(args.budget is not None and args.budget>0,"provide the independent allowance")
    if args.action=="scratch":
        res=scratch(args.path,args.ranks,args.budget,args.pushes,args.frozen_off)
    elif args.action=="rescue":
        res=rescue(args.path,args.ranks,args.budget,args.species)
    elif args.action=="scan":
        check_field_solves(args.path,args.pushes)
        res=scan(args.path,args.ranks,args.eta,args.cap,args.pushes,args.stride,args.budget,
                 args.include_threshold)
    elif args.action=="calibrate":
        need(args.path!=args.on and args.on is not None,"provide the second OFF case")
        for run in (args.path,args.on):
            check_field_solves(run,args.pushes)
            need(read_log(run/"run.log",padded=True)[0][1]=="native","calibration requires OFF")
        differences = [norm(request_off(args.path,k,args.eta)-request_off(args.on,k,args.eta))
                       for k in range(args.stride,args.pushes+1,args.stride)]
        res=dict(budget=.1*max(differences)/np.sqrt(2), eta=args.eta, stride=args.stride,
                 dt=args.dt,pushes=args.pushes)
        need(res["budget"]>0,"unresolved independent OFF allowance")
    else:
        need(args.on is not None,"provide --on arm")
        res=certify(args.path,args.on,args.dt,args.pushes,args.ranks,args.stride,
                    args.eta,args.cap,args.species,args.passes)
    print(json.dumps(res,indent=2))
