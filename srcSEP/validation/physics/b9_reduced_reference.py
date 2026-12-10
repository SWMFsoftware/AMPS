"""Independent SI seed and finite-occupancy calculations for the B9 stationary slab."""
from functools import lru_cache
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad

HERE=Path(__file__).resolve().parent


@lru_cache(None)
def seed_vector():
    """Integrate physical S(k) dk on the native full-width log cells [m^-1].

    S=(1+(ell k)^2)^(-5/6). Off-support bins are exactly zero. Setting the
    integral of the normalized spectrum to one gives a 1 J magnetic seed.
    """
    base=json.loads((HERE/"b6_legacy_fixture.json").read_text())
    slab=json.loads((HERE/"b6_legacy_slab_fixture.json").read_text())
    lo,hi=map(float,slab["band_per_m"])
    length=float(slab["bendover_m"])
    grid=base["legacy_grid"]
    k0=float(grid["min_k_per_m"])
    step=math.log(float(grid["max_k_per_m"])/k0)/(grid["centers"]-1)
    edges=k0*np.exp((np.arange(grid["centers"]+1)-.5)*step)
    shape=lambda k:(1+(length*k)**2)**(-5/6)
    whole=quad(shape,lo,hi,epsabs=1e-22)[0]
    return np.array([quad(shape,max(lo,a),min(hi,b),epsabs=1e-23)[0]/whole
                     if max(lo,a)<min(hi,b) else 0. for a,b in zip(edges,edges[1:])])


def certify_seed():
    """Enclose the independently integrated seed on every physical bin.

    With k=m+h*t, -1<=t<=1, expand (1+A*t+B*t²)^(-5/6).
    |A|+|B|<0.12 on these clipped log bins. Term n is a polynomial of
    degree 2n with coefficient magnitude <=1. The geometric tail bounds
    the integral. A positive, normalized 16-point Gauss rule integrates
    the terms through n=15 exactly and has the same tail bound. This
    limits the production quadrature error independently of SciPy.
    """
    import mpmath as mp
    iv=mp.iv
    iv.dps=42
    power=iv.mpf(-5)/6
    lo,hi=iv.mpf("2e-8"),iv.mpf("8e-7")
    step=iv.log(iv.mpf(10)**6)/127
    edges=[iv.mpf("1e-8")*iv.exp((iv.mpf(j)-iv.mpf(".5"))*step) for j in range(129)]
    areas=[]
    largest_tail=0.
    for j in range(128):
        l,h=max(lo,edges[j]),min(hi,edges[j+1])
        if h<=l:
            areas.append(iv.mpf(0))
            continue
        m=(h+l)*5000000
        d=(h-l)*5000000
        a,b=2*m*d/(1+m*m),d*d/(1+m*m)
        r=a+b
        if not r<iv.mpf(".12"):
            raise ArithmeticError("shape expansion outside certified domain")
        coeff,value=iv.mpf(1),iv.mpf(1)
        for n in range(1,26):
            coeff*= (power-(n-1))/n
            # Mean t^l on [-1,1] is zero for odd l and 1/(l+1) for even l.
            value+=coeff*sum(math.comb(n,i)*a**(n-i)*b**i/(n+i+1)
                             for i in range(n+1) if (n+i)%2==0)
        tail=r**26/(1-r)
        areas.append((h-l)*(1+m*m)**power*(value+iv.mpf([-1,1])*tail))
        largest_tail=max(largest_tail,float((2*r**16/((1-r)*value)).b))
    normalized=[v/sum(areas) for v in areas]
    relative=0.
    for x,v in zip(seed_vector(),normalized):
        if x==0 and v==0:
            continue
        relative=max(relative,float(abs(iv.mpf(float(x))/v-1).b))
    # The quadrature construction includes binary64 input edges in the
    # native kernel; the per-link comparison separately charges their
    # operand rounding, including division by the shortest dual width.
    if relative+largest_tail>128*np.finfo(float).eps:
        raise ArithmeticError("unresolved independent seed normalization")
    return dict(seed_relative_bound=relative,gauss_relative_tail=largest_tail)


def expected_work(model,sign,live,step,method,export=None):
    """Enclose arm work for the 35-state staged occupancy process in SI.

    For one particle a perturbation in the rates gives an l1 row error
    <= h ||dQ||_infinity by Duhamel and stochastic contraction. Four
    independent endpoint laws contribute at most four such row errors.
    The count convolution merges at most 256 nonnegative labelled terms,
    each with four factors. At most 24 (96 for refinement) stochastic
    updates amplify row error additively. Terminal work is a bounded
    linear functional. Carry subtraction, summation and payment errors.
    """
    import itertools
    from collections import defaultdict
    from b9_occupancy_reference import bounded_transition, class_endpoints
    from b9_reduced_paths import rates_and_work, link_radius
    states=[n for n in itertools.product(range(5),repeat=4) if sum(n)==4]
    start=(0,0,0,4) if sign=="growth" else (4,0,0,0)
    initial=np.array(start)
    kernel=[]
    deposits=[]
    row_error=0.
    eps=np.finfo(float).eps
    for state in states:
        dl,dr,pay,net=rates_and_work(model,initial,np.array(state),live)
        if export is not None:
            dl=np.array([export[state,j,0][0] for j in range(4)])
            dr=np.array([export[state,j,1][0] for j in range(4)])
            # The total work is independent of the current owner. Integrate
            # each directed edge's actual debit, using the direction of net
            # crossing from the prepared wall. Both directions were audited.
            crossings=np.cumsum((initial-np.array(state))[:-1])
            net=np.array([abs(crossings[k])*(-2)*export[state,k if crossings[k]>=0 else k+1,
                          int(crossings[k]>=0)][1] for k in range(3)])
        single,rad=bounded_transition(dl,dr,step,method)
        dest=class_endpoints(state,single)
        kernel.append([dest.get(n,0.) for n in states])
        deposits.append(sum(net))
        # On each marker a given link alternates orientation, so opposite
        # per-link payments exactly cancel in scratch. Only four net
        # debits per link are reduced. 24 (or 96) binary64 publications
        # perturb the bounded positive owners. Admit extra roundoff in
        # this time-dependent input in addition to the static rate radius.
        rho=link_radius(max(dl+dr))+8*(2400//step)*eps*max(dl+dr)
        row_error=max(row_error,4*(rad+2*step*rho)+1024*eps)
    probabilities=np.eye(1,len(states),states.index(start))[0]
    kernel=np.asarray(kernel)
    work=np.asarray(deposits)
    answers={}
    for cut in range(step,2401,step):
        probabilities=probabilities@kernel
        radius=(cut//step)*(row_error+128*eps)
        if abs(sum(probabilities)-1)>radius or min(probabilities)<0:
            raise ArithmeticError("occupancy mass or positivity failed")
        if cut in (step,1200,2400):
            w=float(probabilities@work)
            # Probability errors multiply the largest absolute accessible
            # terminal work, including both signs for a perturbed kernel.
            rad=(radius+link_radius(1.)+128*eps)*max(abs(work))
            answers[cut]=(w,float(np.nextafter(rad,np.inf)))
    return answers


def table_from_csv(path):
    import csv
    with Path(path).open() as f:
        rows=list(csv.DictReader(f))
    return {(tuple(int(r[f"n{i}"]) for i in range(4)),int(r["node"]),int(r["right"])):
            (float(r["rate_per_s"]),float(r["magnetic_j"])) for r in rows}


def certify(pilot):
    """Compare independent and native-exported generators on every preparation."""
    from b9_reduced_paths import fixture,link_radius
    from run_b9_reduced import cases,name,audit_table,check,rank_dir
    import itertools
    result=dict(seed=certify_seed(),arms={},contrasts={},refinement={})
    for model,branch,sign in itertools.product(("integrated","resolved"),(1,-1),("growth","damping")):
        prefix=f"{model}/b{branch}/{sign}"
        evaluated={}
        for live in (False,True):
            case=(model,branch,sign,live,fixture()["pilot_first_key_by_direction"][str(branch)],1)
            path=Path(pilot)/name("pilot",case)/"report/B11N01/replicate-0/b9-reduced-links-0.csv"
            audit_table(path,case)
            table=table_from_csv(path)
            actual=expected_work(model,sign,live,100,"taylor",table)
            oracle=expected_work(model,sign,live,100,"uniformization")
            evaluated[live]=(actual,oracle)
            result["arms"][prefix+("/live" if live else "/frozen")]=dict(exported=actual,independent=oracle)
        for t in (1200,2400):
            deltas=[]
            for route in range(2):
                (x,rx),(y,ry)=evaluated[True][route][t],evaluated[False][route][t]
                deltas.append((x-y,rx+ry+link_radius(abs(x)+abs(y))))
            check(all(d+rad<0 for d,rad in deltas),"feedback sign enclosure reaches zero")
            margin=-(deltas[1][0]+deltas[1][1])/4
            result["contrasts"][prefix+f"/{t}"]=dict(exported=deltas[0],independent=deltas[1],margin_j=margin)
            for actual,oracle in evaluated.values():
                for cut in (100,t):
                    x,rx=actual[cut]
                    y,ry=oracle[cut]
                    check(rx+ry<margin/4 and abs(x-y)+rx+ry<margin,"work enclosure exceeds allocation")
                    if cut==100:
                        check(abs(x-y)<=rx+ry,"independent first-batch means disagree")
        if branch==1:
            for step in (50,25):
                result["refinement"][prefix+f"/{step}"]={
                    arm:expected_work(model,sign,arm=="live",step,"uniformization")
                    for arm in ("live","frozen")}
    return result
