#!/usr/bin/env python3
"""Pre-score FWE27 tree, pooling and independent marginal/SE review.

This is deterministic. It reads only the SI preparation and reference tree,
never an engine trajectory. The no-collision probability provides a separate
test of ordering and plasma time without assembling a tree or using AMPS.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import mpmath as mp
import a5_continuum_chronology_reference as tree

DIR = Path(__file__).resolve().parent
ROOT = DIR.parents[1]
N = 65536
BRANCHES = ("plus", "minus")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def binomial_tail(n, p, count, direction):
    """Sum one binomial rejection tail with decreasing probabilities.

    Start at the *nearest excluded* integer. On either side the ratio of
    successive probabilities is below one and decreases thereafter. Stop
    when the unsummed geometric upper bound is less than 1e-40 of the sum.
    """
    if count < 0 or count > n:
        return mp.mpf(0)
    if count == n and direction < 0 or count == 0 and direction > 0:
        return mp.mpf(1)
    likelihood = mp.exp(mp.loggamma(n+1)-mp.loggamma(count+1)-mp.loggamma(n-count+1)
                        + count*mp.log(p)+(n-count)*mp.log1p(-p))
    value = likelihood
    while (count > 0 if direction < 0 else count < n):
        ratio = (mp.mpf(count)/(n-count+1)*(1-p)/p if direction < 0
                 else mp.mpf(n-count)/(count+1)*p/(1-p))
        if ratio < 1 and likelihood*ratio/(1-ratio) < value*mp.mpf("1e-40"):
            break
        likelihood *= ratio
        value += likelihood
        count += direction
    return value


def no_event(source, constants, cuts, scheme):
    """P(no collisions)=exp(-sum lambda_j dt) on the deterministic orbit.

    For symmetric pitch targets z±h the beta drift terms cancel in their
    rate sum. In one branch lambda=2 W A0(1-z²)/(h² |z| J), with
    J=Gamma E p'/c². The exact material maps scale transverse momentum
    and W by exp(-H tau), keep parallel momentum fixed, and update the
    prescribed expanding plasma at the specified coefficient time.
    """
    m,q,c,v0,volume,mu0=(mp.mpf(constants[k]) for k in
        ("mass_kg","charge_C","light_m_s","alfven0_m_s","volume0_m3","permeability_H_m"))
    h,H,T=(mp.mpf(source[k]) for k in ("pitch_step","expansion_per_s","horizon_s"))
    low,high=map(mp.mpf,source["k_edges_per_m"])
    dt=T/cuts
    depth=mp.mpf(0)
    previous=None
    for i in range(cuts):
        t_material=(i+(0 if scheme=="K14" else mp.mpf(".5")))*dt
        t_collision=(i+(0 if scheme in ("K10","K14") else mp.mpf(".5")))*dt
        scale=mp.exp(-H*t_material)
        va=v0*mp.exp(-H*t_collision)
        gamma=1/mp.sqrt(1-(va/c)**2)
        coef=mp.pi*mu0*q*q/(volume*mp.exp(2*H*t_collision)*(high-low))
        total=mp.mpf(0)
        for a,b in source["initial_p_parallel_perp_kg_m_s"]:
            pp,pq=mp.mpf(a),mp.mpf(b)*scale
            e=mp.sqrt((m*c*c)**2+c*c*(pp*pp+pq*pq))
            for side,start in zip((1,-1),source["initial_plus_minus_magnetic_J"]):
                parallel=gamma*(pp-side*va*e/c**2)
                pw=mp.sqrt(pq*pq+parallel*parallel)
                z=parallel/pw
                require(0<z<1, "unscattered pitch outside G4 domain")
                total+=2*mp.mpf(start)*scale*coef*(1-z*z)/(h*h*z*(gamma*e*pw/c**2))
        depth += dt*(previous if scheme=="K8" and previous is not None else total)
        previous=total
    return float(mp.exp(-depth))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    deck_path=DIR/"a5_g4_fixture.json"
    target_path=DIR/"a5_g4_statistics_candidate.json"
    producer=DIR/"derive_a5_g4_reference.py"
    deck=json.loads(deck_path.read_text())
    target=json.loads(target_path.read_text())
    paths=[deck_path,target_path,producer,Path(tree.__file__).resolve(),Path(__file__).resolve()]
    require(target["inputs_sha256"]==sha(deck_path) and target["deriving_script_sha256"]==sha(producer)
        and target["independent_tree_sha256"]==sha(paths[3]) and target["replicas"]==N,
        "stale candidate parents or replica count")
    require(set(target["cases"])=={f"{n}/K{k}" for n in ("G4","G4-2") for k in (2,4)}, "case membership")
    lines=[]
    record={"replicas":N,"cases":{},"source_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths}}
    mp.mp.dps=55
    for index,(name,k) in enumerate((("G4",2),("G4",4),("G4-2",2),("G4-2",4))):
        key=f"{name}/K{k}"
        case=target["cases"][key]
        source=deck["fixtures"][name]
        # Re-derive the unpooled joint cells from the published continuous-
        # time generator. This also recovers exact n marginals hidden inside
        # the original rare-class-plus-overflow pool.
        machine=tree.G4() if name=="G4" else tree.G4Pair()
        initial=tuple(tuple(p) for p in source["initial_p_parallel_perp_kg_m_s"])
        require(machine.x0==initial[0] and machine.H==source["expansion_per_s"]
                and machine.horizon==source["horizon_s"] and machine.depth==source["depth"]
                and machine.h==source["pitch_step"] and [machine.k_lo,machine.k_hi]==source["k_edges_per_m"]
                and [machine.w0[1],machine.w0[-1]]==source["initial_plus_minus_magnetic_J"]
                and (name=="G4" or machine.pair0==initial), "tree preparation differs from serialized deck")
        law,overflow,raw=machine.run(k) if name=="G4" else machine.run_pair(k)
        depth=case["tree_depth"]
        require(depth==source["depth"] and overflow==case["overflow_probability"], "retained tree depth")
        require(set(law)=={(n,j) for n in range(depth+1) for j in range(n+1)}, "joint triangular support")
        marginals=[math.fsum(law[n,j] for j in range(n+1)) for n in range(depth+1)]+[overflow]
        require(abs(sum(marginals)-1)<2e-13,"marginal total")
        lines.append(f"case {index} {depth}")
        for n,probability in enumerate(marginals):
            lines.append(f"marginal {index} {n} {probability:.17g}")
        checked=[]; total_tail=0
        for slot,row in enumerate(case["classes"]):
            members=[tuple(x) for x in row["member_counts"]]
            pooled=row["id"]=="pooled"
            require(pooled==(slot==len(case["classes"])-1), "pooled class order")
            if pooled:
                require(all(N*law[x]<25 for x in members),"large class incorrectly pooled")
                probability=math.fsum([overflow,*[law[x] for x in members]])
            else:
                require(len(members)==1 and N*law[members[0]]>=25,"rare class independently scored")
                probability=law[members[0]]
            require(probability==row["probability"], "tree class probability changed")
            pp=mp.mpf(probability)
            sd=mp.sqrt(N*pp*(1-pp))
            low,high=int(mp.ceil(N*pp-6*sd)),int(mp.floor(N*pp+6*sd))
            tail=float(binomial_tail(N,pp,low-1,-1)+binomial_tail(N,pp,high+1,1))
            require([low,high]==row["accepted_count_inclusive"] and
                    math.isclose(tail,row["exact_binomial_false_fail"],rel_tol=1e-9),
                    "independent binomial acceptance/tail check")
            total_tail+=tail
            lines.append(f"class {index} {slot} {row['id']} {probability:.17g} {low} {high}")
            for n,j in members:
                lines.append(f"map {index} {n} {j} {slot}")
            checked.extend(members)
        require(len(checked)==len(set(checked))==len(law) and set(checked)==set(law),"pooled support partition")
        require(math.isclose(total_tail,case["class_bonferroni_upper_bound"],rel_tol=1e-9),"family tail")
        for b,branch in enumerate(BRANCHES):
            moment=case["truncated_magnetic_moments"][branch]
            x,y=moment["E_Y_J"],moment["E_Y2_J2"]
            require(x==float(raw[b]) and y==float(raw[-2+b]) and y>x*x>0,"truncated moments")
            se=mp.sqrt((mp.mpf(y)-mp.mpf(x)**2)/N)
            require(math.isclose(float(se),moment["standard_error_J"],rel_tol=1e-12) and
                    x/(1-overflow)==moment["conditional_mean_J"],"moment SE/conditioning")
            lines.append(f"moment {index} {b} {x:.17g} {y:.17g} {moment['standard_error_J']:.17g}")
        p0={scheme:no_event(source,deck["constants"],k,scheme) for scheme in ("nominal","K8","K10","K14")}
        require(abs(p0["nominal"]-law[0,0])<5e-14,"no-collision hazard disagrees with exact tree")
        se=math.sqrt(p0["nominal"]*(1-p0["nominal"])/N)
        z={s:abs(y-p0["nominal"])/se for s,y in p0.items() if s!="nominal"}
        require(all(v>6 for v in z.values()), "planned class control under resolution")
        record["cases"][key]={"tree_depth":depth,"joint_classes":len(case["classes"]),"moments":2,
                             "tail_bonferroni":total_tail,"no_event_p":p0,"no_event_control_abs_z":z,
                             "max_nominal_p0_difference":abs(p0["nominal"]-law[0,0])}
        print(key,"independent class, moment and no-event law checks PASS",flush=True)
    record["classes"]=sum(row["joint_classes"] for row in record["cases"].values())
    record["moments"]=sum(row["moments"] for row in record["cases"].values())
    require((record["classes"],record["moments"])==(82,8),"family cardinality")
    normal=float(8*mp.erfc(6/mp.sqrt(2)))
    require(math.isclose(normal,target["normal_approximation_eight_moment_tails"],rel_tol=1e-14),
            "normal approximation for eight moment coordinates")
    record["combined_tail_estimate"]=normal+sum(row["tail_bonferroni"] for row in record["cases"].values())
    audit=args.output/"fwe27-tree-review.json"
    audit.write_text(json.dumps(record,indent=2,sort_keys=True,allow_nan=False)+"\n")
    parents=dict(record["source_sha256"])
    parents["validation/physics/a5_reference/fwe27-tree-review.json"]=sha(audit)
    limits=args.output/"FWE27.limits"
    limits.write_text("".join(f"sha256 {n} {h}\n" for n,h in sorted(parents.items()))+"\n".join(lines)+"\n")
    print("candidate FWE27.limits",sha(limits))

if __name__=="__main__":
    main()
