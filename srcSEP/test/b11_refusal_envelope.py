"""Conservative development bound on first wave-budget refusal."""

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from b11_benchmark_contract import digest
from b11_conditional_replay import maximum_withdrawal_j, shell_chain
from run_b11_legacy_benchmark import grid,native_particles,read_contract,shape


def component_exponent(weights, count, left, right, increment, scale):
    """Upper bound the exponential generator row for one connected pitch block."""
    # Wave power in the target owner ranges from zero to its maximum.
    # The exponential intensity is linear in that owner, even when its
    # signed sum of incoming and outgoing terms is negative.
    change = (scale/2)*weights[:,None]*increment
    terms = np.pad(np.expm1(-change),((0,0),(1,0)))*left
    terms += np.pad(np.expm1(change),((0,0),(0,1)))*right
    return float(count @ np.maximum(0.,np.max(terms,axis=1)))


def bound_owner(seed, duration, blocks):
    # Stop at the first refusal. Until then each live bin has a
    # trajectory-independent upper energy from telescoping wave payment.
    # An exponential supermartingale bounds *any* prior crossing of seed
    # by accumulated withdrawal. This includes a refused provisional
    # batch and requires no assumption about the distribution at a cut.
    maximum_jump = max((max(w)*max(abs(dx))/2 for w,_,_,_,dx in blocks),default=0.)
    if maximum_jump==0:
        return 0.
    upper = min(1024.,20*seed/maximum_jump)

    def log_bound(z):
        return -z+duration*math.fsum(component_exponent(*block,z/seed) for block in blocks)

    # Every tested z defines a valid bound, so numerical minimizer
    # failure can only leave a weaker trial value. Keep zero as a
    # fallback and an explicit conservative arithmetic cushion.
    fit = minimize_scalar(log_bound,bounds=(0.,upper),method="bounded")
    return min(1.,math.exp(min(0.,float(fit.fun)+1e-10)))


def bound_case(initial,deck,integrated,seconds):
    edges,integrals = grid(deck,128,32)
    fractions = integrals/integrals.sum()
    seed = np.array([1.]) if integrated else fractions
    by_speed = defaultdict(list)
    for row in initial.values():
        by_speed[row["primed_momentum"]].append((row["pitch"],row["weight"]))
    upper = seed.copy()
    withdrawal = np.zeros(len(seed))
    local = []
    for p,rows in by_speed.items():
        pitch,incoming = np.unique([mu for mu,_ in rows],return_inverse=True)
        weight = np.array([w for _,w in rows])
        _,psi,links = shell_chain(deck,edges,integrals,p,pitch,fractions,shape)
        work = psi.sum(axis=1)[:,None] if integrated else psi
        upper += maximum_withdrawal_j(incoming,weight,-work,links)
        withdrawal += maximum_withdrawal_j(incoming,weight,work,links)
        local.append((p,pitch,incoming,weight,work,links))

    # Bound continuous accumulated work up to the first refused host
    # batch. The sums use represented marker multiplicities, not plasma
    # densities. At a fixed representative count weights are immutable.
    blocks = [[] for _ in seed]
    for p,pitch,incoming,weight,work,links in local:
        wave = fractions*upper[0] if integrated else upper
        chain,_,_ = shell_chain(deck,edges,integrals,p,pitch,wave,shape)
        boundaries = np.r_[0,np.flatnonzero(~links)+1,len(pitch)]
        for lo,hi in zip(boundaries[:-1],boundaries[1:]):
            if hi-lo<2:
                continue
            count_weight,count = np.unique(weight[(incoming>=lo)&(incoming<hi)],return_counts=True)
            difference = np.diff(work[lo:hi],axis=0)
            for owner in np.flatnonzero(np.any(difference!=0,axis=0)):
                if withdrawal[owner]<=seed[owner]:
                    continue
                inc = difference[:,owner]
                # Rates for jumps into a different owner have zero
                # increment in this moment, so their factor is exp(0)-1.
                blocks[owner].append((count_weight,count,chain.left[lo:hi],chain.right[lo:hi],inc))
    estimates = [0. if w<=e else bound_owner(e,seconds,b) for e,w,b in zip(seed,withdrawal,blocks)]
    return dict(owner_upper_energy_j=upper.tolist(),all_path_withdrawal_j=withdrawal.tolist(),
                initial_owner_energy_j=seed.tolist(),owner_probability_upper=estimates,
                union_probability_upper=min(1.,sum(estimates)))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--integrated",required=True,nargs=2,type=Path)
    parser.add_argument("--resolved",required=True,nargs=2,type=Path)
    args = parser.parse_args()
    _,deck = read_contract()
    result = {}
    for kind,files in (("integrated",args.integrated),("resolved",args.resolved)):
        for sign,folder in zip(("growth","damping"),files):
            native = native_particles(folder,1)
            result[f"{kind}:{sign}"] = bound_case(native[0],deck,kind=="integrated",2400)
            result[f"{kind}:{sign}"]["initial_and_final_sha256"] = digest(folder/"b11-particles-0.csv")
    args.output.write_text(json.dumps(dict(scope="development bound using four forward preparations",
                                           results=result),indent=2,allow_nan=False)+"\n")
