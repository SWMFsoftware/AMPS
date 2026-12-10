"""Independent frozen reference coupled to the native random keys for sizing."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np

from b11_benchmark_contract import digest
from b11_conditional_replay import shell_chain
from run_b11_legacy_benchmark import grid,native_particles,read_contract,shape


GAMMA = np.uint64(0x9e3779b97f4a7c15)


def mix(words):
    # Unsigned overflow is the specified SplitMix64 stream arithmetic.
    words = np.add(np.asarray(words,dtype=np.uint64),GAMMA)
    words = np.multiply(words^(words>>np.uint64(30)),np.uint64(0xbf58476d1ce4e5b9))
    words = np.multiply(words^(words>>np.uint64(27)),np.uint64(0x94d049bb133111eb))
    return words^(words>>np.uint64(31))


def key_state(campaign, ids):
    key = mix(0x534550524e474b59)
    for tag,value in enumerate((campaign,ids,8,0),1):
        key = mix(key^mix(tag)^mix(value))
    return key


def draw_open(keys, markers):
    """Consume a native open-uniform mark for each selected particle."""
    mantissa = np.zeros(len(markers), dtype=np.uint64)
    unset = np.arange(len(markers))
    while len(unset):
        ids = markers[unset]
        keys[ids] += GAMMA
        mantissa[unset] = mix(keys[ids]) >> 11
        unset = unset[mantissa[unset] == 0]
    return mantissa.astype(float) * 2**-53


def simulate_frozen(chain, initial, keys, seconds):
    """Sample a constant host-time generator until the fixed physical cut.

    Frozen rates make the uninterrupted clock equivalent to carrying each
    residual optical depth through the native 100 s host boundaries. The
    independent generator and equilibrium mean never consult native rates.
    """
    state = initial.copy()
    key = keys.copy()
    lead = np.flatnonzero(chain.rate[state]>0)
    elapsed = np.zeros(len(state))

    for _ in range(200000):
        if not len(lead):
            return state
        elapsed[lead] += -np.log(draw_open(key, lead))/chain.rate[state[lead]]
        lead = lead[elapsed[lead]<=seconds]
        if not len(lead):
            return state
        direction = np.where(draw_open(key, lead)*chain.rate[state[lead]] >= chain.left[state[lead]],1,-1)
        state[lead] += direction
        lead = lead[chain.rate[state[lead]]>0]
    raise ArithmeticError("cannot finish independent frozen sample")


def predict(path, key, deck, seconds):
    orbit = native_particles(path,1)
    first,last = orbit[min(orbit)],orbit[max(orbit)]
    panels = defaultdict(list)
    for marker,row in sorted(first.items()):
        panels[row["primed_momentum"]].append(marker)
    expectation = 0.
    sampled = 0.
    disagreements = 0
    edges,integrals = grid(deck,128,32)
    waves = integrals/integrals.sum()
    for p,ids in panels.items():
        old = np.array([first[i]["pitch"] for i in ids])
        pitch,start = np.unique(old,return_inverse=True)
        w = np.array([first[i]["weight"] for i in ids])
        chain,psi,_ = shell_chain(deck,edges,integrals,p,pitch,waves,shape)
        work = psi.sum(axis=1)
        means = chain.weighted_change(start,np.zeros(len(start)),seconds,work[:,None],w)
        finish = simulate_frozen(chain,start,key_state(key,np.asarray(ids,dtype=np.uint64)),seconds)
        expectation += means[0]
        sampled += w @ (work[finish]-work[start])
        disagreements += np.count_nonzero(pitch[finish] != np.array([last[i]["pitch"] for i in ids]))
    return dict(shadow_j=float(sampled),shadow_expectation_j=float(expectation),
                unmatched_endpoints=int(disagreements),native_particles=len(first))


def evaluate(archive, output, jobs):
    manifest = archive/"evaluation.json"
    receipt = json.loads(manifest.read_text())
    completed = receipt["counts"]["60"]["completed_key_work_mj"]
    _,deck = read_contract()
    requests = [(sign,int(key),values[j]/1000,values[j+1]/1000)
                for key,values in completed.items() for j,sign in ((0,"growth"),(2,"damping"))]

    def case(item):
        sign,key,live,frozen = item
        path = archive/f"integrated:feedback-{sign}-frozen:b1:o1:mpi1:rep60:seed{key}"
        orbit = path/"report/B11N01/replicate-0"
        control = predict(orbit,key,deck,2400)
        centered = control["shadow_j"]-control["shadow_expectation_j"]
        return dict(control,sign=sign,seed=key,raw_live_j=live,raw_frozen_j=frozen,
                    adjusted_live_j=live-centered,adjusted_frozen_j=frozen-centered)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        rows = list(pool.map(case,requests))
    statistics = {}
    limit = [1.05e-3,1.04e-3]
    for i,sign in enumerate(("growth","damping")):
        selected = [row for row in rows if row["sign"]==sign]
        names = ("raw_live_j","raw_frozen_j","adjusted_live_j","adjusted_frozen_j")
        values = np.array([[row[name] for name in names] for row in selected])
        # Add 0.20 mJ to both native arms. The independently constructed
        # shadow stays fixed, so the offending common offset survives.
        bias = 0.00020
        biased = values.copy()
        biased[:,:2] += bias
        shadow = values[:,0]-values[:,2]
        biased[:,2:] = biased[:,:2]-shadow[:,None]
        shift = (biased-values).mean(axis=0)
        np.testing.assert_allclose(shift,bias,rtol=0,atol=1e-16)
        statistics[sign] = dict(zip(names,np.std(values,axis=0,ddof=1).tolist()))
        statistics[sign].update(optimistic_arm_sd_limit_j=limit[i],common_offset_j=bias,
                                detected_offset_j=shift.tolist())
    output.write_text(json.dumps(dict(scope="archived sizing only, fixed beta=1",
                                     archive_sha256=digest(manifest),rows=rows,statistics=statistics),
                                indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--jobs",type=int,default=4)
    args=parser.parse_args()
    evaluate(args.archive,args.output,args.jobs)
