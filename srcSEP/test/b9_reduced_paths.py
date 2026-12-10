"""Four-marker independent SI replay for the owner-approved stationary B9 slab."""
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

PHYSICS = Path(__file__).resolve().parents[1] / "validation/physics"
sys.path.insert(0, str(PHYSICS))
from b9_reduced_campaign_sizing import stationary_chain
from b11_frozen_shadow import key_state

FIXTURE = PHYSICS / "b9_reduced_fixture.json"
FIXTURE_SHA = "fa9c2e21a391428fb4b546a61863f0793c41b6da5944bea60b8e17f38c1d356b"
MASK = 2**64-1
GOLDEN = 0x9e3779b97f4a7c15
EPS = np.finfo(float).eps


@lru_cache(None)
def fixture():
    raw = FIXTURE.read_bytes()
    if hashlib.sha256(raw).hexdigest() != FIXTURE_SHA:
        raise ValueError("unrecognized B9 reduced fixture")
    return json.loads(raw)


@lru_cache(None)
def chain():
    return stationary_chain()


@lru_cache(None)
def plasma():
    base=json.loads((PHYSICS/"b6_legacy_fixture.json").read_text())
    species=json.loads((PHYSICS/"b6_legacy_slab_fixture.json").read_text())["physical_proton"]
    field=float(base["cell"]["field_t"])
    mass=float(species["mass_kg"])
    mu0=float(base["constants_si"]["mu0_h_per_m"])
    c=float(base["constants_si"]["c_m_per_s"])
    return field/math.sqrt(mu0*mass*float(base["cell"]["number_density_per_m3"])),c,mass


def draw(word):
    # SplitMix64 in integer arithmetic. A zero mantissa consumes its word.
    # The open uniform is an exact binary fraction, also at either extreme.
    while True:
        word = (word + GOLDEN) & MASK
        z = (word + GOLDEN) & MASK
        z = ((z ^ (z >> 30)) * 0xbf58476d1ce4e5b9) & MASK
        z = ((z ^ (z >> 27)) * 0x94d049bb133111eb) & MASK
        mantissa = (z ^ (z >> 31)) >> 11
        if mantissa:
            return word, mantissa * 2.**-53


def link_radius(value):
    # Common per-link binary64 allowance on this fixed slab. The smallest
    # node separation is 0.059 and active seed fraction exceeds 0.014.
    # An absolute node operand error of 4 eps costs at most 8 eps/0.059
    # per width. The conductance contains two widths and 1-face^2 >= 0.058.
    # 1024 eps covers these condition numbers, 24 owner publications and
    # the smooth within-bin integral. A forbidden link has exact zero radius.
    return abs(value)*1024*EPS


def rates_and_work(model, start, counts, live):
    n, bins, seed, slope, up, down, _ = chain()
    weight = fixture()["weight_by_storage"][model]
    link_work = slope*weight*np.diff(n)
    net = np.cumsum((start-counts)[:-1]) * link_work
    # The wave pays half the negative represented work. The number crossing
    # link j is the drop in population on nodes <=j relative to the start.
    owner = 1-net.sum()/2 if model == "integrated" else seed-net/2
    scale = (owner if model == "integrated" else owner/seed) if live else 1
    return np.r_[0., down*scale], np.r_[up*scale, 0.], link_work, net


def forecast(model, sign, live, key, wall=False):
    """Predict the marked paths before observing native owners or clocks.

    Rate errors perturb a holding time D/lambda by at most
    (dD+|t| dLambda)/(lambda-dLambda). Propagate these absolute radii across
    each interrupted wait. Refuse a radius that reaches either event-selection
    threshold. The two wall probes have a prescribed initial optical depth.
    """
    f = fixture()
    nodes, bins, seed, _, _, _, speed = chain()
    indices = [0, 0, 3, 3] if wall else [3 if sign=="growth" else 0]*4
    start = np.bincount(indices, minlength=4)
    words = list(map(int, key_state(key, np.array(f["particle_ids"], dtype=np.uint64))))
    identities = words.copy()
    depths = [f["wall_probe_initial_depth_lower_upper"][int(i==3)] if wall else 0. for i in indices]
    errors = [4*EPS*abs(d) for d in depths]
    positions = [10.5]*4
    cuts, events = [], []
    steps = 1 if wall else f["intervals"]
    for cut in range(steps+1):
        counts = np.bincount(indices, minlength=4)
        down, up, link_work, net = rates_and_work(model,start,counts,live)
        cuts.append(dict(nodes=indices.copy(), depths=depths.copy(), depth_error=errors.copy(),
                         words=words.copy(), positions=positions.copy(), work=float(sum(net)),
                         net=net.tolist(), hazards=(down+up).tolist()))
        if cut==steps:
            break
        for j in range(4):
            remaining, time_error = 100., 0.
            while remaining>0:
                node=indices[j]
                hazard=down[node]+up[node]
                rate_error=link_radius(hazard)
                if depths[j]==0:
                    words[j],u=draw(words[j])
                    depths[j]=-math.log(u)
                    errors[j]=4*EPS*(1+depths[j])
                wait=depths[j]/hazard
                wait_error=(errors[j]+wait*rate_error)/(hazard-rate_error)+4*EPS*wait
                if abs(wait-remaining)<=wait_error+time_error:
                    raise ArithmeticError("indeterminate event at batch deadline")
                stay=min(wait,remaining)
                # The native velocity uses the inverse boost in branch coordinates.
                # Its sign along the line is applied by the caller.
                va,c,_=plasma()
                positions[j]+=stay*(speed*nodes[node]+va)/(1+va*speed*nodes[node]/c**2)/2e10
                if wait>remaining:
                    depths[j]-=remaining*hazard
                    errors[j]+=remaining*rate_error+time_error*(hazard+rate_error)+8*EPS*(1+remaining*hazard)
                    if depths[j]<=errors[j]:
                        raise ArithmeticError("uncertified residual optical depth")
                    break
                if wait<=wait_error or remaining-wait==remaining:
                    raise ArithmeticError("uncertified positive clock decrement")
                remaining-=wait
                time_error+=wait_error+4*EPS*100
                depths[j]=errors[j]=0.
                words[j],u=draw(words[j])
                # At a reflecting wall an open uniform always picks the sole
                # allowed mark. Interior decisions must clear their radii.
                if down[node] and up[node] and abs(u*hazard-down[node])<=u*rate_error+link_radius(down[node]):
                    raise ArithmeticError("uncertified direction draw")
                right=u*hazard>=down[node]
                dest=node+(1 if right else -1)
                link=min(node,dest)
                if not 0<=dest<=3:
                    raise ArithmeticError("replay crossed a resonance wall")
                payment=float(link_work[link])*(-.5 if right else .5)
                events.append(dict(cut=cut+1,marker=j,node=node,to=dest,bin=int(bins[link]),
                                   t=100-remaining,terr=time_error,left=down[node],right=up[node],payment=payment))
                indices[j]=dest
    return dict(identities=identities,cuts=cuts,events=events)
