"""Stream and audit native B11 full-window depth records on their build host."""

from collections import defaultdict
import math
import struct

import numpy as np

from b11_conditional_replay import shell_chain


MAGIC = b"srcsep-b11-clock-window-v1\n"


def cuts(stream, count, steps):
    """Decode exactly one complete committed state per host cut.

    The process-local artifact uses the producing host's uint64, uint16
    and binary64 encodings. A partial last record is a failed read, even if
    earlier committed cuts can still be viewed for refusal forensics.
    """
    if stream.readline() != MAGIC:
        raise ValueError("wrong B11 clock window schema")
    previous_generation = 0
    for index in range(steps+1):
        head = stream.read(24)
        states = stream.read(2*count)
        depths = stream.read(8*count)
        if (len(head),len(states),len(depths)) != (24,2*count,8*count):
            raise ValueError("truncated B11 clock cut")
        cut, generation, markers = struct.unpack("=QQQ",head)
        residual = np.frombuffer(depths,dtype="=f8")
        if (cut!=index or markers!=count or generation==0 or generation<previous_generation or
                not np.isfinite(residual).all() or (residual<0).any() or (index==0 and residual.any())):
            raise ValueError("invalid B11 cut identity, generation or depth")
        previous_generation = generation
        yield np.frombuffer(states,dtype="=u2"),residual
    if stream.read(1):
        raise ValueError("unexpected B11 cuts after the declared exposure")


def audit_window(stream, initial, final, ledger, wave_rows, deck, grid, shape, dt, frozen):
    """Independently telescope realized bin work and integrate conditional work.

    For every link j the signed plasma-frame work is
    w gamma_A v_A p' times the change in the pitch primitive for bin j.
    Rates read only the interval's committed magnetic energy. The first
    residence time uses each marker's recorded carried depth.
    """
    count = len(initial)
    if set(initial)!=set(range(90010,90010+count)) or final.keys()!=initial.keys():
        raise ValueError("clock window marker cohort differs from orbit readback")
    steps = len(ledger)
    edges, integrals = grid(deck,128,32)
    before, after = (np.zeros((steps,128)) for _ in range(2))
    seen = set()
    for row in wave_rows:
        i,j = int(row["interval"]),int(row["bin"])
        if (i,j) in seen or not (0<=i<steps and 0<=j<128):
            raise ValueError("duplicate or out-of-range wave owner")
        seen.add((i,j))
        before[i,j],after[i,j] = float(row["magnetic_j_before"]),float(row["magnetic_j_after"])
    if (not np.isfinite(before).all() or not np.isfinite(after).all() or
            np.any(before<0) or np.any(after<0) or not np.array_equal(before[1:],after[:-1]) or
            len(seen)!=steps*np.count_nonzero(integrals) or
            (frozen and not np.array_equal(before,after))):
        raise ValueError("clock window magnetic history differs from declared owner")
    states = cuts(stream,count,steps)
    incoming,depth = next(states)
    groups = defaultdict(list)
    for identity,row in sorted(initial.items()):
        groups[row["primed_momentum"]].append(identity)
    meshes = []
    for p,ids in groups.items():
        markers = np.array(ids)-90010
        pitch_by_node = {}
        for node,identity in zip(incoming[markers],ids):
            row = initial[identity]
            pitch = row["pitch"]
            if node in pitch_by_node and pitch_by_node[node]!=pitch:
                raise ValueError("one initial node has multiple pitches")
            pitch_by_node[node] = pitch
        nodes = sorted(pitch_by_node)
        pitch = np.array([pitch_by_node[node] for node in nodes])
        remap = np.full(int(nodes[-1])+1,-1)
        remap[nodes] = np.arange(len(nodes))
        weight = np.array([initial[identity]["weight"] for identity in ids])
        end_pitch = np.array([final[identity]["pitch"] for identity in ids])
        if any(final[identity]["primed_momentum"]!=p or
               final[identity]["weight"]!=old for identity,old in zip(ids,weight)):
            raise ValueError("clock window changed primed momentum or represented count")
        meshes.append((p,markers,pitch,remap,weight,end_pitch,nodes))

    history = []
    for step,(exiting,new_depth) in enumerate(states):
        actual,conditional = np.zeros(128),np.zeros(128)
        for p,markers,pitch,remap,weight,end_pitch,nodes in meshes:
            i,j = incoming[markers],exiting[markers]
            if i.max()>=len(remap) or j.max()>=len(remap) or (remap[i]<0).any() or (remap[j]<0).any():
                raise ValueError("clock cut contains an unknown pitch index")
            i,j = remap[i],remap[j]
            chain,psi,links = shell_chain(deck,edges,integrals,p,pitch,before[step],shape)
            if any(link and r-l!=1 for link,l,r in zip(links,nodes,nodes[1:])):
                raise ValueError("initial readback omits a reachable pitch node")
            component = np.r_[0,np.cumsum(~links)]
            if np.any(component[i]!=component[j]):
                raise ArithmeticError("trajectory crossed a zero-flux wall")
            if step==steps-1 and not np.array_equal(pitch[j],end_pitch):
                raise ArithmeticError("final indices disagree with individual pitch readback")
            expected = chain.weighted_change(i,depth[markers],dt,psi,weight)
            current = np.bincount(j,weight,minlength=len(pitch))-np.bincount(i,weight,minlength=len(pitch))
            actual += current @ psi
            conditional += expected
        raw = float(ledger[step]["particle_change_total_j"])
        if not math.isfinite(raw) or abs(raw-actual.sum())>3e-14:
            raise ArithmeticError("clock window work differs from native transaction")
        if not frozen and np.max(abs(actual+2*(after[step]-before[step])))>3e-14:
            raise ArithmeticError("clock window work differs from resolved bin payments")
        history.append({"cut":step+1,"work_j":raw,"conditional_work_j":float(conditional.sum()),
                        "residual_j":raw-float(conditional.sum()),
                        "work_by_bin_j":actual.tolist(),"conditional_by_bin_j":conditional.tolist()})
        incoming,depth = exiting,new_depth
    return history
