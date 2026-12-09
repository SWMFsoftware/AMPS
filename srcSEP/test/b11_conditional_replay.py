"""Independent host-time birth-death replay for the stationary B11 shell."""

from collections import defaultdict
import csv
import math

import numpy as np
from scipy.linalg import eigh_tridiagonal


class FrozenChain:
    """Propagate terminal observables in a reversible chain with reflecting walls.

    Width divided by the particle clock is the stationary measure. Conductance
    divided by that measure gives the departure hazard in inverse host seconds.
    Reuse one symmetric eigensystem per positive-conductance component, even
    for markers with distinct residual residence times.
    """

    def __init__(self, measure, conductance):
        measure, conductance = np.asarray(measure), np.asarray(conductance)
        if (measure.ndim != 1 or not len(measure) or conductance.shape != (len(measure)-1,)
                or not np.isfinite(measure).all() or not np.isfinite(conductance).all()
                or np.any(measure <= 0) or np.any(conductance < 0)):
            raise ValueError("invalid reversible chain")
        self.right = np.r_[conductance, 0]/measure
        self.left = np.r_[0, conductance]/measure
        self.rate = self.left + self.right
        self.blocks = []
        boundaries = np.r_[0, np.flatnonzero(conductance == 0)+1, len(measure)]
        for begin, end in zip(boundaries[:-1], boundaries[1:]):
            # An isolated state cannot change any terminal observable.
            if end-begin==1:
                continue
            block = slice(begin, end)
            root = np.sqrt(measure[block])
            offdiag = conductance[begin:end-1]/(root[:-1]*root[1:])
            theta, vectors = eigh_tridiagonal(-self.rate[block], offdiag, lapack_driver="stev")
            # Detailed balance gives exactly one zero eigenvalue in a
            # connected block. Verify its roundoff and retain the invariant.
            if abs(theta[-1]) > 64*np.finfo(float).eps*max(self.rate[block]):
                raise ArithmeticError("generator loses the stationary mode")
            theta[-1] = 0
            self.blocks.append((block, root, theta, vectors))

    def changes(self, state, depth, seconds, observable):
        """Return E[f(X_end) - f(X_start)] per marker and observable.

        A zero depth requests a fresh exponential. A positive depth pins the
        first wait. Scatter takes the mark when the wait equals the host cut.
        The following Markov evolution uses the remaining host time.
        """
        state, depth, observable = np.asarray(state), np.asarray(depth), np.asarray(observable)
        if (state.ndim != 1 or state.shape != depth.shape or state.dtype.kind not in "iu"
                or np.any(state < 0) or np.any(state >= len(self.rate)) or seconds < 0
                or not math.isfinite(seconds) or np.any(depth < 0) or not np.isfinite(depth).all()
                or observable.ndim != 2 or observable.shape[0] != len(self.rate)
                or not np.isfinite(observable).all()):
            raise ValueError("invalid carried clock or terminal observable")
        result = np.zeros((len(state), observable.shape[1]))
        for block, root, theta, vectors in self.blocks:
            # Subtract f at the actual departure node after applying the
            # first mark. expm1 resolves the remaining expectation even
            # when the time to the next host cut is close to zero.
            coefficients = vectors.T @ (root[:, None]*observable[block])

            def propagate(nodes, times):
                return ((vectors[nodes-block.start]/root[nodes-block.start, None]) *
                        np.expm1(times[:, None]*theta)) @ coefficients

            fresh = (state >= block.start) & (state < block.stop) & (depth == 0)
            result[fresh] = propagate(state[fresh], np.full(np.count_nonzero(fresh), seconds))
            indices = np.flatnonzero((state >= block.start) & (state < block.stop) &
                                     (depth > 0) & (self.rate[state] > 0))
            wait = depth[indices]/self.rate[state[indices]]
            fires = wait <= seconds
            indices, remaining = indices[fires], seconds-wait[fires]
            for rates, offset in ((self.left, -1), (self.right, 1)):
                departure = state[indices]
                moves = rates[departure] > 0
                selected, departure = indices[moves], departure[moves]
                destination = departure+offset
                result[selected] += (rates[departure]/self.rate[departure])[:, None]*(
                    observable[destination]-observable[departure]+propagate(destination, remaining[moves]))
        return result

    def weighted_change(self, state, depth, seconds, observable, weights):
        """Sum represented terminal increments without a marker × bin array.

        For a forced first mark, accumulate destination weights and the
        remaining-time eigenmode coefficients before evaluating each bin.
        This gives the same expectation as `changes` on a full host batch.
        """
        delta = np.zeros(observable.shape[1])
        for block, root, theta, vectors in self.blocks:
            nodes = np.arange(block.start, block.stop)
            in_block = (state >= block.start) & (state < block.stop)
            fresh = in_block & (depth == 0)
            charge = np.bincount(state[fresh]-block.start, weights[fresh], minlength=len(nodes))
            coeff = np.expm1(seconds*theta)*(vectors.T @ (charge/root))
            active = np.flatnonzero(in_block & (depth > 0) & (self.rate[state] > 0))
            wait = depth[active]/self.rate[state[active]]
            fires = wait <= seconds
            active, time = active[fires], seconds-wait[fires]
            first = np.zeros(len(nodes))
            for outgoing, shift in ((self.left,-1),(self.right,1)):
                has_mark = outgoing[state[active]] > 0
                subset = active[has_mark]
                start = state[subset]
                end = start+shift
                mark_weight = weights[subset]*outgoing[start]/self.rate[start]
                first += np.bincount(end-block.start,mark_weight,minlength=len(nodes))
                first -= np.bincount(start-block.start,mark_weight,minlength=len(nodes))
                coeff += mark_weight @ ((vectors[end-block.start]/root[end-block.start,None])*
                                        np.expm1(time[has_mark,None]*theta))
            delta += (first+root*(vectors @ coeff)) @ observable[block]
        return delta


def shell_chain(deck, edges, integrals, momentum, pitch, waves, shape):
    """Rebuild the slab generator and the bin-pitch primitives independently.

    Each link sees the signed shell's local spectral power in J/m³ per k.
    The potential psi_j sums pitch lengths of preceding links in bin j.
    Sum w gamma_A v_A p' Δpsi_j to get signed plasma-frame work in J.
    """
    pitch = np.asarray(pitch)
    h = np.diff(pitch)
    if np.any(h <= 0):
        raise ValueError("unordered pitch nodes")
    midpoint = (pitch[:-1]+pitch[1:])/2
    k = np.full_like(midpoint, np.inf)
    np.divide(deck.gamma_a*deck.charge*deck.field/momentum, abs(midpoint), out=k,
              where=midpoint!=0)
    valid = (k >= deck.band[0]) & (k <= deck.band[1])
    bins = np.searchsorted(edges, k[valid])-1
    if np.any(bins < 0) or np.any(bins >= len(waves)) or np.any(integrals[bins] <= 0):
        raise ValueError("resonant link is outside the supported spectrum")
    gp = math.hypot(1, momentum/(deck.mass*deck.c))
    speed = momentum/(gp*deck.mass)
    active_width = np.where(valid,h,0.)
    width = (np.r_[0.,active_width]+np.r_[active_width,0.])/2
    measure = np.where(width > 0, width*deck.gamma_a*(1+deck.alfven*speed*pitch/deck.c**2), 1.)
    conductance = np.zeros_like(h)
    x = k[valid]
    conductance[valid] = (math.pi*deck.omega/(2*gp*deck.rho*deck.alfven**2) *
                         (1-midpoint[valid]**2)*x*shape(deck,x)*waves[bins] /
                         (deck.volume*deck.gamma_a**2*integrals[bins]*h[valid]))
    psi = np.zeros((len(pitch), len(waves)))
    psi[np.flatnonzero(valid)+1,bins] = h[valid]
    return FrozenChain(measure,conductance), np.cumsum(psi,axis=0)*(deck.gamma_a*deck.alfven*momentum), valid


def maximum_withdrawal_j(state, weights, work, links):
    """Bound cumulative magnetic withdrawal through every reachable cut.

    In a nearest-neighbor chain, bin work telescopes because the Lorentz
    momentum factor and link-to-bin map are fixed. Taking the maximum of the
    primitive over the initial connected component covers every future
    trajectory, irrespective of its wave history. Counting every trajectory
    at this maximum makes the bound sufficient and potentially conservative.
    """
    upper = np.zeros(work.shape[1])
    boundaries = np.r_[0, np.flatnonzero(~links)+1, len(work)]
    for lo, hi in zip(boundaries[:-1], boundaries[1:]):
        mask = (state >= lo) & (state < hi)
        upper += (weights[mask] @ (np.max(work[lo:hi],axis=0)-work[state[mask]]))/2
    return upper


def directional_control(training, evaluation):
    """Fit the interval-work control for direction on independent keys.

    A record for each key carries raw live/frozen work and the corresponding
    conditional sums, in J. Keep each raw arm and each innovation for scoring
    so a jump-law error shared by the arms remains observable.
    """
    if training.keys() & evaluation.keys() or min(len(training),len(evaluation))<2:
        raise ValueError("control training and evaluation keys must be disjoint ensembles")

    def observations(records):
        values = np.asarray(list(records.values()),dtype=float)
        if values.shape!=(len(records),4) or not np.isfinite(values).all():
            raise ValueError("need four finite work values per complete key")
        raw = values[:,:2]
        innovations = raw-values[:,2:]
        return raw, raw[:,0]-raw[:,1], innovations

    _, contrast, innovations = observations(training)
    difference = innovations[:,0]-innovations[:,1]
    covariance = np.cov(contrast,difference,ddof=1)
    if covariance[1,1]==0:
        raise ValueError("training keys have zero paired innovation variance")
    beta = covariance[0,1]/covariance[1,1]
    _, raw, error = observations(evaluation)
    adjusted = raw-beta*(error[:,0]-error[:,1])
    if not np.isfinite(adjusted).all():
        raise ArithmeticError("nonfinite directional control")
    return {
        "beta":float(beta), "training_keys":list(training),
        "per_key":{key:{"raw_live_j":float(evaluation[key][0]),
                        "raw_frozen_j":float(evaluation[key][1]),
                        "live_innovation_j":float(error[i,0]),"frozen_innovation_j":float(error[i,1]),
                        "raw_contrast_j":float(raw[i]),"adjusted_directional_contrast_j":float(adjusted[i])}
                   for i,key in enumerate(evaluation)},
        "raw_contrast_sd_j":float(raw.std(ddof=1)),
        "adjusted_directional_sd_j":float(adjusted.std(ddof=1)),
        "raw_adjusted_covariance_j2":np.cov(raw,adjusted,ddof=1).tolist(),
        "mean_innovation_j":error.mean(axis=0).tolist()
    }


def audit_clocks(artifacts, rank, deck, grid, shape, integrated, dt, audit, *, frozen=False):
    """Join the native clock cuts and score pathwise work and bin payments.

    Local probability errors are measured separately from deterministic
    transaction checks. Innovation is raw minus conditional work in J, a
    development observation to be sized over independent keys.
    """
    def read(name):
        with (artifacts/name).open() as stream:
            return list(csv.DictReader(stream))

    ledgers = read(f"b9-native-rank-{rank}.csv")
    waves_by_cut = defaultdict(dict)
    for row in read(f"b9-native-bins-rank-{rank}.csv"):
        cut, index = int(row["interval"]), int(row["bin"])
        before, after = float(row["magnetic_j_before"]), float(row["magnetic_j_after"])
        if (index in waves_by_cut[cut] or not all(math.isfinite(w) and w >= 0 for w in (before, after))
                or float(row.get("inactive_j_before", 0)) != 0
                or float(row.get("inactive_j_after", 0)) != 0 or (frozen and before != after)):
            raise ValueError("invalid or duplicate magnetic owner on replay cut")
        waves_by_cut[cut][index] = before, after
    cuts = defaultdict(dict)
    owners = defaultdict(set)
    for row in read(f"b11-clocks-{rank}.csv"):
        cut, identity = int(row["cut"]), int(row["id"])
        if identity in cuts[cut]:
            raise ValueError("duplicate particle clock")
        owners[cut].add((int(row["generation"]),int(row["cell"])))
        cuts[cut][identity] = (float(row["primed_momentum"]), int(row["pitch_index"]),
                               float(row["pitch"]), float(row["weight"]), float(row["depth"]))
    expected_cuts = set(range(len(ledgers)+1))
    if (not ledgers or set(cuts)!=expected_cuts or set(waves_by_cut)!=expected_cuts-{len(ledgers)}
            or [int(row["interval"]) for row in ledgers] != list(range(len(ledgers)))
            or any(len(value)!=1 or next(iter(value))[1]!=10 for value in owners.values())
            or any(rows.keys()!=cuts[0].keys() for rows in cuts.values())
            or any(row[4]!=0 for row in cuts[0].values())):
        raise ValueError("incomplete clock, owner or initialization coverage")
    generations = [next(iter(owners[cut]))[0] for cut in sorted(cuts)]
    if generations[0] <= 0 or generations != sorted(generations):
        raise ValueError("clock window has stale geometry generation")

    edges, integrals = grid(deck,128,32)
    fractions = integrals/integrals.sum()
    groups = defaultdict(list)
    for identity, row in cuts[0].items():
        groups[row[0]].append(identity)
    first = min(cuts[0])
    history = []
    for cut, ledger in enumerate(ledgers):
        owners_at_cut = waves_by_cut[cut]
        expected_bins = {-1} if integrated else set(np.flatnonzero(integrals))
        if owners_at_cut.keys() != expected_bins or (cut and any(
                old != waves_by_cut[cut-1][j][1] for j, (old, _) in owners_at_cut.items())):
            raise ValueError("incomplete or discontinuous active owner image")
        before = np.zeros(128)
        change = np.zeros(128)
        for index,(old,new) in owners_at_cut.items():
            before[index], change[index] = old, new-old
        if integrated:
            before = owners_at_cut[-1][0]*fractions
        expected, measured = np.zeros(128), np.zeros(128)
        reserve = np.zeros(1 if integrated else 128)
        for momentum, identities in groups.items():
            nodes = {cuts[0][identity][1]:cuts[0][identity][2] for identity in identities}
            # The full shell places Gauss markers inside the gap. An
            # unpopulated mesh vertex inside that unreachable interval is
            # absent from the trace. Compress only those gaps in index space.
            indices = sorted(nodes)
            compact = {index:j for j,index in enumerate(indices)}
            pitch = [nodes[j] for j in indices]
            chain, psi, links = shell_chain(deck,edges,integrals,momentum,pitch,before,shape)
            if any(links[j] and right-left!=1 for j,(left,right) in enumerate(zip(indices,indices[1:]))):
                raise ValueError("native readback omitted a reachable mesh node")
            weights = np.array([cuts[0][identity][3] for identity in identities])
            rows = []
            for k in (cut,cut+1):
                rows.append([cuts[k][identity] for identity in identities])
                if any(row[:1]!=(momentum,) or nodes.get(row[1])!=row[2] or row[3]!=weight
                       or not math.isfinite(row[4]) or row[4]<0 for row,weight in zip(rows[-1],weights)):
                    raise ValueError("particle left its immutable pitch mesh or changed weight")
            start, end = (np.array([compact[row[1]] for row in state]) for state in rows)
            if first in identities:
                node = start[identities.index(first)]
                expected_rate = chain.left[node]+chain.right[node]
                native_rate = float(ledger["first_particle_rate_per_s"])
                if not math.isclose(native_rate,expected_rate,rel_tol=1e-12,abs_tol=0.):
                    raise ArithmeticError("native first-particle rate differs from committed waves")
            depth = np.array([row[4] for row in rows[0]])
            connected = np.r_[0,np.cumsum(~links)]
            if np.any(connected[start]!=connected[end]):
                raise ArithmeticError("carried-clock path crossed a resonance wall")
            expected += weights @ chain.changes(start,depth,dt,psi)
            measured += weights @ (psi[end]-psi[start])
            if cut==0:
                support_work = psi.sum(axis=1)[:,None] if integrated else psi
                reserve += maximum_withdrawal_j(start,weights,support_work,links)
        raw = float(ledger["particle_change_total_j"])
        # The independent velocity and marked-link B11 audits use the same
        # absolute operand floor for this deck. Verify each commitment again
        # from clock-state endpoint work, which has no rate operands.
        if abs(raw-measured.sum())>3e-14 or abs(raw-(audit["work_history_j"][cut+1]-
                                              audit["work_history_j"][cut]))>3e-14:
            raise ArithmeticError("clock-state work differs from independent velocity or owner")
        # An all-zero live write can be a dropped payment just as easily
        # as genuine equilibrium. Score it against independent work.
        if not frozen:
            payment = np.array([change[-1]]) if integrated else change
            bin_work = np.array([measured.sum()]) if integrated else measured
            if np.max(abs(bin_work+2*payment))>3e-14:
                raise ArithmeticError("wrong committed magnetic owner payment")
        holding = float(ledger["holding_total_j"])
        if abs(holding - (float(measured.sum()) if frozen else 0.)) > 3e-14:
            raise ArithmeticError("wrong holding reservoir payment")
        if cut==0:
            seed = np.array([owners_at_cut[-1][0]]) if integrated else before
            reserve_report = {"upper_withdrawal_j":reserve.tolist(), "seed_j":seed.tolist(),
                              "all_path_certificate":bool(np.all(seed >= reserve))}
        history.append({"entry_cut":cut, "raw_work_j":raw, "conditional_by_bin_j":expected.tolist(),
                        "innovation_j":raw-float(expected.sum())})
    return {"carried_markers":sum(row[-1]>0 for rows in cuts.values() for row in rows.values()),
            "history":history, "reserve":reserve_report}
