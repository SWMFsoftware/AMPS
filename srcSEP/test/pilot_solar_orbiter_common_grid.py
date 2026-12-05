"""Measure finite-particle feedback and whole-interval refusals on the stationary common grid."""
import argparse
import hashlib
import math
from pathlib import Path
import statistics
import subprocess
import sys

from score_solar_orbiter_common_grid import (
    PHYSICS, ResolvedSlab, advance, controlled_deck, export_graph, generator_operands, initial_population, np, save)
from scipy.stats import beta
from scipy import sparse


def weight_onset(counts, measures, waves, operands, representatives):
    """Coefficient of the two-batch particle-work contrast at small host step h.

    At state i let v_is = ∂(kinetic power per proton at i)/∂W_s and let
    N_i be the physical population. A mark i→j paying magnetic e to bin s
    changes W_s by w_i e and N by w_i(1_j−1_i). For two frozen-rate batches
    of length h, the leading mean-field coefficient is (N v)·dW/dt.
    The same particle's correlated wave and population increments add
    Σ N_i r_ijs w_i e_ijs(v_js−v_is) to that coefficient at finite weight.
    Both terms have units J/s² and multiply h². This local derivative of
    proposed work cannot establish the finite-window mean or refusal rate.
    """
    left, right, slot, coeff, e = operands
    # Store only nonzero derivatives. Energy and rightward plasma work have
    # opposite signs, with the factor two required by equipartition.
    derivatives = sparse.csr_matrix((np.r_[-2*e*coeff/measures[left], 2*e*coeff/measures[right]],
                           (np.r_[left,right], np.tile(slot,2))), shape=(len(counts),len(waves)))
    difference = np.asarray(derivatives[right,slot]-derivatives[left,slot]).ravel()
    forward = counts[left]*coeff*waves[slot]/measures[left]
    backward = counts[right]*coeff*waves[slot]/measures[right]
    wave_rate = np.bincount(slot, (forward-backward)*e, len(waves))
    mf = float((counts @ derivatives) @ wave_rate)
    w = counts/representatives
    correction = float(np.dot(e*difference,forward*w[left]+backward*w[right]))
    max_debit = np.maximum(-e*w[left], e*w[right])
    active = (forward+backward)>0
    return dict(mean_field_J_per_s2=mf, finite_weight_covariance_J_per_s2=correction,
                proposed_work_J_per_s2=mf+correction, largest_single_debit_fraction=float(
                    np.max(max_debit[active]/waves[slot[active]])))


def check_onset_reduction():
    """A soluble single-particle/two-state process tests both covariance signs."""
    for start in (0,1):
        e = -.1
        counts = np.eye(2)[start]
        ops = (np.array([0]),np.array([1]),np.array([0]),np.ones(1),np.array([e]))
        predicted = weight_onset(counts,np.ones(2),np.ones(1),ops,1)["proposed_work_J_per_s2"]
        h = 1.e-6
        p_cross = -.5*math.expm1(-2*h)
        bill = e if start==0 else -e
        # A first-step crossing occurs with probability p_cross. Conditional
        # on crossing, the return probability changes with W→W+bill. A return
        # changes the particle's K by +2 bill. If there was no net crossing
        # both arms start the next interval with the same W and same state.
        probability_shift = -.5*math.exp(-2*h)*math.expm1(-2*h*bill)
        exact = p_cross*(2*bill)*probability_shift/h**2
        if abs(predicted/exact-1) > 5.e-6:
            raise ArithmeticError("generator covariance disagrees with the soluble two-state histories")


def parse_arm(path, initial, steps, frozen):
    """Check every committed native readback, including the external holding account.

    Particle kinetic work is measured from the node endpoints. The combined
    Alfvén wave energy is twice its magnetic energy. A held spectrum stores
    zero change and the external reservoir takes the requested wave work.
    """
    wave = initial.copy()
    cuts, refusals = [], []
    for line in path.read_text().splitlines():
        fields = line.split()
        if fields[0] == "CUT":
            cut, events = map(int, fields[1:3])
            if refusals or cut != len(cuts)+1 or events < 0:
                raise ValueError("unexpected accepted interval index")
            if len(fields)!=7:
                raise ValueError("incomplete kinetic and branch-work diagnostics")
            cuts.append(dict(cut=cut, events=events, kinetic_J=float(fields[3]),
                             impulse_kg_m_s=float(fields[4]), conditional_kinetic_J=-2*math.fsum(map(float,fields[5:7])),
                             bins={}))
        elif fields[0] == "REFUSED":
            cut, side, j = map(int, fields[1:4])
            old, bill = map(float, fields[4:6])
            if frozen or cut != len(cuts)+1 or old != wave[side, j] or old+bill >= 0:
                raise ArithmeticError("refusal does not reproduce a physical bin overdraw")
            refusals.append(dict(cut=cut, side=side, bin=j, stored_J=old, requested_J=bill))
        elif fields[0] == "BIN":
            side, j = map(int, fields[1:3])
            old, bill, end = map(float, fields[3:6])
            key = f"{side}:{j}"
            if not cuts or refusals or key in cuts[-1]["bins"] or old != wave[side, j]:
                raise ValueError("inconsistent wave history or duplicate bin")
            wanted = old if frozen else old+bill
            if end < 0 or abs(end-wanted) > 4*np.finfo(float).eps*(old+abs(bill)):
                raise ArithmeticError("actual wave readback does not account for a signed request")
            cuts[-1]["bins"][key] = bill
            wave[side, j] = end
        else:
            raise ValueError("unknown shell record")
    if len(cuts)+bool(refusals) > steps or (not refusals and len(cuts) != steps):
        raise ValueError("missing shell outcome")
    for cut in cuts:
        residual = cut["kinetic_J"]+2*math.fsum(cut["bins"].values())
        if not math.isfinite(residual) or abs(residual) > 1.e-10:
            raise ArithmeticError("particle and wave ledger disagree")
    return dict(cuts=cuts, refused=refusals)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--probe", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument("--self-test", action="store_true")
    args = p.parse_args()
    check_onset_reduction()
    if args.self_test:
        print("PASS SO common-grid finite-weight covariance")
        return
    if not args.probe or not args.output:
        p.error("the pilot requires --probe and a fresh --output directory")
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    # Freeze counts, keys and observation times before any finite-marker paths
    # are generated. The cohort is initialized directly on the quadrature
    # nodes of a single graph. It is a controlled slab population in the host
    # equal-time measure; no native particle is snapped to a graph point.
    n, density, dt, steps = 256, 250., 50., 48
    counts = (1, 4, 16)
    seeds = tuple(2026120401+i for i in range(4))
    save(out/"design.json", dict(purpose="stationary prototype sizing only", axis_cells=n,
        density_per_m3=density, host_step_s=dt, steps=steps, representatives_per_node=counts,
        independent_keys=seeds, early_cut_s=100., full_cut_s=2400., ledger_absolute_J=1.e-10))
    probe = args.probe.resolve(strict=True)
    packet = subprocess.check_output([sys.executable, "-B", str(PHYSICS/"b9_exchange_reference.py"),
                                      "packet"], text=True)
    plasma = " ".join(packet.split()[:6])
    deck = controlled_deck()
    hdr, nodes, links = export_graph(probe, packet, n, out)
    volume = float(deck["cell"]["volume_m3"])
    population, kinetic, momentum, measure = initial_population(deck, hdr, nodes)
    weight = density*volume*population
    occupied = np.flatnonzero(weight>0)
    energy = ResolvedSlab(n, density=density).initial.magnetic_J.reshape(2, 128)
    # The independent matrix exponential is an infinite-count reference on
    # exactly this graph and host interval. Update live magnetic bins from
    # its mean mark currents. Nonlinearity makes finite-count feedback a
    # distinct problem; small sampling error alone cannot establish agreement.
    operands = generator_operands(deck, hdr, nodes, links, kinetic, momentum)
    target = {}
    for frozen in (False, True):
        pop, waves = population.copy(), energy.flatten()
        observed = {}
        for cut in range(1, steps+1):
            pop, payment = advance(pop, measure, waves, operands, density*volume, dt,
                                   hdr["unit_energy_exit_ceiling_per_s"])
            if not frozen:
                waves += payment
                if np.min(waves) < 0:
                    raise ArithmeticError("the proposed matched reference cannot pay a bin")
            if cut in (2, steps):
                observed[str(int(cut*dt))] = float((pop-population)@kinetic)*density*volume
        target["frozen" if frozen else "live"] = observed
    target["contrast_J"] = {key:value-target["frozen"][key] for key, value in target["live"].items()}
    save(out/"matched-reference.json", target)
    strata = [f"{i} {int(nodes[i,1])} {int(nodes[i,2])} {weight[i]:.17g}" for i in occupied]
    prep = "\n".join([" ".join(f"{x:.17g}" for x in energy.flat), *strata])
    (out/"initial_shell.txt").write_text(prep+"\n")
    groups = {}
    for count in counts:
        summarized = []
        for seed in seeds:
            arms = []
            for frozen in (False, True):
                arm = "frozen" if frozen else "live"
                data = (f"{plasma}\n{n} {hdr['anchors'][0]} {volume} {dt} {steps} {count} "
                        f"{seed} {int(frozen)} {len(occupied)}\n{prep}\n")
                name = out/f"{arm}-{count}-{seed}"
                with name.with_suffix(".txt").open("w") as log:
                    subprocess.run([probe, "--shell"], input=data, text=True, stdout=log, check=True)
                arms.append(parse_arm(name.with_suffix(".txt"), energy, steps, frozen))
            live, held = arms
            if live["cuts"] and live["cuts"][0] != held["cuts"][0]:
                raise ArithmeticError("paired first interval differs despite identical coefficients and keys")
            pair = dict(seed=seed, live_completed_steps=len(live["cuts"]), refused=live["refused"])
            for cut in (2, steps):
                if len(live["cuts"]) >= cut:
                    for field, tag in (("kinetic_J", "realized"), ("conditional_kinetic_J", "compensated")):
                        pair[f"{tag}_contrast_{int(dt*cut)}s_J"] = (
                            math.fsum(r[field] for r in live["cuts"][:cut])-
                            math.fsum(r[field] for r in held["cuts"][:cut]))
            summarized.append(pair)
        # Never use only the survivors to estimate a work contrast. A refused
        # path has no full history under this frozen host-step rule.
        group = dict(independent_pairs=len(seeds), full_window_refusals=sum(bool(r["refused"]) for r in summarized),
                     particles_per_arm=count*len(occupied), pairs=summarized,
                     small_step_proposed_work=weight_onset(weight,measure,energy.flatten(),operands,count))
        failures = group["full_window_refusals"]
        group["single_stratum_99pct_refusal_upper"] = (
            float(beta.ppf(.99, failures+1, len(seeds)-failures)) if failures<len(seeds) else 1.)
        for cut in (2, steps):
            for tag in ("realized", "compensated"):
                key = f"{tag}_contrast_{int(dt*cut)}s_J"
                if all(key in r for r in summarized):
                    values = [r[key] for r in summarized]
                    group[key] = dict(mean=statistics.mean(values), standard_error=statistics.stdev(values)/math.sqrt(len(values)))
        groups[str(count)] = group
        save(out/f"group-{count}.json", group)
    base = groups["1"]["small_step_proposed_work"]
    relative = abs(base["finite_weight_covariance_J_per_s2"]/base["mean_field_J_per_s2"])
    # This limit is specific to the h→0 feedback contrast. It is a planning
    # measurement of marker bias, independent of the four pilot sample keys.
    # The approved 2% work allowance applies to individual branch works.
    # Applying it to the contrast here is only an explicitly labelled cost
    # illustration and cannot supply a new acceptance margin.
    cost_example = dict(covariance_to_mean_field_at_one_representative=relative,
                        reps_for_covariance_below_mean_field=math.floor(relative)+1,
                        reps_for_covariance_below_two_percent=math.floor(relative/.02)+1,
                        occupied_nodes=len(occupied))
    save(out/"summary.json", dict(graph=hdr, groups=groups, status="sizing only", small_step_cost_example=cost_example,
        matched_reference=target,
        probe_sha256=hashlib.sha256(probe.read_bytes()).hexdigest(),
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        initial_shell_sha256=hashlib.sha256((out/"initial_shell.txt").read_bytes()).hexdigest()))


if __name__ == "__main__":
    main()
