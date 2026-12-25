"""Separate arrival statistics from conditional CLL recoil for the S=10 fixture."""

import argparse
import math
from pathlib import Path
import re

import numpy as np
from scipy.special import ndtr

import goce_common_force as common
import goce_slab_moments as moments
import goce_s10_sparta_replay as replay
import goce_slab_seed_spread as campaign
from goce_slab_seed_spread_report import estimates, require
import goce_sparta_slab as slab


def upstream_integral(panels, state, order, clip):
    """Integrate CLL on the slab for a uniform population from the +X inlet.

    The SPARTA emitter truncates the normal thermal variable beta at +/-3
    while retaining the full expected particle flux. At this speed every
    retained beta on +X points inwards. Dividing the phase density by
    erf(3) restores the flux apart from an exponentially small reverse
    term, included below. Tangent components are independent Gaussians
    in the ideal emitter. Use the full normal tail to check the reference.
    """
    u = np.array(state["velocity"])
    mass = state["mass_kg"]
    std = math.sqrt(moments.slab.KB*state["gas_temperature_k"]/mass)
    wall = math.sqrt(moments.slab.KB*state["wall_temperature_k"]/mass)
    coeff = {k[4:]: v for k, v in state.items() if k.startswith("cll_")}
    s = -u[0]/(math.sqrt(2)*std)
    require(s > clip, "Positive X velocity needs its own boundary treatment")
    scale = (0.5*math.erfc(-s)+math.exp(-s*s)/(2*s*math.sqrt(math.pi)))/math.erf(clip)
    points, weights = moments.rule(order)
    force, rate = np.zeros(3), 0.0
    for beta, db in zip(points*clip, weights*clip):
        drift = u.copy()
        drift[0] -= math.sqrt(2)*std*beta
        px = scale*db*math.exp(-beta**2)/math.sqrt(math.pi)
        for n, area, *_ in panels:
            # Fixing vx leaves a 2D Gaussian in the YZ plane. Condition
            # its vector mean on inward speed w = -v.n. CLL is linear in
            # tangent velocity, so no higher tangent moment enters here.
            yz = np.array([0., n[1], n[2]])
            mu = -drift @ n
            sig = std*np.linalg.norm(yz)
            w, dw = moments.positive_normal_axis(mu, sig, order)
            flux = (state["number_density_m3"]*area*px*dw*w
                    * np.exp(-0.5*((w-mu)/sig)**2)/(sig*math.sqrt(2*math.pi)))
            count = flux.sum()
            v_sum = count*drift-yz*(flux @ (w-mu))/(yz @ yz)
            st, _, b, _, _ = moments.recoil(w, 0., std, wall, "cll", coeff, order)
            rate += count
            force += mass*(st*v_sum - n*(flux @ ((1-st)*w+b)))
    return rate, force


def reference(state):
    """Bound other faces and transit, separately from numerical quadrature."""
    u = np.array(state["velocity"])
    mass = state["mass_kg"]
    g = math.sqrt(moments.slab.KB*state["gas_temperature_k"]/mass)
    wall = math.sqrt(moments.slab.KB*state["wall_temperature_k"]/mass)
    box, _, panels = moments.geometry(Path(state["slab_force_report"]).parent/"PT/plots/VolumeMesh.dat")
    direction = u/np.linalg.norm(u)
    duration = state["amps_dt_s"]*slab.WINDOW*slab.WINDOWS
    results = []
    for order in (64, 96):
        rate, force = upstream_integral(panels, state, order, 12/math.sqrt(2))
        require(np.allclose(force, state["analytic_reference_N"], rtol=1e-11, atol=0),
                "Unclipped integral failed to recover the panel solution")
        limited_rate, limited_force = upstream_integral(panels, state, order, 3)
        results.append(np.r_[rate, force, limited_rate, limited_force])
    require(np.allclose(*results, rtol=1e-11, atol=0), "Inlet integration did not converge")

    # Backward trajectories hit +X first unless |v_j| >= -k_j*v_x
    # for j=Y or Z, with k equal to the smallest side clearance over
    # the longest possible upstream distance. A union bound also covers
    # v_x >= 0. The slow tail bounds unknown occupancy at step 800.
    corners = np.array([p+du*a+dv*b for _, _, p, a, b in panels
                        for du in (0, 1) for dv in (0, 1)])
    max_path = box[1][0]-min(corners[:, 0])
    chance = ndtr((u[0]+max_path/(slab.BURN*state["amps_dt_s"]))/g)
    for j in (1, 2):
        k = min(min(corners[:, j])-box[0][j], box[1][j]-max(corners[:, j]))/max_path
        chance += sum(ndtr((k*u[0]+sign*u[j])/(g*math.sqrt(1+k*k))) for sign in (-1, 1))
    # On each active face the phase density relative to a full Gaussian
    # is bounded by the ratio of full to clipped inward flux. At more
    # than 3 thermal units of outward drift SPARTA emits nothing.
    def ratio(s):
        if s < -3:
            return 0.
        low = max(-s, -3.)
        target = math.exp(-s*s)/math.sqrt(math.pi)+s*math.erfc(-s)
        kept = ((math.exp(-low*low)-math.exp(-9))/math.sqrt(math.pi)
                + s*(math.erf(3)-math.erf(low)))
        return target/kept

    scale = max(ratio(s) for s in np.r_[u, -u]/(math.sqrt(2)*g))
    # For the rare event above, bound E[|v|² 1_event] by clipping
    # thermal components at 10 standard deviations and using Cauchy-
    # Schwarz and the exact Gaussian fourth moment on the remainder.
    speed = np.linalg.norm(u)
    fourth = speed**4+10*g*g*speed**2+15*g**4
    second = chance*(speed+math.sqrt(3)*10*g)**2+math.sqrt(6*ndtr(-10)*fourth)
    # Opposite panels have equal areas. Each pair intercepts at most
    # A|v|, and the mean impulse magnitude is bounded by 2m(|v|+wall).
    area = 0.5*sum(p[1] for p in panels)
    bound = (scale*area*mass*state["number_density_m3"]*2
             * (second+wall*math.sqrt(chance*second)))
    # The ideal +X flux weights beta by (s+beta)*exp(-beta^2).
    # The mean therefore differs from the bulk velocity even for an
    # exact sampler. Use this clipped target to audit injection itself.
    upstream = u.copy()
    upstream[0] += g*g/u[0]*(1-6*math.exp(-9)/(math.erf(3)*math.sqrt(math.pi)))
    return dict(drag_N=force @ direction, hits=rate*duration/slab.FNUM,
                clipped_drag_change_N=(limited_force-force) @ direction,
                clipped_hit_change=(limited_rate-rate)*duration/slab.FNUM,
                other_face_and_startup_bound_N=bound, inlet_mean_m_s=upstream.tolist())


def summarize(folder, jobs, state, ref, native):
    """Recover the force from velocities and retain all covariance within seed."""
    u = np.array(state["velocity"])
    direction = u/np.linalg.norm(u)
    factor = state["mass_kg"]*slab.FNUM/(state["amps_dt_s"]*slab.WINDOW*slab.WINDOWS)
    data = []
    for name, spec in jobs.items():
        path = folder/name
        hashes = common.load(path/"verified.json")
        require(set(hashes) == {"force-blocks.out", "stdout.log", "velocity.txt"}, name)
        for f, sha in {**hashes, **spec["input_sha256"]}.items():
            common.check(path/f, sha)
        if native:
            old = campaign.SOURCE if name.startswith("slab-") else replay.REPEAT
            common.verify_job(old/name, spec, campaign.SOURCE_SHA if old == campaign.SOURCE
                              else replay.REPEAT_SHA)
            common.check(old/name/"force-blocks.out", hashes["force-blocks.out"])
        log = (path/"stdout.log").read_text()
        for label in ("Particles stuck", "Collide attempts", "Collide occurs"):
            require(re.findall(rf"^{label}\s*= (\d+)", log, re.M) == ["0", "0"], label)
        hit = int(re.findall(r"^SurfColl occurs\s*= (\d+)", log, re.M)[-1])
        rows = np.loadtxt(path/"velocity.txt")
        v = rows[:6].sum(axis=0)
        require(v[0] == hit and rows[6, 0] > 0, "Counter mismatch")
        # Independent check that summed incident minus emitted momentum
        # equals the native Cartesian force to the print precision.
        blocks, _ = slab.read_blocks(path/"force-blocks.out", spec)
        measured = (v[1:4]-v[4:7])*factor
        require(np.allclose(measured, blocks.mean(0), rtol=5.1e-6, atol=0), name)
        expected = (v[1:4]-v[7:10])*factor
        count = ref["drag_N"]*(hit/ref["hits"]-1)
        incoming = expected @ direction-ref["drag_N"]-count
        recoil = (measured-expected) @ direction
        residual = measured @ direction-ref["drag_N"]
        require(abs(count+incoming+recoil-residual) < 1e-17, "Force ledger mismatch")
        # Sum these three terms per seed before estimating uncertainty.
        # The terms are correlated since they use the same sample of hits.
        inlet = rows[6, 1:4]/rows[6, 0]-ref["inlet_mean_m_s"]
        data.append([*inlet, hit, count, incoming, recoil, residual,
                     (blocks.mean(0)-measured) @ direction])
    keys = ("vx_m_s", "vy_m_s", "vz_m_s", "hits", "count_N", "incoming_N",
            "recoil_N", "residual_N", "rounding_N")
    return dict(zip(keys, np.asarray(data).T))


def plot(groups, destination):
    """Show the two diagnostic arms separately, with seed-level intervals."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    fig, axes = plt.subplots(1, 2, figsize=(10.7, 4.4))
    arms = [("native", "SPARTA", "#155985", "o", 0.105),
            ("alternate", "Inlet draws changed", "#bc591b", "s", -0.105)]
    for ax, title, labels, fields, scale, xlabel in [
            (axes[0], "Upstream velocity", ["X", "Y", "Z"],
             ["vx_m_s", "vy_m_s", "vz_m_s"], 1., "Mean minus inlet prediction (m/s)"),
            (axes[1], "Drag contributions", ["Impact count", "Incoming sample",
                                             "Wall recoil", "Total"],
             ["count_N", "incoming_N", "recoil_N", "residual_N"], 1e6,
             "Contribution to drag excess (µN)")]:
        ax.axvline(0, color="#485764", linewidth=1.)
        for arm, _, color, marker, shift in arms:
            for i, key in enumerate(fields):
                e = groups[arm][key]
                ax.errorbar(scale*e["mean"], -i+shift,
                            xerr=scale*(e["high95"]-e["mean"]), color=color,
                            fmt=marker, capsize=3.5, markersize=5.5)
        ax.set_title(title, loc="left", fontsize=12, weight="bold", pad=10)
        ax.set_ylim(0.55-len(labels), 0.5)
        ax.set_yticks(-np.arange(len(labels)))
        ax.set_yticklabels(labels)
        ax.set_xlabel(xlabel, labelpad=9)
        ax.grid(axis="x", color="#dce3ea", linewidth=0.6)
        ax.set_axisbelow(True)
        ax.spines["right"].set_visible(False)
        ax.spines["top"].set_visible(False)
        ax.locator_params(axis="x", nbins=5)
    fig.subplots_adjust(left=0.066, right=0.974, top=0.77, bottom=0.24, wspace=0.5)
    fig.text(0.046, 0.92, "Oxygen slab at speed ratio 10", fontsize=15, weight="bold")
    fig.legend(handles=[Line2D([], [], marker=m, color=c, label=l)
                        for _, l, c, m, _ in arms], loc="upper right", ncol=2,
               bbox_to_anchor=(0.985, 0.99), frameon=False)
    fig.text(0.046, 0.035, "Each arm uses 512 trajectories. Bars show pointwise 95% Student intervals. "
             "The total uses the full panel reference.", fontsize=9)
    for ext in ("pdf", "png"):
        fig.savefig(destination/("inlet-diagnosis."+ext), dpi=180)
    plt.close(fig)


def report(original, alternate, destination):
    """Keep the four registered cases and both 512-run arms separate."""
    common.check(campaign.SOURCE/"plan.json", campaign.SOURCE_SHA)
    common.check(replay.REPEAT/"plan.json", replay.REPEAT_SHA)
    origin = common.verified_plan(campaign.SOURCE)
    state = origin["native_slab_control"]
    jobs = common.load(replay.REPEAT/"plan.json")["jobs"]
    for folder in (original, alternate):
        plan = common.load(folder/"plan.json")
        require(plan["repeat"] == replay.REPEAT_SHA, "Wrong fixed seeds")
        for f, sha in plan["sha256"].items():
            common.check(folder/f, sha)
    require(plan["original"] == common.digest(original/"plan.json") and
            plan["jobs"] == {k: v["seed"] for k, v in jobs.items()}, "Wrong intervention")
    ref = reference(state)
    registered = summarize(original, origin["control_jobs"], state, ref, True)
    source = summarize(original, jobs, state, ref, True)
    control = summarize(alternate, jobs, state, ref, False)
    diff = {k: source[k]-control[k] for k in source}
    groups = dict(registered=registered, native=source, alternate=control, native_minus_alternate=diff)
    result = dict(reference=ref, groups={})
    destination.mkdir(parents=True)
    for label, values in groups.items():
        result["groups"][label] = {k: estimates(v) for k, v in values.items()}
        specs = origin["control_jobs"] if label == "registered" else jobs
        np.savetxt(destination/(label+".csv"),
                   np.column_stack([[v["seed"] for v in specs.values()], *values.values()]),
                   delimiter=",", header="seed,"+",".join(values), comments="")
    common.save(destination/"attribution.json", result)
    plot(result["groups"], destination)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("replay", type=Path)
    cli.add_argument("alternative", type=Path)
    cli.add_argument("destination", type=Path)
    args = cli.parse_args()
    report(args.replay, args.alternative, args.destination)
