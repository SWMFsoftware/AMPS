#!/usr/bin/env python3
"""Decomposition of the radiative-transfer correction of cases 3 and 5 into three variants (user request 2026-12-24:
"run the three-variant decomposition for cases 3 and 5"):

  variant 1, incoming:   only the incoming sunlight is attenuated; the scattered photon leaves unattenuated
                         tally W w,   w = (1 - beta) sum_J e_J exp(-p_J tau_sun) + beta   (nucleus shadow: tau_sun = inf)
  variant 2, extinction: incoming attenuation plus extinction of the scattered photon on its way to the observer; an
                         extinguished photon is counted as lost (no re-scattering)
                         tally W w sum_J b_J exp(-p_J tau_obs)   at the first scattering only (nucleus occults)
  variant 3, full:       multiple scattering with frequency redistribution, as rt_thick_correction.py
                         (every scattering peeled off toward the observer)

All three variants come from one Monte Carlo sample. The scattering loop of rt_thick_correction.run_job() is
repeated unchanged (same random-number calls in the same order), with the production seeds, sample sizes, beta,
populations and Q scaling read from --rt-json (default <out>/data/rt_correction.json); variants 1 and 2 are two extra tallies at the
first scattering that draw no random numbers. Variant 3 must therefore reproduce the production C exactly; this is
checked (a reproducibility test of the production run). The thin reference is the production thin tally (W).
Variant 3 - variant 2 is the brightness that multiple scattering returns to the line of sight; variant 1 - variant 2
is the extinction of the scattered photons on the way out.

Bin values as the production run: the azimuthally averaged C(rho) multiplies the plotted thin model; 1-D bin means
along the slit (i3_figure_helpers.bin_average) for all bins and 2-D square-pixel means
(rt_pixel_average.pixel_mean) for the first three bins.
Outputs: <out>/data/rt_decomposition.json, <out>/figures/rt_decomposition.png.
Run from any directory on a compute node (6 processes, one per job):
  python3 srcHartley2/i3/RT/rt_decomposition.py --out DIR [--rt-json JSON] [--user-table CSV] [--campaign DIR]
  python3 srcHartley2/i3/RT/rt_decomposition.py --out DIR --plot-only --force   (figure from the JSON)

Repository copy (2026-12-24) of validation_runs/i3_figure4_122326_20261223/scripts/rt_decomposition_122326.py (job
253279): paths and options only; the run directory travels in the job; the thin model follows --user-table.
"""
import json
import math
import sys
from multiprocessing import Pool
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent         # srcHartley2/i3/RT
sys.path.insert(0, str(HERE))
import rt_thick_correction as RT  # noqa: E402  (Medium, aux, att, iso, tally_index, constants)
import rt_pixel_average as RP  # noqa: E402  (pixel_mean, --rt-json)

OD, S, L, H, F = RT.OD, RT.S, RT.L, RT.H, RT.F4
np, plt = H.np, H.plt
VARIANTS = ("incoming", "extinction", "full")
LABEL = {"incoming": "1: incoming sunlight attenuated only",
         "extinction": "2: + extinction on the way out (no re-scattering)",
         "full": "3: full multiple scattering"}
COLOR = {"incoming": "#2a78d6", "extinction": "#eb6834", "full": "#0b0b0b"}   # fixed categorical order + ink


def run_decomp(job):
    """rt_thick_correction.run_job() with two extra first-scattering tallies (no extra random numbers)."""
    c, key = job["case"], job["line"]
    out = job["out"]
    run = Path(job["run"])
    mass, f, lam = RT.LINEDATA[key]
    prof = OD.profile(run, key, out)
    med = RT.Medium(prof, mass, f, lam, job["q_ratio"], job.get("sigma_scale", 1.0))
    rhat, n_obs, e1 = RT.aux(run, out)
    k_in = rhat / np.linalg.norm(rhat)
    n_obs = n_obs / np.linalg.norm(n_obs)
    e1 = e1 - np.dot(e1, n_obs) * n_obs
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n_obs, e1)
    pops = np.array(job["pops"]) if key == "O" else np.array([1.0])
    exc = pops.copy()
    exc = exc / exc.sum()
    branch = RT.O_BRANCH if key == "O" else np.array([1.0])
    beta = job["beta"] if key == "O" else 0.0
    M = job.get("M", RT.M_NODES)
    rng = np.random.default_rng(job["seed"])
    nb = len(RT.RHO_EDGES_KM) - 1
    tal = {v: np.zeros((RT.N_GROUPS, nb, 4)) for v in ("thin",) + VARIANTS}
    inj = esc = nuc = left = 0.0
    first_escape = 0.0                                     # sum of W w sum_J b_J exp(-p_J tau_obs) (variant 2)
    lnR = math.log(med.r_edge / med.r_nuc)
    n_batches = int(math.ceil(job["n_samples"] / RT.BATCH))
    for ib_ in range(n_batches):
        grp = ib_ % RT.N_GROUPS
        N = RT.BATCH
        r = med.r_nuc * np.exp(rng.uniform(0.0, lnR, N))
        x = r[:, None] * RT.iso(N, rng)
        nloc = med.at(r)[0]
        W = nloc * r ** 3 * lnR * 4 * math.pi / job["n_samples"]
        u = med.sample_u(x, rng=rng)
        _, cum, blk = med.ray(x, -k_in, u @ k_in, -1.0, M)
        tau_sun = np.where(blk, np.inf, cum[:, -1])
        w = (1.0 - beta) * np.sum(exc[None, :] * RT.att(pops, tau_sun), axis=1) + beta
        ibin, sec = RT.tally_index(x, n_obs, e1, e2)
        ok = ibin >= 0
        np.add.at(tal["thin"][grp], (ibin[ok], sec[ok]), W[ok])
        np.add.at(tal["incoming"][grp], (ibin[ok], sec[ok]), (W * w)[ok])            # variant 1
        inj += float(np.sum(W * w))
        alive = np.arange(N)
        for _k in range(RT.K_MAX):
            if alive.size == 0:
                break
            xa, ua, wa = x[alive], u[alive], W[alive] * w[alive]
            _, cum, blk = med.ray(xa, n_obs[None, :].repeat(len(xa), 0), ua @ n_obs, 1.0, M)
            t_obs = np.where(blk, np.inf, cum[:, -1])
            fobs = np.sum(branch[None, :] * RT.att(pops, t_obs), axis=1)
            ib2, sec2 = RT.tally_index(xa, n_obs, e1, e2)
            ok = ib2 >= 0
            np.add.at(tal["full"][grp], (ib2[ok], sec2[ok]), (wa * fobs)[ok])          # variant 3
            if _k == 0:                                                                # variant 2
                np.add.at(tal["extinction"][grp], (ib2[ok], sec2[ok]), (wa * fobs)[ok])
                first_escape += float(np.sum(wa * fobs))
            line = rng.choice(len(branch), size=len(xa), p=branch)
            pl = pops[line]
            kout = RT.iso(len(xa), rng)
            v = np.sum(ua * kout, axis=1)
            free = pl <= 0.0
            esc += float(np.sum(wa[free]))
            act = np.where(~free)[0]
            if act.size == 0:
                alive = act
                break
            s, cum, blk = med.ray(xa[act], kout[act], v[act], 1.0, M)
            cum = cum * pl[act][:, None]
            tstar = -np.log(rng.uniform(0.0, 1.0, act.size))
            hit = cum[:, -1] > tstar
            gone = act[~hit]
            esc += float(np.sum(wa[gone][~blk[~hit]]))
            nuc += float(np.sum(wa[gone][blk[~hit]]))
            h = np.where(hit)[0]
            j = np.argmax(cum[h] >= tstar[h][:, None], axis=1)
            c0, c1 = cum[h, j - 1], cum[h, j]
            fr = (tstar[h] - c0) / np.maximum(c1 - c0, 1e-300)
            sh = s[h, j - 1] + fr * (s[h, j] - s[h, j - 1])
            idx = act[h]
            xn = xa[idx] + sh[:, None] * kout[idx]
            un = med.sample_u(xn, kout[idx], v[idx], rng)
            sel = alive[idx]
            x[sel], u[sel] = xn, un
            alive = sel
        left += float(np.sum(W[alive] * w[alive])) if alive.size else 0.0
    return {"job": job, **{k: t.tolist() for k, t in tal.items()}, "injected": inj, "escaped": esc, "nucleus": nuc,
            "left_after_kmax": left, "first_scattering_escape_toward_observer_weight": first_escape}


def ratio(res, var):
    th = np.array(res["thin"]).sum(axis=2)                 # all four sectors: azimuthal average
    tk = np.array(res[var]).sum(axis=2)
    C = tk.sum(0) / np.where(th.sum(0) > 0, th.sum(0), np.nan)
    g = tk / np.where(th > 0, th, np.nan)
    err = np.nanstd(g, axis=0, ddof=1) / math.sqrt(RT.N_GROUPS)
    return C, err


def main(args):
    prod = json.loads(RP.rt_json_path(args).read_text())
    rho = np.array(prod["rho_km"])
    jobs = []
    for e in prod["results"]:
        jobs.append({"case": e["case"], "line": "H" if e["line"] == "H" else "O", "tag": e["line"], "pops": e["pops"],
                     "beta": e["beta_bowen"], "q_ratio": e["q_ratio"], "n_samples": e["n_samples"], "seed": e["seed"],
                     "run": str(L.RUNS[e["case"]]), "out": L.output_of(e["case"])})
    with Pool(len(jobs)) as pool:
        results = pool.map(run_decomp, jobs, chunksize=1)

    user = S.read_user()
    obs = F.read_obs()
    runs = {c: H.load(L.RUNS[c], c, L.output_of(c)) for c in (3, 5)}
    out = {"method": __doc__.split("\n\n")[0] + "\n\n" + __doc__.split("\n\n")[1], "rho_km": rho.tolist(), "results": []}
    for res in results:
        j = res["job"]
        c, key, tag = j["case"], j["line"], j["tag"]
        d = runs[c]
        uc = user[c]
        plotted = S.scaled(d, key, uc)
        pe = next(e for e in prod["results"] if e["case"] == c and e["line"] == tag)
        entry = {"case": c, "line": tag, "pops": j["pops"], "beta_bowen": j["beta"], "q_ratio": j["q_ratio"],
                 "n_samples": j["n_samples"], "seed": j["seed"],
                 "conservation_full": {"injected": res["injected"], "escaped": res["escaped"], "nucleus": res["nucleus"],
                                       "left_after_kmax": res["left_after_kmax"],
                                       "relative_imbalance": (res["injected"] - res["escaped"] - res["nucleus"]
                                                              - res["left_after_kmax"]) / res["injected"]},
                 "first_scattering_escape_fraction": res["first_scattering_escape_toward_observer_weight"]
                 / res["injected"], "variants": {}}
        ob = obs[c, key]
        for var in VARIANTS:
            C, err = ratio(res, var)
            okC = np.isfinite(C) & (C > 0)
            Cb = np.exp(np.interp(np.log(d["b"] / 1e3), np.log(rho[okC]), np.log(C[okC])))
            corr = plotted * Cb
            bins = []
            for k_, (a_, b_) in enumerate(zip(ob["xl"], ob["xu"])):
                t1 = H.bin_average(d["b"], plotted, a_ * 1e8, b_ * 1e8)
                r1 = H.bin_average(d["b"], corr, a_ * 1e8, b_ * 1e8)
                row = {"bin": int(ob["bin"][k_]), "x_1e5km": float(ob["x"][k_]), "obs": float(ob["y"][k_]),
                       "rt_over_thin_1d": r1 / t1, "thin_over_obs_1d": t1 / ob["y"][k_], "rt_over_obs_1d": r1 / ob["y"][k_]}
                if k_ < 3:
                    xc = 0.0 if a_ == 0 else 0.5 * (a_ + b_) * 1e8
                    wpix = 2 * b_ * 1e8 if a_ == 0 else (b_ - a_) * 1e8
                    t2, r2 = RP.pixel_mean(d["b"], plotted, xc, wpix), RP.pixel_mean(d["b"], corr, xc, wpix)
                    row.update({"rt_over_thin_2d_pixel": r2 / t2, "rt_over_obs_2d_pixel": r2 / ob["y"][k_]})
                bins.append(row)
            entry["variants"][var] = {"C": np.round(C, 4).tolist(), "C_err": np.round(err, 4).tolist(), "bins": bins,
                                      "geomean_rt_over_obs_1d": float(np.exp(np.mean(np.log(
                                          [b["rt_over_obs_1d"] for b in bins]))))}
        entry["geomean_thin_over_obs_1d"] = float(np.exp(np.mean(np.log([b["thin_over_obs_1d"]
                                                                         for b in entry["variants"]["full"]["bins"]]))))
        # reproducibility: variant 3 against the production run (same seeds, same random-number sequence)
        Cp = np.array(pe["azimuthal_average"]["C"], dtype=float)
        C3 = np.array(entry["variants"]["full"]["C"], dtype=float)
        both = np.isfinite(Cp) & np.isfinite(C3)
        entry["full_vs_production"] = {"max_abs_diff_C_rounded_4": float(np.max(np.abs(C3[both] - Cp[both]))),
                                       "nan_pattern_equal": bool(np.array_equal(np.isfinite(Cp), np.isfinite(C3)))}
        out["results"].append(entry)
        v = entry["variants"]
        print(f"case {c} {tag:14s} bin1 1-D: inc {v['incoming']['bins'][0]['rt_over_thin_1d']:.3f} "
              f"ext {v['extinction']['bins'][0]['rt_over_thin_1d']:.3f} full {v['full']['bins'][0]['rt_over_thin_1d']:.3f}; "
              f"bin2: {v['incoming']['bins'][1]['rt_over_thin_1d']:.3f} {v['extinction']['bins'][1]['rt_over_thin_1d']:.3f} "
              f"{v['full']['bins'][1]['rt_over_thin_1d']:.3f}; full vs production max |dC| "
              f"{entry['full_vs_production']['max_abs_diff_C_rounded_4']:.1e}; imbalance "
              f"{entry['conservation_full']['relative_imbalance']:.1e}")
    out["inputs"] = {"rt_json": L.rel(RP.rt_json_path(args)), "rt_json_sha256": H.sha256(RP.rt_json_path(args)),
                     "user_table": L.rel(S.USER), "user_table_sha256": H.sha256(S.USER),
                     "script": L.rel(__file__), "script_sha256": H.sha256(Path(__file__))}
    L.out_path("data/rt_decomposition.json").write_text(json.dumps(out, indent=1))
    plot(out)


def plot(out):
    """C(rho) of the three variants (also: --plot-only, from <out>/data/rt_decomposition.json)."""
    rho = np.array(out["rho_km"])
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#0b0b0b",
                         "axes.unicode_minus": False})
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), sharex=True, sharey=True)
    title = {"H": "H Ly-α", "O_J2": "O I 130.4, all O in J=2", "O_statistical": "O I 130.4, 5:3:1"}
    for e in out["results"]:
        ax = axes[(0 if e["case"] == 3 else 1), ("H", "O_J2", "O_statistical").index(e["line"])]
        for var in VARIANTS:
            ax.semilogx(rho, np.array(e["variants"][var]["C"], dtype=float), color=COLOR[var],
                        lw=1.6 if var == "full" else 1.2, label=LABEL[var])
        for k_, (a_, b_) in enumerate(OD.OBS_BINS[e["case"]]):
            ax.axvspan(max(a_, 1.0), b_, color="#e4e3df" if k_ == 0 else "#f1f0ec", zorder=0)
        ax.axhline(1.0, color="#52514e", lw=0.8)
        ax.set_xlim(1, 4e6)
        ax.set_ylim(0, 1.45)
        ax.grid(True, color="#e4e3df", lw=0.5)
        ax.set_title(f"case {e['case']}: {title[e['line']]}", fontsize=10)
        if e["case"] == 5:
            ax.set_xlabel("projected distance ρ (km)")
        if e["line"] == "H":
            ax.set_ylabel("B / B_thin (azimuthal average)")
    axes[0, 0].legend(fontsize=8, frameon=True, framealpha=0.92, edgecolor="none", loc="upper left")
    fig.text(0.5, 0.005, "Darker grey: observation bin 1; lighter grey: bin 2. One Monte Carlo sample per panel; variant 3 "
             "is the production calculation (spikes: large-weight packets).", ha="center", fontsize=8.5)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(L.out_path("figures/rt_decomposition.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=" ".join(__doc__.split("\n\n")[0].split()))
    F.add_arguments(parser)
    RP.add_rt_json_argument(parser)
    parser.add_argument("--plot-only", action="store_true", help="redraw the figure from <out>/data/rt_decomposition.json")
    args = parser.parse_args()
    F.configure(args)
    if args.plot_only:
        plot(json.loads((L.REPORT / "data/rt_decomposition.json").read_text()))
    else:
        main(args)
