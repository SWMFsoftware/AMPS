#!/usr/bin/env python3
"""Monte Carlo resonance-line radiative transfer: optically thick correction of the H Ly-alpha and O I 130.4-nm
brightness of cases 3 and 5 (Figure-4 plots). User request 2026-12-23: "estimate the optically thick correction
with radiative transfer". Diagnostic: it does not change the AMPS run or the plotted thin model; it gives the factor
C(rho) = B_RT(rho) / B_thin(rho) by which the optically thin brightness would change.

Medium (from the converged AMPS run of the case, no rerun): spherically symmetric density n(r), radial bulk speed
V_r(r), radial and tangential translational temperatures T_par(r), T_tan(r) of H or O (pic.<sp>.s=<i>.out=<out>.dat,
read by optical_depth.profile). The local velocity distribution is the drifting anisotropic Gaussian with
these moments (an approximation: the real distributions are not Gaussian, H in particular has fast and slow
populations). Domain: nucleus radius (first sampled shell) to the domain edge of the run. Column scaling
Q_user/Q_run of the plotted model is applied to n (the optical depth follows the plotted column).

Physics:
- Illumination: solar line flat across the comet absorption profile (the solar H Ly-alpha and O I lines are much
  wider than the comet Doppler widths, ~1-20 km/s), from the Sun direction of the run (DATASETAUXDATA
  HeliocentricRadialDirection, Sun -> comet). Attenuated on the way in.
- Scattering: resonance scattering, isotropic emission (as the AMPS brightness, ISOTROPIC_4PI), coherent in the
  atom frame (Doppler core; natural wings neglected): the absorbing atom velocity is drawn from the local Gaussian
  conditioned on its projection on the photon direction; the re-emitted comet-frame frequency is u . k_out.
  No destruction (H 2p -> 1s only; O 3s 3S -> 2p 3P only), except photons that hit the nucleus.
- O I triplet: lower levels J = 2, 1, 0 (130.217, 130.486, 130.603 nm), common upper level 3S1, emission branching
  5:3:1 (A proportional to g_lower for the equal f = 0.052). Baseline: all O in J = 2, as the run's g model
  (O_I_1304_KVB2022_DIRECT_J2, "GroundJ2"); the J = 1, 0 levels decay to J = 2 by the 63 / 145 um lines in ~3 / 16 h,
  much faster than O is lost. Then 130.486 and 130.603 photons escape freely. Sensitivity case: statistical
  populations 5:3:1 (excitation in each line proportional to its population).
  Ly-beta Bowen excitation (fraction beta of the thin O I brightness, from the run's columns) is taken as
  unattenuated (its Ly-beta pump is thin in O); its 130.4 photons are transferred like the direct ones.
- H Ly-alpha: f = 0.4164 at 121.567 nm. O: f = 0.0520 at 130.217 nm for each triplet line.
Estimator: first-scattering positions are sampled log-uniformly in r and isotropically (weight n r^3); each
scattering is peeled off toward the observer (DATASETAUXDATA LineOfSightDirectionTowardObserver) with the escape
factor exp(-tau_obs) at its frequency; the thin brightness is the same first-scattering sample with no attenuation.
Images are tallied in projected distance rho and four azimuth sectors about the run's impact-parameter direction
(anti-sunward): anti-sunward, sunward, and the two perpendicular ones. IUVS profiles fold both sides of the nucleus;
the slit orientation is not in the archive, so "Sun line (folded)", "perpendicular (folded)" and the azimuthal
average are all given. The correction is applied to the plotted model and averaged over the observation bins as the
plotted bin means (1-D along the slit, i3_figure_helpers.bin_average).
Checks: (1) thin MC column vs the run's column N(b); (2) photon conservation (escaped + nucleus = injected);
(3) thin limit (cross section x 1e-6 -> C = 1); (4) ray resolution (M nodes vs 2M).
Outputs: <out>/data/rt_correction.json (C, its batch error, bin values, checks), <out>/figures/rt_correction.png.
The Figure-4 plots with the RT-corrected curves are made from the JSON by make_figure4_rt.py.
Run from any directory on a compute node (11 processes by default, --processes):
  python3 srcHartley2/i3/RT/rt_thick_correction.py --out DIR [--user-table CSV] [--campaign DIR] [--np NP]
  python3 srcHartley2/i3/RT/rt_thick_correction.py --out DIR --smoke     (short test; prints, writes nothing)

Repository copy (2026-12-24) of validation_runs/i3_figure4_122326_20261223/scripts/rt_thick_correction_122326.py
(production run: job 248338, 2026-12-23). The Monte Carlo is unchanged: same seeds, same random-number calls, same
C. New: paths and options; the run directory and output index travel in the job dict; the bin values use the thin
model of --user-table; the Figure-4 drawing moved to make_figure4_rt.py.
"""
import json
import math
import sys
from multiprocessing import Pool
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent         # srcHartley2/i3/RT
sys.path.insert(0, str(HERE))
import optical_depth as OD  # noqa: E402  (profile(), constants; imports the tools: S, L, H, F4)

S, L, H = OD.S, OD.L, OD.H
np, plt = H.np, H.plt
ROOT, F4 = OD.ROOT, OD.F4
SEED_BASE = 20261223                           # production seeds: SEED_BASE + 10 case + k

KB, AMU = OD.KB, OD.AMU
LINEDATA = {"H": (1.00794, 0.4164, 121.567e-9), "O": (15.9994, 0.0520, 130.217e-9)}
O_BRANCH = np.array([5.0, 3.0, 1.0]) / 9.0
O_POPS = {"J2": np.array([1.0, 0.0, 0.0]), "statistical": np.array([5.0, 3.0, 1.0]) / 9.0}
RHO_EDGES_KM = np.geomspace(1.0, 4.0e6, 89)
N_GROUPS = 8                                   # batch groups for the statistical error of C
BATCH = 16000
M_NODES = 256
K_MAX = 3000                                   # scattering orders (pure scattering; none left at the end)


def aux(run, out):
    f = run / f"PT/plots/pic.O.brightness.s=2.out={out}.dat"
    vals = {}
    for ln in f.read_text().splitlines():
        if ln.startswith("DATASETAUXDATA"):
            k, v = ln.split(" ", 1)[1].split("=", 1)
            vals[k] = v.strip().strip('"')
        elif ln.startswith("ZONE"):
            break
    vec = lambda k: np.array([float(x) for x in vals[k].split()])
    return vec("HeliocentricRadialDirection"), vec("LineOfSightDirectionTowardObserver"), \
        vec("ImpactParameterDirection")


class Medium:
    def __init__(self, p, mass, f, lam, q_ratio, sigma_scale=1.0):
        self.lr = np.log(p["r"])
        self.ln_n = np.log(p["n"] * q_ratio)
        self.vr, self.tp, self.tt = p["vr"], p["tpar"], p["ttan"]
        self.r_nuc, self.r_edge = float(p["r"][0]), float(p["r"][-1])
        self.kom = KB / (mass * AMU)
        self.S = OD.PI_E2_MEC * f * lam * sigma_scale          # m^3/s, per unit population of the lower level
        self.mass = mass

    def at(self, r):
        lr = np.log(np.clip(r, self.r_nuc, self.r_edge))
        inside = (r >= self.r_nuc) & (r <= self.r_edge)
        n = np.where(inside, np.exp(np.interp(lr, self.lr, self.ln_n)), 0.0)
        return n, np.interp(lr, self.lr, self.vr), np.interp(lr, self.lr, self.tp), np.interp(lr, self.lr, self.tt)

    def sample_u(self, x, cond_k=None, cond_v=None, rng=None):
        """Atom velocity at x (N x 3): drifting anisotropic Gaussian; optionally conditioned on u . k = v."""
        r = np.linalg.norm(x, axis=1)
        rh = x / r[:, None]
        _, vr, tp, tt = self.at(r)
        sr, st = np.sqrt(self.kom * np.maximum(tp, 10.0)), np.sqrt(self.kom * np.maximum(tt, 10.0))
        g = rng.standard_normal(x.shape)
        z = st[:, None] * g + ((sr - st) * np.sum(rh * g, axis=1))[:, None] * rh
        u = vr[:, None] * rh + z
        if cond_k is not None:                                 # exact conditioning ("kriging" update)
            rk = np.sum(rh * cond_k, axis=1)
            sk = st[:, None] ** 2 * cond_k + ((sr ** 2 - st ** 2) * rk)[:, None] * rh   # Sigma k
            s2 = st ** 2 + (sr ** 2 - st ** 2) * rk ** 2
            u = u + sk * ((cond_v - np.sum(u * cond_k, axis=1)) / s2)[:, None]
        return u

    def ray(self, x, d, v, sgn, M=M_NODES):
        """Optical depth per unit population along x + s d for a photon of comet-frame velocity coordinate v
        travelling along sgn*d. Returns s at node edges (N x M+1), cumulative tau (N x M+1), nucleus-blocked flag."""
        t0 = np.sum(x * d, axis=1)
        pv = x - t0[:, None] * d
        p = np.linalg.norm(pv, axis=1)
        blocked = (p < self.r_nuc) & (t0 < 0.0)
        t_end = np.where(blocked, -np.sqrt(np.maximum(self.r_nuc ** 2 - p ** 2, 0.0)),
                         np.sqrt(np.maximum(self.r_edge ** 2 - p ** 2, 0.0)))
        t_end = np.maximum(t_end, t0)
        a = np.maximum(p, 0.2 * self.r_nuc)
        u0, u1 = np.arcsinh(t0 / a), np.arcsinh(t_end / a)
        uu = u0[:, None] + (u1 - u0)[:, None] * (np.arange(M + 1) / M)[None, :]
        te = a[:, None] * np.sinh(uu)
        tm = 0.5 * (te[:, 1:] + te[:, :-1])
        r = np.sqrt(p[:, None] ** 2 + tm ** 2)
        n, vr, tp, tt = self.at(r)
        c = tm / r
        s2 = self.kom * np.maximum(tp * c ** 2 + tt * (1.0 - c ** 2), 10.0)
        dv = v[:, None] - sgn * vr * c
        kap = self.S * n * np.exp(-0.5 * dv ** 2 / s2) / np.sqrt(2.0 * math.pi * s2)
        cum = np.concatenate([np.zeros((len(x), 1)), np.cumsum(kap * np.diff(te, axis=1), axis=1)], axis=1)
        return te - t0[:, None], cum, blocked


def att(pops, tau):
    """exp(-pop_J * tau) per lower level (N x J); an empty level (pop 0) does not absorb, also for tau = inf."""
    return np.where(pops[None, :] > 0, np.exp(-pops[None, :] * np.minimum(tau, 1e300)[:, None]), 1.0)


def iso(n, rng):
    z = rng.uniform(-1.0, 1.0, n)
    ph = rng.uniform(0.0, 2 * math.pi, n)
    s = np.sqrt(1.0 - z * z)
    return np.stack([s * np.cos(ph), s * np.sin(ph), z], axis=1)


def tally_index(x, n_obs, e1, e2):
    rho_v = x - np.sum(x * n_obs, axis=1)[:, None] * n_obs
    rho = np.linalg.norm(rho_v, axis=1) / 1e3
    ib = np.clip(np.searchsorted(RHO_EDGES_KM, rho) - 1, -1, len(RHO_EDGES_KM) - 1)
    ib = np.where((rho < RHO_EDGES_KM[0]) | (rho >= RHO_EDGES_KM[-1]), -1, ib)
    phi = np.arctan2(np.sum(rho_v * e2, axis=1), np.sum(rho_v * e1, axis=1))
    sec = np.mod(np.round(phi / (math.pi / 2)).astype(int), 4)   # 0 anti-sunward (+e1), 1 +e2, 2 sunward, 3 -e2
    return ib, sec


def run_job(job):
    """One Monte Carlo job: dict(case, line, pops, beta, q_ratio, n_samples, seed, run, out[, sigma_scale, M]);
    run = run directory, out = output index (passed in the job so that worker processes need no configuration)."""
    c, key = job["case"], job["line"]
    out = job["out"]
    run = Path(job["run"])
    mass, f, lam = LINEDATA[key]
    prof = OD.profile(run, key, out)
    med = Medium(prof, mass, f, lam, job["q_ratio"], job.get("sigma_scale", 1.0))
    rhat, n_obs, e1 = aux(run, out)
    k_in = rhat / np.linalg.norm(rhat)                    # solar photons travel Sun -> comet
    n_obs = n_obs / np.linalg.norm(n_obs)
    e1 = e1 - np.dot(e1, n_obs) * n_obs
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n_obs, e1)
    pops = np.array(job["pops"]) if key == "O" else np.array([1.0])
    exc = pops.copy()                                     # excitation fractions (flat, equal solar line fluxes)
    exc = exc / exc.sum()
    branch = O_BRANCH if key == "O" else np.array([1.0])
    beta = job["beta"] if key == "O" else 0.0
    M = job.get("M", M_NODES)
    rng = np.random.default_rng(job["seed"])
    nb = len(RHO_EDGES_KM) - 1
    thin = np.zeros((N_GROUPS, nb, 4))
    thick = np.zeros((N_GROUPS, nb, 4))
    inj = esc = nuc = left = 0.0
    lnR = math.log(med.r_edge / med.r_nuc)
    n_batches = int(math.ceil(job["n_samples"] / BATCH))
    for ib_ in range(n_batches):
        grp = ib_ % N_GROUPS
        N = BATCH
        r = med.r_nuc * np.exp(rng.uniform(0.0, lnR, N))
        x = r[:, None] * iso(N, rng)
        nloc = med.at(r)[0]
        W = nloc * r ** 3 * lnR * 4 * math.pi / job["n_samples"]
        u = med.sample_u(x, rng=rng)
        # first scattering: attenuated solar excitation (per lower level), plus unattenuated Bowen fraction
        _, cum, blk = med.ray(x, -k_in, u @ k_in, -1.0, M)
        tau_sun = np.where(blk, np.inf, cum[:, -1])
        w = (1.0 - beta) * np.sum(exc[None, :] * att(pops, tau_sun), axis=1) + beta
        ibin, sec = tally_index(x, n_obs, e1, e2)
        ok = ibin >= 0
        np.add.at(thin[grp], (ibin[ok], sec[ok]), W[ok])
        inj += float(np.sum(W * w))
        alive = np.arange(N)
        for _k in range(K_MAX):
            if alive.size == 0:
                break
            xa, ua, wa = x[alive], u[alive], W[alive] * w[alive]
            # peel-off toward the observer
            _, cum, blk = med.ray(xa, n_obs[None, :].repeat(len(xa), 0), ua @ n_obs, 1.0, M)
            t_obs = np.where(blk, np.inf, cum[:, -1])
            fobs = np.sum(branch[None, :] * att(pops, t_obs), axis=1)
            ib2, sec2 = tally_index(xa, n_obs, e1, e2)
            ok = ib2 >= 0
            np.add.at(thick[grp], (ib2[ok], sec2[ok]), (wa * fobs)[ok])
            # re-emission: line, direction, frequency; propagate
            line = rng.choice(len(branch), size=len(xa), p=branch)
            pl = pops[line]
            kout = iso(len(xa), rng)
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
            j = np.argmax(cum[h] >= tstar[h][:, None], axis=1)            # first node edge past tau*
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
    return {"job": job, "thin": thin.tolist(), "thick": thick.tolist(), "injected": inj, "escaped": esc,
            "nucleus": nuc, "left_after_kmax": left, "r_nuc_km": med.r_nuc / 1e3, "r_edge_km": med.r_edge / 1e3,
            "profile": prof["file"], "profile_sha256": prof["sha256"],
            "phase_angle_deg": math.degrees(math.acos(float(np.dot(-k_in, n_obs))))}


def ratio(res, sectors):
    th = np.array(res["thin"])[:, :, sectors].sum(axis=2)
    tk = np.array(res["thick"])[:, :, sectors].sum(axis=2)
    C = tk.sum(0) / np.where(th.sum(0) > 0, th.sum(0), np.nan)
    g = tk / np.where(th > 0, th, np.nan)
    err = np.nanstd(g, axis=0, ddof=1) / math.sqrt(N_GROUPS)
    return C, err, th.sum(0)


def smoke():
    """Short test: case 5 H and O (J2), 32k samples each; prints timing, conservation and C at a few rho."""
    import time
    user = S.read_user()
    d = H.load(L.RUNS[5], 5, L.output_of(5))
    qr = user[5]["q"] / d["q_h2o"]
    for line, pops in (("H", [1.0]), ("O", O_POPS["J2"].tolist())):
        t = time.time()
        res = run_job({"case": 5, "line": line, "pops": pops, "beta": 0.04, "q_ratio": qr, "n_samples": 32000,
                       "seed": 1, "run": str(L.RUNS[5]), "out": d["out"]})
        C, err, _ = ratio(res, [0, 1, 2, 3])
        rcg = np.sqrt(RHO_EDGES_KM[1:] * RHO_EDGES_KM[:-1])
        pick = [np.argmin(abs(rcg - v)) for v in (10, 100, 1e3, 1e4, 1e5)]
        print(line, f"{time.time() - t:.0f} s", "imbalance",
              (res["injected"] - res["escaped"] - res["nucleus"] - res["left_after_kmax"]) / res["injected"],
              "C", [(round(float(rcg[i])), round(float(C[i]), 3), round(float(err[i]), 3)) for i in pick])


def main(args):
    user = S.read_user()
    runs = {}
    for c in (3, 5):
        d = H.load(L.RUNS[c], c, L.output_of(c))
        if d["variants"].get("OH_LOSS") != "SA1982_VH" or not d["converged"]:
            raise SystemExit(f"case {c}: not the converged SA1982_VH output")
        runs[c] = d
    jobs, seed = [], SEED_BASE
    for c in (3, 5):
        d = runs[c]
        qr = user[c]["q"] / d["q_h2o"]
        bk, bb = (d["cols"]["O"][f"Brightness {H.KVB} [R]"], d["cols"]["O"][f"Brightness {H.BOWEN} [R]"])
        sel = d["b"] <= 1e8
        beta = float(np.trapezoid(bb[sel], d["b"][sel]) / np.trapezoid((bk + bb)[sel], d["b"][sel]))
        base = {"case": c, "q_ratio": qr, "beta": beta, "run": str(L.RUNS[c]), "out": d["out"]}
        jobs += [dict(base, line="H", pops=[1.0], n_samples=640_000, seed=seed + 10 * c + 1),
                 dict(base, line="O", pops=O_POPS["J2"].tolist(), n_samples=640_000, seed=seed + 10 * c + 2),
                 dict(base, line="O", pops=O_POPS["statistical"].tolist(), n_samples=320_000, seed=seed + 10 * c + 3)]
    checks = [dict(jobs[3], n_samples=128_000, sigma_scale=1e-6, seed=seed + 101, tag="thin_limit_H5"),
              dict(jobs[3], n_samples=128_000, seed=seed + 102, tag="M256_H5"),
              dict(jobs[3], n_samples=128_000, seed=seed + 102, M=512, tag="M512_H5"),
              dict(jobs[4], n_samples=128_000, seed=seed + 103, tag="M256_O5"),
              dict(jobs[4], n_samples=128_000, seed=seed + 103, M=512, tag="M512_O5")]
    with Pool(args.processes) as pool:
        results = pool.map(run_job, jobs + checks, chunksize=1)
    main_res, chk = results[:len(jobs)], results[len(jobs):]

    SECT = {"azimuthal_average": [0, 1, 2, 3], "sun_line_folded": [0, 2], "perpendicular_folded": [1, 3]}
    rc = 0.5 * (RHO_EDGES_KM[1:] + RHO_EDGES_KM[:-1])
    rcg = np.sqrt(RHO_EDGES_KM[1:] * RHO_EDGES_KM[:-1])
    out = {"method": __doc__.split("\n\n")[1], "rho_km": rcg.tolist(), "results": [], "checks": {},
           "inputs": {"campaign": L.rel(L.CAMPAIGN), "user_table": L.rel(S.USER),
                      "user_table_sha256": H.sha256(S.USER), "observations": L.rel(F4.OBS),
                      "observations_sha256": H.sha256(F4.OBS), "script": L.rel(__file__),
                      "script_sha256": H.sha256(Path(__file__)), "optical_depth_script_sha256": H.sha256(Path(OD.__file__))}}
    obs = {}
    obs = F4.read_obs()
    curves = {}
    for res in main_res:
        j = res["job"]
        c, key = j["case"], j["line"]
        d = runs[c]
        tagname = key if key == "H" else f"O_{'J2' if j['pops'][1] == 0 else 'statistical'}"
        entry = {"case": c, "line": tagname, "pops": j["pops"], "beta_bowen": j["beta"], "q_ratio": j["q_ratio"],
                 "n_samples": j["n_samples"], "seed": j["seed"], "phase_angle_deg": res["phase_angle_deg"],
                 "profile": res["profile"], "profile_sha256": res["profile_sha256"],
                 "conservation": {"injected": res["injected"], "escaped": res["escaped"], "nucleus": res["nucleus"],
                                  "left_after_kmax": res["left_after_kmax"],
                                  "relative_imbalance": (res["injected"] - res["escaped"] - res["nucleus"]
                                                         - res["left_after_kmax"]) / res["injected"]}}
        # (1) thin MC column vs run column (azimuthal average)
        _, _, th = ratio(res, SECT["azimuthal_average"])
        area = math.pi * (RHO_EDGES_KM[1:] ** 2 - RHO_EDGES_KM[:-1] ** 2) * 1e6
        ncol_run = d["cols"][key][f"Column Density {H.LINE[key] if key in H.LINE else H.KVB} [m^-2]"] * j["q_ratio"]
        nmc = th / area
        ref = H.loglog_interp(rcg * 1e3, d["b"], ncol_run)
        good = (rcg > 5) & (rcg < 1e6)
        entry["thin_column_mc_over_run"] = {"rho_km": rcg[good][::8].tolist(),
                                            "ratio": (nmc[good] / ref[good])[::8].round(4).tolist()}
        plotted = S.scaled(d, key, user[c])                  # the thin model of --user-table
        entry["thin_model_kind"] = "amps_brightness" if (key == "O" and user[c]["g"]["O"] is None) else "g_x_column"
        for sname, sec in SECT.items():
            C, err, _ = ratio(res, sec)
            ok = np.isfinite(C) & (C > 0)
            Cb = np.exp(np.interp(np.log(d["b"] / 1e3), np.log(rcg[ok]), np.log(C[ok])))
            corrected = plotted * Cb
            curves[c, tagname, sname] = corrected
            ob = obs[c, key]
            bins = []
            for k_, (a_, b_) in enumerate(zip(ob["xl"], ob["xu"])):
                thin_m = H.bin_average(d["b"], plotted, a_ * 1e8, b_ * 1e8)
                rt_m = H.bin_average(d["b"], corrected, a_ * 1e8, b_ * 1e8)
                bins.append({"bin": int(ob["bin"][k_]), "x_1e5km": float(ob["x"][k_]), "obs": float(ob["y"][k_]),
                             "thin_bin_mean": thin_m, "rt_bin_mean": rt_m, "rt_over_thin": rt_m / thin_m,
                             "thin_over_obs": thin_m / ob["y"][k_], "rt_over_obs": rt_m / ob["y"][k_]})
            entry[sname] = {"C": np.round(C, 4).tolist(), "C_err": np.round(err, 4).tolist(), "bins": bins,
                            "geomean_thin_over_obs": float(np.exp(np.mean(np.log([x["thin_over_obs"] for x in bins])))),
                            "geomean_rt_over_obs": float(np.exp(np.mean(np.log([x["rt_over_obs"] for x in bins]))))}
        out["results"].append(entry)
        b0 = entry["azimuthal_average"]["bins"][0]
        print(f"case {c} {tagname:14s} beta {j['beta']:.3f} imbalance {entry['conservation']['relative_imbalance']:.1e}; "
              f"bin 1 RT/thin: avg {b0['rt_over_thin']:.3f}, Sun line "
              f"{entry['sun_line_folded']['bins'][0]['rt_over_thin']:.3f}, perp "
              f"{entry['perpendicular_folded']['bins'][0]['rt_over_thin']:.3f}; bin 2 avg "
              f"{entry['azimuthal_average']['bins'][1]['rt_over_thin']:.3f}; thin-column check "
              f"{np.median(entry['thin_column_mc_over_run']['ratio']):.3f}")
    for res in chk:
        C, err, _ = ratio(res, [0, 1, 2, 3])
        out["checks"][res["job"]["tag"]] = {"C": np.round(C, 4).tolist(), "C_err": np.round(err, 4).tolist(),
                                            "imbalance": (res["injected"] - res["escaped"] - res["nucleus"]
                                                          - res["left_after_kmax"]) / res["injected"]}
    tl = np.array(out["checks"]["thin_limit_H5"]["C"])
    out["checks"]["thin_limit_max_abs_C_minus_1"] = float(np.nanmax(np.abs(tl - 1)))
    for a_, b_ in (("M256_H5", "M512_H5"), ("M256_O5", "M512_O5")):
        A, B = np.array(out["checks"][a_]["C"]), np.array(out["checks"][b_]["C"])
        m = (rcg > 3) & (rcg < 3e5) & np.isfinite(A) & np.isfinite(B)
        out["checks"][f"{a_}_vs_{b_}_max_abs_diff_3km_3e5km"] = float(np.max(np.abs(A[m] - B[m])))
    print("thin limit max |C-1|", out["checks"]["thin_limit_max_abs_C_minus_1"],
          "; M256 vs M512:", out["checks"]["M256_H5_vs_M512_H5_max_abs_diff_3km_3e5km"],
          out["checks"]["M256_O5_vs_M512_O5_max_abs_diff_3km_3e5km"])
    L.out_path("data/rt_correction.json").write_text(json.dumps(out, indent=1))

    # correction factors
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
    colors = {"azimuthal_average": "#0b0b0b", "sun_line_folded": "#d9480f", "perpendicular_folded": "#2a6fdb"}
    for ax, c in zip(axes, (3, 5)):
        for e in out["results"]:
            if e["case"] != c:
                continue
            ls = {"H": "-", "O_J2": "--", "O_statistical": ":"}[e["line"]]
            for sname, col in colors.items():
                C = np.array(e[sname]["C"], dtype=float)
                ax.semilogx(rcg, C, color=col, ls=ls, lw=1.6 if sname == "azimuthal_average" else 1.0,
                            label=f"{e['line']} {sname.replace('_', ' ')}")
        for a_, b_ in OD.OBS_BINS[c]:
            ax.axvspan(max(a_, 1.0), b_, color="#e4e3df", zorder=0)
        ax.axhline(1.0, color="#52514e", lw=0.8)
        ax.set_xlim(1, 1e6)
        ax.set_ylim(0.0, 1.6)
        ax.set_xlabel("projected distance from nucleus (km)")
        ax.set_title(f"case {c}: RT / optically thin brightness")
    axes[0].set_ylabel("C = B_RT / B_thin")
    axes[1].legend(fontsize=7, ncol=1, loc="lower right")
    fig.tight_layout()
    fig.savefig(L.out_path("figures/rt_correction.png"), dpi=150)
    plt.close(fig)



if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=" ".join(__doc__.split("\n\n")[0].split()))
    F4.add_arguments(parser)
    parser.add_argument("--processes", type=int, default=11, help="worker processes (default: 11 = jobs + checks)")
    parser.add_argument("--smoke", action="store_true", help="short test (case 5, 32k samples); writes nothing")
    args = parser.parse_args()
    F4.configure(args)
    smoke() if args.smoke else main(args)
