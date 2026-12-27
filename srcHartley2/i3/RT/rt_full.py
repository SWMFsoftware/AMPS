#!/usr/bin/env python3
"""Monte Carlo resonance-line RT of the H Ly-alpha and O I 130.4-nm brightness of cases 3 and 5 with the physics taken
from Comet_Radiative_Transfer_Proposal_v7.md (plan plan-for-review.md, accepted by the user 2026-12-26: "i accept
your recommendation; implement the proposal and then regenerate the plot showing original calculated brightness,
observed, old and new RT model").

This module does not replace rt_thick_correction.py (the 2026-12-23 RT, reference/rt_correction_20261223.json), which
stays unchanged and still reproduces that file exactly. With every option at its "legacy" value this module solves the
same problem with a faster estimator (one interval search per ray point for all fields, cumulative-product ray
nodes, sub-seeds) and must agree with it statistically (check K4 of make_rt_reference.py). The options (each off = legacy by default; FULL = the configuration of the figure):

  atomic   legacy | nist | koskinen   O I triplet f, lambda, branches (Step 2; rt_physics_data.o_triplet)
  pump     flat | solar               solar line shape: per-atom rate g_J(rdot + u.k_in) of each absorbing level from
                                      the AMPS tables (KVB2022 direct per J, SUMER Ly-beta Bowen per J, IKL2020 H Ly-a)
                                      (Step 3). flat: equal rates, Bowen = constant fraction beta of the run
  pops     J2 | statistical | evolved O 3P_J populations; evolved = rt_o_populations (Step 4) with
  jsplit   channel | statistical | relaxed     nascent split,  jflow vr | vrms  closure,  jcoll 0|1 collisions
  phase    iso | dipole               scattering phase function 1 + W (3 mu^2 - 1)/4: H Ly-a core W = 1/3, O I
                                      W_ij = w_i w_j, w = (0.1, -0.5, 1) for lower J = 2, 1, 0 (Step 5)
  bowen    unattenuated | attenuated  Ly-beta pump attenuated by O (its pump lines, populations p_J) and by H Ly-beta
                                      (H medium, line offset c (lambda_O - lambda_H)/lambda_H) and the continuum (Step 6)
  continuum 0 | 1                     H2O + CO2 + OH photoabsorption (Leiden) on every ray; absorption at interactions
                                      with probability kappa_c / (kappa_line + kappa_c) (Step 7)
  illum    directional | spherical    Sun direction of the run, or isotropic per atom (proposal core observable) (Step 8)
  sunflux  uniform | point            point-Sun flux (r_h / |r_h k_in + x|)^2 across the domain (Step 8)
  hmix     0 | 1                      H as a two-Gaussian mixture (from H2O at 27 km/s, from OH at 8 km/s) that keeps
                                      the AMPS moments n, V_r, T_par, T_tan (model, sensitivity only) (Step 9)

Estimator (as rt_thick_correction.py): first scatterings log-uniform in r, isotropic position (weight n r^3), each
scattering peeled off toward the observer of the run with the escape factor exp(-tau) at its frequency; images in
projected distance rho (88 bins) and four sectors. Tallies per (rho, sector):
  thick      RT brightness (all options)
  thin_full  the same atoms and weights with no attenuation: same pump, populations, phase function, flux variation
  thin_iso   as thin_full with isotropic scattering            -> P = thin_full / thin_iso (phase factor, a thin effect)
  thin_ref   atoms only (the legacy thin tally)                -> population/pump factor of the thin model
  thin_D, thin_B  direct and Bowen parts of thin_iso
The RT correction is C = thick / thin_full: the transfer effect relative to an optically thin model with the same
excitation physics. Thin-model factors (P for H; the population factor of O) are reported separately and are not part
of C (plan recommendation 1 and its O analogue: the user's g and Q already define the thin model).
Re-emission: the first re-emission is drawn isotropically and the direct part of the weight is multiplied by the
phase function (exact importance weighting; the Bowen part is isotropic); later re-emissions draw the direction from
the phase function by rejection, so the weight is conserved and the budget closes exactly:
  injected (after the first re-emission) = escaped + nucleus + continuum_absorbed + left.

Run (compute node of node001-024: the Monte Carlo reproduces only on the same CPU type):
  python3 rt_full.py --smoke --out DIR                                   short test (prints, writes nothing)
  python3 rt_full.py --out DIR --tag TAG [--names a,b] [--lines H|O] [--cases 3,5] [--processes 128]
     feature sets: feature_sets() (default: all); writes DIR/data/rt_full_TAG.json and refuses to overwrite.
     Production 2026-12-26: three jobs (H case 3, H case 5, O cases 3 and 5), 2.56 M samples per entry, 64 (H) or
     32 (O) sub-jobs, seed 20261226 (per entry: seed + 10 case + 1 for H / 2 for O): runs/prod1/run_prod.sh.
"""
import json
import math
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rt_physics_data as PD  # noqa: E402

RT_DIR = HERE if (HERE / "optical_depth.py").exists() else PD.ROOT / "srcHartley2/i3/RT"
sys.path.insert(0, str(RT_DIR))
import optical_depth as OD  # noqa: E402
import rt_o_populations as POP  # noqa: E402

S, L, H = OD.S, OD.L, OD.H
F4 = OD.F4
KB, AMU = OD.KB, OD.AMU
PI_E2_MEC = OD.PI_E2_MEC
RHO_EDGES_KM = np.geomspace(1.0, 4.0e6, 89)
NB = len(RHO_EDGES_KM) - 1
M_NODES = 256
K_MAX = 3000
BATCH = 4000
MASS = {"H": 1.00794, "O": 15.9994}
H_LYA_W2 = 1.0 / 3.0
O_W = np.array([0.1, -0.5, 1.0])                 # lower J = 2, 1, 0 (proposal section 1.3)
H_FAST_KM_S, H_SLOW_KM_S = None, None             # set from the run's excess energies in hmix_fields
TALLIES = ("thick", "thin_full", "thin_iso", "thin_ref", "thin_D", "thin_B")

LEGACY = dict(atomic="legacy", pump="flat", pops="J2", jsplit="channel", jflow="vr", jcoll=0, phase="iso",
              bowen="unattenuated", continuum=0, illum="directional", sunflux="uniform", hmix=0)
FULL = dict(atomic="nist", pump="solar", pops="evolved", jsplit="channel", jflow="vr", jcoll=0, phase="dipole",
            bowen="attenuated", continuum=1, illum="directional", sunflux="point", hmix=0)


# ================================================================================================ tables
class Table:
    """Fields on the AMPS radii R of the medium's species (the nodes of the legacy np.interp), interpolated exactly as
    the legacy code does: n log-log (stored as ln n), every other field linear in ln r, clamped at the ends.
    Step 1: instead of a binary search per field (four np.interp per ray point in the legacy code) the interval is
    found once per point from a uniform ln r bucket index (N_BUCKET cells) and a short forward search, and all fields
    are read at that interval. The result equals np.interp to round-off, also where the inner AMPS shells are noisy
    and where the profile repeats a radius (a zero-width interval is skipped, as np.interp does): test T1.
    (A first version read the nearest node of a uniform 65,536-node table; it failed T1 at the noisy inner shells,
    r < 5 km, max relative error 0.35, and was replaced, 2026-12-26.)"""

    N_BUCKET = 65536

    def __init__(self, R):
        self.r = np.asarray(R, float)
        if np.any(np.diff(self.r) < 0):
            raise ValueError("radii must not decrease")
        self.lr = np.log(self.r)
        self.n = len(self.r)
        self.lr0 = float(self.lr[0])
        self.db = (float(self.lr[-1]) - self.lr0) / self.N_BUCKET
        edges = self.lr0 + self.db * np.arange(self.N_BUCKET + 1)
        self.start = np.clip(np.searchsorted(self.lr, edges, side="right") - 1, 0, self.n - 2)
        # most nodes inside one bucket = forward steps needed
        nxt = np.clip(np.searchsorted(self.lr, edges[1:], side="right") - 1, 0, self.n - 2)
        self.steps = int(np.max(nxt - self.start[:-1])) + 1
        self.cols, self.names, self.logs = [], {}, set()

    def add(self, name, values, log=False):
        v = np.asarray(values, float)
        if log:
            v = np.log(np.maximum(v, 1e-300))
            self.logs.add(name)
        self.names[name] = len(self.cols)
        self.cols.append(v)

    def freeze(self):
        self.T = np.stack(self.cols, axis=1)            # (n, F)
        self._sub = {}

    def locate(self, r):
        """Interval index i (r_i <= r < r_{i+1}, clamped to [0, n-2]) and weight w in ln r (clamped to [0, 1])."""
        lr = np.log(r)
        k = np.clip(((lr - self.lr0) * (1.0 / self.db)).astype(np.int64), 0, self.N_BUCKET - 1)
        i = self.start[k]
        for _ in range(self.steps):
            adv = (lr >= self.lr[np.minimum(i + 1, self.n - 1)]) & (i < self.n - 2)
            if not adv.any():
                break
            i = i + adv
        l0, l1 = self.lr[i], self.lr[i + 1]
        w = np.clip((lr - l0) / np.where(l1 > l0, l1 - l0, 1.0), 0.0, 1.0)
        return i, w

    def _subtab(self, names):
        key = tuple(names)
        if key not in self._sub:
            self._sub[key] = np.ascontiguousarray(self.T[:, [self.names[n] for n in names]])
        return self._sub[key]

    def get_stack(self, i, w, names):
        """Fields 'names' at located points, stacked on a last axis (*i.shape, len(names))."""
        sub = self._subtab(names)
        a = sub[i]
        v = a + (sub[i + 1] - a) * w[..., None]
        for k, nm in enumerate(names):
            if nm in self.logs:
                v[..., k] = np.exp(v[..., k])
        return v

    def get(self, i, w, names):
        v = self.get_stack(i, w, names)
        return [v[..., k] for k in range(len(names))]


def legacy_profile_on(tab, p, q_ratio=1.0):
    """n (x q), vr, T_par, T_tan of an optical_depth.profile dict on the table radii: n log-log, others linear in ln r,
    zero density outside the sampled range (as optical_depth.at / the legacy Medium.at)."""
    if len(p["r"]) == len(tab.r) and np.array_equal(p["r"], tab.r):     # the table's own species: node values
        return p["n"] * q_ratio, p["vr"].copy(), p["tpar"].copy(), p["ttan"].copy()
    lrp = np.log(p["r"])
    r = tab.r
    inside = (r >= p["r"][0] * (1 - 1e-12)) & (r <= p["r"][-1] * (1 + 1e-12))
    n = np.where(inside, np.exp(np.interp(tab.lr, lrp, np.log(p["n"] * q_ratio))), 0.0)
    return n, np.interp(tab.lr, lrp, p["vr"]), np.interp(tab.lr, lrp, p["tpar"]), np.interp(tab.lr, lrp, p["ttan"])


# ================================================================================================ medium
class Medium:
    """Absorbing species of one line (H or O) on a Table: density, velocity distribution (one Gaussian, or the hmix
    mixture of two), O level populations p_J, continuum opacities (m^-1) of the lines."""

    def __init__(self, job):
        self.job = job
        opt = job["opt"]
        key = job["line"]
        run, out, c = Path(job["run"]), job["out"], job["case"]
        self.key = key
        self.mass = MASS[key]
        self.kom = KB / (self.mass * AMU)
        prof = OD.profile(run, key, out)
        self.prof_file, self.prof_sha = prof["file"], prof["sha256"]
        self.r_nuc, self.r_edge = float(prof["r"][0]), float(prof["r"][-1])
        tab = self.tab = Table(prof["r"])
        n, vr, tp, tt = legacy_profile_on(tab, prof, job["q_ratio"])
        self.ci = PD.case_inputs(run, c)
        # --- velocity distribution: components (frac, V, s2par, s2tan); legacy floors applied where used
        if opt["hmix"] and key == "H":
            comps = hmix_fields(run, out, c, tab, n, vr, tp, tt, self.kom)
        else:
            comps = [(np.ones_like(n), vr, self.kom * tp, self.kom * tt)]
        self.ncomp = len(comps)
        tab.add("n", n, log=True)
        for k, (fr, V, s2p, s2t) in enumerate(comps):
            tab.add(f"f{k}", fr)
            tab.add(f"V{k}", V)
            tab.add(f"sp{k}", s2p)
            tab.add(f"st{k}", s2t)
        # --- lines
        if key == "H":
            lam, f = (121.567e-9, 0.4164) if opt["atomic"] == "legacy" else PD.h_line("lya")
            self.lam = np.array([lam])
            self.S = np.array([PI_E2_MEC * f * lam])
            self.branch = np.array([1.0])
            self.pops_const = np.array([1.0])
            self.nlev = 1
            self.atomic_source = "legacy f = 0.4164" if opt["atomic"] == "legacy" else "NIST ASD H I 1s-2 multiplet"
        else:
            tr = PD.o_triplet(opt["atomic"])
            self.lam, self.branch = tr["lam"], tr["branch"]
            self.S = PI_E2_MEC * tr["f"] * tr["lam"]
            self.nlev = 3
            self.atomic_source = tr["source"]
        # --- populations (O)
        self.pop_info = None
        if key == "O":
            if opt["pops"] == "J2":
                P = np.array([1.0, 0.0, 0.0])[None, :].repeat(len(n), 0)
            elif opt["pops"] == "statistical":
                P = (np.array([5.0, 3.0, 1.0]) / 9)[None, :].repeat(len(n), 0)
            elif opt["pops"] == "evolved":
                res = POP.populations(run, out, c, opt["jsplit"], opt["jflow"], bool(opt["jcoll"]))
                lrp = np.log(res["r"])
                P = np.stack([np.interp(tab.lr, lrp, res["p"][:, j]) for j in range(3)], axis=1)
                self.pop_info = {k: res[k] for k in ("channels", "conservation_max_rel", "floor_fraction", "jsplit",
                                                     "jflow", "jcoll", "jpump", "rates")}
            else:
                raise ValueError(opt["pops"])
            for j in range(3):
                tab.add(f"p{j}", P[:, j])
            self.empty = [not np.any(P[:, j] > 0) for j in range(3)]
        else:
            tab.add("p0", np.ones_like(n))
            self.empty = [False]
        # --- continuum (m^-1) at each line (and the Bowen pump for O)
        self.cont = bool(opt["continuum"])
        lams = list(self.lam) + ([1025.76e-10] if key == "O" else [])
        self.cont_sigma = {}
        if self.cont:
            dens = {}
            for sp in PD.CONTINUUM_SPECIES:
                ps = OD.profile(run, sp, out)
                qf = job["q_ratio"] if sp in ("H2O", "OH") else 1.0     # make_scaled_columns rule: CO2 not scaled
                dens[sp] = legacy_profile_on(tab, ps, qf)[0]
            for il, lm in enumerate(lams):
                kc = np.zeros_like(n)
                for sp in PD.CONTINUUM_SPECIES:
                    sg = PD.sigma_abs_m2(sp, lm)
                    self.cont_sigma[f"{sp}@{lm * 1e9:.3f}nm"] = sg
                    kc += dens[sp] * sg
                tab.add(f"kc{il}", kc)
        else:
            for il in range(len(lams)):
                tab.add(f"kc{il}", np.zeros_like(n))
        # --- pumps
        self.pump = opt["pump"]
        if key == "H":
            hp = PD.h_pump(self.ci)
            self.pump_v, self.pump_D, self.pump_B = hp["v"], hp["rate"][None, :], None
        else:
            op = PD.o_pumps(self.ci)
            self.pump_v, self.pump_D, self.pump_B = op["v"], op["direct"], op["bowen"]
            self.bowen_lines = op["bowen_lines"]
            # Bowen pump: one line per lower level (components within 0.5 km/s merged: summed f, f-weighted lambda)
            SB = []
            for j in ("2", "1", "0"):
                ls = op["bowen_lines"][j]
                ft = sum(x[1] for x in ls)
                lw = sum(x[0] * x[1] for x in ls) / ft * 1e-10
                SB.append(PI_E2_MEC * ft * lw)
            self.SB = np.array(SB)
            lyb_lam, lyb_f = PD.h_line("lyb")
            ls2 = op["bowen_lines"]["2"]
            lam_o2 = sum(x[0] * x[1] for x in ls2) / sum(x[1] for x in ls2) * 1e-10
            self.dv_lyb = PD.C_M_S * (lam_o2 - lyb_lam) / lyb_lam          # m/s, O J=2 pump line red of H Ly-beta
            self.S_lyb = PI_E2_MEC * lyb_f * lyb_lam
        sc = float(job.get("sigma_scale", 1.0))         # thin-limit check: every opacity x sc
        self.S = self.S * sc
        if key == "O":
            self.SB = self.SB * sc
            self.S_lyb = self.S_lyb * sc
        for nm_ in list(tab.names):
            if nm_.startswith("kc"):
                tab.cols[tab.names[nm_]] = tab.cols[tab.names[nm_]] * sc
        tab.freeze()
        self.beta = job.get("beta", 0.0)
        self.pnames = [f"p{j}" for j in range(self.nlev)]
        self.kcnames = [f"kc{j}" for j in range(self.nlev)]
        P_all = tab.T[:, [tab.names[n] for n in self.pnames]]
        self.pconst = P_all[0].copy() if np.all(P_all == P_all[0][None, :]) else None

    # --------------------------------------------------------------------------------------------- kernels
    def fields(self, r):
        i, w = self.tab.locate(r)
        return i, w

    def kernel(self, i, w, c, v, sgn):
        """n * phi(v) at located points (N, M): sum over components of frac * Gaussian of the line-of-sight
        velocity, mean sgn V c, variance max(s2par c^2 + s2tan (1 - c^2), kom * 10 K) (legacy floor)."""
        c2 = c * c
        if self.ncomp == 1:
            n, V, sp, st = self.tab.get(i, w, ["n", "V0", "sp0", "st0"])
            s2 = np.maximum(sp * c2 + st * (1.0 - c2), self.kom * 10.0)
            dv = v[:, None] - sgn * V * c
            return n * np.exp(-0.5 * dv * dv / s2) / np.sqrt(2.0 * math.pi * s2)
        names = ["n"]
        for k in range(self.ncomp):
            names += [f"f{k}", f"V{k}", f"sp{k}", f"st{k}"]
        vals = self.tab.get(i, w, names)
        n = vals[0]
        out = 0.0
        for k in range(self.ncomp):
            fr, V, sp, st = vals[1 + 4 * k: 5 + 4 * k]
            s2 = np.maximum(sp * c2 + st * (1.0 - c2), self.kom * 10.0)
            dv = v[:, None] - sgn * V * c
            out = out + fr * np.exp(-0.5 * dv * dv / s2) / np.sqrt(2.0 * math.pi * s2)
        return n * out

    def kp_levels(self, i, w, kap):
        """sum over nodes of kap p_j per absorbing level j (N, nlev); kap = n phi dt at the nodes (N, M)."""
        if self.pconst is not None:
            return kap.sum(1)[:, None] * self.pconst[None, :]
        return np.einsum("nm,nmj->nj", kap, self.tab.get_stack(i, w, self.pnames))

    def tc_levels(self, i, w, dt):
        """Continuum optical depth at each line (N, nlev) (zero without continuum)."""
        if not self.cont:
            return 0.0
        return np.einsum("nm,nmj->nj", dt, self.tab.get_stack(i, w, self.kcnames))

    def tau_levels(self, i, w, kap, dt):
        """Optical depth at each line j for its own absorbers (N, nlev): S_j sum(kap p_j) + continuum."""
        return self.kp_levels(i, w, kap) * self.S[None, :] + self.tc_levels(i, w, dt)

    def line_nodes(self, i, w, la):
        """Population of the photon's line at the nodes (N, M) (1-D gather per photon line)."""
        if self.pconst is not None:
            return np.repeat(self.pconst[la][:, None], i.shape[1], 1)
        return np.take_along_axis(self.tab.get_stack(i, w, self.pnames), la[:, None, None], axis=2)[..., 0]

    def cont_nodes(self, i, w, la):
        return np.take_along_axis(self.tab.get_stack(i, w, self.kcnames), la[:, None, None], axis=2)[..., 0]

    def sample_u(self, x, rng, cond_k=None, cond_v=None):
        """Atom velocities at x (N x 3); optionally conditioned on u . k = v (exact Gaussian conditioning inside the
        component chosen with probability frac_k N_k(v))."""
        r = np.linalg.norm(x, axis=1)
        rh = x / r[:, None]
        i, w = self.tab.locate(r)
        names = []
        for k in range(self.ncomp):
            names += [f"f{k}", f"V{k}", f"sp{k}", f"st{k}"]
        vals = self.tab.get(i, w, names)
        N = len(x)
        if self.ncomp == 1:
            comp = np.zeros(N, int)
        else:
            if cond_k is None:
                pk = np.stack([vals[4 * k] for k in range(self.ncomp)], axis=1)
            else:
                rk = np.sum(rh * cond_k, axis=1)
                pk = []
                for k in range(self.ncomp):
                    fr, V, sp, st = vals[4 * k: 4 * k + 4]
                    s2 = np.maximum(sp * rk ** 2 + st * (1 - rk ** 2), self.kom * 10.0)
                    pk.append(fr * np.exp(-0.5 * (cond_v - V * rk) ** 2 / s2) / np.sqrt(s2))
                pk = np.stack(pk, axis=1)
            pk = pk / np.maximum(pk.sum(1, keepdims=True), 1e-300)
            comp = (rng.uniform(size=N)[:, None] > np.cumsum(pk, axis=1)).sum(1)
            comp = np.minimum(comp, self.ncomp - 1)
        sel = lambda a: np.choose(comp, a) if self.ncomp > 1 else a[0]  # noqa: E731
        V = sel([vals[4 * k + 1] for k in range(self.ncomp)])
        sp = sel([vals[4 * k + 2] for k in range(self.ncomp)])
        st = sel([vals[4 * k + 3] for k in range(self.ncomp)])
        sr, stt = np.sqrt(np.maximum(sp, self.kom * 10.0)), np.sqrt(np.maximum(st, self.kom * 10.0))
        g = rng.standard_normal(x.shape)
        z = stt[:, None] * g + ((sr - stt) * np.sum(rh * g, axis=1))[:, None] * rh
        u = V[:, None] * rh + z
        if cond_k is not None:
            rk = np.sum(rh * cond_k, axis=1)
            sk = stt[:, None] ** 2 * cond_k + ((sr ** 2 - stt ** 2) * rk)[:, None] * rh
            s2 = stt ** 2 + (sr ** 2 - stt ** 2) * rk ** 2
            u = u + sk * ((cond_v - np.sum(u * cond_k, axis=1)) / s2)[:, None]
        return u

    def density(self, r):
        i, w = self.tab.locate(r)
        n = self.tab.get(i, w, ["n"])[0]
        return np.where((r >= self.r_nuc) & (r <= self.r_edge), n, 0.0)

    def pops_at(self, r):
        i, w = self.tab.locate(r)
        return np.stack(self.tab.get(i, w, [f"p{j}" for j in range(self.nlev)]), axis=1)


def geometry(x, d, r_nuc, r_edge, M=M_NODES):
    """Nodes along x + t d (as the legacy Medium.ray): asinh spacing; returns s (N, M+1) from x, midpoint radii and
    cosines (N, M), segment lengths (N, M), nucleus-blocked flag."""
    t0 = np.sum(x * d, axis=1)
    pv = x - t0[:, None] * d
    p = np.linalg.norm(pv, axis=1)
    blocked = (p < r_nuc) & (t0 < 0.0)
    t_end = np.where(blocked, -np.sqrt(np.maximum(r_nuc ** 2 - p ** 2, 0.0)),
                     np.sqrt(np.maximum(r_edge ** 2 - p ** 2, 0.0)))
    t_end = np.maximum(t_end, t0)
    a = np.maximum(p, 0.2 * r_nuc)
    u0, u1 = np.arcsinh(t0 / a), np.arcsinh(t_end / a)
    # t = a sinh(u0 + k (u1 - u0)/M), k = 0..M, as the legacy code, with sinh from E_k = exp(u0) q^k (q = exp(du)):
    # one exp per ray and a cumulative product instead of M + 1 sinh per ray (relative rounding <= M eps)
    q = np.exp((u1 - u0) / M)
    E = np.empty((len(a), M + 1))
    E[:, 0] = np.exp(u0)
    E[:, 1:] = q[:, None]
    np.cumprod(E, axis=1, out=E)
    te = (0.5 * a)[:, None] * (E - 1.0 / E)
    te[:, 0], te[:, -1] = t0, t_end
    tm = 0.5 * (te[:, 1:] + te[:, :-1])
    r = np.sqrt(p[:, None] ** 2 + tm ** 2)
    return te - t0[:, None], r, tm / r, np.diff(te, axis=1), blocked


def cumtau(k):
    return np.concatenate([np.zeros((k.shape[0], 1)), np.cumsum(k, axis=1)], axis=1)


# ================================================================================================ hmix (Step 9)
def hmix_fields(run, out, case, tab, n, vr, tp, tt, kom):
    """Two-component H velocity distribution keeping the AMPS moments (model; sensitivity only).
    Fractions from a radial free-flight model of the two H sources of the run: H2O -> H + OH (speed from its excess
    energy 4.04 eV) and OH -> O + H (SA1982_VH, 0.36 eV): n_k(r) ~ int_r0^r r'^2 P_k dr' / (r^2 s_k), P_k = k n_parent.
    Component means V_k = V_r (1 + a (s_k/S1 - 1)), S1 = sum f s, a <= 1 chosen so that the radial variances stay
    positive; variances proportional to s_k^2 with the totals of the run (s2par: the mixture's radial variance
    including the spread of the means equals kom T_par; s2tan: kom T_tan)."""
    ci = PD.case_inputs(run, case)
    rows = {r_["reaction_id"]: r_ for r_ in _channels_csv()}
    mH, mOH, mH2O, mO = 1.00794, 17.00734, 18.01528, 15.9994
    ev = 1.602176634e-19
    e1, e2 = float(rows["H2O_H_OH"]["excess_energy_ev"]), 0.36   # 0.36 eV: the SA1982_VH reaction of the run (i3.conf)
    s1 = math.sqrt(2 * e1 * ev * (mOH / mH2O) / (mH * AMU))
    s2 = math.sqrt(2 * e2 * ev * (mO / mOH) / (mH * AMU))
    pW = OD.profile(run, "H2O", out)
    pH = OD.profile(run, "OH", out)
    nW = legacy_profile_on(tab, pW)[0]
    nOH = legacy_profile_on(tab, pH)[0]
    r = tab.r
    P1 = ci["k_at_rh"]["H2O_H_OH"] * nW
    P2 = ci["k_oh_diss_sa1982_at_rh"] * nOH
    cum = lambda P: np.concatenate([[0.0], np.cumsum(0.5 * (P[1:] * r[1:] ** 2 + P[:-1] * r[:-1] ** 2) * np.diff(r))])  # noqa: E731
    n1 = cum(P1) / s1
    n2 = cum(P2) / s2
    f1 = np.where(n1 + n2 > 0, n1 / np.maximum(n1 + n2, 1e-300), 1.0)
    f2 = 1.0 - f1
    S1 = f1 * s1 + f2 * s2
    S2 = f1 * s1 ** 2 + f2 * s2 ** 2
    var_par, var_tan = kom * np.maximum(tp, 10.0), kom * np.maximum(tt, 10.0)
    spread = np.maximum(S2 / S1 ** 2 - 1.0, 1e-300)
    a = np.minimum(1.0, np.sqrt(0.9 * var_par / np.maximum(vr ** 2 * spread, 1e-300)))
    V1 = vr * (1 + a * (s1 / S1 - 1))
    V2 = vr * (1 + a * (s2 / S1 - 1))
    mean2 = f1 * V1 ** 2 + f2 * V2 ** 2 - vr ** 2
    rem = np.maximum(var_par - mean2, 0.1 * var_par)
    sp1, sp2 = rem * s1 ** 2 / S2, rem * s2 ** 2 / S2
    st1, st2 = var_tan * s1 ** 2 / S2, var_tan * s2 ** 2 / S2
    return [(f1, V1, sp1, st1), (f2, V2, sp2, st2)]


def _channels_csv():
    import csv
    p = PD.ROOT / "srcHartley2/i3/reference/photochemistry_channels.csv"
    with p.open() as fh:
        return list(csv.DictReader(fh))


# ================================================================================================ geometry helpers
def aux(run, out):
    f = Path(run) / f"PT/plots/pic.O.brightness.s=2.out={out}.dat"
    vals = {}
    for ln in f.read_text().splitlines():
        if ln.startswith("DATASETAUXDATA"):
            k, v = ln.split(" ", 1)[1].split("=", 1)
            vals[k] = v.strip().strip('"')
        elif ln.startswith("ZONE"):
            break
    vec = lambda k: np.array([float(x) for x in vals[k].split()])  # noqa: E731
    return vec("HeliocentricRadialDirection"), vec("LineOfSightDirectionTowardObserver"), vec("ImpactParameterDirection")


def iso(n, rng):
    z = rng.uniform(-1.0, 1.0, n)
    ph = rng.uniform(0.0, 2 * math.pi, n)
    s = np.sqrt(1.0 - z * z)
    return np.stack([s * np.cos(ph), s * np.sin(ph), z], axis=1)


def tally_index(x, n_obs, e1, e2):
    rho_v = x - np.sum(x * n_obs, axis=1)[:, None] * n_obs
    rho = np.linalg.norm(rho_v, axis=1) / 1e3
    ib = np.clip(np.searchsorted(RHO_EDGES_KM, rho) - 1, -1, NB - 1)
    ib = np.where((rho < RHO_EDGES_KM[0]) | (rho >= RHO_EDGES_KM[-1]), -1, ib)
    phi = np.arctan2(np.sum(rho_v * e2, axis=1), np.sum(rho_v * e1, axis=1))
    sec = np.mod(np.round(phi / (math.pi / 2)).astype(int), 4)
    return ib, sec


def phase_fn(W, mu):
    return 1.0 + W * (3.0 * mu * mu - 1.0) / 4.0


def W_matrix(key, opt):
    """W[i, j]: polarizability factor for absorption from lower level i and emission to lower level j."""
    if opt["phase"] == "iso":
        return np.zeros((1, 1)) if key == "H" else np.zeros((3, 3))
    if key == "H":
        return np.array([[H_LYA_W2]])
    return np.outer(O_W, O_W)


def sample_phase_dir(kin, W, rng):
    """Directions drawn from 1 + W (3 mu^2 - 1)/4 about kin (rejection; W per photon)."""
    N = len(kin)
    out = np.empty((N, 3))
    todo = np.arange(N)
    pmax = 1.0 + np.abs(W) / 2.0
    while todo.size:
        k = iso(todo.size, rng)
        mu = np.sum(k * kin[todo], axis=1)
        acc = rng.uniform(size=todo.size) * pmax[todo] <= phase_fn(W[todo], mu)
        out[todo[acc]] = k[acc]
        todo = todo[~acc]
    return out


def interp_pump(v_grid, table, v_km_s):
    """Pump rate(s) at heliocentric velocities (km/s): linear on the 0.1 km/s grid, end values outside."""
    x = (v_km_s - v_grid[0]) / (v_grid[1] - v_grid[0])
    i = np.clip(np.floor(x).astype(np.int64), 0, len(v_grid) - 2)
    w = np.clip(x - i, 0.0, 1.0)
    return table[:, i] + (table[:, i + 1] - table[:, i]) * w[None, :]


# ================================================================================================ one sub-job
MEDIA = {}          # filled in the parent before the pool forks (copy-on-write in the workers)


def medium_key(job):
    o = job["opt"]
    return (job["case"], job["line"], round(job["q_ratio"], 12), o["atomic"], o["pops"], o["jsplit"], o["jflow"],
            o["jcoll"], o["continuum"], o["hmix"], o["pump"], o["bowen"], float(job.get("sigma_scale", 1.0)))


def get_medium(job):
    k = medium_key(job)
    if k not in MEDIA:
        MEDIA[k] = Medium(job)
        if job["line"] == "O" and job["opt"]["bowen"] == "attenuated":
            hj = dict(job, line="H", opt=dict(job["opt"], hmix=0, continuum=0))
            MEDIA[k].hmed = Medium(hj)
    return MEDIA[k]


def run_sub(job):
    """Monte Carlo of one sub-job: job dict (case, line, opt, q_ratio, beta, run, out, n_samples, n_sub, sub, seed)."""
    t_start = time.time()
    med = get_medium(job)
    opt = job["opt"]
    key = job["line"]
    rng = np.random.default_rng(np.random.SeedSequence([job["seed"], job["sub"]]))
    rhat, n_obs, e1 = aux(job["run"], job["out"])
    k_sun = rhat / np.linalg.norm(rhat)
    n_obs = n_obs / np.linalg.norm(n_obs)
    e1 = e1 - np.dot(e1, n_obs) * n_obs
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n_obs, e1)
    nlev = med.nlev
    MN = int(job.get("M", M_NODES))
    W = W_matrix(key, opt)
    branch = med.branch
    rh_m = med.ci["rh_au"] * PD.AU_M
    rdot = med.ci["rdot_km_s"]
    beta = job["beta"] if key == "O" else 0.0
    lnR = math.log(med.r_edge / med.r_nuc)
    N_tot = job["n_samples"]
    n_mine = int(math.ceil(N_tot / job["n_sub"]))
    T = {t: np.zeros((NB, 4)) for t in TALLIES}
    bud = dict(injected=0.0, escaped=0.0, nucleus=0.0, cont_absorbed=0.0, left=0.0, scatterings=0.0)
    done = 0
    while done < n_mine:
        N = min(BATCH, n_mine - done)
        done += N
        r = med.r_nuc * np.exp(rng.uniform(0.0, lnR, N))
        x = r[:, None] * iso(N, rng)
        Wt = med.density(r) * r ** 3 * lnR * 4 * math.pi / N_tot
        if opt["illum"] == "spherical":
            kin = iso(N, rng)
        else:
            kin = np.repeat(k_sun[None, :], N, 0)
        u = med.sample_u(x, rng)
        vin = np.sum(u * kin, axis=1)
        pops = med.pops_at(r)                                      # (N, nlev)
        # ---- per-atom excitation rates (unattenuated) per absorbing level: direct gD (N, nlev), Bowen gB (N, 3)
        if opt["pump"] == "solar":
            vh = rdot + vin / 1e3
            gD = interp_pump(med.pump_v, med.pump_D, vh).T            # (N, nlev)
            gB = interp_pump(med.pump_v, med.pump_B, vh).T if key == "O" else None
        else:
            gD = np.full((N, nlev), 1.0 - beta)
            gB = np.zeros((N, 3)) if key == "O" else None
            if key == "O":
                gB[:, 0] = beta
        tD = pops * gD                                                # thin direct weights per level
        tB = pops * gB if key == "O" else np.zeros((N, 1))
        if opt["sunflux"] == "point":
            fs = rh_m ** 2 / np.sum((rh_m * kin + x) ** 2, axis=1)
            tD = tD * fs[:, None]
            tB = tB * fs[:, None]
        # ---- attenuation of the sunlight (ray toward the Sun)
        s_, rr, cc, dt, blk = geometry(x, -kin, med.r_nuc, med.r_edge, MN)
        i_, w_ = med.tab.locate(rr)
        kap = med.kernel(i_, w_, cc, vin, -1.0) * dt
        kp = med.kp_levels(i_, w_, kap)                                   # (N, nlev)
        tau_D = kp * med.S[None, :] + med.tc_levels(i_, w_, dt)
        tau_D = np.where(blk[:, None], np.inf, tau_D)
        wD = tD * np.exp(-tau_D)
        if key == "O":
            if opt["bowen"] == "attenuated":
                tau_B = kp * med.SB[None, :]
                if med.cont:
                    kcb = med.tab.get(i_, w_, [f"kc{nlev}"])[0]
                    tau_B = tau_B + np.sum(kcb * dt, axis=1)[:, None]
                hm = med.hmed
                ih, wh = hm.tab.locate(rr)
                kh = hm.kernel(ih, wh, cc, vin - med.dv_lyb, -1.0) * dt
                tau_B[:, 0] += np.sum(kh, axis=1) * med.S_lyb
                tau_B = np.where(blk[:, None], np.inf, tau_B)
            else:                       # legacy: the Bowen part is neither attenuated nor shadowed by the nucleus
                tau_B = np.zeros((N, 3))
            wB = tB * np.exp(-tau_B)
        else:
            wB = np.zeros((N, 1))
        # ---- first scattering: tallies
        ib, sec = tally_index(x, n_obs, e1, e2)
        ok = ib >= 0
        mu_obs = np.sum(kin * n_obs, axis=1)
        s_, rr, cc, dt, blk = geometry(x, np.repeat(n_obs[None, :], N, 0), med.r_nuc, med.r_edge, MN)
        i_, w_ = med.tab.locate(rr)
        kap = med.kernel(i_, w_, cc, u @ n_obs, 1.0) * dt
        t_obs = med.tau_levels(i_, w_, kap, dt)
        esc_obs = np.where(blk[:, None], 0.0, np.exp(-t_obs))           # (N, nlev) per emitted line j
        ph = phase_fn(W[None, :, :], mu_obs[:, None, None])             # (N, i, j)
        Dpk = np.einsum("ni,nij->nj", wD, ph)                           # direct, attenuated, per emitted j (x b_j later)
        Dpk_thin = np.einsum("ni,nij->nj", tD, ph)
        Bsum, Bthin = wB.sum(1), tB.sum(1)
        thick1 = np.sum(branch[None, :] * esc_obs * (Dpk + Bsum[:, None]), axis=1)
        thin_full = np.sum(branch[None, :] * (Dpk_thin + Bthin[:, None]), axis=1)
        thin_iso = tD.sum(1) + Bthin
        for name, val in (("thick", thick1), ("thin_full", thin_full), ("thin_iso", thin_iso),
                          ("thin_ref", np.ones(N)), ("thin_D", tD.sum(1)), ("thin_B", Bthin)):
            np.add.at(T[name], (ib[ok], sec[ok]), (Wt * val)[ok])
        # ---- first re-emission: line j ~ branch, direction isotropic, direct part x phase(k_in . k_out)
        line = rng.choice(nlev, size=N, p=branch)
        kout = iso(N, rng)
        mu1 = np.sum(kin * kout, axis=1)
        wD_emit = np.einsum("ni,ni->n", wD, phase_fn(W[:, line].T, mu1[:, None]))
        w = Wt * (wD_emit + wB.sum(1))
        bud["injected"] += float(np.sum(w))
        # ---- photon random walk
        xa, ua, ka, la, wa = x, u, kout, line, w
        alive = np.where(w > 0)[0]
        xa, ua, ka, la, wa = xa[alive], ua[alive], ka[alive], la[alive], wa[alive]
        for _k in range(K_MAX):
            if len(wa) == 0:
                break
            v = np.sum(ua * ka, axis=1)
            free = np.array([med.empty[j] for j in range(nlev)])[la] & (not med.cont)
            if free.any():
                bud["escaped"] += float(np.sum(wa[free]))
                keep = ~free
                xa, ua, ka, la, wa, v = xa[keep], ua[keep], ka[keep], la[keep], wa[keep], v[keep]
                if len(wa) == 0:
                    break
            s_, rr, cc, dt, blk = geometry(xa, ka, med.r_nuc, med.r_edge, MN)
            i_, w_ = med.tab.locate(rr)
            kl = med.kernel(i_, w_, cc, v, 1.0) * (med.S[la][:, None] * dt)
            if med.pconst is None or np.any(med.pconst != 1.0):
                kl = kl * med.line_nodes(i_, w_, la)
            if med.cont:
                kc = med.cont_nodes(i_, w_, la) * dt
                cum = cumtau(kl + kc)
            else:
                kc = None
                cum = cumtau(kl)
            tstar = -np.log(rng.uniform(0.0, 1.0, len(wa)))
            hit = cum[:, -1] > tstar
            gone = ~hit
            bud["escaped"] += float(np.sum(wa[gone & ~blk]))
            bud["nucleus"] += float(np.sum(wa[gone & blk]))
            h = np.where(hit)[0]
            if h.size == 0:
                xa = xa[:0]
                wa = wa[:0]
                break
            j = np.argmax(cum[h] >= tstar[h][:, None], axis=1)
            c0, c1 = cum[h, j - 1], cum[h, j]
            fr = (tstar[h] - c0) / np.maximum(c1 - c0, 1e-300)
            sh = s_[h, j - 1] + fr * (s_[h, j] - s_[h, j - 1])
            # continuum or line at the interaction segment (j-1)
            if kc is not None:
                pscat = kl[h, j - 1] / np.maximum(kl[h, j - 1] + kc[h, j - 1], 1e-300)
                absb = rng.uniform(size=h.size) >= pscat
                bud["cont_absorbed"] += float(np.sum(wa[h][absb]))
                h = h[~absb]
                sh = sh[~absb]
                if h.size == 0:
                    xa = xa[:0]
                    wa = wa[:0]
                    break
            xn = xa[h] + sh[:, None] * ka[h]
            kabs = ka[h]
            un = med.sample_u(xn, rng, kabs, v[h])
            labs = la[h]
            wn = wa[h]
            bud["scatterings"] += float(np.sum(wn))
            # peel-off
            Nn = len(h)
            s2_, rr, cc, dt, blk = geometry(xn, np.repeat(n_obs[None, :], Nn, 0), med.r_nuc, med.r_edge, MN)
            i_, w_ = med.tab.locate(rr)
            kap = med.kernel(i_, w_, cc, un @ n_obs, 1.0) * dt
            t_obs = med.tau_levels(i_, w_, kap, dt)
            esc = np.where(blk[:, None], 0.0, np.exp(-t_obs))
            muo = np.sum(kabs * n_obs, axis=1)
            phj = phase_fn(W[labs, :], muo[:, None])                     # (Nn, j)
            val = wn * np.sum(branch[None, :] * phj * esc, axis=1)
            ib2, sec2 = tally_index(xn, n_obs, e1, e2)
            ok2 = ib2 >= 0
            np.add.at(T["thick"], (ib2[ok2], sec2[ok2]), val[ok2])
            # re-emission
            newl = rng.choice(nlev, size=Nn, p=branch)
            Wl = W[labs, newl]
            kn = sample_phase_dir(kabs, Wl, rng) if np.any(Wl != 0) else iso(Nn, rng)
            xa, ua, ka, la, wa = xn, un, kn, newl, wn
        bud["left"] += float(np.sum(wa)) if len(wa) else 0.0
    return {"key": job["key"], "sub": job["sub"], "tallies": {k: v.tolist() for k, v in T.items()}, "budget": bud,
            "seconds": time.time() - t_start, "host": os.uname().nodename}


# ================================================================================================ jobs, aggregation
def base_jobs(user_table=None):
    """Case data shared by all jobs: q_ratio, beta (legacy definition), run, out (converged SA1982_VH outputs)."""
    user = S.read_user()
    base = {}
    for c in (3, 5):
        d = H.load(L.RUNS[c], c, L.output_of(c))
        if d["variants"].get("OH_LOSS") != "SA1982_VH" or not d["converged"]:
            raise SystemExit(f"case {c}: not the converged SA1982_VH output")
        qr = user[c]["q"] / d["q_h2o"]
        bk, bb = (d["cols"]["O"][f"Brightness {H.KVB} [R]"], d["cols"]["O"][f"Brightness {H.BOWEN} [R]"])
        sel = d["b"] <= 1e8
        beta = float(np.trapezoid(bb[sel], d["b"][sel]) / np.trapezoid((bk + bb)[sel], d["b"][sel]))
        base[c] = {"case": c, "q_ratio": qr, "beta": beta, "run": str(L.RUNS[c]), "out": d["out"], "d": d,
                   "user": user[c]}
    return base


def make_job(base, c, line, opt, n_samples, n_sub, seed, name):
    b = base[c]
    o = dict(LEGACY)
    o.update(opt)
    return {"key": f"{name}|case{c}|{line}", "name": name, "case": c, "line": line, "opt": o, "q_ratio": b["q_ratio"],
            "beta": b["beta"], "run": b["run"], "out": b["out"], "n_samples": n_samples, "n_sub": n_sub, "seed": seed}


def combine(subs, n_sub):
    tot = {t: np.zeros((NB, 4)) for t in TALLIES}
    per = []
    bud = {}
    for s in subs:
        tl = {t: np.array(v) for t, v in s["tallies"].items()}
        for t in TALLIES:
            tot[t] += tl[t]
        per.append(tl)
        for k, v in s["budget"].items():
            bud[k] = bud.get(k, 0.0) + v
    return tot, per, bud


SECT = {"azimuthal_average": [0, 1, 2, 3], "sun_line_folded": [0, 2], "perpendicular_folded": [1, 3]}


def ratio_err(tot, per, num, den, sec):
    a = tot[num][:, sec].sum(1)
    b = tot[den][:, sec].sum(1)
    C = a / np.where(b > 0, b, np.nan)
    g = np.array([p[num][:, sec].sum(1) / np.where(p[den][:, sec].sum(1) > 0, p[den][:, sec].sum(1), np.nan)
                  for p in per])
    with np.errstate(invalid="ignore"):
        err = np.nanstd(g, axis=0, ddof=1) / np.sqrt(np.sum(np.isfinite(g), axis=0).clip(1)) if len(g) > 1 else np.full(g.shape[1], np.nan)
    return C, err


def bin_values(base, c, key, rho, C, user):
    """Bin means of the thin model of --user-table and of thin x C over the IUVS bins (as rt_thick_correction)."""
    d = base[c]["d"]
    obs = F4.read_obs()[c, key]
    plotted = S.scaled(d, key, user)
    ok = np.isfinite(C) & (C > 0)
    Cb = np.exp(np.interp(np.log(d["b"] / 1e3), np.log(rho[ok]), np.log(C[ok])))
    corr = plotted * Cb
    rows = []
    for k_, (a_, b_) in enumerate(zip(obs["xl"], obs["xu"])):
        t = H.bin_average(d["b"], plotted, a_ * 1e8, b_ * 1e8)
        rt = H.bin_average(d["b"], corr, a_ * 1e8, b_ * 1e8)
        rows.append({"bin": int(obs["bin"][k_]), "x_1e5km": float(obs["x"][k_]), "obs": float(obs["y"][k_]),
                     "thin_bin_mean": t, "rt_bin_mean": rt, "rt_over_thin": rt / t, "thin_over_obs": t / obs["y"][k_],
                     "rt_over_obs": rt / obs["y"][k_]})
    return rows


def bin_factor(base, c, key, rho, F, user):
    """Thin-brightness-weighted bin mean of a rho-dependent factor F (e.g. the phase or population factor)."""
    rows = bin_values(base, c, key, rho, F, user)
    return [r_["rt_over_thin"] for r_ in rows]


# ================================================================================================ sets
def feature_sets():
    """Name -> (options changed from LEGACY, lines). 'legacy' = the 2026-12-23 physics with the new estimator."""
    F = {
        "legacy": ({}, ("H", "O")),
        "atomic_nist": ({"atomic": "nist"}, ("H", "O")),
        "atomic_koskinen": ({"atomic": "koskinen"}, ("O",)),
        "pump_solar": ({"pump": "solar"}, ("H", "O")),
        "pops_evolved": ({"pops": "evolved"}, ("O",)),
        "pops_evolved_vrms": ({"pops": "evolved", "jflow": "vrms"}, ("O",)),
        "pops_evolved_coll": ({"pops": "evolved", "jcoll": 1}, ("O",)),
        "pops_evolved_statistical": ({"pops": "evolved", "jsplit": "statistical"}, ("O",)),
        "pops_statistical": ({"pops": "statistical"}, ("O",)),
        "phase_dipole": ({"phase": "dipole"}, ("H", "O")),
        "bowen_attenuated": ({"bowen": "attenuated"}, ("O",)),
        "continuum": ({"continuum": 1}, ("H", "O")),
        "illum_spherical": ({"illum": "spherical"}, ("H", "O")),
        "sunflux_point": ({"sunflux": "point"}, ("H", "O")),
        "hmix": ({"hmix": 1}, ("H",)),
        "full": (FULL, ("H", "O")),
        "full_spherical": (dict(FULL, illum="spherical"), ("H", "O")),
        "full_pops_relaxed": (dict(FULL, jsplit="relaxed"), ("O",)),
        "full_pops_coll": (dict(FULL, jcoll=1), ("O",)),
        "full_pops_vrms": (dict(FULL, jflow="vrms"), ("O",)),
        "full_pops_statistical": (dict(FULL, jsplit="statistical"), ("O",)),
        "full_pops_J2": (dict(FULL, pops="J2"), ("O",)),                     # bracket: all O in 3P2 (legacy assumption)
        "full_koskinen": (dict(FULL, atomic="koskinen"), ("O",)),
        "full_hmix": (dict(FULL, hmix=1), ("H",)),
        # checks
        "check_thin_limit_full": (FULL, ("H", "O"), {"sigma_scale": 1e-6, "n_factor": 0.25}),
        "check_M256_full": (FULL, ("H", "O"), {"n_factor": 0.25}),
        "check_M512_full": (FULL, ("H", "O"), {"M": 512, "n_factor": 0.25}),
    }
    return F


def main(args):
    base = base_jobs()
    sets = feature_sets()
    names = args.names.split(",") if args.names else list(sets)
    jobs = []
    cases = [int(x) for x in args.cases.split(",")]
    for nm in names:
        opt, lines = sets[nm][:2]
        extra = sets[nm][2] if len(sets[nm]) > 2 else {}
        for c in cases:
            for line in lines:
                if args.lines and line not in args.lines.split(","):
                    continue
                ns = args.n_h if line == "H" else args.n_o
                nsub = args.sub_h if line == "H" else args.sub_o
                ns = int(ns * extra.get("n_factor", 1.0))
                seed = args.seed + 10 * c + (1 if line == "H" else 2)          # common seeds across features
                j = make_job(base, c, line, opt, ns, nsub, seed, nm)
                j.update({k: v for k, v in extra.items() if k in ("M", "sigma_scale")})
                jobs.append(j)
    t0 = time.time()
    for j in jobs:                                   # media built once in the parent, shared by fork
        get_medium(j)
    print(f"media built: {len(MEDIA)} in {time.time() - t0:.0f} s", flush=True)
    subs = [dict(j, sub=s) for j in jobs for s in range(j["n_sub"])]
    subs.sort(key=lambda s: 0 if s["line"] == "H" else 1)                  # long H sub-jobs first
    out_dir = Path(args.out)
    (out_dir / "data").mkdir(parents=True, exist_ok=True)
    results = {}
    import multiprocessing as mp
    with mp.get_context("fork").Pool(args.processes) as pool:
        for k, res in enumerate(pool.imap_unordered(run_sub, subs, chunksize=1)):
            results.setdefault(res["key"], []).append(res)
            if (k + 1) % 50 == 0:
                print(f"{k + 1}/{len(subs)} sub-jobs, {time.time() - t0:.0f} s", flush=True)
    rho = np.sqrt(RHO_EDGES_KM[1:] * RHO_EDGES_KM[:-1])
    outj = {"method": __doc__, "rho_km": rho.tolist(), "legacy_options": LEGACY, "full_options": FULL,
            "results": [], "inputs": provenance(base)}
    for j in jobs:
        # sum in sub-job order, not in completion order: the totals are then bitwise independent of the process
        # count and of timing (added 2026-12-26 after the production run, which summed in completion order: its
        # totals can differ from a rerun in the last bits only)
        subs_j = sorted(results[j["key"]], key=lambda r_: r_["sub"])
        tot, per, bud = combine(subs_j, j["n_sub"])
        med = get_medium(j)
        c, key = j["case"], j["line"]
        u = base[c]["user"]
        e = {"name": j["name"], "case": c, "line": key, "options": j["opt"], "n_samples": j["n_samples"],
             "M": j.get("M", M_NODES), "sigma_scale": j.get("sigma_scale", 1.0),
             "n_sub": j["n_sub"], "seed": j["seed"], "q_ratio": j["q_ratio"], "beta_bowen_run": j["beta"],
             "profile": med.prof_file, "profile_sha256": med.prof_sha, "atomic_source": med.atomic_source,
             "pop_info": med.pop_info, "continuum_sigma_m2": med.cont_sigma,
             "budget": bud, "relative_imbalance": (bud["injected"] - bud["escaped"] - bud["nucleus"]
                                                   - bud["cont_absorbed"] - bud["left"]) / bud["injected"],
             "cpu_seconds": float(sum(s["seconds"] for s in subs_j)), "hosts": sorted({s["host"] for s in subs_j})}
        for sname, sec in SECT.items():
            C, err = ratio_err(tot, per, "thick", "thin_full", sec)
            ent = {"C": np.round(C, 5).tolist(), "C_err": np.round(err, 5).tolist(),
                   "bins": bin_values(base, c, key, rho, C, u)}
            # bin-mean RT/thin of each sub-job (its own C), spread / sqrt(G) = error of the bin value
            gb = []
            for pg in per:
                Cg = pg["thick"][:, sec].sum(1) / np.where(pg["thin_full"][:, sec].sum(1) > 0,
                                                           pg["thin_full"][:, sec].sum(1), np.nan)
                ok_ = np.isfinite(Cg) & (Cg > 0)
                if ok_.sum() > 10:
                    gb.append([r_["rt_over_thin"] for r_ in bin_values(base, c, key, rho, Cg, u)])
            gb = np.array(gb)
            for kb, r_ in enumerate(ent["bins"]):
                r_["rt_over_thin_err"] = float(np.std(gb[:, kb], ddof=1) / math.sqrt(len(gb))) if len(gb) > 1 else None
            if sname == "azimuthal_average":
                P, _ = ratio_err(tot, per, "thin_full", "thin_iso", sec)
                pf, _ = ratio_err(tot, per, "thin_iso", "thin_ref", sec)
                fB, _ = ratio_err(tot, per, "thin_B", "thin_iso", sec)
                Cref, eref = ratio_err(tot, per, "thick", "thin_ref", sec)
                ent.update({"phase_factor_P": np.round(P, 5).tolist(), "excitation_per_atom": pf.tolist(),
                            "bowen_fraction_thin": np.round(fB, 5).tolist(),
                            "C_vs_thin_ref": np.round(Cref, 5).tolist(), "C_vs_thin_ref_err": np.round(eref, 5).tolist(),
                            "bin_phase_factor_P": bin_factor(base, c, key, rho, P, u)})
            e[sname] = ent
        outj["results"].append(e)
        b = e["azimuthal_average"]["bins"]
        print(f"{j['name']:26s} case {c} {key}: bin1 C {b[0]['rt_over_thin']:.4f} bin2 {b[1]['rt_over_thin']:.4f} "
              f"imbalance {e['relative_imbalance']:.1e} cpu {e['cpu_seconds']:.0f} s", flush=True)
    p = out_dir / "data" / f"rt_full_{args.tag}.json"
    if p.exists():
        raise SystemExit(f"{p} exists: outputs are never overwritten")
    p.write_text(json.dumps(outj, indent=1))
    print("wrote", p, f"{time.time() - t0:.0f} s")


def provenance(base):
    files = [Path(__file__), Path(PD.__file__), Path(POP.__file__), Path(OD.__file__)]
    # data files read through rt_physics_data.DATA (reference/physics_data/; key "proposal_data" until 2026-12-27)
    data = sorted(PD.DATA.rglob("*")) if PD.DATA.exists() else []
    return {"scripts": {str(f): H.sha256(f) for f in files},
            "physics_data": {str(f.relative_to(HERE)): H.sha256(f) for f in data if f.is_file()},
            "user_table": L.rel(S.USER), "user_table_sha256": H.sha256(S.USER), "campaign": L.rel(L.CAMPAIGN),
            "observations": L.rel(F4.OBS), "observations_sha256": H.sha256(F4.OBS),
            "runs": {c: base[c]["run"] for c in base}}


def smoke(args):
    base = base_jobs()
    for nm, line in (("legacy", "H"), ("legacy", "O"), ("full", "H"), ("full", "O")):
        opt = feature_sets()[nm][0]
        job = dict(make_job(base, 5, line, opt, args.n_smoke, 1, 1, nm), sub=0)
        t = time.time()
        get_medium(job)
        tb = time.time() - t
        res = run_sub(job)
        tot, per, bud = combine([res], 1)
        C, _ = ratio_err(tot, per, "thick", "thin_full", [0, 1, 2, 3])
        rho = np.sqrt(RHO_EDGES_KM[1:] * RHO_EDGES_KM[:-1])
        pick = [int(np.argmin(abs(rho - v))) for v in (10, 100, 1e3, 1e4, 1e5)]
        imb = (bud["injected"] - bud["escaped"] - bud["nucleus"] - bud["cont_absorbed"] - bud["left"]) / bud["injected"]
        print(nm, line, f"build {tb:.1f} s run {res['seconds']:.1f} s imbalance {imb:.1e}",
              "C", [(round(float(rho[i])), round(float(C[i]), 3)) for i in pick], flush=True)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="proposal-physics Monte Carlo RT (see module docstring)")
    F4.add_arguments(ap)
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--n-smoke", type=int, default=32000)
    ap.add_argument("--names", default="", help="comma-separated feature sets (default: all)")
    ap.add_argument("--tag", default="run")
    ap.add_argument("--processes", type=int, default=os.cpu_count())
    ap.add_argument("--n-h", type=int, default=2_560_000)
    ap.add_argument("--n-o", type=int, default=2_560_000)
    ap.add_argument("--sub-h", type=int, default=64)
    ap.add_argument("--sub-o", type=int, default=32)
    ap.add_argument("--seed", type=int, default=20261226)
    ap.add_argument("--cases", default="3,5")
    ap.add_argument("--lines", default="", help="restrict to H or O")
    a = ap.parse_args()
    F4.configure(a)
    smoke(a) if a.smoke else main(a)
