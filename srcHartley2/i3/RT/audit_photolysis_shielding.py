#!/usr/bin/env python3
"""Plan Step 10 (proposal section 3.6, simplified Mode B): photolysis-shielding audit of the AMPS runs (cases 3, 5).
2026-12-26. Post-processing only; no AMPS rerun; nothing here changes the RT results.

Question: the AMPS runs used unshielded (optically thin) photolysis rates everywhere. How much of the photolysis of
H2O, OH and CO2 happens where the coma itself absorbs the dissociating sunlight?

Method
- Solar spectrum: LISIRD FISM2 daily high-resolution irradiance (0.1-nm bins, 0.05-189.95 nm), mean over the days of
  the downloaded window (case 3: 2025-10-20..21; case 5: 2025-10-15..19), W m^-2 nm^-1 at 1 AU -> photons
  m^-2 s^-1 nm^-1 (x lambda / h c), / r_h^2. The spectrum ends at 190 nm (FISM2 product limit); the share of each
  thin rate from 180-190 nm is printed as an indicator of the missing long-wavelength part.
- Cross sections: Leiden photodissociation database (Heays et al. 2017), 0.1-nm files, interpolated linearly to the
  FISM2 bin centres; destruction = photodissociation + photoionisation; shielding opacity = photoabsorption of
  H2O + OH + CO2 (CO left out: discrete band lines, see rt_physics_data.CONTINUUM_SPECIES).
- Densities: the AMPS profiles of output 6 (optical_depth.profile), H2O and OH x q_user/q_run (the Figure-4 scaling,
  as in rt_full), CO2 not scaled; log-log interpolation, zero outside the sampled radii (optical_depth.at).
- Geometry: points (r, mu) with mu = cos(angle from the Sun direction); 160 radii log-spaced from the first AMPS H2O
  radius to 1e9 m, 48 Gauss-Legendre mu nodes; the column toward the Sun is summed on the rt_full.geometry nodes
  (asinh spacing, M = 512) of the ray from the point to the Sun; rays that hit the nucleus (radius = first AMPS
  radius) are in shadow and excluded from both the shielded and the thin sums (the 1-D AMPS rates have no shadow;
  the shadowed share is printed).
- Per point: J_thin = sum sigma_X F dlambda, J = sum sigma_X F exp(-tau(lambda)) dlambda, tau_J = -ln(J/J_thin).
Metrics (per case, per molecule X)
- share_tau_gt_0p05: fraction of the thin photolysis events (n_X J_thin r^2 dr dmu, sunlit) located where
  tau_J > 0.05 (proposal criterion: < 1 % -> the unshielded rates are adequate);
- event_deficit: 1 - (shielded events)/(thin events), sunlit volume within 1e9 m;
- r_tau1_sunward_km: radius on the sunward axis where tau_J = 1 (None if tau_J < 1 everywhere);
- J_thin at r_h from FISM2 + Leiden, next to the rate the run used (i3.in chemistry.rate.* / SA1982 OH rate).
Verdict per case: "consistent" if share_tau_gt_0p05 < 1 % for H2O, OH and CO2; otherwise "upstream update needed"
(the AMPS photolysis rates would need shielding; reported, not applied). Criteria declared before the first run.
Usage (compute node): python3 audit_photolysis_shielding.py --out DIR [--campaign DIR --np N --no-reference-check
  --user-table F] (run options of ../tools/make_qfit_comparison_linlog.py; default: the 2026-11-23 q-fit campaign).
  The FISM2 files are those of the case epochs of the 2026-11-23 campaign (FISM dict below); a rerun for other
  epochs needs new FISM2 files (download as in the campaign scripts/download_data.py) and a new FISM entry.
"""
import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import rt_physics_data as PD  # noqa: E402
import rt_full as R  # noqa: E402

OD = R.OD
H_PLANCK, C_LIGHT = 6.62607015e-34, 2.99792458e8
FISM = {3: PD.DATA / "fism2/fism2_daily_hr_0p05_190nm_20251020_20251021.csv",
        5: PD.DATA / "fism2/fism2_daily_hr_0p05_190nm_20251015_20251019.csv"}
SPECIES = ("H2O", "OH", "CO2")
RATE_KEYS = {"H2O": [], "OH": [], "CO2": []}          # filled from i3.in chemistry.rate.* by prefix
N_R, N_MU, M_RAY = 160, 48, 512
TAU_CRIT, SHARE_CRIT = 0.05, 0.01


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fism(case):
    """Mean FISM2 spectrum of the window: wavelength (nm, bin centres), photons m^-2 s^-1 nm^-1 at 1 AU, days."""
    rows = list(csv.reader(open(FISM[case])))[1:]
    a = np.array([[float(x) for x in r[:3]] for r in rows])
    days = sorted(set(a[:, 0].astype(int)))
    wl = np.unique(a[:, 1])
    E = np.zeros(len(wl))
    for dd in days:
        s = a[a[:, 0] == dd]
        E += np.interp(wl, s[:, 1], s[:, 2])
    E /= len(days)
    return wl, E * (wl * 1e-9) / (H_PLANCK * C_LIGHT), days


def leiden_full(sp):
    d = np.loadtxt(PD.DATA / f"leiden_photo/{sp}_0.1nm.txt", comments="#")
    destroy = d[:, 2] + (d[:, 3] if d.shape[1] > 3 else 0.0)
    return d[:, 0], d[:, 1], destroy


def run_case(case, base):
    run, out = base["run"], base["out"]
    ci = PD.case_inputs(run, case)
    rh = ci["rh_au"]
    wl, F1, days = fism(case)
    F = F1 / rh ** 2
    dl = np.gradient(wl)
    sig_abs, sig_des, rng = {}, {}, {}
    for sp in SPECIES:
        w, ab, de = leiden_full(sp)
        sig_abs[sp] = np.interp(wl, w, ab, left=0.0, right=0.0) * 1e-4
        sig_des[sp] = np.interp(wl, w, de, left=0.0, right=0.0) * 1e-4
        rng[sp] = [float(w[0]), float(w[-1])]
    prof = {sp: OD.profile(Path(run), sp, out) for sp in SPECIES}
    qf = {"H2O": base["q_ratio"], "OH": base["q_ratio"], "CO2": 1.0}
    r_nuc = float(prof["H2O"]["r"][0])
    r_edge = float(max(prof[sp]["r"][-1] for sp in SPECIES))
    rr_ = np.geomspace(r_nuc * 1.0001, 1e9, N_R)
    mu, wmu = np.polynomial.legendre.leggauss(N_MU)
    X = np.stack([np.outer(rr_, np.sqrt(1 - mu ** 2)).ravel(), np.zeros(N_R * N_MU), np.outer(rr_, mu).ravel()], 1)
    D = np.repeat(np.array([[0.0, 0.0, 1.0]]), len(X), 0)
    s, rm, cm, dt, blk = R.geometry(X, D, r_nuc, r_edge, M_RAY)
    col = {sp: np.sum(OD.at(prof[sp], rm.ravel())[0].reshape(rm.shape) * qf[sp] * dt, axis=1) for sp in SPECIES}
    nloc = {sp: OD.at(prof[sp], np.linalg.norm(X, axis=1))[0] * qf[sp] for sp in SPECIES}
    # optical depth per point and wavelength (P, W) in chunks
    res = {"rh_au": rh, "fism2_days_yyyyddd": days, "leiden_range_nm": rng, "shadow_fraction_volume": None,
           "molecules": {}}
    Jthin = {sp: float(np.sum(sig_des[sp] * F * dl)) for sp in SPECIES}
    J = {sp: np.zeros(len(X)) for sp in SPECIES}
    for a0 in range(0, len(X), 512):
        sl = slice(a0, a0 + 512)
        tau = sum(col[sp][sl, None] * sig_abs[sp][None, :] for sp in SPECIES)
        att = np.exp(-tau) * (F * dl)[None, :]
        for sp in SPECIES:
            J[sp][sl] = att @ sig_des[sp]
    lit = ~blk
    wvol = (np.outer(rr_ ** 2 * np.gradient(rr_), wmu)).ravel()      # r^2 dr dmu (the 2 pi cancels)
    res["shadow_fraction_volume"] = float(np.sum(wvol[blk]) / np.sum(wvol))
    sunward = np.argmax(mu)
    allok = True
    for sp in SPECIES:
        tJ = -np.log(np.maximum(J[sp], 1e-300) / Jthin[sp])
        ev0 = nloc[sp] * Jthin[sp] * wvol * lit
        ev = nloc[sp] * J[sp] * wvol * lit
        share = float(np.sum(ev0[tJ > TAU_CRIT]) / np.sum(ev0))
        deficit = float(1 - np.sum(ev) / np.sum(ev0))
        tsun = tJ.reshape(N_R, N_MU)[:, sunward]
        k1 = np.where(tsun >= 1.0)[0]
        r1 = float(rr_[k1[-1]] / 1e3) if k1.size else None
        k05 = np.where(tsun >= TAU_CRIT)[0]
        r05 = float(rr_[k05[-1]] / 1e3) if k05.size else None
        m180 = (wl >= 180.0)
        frac180 = float(np.sum((sig_des[sp] * F * dl)[m180]) / Jthin[sp])
        run_rates = {k: v for k, v in ci["k_at_rh"].items() if k.upper().startswith(sp.upper() + "_")}
        if sp == "OH":
            run_rates["OH_O_H_SA1982 (lumped, used for OH -> O + H)"] = ci["k_oh_diss_sa1982_at_rh"]
        ok = share < SHARE_CRIT
        allok &= ok
        res["molecules"][sp] = {"J_thin_fism2_leiden_s-1": Jthin[sp], "share_180_190nm_of_J_thin": frac180,
                                "run_rates_at_rh_s-1": run_rates, "share_tau_gt_0p05": share,
                                "event_deficit": deficit, "r_tau1_sunward_km": r1, "r_tau0p05_sunward_km": r05,
                                "criterion": f"share_tau_gt_0p05 < {SHARE_CRIT}", "status": "PASS" if ok else "FAIL"}
    res["verdict"] = "consistent" if allok else "upstream update needed"
    res["q_ratio"] = base["q_ratio"]
    res["profiles"] = {sp: {"file": str(prof[sp]["file"]), "sha256": prof[sp]["sha256"]} for sp in SPECIES}
    return res


def main():
    ap = argparse.ArgumentParser()
    R.F4.add_arguments(ap)        # --out and the common run options: --campaign --np --reference
    #                               --no-reference-check --user-table --obs (as rt_full.py)
    a = ap.parse_args()
    R.F4.configure(a)
    a.out.mkdir(parents=True, exist_ok=True)
    dst = a.out / "photolysis_shielding_audit.json"
    if dst.exists():
        raise SystemExit(f"{dst} exists; not overwritten")
    base = R.base_jobs()
    out = {"script": str(Path(__file__).resolve()), "script_sha256": sha(__file__),
           "inputs_sha256": {p.name: sha(p) for p in list(FISM.values()) +
                             [PD.DATA / f"leiden_photo/{sp}_0.1nm.txt" for sp in SPECIES]},
           "grid": {"n_r": N_R, "n_mu": N_MU, "ray_nodes": M_RAY, "r_max_m": 1e9},
           "criteria": {"tau_J": TAU_CRIT, "share": SHARE_CRIT}, "cases": {}}
    for c in (3, 5):
        out["cases"][str(c)] = run_case(c, base[c])
        rc = out["cases"][str(c)]
        for sp, m in rc["molecules"].items():
            print(f"case {c} {sp:3s}: J_thin {m['J_thin_fism2_leiden_s-1']:.3e} s-1 (run {m['run_rates_at_rh_s-1']}),"
                  f" share(tau_J>0.05) {m['share_tau_gt_0p05']:.4f}, deficit {m['event_deficit']:.4f},"
                  f" r(tau=1) {m['r_tau1_sunward_km']} km, r(tau=0.05) {m['r_tau0p05_sunward_km']} km,"
                  f" 180-190nm {m['share_180_190nm_of_J_thin']:.3f} -> {m['status']}")
        print(f"case {c}: shadow {rc['shadow_fraction_volume']:.2e}, verdict: {rc['verdict']}")
    dst.write_text(json.dumps(out, indent=1, default=float))
    print("wrote", dst)


if __name__ == "__main__":
    main()
