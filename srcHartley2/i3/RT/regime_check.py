#!/usr/bin/env python3
"""Plan Step 0: regime check of the assumptions of rt_full.py for cases 3 and 5 (2026-12-26). Post-processing only.

Quantities (all from the AMPS output-6 profiles of the converged SA1982_VH runs, H2O/OH/H/O x q_user/q_run as in
rt_full; constants and A values from rt_physics_data / NIST ASD):
 1. a tau0: Voigt damping a = A_tot lambda / (4 pi b), b = sqrt(2 k T / m) (T = (T_par + 2 T_tan)/3 at the radius),
    times the radial line-centre optical depth from the first AMPS radius to the edge, tau0 = int S n / (sqrt(pi) b) dr
    with the bulk-velocity shift ignored (upper bound). Criterion of the Doppler-core (no-damping-wing) treatment:
    a tau0 < 1 (wing photons carry < ~ a tau0 of the escape); reported per line (H Ly-a; O 130.217 nm with all O in
    3P2, upper bound of every triplet line).
 2. stimulated emission: photon occupation number of the solar radiation at line centre, n = I_nu c^2 / (2 h nu^3),
    from the case's line-centre pump rate g (rt_physics_data pumps at the comet's heliocentric velocity):
    photon flux per Hz = g / (pi e^2 f / m_e c), I = flux / Omega_sun(r_h). Criterion: n < 1e-6 (negligible).
 3. upper-level quenching: total collision frequency of an H or O atom with the coma (AMPS "Coll Freq(*)" columns,
    per volume, divided by the atom density; a gas-kinetic upper bound of the quenching rate) vs the upper-level
    radiative rate A_tot. Criterion: max_r nu / A_tot < 1e-3 (collisional de-excitation negligible).
 4. fine-structure relaxation of O(3P): the same collision frequency vs A(3P1->3P2) = 8.91e-5 s^-1 and vs the
    flow rate V_r / r; reports the outermost radius where nu > A_63 and where nu > V_r / r (inside it collisions
    could relax the J populations if every collision changed J: the jcoll=1 bracket of rt_full).
Output: <out>/regime_check.json and a printed table.
Usage (compute node): python3 regime_check.py --out DIR [--campaign DIR --np N --no-reference-check --user-table F]
(the run options are those of ../tools/make_qfit_comparison_linlog.py; default: the 2026-11-23 q-fit campaign)
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
import rt_physics_data as PD  # noqa: E402
import rt_o_populations as POP  # noqa: E402
import rt_full as R  # noqa: E402

OD = R.OD
R_SUN_M, AU_M = 6.957e8, 1.495978707e11
E2_MEC_CGS = 0.02654008                 # pi e^2 / (m_e c), cm^2 Hz
A_TOT = {"H": 6.2649e8, "O": None}      # H 2p total A (NIST); O 3S1 from the NIST triplet A values


def main():
    ap = argparse.ArgumentParser()
    R.F4.add_arguments(ap)        # --out and the common run options: --campaign --np --reference
    #                               --no-reference-check --user-table --obs (as rt_full.py)
    a = ap.parse_args()
    R.F4.configure(a)
    a.out.mkdir(parents=True, exist_ok=True)
    dst = a.out / "regime_check.json"
    if dst.exists():
        raise SystemExit(f"{dst} exists")
    base = R.base_jobs()
    tr = PD.o_triplet("nist")
    A_TOT["O"] = float(np.sum(tr["A"]))
    lam_h, f_h = PD.h_line("lya")
    res = {"criteria": {"a_tau0": "< 1", "occupation": "< 1e-6", "quench_ratio": "< 1e-3"}, "cases": {}}
    for c in (3, 5):
        b = base[c]
        run, out, q = Path(b["run"]), b["out"], b["q_ratio"]
        ci = PD.case_inputs(run, c)
        rh = ci["rh_au"]
        om = math.pi * (R_SUN_M / (rh * AU_M)) ** 2
        hp = PD.h_pump(ci)
        op = PD.o_pumps(ci)
        g_h = float(np.interp(ci["rdot_km_s"], hp["v"], hp["rate"]))
        g_o = float(np.interp(ci["rdot_km_s"], op["v"], op["direct"][0]))
        rc = res["cases"][str(c)] = {}
        for key, lam, f, g, mass in (("H", lam_h, f_h, g_h, R.MASS["H"]),
                                     ("O", tr["lam"][0], tr["f"][0], g_o, R.MASS["O"])):
            p = OD.profile(run, key, out)
            r = p["r"]
            n = p["n"] * q
            T = (p["tpar"] + 2 * p["ttan"]) / 3
            bth = np.sqrt(2 * R.KB * np.maximum(T, 10.0) / (mass * R.AMU))
            S = R.PI_E2_MEC * f * lam
            kap0 = S * n / (math.sqrt(math.pi) * bth)
            tau0 = float(np.trapezoid(kap0, r))
            aD = A_TOT[key] * lam / (4 * math.pi * bth)
            a_in = float(aD[0])
            atau = float(np.max(aD) * tau0)
            nu_hz = 2.99792458e8 / lam
            occ = (g / (E2_MEC_CGS * f)) / om * (2.99792458e10) ** 2 / (2 * nu_hz ** 2)
            pr = POP.read_profile(POP.profile_file(run, key, out))
            cf = sum(np.asarray(pr[k], float) for k in pr if k.startswith("Coll Freq("))
            nloc = np.asarray(pr["Number Density[1/m^3]"], float)
            nu = np.where(nloc > 0, cf / np.maximum(nloc, 1e-300), 0.0)
            rr = np.asarray(pr["X"], float)
            ent = {"tau0_radial_line_centre": tau0, "a_inner": a_in, "a_tau0_upper": atau,
                   "a_tau0_status": "PASS" if atau < 1 else "FAIL",
                   "occupation_number": occ, "occupation_status": "PASS" if occ < 1e-6 else "FAIL",
                   "nu_coll_max_s-1": float(nu.max()), "A_upper_s-1": A_TOT[key],
                   "quench_ratio_max": float(nu.max() / A_TOT[key]),
                   "quench_status": "PASS" if nu.max() / A_TOT[key] < 1e-3 else "FAIL",
                   "pump_line_centre_s-1": g}
            if key == "O":
                V = np.abs(np.interp(rr, r, p["vr"]))
                a63 = PD.o_level_rates()["3P1", "3P2"]
                k1 = np.where(nu > a63)[0]
                k2 = np.where(nu > V / rr)[0]
                ent["r_nu_gt_A63_outer_km"] = float(rr[k1[-1]] / 1e3) if k1.size else None
                ent["r_nu_gt_flow_rate_outer_km"] = float(rr[k2[-1]] / 1e3) if k2.size else None
            rc[key] = ent
            print(f"case {c} {key}: tau0 {tau0:.3g}, a {a_in:.3g}, a tau0 {atau:.3g} [{ent['a_tau0_status']}], "
                  f"occupation {occ:.2e} [{ent['occupation_status']}], nu/A {ent['quench_ratio_max']:.2e} "
                  f"[{ent['quench_status']}]" + (f", nu>A63 inside {ent['r_nu_gt_A63_outer_km']} km, nu>V/r inside "
                                                 f"{ent['r_nu_gt_flow_rate_outer_km']} km" if key == "O" else ""))
    dst.write_text(json.dumps(res, indent=1, default=float))
    print("wrote", dst)


if __name__ == "__main__":
    main()
