#!/usr/bin/env python3
"""GCV-05 Phase-1c addendum (README section 23): item A7, production particle-energy identity.

Why: the external review of 2026-11-29 found that the ECSIM production energy output
(`TotalParticleEnergy`, printed as "Total Particle Energy" and part of "Total Energy") added each cell's
particle energy once per cell corner (8x, finding F24) and, with the polarization drift ON, omitted the
GC term 1/2 m |v_E|^2 of the energy functional (proposal section 5.4; F7).  The GCV-05 energy criterion A4
checks an invariant reconstructed independently from the marker diagnostics, so it never looked at the
production number.  A7 does.

What (all rows n = 1..N of gcv05_diag.dat; row n is the state after n calls of PIC::TimeStep(); the
driver records the production TotalParticleEnergy of the deposit made at the end of call n, i.e. of the
same particle state and E^n, in column 33):

    W_rec(n) = w [ 1/2 m_e S_vpar2(n) + N_e mu |B0|  (+ N_e 1/2 m_e (<|E|^2> - <(E.b)^2>)(n) / |B0|^2  if pol ON)
                   + 1/2 m_i S_vi2(n) ]                                           (code units: NORM normalized, SI J)
    R(n)     = TotalParticleEnergy(n) / (conv * W_rec(n)),   conv = 1 (NORM), 1e7 erg/J (SI; ECSIM reports erg)
    A7       = max_n |R(n) - 1|                         PASS if A7 <= 1e-10 (frozen before the first run)

S_vpar2 = column 11 (sum over GC electrons of v_par^2), S_vi2 = column 20 (sum over ions of |v|^2),
<|E|^2>, <(E.b)^2> = columns 7, 8 (means over the real corners of E^n), N_e, N_i = columns 25, 26; w, m_e,
m_i, mu, |B0|, b from the oracle model / params (the marker weight and mu are uniform in this fixture).

A-priori bound (support rule: bound <= threshold/10, else ERROR "not decidable"), from the declared inputs
and the oracle only (no measured quantity of the run):
    B_A7 = 2 (N_e + N_i + N_cells + 2 np + 20) u                 recursive sums of positive terms, both sides
         + f_pol (2 d_E + d_E^2)                                 marker E^n vs the corner means, d_E = oracle
                                                                 a-priori bound A1_E (pointwise E error incl.
                                                                 non-uniformity), f_pol = max_n W_pol/W_p of
                                                                 the oracle trajectory (0 if pol OFF)
         + f_muB d_B                                             |B(X)| vs |B0|, d_B = 12 u N_steps |E|max c_F dt/(h |B0|)
                                                                 (rounding of the uniform-state Faraday update in the
                                                                 stored units: dB/dt = -c_F curl E with c_F = c_unit = 1
                                                                 in NORM and c_F = 1 in SI, where B [T], E [V/m])
         + 10 u
Status: ERROR for unreadable/incomplete inputs, a non-zero run exit code or an undecidable bound;
otherwise PASS / FAIL on the frozen threshold.  Writes <out> (JSON).
"""

import argparse
import json
import math
import sys
from decimal import Decimal

THRESH_A7 = 1.0e-10        # frozen 2026-11-29 before the first run (README section 23); never edit after a run
SUPPORT_FACTOR = 10.0      # project support rule
U = 2.0 ** -53
NCOL_DIAG = 34


def read_kv(fname):
    p = {}
    with open(fname) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if line:
                t = line.split()
                p[t[0]] = t[1:]
    return p


def read_diag(fname):
    rows, done = [], False
    with open(fname) as f:
        for line in f:
            if line.startswith("# GCV05_COMPLETED"):
                done = True
                continue
            if line.startswith("#") or not line.strip():
                continue
            t = line.split()
            if len(t) != NCOL_DIAG:
                raise ValueError("%s: row with %d columns (expected %d)" % (fname, len(t), NCOL_DIAG))
            rows.append([float(x) for x in t])
    return rows, done


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--params", required=True)
    ap.add_argument("--oracle", required=True)
    ap.add_argument("--rundir", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--exit-code", type=int, required=True)
    ap.add_argument("--np", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    res = {"test": "GCV-05 Phase-1c addendum A7 (provisional)", "definition": "v3c (README section 23)",
           "label": a.label, "rundir": a.rundir, "threshold": THRESH_A7, "status": None, "errors": [],
           "metrics": {}, "a_priori": {}}

    def finish(status):
        res["status"] = status
        with open(a.out, "w") as f:
            json.dump(res, f, indent=1)
        print(json.dumps({"label": a.label, "status": status, "errors": res["errors"],
                          "A7": res["metrics"].get("A7_particle_energy_identity_rel"),
                          "bound": res["a_priori"].get("B_A7")}, indent=1))
        return 0

    try:
        p = read_kv(a.params)
        orc = json.load(open(a.oracle))
        rows, done = read_diag(a.rundir + "/gcv05_diag.dat")
    except (OSError, ValueError, KeyError) as e:
        res["errors"].append("cannot read inputs: %s" % e)
        return finish("ERROR")

    if a.exit_code != 0:
        res["errors"].append("run exit code %d" % a.exit_code)
    if not done:
        res["errors"].append("gcv05_diag.dat is incomplete (no completion marker)")
    if not orc.get("self_check", {}).get("passed"):
        res["errors"].append("oracle self-check failed")
    if res["errors"]:
        return finish("ERROR")

    mode = p["unit_mode"][0].upper()
    pol = p["polarization"][0] == "on"
    N = int(p["n_steps"][0])
    conv = 1.0 if mode == "NORM" else 1.0e7
    mdl = orc["model"]
    me, mi = float(Decimal(mdl["m_code_units"][0])), float(Decimal(mdl["m_code_units"][1]))
    w = float(Decimal(mdl["particle_weight"]))
    mu = float(Decimal(mdl["mu_electron"]))
    absB = float(Decimal(mdl["abs_B0"]))
    c_unit = float(Decimal(mdl["c_unit"]))
    h = float(Decimal(mdl["cell_size"]))
    dt = float(p["dt"][0])
    ncells = int(p["cells_per_dim"][0]) ** 3
    res.update({"unit_mode": mode, "case": p["case"][0], "polarization": pol, "np": a.np})

    if len(rows) != N + 1:
        res["errors"].append("gcv05_diag.dat has %d rows, expected %d" % (len(rows), N + 1))
        return finish("ERROR")

    # ---------------------------------------------------------------- a-priori bound (oracle and declared inputs only)
    tr = orc["trajectory"]
    Ne_decl = Ni_decl = ncells * int(p["particles_per_cell_dim"][0]) ** 3
    bvec = [float(Decimal(x)) for x in mdl["b"]]
    f_pol = 0.0
    f_muB = 0.0
    Emax = 0.0
    for n in range(N + 1):
        E = [float(x) for x in tr["E"][n]]
        Emax = max(Emax, math.sqrt(sum(x * x for x in E)))
        vpar = float(tr["v_par"][n])
        vi = [float(x) for x in tr["v_ion"][n]]
        Eb = sum(x * y for x, y in zip(E, bvec))
        wpol = 0.5 * me * (sum(x * x for x in E) - Eb * Eb) / (absB * absB) if pol else 0.0
        wmuB = mu * absB
        wp = 0.5 * me * vpar * vpar + wmuB + wpol + 0.5 * mi * sum(x * x for x in vi)
        if wp > 0.0:
            f_pol = max(f_pol, wpol / wp)
            f_muB = max(f_muB, wmuB / wp)
    d_E = float(orc["a_priori_bounds"]["A1_E"])
    c_F = c_unit if mode == "NORM" else 1.0     # Faraday's law in the stored units (SI: dB/dt = -curl E)
    d_B = 12.0 * U * N * Emax * c_F * dt / (h * absB)
    B_sum = 2.0 * (Ne_decl + Ni_decl + ncells + 2 * a.np + 20) * U
    B_A7 = B_sum + f_pol * (2.0 * d_E + d_E * d_E) + f_muB * d_B + 10.0 * U
    res["a_priori"] = {"B_sum": B_sum, "f_pol": f_pol, "d_E_A1_bound": d_E, "f_muB": f_muB, "d_B": d_B, "B_A7": B_A7,
                       "support_limit": THRESH_A7 / SUPPORT_FACTOR}
    if not (B_A7 <= THRESH_A7 / SUPPORT_FACTOR):
        res["errors"].append("not decidable at double precision: a-priori bound B_A7=%.3e exceeds threshold/10=%.1e"
                             % (B_A7, THRESH_A7 / SUPPORT_FACTOR))
        return finish("ERROR")

    # ---------------------------------------------------------------- reconstruction from the run's own diagnostics
    R = []
    for n in range(1, N + 1):
        r = rows[n]
        Ne, Ni = int(r[24]), int(r[25])
        if Ne != Ne_decl or Ni != Ni_decl:
            res["errors"].append("row %d: marker counts %d/%d differ from the declared %d" % (n, Ne, Ni, Ne_decl))
            return finish("ERROR")
        W = w * (0.5 * me * r[10] + Ne * mu * absB + 0.5 * mi * r[19])
        if pol:
            W += w * Ne * 0.5 * me * (r[6] - r[7]) / (absB * absB)
        tp = r[32]
        if not (math.isfinite(tp) and W > 0.0):
            res["errors"].append("row %d: non-finite production energy or non-positive reconstruction" % n)
            return finish("ERROR")
        R.append(tp / (conv * W))
    a7 = max(abs(x - 1.0) for x in R)
    res["metrics"] = {"A7_particle_energy_identity_rel": a7, "ratio_min": min(R), "ratio_max": max(R),
                      "ratio_first_step": R[0]}
    return finish("PASS" if a7 <= THRESH_A7 else "FAIL")


if __name__ == "__main__":
    sys.exit(main())
