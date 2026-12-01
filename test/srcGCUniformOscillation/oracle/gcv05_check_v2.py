#!/usr/bin/python3 -I
"""
GCV-05 / GCV-03 v2 (provisional) checker -- the v2 test definition of README.md section 18 (frozen
2026-11-28 before its first run).  Derived from gcv05_check.py (the v1 checker, unchanged); differences:
  * the declared GMRES tolerance must be tau_v2 of the oracle (README 18.1), else ERROR;
  * decidability per gate: GCV-05 (A1-A6) is ERROR ("not decidable at the precision of tau_v2") if an
    a-priori bound A1-A5 exceeds its threshold, or ERROR if GMRES missed tau_v2 in a step; GCV-03 (G1, G2)
    is ERROR if the GCV-03 round-off bound exceeds 1e-10 or the per-marker pairing of the adapter failed.
    The solve accuracy does not enter GCV-03 (J_solve and J_push use the same E^{n+theta});
  * G1, G2 are the per-corner comparison of J_solve,c with the per-marker CIC push current of
    gcv05_gcv03_v2.dat (README 18.2); the v1 G1, G2 are reported as information;
  * metrics are computed and reported also when a gate is ERROR (the gate status decides).
Thresholds are unchanged.

Usage:
  gcv05_check.py --params P --oracle ORACLE_JSON --rundir DIR --label LABEL --exit-code RC --out RESULT_JSON

Reads from DIR: gcv05_diag.dat, gcv05_gcv03.dat, gcv05_code_manifest.txt, stdout.log.
Status: PASS / FAIL / ERROR (SKIPPED is decided by the run script).  Exit code 0 whenever result.json was
written (the status is in the file), 3 if it could not be written.
"""
import argparse
import json
import math
import os
import re
import sys
from decimal import Decimal

# ---------------- frozen thresholds (README.md section 7; do not edit after the first run) ----------------
THRESH = {
    "A1_E": 1.0e-8,          # PHASE1_DESIGN.md section 5, GCV-05
    "A2_vpar": 1.0e-8,       # idem
    "A3_v_ion": 1.0e-8,      # idem
    "A4_energy": 1.0e-9,     # idem (quadratic invariant drift)
    "A5_Vprime": 1.0e-8,     # added by this specification (stricter than the design row), README 7
    "A6_mu_rel": 1.0e-14,    # integrity: mu unchanged by the push (PHASE1_DESIGN.md 2.5)
    "G1_gcv03_first_step": 1.0e-10,   # PHASE1_DESIGN.md section 5, GCV-03; v2 per-corner definition (README 18.2)
    "G2_gcv03_all_steps": 1.0e-10,    # every transition; v2 per-corner definition (README 18.2)
}
INPUT_TOL = 1.0e-14          # declared-input consistency (manifest vs oracle), relative
NCOL_DIAG = 34
NCOL_G03 = 22
NCOL_G03V2 = 16
TAU_DECL_TOL = 1.0e-12       # declared solver_tol vs the oracle's tau_v2 declared value, relative


def read_kv(fname):
    p = {}
    with open(fname) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if line:
                t = line.split()
                p[t[0]] = t[1:]
    return p


def rel(a, b):
    a, b = float(a), float(b)
    return abs(a) if b == 0.0 else abs(a - b) / abs(b)


def n3(v):
    return math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])


def sub(a, b):
    return [x - y for x, y in zip(a, b)]


def read_table(fname, ncol, marker):
    rows, done = [], False
    with open(fname) as f:
        for line in f:
            if line.startswith(marker):
                done = True
                continue
            if line.startswith("#") or not line.strip():
                continue
            t = line.split()
            if len(t) != ncol:
                raise ValueError("%s: row with %d columns (expected %d)" % (fname, len(t), ncol))
            rows.append([float(x) for x in t])
    return rows, done


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--params", required=True)
    ap.add_argument("--oracle", required=True)
    ap.add_argument("--rundir", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--exit-code", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    res = {"test": "GCV-05 / GCV-03 (provisional)", "definition": "v2 (README section 18)", "label": a.label,
           "rundir": a.rundir, "thresholds": THRESH, "status": None, "gate_status": {},
           "gate_error_reasons": {"GCV-05": [], "GCV-03": []}, "errors": [], "criteria": {}, "metrics": {}, "info": {}}

    def finish(status):
        res["status"] = status
        if status == "ERROR" and not res["gate_status"]:
            res["gate_status"] = {"GCV-05": "ERROR", "GCV-03": "ERROR"}
        try:
            with open(a.out, "w") as f:
                json.dump(res, f, indent=1)
        except OSError as e:
            print("cannot write result:", e)
            return 3
        print(json.dumps({"label": a.label, "status": status, "gate_status": res["gate_status"],
                          "failing": res.get("failing_criteria"), "errors": res["errors"],
                          "metrics": {k: v for k, v in res["metrics"].items() if not isinstance(v, list)}}, indent=1))
        return 0

    # ------------------------------------------------------------------------------ inputs and oracle
    try:
        p = read_kv(a.params)
        with open(a.oracle) as f:
            orc = json.load(f)
    except (OSError, ValueError) as e:
        res["errors"].append("cannot read params/oracle: %s" % e)
        return finish("ERROR")

    mode = p["unit_mode"][0].upper()
    N = int(p["n_steps"][0])
    tau = float(p["solver_tol"][0])
    pol = p["polarization"][0] == "on"
    res.update({"unit_mode": mode, "case": p["case"][0], "polarization": pol})

    if not orc["self_check"]["passed"]:
        res["errors"].append("oracle self-check failed")
        return finish("ERROR")

    # v2: the declared GMRES tolerance must be tau_v2 (README 18.1)
    tv2 = orc.get("tau_v2")
    if tv2 is None or rel(tau, tv2["tau_v2_declared_value"]) > TAU_DECL_TOL:
        res["errors"].append("declared solver_tol %.3e is not tau_v2 %s of the oracle" % (tau, None if tv2 is None else tv2["tau_v2_declared_value"]))
        return finish("ERROR")
    res["info"]["tau_v2"] = tv2

    # the a-priori bounds must support the thresholds (README sections 6, 18.1); v2: decided per gate
    bd = orc["a_priori_bounds"]
    design = {"A1_E": bd["A1_E"], "A2_vpar": bd["A2_vpar"], "A3_v_ion": bd["A3_v_ion"], "A4_energy": bd["A4_energy"],
              "A5_Vprime": bd["A5_Vprime"], "G1_gcv03_first_step": bd["G_gcv03_roundoff"],
              "G2_gcv03_all_steps": bd["G_gcv03_roundoff"]}
    res["info"]["a_priori_bounds"] = design
    for k, v in design.items():
        if not (v < THRESH[k]):
            g = "GCV-03" if k.startswith("G") else "GCV-05"
            res["gate_error_reasons"][g].append("not decidable at the precision of tau_v2=%.1e: a-priori bound %s=%.3e "
                                                "exceeds the threshold %.1e" % (tau, k, v, THRESH[k]))

    if a.exit_code != 0:
        res["errors"].append("AMPS run exited with code %d" % a.exit_code)
        return finish("ERROR")

    f_diag = os.path.join(a.rundir, "gcv05_diag.dat")
    f_g03 = os.path.join(a.rundir, "gcv05_gcv03.dat")
    f_g03v2 = os.path.join(a.rundir, "gcv05_gcv03_v2.dat")
    f_man = os.path.join(a.rundir, "gcv05_code_manifest.txt")
    f_out = os.path.join(a.rundir, "stdout.log")
    for f in (f_diag, f_g03, f_g03v2, f_man, f_out):
        if not os.path.isfile(f):
            res["errors"].append("missing output " + f)
    if res["errors"]:
        return finish("ERROR")

    # ------------------------------------------------------------------------------ manifest
    man = read_kv(f_man)
    mdl = orc["model"]
    dc = orc["declared_constants"]
    checks = []

    def chk(name, code, ref, tol=INPUT_TOL):
        r = rel(code, ref)
        checks.append({"quantity": name, "code": float(code), "declared": float(ref), "rel_diff": r, "ok": r <= tol})

    def flag(name, expected):
        ok = man[name][0] == str(expected)
        checks.append({"quantity": name, "code": man[name][0], "declared": str(expected), "ok": ok})

    try:
        if man["compiled_unit_mode"][0] != mode:
            res["errors"].append("compiled unit mode %s != declared %s" % (man["compiled_unit_mode"][0], mode))
        if man["avx_instructions_usage_mode"][0] != man["avx_instructions_usage_mode_off"][0]:
            res["errors"].append("the executable is not a non-AVX build")
        for k in ("gyrokinetic_model_mode_on", "use_magnetic_moment_on", "use_particle_v_parallel_norm_on",
                  "compilation_mode_mpi", "cuda_mode_off", "electron_is_gc", "allow_experimental_gc_coupling",
                  "field_solver_b_mode_center"):
            flag(k, 1)
        flag("ion_is_gc", 0)
        flag("polarization_enabled", 1 if pol else 0)
        res["info"]["ecsim_mode_new"] = man["ecsim_mode"][0] == man["ecsim_mode_new"][0]
        res["info"]["stencil_number"] = int(man["stencil_number"][0])
        res["info"]["mpi_ranks"] = int(man["mpi_ranks"][0])
        res["info"]["species"] = {"electron": man["electron_species"], "ion": man["ion_species"]}
        chk("electron_mass_kg", man["electron_mass_kg"][0], dc["m_electron_kg"])
        chk("electron_charge_C", man["electron_charge_C"][0], dc["q_electron_C"])
        chk("ion_mass_kg", man["ion_mass_kg"][0], dc["m_ion_kg"])
        chk("ion_charge_C", man["ion_charge_C"][0], dc["q_ion_C"])
        chk("electron_weight", man["electron_weight"][0], mdl["particle_weight"])
        chk("ion_weight", man["ion_weight"][0], mdl["particle_weight"])
        chk("global_time_step", man["global_time_step"][0], p["dt"][0], 0.0)
        chk("ecsim_dtTotal", man["ecsim_dtTotal"][0], p["dt"][0], 0.0)
        chk("ecsim_theta", man["ecsim_theta"][0], dc["theta"], 0.0)
        chk("cell_size", man["cell_size"][0], mdl["cell_size"])
        chk("solver_EFieldTol", man["solver_EFieldTol"][0], p["solver_tol"][0], 0.0)
        chk("solver_EFieldIter", man["solver_EFieldIter"][0], p["solver_max_iter"][0], 0.0)
        chk("v_parallel0_electron", man["v_parallel0_electron"][0], p["v_parallel0_electron"][0], 0.0)
        chk("mu_electron", man["mu_electron"][0], p["mu_electron"][0], 0.0)
        for d in range(3):
            chk("B0[%d]" % d, man["B0"][d], p["B0"][d], 0.0)
            chk("v0_ion[%d]" % d, man["v0_ion"][d], p["v0_ion"][d], 0.0)
        ncell = int(p["cells_per_dim"][0])
        nl = int(p["particles_per_cell_dim"][0])
        flag("particles_per_species", ncell ** 3 * nl ** 3)
        flag("real_corners", ncell ** 3)
        flag("n_steps", N)
        if mode == "NORM":
            chk("LightSpeed", man["ecsim_LightSpeed"][0], "1", 0.0)
            chk("si2no_q(electron)", man["units_si2no_q_electron"][0], mdl["q_code_units"][0])
            chk("si2no_m(electron)", man["units_si2no_m_electron"][0], mdl["m_code_units"][0])
            chk("si2no_q(ion)", man["units_si2no_q_ion"][0], mdl["q_code_units"][1])
            chk("si2no_m(ion)", man["units_si2no_m_ion"][0], mdl["m_code_units"][1])
            for k in ("ecsim_B_conv", "ecsim_E_conv", "ecsim_length_conv"):
                chk(k, man[k][0], "1", 0.0)
        else:
            c_cm = Decimal(mdl["LightSpeed_cm_per_s"])
            chk("LightSpeed_cm_per_s", man["ecsim_LightSpeed"][0], c_cm, 0.0)
            chk("ecsim_E_conv", man["ecsim_E_conv"][0], Decimal(mdl["E_conv"]))
            chk("ecsim_charge_conv", man["ecsim_charge_conv"][0], Decimal(mdl["charge_conv"]))
            chk("ecsim_B_conv", man["ecsim_B_conv"][0], "1e4", 0.0)
            chk("ecsim_mass_conv", man["ecsim_mass_conv"][0], "1e3", 0.0)
            chk("ecsim_length_conv", man["ecsim_length_conv"][0], "1e2", 0.0)
    except (KeyError, IndexError, ValueError) as e:
        res["errors"].append("incomplete/invalid manifest: %r" % (e,))
    res["info"]["manifest_checks"] = checks
    bad = [c for c in checks if not c["ok"]]
    if bad:
        res["errors"].append("declared-input mismatch: " + ", ".join(c["quantity"] for c in bad))
    if res["errors"]:
        return finish("ERROR")

    # ------------------------------------------------------------------------------ outputs
    try:
        rows, done = read_table(f_diag, NCOL_DIAG, "# GCV05_COMPLETED")
        g03, done3 = read_table(f_g03, NCOL_G03, "# GCV05_COMPLETED")
        g3v2, done3v2 = read_table(f_g03v2, NCOL_G03V2, "# GCV05_COMPLETED")
    except (OSError, ValueError) as e:
        res["errors"].append(str(e))
        return finish("ERROR")
    if not done or len(rows) != N + 1 or [int(r[0]) for r in rows] != list(range(N + 1)):
        res["errors"].append("incomplete diagnostics: completed=%s rows=%d (expected %d)" % (done, len(rows), N + 1))
    if not done3 or len(g03) != N or [int(r[0]) for r in g03] != list(range(N)):
        res["errors"].append("incomplete GCV-03 rows: completed=%s rows=%d (expected %d)" % (done3, len(g03), N))
    if not done3v2 or len(g3v2) != N or [int(r[0]) for r in g3v2] != list(range(N)):
        res["errors"].append("incomplete GCV-03 v2 rows: completed=%s rows=%d (expected %d)" % (done3v2, len(g3v2), N))
    if res["errors"]:
        return finish("ERROR")

    # GMRES reports: one per step, iError = 0 and achieved relative residual <= tau (README 9: ERROR otherwise)
    gm = []
    rx = re.compile(r"After\s+nMatVec,\s*Error,\s*iError=\s*(\S+)\s+(\S+)\s+(\S+)")
    with open(f_out, errors="replace") as f:
        for line in f:
            mm = rx.search(line)
            if mm:
                try:
                    gm.append((int(mm.group(1)), float(mm.group(2).replace("D", "E")), int(mm.group(3))))
                except ValueError:
                    res["errors"].append("unparsable GMRES line: " + line.strip())
    if len(gm) != N:
        res["errors"].append("found %d GMRES reports, expected %d (one per step)" % (len(gm), N))
    elif not all(g[2] == 0 and g[1] <= tau for g in gm):
        bad_g = [i + 1 for i, g in enumerate(gm) if not (g[2] == 0 and g[1] <= tau)]
        res["gate_error_reasons"]["GCV-05"].append("GMRES did not reach tau_v2=%.1e in steps %s" % (tau, bad_g[:10]))
    res["info"]["gmres"] = {"n_solves": len(gm), "max_rel_residual": max((g[1] for g in gm), default=None),
                            "max_matvec": max((g[0] for g in gm), default=None),
                            "nonzero_iError": sum(1 for g in gm if g[2] != 0)}
    if res["errors"]:
        return finish("ERROR")

    # ------------------------------------------------------------------------------ metrics
    tr = orc["trajectory"]
    ts = orc["transitions"]
    Eo, vpo, vio = tr["E"], tr["v_par"], tr["v_ion"]
    Vpo = ts["Vprime_e"]                                     # entry k: after step k+1
    maxE = max(n3(x) for x in Eo)
    maxvp = max(abs(x) for x in vpo)
    maxvi = max(n3(x) for x in vio)
    maxVp = max(n3(x) for x in Vpo)

    def col3(r, c):
        return r[c:c + 3]

    E_mean = [n3(sub(col3(r, 2), o)) / maxE for r, o in zip(rows, Eo)]
    E_dev = [r[5] / maxE for r in rows]
    vp_mean = [abs(r[8] - o) / maxvp for r, o in zip(rows, vpo)]
    vp_dev = [r[9] / maxvp for r in rows]
    vi_mean = [n3(sub(col3(r, 15), o)) / maxvi for r, o in zip(rows, vio)]
    vi_dev = [r[18] / maxvi for r in rows]
    Vp_mean = [n3(sub(col3(r, 11), o)) / maxVp for r, o in zip(rows[1:], Vpo)]
    Vp_dev = [r[14] / maxVp for r in rows[1:]]
    A1 = [x + y for x, y in zip(E_mean, E_dev)]
    A2 = [x + y for x, y in zip(vp_mean, vp_dev)]
    A3 = [x + y for x, y in zip(vi_mean, vi_dev)]
    A5 = [x + y for x, y in zip(Vp_mean, Vp_dev)]

    # code-state energy density with the oracle's constants (README section 3.5)
    kap = float(Decimal(mdl["kappa"]))
    qe, qi = float(Decimal(mdl["q_code_units"][0])), float(Decimal(mdl["q_code_units"][1]))
    me, mi = float(Decimal(mdl["m_code_units"][0])), float(Decimal(mdl["m_code_units"][1]))
    n = float(Decimal(mdl["n_code_units"]))
    w = float(Decimal(mdl["particle_weight"]))
    absB = float(Decimal(mdl["abs_B0"]))
    b = [float(Decimal(x)) for x in mdl["b"]]
    vol = float(Decimal(mdl["box_length"])) ** 3
    W = []
    for r in rows:
        wE = r[6] / (2.0 * kap)
        if pol:
            wE += n * me * (r[6] - r[7]) / (2.0 * absB * absB)
        W.append(wE + 0.5 * me * w * r[10] / vol + 0.5 * mi * w * r[19] / vol)
    A4 = [abs(x - W[0]) / W[0] for x in W]

    npart = int(man["particles_per_species"][0])
    npart_v2 = npart
    ncorner = int(man["real_corners"][0])
    counts_ok = all(int(r[24]) == npart and int(r[25]) == npart and int(r[26]) == 0 and int(r[27]) == ncorner
                    and int(r[28]) == 0 for r in rows)
    mu0 = float(p["mu_electron"][0])
    mu_dev = max(r[31] for r in rows) / mu0 if mu0 > 0.0 else max(r[31] for r in rows)

    # GCV-03: current assumed by the solve vs current implied by the push, transition k -> k+1
    Jg = float(Decimal(mdl["J_code_to_gauss"]))
    Ec = float(Decimal(mdl["E_code_to_gauss"]))
    Je_or = [[Jg * v for v in x] for x in ts["J_e_push"]]
    Je_scale = max(n3(x) for x in Je_or)
    G = []
    Jpush_code = []
    for k in range(N):
        r0, r1, g = rows[k], rows[k + 1], g03[k]
        Vbar = [r1[11 + d] - 0.5 * (r1[8] - r0[8]) * b[d] for d in range(3)]
        vib = [0.5 * (r0[15 + d] + r1[15 + d]) for d in range(3)]
        Jp = [Jg * (qe * n * Vbar[d] + qi * n * vib[d]) for d in range(3)]
        Jpush_code.append(Jp)
        dJ = Jg * (abs(qe) * n * (r1[14] + 0.5 * r1[9] + 0.5 * r0[9]) + abs(qi) * n * 0.5 * (r0[18] + r1[18]))
        G.append(n3(sub(g[1:4], Jp)) + g[4] + dJ)
    G1_v1 = G[0] / n3(Je_or[0])
    G2_v1 = max(G) / Je_scale
    # v2 (README 18.2): per-corner comparison with the per-marker CIC push current (Gaussian units)
    Gv2 = [r[1] for r in g3v2]
    G1 = Gv2[0] / n3(Je_or[0])
    G2 = max(Gv2) / Je_scale
    pairing_ok = all(int(r[9]) == npart_v2 and int(r[10]) == npart_v2 and int(r[11]) == 0 and int(r[12]) == 0
                     and int(r[13]) == 0 for r in g3v2)
    if not pairing_ok:
        res["gate_error_reasons"]["GCV-03"].append("per-marker pairing of the v2 adapter incomplete or not unique")
    res["info"]["v2_pairing"] = {"ok": pairing_ok, "max_pairing_distance_over_lattice_spacing": max(r[14] for r in g3v2)}

    finite = all(all(math.isfinite(x) for x in r) for r in rows) and all(all(math.isfinite(x) for x in r) for r in g03) \
        and all(all(math.isfinite(x) for x in r) for r in g3v2)

    def mx(s):
        return max(s) if all(math.isfinite(x) for x in s) else float("nan")

    met = {
        "A1_E_pointwise_rel": mx(A1), "A2_vpar_pointwise_rel": mx(A2), "A3_v_ion_pointwise_rel": mx(A3),
        "A4_energy_drift_rel": mx(A4), "A5_Vprime_pointwise_rel": mx(A5), "A6_mu_rel_change": mu_dev,
        "G1_gcv03_first_step_rel": G1 if math.isfinite(G1) else float("nan"),
        "G2_gcv03_all_steps_rel": G2 if math.isfinite(G2) else float("nan"),
        "info_v1_G1_gcv03_first_step_rel": G1_v1, "info_v1_G2_gcv03_all_steps_rel": G2_v1,
        "E_mean_rel": mx(E_mean), "vpar_mean_rel": mx(vp_mean), "v_ion_mean_rel": mx(vi_mean), "Vprime_mean_rel": mx(Vp_mean),
        "E_nonuniformity_rel": mx(E_dev), "vpar_nonuniformity_rel": mx(vp_dev), "v_ion_nonuniformity_rel": mx(vi_dev),
        "Vprime_nonuniformity_rel": mx(Vp_dev),
        "max_abs_E_oracle": maxE, "E_final_code": rows[-1][2:5], "E_final_oracle": Eo[-1],
        "W0_code_vs_oracle_rel": rel(W[0], orc["derived"]["energy_density_W0"]),
    }
    # information: E^{n+theta}, the deposited Jhat and the uniform response K = sum_d M_cd against the oracle,
    # the solve identity E^theta - E^n = -4 pi theta dt J_solve (Gaussian), B uniformity, code energies
    Eth_or = ts["E_theta"]
    maxEth = max(n3(x) for x in Eth_or)
    met["info_E_theta_pointwise_rel"] = mx([(n3(sub(col3(r, 20), o)) + r[23]) / maxEth for r, o in zip(rows[1:], Eth_or)])
    Jh_or = [[Jg * v for v in x] for x in ts["Jhat_float64"]]
    maxJh = max(n3(x) for x in Jh_or)
    met["info_Jhat_mean_vs_oracle_rel"] = mx([n3(sub(g[5:8], o)) / maxJh for g, o in zip(g03, Jh_or)])
    met["info_Jhat_nonuniformity_rel"] = mx([g[11] / maxJh for g in g03])
    K_or = orc["uniform_response_float64"]["K_code_units"]
    KG = [Jg / Ec * K_or[i][j] for i in range(3) for j in range(3)]
    nK = math.sqrt(sum(x * x for x in KG))
    met["info_K_mean_vs_oracle_rel"] = mx([math.sqrt(sum((g[12 + l] - KG[l]) ** 2 for l in range(9))) / nK for g in g03])
    met["info_K_nonuniformity_rel"] = mx([g[21] / nK for g in g03])
    th = float(Decimal(orc["declared_constants"]["theta"]))
    dtv = float(p["dt"][0])
    sres = []
    for k in range(N):
        lhs = [Ec * (rows[k + 1][20 + d] - rows[k][2 + d]) for d in range(3)]
        rhs = [-4.0 * math.pi * th * dtv * g03[k][1 + d] for d in range(3)]
        sres.append(n3(sub(lhs, rhs)) / (Ec * maxEth))
    met["info_solve_identity_uniform_rel"] = mx(sres)
    met["info_B_max_rel_dev"] = mx([max(r[29], r[30]) / absB for r in rows])
    met["info_Jpush_code_first_step_gauss"] = Jpush_code[0]
    met["info_Je_push_oracle_first_step_gauss"] = Je_or[0]
    ce = [r[32] + r[33] for r in rows[1:]]
    if ce and ce[0] != 0.0 and all(math.isfinite(x) for x in ce):
        met["info_code_reported_total_energy_drift_rel"] = max(abs(x - ce[0]) / abs(ce[0]) for x in ce)
    met["info_gmres_max_rel_residual"] = res["info"]["gmres"]["max_rel_residual"]
    met["info_gmres_max_matvec"] = res["info"]["gmres"]["max_matvec"]
    res["metrics"] = met

    crit = {}
    for key, val in (("A1", ("A1_E", met["A1_E_pointwise_rel"])), ("A2", ("A2_vpar", met["A2_vpar_pointwise_rel"])),
                     ("A3", ("A3_v_ion", met["A3_v_ion_pointwise_rel"])), ("A4", ("A4_energy", met["A4_energy_drift_rel"])),
                     ("A5", ("A5_Vprime", met["A5_Vprime_pointwise_rel"])), ("G1", ("G1_gcv03_first_step", met["G1_gcv03_first_step_rel"])),
                     ("G2", ("G2_gcv03_all_steps", met["G2_gcv03_all_steps_rel"]))):
        t = THRESH[val[0]]
        crit[key] = {"value": val[1], "threshold": t, "pass": bool(math.isfinite(val[1]) and val[1] <= t)}
    crit["A6"] = {"value": {"counts_ok": counts_ok, "mu_rel_change": mu_dev, "finite": finite},
                  "threshold": {"mu_rel_change": THRESH["A6_mu_rel"]},
                  "pass": bool(counts_ok and finite and mu_dev <= THRESH["A6_mu_rel"])}
    res["criteria"] = crit

    def first_exceed(s, thr, off=0):
        for i, x in enumerate(s):
            if not (math.isfinite(x) and x <= thr):
                return i + off
        return None
    res["info"]["first_step_exceeding"] = {
        "E": first_exceed(A1, THRESH["A1_E"]), "vpar": first_exceed(A2, THRESH["A2_vpar"]),
        "v_ion": first_exceed(A3, THRESH["A3_v_ion"]), "energy": first_exceed(A4, THRESH["A4_energy"]),
        "Vprime": first_exceed(A5, THRESH["A5_Vprime"], 1),
        "gcv03_transition": first_exceed([x / Je_scale for x in Gv2], THRESH["G2_gcv03_all_steps"]),
    }
    f05 = [k for k in ("A1", "A2", "A3", "A4", "A5", "A6") if not crit[k]["pass"]]
    f03 = [k for k in ("G1", "G2") if not crit[k]["pass"]]
    gs = {}
    for g, f in (("GCV-05", f05), ("GCV-03", f03)):
        gs[g] = "ERROR" if res["gate_error_reasons"][g] else ("PASS" if not f else "FAIL")
    res["gate_status"] = gs
    res["failing_criteria"] = [k for k in f05 if gs["GCV-05"] != "ERROR"] + [k for k in f03 if gs["GCV-03"] != "ERROR"]
    res["info"]["criteria_violated_in_gates_with_error"] = [k for k in f05 if gs["GCV-05"] == "ERROR"] + \
        [k for k in f03 if gs["GCV-03"] == "ERROR"]
    res["first_failing_criterion"] = res["failing_criteria"][0] if res["failing_criteria"] else None
    if "ERROR" in gs.values():
        status = "ERROR"
    else:
        status = "PASS" if not res["failing_criteria"] else "FAIL"
    return finish(status)


if __name__ == "__main__":
    sys.exit(main())
