#!/usr/bin/python3 -I
"""
GCV-06 (provisional label) -- checker of one AMPS run against the oracles (README sections 7-9).

Reads from RUNDIR: gcv06.params, oracle.json (written by gcv06_oracle.py make-case for the same case),
gcv06_code_manifest.txt, gcv06_diag.dat, gcv06_prof.dat, stdout.log, exit_code; definition v3 (README
section 14, selected by oracle.json "definition") also gcv06_solver.dat (per-step production solver report).
Writes result.json: status PASS / FAIL / ERROR / SKIPPED, per-criterion values and thresholds, metrics,
and series.json (mode amplitude, energy; for plots and the campaign summary).

Usage: gcv06_check.py --rundir DIR [--out DIR/result.json]
"""
import argparse
import json
import math
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # gcv06_oracle.py (same directory)
import gcv06_oracle as G  # noqa: E402


def load_rows(fname):
    rows, completed = [], None
    with open(fname) as f:
        for line in f:
            if line.startswith("#"):
                m = re.search(r"GCV06_COMPLETED\s+(\d+)", line)
                if m:
                    completed = int(m.group(1))
                continue
            t = line.split()
            if t:
                rows.append([float(x) for x in t])
    return rows, completed


def read_kv(fname):
    kv = {}
    with open(fname) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if line:
                t = line.split()
                kv[t[0]] = t[1:]
    return kv


def load_solver_report(fname):
    """v3: rows 'n rho_true n_calls n_iter_total status rho_first_call [n_calls_at_cap rhs_norm iSolve]' written
    by the driver after each step from the production LinearSolverReport (README 14.6, 15); status 0 Converged,
    1 NotConverged, 2 NonFinite, 3 NotRun.  Returns (rows, completed); rows keep the first six columns."""
    rows, completed = [], None
    with open(fname) as f:
        for line in f:
            if line.startswith("#"):
                m = re.search(r"GCV06_COMPLETED\s+(\d+)", line)
                if m:
                    completed = int(m.group(1))
                continue
            t = line.split()
            if t:
                rows.append((int(t[0]), float(t[1]), int(t[2]), int(t[3]), int(t[4]), float(t[5])))
    return rows, completed


# README 14.13: a v3/v3b run stopped by the production ResidualPolicy Error exit is ERROR, "not decidable
# without a Phase-3 preconditioner", and is excluded from the Phase-1 gate.  The stop is recognised ONLY by
# the production exit message printed by AMPS exit() ("<prefix>: exit: line=..., file=..., message=...").
# The message text of the integrated Phase-1b solver is fixed at integration and recorded in README
# section 15 before the first v3 run; until then this pattern matches the design wording (residual policy /
# not converged / true residual).  Any other non-zero exit stays an ordinary ERROR (never excluded).
# Integrated message (README 15; src/pic/pic_field_solver_ecsim.cpp SolveFieldLinearSystem):
#   "<prefix>: exit: line=<l>, file=<f>, message=ECSIM linear solve <iSolve>: NotConverged, true relative residual
#    <rho> (Tol <tol>) after <k> GMRES call(s), <m> iteration(s) (...)"
# Only NotConverged is excluded; a NonFinite stop (NaN/inf in b, A or x) is an ordinary ERROR inside the gate.
NONCONVERGENCE_EXIT_REGEX = re.compile(
    r"exit: line=\d+, file=[^,]*, message=(?P<msg>ECSIM linear solve (?P<isolve>\d+): NotConverged, true relative residual .*)")
RESIDUAL_IN_MESSAGE_REGEX = re.compile(r"true relative residual ([-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?)")


def nonconvergence_stop(rd, srep_rows):
    """README 14.13: classify a non-zero exit as a ResidualPolicy-Error stop; returns None or
    {step, true_residual_at_stop, message}.  step = the first step without a solver-report row."""
    texts = []
    for fn in ("stdout.log", "stderr.log", os.path.join("PT", "amps_error.log")):
        p = os.path.join(rd, fn)
        if os.path.exists(p):
            texts.append(open(p, errors="replace").read())
    for t in texts:
        for line in t.splitlines():
            m = NONCONVERGENCE_EXIT_REGEX.search(line)
            if m:
                rho = None
                mr = RESIDUAL_IN_MESSAGE_REGEX.search(m.group("msg"))
                if mr:
                    try:
                        rho = float(mr.group(1).replace("D", "E").replace("d", "e"))
                    except ValueError:
                        rho = None
                return {"step": srep_rows + 1, "iSolve": int(m.group("isolve")), "true_residual_at_stop": rho,
                        "message": m.group("msg")[:500]}
    return None


def growth_diagnostic(series_rel, n0=None):
    """README 14.7 (diagnostic, ungated): long-run behaviour of an x-y non-uniformity series s_n (relative to
    the mode amplitude): least-squares slope of ln s_n per step over the second half of the run, the ratio of
    the maxima of the second and the first half, and the e-folding count over the second half."""
    s_ = np.asarray(series_rel, dtype=float)
    N = len(s_) - 1
    if N < 4 or not np.all(np.isfinite(s_)):
        return {"available": False}
    h_ = N // 2
    a = np.arange(h_, N + 1)
    y = np.log(np.maximum(s_[h_:], 1e-300))
    slope = float(np.polyfit(a, y, 1)[0])
    m1 = float(np.max(s_[1:h_ + 1])) if h_ >= 1 else float("nan")
    m2 = float(np.max(s_[h_ + 1:]))
    return {"available": True, "ln_growth_per_step_second_half": slope, "efolds_second_half": slope * (N - h_),
            "max_second_half_over_first_half": (m2 / m1) if m1 > 0 else float("inf"), "final": float(s_[-1]),
            "max": float(np.max(s_))}


def rel(a, b):
    return abs(a / b - 1.0) if b != 0 else abs(a)


def dmd(X, dt, wsq, rank_tol=1e-8):
    """eigenvalues of the least-squares one-step map of the energy-scaled snapshots (exact DMD)."""
    Z = wsq[:, None] * X
    A, B = Z[:, :-1], Z[:, 1:]
    U, s, Vh = np.linalg.svd(A, full_matrices=False)
    r = int(np.sum(s >= rank_tol * s[0]))
    U, s, Vh = U[:, :r], s[:r], Vh[:r, :]
    At = U.conj().T @ B @ Vh.conj().T / s[None, :]
    mu = np.linalg.eigvals(At)
    om = -np.angle(mu) / dt
    om_sd = (2.0 / dt) * np.tan(0.5 * om * dt)
    return mu, om, om_sd, r, s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rundir", required=True)
    ap.add_argument("--out")
    a = ap.parse_args()
    rd = a.rundir
    out = a.out or os.path.join(rd, "result.json")
    res = {"test": "GCV-06 (provisional)", "rundir": rd, "status": None, "criteria": {}, "metrics": {},
           "errors": [], "notes": []}

    def finish(status):
        res["status"] = status
        json.dump(res, open(out, "w"), indent=1)
        print("GCV-06 check %s: %s" % (rd, status))
        return 0

    try:
        orc = json.load(open(os.path.join(rd, "oracle.json")))
    except Exception as e:
        res["errors"].append("cannot read oracle.json: %r" % e)
        return finish("ERROR")
    cid, cs, pp, thr = orc["case"], orc["spec"], orc["params"], orc["thresholds"]
    res["case"] = cid
    res["spec"] = cs
    # definition (README section 14): v2 unless the oracle declares v3; thresholds are the same in both
    defn = orc.get("definition", "v2")
    if defn != "v2":
        res["definition"] = defn
    if defn not in G.DEFINITIONS:
        res["errors"].append("unknown definition %r in oracle.json" % defn)
        return finish("ERROR")
    if thr != G.THR:
        res["errors"].append("oracle.json thresholds differ from the frozen THR")
        return finish("ERROR")
    v3 = defn in G.V3_LIKE   # v3 (primary) and v3b (secondary) share every check; only the preconditioner differs
    tau = orc["solver_declared"]["tol"] if v3 else G.SOLVER_TOL
    prod_amp = orc["production_amplitude"] if v3 else (cs["amp"] == G.AMP_EIG)

    # ------------------------------------------------------------------------- run completion
    try:
        rc = int(open(os.path.join(rd, "exit_code")).read().strip())
    except Exception:
        rc = None
    res["metrics"]["exit_code"] = rc
    if rc != 0:
        res["errors"].append("non-zero or missing exit code: %r" % rc)
        if v3:
            # README 14.13: classify a ResidualPolicy-Error stop first, independently of the other partial
            # diagnostics (the status stays ERROR; the summary excludes such runs from the gate)
            try:
                fs = os.path.join(rd, "gcv06_solver.dat")
                nrows = len(load_solver_report(fs)[0]) if os.path.exists(fs) else 0
                stop = nonconvergence_stop(rd, nrows)
                if stop is not None:
                    res["nonconvergence_stop"] = stop
                    res["error_class"] = "not decidable without a Phase-3 preconditioner (ResidualPolicy Error stop)"
            except Exception as e:
                res["notes"].append("non-convergence classification failed: %r" % e)
        # diagnostics of the partial outputs (information only; the status stays ERROR, README section 9).
        # Added after the freeze (addendum, section 13): no acceptance criterion or status rule is changed.
        try:
            part = {}
            el = os.path.join(rd, "PT", "amps_error.log")
            if os.path.exists(el):
                part["amps_error_log_tail"] = open(el, errors="replace").read()[-1500:]
            rows, _ = load_rows(os.path.join(rd, "gcv06_diag.dat"))
            if rows:
                dg = np.array(rows)
                amp0 = math.sqrt(dg[0, 2] / dg[0, 11] * 2.0) if dg[0, 11] > 0 else float("nan")
                rel_dev = dg[:, 12] / amp0
                part["steps_completed"] = int(dg[-1, 0])
                part["first_step_devE_rel_above_F5"] = next((int(dg[i, 0]) for i in range(len(dg)) if rel_dev[i] > thr["F5_transverse"]), None)
                part["max_devE_rel"] = float(np.max(rel_dev))
            gmp = []
            rx = re.compile(r"After\s+nMatVec,\s*Error,\s*iError=\s*(\S+)\s+(\S+)\s+(\S+)")
            with open(os.path.join(rd, "stdout.log"), errors="replace") as fh:
                for line in fh:
                    mm = rx.search(line)
                    if mm:
                        gmp.append((int(mm.group(1)), float(mm.group(2).replace("D", "E")), int(mm.group(3))))
            bad = [i + 1 for i, g in enumerate(gmp) if g[2] not in (0, 3) or g[1] > tau]
            part["gmres_solves"] = len(gmp)
            part["first_step_gmres_not_converged"] = bad[0] if bad else None
            part["gmres_not_converged_count"] = len(bad)
            if v3:
                srep = load_solver_report(os.path.join(rd, "gcv06_solver.dat"))[0] if os.path.exists(os.path.join(rd, "gcv06_solver.dat")) else []
                part["solver_report_rows"] = len(srep)
                part["first_step_true_residual_above_tau"] = next((r_[0] for r_ in srep if not r_[1] <= tau or r_[4] != 0), None)
                part["max_true_residual"] = max([r_[1] for r_ in srep], default=None)
                part["max_iterations_per_step"] = max([r_[3] for r_ in srep], default=None)
            res["metrics"]["partial_diagnostics"] = part
        except Exception as e:  # diagnostics must never mask the ERROR
            res["notes"].append("partial diagnostics failed: %r" % e)
        return finish("ERROR")
    for fn in ("gcv06_code_manifest.txt", "gcv06_diag.dat", "gcv06_prof.dat", "stdout.log", "gcv06.params") + \
            (("gcv06_solver.dat",) if v3 else ()):
        if not os.path.exists(os.path.join(rd, fn)):
            res["errors"].append("missing output " + fn)
    if res["errors"]:
        return finish("ERROR")

    # ------------------------------------------------------------------------- declared inputs vs manifest
    man = read_kv(os.path.join(rd, "gcv06_code_manifest.txt"))
    par = read_kv(os.path.join(rd, "gcv06.params"))
    us = G.unit_system(cs["unit"])
    N = int(par["n_steps"][0])

    def mchk(key, expect, tol=1e-14):
        try:
            got = float(man[key][0])
        except Exception:
            res["errors"].append("manifest key %s missing" % key)
            return
        if (expect == 0 and got != 0) or (expect != 0 and abs(got / expect - 1.0) > tol):
            res["errors"].append("manifest %s = %r, declared %r" % (key, got, expect))

    if man.get("case_id", [""])[0] != cid:
        res["errors"].append("manifest case_id differs from the oracle case")
    if man.get("compiled_unit_mode", [""])[0] != cs["unit"].upper():
        res["errors"].append("compiled unit mode differs from the declared one")
    if cs["unit"] == "norm":
        mchk("units_si2no_q_electron", us["qe"]); mchk("units_si2no_m_electron", us["me"])
        mchk("units_si2no_q_ion", us["qi"]); mchk("units_si2no_m_ion", us["mi"])
        mchk("ecsim_LightSpeed", 1.0)
    else:
        mchk("electron_charge_C", us["qe"]); mchk("electron_mass_kg", us["me"])
        mchk("ion_charge_C", us["qi"]); mchk("ion_mass_kg", us["mi"])
        mchk("ecsim_LightSpeed", us["c"] * 100.0, 1e-13)
        mchk("ecsim_E_conv", 1.0e6 / (us["c"] * 100.0), 1e-13)
        mchk("ecsim_B_conv", 1.0e4); mchk("ecsim_length_conv", 1.0e2)
    mchk("ecsim_theta", G.THETA_CODE); mchk("ecsim_corrCoeff", 0.0)
    mchk("global_time_step", pp["dt"]); mchk("ecsim_dtTotal", pp["dt"])
    mchk("cell_size", pp["h"], 1e-12); mchk("wave_number", pp["k"])
    w_expect = pp["n"] * pp["h"] ** 3 / (G.PPC_XY * G.PPC_XY * G.PPC_Z)
    mchk("electron_weight", w_expect, 1e-12); mchk("ion_weight", w_expect, 1e-12)
    mchk("solver_EFieldTol", tau)
    if v3:
        # production solver settings read back by the driver from ECSIM::LinearSolverSettings (README 14.2)
        sd = orc["solver_declared"]
        if man.get("solver_definition", [""])[0] != "v3":   # the driver runs both variants as v3
            res["errors"].append("the executable did not run the v3 solver configuration (manifest solver_definition)")
        mchk("solver_settings_tol", sd["tol"])
        mchk("solver_settings_max_iter_per_call", sd["max_iter_per_call"])
        mchk("solver_settings_max_restarts", sd["max_restarts"])
        for key, val in (("solver_settings_preconditioner", sd["preconditioner"]),
                         ("solver_settings_residual_policy", sd["residual_policy"])):
            if man.get(key, [""])[0] != val:
                res["errors"].append("manifest %s = %r, declared %r" % (key, man.get(key, [""])[0], val))
    mchk("stencil_number", 81)
    mchk("field_solver_b_mode_center", 1)
    if float(man.get("avx_instructions_usage_mode", ["-1"])[0]) != float(man.get("avx_instructions_usage_mode_off", ["-2"])[0]):
        res["errors"].append("AVX instructions are not OFF (the GC deposit exists only in the non-AVX ProcessCell)")
    gc = cs["electron"] == "GC"
    mchk("electron_is_gc_species", 1 if gc else 0)
    if gc:
        mchk("gc_polarization_enabled", 1 if cs["pol"] == "on" else 0)
    if [int(x) for x in man.get("block_cells", [])] != [G.NXY // 2, G.NXY // 2, G.NZ // 2]:
        res["errors"].append("block cells differ from the declared 4,4,16")
    res["metrics"]["ecsim_mode_new"] = int(float(man["ecsim_mode"][0]) == float(man["ecsim_mode_new"][0]))
    res["metrics"]["mpi_ranks"] = int(man["mpi_ranks"][0])
    if res["errors"]:
        return finish("ERROR")

    # ------------------------------------------------------------------------- diagnostics
    diag, cd = load_rows(os.path.join(rd, "gcv06_diag.dat"))
    prof, cp = load_rows(os.path.join(rd, "gcv06_prof.dat"))
    if cd != N or cp != N or len(diag) != N + 1 or len(prof) != N + 1 or \
            [int(r[0]) for r in diag] != list(range(N + 1)) or [int(r[0]) for r in prof] != list(range(N + 1)):
        res["errors"].append("incomplete diagnostics (rows %d/%d, expected %d)" % (len(diag), len(prof), N + 1))
        return finish("ERROR")
    diag = np.array(diag)
    Nz, Nc = G.NZ, G.PPC_Z
    nprof = 1 + 3 * Nz + 3 * Nz + 2 * Nz * Nc * 4 + 2 * Nz * Nc
    if any(len(r) != nprof for r in prof):
        res["errors"].append("profile rows have the wrong length")
        return finish("ERROR")
    prof = np.array(prof)

    # GMRES log
    gm = []
    rx = re.compile(r"After\s+nMatVec,\s*Error,\s*iError=\s*(\S+)\s+(\S+)\s+(\S+)")
    with open(os.path.join(rd, "stdout.log"), errors="replace") as f:
        for line in f:
            mm = rx.search(line)
            if mm:
                try:
                    gm.append((int(mm.group(1)), float(mm.group(2).replace("D", "E")), int(mm.group(3))))
                except ValueError:
                    res["errors"].append("unparsable GMRES line: " + line.strip())
    if res["errors"]:
        return finish("ERROR")
    if not v3 and len(gm) != N:
        res["errors"].append("found %d GMRES reports, expected %d (one per step)" % (len(gm), N))
        return finish("ERROR")
    srep = None
    if v3:
        # one production solver report per step (README 14.6); GMRES stdout lines: one per call (information)
        srep, cs_ = load_solver_report(os.path.join(rd, "gcv06_solver.dat"))
        if cs_ != N or [r_[0] for r_ in srep] != list(range(1, N + 1)):
            res["errors"].append("solver report incomplete: %d rows, expected steps 1..%d" % (len(srep), N))
            return finish("ERROR")
        if len(gm) < N:
            res["errors"].append("found %d GMRES stdout reports, expected >= %d (>= one call per step)" % (len(gm), N))
            return finish("ERROR")

    # ------------------------------------------------------------------------- Fourier state X_n
    k, h, dt = pp["k"], pp["h"], pp["dt"]
    jz = np.arange(Nz)
    ph_c = np.exp(-1j * k * jz * h) / Nz           # corners and cell-phase particle planes
    ph_b = np.exp(-1j * k * (jz + 0.5) * h) / Nz    # centres
    dim = orc["oracleA"]["dim"]
    layout = orc["layout"]["FO_species"]
    X = np.zeros((N + 1, dim), dtype=complex)
    i0 = 1
    Ep = prof[:, i0:i0 + 3 * Nz].reshape(N + 1, Nz, 3); i0 += 3 * Nz
    Bp = prof[:, i0:i0 + 3 * Nz].reshape(N + 1, Nz, 3); i0 += 3 * Nz
    Vp = prof[:, i0:i0 + 2 * Nz * Nc * 4].reshape(N + 1, 2, Nz, Nc, 4); i0 += 2 * Nz * Nc * 4
    Cnt = prof[:, i0:i0 + 2 * Nz * Nc].reshape(N + 1, 2, Nz, Nc)
    X[:, 0] = Ep[:, :, 0] @ ph_c
    X[:, 1] = Ep[:, :, 1] @ ph_c
    X[:, 2] = Bp[:, :, 0] @ ph_b
    X[:, 3] = Bp[:, :, 1] @ ph_b
    off = 4
    for name in layout:
        s = 0 if name == "electron" else 1
        for c in range(Nc):
            X[:, off] = Vp[:, s, :, c, 0] @ ph_c
            X[:, off + 1] = Vp[:, s, :, c, 1] @ ph_c
            off += 2
    if off != dim:
        res["errors"].append("state layout mismatch")
        return finish("ERROR")
    T = np.array(orc["oracleA"]["T_real"]) + 1j * np.array(orc["oracleA"]["T_imag"])
    wts = np.array(orc["oracleA"]["weights"])
    wsq = np.sqrt(wts)

    def wn(x):
        return float(np.sqrt(np.sum(wts * np.abs(x) ** 2)))

    # initial state vs the declared initial condition (the measured X_0 is half the complex amplitude)
    X0_decl = np.array([complex(*z) for z in orc["X0"]])
    ic_dev = wn(X[0] - 0.5 * X0_decl) / wn(0.5 * X0_decl)
    res["metrics"]["initial_state_vs_declared_rel"] = ic_dev
    if not ic_dev <= 1e-12:
        res["errors"].append("initial state differs from the declared IC: %g" % ic_dev)
        return finish("ERROR")

    # a-priori bounds must support the thresholds (README section 7): bound <= threshold/bound_margin
    if prod_amp:
        for key in ("F1_freq_rel", "F3_purity", "F4_energy"):
            b = orc["bounds"][key]
            if not b <= thr[key] / thr["bound_margin"]:
                res["errors"].append("a-priori bound %s = %g exceeds threshold/%g: criterion not supported" % (key, b, thr["bound_margin"]))
        if res["errors"]:
            return finish("ERROR")

    # ------------------------------------------------------------------------- common checks
    crit = res["criteria"]
    met = res["metrics"]
    finite = bool(np.all(np.isfinite(diag)) and np.all(np.isfinite(prof)))
    met["all_finite"] = finite

    # F6 particle accounting
    ne_exp = G.NXY * G.NXY * G.NZ * G.PPC_XY * G.PPC_XY * G.PPC_Z
    plane_exp = G.NXY * G.NXY * G.PPC_XY * G.PPC_XY
    f6 = bool(np.all(diag[:, 8] == ne_exp) and np.all(diag[:, 9] == ne_exp) and np.all(diag[:, 10] == 0)
              and np.all(diag[:, 11] == G.NXY * G.NXY * G.NZ) and np.all(Cnt == plane_exp))
    crit["F6_particles"] = {"value": {"N_e_minmax": [float(diag[:, 8].min()), float(diag[:, 8].max())],
                                      "N_i_minmax": [float(diag[:, 9].min()), float(diag[:, 9].max())],
                                      "ghost_max": float(diag[:, 10].max()),
                                      "plane_counts_ok": bool(np.all(Cnt == plane_exp))},
                            "threshold": "exact (%d per species, %d per sub-lattice plane, 0 in ghost blocks)" % (ne_exp, plane_exp),
                            "pass": f6}
    # F7 GMRES (v2: the solver's own residual estimate parsed from stdout; v3: the true residual of the
    # production solver report, every step, README 14.6)
    gmax = max(g[1] for g in gm)
    if not v3:
        f7 = all(g[2] in (0, 3) for g in gm) and gmax <= tau
        crit["F7_gmres"] = {"value": {"n_solves": len(gm), "max_rel_residual": gmax,
                                      "max_matvec": max(g[0] for g in gm),
                                      "nonzero_iError": sum(1 for g in gm if g[2] not in (0, 3))},
                            "threshold": tau, "pass": bool(f7)}
    else:
        rho = [r_[1] for r_ in srep]
        f7 = all(r_[4] == 0 for r_ in srep) and all(x <= tau for x in rho)
        crit["F7_gmres"] = {"value": {"n_solves": len(srep), "max_true_rel_residual": max(rho),
                                      "max_iterations_per_step": max(r_[3] for r_ in srep),
                                      "mean_iterations_per_step": float(np.mean([r_[3] for r_ in srep])),
                                      "max_calls_per_step": max(r_[2] for r_ in srep),
                                      "steps_with_restart": sum(1 for r_ in srep if r_[2] > 1),
                                      "nonzero_status": sum(1 for r_ in srep if r_[4] != 0),
                                      "max_first_call_rel_residual": max(r_[5] for r_ in srep),
                                      "gmres_stdout_calls": len(gm), "gmres_stdout_max_estimate": gmax},
                            "threshold": tau, "pass": bool(f7)}
        # F9 information: true residual / GMRES estimate for single-call steps (stdout lines are consumed per
        # step by nGmresCalls; only meaningful if the line count equals the total number of calls)
        if len(gm) == sum(r_[2] for r_ in srep):
            i_, ratios = 0, []
            for r_ in srep:
                if r_[2] == 1 and gm[i_][1] > 0:
                    ratios.append(r_[1] / gm[i_][1])
                i_ += r_[2]
            met["true_vs_gmres_estimate_single_call"] = {"n": len(ratios), "max": max(ratios) if ratios else None,
                                                          "median": float(np.median(ratios)) if ratios else None}
    # F5 transverse structure (x-y uniformity), relative to the largest mode amplitude of the run
    ampE = float(np.max(np.sqrt(np.sum(Ep[:, :, :2] ** 2, axis=2))))
    ampB = float(np.max(np.sqrt(np.sum(Bp[:, :, :2] ** 2, axis=2))))
    ampVi = float(np.max(np.sqrt(np.sum(Vp[:, 1, :, :, :2] ** 2, axis=3))))
    f5v = {"E": float(np.max(diag[:, 12]) / ampE), "B": float(np.max(diag[:, 13]) / ampB),
           "v_ion": float(np.max(diag[:, 14]) / ampVi)}
    if cs["electron"] == "FO":
        ampVe = float(np.max(np.sqrt(np.sum(Vp[:, 0, :, :, :2] ** 2, axis=3))))
        f5v["v_electron"] = float(np.max(diag[:, 15]) / ampVe)
    crit["F5_transverse"] = {"value": f5v, "threshold": thr["F5_transverse"],
                             "pass": bool(finite and all(v <= thr["F5_transverse"] for v in f5v.values()))}
    if v3:
        # README 14.7: long-run x-y growth diagnostic G1, ungated (no criterion, never changes the status)
        g1 = {"E": growth_diagnostic(diag[:, 12] / ampE), "B": growth_diagnostic(diag[:, 13] / ampB),
              "v_ion": growth_diagnostic(diag[:, 14] / ampVi)}
        if cs["electron"] == "FO":
            g1["v_electron"] = growth_diagnostic(diag[:, 15] / ampVe)
        met["G1_nonuniform_growth_diagnostic"] = g1
    # second-order quantities (information)
    met["max_Ez_over_Eperp"] = float(np.max(diag[:, 16]) / ampE)
    met["max_dBz_over_Bperp"] = float(np.max(diag[:, 17]) / ampB)
    met["max_vz_FO"] = float(np.max(diag[:, 18]))
    met["max_vpar_GC"] = float(np.max(diag[:, 19]))

    # F4 energy (code units): W = |E|^2 V/(2 kappa) + c_E |dB|^2 V/(2 kappa) + KE_FO + pol (GC)
    V = h ** 3
    kap, cE = us["kappa"], us["c_E"]
    W = diag[:, 2] * V / (2 * kap) + cE * diag[:, 3] * V / (2 * kap) + 0.5 * us["mi"] * w_expect * diag[:, 4]
    if cs["electron"] == "FO":
        W = W + 0.5 * us["me"] * w_expect * diag[:, 5]
    elif cs["pol"] == "on":
        W = W + 0.5 * us["me"] * w_expect * diag[:, 6] / pp["B0"] ** 2
    dW = float(np.max(np.abs(W / W[0] - 1.0)))
    # oracle energy of the measured initial Fourier state X (= a/2 for the real field Re(a e^{ikz})):
    # the z-average of w_i (Re a_i e^{ikz})^2 is w_i |a_i|^2/2, so W = volume x 2 sum_i w_i |X_i|^2
    W0_or = 2.0 * wn(X[0]) ** 2 * (G.NXY * G.NXY * G.NZ * V)
    met["W0_code_vs_oracle_rel"] = rel(W[0], W0_or)
    met["vpar_energy_fraction_max"] = float(np.max(0.5 * us["me"] * w_expect * diag[:, 7] / W)) if gc else 0.0
    crit["F4_energy"] = {"value": dW, "threshold": thr["F4_energy"], "pass": bool(finite and dW <= thr["F4_energy"])}

    # ------------------------------------------------------------------------- eigenmode runs
    lamA = complex(*orc["oracleA"]["lambda"])
    wA = orc["oracleA"]["omega"]
    series = {"n": list(range(N + 1)), "W": W.tolist()}
    if cs["init"] == "eig":
        vecA = X0_decl
        psiE = vecA[:2] / np.linalg.norm(vecA[:2])
        amp = X[:, :2] @ np.conj(psiE)
        dphi = np.angle(amp[1:] / amp[:-1])
        Phi = np.concatenate([[0.0], np.cumsum(dphi)])
        nn = np.arange(N + 1, dtype=float)
        slope = np.polyfit(nn, Phi, 1)[0]
        w_meas = -slope / dt
        gslope = np.polyfit(nn, np.log(np.abs(amp)), 1)[0]
        f1 = rel(w_meas, wA)
        per_period = abs(gslope) * 2 * math.pi / abs(wA * dt)
        pred = np.array([lamA ** n * X[0] for n in range(N + 1)])
        purity = float(max(wn(X[n] - pred[n]) for n in range(N + 1)) / wn(X[0]))
        crit["F1_frequency"] = {"value": f1, "threshold": thr["F1_freq_rel"], "pass": bool(finite and f1 <= thr["F1_freq_rel"])}
        crit["F2_growth"] = {"value": per_period, "threshold": thr["F2_growth_per_period"],
                             "pass": bool(finite and per_period <= thr["F2_growth_per_period"])}
        crit["F3_purity"] = {"value": purity, "threshold": thr["F3_purity"], "pass": bool(finite and purity <= thr["F3_purity"])}
        wB = orc["oracleB"]["omega"]
        if orc["oracleB"]["B1_applies"]:
            b1 = rel(w_meas, wB)
            crit["B1_continuum"] = {"value": b1, "threshold": thr["B1_continuum_rel"], "pass": bool(finite and b1 <= thr["B1_continuum_rel"])}
        met.update({"omega_meas": w_meas, "omega_A": wA, "omega_B": wB, "omega_meas_over_wce": w_meas / pp["wce"],
                    "omega_A_over_wce": orc["oracleA"]["omega_over_wce"], "omega_meas_vs_A_signed": w_meas / wA - 1.0,
                    "omega_meas_vs_B_rel": rel(w_meas, wB),
                    "omega_meas_vs_stix_rel": rel(w_meas, orc["oracleB"]["omega_stix_R"]),
                    "omega_meas_vs_gc_nopol_rel": rel(w_meas, orc["oracleB"]["omega_gc_nopol"]),
                    "omega_meas_vs_gc_pol_rel": rel(w_meas, orc["oracleB"]["omega_gc_pol"]),
                    "growth_per_step": gslope, "phase_advance_total_rad": float(abs(Phi[-1])),
                    "periods_covered": float(abs(Phi[-1]) / (2 * math.pi))})
        series["amp_re"] = amp.real.tolist(); series["amp_im"] = amp.imag.tolist()
        for key in ("F1_freq_rel", "F3_purity", "F4_energy"):
            met["apriori_bound_" + key] = orc["bounds"][key]
    else:
        # E-only (broadband in frequency) runs: whole-state trajectory vs oracle A, measured spectrum
        P_ = np.eye(dim, dtype=complex)
        dev, nrm = 0.0, 0.0
        for n in range(N + 1):
            pr = P_ @ X[0]
            dev = max(dev, wn(X[n] - pr))
            nrm = max(nrm, wn(pr))
            P_ = T @ P_
        s2 = dev / nrm
        crit["S2_eonly_trajectory"] = {"value": s2, "threshold": thr["S2_eonly_dev"], "pass": bool(finite and s2 <= thr["S2_eonly_dev"])}
        mu, om, om_sd, r, sv = dmd(X.T, dt, wsq)
        lam_or = np.array([complex(*e["lambda"]) for e in orc["oracleA"]["spectrum"]])
        near = [float(np.min(np.abs(lam_or - m))) for m in mu]
        met["dmd"] = {"rank": r, "singular_values_rel": (sv / sv[0]).tolist(),
                      "omega_sd_over_wce": [float(x / pp["wce"]) for x in om_sd],
                      "abs_mu_minus_1": [float(abs(m) - 1.0) for m in mu], "distance_to_oracle_lambda": near}
        spur_exp = orc["spurious"]["omega_sd_expected"]
        if cs["pol"] == "on":
            mx_or = orc["oracleA"]["max_omega_sd_over_wce"]
            mx_dmd = float(np.max(np.abs(om_sd)) / pp["wce"])
            crit["S1_oracleA_no_spurious"] = {"value": mx_or, "threshold": thr["S1_max_freq_over_wce"],
                                              "pass": bool(mx_or <= thr["S1_max_freq_over_wce"])}
            crit["S1_measured_no_spurious"] = {"value": mx_dmd, "threshold": thr["S1_max_freq_over_wce"],
                                               "pass": bool(finite and mx_dmd <= thr["S1_max_freq_over_wce"])}
        else:
            # positive control: the spurious branch exists in oracle A, is excited, and is measured
            idx = orc["oracleA"]["spurious_indices"]
            efr = sum(orc["oracleA"]["spectrum"][j]["X0_energy_fraction"] for j in idx)
            found = [float(abs(x) / spur_exp) for x in om_sd if abs(abs(x) / spur_exp - 1.0) <= thr["S3_spurious_freq_rel"]]
            crit["S3_poloff_control"] = {"value": {"oracle_spurious_modes": len(idx), "X0_energy_fraction": efr,
                                                   "measured_ratio_to_expected": found},
                                         "threshold": {"freq_rel": thr["S3_spurious_freq_rel"], "energy_fraction_min": thr["S3_spurious_amp_min"]},
                                         "pass": bool(len(idx) >= 1 and efr >= thr["S3_spurious_amp_min"] and len(found) >= 1)}
        met["omega_sd_spurious_expected_over_wce"] = spur_exp / pp["wce"]
        series["E_re"] = X[:, 0].real.tolist(); series["E_im"] = X[:, 0].imag.tolist()

    # linearity runs (amplitudes 1e-3, 5e-4): only the purity enters L1 (campaign summary)
    if not prod_amp:
        res["notes"].append("linearity run: criteria F1-F5 are information; L1 is evaluated in summary.json from the pair")
        for kk in list(crit):
            if kk.startswith("F") and kk not in ("F6_particles", "F7_gmres"):
                crit[kk]["information_only"] = True

    json.dump(series, open(os.path.join(rd, "series.json"), "w"))
    failed = [kk for kk, v in crit.items() if not v["pass"] and not v.get("information_only")]
    res["first_failing_criterion"] = failed[0] if failed else None
    res["failing_criteria"] = failed
    return finish("FAIL" if failed else "PASS")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as e:
        print("gcv06_check.py ERROR:", repr(e), file=sys.stderr)
        raise
