#!/usr/bin/python3 -I
"""
GCV-05 / GCV-03 (provisional): self-test of the checker (gcv05_check.py), NOT a test of AMPS and NOT
validation evidence.  It writes synthetic run directories whose 'code outputs' (gcv05_diag.dat,
gcv05_gcv03.dat, gcv05_code_manifest.txt, stdout.log with GMRES lines) are generated from
  (a) the oracle's exact trajectory           -> the checker must report PASS;
  (b) the oracle's float64 defect model 'polarization in deposit only'  -> FAIL with A5, G1, G2;
  (c) the defect model 'E x B sign flipped'    -> FAIL with A1;
  (d) (a) with one GMRES report above tau      -> ERROR;
  (e) (a) with a wrong polarization flag in the manifest -> ERROR,
and runs the checker on them.  It exercises the column layout, unit conversions and criteria logic.

Usage: gcv05_check_selftest.py <params.txt> <workdir> [v1|v2|v3]      (workdir must not exist; default v1)
  v2 (README section 18): runs gcv05_check_v2.py on the same synthetic directories (with a v2 parameter file,
  gcv05v2_params_*) plus a case with a failed per-marker pairing; expectations are per gate, and in a case
  whose GCV-05 gate is not decidable at tau_v2 (C4) that gate must be ERROR.
  v3 (README section 21): runs gcv05_check_v3.py (with a v3 parameter file, gcv05v3_params_*); the synthetic
  directories also hold gcv05_solver.dat (true relative residuals, 0.1 tau) and the solver-settings manifest keys.
  Additional cases: a step whose true residual exceeds tau_v3 (GCV-05 ERROR), a stop by ResidualPolicy Error
  (exit code 1, truncated outputs: ERROR), a wrong preconditioner reported by the executable (ERROR) and a
  build without the solver API (ERROR).  The v1/v2 checkers ignore the added file and keys.  v3 also checks the
  run's part of the GCV-05 Phase-1 gate (README 21.7): expected PASS for the exact case (in C4 with only G1, G2,
  A3, A6 included and A1, A2, A4, A5 excluded as ERROR), FAIL for a defect whose oracle-predicted metric exceeds the
  threshold of an included criterion, ERROR for the infrastructure / solver / pairing cases.
Exit code 0 if every case gives the expected status, 1 otherwise.
"""
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True   # keep the source directory clean
sys.path.insert(0, HERE)
import gcv05_oracle as O  # noqa: E402


def write_case(wd, name, p_lines, orc, md, traj, f64, manifest_override=None, gmres_bad=False, pairing_bad=False,
               solver_bad=False, policy_stop=False):
    import numpy as np
    rd = os.path.join(wd, name)
    os.makedirs(rd)
    with open(os.path.join(rd, "gcv05.params"), "w") as f:
        f.writelines(p_lines)
    with open(os.path.join(rd, "oracle.json"), "w") as f:
        json.dump(orc, f)
    p = O.read_params(os.path.join(rd, "gcv05.params"))
    N = int(p["n_steps"][0])
    ncell = int(p["cells_per_dim"][0])
    nl = int(p["particles_per_cell_dim"][0])
    npart = ncell ** 3 * nl ** 3
    b = [float(v) for v in md["b"]]
    mu = float(p["mu_electron"][0])
    w = float(md["weight"])
    E, vp, vi, Vp, Eth = traj
    # manifest (the declared values the checker expects; masses etc. from the oracle)
    m = orc["model"]
    dc = orc["declared_constants"]
    man = {
        "unit_mode": md["mode"], "case": p["case"][0], "compiled_unit_mode": md["mode"],
        "avx_instructions_usage_mode": 0, "avx_instructions_usage_mode_off": 0, "ecsim_mode": 0, "ecsim_mode_new": 0,
        "stencil_number": 81, "field_solver_b_mode_center": 1, "gyrokinetic_model_mode_on": 1,
        "use_magnetic_moment_on": 1, "use_particle_v_parallel_norm_on": 1, "compilation_mode_mpi": 1,
        "cuda_mode_off": 1, "block_cells": "4 4 4", "ghost_cells": "1 1 1", "mpi_ranks": 1,
        "electron_species": "1 ELECTRON", "ion_species": "0 H_PLUS", "electron_is_gc": 1, "ion_is_gc": 0,
        "polarization_enabled": 1 if md["pol"] else 0, "allow_experimental_gc_coupling": 1,
        "electron_mass_kg": dc["m_electron_kg"], "electron_charge_C": dc["q_electron_C"],
        "ion_mass_kg": dc["m_ion_kg"], "ion_charge_C": dc["q_ion_C"],
        "electron_weight": m["particle_weight"], "ion_weight": m["particle_weight"],
        "global_time_step": p["dt"][0], "ecsim_dtTotal": p["dt"][0], "ecsim_cDt": 0, "ecsim_theta": "0.5",
        "solver_EFieldTol": p["solver_tol"][0], "solver_EFieldIter": p["solver_max_iter"][0],
        "cell_size": m["cell_size"], "n_steps": N, "particles_per_species": npart, "real_corners": ncell ** 3,
        "B0": " ".join(p["B0"]), "v_parallel0_electron": p["v_parallel0_electron"][0],
        "mu_electron": p["mu_electron"][0], "v0_ion": " ".join(p["v0_ion"]),
        "units_Si2NoQ": 0, "units_Si2NoM": 0,
        # v3 (README 21.1): solver settings as read back by the driver (ignored by the v1/v2 checkers)
        "solver_api_available": 1, "solver_v3_configuration_applied": 1 if "solver_preconditioner" in p else 0,
        "solver_settings_preconditioner": p.get("solver_preconditioner", ["None"])[0],
        "solver_settings_residual_policy": p.get("solver_residual_policy", ["Report"])[0],
        "solver_settings_max_restarts": p.get("solver_max_restarts", ["0"])[0],
        "solver_settings_max_iter_per_call": p["solver_max_iter"][0], "solver_settings_tol": p["solver_tol"][0],
    }
    if md["mode"] == "NORM":
        man.update({"ecsim_LightSpeed": 1, "ecsim_E_conv": 1, "ecsim_B_conv": 1, "ecsim_mass_conv": 0,
                    "ecsim_charge_conv": 0, "ecsim_length_conv": 1,
                    "units_si2no_q_electron": m["q_code_units"][0], "units_si2no_m_electron": m["m_code_units"][0],
                    "units_si2no_q_ion": m["q_code_units"][1], "units_si2no_m_ion": m["m_code_units"][1]})
    else:
        man.update({"ecsim_LightSpeed": m["LightSpeed_cm_per_s"], "ecsim_E_conv": m["E_conv"], "ecsim_B_conv": "1e4",
                    "ecsim_mass_conv": "1e3", "ecsim_charge_conv": m["charge_conv"], "ecsim_length_conv": "1e2",
                    "units_si2no_q_electron": 0, "units_si2no_m_electron": 0, "units_si2no_q_ion": 0,
                    "units_si2no_m_ion": 0})
    if manifest_override:
        man.update(manifest_override)
    with open(os.path.join(rd, "gcv05_code_manifest.txt"), "w") as f:
        for k, v in man.items():
            f.write("%s %s\n" % (k, v))
    # diagnostics rows (exactly uniform state: zero deviations)
    with open(os.path.join(rd, "gcv05_diag.dat"), "w") as f:
        f.write("# synthetic\n")
        for n in range(N + 1):
            e = E[n]
            Eb = sum(e[i] * b[i] for i in range(3))
            V = Vp[n] if n > 0 else [float(p["v_parallel0_electron"][0]) * x for x in b]
            th = Eth[n] if n > 0 else [0.0, 0.0, 0.0]
            vals = [n, n * float(p["dt"][0])] + list(e) + [0.0, sum(x * x for x in e), Eb * Eb] + \
                   [vp[n], 0.0, npart * vp[n] ** 2] + list(V) + [0.0] + list(vi[n]) + [0.0, npart * sum(x * x for x in vi[n])] + \
                   list(th) + [0.0] + [npart, npart, 0, ncell ** 3, 0] + [0.0, 0.0, 0.0] + [0.0, 0.0]
            f.write(" ".join("%.17e" % v for v in vals) + "\n")
        f.write("# GCV05_COMPLETED %d\n" % N)
    # GCV-03 rows: J_solve = Jhat + K E^theta (Gaussian), from the float64 model of the same case
    Jg = float(md["J_to_gauss"])
    Ec = float(md["E_to_gauss"])
    with open(os.path.join(rd, "gcv05_gcv03.dat"), "w") as f:
        f.write("# synthetic\n")
        K = np.array(f64["K"])
        for k in range(N):
            js = [Jg * v for v in f64["J_solve"][k]]
            jh = [Jg * v for v in f64["Jhat"][k]]
            me = [js[i] - jh[i] for i in range(3)]
            KG = (Jg / Ec * K).flatten().tolist()
            vals = [k] + js + [0.0] + jh + me + [0.0] + KG + [0.0]
            f.write(" ".join("%.17e" % v for v in vals) + "\n")
        f.write("# GCV05_COMPLETED %d\n" % N)
    # v2 adapter rows (README 18.2): per-corner J_solve - J_push of a uniform state = the uniform difference
    with open(os.path.join(rd, "gcv05_gcv03_v2.dat"), "w") as f:
        f.write("# synthetic\n")
        for k in range(N):
            js = [Jg * v for v in f64["J_solve"][k]]
            jp = [Jg * v for v in f64["J_push"][k]]
            je = [Jg * v for v in f64["J_e_push"][k]]
            dmax = math.sqrt(sum((x - y) ** 2 for x, y in zip(js, jp)))
            npair = npart - 1 if (pairing_bad and k == 5) else npart
            vals = [k, dmax] + jp + [0.0] + je + [npair, npart, 1 if npair != npart else 0, 0, 0, 1e-15,
                                                  math.sqrt(sum(x * x for x in js))]
            f.write(" ".join("%.17e" % v for v in vals) + "\n")
        f.write("# GCV05_COMPLETED %d\n" % N)
    tau = float(p["solver_tol"][0])
    with open(os.path.join(rd, "stdout.log"), "w") as f:
        for k in range(N):
            err = 10 * tau if (gmres_bad and k == 7) else 0.1 * tau
            f.write(" linear_solver_wrapper: After nMatVec, Error, iError=           3   %.16E           0\n" % err)
    # v3 solver report (README 21.4): n, rho_true, n_calls, n_iterations, converged, rho_first_call
    with open(os.path.join(rd, "gcv05_solver.dat"), "w") as f:
        f.write("# synthetic\n")
        for n in range(1, N + 1):
            if policy_stop and n == 9:
                break
            rho = 3.0 * tau if (solver_bad and n == 11) else 0.1 * tau
            cv = 0 if (solver_bad and n == 11) else 1
            f.write("%d %.17e %d %d %d %.17e %d %d %.17e %d\n" % (n, rho, 1, 3, cv, rho, n - 1, 0, 0.05, 1 if cv else 2))
        if not policy_stop:
            f.write("# GCV05_COMPLETED %d\n" % N)
    if policy_stop:
        with open(os.path.join(rd, "stderr.log"), "w") as f:
            f.write("$PREFIX: linear solver: true relative residual 3.1e-12 > Tol after all restarts (ResidualPolicy=Error)\n")
    with open(os.path.join(rd, "exit_code"), "w") as f:
        f.write("1\n" if policy_stop else "0\n")
    return rd


def main():
    if len(sys.argv) not in (3, 4):
        print(__doc__)
        return 2
    import numpy as np
    params, wd = sys.argv[1], sys.argv[2]
    defn = sys.argv[3] if len(sys.argv) == 4 else "v1"
    if defn not in ("v1", "v2", "v3"):
        print(__doc__)
        return 2
    checker = {"v1": "gcv05_check.py", "v2": "gcv05_check_v2.py", "v3": "gcv05_check_v3.py"}[defn]
    if os.path.exists(wd):
        print("workdir exists")
        return 2
    os.makedirs(wd)
    p_lines = open(params).readlines()
    orc_path = os.path.join(wd, "oracle.json")
    r = subprocess.run(["/usr/bin/python3", "-I", os.path.join(HERE, "gcv05_oracle.py"), params, orc_path],
                       stdout=subprocess.DEVNULL)
    if r.returncode != 0:
        print("oracle failed")
        return 1
    orc = json.load(open(orc_path))
    p = O.read_params(params)
    md = O.build_model(p)
    N = int(p["n_steps"][0])
    from decimal import Decimal as D
    x0 = [D(0), D(0), D(0), D(p["v_parallel0_electron"][0])] + [D(v) for v in p["v0_ion"]]

    tr, ts = orc["trajectory"], orc["transitions"]
    exact = (tr["E"], tr["v_par"], tr["v_ion"], [None] + ts["Vprime_e"], [None] + ts["E_theta"])
    f_ok = O.ecsim_form(md, x0, N)

    def model_traj(o):
        mm = O.ecsim_form(md, x0, N, o)
        return mm, ([list(v) for v in mm["E"]], list(mm["vpar"]), [list(v) for v in mm["vi"]],
                    [None] + [list(v) for v in mm["Vprime"][1:]], [None] + [list(v) for v in mm["E_theta"][1:]])

    # v2/v3: is the GCV-05 gate decidable at the declared tau for this case?  (README 18.1, 21.3)
    TH = {"A1_E": 1e-8, "A2_vpar": 1e-8, "A3_v_ion": 1e-8, "A4_energy": 1e-9, "A5_Vprime": 1e-8}
    dec05 = all(orc["a_priori_bounds"][k] < v for k, v in TH.items())

    def g05(x):  # expected GCV-05 gate status in v2
        return x if dec05 else "ERROR"

    def overall(g):
        return "ERROR" if "ERROR" in g.values() else ("FAIL" if "FAIL" in g.values() else "PASS")

    # (name, traj, f64, manifest override, gmres_bad, pairing_bad, expected v1 status, required v1 failing,
    #  expected v2/v3 gate statuses, v3 solver_bad, v3 policy_stop)
    cases = [("exact", exact, f_ok, None, False, False, "PASS", None, {"GCV-05": g05("PASS"), "GCV-03": "PASS"})]
    if md["pol"]:
        mm, t = model_traj({"pol_push": 0.0})
        cases.append(("pol_deposit_only", t, mm, None, False, False, "FAIL", {"A5", "G1", "G2"},
                      {"GCV-05": g05("FAIL"), "GCV-03": "FAIL"}))
    mm, t = model_traj({"exb_dep": -1.0, "exb_push": -1.0})
    cases.append(("exb_flipped", t, mm, None, False, False, "FAIL", {"A1"}, {"GCV-05": g05("FAIL"), "GCV-03": "PASS"}))
    if defn in ("v1", "v2"):
        cases.append(("gmres_not_converged", exact, f_ok, None, True, False, "ERROR", None, {"GCV-05": "ERROR", "GCV-03": "PASS"}))
    cases.append(("wrong_pol_flag", exact, f_ok, {"polarization_enabled": 0 if md["pol"] else 1}, False, False, "ERROR", None,
                  {"GCV-05": "ERROR", "GCV-03": "ERROR"}))
    if defn in ("v2", "v3"):
        cases.append(("pairing_failure", exact, f_ok, None, False, True, None, None, {"GCV-05": g05("PASS"), "GCV-03": "ERROR"}))
    cases = [c + (False, False) for c in cases]
    if defn == "v3":
        # a GMRES line above tau is information only in v3 (the decision uses the true residual)
        cases.append(("arnoldi_estimate_above_tau", exact, f_ok, None, True, False, None, None,
                      {"GCV-05": g05("PASS"), "GCV-03": "PASS"}, False, False))
        cases.append(("true_residual_above_tau", exact, f_ok, None, False, False, None, None,
                      {"GCV-05": "ERROR", "GCV-03": "PASS"}, True, False))
        cases.append(("residual_policy_stop", exact, f_ok, None, False, False, None, None,
                      {"GCV-05": "ERROR", "GCV-03": "ERROR"}, False, True))
        cases.append(("wrong_preconditioner_reported", exact, f_ok, {"solver_settings_preconditioner": "None"}, False, False,
                      None, None, {"GCV-05": "ERROR", "GCV-03": "ERROR"}, False, False))
        cases.append(("no_solver_api", exact, f_ok, {"solver_api_available": 0, "solver_v3_configuration_applied": 0}, False,
                      False, None, None, {"GCV-05": "ERROR", "GCV-03": "ERROR"}, False, False))

    # README 21.7: expected status of the run's Phase-1 gate items (v3)
    TH_ALL = dict(TH, G1_gcv03_first_step=1e-10, G2_gcv03_all_steps=1e-10)
    KEY = {"A1": "A1_E", "A2": "A2_vpar", "A3": "A3_v_ion", "A4": "A4_energy", "A5": "A5_Vprime",
           "G1": "G1_gcv03_first_step", "G2": "G2_gcv03_all_steps"}
    SCOPE = {"C1": ("A1", "A2", "A3", "A4", "A5", "A6", "G1", "G2"), "C2": ("A1", "A2", "A3", "A4", "A5", "A6", "G1", "G2"),
             "C3": ("A1", "A2", "A3", "A4", "A5", "A6", "G1", "G2"), "C4": ("A3", "A6", "G1", "G2")}
    inc = SCOPE[p["case"][0].upper()]
    DEFECT = {"pol_deposit_only": "polarization_in_deposit_only", "exb_flipped": "exb_sign_flipped_deposit_and_push"}

    def scope_expect(name):
        if name in ("exact", "arnoldi_estimate_above_tau"):
            return "PASS"
        if name in DEFECT:
            m = orc["defect_scenarios"][DEFECT[name]]
            bad = [k for k in inc if k in KEY and not (isinstance(m[KEY[k]], float) and m[KEY[k]] <= TH_ALL[KEY[k]])]
            return "FAIL" if bad else "PASS"
        return "ERROR"

    ok_all = True
    for name, traj, f64, mo, gbad, pbad, expect1, must, gates2, sbad, pstop in cases:
        expect = expect1 if defn == "v1" else overall(gates2)
        rd = write_case(wd, name, p_lines, orc, md, traj, f64, mo, gbad, pbad, sbad, pstop)
        out = os.path.join(rd, "result.json")
        rc = open(os.path.join(rd, "exit_code")).read().strip()
        subprocess.run(["/usr/bin/python3", "-I", os.path.join(HERE, checker), "--params",
                        os.path.join(rd, "gcv05.params"), "--oracle", os.path.join(rd, "oracle.json"), "--rundir", rd,
                        "--label", name, "--exit-code", rc, "--out", out], stdout=subprocess.DEVNULL)
        res = json.load(open(out))
        if defn == "v1":
            ok = res["status"] == expect and (must is None or must <= set(res.get("failing_criteria") or []))
        else:
            ok = res["status"] == expect and res.get("gate_status") == gates2
        if defn == "v3":
            sc = res.get("phase1_gate_scope", {})
            se = scope_expect(name)
            excl_ok = all(v["status"] == "ERROR" for v in sc.get("excluded", {}).values())
            ok = ok and sc.get("status") == se and tuple(sc.get("included_criteria", ())) == inc and excl_ok
            print("    phase1 gate scope: expected %s got %s included=%s excluded=%s failing=%s error=%s" % (
                se, sc.get("status"), sc.get("included_criteria"),
                {k: v["status"] for k, v in sc.get("excluded", {}).items()}, sc.get("failing_included"), sc.get("error_included")))
        if name == "exact" and (defn == "v1" or dec05):
            mets = {k: v for k, v in res["metrics"].items() if k[:1] in "AG" and isinstance(v, float)}
            ok = ok and all(v <= 1e-12 for v in mets.values())
            print("exact: max A/G metric %.2e" % max(mets.values()))
        print("%-22s expected %-5s got %-5s gates=%s failing=%s errors=%s gate_errors=%s -> %s" % (
            name, expect, res["status"], res.get("gate_status"), res.get("failing_criteria"), res.get("errors"),
            {k: len(v) for k, v in res.get("gate_error_reasons", {}).items()}, "ok" if ok else "MISMATCH"))
        ok_all = ok_all and ok
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
