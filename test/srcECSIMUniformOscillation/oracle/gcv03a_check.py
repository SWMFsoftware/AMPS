#!/usr/bin/python3 -I
"""
GCV-03a (provisional) checker: compare one AMPS run with the independent oracle and apply the
frozen acceptance criteria A1-A7 of README.md section 7.

Usage:
  gcv03a_check.py --params P --oracle ORACLE_JSON --rundir DIR --label LABEL
                  --exit-code RC --out RESULT_JSON

Reads from DIR: gcv03a_diag.dat, gcv03a_code_manifest.txt, stdout.log.
Status: PASS / FAIL / ERROR (SKIPPED is decided by the run script).  Exit code 0 always when
result.json was written (the status is in the file), 3 if it could not be written.
"""
import argparse
import json
import math
import os
import re
import sys
from decimal import Decimal

# ---------------- frozen thresholds (README.md section 7; do not edit after the first run) -------
THRESH = {
    "A1_E": 1.0e-8,
    "A2_v_electron": 1.0e-8,
    "A3_v_ion": 1.0e-8,
    "A4_B": 1.0e-10,
    "A5_energy": 1.0e-9,
}
# tolerance for declared-input consistency (manifest vs oracle), relative
INPUT_TOL = 1.0e-14

NCOL = 25


def read_params(fname):
    p = {}
    with open(fname) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if line:
                t = line.split()
                p[t[0]] = t[1:]
    return p


def read_manifest(fname):
    m = {}
    with open(fname) as f:
        for line in f:
            t = line.split()
            if t:
                m[t[0]] = t[1:]
    return m


def rel(a, b):
    a = float(a)
    b = float(b)
    if b == 0.0:
        return abs(a)
    return abs(a - b) / abs(b)


def norm3(v):
    return math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--params", required=True)
    ap.add_argument("--oracle", required=True)
    ap.add_argument("--rundir", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--exit-code", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    res = {"test": "GCV-03a (provisional)", "label": a.label, "rundir": a.rundir,
           "thresholds": THRESH, "status": None, "errors": [], "criteria": {}, "metrics": {},
           "info": {}}

    def finish(status):
        res["status"] = status
        try:
            with open(a.out, "w") as f:
                json.dump(res, f, indent=1)
        except OSError as e:
            print("cannot write result:", e)
            return 3
        print(json.dumps({"label": a.label, "status": status,
                          "first_failing": res.get("first_failing_criterion"),
                          "metrics": res["metrics"], "errors": res["errors"]}, indent=1))
        return 0

    # ----------------------------------------------------------------------------- inputs
    try:
        p = read_params(a.params)
        with open(a.oracle) as f:
            orc = json.load(f)
    except (OSError, ValueError) as e:
        res["errors"].append("cannot read params/oracle: %s" % e)
        return finish("ERROR")

    mode = p["unit_mode"][0].upper()
    N = int(p["n_steps"][0])
    tau = float(p["solver_tol"][0])
    res["unit_mode"] = mode

    if not orc["self_check"]["passed"]:
        res["errors"].append("oracle self-check failed")
        return finish("ERROR")

    # a-priori bounds must support the thresholds (README section 6)
    b = orc["a_priori_bounds_from_solver_tol"]
    design = {"A1_E": b["pointwise_E"], "A2_v_electron": b["pointwise_v_electron"],
              "A3_v_ion": b["pointwise_v_ion"], "A4_B": b["B_pointwise"], "A5_energy": b["energy"]}
    res["info"]["a_priori_bounds"] = design
    for k, v in design.items():
        if not (v < THRESH[k]):
            res["errors"].append("a-priori bound %s=%.3e exceeds threshold %.1e" % (k, v, THRESH[k]))
    if res["errors"]:
        return finish("ERROR")

    if a.exit_code != 0:
        res["errors"].append("AMPS run exited with code %d" % a.exit_code)
        return finish("ERROR")

    fdiag = os.path.join(a.rundir, "gcv03a_diag.dat")
    fman = os.path.join(a.rundir, "gcv03a_code_manifest.txt")
    fout = os.path.join(a.rundir, "stdout.log")
    for f in (fdiag, fman, fout):
        if not os.path.isfile(f):
            res["errors"].append("missing output " + f)
    if res["errors"]:
        return finish("ERROR")

    # ----------------------------------------------------------------------------- manifest
    man = read_manifest(fman)
    mdl = orc["model"]
    dc = orc["declared_constants"]
    h = float(mdl["cell_size"])
    nlat = int(p["particles_per_cell_dim"][0])
    checks = []

    def chk(name, code, ref, tol=INPUT_TOL):
        r = rel(code, ref)
        checks.append({"quantity": name, "code": float(code), "declared": float(ref), "rel_diff": r,
                       "ok": r <= tol})

    try:
        if man["compiled_unit_mode"][0] != mode:
            res["errors"].append("compiled unit mode %s != declared %s" % (man["compiled_unit_mode"][0], mode))
        if man["avx_instructions_usage_mode"][0] != man["avx_instructions_usage_mode_off"][0]:
            res["errors"].append("the executable is not a non-AVX build")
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
        chk("ecsim_theta", man["ecsim_theta"][0], "0.5", 0.0)
        chk("cell_size", man["cell_size"][0], mdl["cell_size"])
        chk("solver_EFieldTol", man["solver_EFieldTol"][0], p["solver_tol"][0], 0.0)
        chk("solver_EFieldIter", man["solver_EFieldIter"][0], p["solver_max_iter"][0], 0.0)
        for d in range(3):
            chk("B0[%d]" % d, man["B0"][d], p["B0"][d], 0.0)
            chk("v0_electron[%d]" % d, man["v0_electron"][d], p["v0_electron"][d], 0.0)
            chk("v0_ion[%d]" % d, man["v0_ion"][d], p["v0_ion"][d], 0.0)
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
            chk("ecsim_E_conv", man["ecsim_E_conv"][0], Decimal("1e6") / c_cm)
            chk("ecsim_charge_conv", man["ecsim_charge_conv"][0], Decimal("0.1") * c_cm)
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

    # ----------------------------------------------------------------------------- diagnostics
    rows = []
    completed = False
    with open(fdiag) as f:
        for line in f:
            if line.startswith("# GCV03A_COMPLETED"):
                completed = True
                continue
            if line.startswith("#") or not line.strip():
                continue
            t = line.split()
            if len(t) != NCOL:
                res["errors"].append("diag row with %d columns" % len(t))
                return finish("ERROR")
            rows.append([float(x) for x in t])
    if not completed or len(rows) != N + 1 or [int(r[0]) for r in rows] != list(range(N + 1)):
        res["errors"].append("incomplete diagnostics: completed=%s rows=%d (expected %d)" % (completed, len(rows), N + 1))
        return finish("ERROR")

    # ----------------------------------------------------------------------------- GMRES log (A7)
    gm = []
    rx = re.compile(r"After\s+nMatVec,\s*Error,\s*iError=\s*(\S+)\s+(\S+)\s+(\S+)")
    with open(fout, errors="replace") as f:
        for line in f:
            mm = rx.search(line)
            if mm:
                try:
                    gm.append((int(mm.group(1)), float(mm.group(2).replace("D", "E")), int(mm.group(3))))
                except ValueError:
                    res["errors"].append("unparsable GMRES line: " + line.strip())
    if res["errors"]:
        return finish("ERROR")
    if len(gm) != N:
        res["errors"].append("found %d GMRES reports, expected %d (one per step)" % (len(gm), N))
        return finish("ERROR")

    # ----------------------------------------------------------------------------- metrics
    tr = orc["trajectory"]
    Eo, veo, vio = tr["E"], tr["v_electron"], tr["v_ion"]
    maxE = max(norm3(x) for x in Eo)
    maxve = max(norm3(x) for x in veo)
    maxvi = max(norm3(x) for x in vio)

    def series(c0, cdev, ref, scale):
        mean_err, pt_err, dev = [], [], []
        for r, o in zip(rows, ref):
            d = norm3([r[c0] - o[0], r[c0 + 1] - o[1], r[c0 + 2] - o[2]])
            mean_err.append(d / scale)
            dev.append(r[cdev] / scale)
            pt_err.append((d + r[cdev]) / scale)
        return mean_err, pt_err, dev

    E_mean, E_pt, E_dev = series(2, 5, Eo, maxE)
    ve_mean, ve_pt, ve_dev = series(7, 10, veo, maxve)
    vi_mean, vi_pt, vi_dev = series(12, 15, vio, maxvi)

    B0 = [float(x) for x in p["B0"]]
    absB0 = norm3(B0)
    B_dev = [max(r[21], r[22]) / absB0 for r in rows]

    kappa = float(Decimal(mdl["kappa"]))
    m_e = float(Decimal(mdl["m_code_units"][0]))
    m_i = float(Decimal(mdl["m_code_units"][1]))
    w = float(Decimal(mdl["particle_weight"]))
    L = float(p["xmax"][0]) - float(p["xmin"][0])
    vol = L ** 3
    W = [0.5 * m_e * w * r[11] + 0.5 * m_i * w * r[16] + r[6] * vol / (2.0 * kappa) for r in rows]
    W0 = W[0]
    W_drift = [abs(x - W0) / W0 for x in W]
    W0_oracle = orc["derived"]["energy_density_w0"] * vol

    npart = int(man["particles_per_species"][0])
    ncorner = int(p["cells_per_dim"][0]) ** 3
    counts_ok = all(int(r[17]) == npart and int(r[18]) == npart and int(r[19]) == 0 and int(r[20]) == ncorner
                    for r in rows)

    finite = all(all(math.isfinite(x) for x in r) for r in rows)

    def mx(a):
        return max(a) if all(math.isfinite(x) for x in a) else float("nan")

    met = {
        "A1_E_pointwise_rel": mx(E_pt), "A2_v_electron_pointwise_rel": mx(ve_pt),
        "A3_v_ion_pointwise_rel": mx(vi_pt), "A4_B_rel": mx(B_dev), "A5_energy_drift_rel": mx(W_drift),
        "E_mean_rel": mx(E_mean), "v_electron_mean_rel": mx(ve_mean), "v_ion_mean_rel": mx(vi_mean),
        "E_nonuniformity_rel": mx(E_dev), "v_electron_nonuniformity_rel": mx(ve_dev),
        "v_ion_nonuniformity_rel": mx(vi_dev),
        "E_final_code": rows[-1][2:5], "E_final_oracle": Eo[-1],
        "max_abs_E_code": max(norm3(r[2:5]) for r in rows), "max_abs_E_oracle": maxE,
        "W0_code_vs_oracle_rel": rel(W0, W0_oracle),
        "gmres_max_achieved_rel_residual": max(g[1] for g in gm),
        "gmres_max_matvec": max(g[0] for g in gm), "gmres_nonzero_iError": sum(1 for g in gm if g[2] != 0),
    }
    # code-reported energies (information only): drift of TotalParticleEnergy+TotalWaveEnergy over n>=1
    ce = [r[23] + r[24] for r in rows[1:]]
    if ce and ce[0] != 0.0 and all(math.isfinite(x) for x in ce):
        met["info_code_reported_total_energy_drift_rel"] = max(abs(x - ce[0]) / abs(ce[0]) for x in ce)
    res["metrics"] = met

    crit = {
        "A1": {"value": met["A1_E_pointwise_rel"], "threshold": THRESH["A1_E"]},
        "A2": {"value": met["A2_v_electron_pointwise_rel"], "threshold": THRESH["A2_v_electron"]},
        "A3": {"value": met["A3_v_ion_pointwise_rel"], "threshold": THRESH["A3_v_ion"]},
        "A4": {"value": met["A4_B_rel"], "threshold": THRESH["A4_B"]},
        "A5": {"value": met["A5_energy_drift_rel"], "threshold": THRESH["A5_energy"]},
    }
    for k, c in crit.items():
        c["pass"] = bool(math.isfinite(c["value"]) and c["value"] <= c["threshold"])
    crit["A6"] = {"value": "counts/ghost/corners at every step", "pass": bool(counts_ok)}
    crit["A7"] = {"value": {"n_solves": len(gm), "max_rel_residual": met["gmres_max_achieved_rel_residual"],
                            "nonzero_iError": met["gmres_nonzero_iError"]}, "threshold": tau,
                  "pass": bool(all(g[2] == 0 and g[1] <= tau for g in gm))}
    res["criteria"] = crit
    res["info"]["finite_outputs"] = finite

    def first_exceed(series_, thr):
        for n, x in enumerate(series_):
            if not (math.isfinite(x) and x <= thr):
                return n
        return None
    res["info"]["first_step_exceeding"] = {
        "E": first_exceed(E_pt, THRESH["A1_E"]), "v_electron": first_exceed(ve_pt, THRESH["A2_v_electron"]),
        "v_ion": first_exceed(vi_pt, THRESH["A3_v_ion"]), "B": first_exceed(B_dev, THRESH["A4_B"]),
        "energy": first_exceed(W_drift, THRESH["A5_energy"]),
    }
    failing = [k for k in ("A1", "A2", "A3", "A4", "A5", "A6", "A7") if not crit[k]["pass"]]
    res["first_failing_criterion"] = failing[0] if failing else None
    res["failing_criteria"] = failing
    return finish("PASS" if not failing else "FAIL")


if __name__ == "__main__":
    sys.exit(main())
