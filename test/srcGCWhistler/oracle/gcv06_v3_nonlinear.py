#!/usr/bin/python3 -I
"""
GCV-06 v3 (provisional label) -- coefficient C2 of the O(eps^2) nonlinear term of the F3 purity metric,
derived from the v2 campaign (README section 14.5).  Information source: prior evidence only (the v2
campaign 20261128T045234Z); nothing from a v3 run is used.  The output is the declared table
NONLINEAR_C2_V3 of gcv06_oracle.py; this script reproduces it.

Definition.  d_n = |X_n - lambda_A^n X_0|_W / |X_0|_W (the F3 series, README section 8); F3 = max_n d_n.
At fixed n, d_n scales as eps^2 (collapse of d_n/eps^2 to 1 % over eps = 2e-5, 5e-4, 1e-3 at r100 k0.3 w1
and w100).  So at the declared step count N of a case  F3_nl(eps) = C2 eps^2.  Two behaviours occur:
a secular part growing ~ n^p (p -> 3 from below, |Omega_e| dt >= 10) and a bounded oscillatory part
(|Omega_e| dt <= 1).  Classes: (electron model, polarization, omega_pe/|Omega_e|, k d_e, |Omega_e| dt),
eigenmode runs at eps = 2e-5 (NORM, SI, np 1 and np 4).  Evidence hierarchy per class (README 14.5):
  (i)   "reproduced": >= 2 completed runs (exit 0, finite) whose d_N agree within 5 %.  Their solver
        histories differ (unit system, MPI layout), so the agreement bounds the solver contribution:
        C2 = max d_N / eps^2 over these runs;
  (ii)  else "intact": runs whose x-y non-uniformity of E never exceeded the F5 threshold (1e-6):
        C2 = max d_N / eps^2;
  (iii) else "extrapolated": the run with the longest clean window n <= n_c (n_c = last step before the
        F5 threshold is first exceeded); running envelope D(n) = max_{m<=n} d_m; local envelope
        exponent q = dln D/dln n over [n_c/2, n_c]; C2 = D(n_c) (N/n_c)^(q + DQ) / eps^2, DQ = 0.2.
  (iv)  at |Omega_e| dt >= 10, where the reproduced classes are independent of omega_pe/|Omega_e| to
        <= 2.3 %, C2 is the maximum over omega_pe/|Omega_e| of the class values (no pooling below).
The script also reports the local exponents of d_n on every clean window (n >= 40), all <= 3.11 in v2.

Usage: gcv06_v3_nonlinear.py --campaign <v2 campaign dir> [--extra <run dir> ...] --out c2.json
"""
import argparse
import glob
import gzip
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gcv06_oracle as G  # noqa: E402

DQ = 0.2
W_POOL = 10.0
EPS_V2 = 2.0e-5


def series(rd):
    """d_n, devE_n/amp_E and the declared N of one v2 run directory."""
    orc = json.load(open(os.path.join(rd, "oracle.json")))
    pp = orc["params"]
    fn = os.path.join(rd, "gcv06_prof.dat.gz")
    opener = gzip.open if os.path.exists(fn) else open
    fn = fn if os.path.exists(fn) else os.path.join(rd, "gcv06_prof.dat")
    rows = []
    with opener(fn, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.split()
            if t:
                rows.append([float(x) for x in t])
    prof = np.array(rows)
    Nz, Nc = G.NZ, G.PPC_Z
    n = prof.shape[0]
    k, h = pp["k"], pp["h"]
    jz = np.arange(Nz)
    ph_c = np.exp(-1j * k * jz * h) / Nz
    ph_b = np.exp(-1j * k * (jz + 0.5) * h) / Nz
    dim = orc["oracleA"]["dim"]
    X = np.zeros((n, dim), dtype=complex)
    i0 = 1
    Ep = prof[:, i0:i0 + 3 * Nz].reshape(n, Nz, 3); i0 += 3 * Nz
    Bp = prof[:, i0:i0 + 3 * Nz].reshape(n, Nz, 3); i0 += 3 * Nz
    Vp = prof[:, i0:i0 + 2 * Nz * Nc * 4].reshape(n, 2, Nz, Nc, 4)
    X[:, 0] = Ep[:, :, 0] @ ph_c
    X[:, 1] = Ep[:, :, 1] @ ph_c
    X[:, 2] = Bp[:, :, 0] @ ph_b
    X[:, 3] = Bp[:, :, 1] @ ph_b
    off = 4
    for name in orc["layout"]["FO_species"]:
        s = 0 if name == "electron" else 1
        for c in range(Nc):
            X[:, off] = Vp[:, s, :, c, 0] @ ph_c
            X[:, off + 1] = Vp[:, s, :, c, 1] @ ph_c
            off += 2
    wts = np.array(orc["oracleA"]["weights"])
    lam = complex(*orc["oracleA"]["lambda"])
    w0 = math.sqrt(float(np.sum(wts * np.abs(X[0]) ** 2)))
    d = np.array([math.sqrt(float(np.sum(wts * np.abs(X[i] - lam ** i * X[0]) ** 2))) / w0 for i in range(n)])
    diag = []
    with open(os.path.join(rd, "gcv06_diag.dat")) as f:
        for line in f:
            if not line.startswith("#") and line.split():
                diag.append([float(x) for x in line.split()])
    diag = np.array(diag)
    ampE = float(np.max(np.sqrt(np.sum(Ep[:, :, :2] ** 2, axis=2))))
    devE = diag[:n, 12] / ampE
    return orc, d, devE, int(pp["n_steps"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--campaign", required=True)
    ap.add_argument("--extra", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rds = sorted(glob.glob(os.path.join(a.campaign, "runs", "*_a2e-05_np[14]"))) + list(a.extra)
    runs, cls, pmax = {}, {}, 0.0
    for rd in rds:
        name = os.path.basename(rd)
        try:
            rc = int(open(os.path.join(rd, "exit_code")).read().strip())
        except Exception:
            rc = None
        try:
            orc, d, devE, N = series(rd)
        except Exception as e:  # no usable output
            runs[name] = {"usable": False, "reason": repr(e)}
            continue
        cs = orc["spec"]
        if cs["init"] != "eig" or cs["amp"] != EPS_V2:
            continue
        nrow = len(d) - 1
        completed = (rc == 0 and nrow == N and bool(np.all(np.isfinite(d))))
        bad = [i for i in range(len(devE)) if not devE[i] <= G.THR["F5_transverse"]]
        n_c = min(nrow, (bad[0] - 1) if bad else nrow)
        loc = []
        for lo, hi in ((40, 80), (80, 150), (150, 300), (300, 600)):
            if hi <= n_c and d[lo] > 0:
                loc.append(math.log(d[hi] / d[lo]) / math.log(hi / lo))
        pmax = max([pmax] + loc)
        key = "%s_pol%s_r%g_k%g_w%g" % (cs["electron"].lower(), cs["pol"], cs["ratio"], cs["kde"], cs["wcdt"])
        D = np.maximum.accumulate(d[:n_c + 1])
        q = math.log(D[n_c] / D[max(n_c // 2, 1)]) / math.log(n_c / max(n_c // 2, 1)) if n_c >= 20 else float("nan")
        r = {"usable": True, "class": key, "N": N, "n_c": n_c, "completed": completed, "intact": completed and n_c == N,
             "d_N": float(np.max(d[:N + 1])) if completed else None, "D_clean": float(D[n_c]), "envelope_exponent": q,
             "local_exponents": loc}
        runs[name] = r
        cls.setdefault(key, {"N": N, "runs": []})["runs"].append(name)
    for key, c in cls.items():
        rr = [runs[n] for n in c["runs"]]
        comp = [x for x in rr if x["completed"]]
        rep = []
        for x in comp:
            if any(y is not x and abs(y["d_N"] / x["d_N"] - 1.0) <= 0.05 for y in comp):
                rep.append(x)
        if len(rep) >= 2:
            c.update(rule="(i) reproduced", C2=max(x["d_N"] for x in rep) / EPS_V2 ** 2,
                     d_N=[x["d_N"] for x in rep])
            continue
        intact = [x for x in rr if x["intact"]]
        if intact:
            c.update(rule="(ii) intact", C2=max(x["d_N"] for x in intact) / EPS_V2 ** 2)
            continue
        best = max([x for x in rr if x["n_c"] >= 20], key=lambda x: x["n_c"], default=None)
        if best is None:
            c.update(rule="none", C2=None)
            continue
        p = best["envelope_exponent"] + DQ
        c.update(rule="(iii) extrapolated", C2=best["D_clean"] * (c["N"] / best["n_c"]) ** p / EPS_V2 ** 2,
                 n_c=best["n_c"], p=p)
    # (iv) pooling over omega_pe/|Omega_e| at |Omega_e| dt >= W_POOL, where the reproduced classes show
    # r-independence (ratios reported); no pooling below (r-dependence seen at |Omega_e| dt = 1)
    pool = {}
    for key, c in cls.items():
        e, pol, r, k, w = key.split("_")
        if float(w[1:]) >= W_POOL and c.get("C2") is not None:
            pk = "_".join((e, pol, k, w))
            pool.setdefault(pk, []).append((key, c["C2"], c["rule"]))
    rind = {}
    for pk, lst in pool.items():
        top = max(x[1] for x in lst)
        if len(lst) > 1 and all(x[2].startswith("(i)") for x in lst):
            rind[pk] = max(x[1] for x in lst) / min(x[1] for x in lst)
        for key, c2, rule in lst:
            if top > c2:
                cls[key].update(C2_class_rule=rule, C2_class=c2, rule="(iv) pooled over r (%s)" % rule, C2=top)
    out = {"script": os.path.basename(__file__), "campaign": os.path.abspath(a.campaign), "eps_v2": EPS_V2,
           "DQ": DQ, "W_POOL": W_POOL, "r_independence_ratio_reproduced_classes": rind, "max_local_exponent_clean_n_ge_40": pmax, "classes": cls, "runs": runs}
    json.dump(out, open(a.out, "w"), indent=1, sort_keys=True)
    print("max local exponent of d_n on clean windows (n >= 40): %.3f" % pmax)
    print("r-independence (C2 max/min over omega_pe/|Omega_e|, reproduced classes, |Omega_e| dt >= %g): %s" % (W_POOL, rind))
    for k_ in sorted(cls):
        c = cls[k_]
        print("  %-30s N=%4d C2 = %10.4g   %s%s" % (k_, c["N"], c["C2"] if c["C2"] is not None else float("nan"), c["rule"],
              (" (n_c=%d, p=%.2f)" % (c["n_c"], c["p"])) if "p" in c else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
