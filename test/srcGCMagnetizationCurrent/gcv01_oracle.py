#!/usr/bin/env python3
"""GCV-01 (provisional label) -- independent oracle and evaluator.

Evaluates the node dumps written by the GCV-01 driver (test/srcGCMagnetizationCurrent/main.cpp)
against analytic references derived from first principles (README.md, sections 6, 9-12).
The oracle uses only the fixture parameters (<case>.meta.json) and closed-form formulas; it does not
import or re-use any production code.  Standard library only.

Physics (README section 6):
  GC dipole m_p = -mu w b;  M = sum_p m_p delta(x-X_p);  J_M = c curl M  (Gaussian, ECSIM)
  uniform b, mu; n = n0 (1 + a x_g)  ->  J = c mu n0 a (b x g)       (continuum, uniform in space)
  CIC/Galerkin projection on the fixture lattice (exact for this lattice, see README):
      J_c = c mu (b x g) (nbar_plus - nbar_minus)/h
  nbar_minus/plus: loaded cell-average densities of the cells below/above the node along g (periodic).
  Interior nodes: nbar_plus - nbar_minus = n0 a h  ->  continuum value.
  Periodic boundary plane: -(L-h) n0 a  ->  -15 x interior value (projected sheet current).

Units (README section 6):
  NORM: c = 1; CornerJ in normalized units; J = mu n0 a (b x g).
  SI  : CornerJ [statA/cm^2] = 1e-5 * c_code[cm/s] * J_SI [A/m^2],  J_SI = mu[J/T] n[m^-3] a[1/m].
        c_code is the production ECSIM::LightSpeed reported by the driver. The oracle checks
        exact equality against the independently declared SI value.
  Moments (fix_v2): RhoUiUj = mu|B| (delta_ij - b_i b_j) * ntilde_c  (NORM),
                    RhoUiUj [Ba] = 10 * mu[J/T] B[T] (delta_ij - b_i b_j) * ntilde_c[m^-3]  (SI).

Subcommands:
  evaluate  --run DIR [--out result.json]            evaluate one run (one build, one np)
  cross     --a DIR --b DIR --out cross_np.json        compare two runs (np1 vs np4)
  manifest  --out FILE [--hash PATH ...] key=value ... write a run/build manifest
  summary   --root DIR --out summary.json              collect all results below DIR
"""

import argparse
import glob
import hashlib
import json
import math
import os
import sys
from fractions import Fraction

TEST_ID = "GCV-01"

# ---- frozen acceptance thresholds (README section 12) -------------------------------------------
REL_TOL = 1.0e-10           # A1, A3, M1, M2
FLOOR_FACTOR = 1.0e-12      # J_floor = 1e-12 * c mu n0 / h  (in CornerJ units)

# Exact speed of light in the SI metre definition, expressed in cm/s.
C_CODATA_CMS = 2.99792458e10    # cm/s (exact by definition of the metre)

CASES = ["a_bz_gx", "b_obl_gx", "c_null_obl", "d_bz_gy"]
S2 = os.environ.get("AMPS_GCV01_MAGNETIC_PAIR", "phase1") == "s2"
if S2:
    CASES.append("e_bz_magnetic_ramp")
MOMENT_NAMES = ["Rho", "RhoUx", "RhoUy", "RhoUz", "RhoUxUx", "RhoUyUy", "RhoUzUz", "RhoUxUy", "RhoUyUz", "RhoUxUz"]
# (i,j) of the second moments in dump order RhoUxUx RhoUyUy RhoUzUz RhoUxUy RhoUyUz RhoUxUz
SECOND_MOMENT_IJ = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)]


def cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def finite(x):
    return not (math.isnan(x) or math.isinf(x))


class EvalError(Exception):
    """Integrity failure -> status ERROR."""


# --------------------------------------------------------------------------------------------------
def read_case(run_dir, case):
    meta_path = os.path.join(run_dir, case + ".meta.json")
    if not os.path.isfile(meta_path):
        raise EvalError("missing %s" % meta_path)
    with open(meta_path) as f:
        meta = json.load(f)
    if meta.get("driver_status") != "complete":
        raise EvalError("driver_status != complete for %s" % case)
    if (meta.get("magnetic_pair", "phase1") == "s2") != S2:
        raise EvalError("driver magnetic pair does not match the declared test configuration")
    if bool(meta.get("magnetic_ramp", False)) != (case == "e_bz_magnetic_ramp"):
        raise EvalError("wrong magnetic-ramp fixture")

    files = sorted(glob.glob(os.path.join(run_dir, case + ".rank*.dat")))
    if len(files) != meta["n_ranks"]:
        raise EvalError("case %s: %d rank files, expected %d" % (case, len(files), meta["n_ranks"]))

    ncol_expected = 13 + (10 if meta["moments_on_corner"] else 0)
    N = meta["n_cells_per_direction"]
    nodes = {}   # key -> list of (J[3], moments[10] or None, rank file)
    nrows = 0
    for fn in files:
        with open(fn) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                t = line.split()
                if len(t) != ncol_expected:
                    raise EvalError("%s: %d columns, expected %d" % (fn, len(t), ncol_expected))
                gidx = [int(t[4]), int(t[5]), int(t[6])]
                if any(g < 0 or g > N for g in gidx):
                    raise EvalError("%s: node index %s outside [0,%d]" % (fn, gidx, N))
                vals = [float(x) for x in t[7:]]
                if not all(finite(v) for v in vals):
                    raise EvalError("%s: non-finite value in row %s" % (fn, line.strip()))
                key = tuple(g % N for g in gidx)
                J = vals[3:6]
                mom = vals[6:16] if meta["moments_on_corner"] else None
                nodes.setdefault(key, []).append((J, mom, os.path.basename(fn), gidx))
                nrows += 1
    return meta, nodes, nrows


def unit_setup(meta):
    """Return (F, c_used, info) where CornerJ = F * (mu n a) for the oracle quantities in meta units."""
    info = {}
    if meta["unit_mode"] == "NORM":
        c = meta["light_speed_code"]
        info["light_speed_code"] = c
        if c != 1.0:
            raise EvalError("NORM build with ECSIM::LightSpeed != 1 (%r)" % c)
        F = 1.0                      # c = 1, all quantities normalized
        P_unit = 1.0                 # moments: normalized pressure unit
    elif meta["unit_mode"] == "SI":
        c_code = meta["light_speed_code"]
        c_indep = C_CODATA_CMS
        info["light_speed_code"] = c_code
        info["light_speed_independent"] = c_indep
        info["c_code_vs_independent_rel"] = c_code / c_indep - 1.0
        if c_code != c_indep:
            raise EvalError("SI: ECSIM::LightSpeed differs from the exact 29979245800 cm/s")
        # CornerJ [statA/cm^2] = 1e-5 * c_code * J_SI [A/m^2]  (README section 6)
        F = 1.0e-5 * c_indep
        # RhoUiUj [Ba] = 10 * (J/m^3)
        P_unit = 10.0
    else:
        raise EvalError("unknown unit_mode %r" % meta["unit_mode"])
    return F, P_unit, info


def s2_sawtooth(N, K):
    """Exact dimensionless nodal curl of the periodic midpoint lattice.

    In either transverse direction the tensor S2 sums to one for the
    uniform midpoint lattice. The remaining sum gives centre n/n0, using
    the exact marker weight 1+(X/h−N/2)/N. A face difference gives
    J/(F mu n0/h) along b cross g. Physical SI conversions are outside this
    rational calculation.
    """
    density = [Fraction(0) for _ in range(N)]
    for cell in range(N):
        for marker in range(K):
            x = Fraction(cell) + Fraction(2 * marker + 1, 2 * K)
            w = (1 + (x - Fraction(N, 2)) / N) / K
            for c in range(cell - 1, cell + 2):
                u = abs(x - Fraction(2 * c + 1, 2))
                basis = Fraction(3, 4) - u**2 if u <= Fraction(1, 2) else (Fraction(3, 2) - u)**2 / 2
                density[c % N] += w * basis
    derivative = [density[i] - density[(i - 1) % N] for i in range(N)]
    if N == 16 and K == 3:
        if derivative[0] != Fraction(-265, 432) or derivative[1] != Fraction(-43, 432) or derivative[-1] != derivative[1]:
            raise EvalError("exact S2 sheet coefficients differ from the independent design values")
        if any(d != Fraction(1, N) for d in derivative[2:-1]):
            raise EvalError("exact S2 interior slope differs from the declared density slope")
    return derivative


def evaluate_case(run_dir, case):
    meta, nodes, nrows = read_case(run_dir, case)
    N = meta["n_cells_per_direction"]
    h = meta["h"]
    K = meta["markers_per_axis_K"]
    mu, n0, a, B0 = meta["mu"], meta["n0"], meta["a"], meta["B0"]
    b = meta["b"]
    g = meta["grad_axis"]
    xmin = meta["x_min"]
    F, P_unit, unit_info = unit_setup(meta)

    # ---- A0 integrity -----------------------------------------------------------------------------
    integrity = []
    nexp = N ** 3 * K ** 3
    if meta["n_markers_expected"] != nexp:
        integrity.append("n_markers_expected %d != %d" % (meta["n_markers_expected"], nexp))
    if meta["n_markers_before_exchange"] != nexp or meta["n_markers_after_exchange"] != nexp:
        integrity.append("marker count mismatch")
    if meta["n_real_blocks_global"] != 8:
        integrity.append("real blocks %d != 8" % meta["n_real_blocks_global"])
    if not meta["electron_is_gc_species"]:
        integrity.append("electron not flagged GC")
    if len(nodes) != N ** 3:
        integrity.append("unique nodes %d != %d" % (len(nodes), N ** 3))
    # the global weight must be n0 h^3 / K^3 (fixture definition)
    w0_expected = n0 * h ** 3 / K ** 3
    if abs(meta["W0_global_weight"] / w0_expected - 1.0) > 1e-15:
        integrity.append("W0 %r != n0 h^3/K^3 %r" % (meta["W0_global_weight"], w0_expected))
    if integrity:
        raise EvalError("; ".join(integrity))
    if S2 and (N != 16 or K != 3 or (g >= 0 and abs(a*h*N-1.0)>1e-15)):
        raise EvalError("v2 rational oracle requires the declared 16-cell, three-midpoint sawtooth fixture")

    J_floor = FLOOR_FACTOR * F * mu * n0 / h

    # ---- oracle -----------------------------------------------------------------------------------
    def nbar_cell(icell):
        """loaded cell-average density of cell icell (0..N-1) along g: n0 (1 + a x_centre)"""
        xc = xmin[g] + (icell + 0.5) * h
        return n0 * (1.0 + a * xc)

    if g >= 0:
        ghat = [0.0, 0.0, 0.0]
        ghat[g] = 1.0
        bxg = cross(b, ghat)
        J_interior_closed = [F * mu * n0 * a * c for c in bxg]
        J_sheet_closed = [-F * mu * n0 * a * (N * h - h) / h * c for c in bxg]
    else:
        bxg = [0.0, 0.0, 0.0]

    s2_derivative = s2_sawtooth(N, K) if S2 and g >= 0 else None

    def oracle_J(key):
        if g < 0:
            return [0.0, 0.0, 0.0], "interior"
        ig = key[g]
        if s2_derivative is not None:
            scale = F * mu * n0 / h * float(s2_derivative[ig])
            return [scale * c for c in bxg], "sheet" if min(ig, N-ig) < 2 else "interior"
        n_plus = nbar_cell(ig)
        n_minus = nbar_cell((ig - 1) % N)
        J = [F * mu * c * (n_plus - n_minus) / h for c in bxg]
        kind = "sheet" if ig == 0 else "interior"
        # self-check of the oracle algebra against the closed forms (README section 6)
        ref = J_sheet_closed if kind == "sheet" else J_interior_closed
        for k in range(3):
            if abs(J[k] - ref[k]) > 1e-13 * max(abs(ref[k]), F * mu * n0 * a):
                raise EvalError("oracle self-check failed at %s" % (key,))
        return J, kind

    # ---- metrics ----------------------------------------------------------------------------------
    m = {
        "max_rel_err_interior": 0.0, "max_rel_err_sheet": 0.0,
        "max_abs_offaxis_interior": 0.0, "max_abs_offaxis_sheet": 0.0,
        "null_max_abs": 0.0, "copy_max_abs_diff": 0.0,
        "n_nodes_unique": len(nodes), "n_rows": nrows,
        "n_nodes_interior": 0, "n_nodes_sheet": 0,
    }
    ratios = {"interior": [], "sheet": []}
    dom = None
    if g >= 0:
        dom = max(range(3), key=lambda k: abs(bxg[k]))
    net = [0.0, 0.0, 0.0]
    worst = {"interior": None, "sheet": None}
    sheet_band = [[] for _ in range(N * N)]

    for key in sorted(nodes):
        copies = nodes[key]
        J = copies[0][0]
        for cp in copies[1:]:
            for k in range(3):
                m["copy_max_abs_diff"] = max(m["copy_max_abs_diff"], abs(cp[0][k] - J[k]))
        for k in range(3):
            net[k] += J[k]
        Jo, kind = oracle_J(key)
        m["n_nodes_" + kind] += 1
        if s2_derivative is not None and min(key[g], N-key[g]) <= 2:
            i, j = (key[d] for d in range(3) if d != g)
            sheet_band[i + N*j].append(J[dom])
        for k in range(3):
            if Jo[k] != 0.0:
                r = J[k] / Jo[k]
                err = abs(r - 1.0)
                if err > m["max_rel_err_" + kind]:
                    m["max_rel_err_" + kind] = err
                    worst[kind] = {"node": list(key), "component": k, "J_code": J[k], "J_oracle": Jo[k]}
                if k == dom:
                    ratios[kind].append(r)
            else:
                m["max_abs_offaxis_" + kind] = max(m["max_abs_offaxis_" + kind], abs(J[k]))
        if g < 0:
            m["null_max_abs"] = max(m["null_max_abs"], max(abs(x) for x in J))

    m["net_current"] = net
    m["net_current_abs"] = max(abs(x) for x in net)
    m["J_floor"] = J_floor
    m["J_oracle_interior"] = J_interior_closed if g >= 0 else [0.0, 0.0, 0.0]
    if g >= 0:
        m["J_oracle_sheet"] = oracle_J((0, 0, 0))[0] if S2 else J_sheet_closed
        m["dominant_component"] = dom
        for kind in ("interior", "sheet"):
            if ratios[kind]:
                m["ratio_%s_min" % kind] = min(ratios[kind])
                m["ratio_%s_max" % kind] = max(ratios[kind])
        m["worst_interior"] = worst["interior"]
        m["worst_sheet"] = worst["sheet"]
    m["n_copies_total"] = nrows
    m["n_nodes_with_multiple_copies"] = sum(1 for k in nodes if len(nodes[k]) > 1)

    crit = {}
    if g >= 0:
        crit["A1"] = {"value": m["max_rel_err_interior"], "threshold": REL_TOL, "pass": m["max_rel_err_interior"] <= REL_TOL}
        crit["A3"] = {"value": m["max_rel_err_sheet"], "threshold": REL_TOL, "pass": m["max_rel_err_sheet"] <= REL_TOL}
        if s2_derivative is not None:
            composed=max(m["max_rel_err_interior"],m["max_rel_err_sheet"])
            crit["A3_composed"]={"value":composed,"threshold":REL_TOL,"pass":composed<=REL_TOL}
            if any(len(v)!=5 for v in sheet_band):
                raise EvalError("incomplete five-node sheet-band coverage")
            ref=(5-N)*J_interior_closed[dom]
            integrated=max(abs(math.fsum(v)/ref-1.0) for v in sheet_band)
            crit["A3_integral"]={"value":integrated,"threshold":REL_TOL,"pass":integrated<=REL_TOL}
    offaxis = max(m["max_abs_offaxis_interior"], m["max_abs_offaxis_sheet"])
    crit["A2"] = {"value": offaxis, "threshold": J_floor, "pass": offaxis <= J_floor}
    if g < 0:
        crit["A4"] = {"value": m["null_max_abs"], "threshold": J_floor, "pass": m["null_max_abs"] <= J_floor}
    crit["A5"] = {"value": m["copy_max_abs_diff"], "threshold": J_floor, "pass": m["copy_max_abs_diff"] <= J_floor}
    net_thr = len(nodes) * J_floor
    crit["A6"] = {"value": m["net_current_abs"], "threshold": net_thr, "pass": m["net_current_abs"] <= net_thr}

    # ---- moments (fix_v2 gyrotropic term), README section 9 ---------------------------------------
    moments = None
    if meta["moments_on_corner"] and case in ("c_null_obl", "b_obl_gx"):
        T = [[(1.0 if i == j else 0.0) - b[i] * b[j] for j in range(3)] for i in range(3)]
        P = P_unit * mu * B0
        label = "M1" if case == "c_null_obl" else "M2"
        merr = 0.0
        mcopy = 0.0
        nn = 0
        mworst = None
        rng = [float("inf"), float("-inf")]
        for key in sorted(nodes):
            copies = nodes[key]
            mom = copies[0][1]
            for cp in copies[1:]:
                for q in range(10):
                    mcopy = max(mcopy, abs(cp[1][q] - mom[q]))
            if label == "M1":
                nt = n0
            else:
                ig = key[g]
                if ig == 0:
                    continue        # M2: interior nodes only
                nt = n0 * (1.0 + a * (xmin[g] + ig * h))
            nn += 1
            for q, (i, j) in enumerate(SECOND_MOMENT_IJ):
                ref = P * T[i][j] * nt
                r = mom[4 + q] / ref
                rng[0] = min(rng[0], r)
                rng[1] = max(rng[1], r)
                e = abs(r - 1.0)
                if e > merr:
                    merr = e
                    mworst = {"node": list(key), "moment": MOMENT_NAMES[4 + q], "code": mom[4 + q], "oracle": ref}
        moments = {"label": label, "max_rel_err_M": merr, "ratio_min": rng[0], "ratio_max": rng[1],
                   "n_nodes": nn, "copy_max_abs_diff_informational": mcopy, "worst": mworst,
                   "P_scale": P}
        crit[label] = {"value": merr, "threshold": REL_TOL, "pass": merr <= REL_TOL}

    status = "PASS" if all(c["pass"] for c in crit.values()) else "FAIL"
    return {"case": case, "status": status, "criteria": crit, "metrics": m, "moments": moments,
            "units": unit_info, "unit_mode": meta["unit_mode"], "moments_on_corner": meta["moments_on_corner"],
            "n_ranks": meta["n_ranks"], "real_blocks_per_rank": meta["real_blocks_per_rank"]}


def cmd_evaluate(args):
    out = args.out or os.path.join(args.run, "result.json")
    res = {"test": TEST_ID, "run_dir": os.path.abspath(args.run), "cases": {}, "status": None}
    try:
        for case in CASES:
            res["cases"][case] = evaluate_case(args.run, case)
        st = [c["status"] for c in res["cases"].values()]
        res["status"] = "PASS" if all(s == "PASS" for s in st) else "FAIL"
    except (EvalError, OSError, ValueError, KeyError) as e:
        res["status"] = "ERROR"
        res["error"] = "%s: %s" % (type(e).__name__, e)
    with open(out, "w") as f:
        json.dump(res, f, indent=2)
    print("%s evaluate %s -> %s" % (TEST_ID, args.run, res["status"]))
    for case, c in res["cases"].items():
        m = c["metrics"]
        line = "  %-11s %-4s" % (case, c["status"])
        if "ratio_interior_min" in m:
            line += " ratio_int=[%.10g,%.10g] relerr_int=%.3e relerr_sheet=%.3e" % (
                m["ratio_interior_min"], m["ratio_interior_max"], m["max_rel_err_interior"], m["max_rel_err_sheet"])
        line += " offaxis=%.3e null=%.3e copy=%.3e net=%.3e floor=%.3e" % (
            max(m["max_abs_offaxis_interior"], m["max_abs_offaxis_sheet"]), m["null_max_abs"],
            m["copy_max_abs_diff"], m["net_current_abs"], m["J_floor"])
        if c["moments"]:
            line += " %s relerr=%.3e ratio=[%.10g,%.10g]" % (c["moments"]["label"], c["moments"]["max_rel_err_M"],
                                                             c["moments"]["ratio_min"], c["moments"]["ratio_max"])
        print(line)
    if res["status"] == "ERROR":
        print("  ERROR:", res["error"])
    return 0


def cmd_cross(args):
    res = {"test": TEST_ID, "a": os.path.abspath(args.a), "b": os.path.abspath(args.b), "cases": {}}
    try:
        for case in CASES:
            ma, na, _ = read_case(args.a, case)
            mb, nb, _ = read_case(args.b, case)
            if set(na) != set(nb):
                raise EvalError("node sets differ for %s" % case)
            F, P_unit, _ = unit_setup(ma)
            J_floor = FLOOR_FACTOR * F * ma["mu"] * ma["n0"] / ma["h"]
            dJ = 0.0
            dM = 0.0
            for key in na:
                Ja, Jb = na[key][0][0], nb[key][0][0]
                dJ = max(dJ, max(abs(Ja[k] - Jb[k]) for k in range(3)))
                if ma["moments_on_corner"]:
                    Ma, Mb = na[key][0][1], nb[key][0][1]
                    dM = max(dM, max(abs(Ma[q] - Mb[q]) for q in range(4, 10)))
            c = {"max_abs_dJ": dJ, "J_floor": J_floor, "pass_J": dJ <= J_floor,
                 "n_ranks_a": ma["n_ranks"], "n_ranks_b": mb["n_ranks"]}
            if ma["moments_on_corner"]:
                M_floor = FLOOR_FACTOR * ma["n0"] * ma["mu"] * ma["B0"] * P_unit
                c.update({"max_abs_dM": dM, "M_floor": M_floor, "pass_M": dM <= M_floor})
            c["status"] = "PASS" if (c["pass_J"] and c.get("pass_M", True)) else "FAIL"
            res["cases"][case] = c
        res["status"] = "PASS" if all(c["status"] == "PASS" for c in res["cases"].values()) else "FAIL"
    except (EvalError, OSError, ValueError, KeyError) as e:
        res["status"] = "ERROR"
        res["error"] = "%s: %s" % (type(e).__name__, e)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print("%s cross %s vs %s -> %s" % (TEST_ID, args.a, args.b, res["status"]))
    return 0


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_manifest(args):
    man = {"test": TEST_ID}
    for kv in args.kv:
        k, _, v = kv.partition("=")
        man[k] = v
    man["file_sha256"] = {}
    for p in args.hash or []:
        for q in sorted(glob.glob(p)):
            if os.path.isfile(q):
                man["file_sha256"][q] = sha256(q)
    with open(args.out, "w") as f:
        json.dump(man, f, indent=2)
    return 0


def cmd_summary(args):
    summ = {"test": TEST_ID, "root": os.path.abspath(args.root), "configurations": {}}
    for cfg in sorted(glob.glob(os.path.join(args.root, "*"))):
        if not os.path.isdir(cfg):
            continue
        name = os.path.basename(cfg)
        entry = {"runs": {}, "cross_np": None, "status": None}
        status_file = os.path.join(cfg, "config_status.json")
        if os.path.isfile(status_file):
            with open(status_file) as f:
                entry["config_status"] = json.load(f)
        for rj in sorted(glob.glob(os.path.join(cfg, "np*", "result.json"))):
            with open(rj) as f:
                r = json.load(f)
            npname = os.path.basename(os.path.dirname(rj))
            entry["runs"][npname] = {"status": r["status"], "error": r.get("error"),
                                     "cases": {c: {"status": v["status"],
                                                   "ratio_interior": [v["metrics"].get("ratio_interior_min"), v["metrics"].get("ratio_interior_max")],
                                                   "max_rel_err_interior": v["metrics"]["max_rel_err_interior"],
                                                   "max_rel_err_sheet": v["metrics"]["max_rel_err_sheet"],
                                                   "null_max_abs": v["metrics"]["null_max_abs"],
                                                   "moments": (None if not v["moments"] else
                                                               {"label": v["moments"]["label"],
                                                                "max_rel_err_M": v["moments"]["max_rel_err_M"],
                                                                "ratio": [v["moments"]["ratio_min"], v["moments"]["ratio_max"]]})}
                                               for c, v in r["cases"].items()}}
        cj = os.path.join(cfg, "cross_np.json")
        if os.path.isfile(cj):
            with open(cj) as f:
                entry["cross_np"] = json.load(f)["status"]
        sts = [v["status"] for v in entry["runs"].values()]
        if entry.get("config_status", {}).get("status") == "ERROR" or not sts:
            entry["status"] = "ERROR"
        elif "ERROR" in sts or entry["cross_np"] == "ERROR":
            entry["status"] = "ERROR"
        elif "FAIL" in sts or entry["cross_np"] == "FAIL":
            entry["status"] = "FAIL"
        elif entry["cross_np"] is None:
            entry["status"] = "ERROR"
        else:
            entry["status"] = "PASS"
        summ["configurations"][name] = entry
    counts = {}
    for e in summ["configurations"].values():
        counts[e["status"]] = counts.get(e["status"], 0) + 1
    summ["counts"] = counts
    with open(args.out, "w") as f:
        json.dump(summ, f, indent=2)
    for n, e in summ["configurations"].items():
        print("%-28s %s" % (n, e["status"]))
    print("counts:", counts)
    return 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd")
    e = sub.add_parser("evaluate")
    e.add_argument("--run", required=True)
    e.add_argument("--out")
    c = sub.add_parser("cross")
    c.add_argument("--a", required=True)
    c.add_argument("--b", required=True)
    c.add_argument("--out", required=True)
    mf = sub.add_parser("manifest")
    mf.add_argument("--out", required=True)
    mf.add_argument("--hash", action="append")
    mf.add_argument("kv", nargs="*")
    s = sub.add_parser("summary")
    s.add_argument("--root", required=True)
    s.add_argument("--out", required=True)
    args = p.parse_args()
    if args.cmd == "evaluate":
        return cmd_evaluate(args)
    if args.cmd == "cross":
        return cmd_cross(args)
    if args.cmd == "manifest":
        return cmd_manifest(args)
    if args.cmd == "summary":
        return cmd_summary(args)
    p.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
