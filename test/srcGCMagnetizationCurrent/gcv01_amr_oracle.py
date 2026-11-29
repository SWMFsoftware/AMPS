#!/usr/bin/env python3
"""GCV-01, AMR-interface case (README section 19) -- independent oracle and evaluator.

Evaluates the corner dumps written by the AMR driver (test/srcGCMagnetizationCurrent/gcv01_amr.h) against
references computed from the fixture alone: the exact affine field B(x) = B0 (b0 + G x/h) at the marker
position and the CIC (trilinear) shape functions of the marker's own cell.  It does not import or re-use
production code or production output.  Standard library only.

Physics and discretization (README section 19.6)
  GC dipole m_p = -mu w_p b(X_p),  b = B/|B| at the marker position X_p.
  Dipole current at corner c of the marker cell (Galerkin projection on the CIC basis S_c of that cell):
      J_M,c = c_light (m_p x grad S_c(X_p)) / V ,   V = cell volume.
  Every other current the production deposit adds for the marker (the implicit GC response, q w V_hat W_c/V)
  is proportional to the CIC weight W_c = S_c(X_p); sum_c grad S_c = 0 and sum_c W_c = 1.  Hence, for a cell
  whose corners receive no other contribution (one isolated marker per cell),
      R = sum_c J_c (the response current),  J_c - W_c R = J_M,c    exactly (in exact arithmetic).
  Gyrotropic moments (moments builds, V = 0):  RhoUiUj_c = mu w |B| (delta_ij - b_i b_j) W_c / V,
      Rho_c = m_e w W_c / V,  RhoU_c = 0.
  GC energy diagnostic (v_par = 0):  E = sum_p mu w_p |B(X_p)|.

Units (README section 19.7): Gaussian inside ECSIM.  NORM: everything normalized, c = 1.  SI: lengths x100
(m -> cm), B x1e4 (T -> G), mu x1e3 (J/T -> erg/G), mass x1e3 (kg -> g), charge x0.1 c (C -> statC);
CornerJ in statA/cm^2, moments in Ba and g/cm^3, energy in erg.  These factors are the oracle's own; the
production values written to meta.json are only checked against them (R0).

Acceptance (README section 19.10, frozen): TOL = 1e-10 for R1-R5; R0 integrity -> ERROR.

Subcommands
  evaluate --run DIR [--out result.json]      one run (one build, one np)
  cross    --a DIR --b DIR --out cross.json    two runs of the same build (np1 vs np4): R5
  probe    --dir DIR --out probe.json          ECSIM::BuildMatrix() probe (information only)
  bytecmp  --a DIR --b DIR --out cmp.json      byte comparison of the *.dat and *.meta.json files of two runs
  summary  --root DIR --out summary.json       collect the AMR configurations below DIR
"""

import argparse
import glob
import hashlib
import json
import math
import os
import sys

TEST_ID = "GCV-01"
PART = "AMR-interface case (README section 19)"
CASE = "amr_faces"

# ---- frozen acceptance thresholds (README section 19.10) -----------------------------------------
TOL = 1.0e-10               # R1 (dipole current), R2 (p_perp moments), R3 (Rho, RhoU), R4 (energy), R5 (cross-np)
DECIDABLE_FACTOR = 0.1      # every a-priori bound must be <= DECIDABLE_FACTOR * TOL, else ERROR (not decidable)
C_CHECK_TOL = 1.0e-15       # R0 (SI): |c_code / c_indep - 1|
POS_TOL = 1.0e-12           # R0: geometry comparisons, relative to h
PREMISE_MARGIN = 1.0e-6     # R0: measured response current <= (1 + margin) * a-priori bound

# ---- a-priori rounding model (README section 19.11) ----------------------------------------------
EPS = 2.0 ** -53            # unit roundoff of IEEE double
C_B = 60.0                  # B at the marker: <= 16 stencil terms, stored-value rounding, |B| and b = B/|B|
C_K = 10.0                  # m x grad S_c, the 1/V and c scalings, the accumulation into CornerJ
C_D = 20.0                  # the corner sum R, the subtraction W_c R, the W_c of the production vs the oracle
C_M = 30.0                  # moments: mu|B| (delta - bb) W_c / V products and sums

# ---- constants of the ECSIM source used for the independent c check (as gcv01_oracle.py) ----------
EPS0_ECSIM = 8.85418782e-12
MU0_ECSIM = 1.25663706e-6

MOMENT_NAMES = ["Rho", "RhoUx", "RhoUy", "RhoUz", "RhoUxUx", "RhoUyUy", "RhoUzUz", "RhoUxUy", "RhoUyUz", "RhoUxUz"]
SECOND_MOMENT_IJ = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)]

F23_GROUPS = ("C_ms", "F_cs", "F_bl")          # stencils that take cells of the other block (F23-sensitive)
CONTROL_GROUPS = ("C_tl", "F_tl", "C_far", "F_far")


class EvalError(Exception):
    """Integrity failure -> status ERROR."""


def cross(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def norm(u):
    return math.sqrt(sum(x * x for x in u))


def finite(x):
    return not (math.isnan(x) or math.isinf(x))


# --------------------------------------------------------------------------------------------------
# The fixture definition of README section 19.5 (independent re-statement of the marker table)
# --------------------------------------------------------------------------------------------------
def expected_markers(h):
    ct = [(2 + 19 / 64, 2 + 37 / 64), (2 + 45 / 64, 5 + 13 / 64), (5 + 29 / 64, 2 + 53 / 64), (5 + 11 / 64, 5 + 27 / 64)]
    cd = [4 / 64, 16 / 64, 28 / 64, 48 / 64]
    cg = ["C_ms", "C_ms", "C_ms", "C_tl"]
    ft = [(-4 + 0.5 * (2 + 23 / 64), -4 + 0.5 * (2 + 41 / 64)), (-4 + 0.5 * (2 + 51 / 64), -4 + 0.5 * (5 + 9 / 64)),
          (-4 + 0.5 * (5 + 33 / 64), -4 + 0.5 * (2 + 57 / 64))]
    fd = [8 / 64, 24 / 64, 48 / 64]
    fg = ["F_cs", "F_bl", "F_tl"]
    out = []
    mid = 0
    for a in range(3):
        for s in (1, -1):
            t1, t2 = (a + 1) % 3, (a + 2) % 3
            for n in range(4):
                x = [0.0, 0.0, 0.0]
                x[a] = s * (8 + cd[n]) * h
                x[t1] = ct[n][0] * h
                x[t2] = ct[n][1] * h
                out.append({"id": mid, "group": cg[n], "axis": a, "side": s, "fine": False, "x": x, "f": 1 + mid / 64})
                mid += 1
            for n in range(3):
                x = [0.0, 0.0, 0.0]
                x[a] = s * (8 - fd[n]) * h
                x[t1] = ft[n][0] * h
                x[t2] = ft[n][1] * h
                out.append({"id": mid, "group": fg[n], "axis": a, "side": s, "fine": True, "x": x, "f": 1 + mid / 64})
                mid += 1
    out.append({"id": mid, "group": "C_far", "axis": -1, "side": 0, "fine": False,
                "x": [(12 + 21 / 64) * h, (-13 - 5 / 64) * h, (10 + 43 / 64) * h], "f": 1 + mid / 64})
    mid += 1
    out.append({"id": mid, "group": "F_far", "axis": -1, "side": 0, "fine": True,
                "x": [(-1 - 19 / 64) * h, (2 + 13 / 64) * h, (45 / 64) * h], "f": 1 + mid / 64})
    return out


# --------------------------------------------------------------------------------------------------
def read_run(run_dir):
    meta_path = os.path.join(run_dir, CASE + ".meta.json")
    if not os.path.isfile(meta_path):
        raise EvalError("missing %s" % meta_path)
    with open(meta_path) as f:
        meta = json.load(f)
    if meta.get("driver_status") != "complete":
        raise EvalError("driver_status != complete")
    files = sorted(glob.glob(os.path.join(run_dir, CASE + ".rank*.dat")))
    if len(files) != meta["n_ranks"]:
        raise EvalError("%d rank files, expected %d" % (len(files), meta["n_ranks"]))
    ncol = 17 + (10 if meta["moments_on_corner"] else 0)
    rows = {}   # marker id -> {(ix,iy,iz): row}
    for fn in files:
        with open(fn) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                t = line.split()
                if len(t) != ncol:
                    raise EvalError("%s: %d columns, expected %d" % (os.path.basename(fn), len(t), ncol))
                mid = int(t[0])
                r = {"group": t[1], "rank": int(t[2]), "level": int(t[3]), "dx": float(t[4]),
                     "ijk": (int(t[5]), int(t[6]), int(t[7])), "corner": (int(t[8]), int(t[9]), int(t[10])),
                     "x": [float(t[11]), float(t[12]), float(t[13])], "J": [float(t[14]), float(t[15]), float(t[16])],
                     "mom": [float(v) for v in t[17:27]] if meta["moments_on_corner"] else None,
                     "file": os.path.basename(fn)}
                vals = [r["dx"]] + r["x"] + r["J"] + (r["mom"] or [])
                if not all(finite(v) for v in vals):
                    raise EvalError("%s: non-finite value in row %s" % (os.path.basename(fn), line.strip()))
                d = rows.setdefault(mid, {})
                if r["corner"] in d:
                    raise EvalError("marker %d corner %s dumped twice" % (mid, r["corner"]))
                d[r["corner"]] = r
    return meta, rows


def units(meta):
    """The oracle's own unit factors (README section 19.7) and the R0 checks of the production values."""
    info = {}
    if meta["unit_mode"] == "NORM":
        c = meta["light_speed_code"]
        if c != 1.0:
            raise EvalError("NORM build with ECSIM::LightSpeed != 1 (%r)" % c)
        u = {"c": 1.0, "L": 1.0, "Bc": 1.0, "mu": 1.0, "mass": None, "q": None}
        for k in ("length_conv", "B_conv"):
            if meta[k] != 1.0:
                raise EvalError("NORM build with %s = %r != 1" % (k, meta[k]))
        ns = meta["norm_scales_SI"]
        # NORM mass: m_no = m_SI / m0 with the fixture's mass scale (independent of picunits)
        u["mass"] = meta["electron_mass_SI_kg"] / ns["mass_kg"]
        u["q"] = meta["electron_charge_code"]      # only for the a-priori bound
        u["m_code"] = meta["electron_mass_code"]
        info["electron_mass_code_vs_oracle_rel"] = meta["electron_mass_code"] / u["mass"] - 1.0
    elif meta["unit_mode"] == "SI":
        c_code = meta["light_speed_code"]
        c_indep = 1.0 / math.sqrt(EPS0_ECSIM * MU0_ECSIM) * 1.0e2
        info["c_code_vs_independent_rel"] = c_code / c_indep - 1.0
        if abs(c_code / c_indep - 1.0) > C_CHECK_TOL:
            raise EvalError("SI: ECSIM::LightSpeed differs from 1/sqrt(eps0 mu0)*1e2")
        u = {"c": c_code, "L": 1.0e2, "Bc": 1.0e4, "mu": 1.0e3, "mass": 1.0e3 * meta["electron_mass_SI_kg"],
             "q": 0.1 * c_code * meta["electron_charge_SI_C"], "m_code": meta["electron_mass_SI_kg"]}
        for k, v in (("length_conv", 1.0e2), ("B_conv", 1.0e4), ("mass_conv", 1.0e3)):
            if abs(meta[k] / v - 1.0) > 1e-15:
                raise EvalError("SI build with %s = %r != %r" % (k, meta[k], v))
        if abs(meta["charge_conv"] / (0.1 * c_code) - 1.0) > 1e-15:
            raise EvalError("SI build with charge_conv != 0.1 c")
    else:
        raise EvalError("unknown unit_mode %r" % meta["unit_mode"])
    u["q_code"] = meta["electron_charge_code"]
    u["m_code_kernel"] = meta["electron_mass_code"]
    return u, info


def affine_B(meta, x):
    h, B0, b0, G = meta["h"], meta["B0"], meta["b0"], meta["G"]
    return [B0 * (b0[d] + (G[d][0] * x[0] + G[d][1] * x[1] + G[d][2] * x[2]) / h) for d in range(3)]


# --------------------------------------------------------------------------------------------------
def marker_oracle(meta, u, m):
    """Reference values and the a-priori rounding bound of one marker, from the fixture only."""
    h = meta["h"]
    X = m["x"]
    fine = max(abs(v) for v in X) < meta["cube_half_cells"] * h
    hp = 0.5 * h if fine else h
    x0 = [math.floor(X[d] / hp) * hp for d in range(3)]
    xi = [(X[d] - x0[d]) / hp for d in range(3)]
    if not all(0.0 < v < 1.0 for v in xi):
        raise EvalError("marker %d lies on a cell face (xi=%s)" % (m["id"], xi))
    w = meta["W0_global_weight"] * m["f"]
    muG = meta["mu"] * u["mu"]
    Bc = affine_B(meta, X)
    BG = [u["Bc"] * v for v in Bc]
    absBG = norm(BG)
    b = [v / absBG for v in BG]
    mom = [-muG * w * v for v in b]
    dxs = hp * u["L"]
    V = dxs ** 3
    corners = {}
    gradmax = 0.0
    for iz in (0, 1):
        for iy in (0, 1):
            for ix in (0, 1):
                ic = (ix, iy, iz)
                s = [xi[d] if ic[d] else 1.0 - xi[d] for d in range(3)]
                ds = [(1.0 if ic[d] else -1.0) / dxs for d in range(3)]
                grad = [ds[0] * s[1] * s[2], s[0] * ds[1] * s[2], s[0] * s[1] * ds[2]]
                W = s[0] * s[1] * s[2]
                JM = [u["c"] * v / V for v in cross(mom, grad)]
                P = [muG * w * absBG * ((1.0 if i == j else 0.0) - b[i] * b[j]) * W / V for (i, j) in SECOND_MOMENT_IJ]
                rho = u["mass"] * w * W / V
                corners[ic] = {"x": [x0[d] + ic[d] * hp for d in range(3)], "W": W, "JM": JM, "P": P, "Rho": rho}
                gradmax = max(gradmax, norm(grad))
    Jscale = max(abs(v) for c in corners.values() for v in c["JM"])
    Pscale = max(abs(v) for c in corners.values() for v in c["P"])
    Rhoscale = max(c["Rho"] for c in corners.values())

    # ---- a-priori bound (README section 19.11) -----------------------------------------------------
    # B_sup: max |B| over the box X +- h (contains every stencil support point and gradient probe); |affine|
    # is convex, so the maximum over the box is attained at a vertex
    Bsup = 0.0
    for sx in (-1, 1):
        for sy in (-1, 1):
            for sz in (-1, 1):
                Bsup = max(Bsup, norm(affine_B(meta, [X[0] + sx * h, X[1] + sy * h, X[2] + sz * h])))
    beta = Bsup / norm(Bc)
    A = u["c"] * muG * w * gradmax / V
    # response current bound: |V_hat| <= (dt/2)(mu/m)|grad|B|| + (mu/|q|)|grad|B||/|B|  (v_par = 0, E = 0),
    # |grad|B|| <= ||G||_F B0/h (code units); R = q_G w L V_hat / V
    Gf = math.sqrt(sum(meta["G"][i][j] ** 2 for i in range(3) for j in range(3)))
    gradB = Gf * meta["B0"] / h
    Vhat = 0.5 * meta["dt"] * meta["mu"] / u["m_code_kernel"] * gradB + meta["mu"] / abs(u["q_code"]) * gradB / norm(Bc)
    Rmax = abs(u["q"]) * w * u["L"] * Vhat / V
    sumJM = sum(max(abs(v) for v in c["JM"]) for c in corners.values())
    delta_J = EPS * (C_B * beta * A + C_K * A + C_D * (sumJM + 2.0 * Rmax)) / Jscale
    Pref = muG * w * absBG * max(c["W"] for c in corners.values()) / V
    delta_M = EPS * (2.0 * C_B * beta + C_M) * Pref / Pscale
    return {"fine": fine, "hp": hp, "x0": x0, "xi": xi, "w": w, "B_code": Bc, "absB_G": absBG, "b": b,
            "corners": corners, "J_scale": Jscale, "P_scale": Pscale, "Rho_scale": Rhoscale,
            "beta": beta, "R_max": Rmax, "rho_max": Rmax / Jscale, "delta_J": delta_J, "delta_M": delta_M,
            "energy": muG * w * absBG}


def check_fixture(meta):
    """R0: the fixture in meta.json is the one of README section 19.5 and the geometry is as declared."""
    h = meta["h"]
    problems = []
    exp = expected_markers(h)
    got = meta["markers"]
    if len(got) != len(exp) or meta["n_markers_expected"] != len(exp):
        problems.append("marker table length %d / %d, expected %d" % (len(got), meta["n_markers_expected"], len(exp)))
    else:
        for e, g in zip(exp, got):
            if (e["id"] != g["id"] or e["group"] != g["group"] or e["fine"] != g["fine"] or e["axis"] != g["axis"]
                    or e["side"] != g["side"] or e["x"] != g["x"] or e["f"] != g["f"]):
                problems.append("marker %d differs from the README table" % e["id"])
                break
    if meta["n_markers_before_exchange"] != len(exp) or meta["n_markers_after_exchange"] != len(exp):
        problems.append("marker count mismatch")
    if meta["n_real_blocks_coarse"] != 208 or meta["n_real_blocks_fine"] != 64:
        problems.append("real blocks %d coarse / %d fine, expected 208 / 64" % (meta["n_real_blocks_coarse"], meta["n_real_blocks_fine"]))
    if meta["refinement_level_fine"] != meta["refinement_level_coarse"] + 1:
        problems.append("fine level is not coarse level + 1")
    if not meta["electron_is_gc_species"]:
        problems.append("electron not flagged GC")
    if (meta["half_box_cells"], meta["cube_half_cells"], meta["fine_request_half_cells"]) != (24.0, 8.0, 6.5):
        problems.append("geometry constants differ from README section 19.4")
    if meta["macros"]["_AMR_MESH_TYPE_"] != 1:
        problems.append("_AMR_MESH_TYPE_ is not NON_UNIFORM")
    return problems


def evaluate(run_dir):
    meta, rows = read_run(run_dir)
    problems = check_fixture(meta)
    u, unit_info = units(meta)
    h = meta["h"]
    markers = {m["id"]: m for m in meta["markers"]}
    if set(rows) != set(markers):
        problems.append("dumped markers %s differ from the fixture" % sorted(set(rows) ^ set(markers)))
    if problems:
        raise EvalError("; ".join(problems))

    per_marker = {}
    all_corner_pos = set()
    worst = {"R1": None, "R2": None, "R3": None}
    max_e = {"R1": 0.0, "R2": 0.0, "R3": 0.0}
    max_delta_J = 0.0
    max_delta_M = 0.0
    E_oracle_terms = []
    premise = []
    for mid in sorted(markers):
        m = markers[mid]
        o = marker_oracle(meta, u, m)
        d = rows[mid]
        if len(d) != 8:
            raise EvalError("marker %d: %d corners dumped" % (mid, len(d)))
        # R0: block level / cell / corner positions as computed by the oracle
        for ic, r in d.items():
            if abs(r["dx"] - o["hp"]) > POS_TOL * h:
                raise EvalError("marker %d: dumped cell size %r, expected %r" % (mid, r["dx"], o["hp"]))
            if r["group"] != m["group"]:
                raise EvalError("marker %d: dumped group %s != %s" % (mid, r["group"], m["group"]))
            xe = o["corners"][ic]["x"]
            if max(abs(r["x"][k] - xe[k]) for k in range(3)) > POS_TOL * h:
                raise EvalError("marker %d corner %s at %s, expected %s" % (mid, ic, r["x"], xe))
            key = tuple(int(round(v / h * 1024)) for v in r["x"])
            if key in all_corner_pos:
                raise EvalError("two tested cells share the corner position %s (fixture not isolated)" % (r["x"],))
            all_corner_pos.add(key)
        ranks = set(r["rank"] for r in d.values())
        levels = set(r["level"] for r in d.values())
        exp_level = meta["refinement_level_fine"] if o["fine"] else meta["refinement_level_coarse"]
        if len(ranks) != 1 or levels != {exp_level}:
            raise EvalError("marker %d: ranks %s levels %s (expected level %d)" % (mid, ranks, levels, exp_level))

        # R1: dipole current after removing the W_c-proportional (response) part
        R = [sum(d[ic]["J"][k] for ic in d) for k in range(3)]
        e1 = 0.0
        eraw = 0.0
        for ic, r in d.items():
            W = o["corners"][ic]["W"]
            JM = o["corners"][ic]["JM"]
            for k in range(3):
                e1 = max(e1, abs(r["J"][k] - W * R[k] - JM[k]))
                eraw = max(eraw, abs(r["J"][k] - JM[k]))
        e1 /= o["J_scale"]
        eraw /= o["J_scale"]
        rho = norm(R) / o["J_scale"]
        if rho > o["rho_max"] * (1.0 + PREMISE_MARGIN):
            premise.append("marker %d: response current |R|/J_scale = %.3e exceeds the a-priori bound %.3e" % (mid, rho, o["rho_max"]))
        pm = {"group": m["group"], "fine": o["fine"], "rank": ranks.pop(), "x": m["x"], "xi": o["xi"],
              "J_scale": o["J_scale"], "rel_err_dipole": e1, "rel_err_raw_informational": eraw,
              "response_over_Jscale": rho, "response_bound_over_Jscale": o["rho_max"],
              "apriori_bound_dipole": o["delta_J"], "beta": o["beta"]}
        if e1 > max_e["R1"] or worst["R1"] is None:
            if e1 >= max_e["R1"]:
                max_e["R1"] = e1
                worst["R1"] = {"marker": mid, "group": m["group"], "rel_err": e1}
        max_delta_J = max(max_delta_J, o["delta_J"])

        # R2/R3: moments
        if meta["moments_on_corner"]:
            e2 = 0.0
            e3 = 0.0
            for ic, r in d.items():
                c = o["corners"][ic]
                for q in range(6):
                    e2 = max(e2, abs(r["mom"][4 + q] - c["P"][q]))
                e3 = max(e3, abs(r["mom"][0] - c["Rho"]), max(abs(r["mom"][q]) for q in (1, 2, 3)))
            e2 /= o["P_scale"]
            e3 /= o["Rho_scale"]
            pm["rel_err_p_perp_moments"] = e2
            pm["rel_err_rho_control"] = e3
            pm["apriori_bound_moments"] = o["delta_M"]
            if e2 >= max_e["R2"]:
                max_e["R2"] = e2
                worst["R2"] = {"marker": mid, "group": m["group"], "rel_err": e2}
            if e3 >= max_e["R3"]:
                max_e["R3"] = e3
                worst["R3"] = {"marker": mid, "group": m["group"], "rel_err": e3}
            max_delta_M = max(max_delta_M, o["delta_M"])
        E_oracle_terms.append(o["energy"])
        per_marker[mid] = pm

    # R4: GC energy diagnostic, E = sum_p mu w_p |B(X_p)|
    E_oracle = math.fsum(E_oracle_terms)
    E_code = meta["total_particle_energy_code"]
    e4 = abs(E_code - E_oracle) / E_oracle
    beta_max = max(pm["beta"] for pm in per_marker.values())
    delta_E = EPS * (C_B * beta_max + 2.0 * len(per_marker) + 10.0)

    # R0: decidability and premise of the a-priori bounds
    bounds = {"R1": max_delta_J, "R4": delta_E, "R5": 2.0 * max_delta_J}
    if meta["moments_on_corner"]:
        bounds["R2"] = max_delta_M
        bounds["R3"] = 20.0 * EPS
    undecidable = ["%s bound %.3e > %.1e" % (k, v, DECIDABLE_FACTOR * TOL) for k, v in bounds.items() if v > DECIDABLE_FACTOR * TOL]
    if undecidable:
        raise EvalError("not decidable: " + "; ".join(undecidable))
    if premise:
        raise EvalError("premise of the a-priori bound violated: " + "; ".join(premise[:4]))

    crit = {"R1": {"value": max_e["R1"], "threshold": TOL, "apriori_bound": max_delta_J, "pass": max_e["R1"] <= TOL,
                   "worst": worst["R1"]},
            "R4": {"value": e4, "threshold": TOL, "apriori_bound": delta_E, "pass": e4 <= TOL,
                   "E_code": E_code, "E_oracle": E_oracle, "ratio": E_code / E_oracle}}
    if meta["moments_on_corner"]:
        crit["R2"] = {"value": max_e["R2"], "threshold": TOL, "apriori_bound": max_delta_M, "pass": max_e["R2"] <= TOL,
                      "worst": worst["R2"]}
        crit["R3"] = {"value": max_e["R3"], "threshold": TOL, "apriori_bound": 20.0 * EPS, "pass": max_e["R3"] <= TOL,
                      "worst": worst["R3"]}

    groups = {}
    for pm in per_marker.values():
        g = groups.setdefault(pm["group"], {"n": 0, "max_rel_err_dipole": 0.0, "max_response_over_Jscale": 0.0})
        g["n"] += 1
        g["max_rel_err_dipole"] = max(g["max_rel_err_dipole"], pm["rel_err_dipole"])
        g["max_response_over_Jscale"] = max(g["max_response_over_Jscale"], pm["response_over_Jscale"])
        if "rel_err_p_perp_moments" in pm:
            g["max_rel_err_p_perp_moments"] = max(g.get("max_rel_err_p_perp_moments", 0.0), pm["rel_err_p_perp_moments"])
    for g in groups.values():
        g["pass_R1_informational"] = g["max_rel_err_dipole"] <= TOL

    status = "PASS" if all(c["pass"] for c in crit.values()) else "FAIL"
    info = dict(unit_info)
    info.update({"ghost_center_nodes_checked": meta["ghost_center_nodes_checked_information"],
                 "ghost_center_nodes_differing": meta["ghost_center_nodes_differing_information"],
                 "ghost_center_nodes_max_rel_diff": meta["ghost_center_nodes_max_rel_diff_information"],
                 "polarization_enabled": meta["polarization_enabled"],
                 "n_corner_rows": sum(len(d) for d in rows.values())})
    return {"test": TEST_ID, "part": PART, "case": CASE, "status": status, "criteria": crit, "groups": groups,
            "markers": per_marker, "unit_mode": meta["unit_mode"], "moments_on_corner": meta["moments_on_corner"],
            "n_ranks": meta["n_ranks"], "real_blocks_per_rank": meta["real_blocks_per_rank"],
            "geometry": {"coarse_real_blocks": meta["n_real_blocks_coarse"], "fine_real_blocks": meta["n_real_blocks_fine"],
                         "level_coarse": meta["refinement_level_coarse"], "level_fine": meta["refinement_level_fine"]},
            "information": info}


def cmd_evaluate(args):
    out = args.out or os.path.join(args.run, "result.json")
    try:
        res = evaluate(args.run)
    except (EvalError, OSError, ValueError, KeyError, ZeroDivisionError) as e:
        res = {"test": TEST_ID, "part": PART, "case": CASE, "status": "ERROR", "error": "%s: %s" % (type(e).__name__, e)}
    res["run_dir"] = os.path.abspath(args.run)
    with open(out, "w") as f:
        json.dump(res, f, indent=2)
    print("%s AMR evaluate %s -> %s" % (TEST_ID, args.run, res["status"]))
    if res["status"] == "ERROR":
        print("  ERROR:", res["error"])
    else:
        for k, c in sorted(res["criteria"].items()):
            print("  %s %-4s value=%.3e threshold=%.1e a-priori bound=%.3e" % (k, "PASS" if c["pass"] else "FAIL",
                                                                              c["value"], c["threshold"], c["apriori_bound"]))
        for g, v in sorted(res["groups"].items()):
            line = "  group %-5s n=%2d max_rel_err_dipole=%.3e max|R|/J_scale=%.3e" % (g, v["n"], v["max_rel_err_dipole"], v["max_response_over_Jscale"])
            if "max_rel_err_p_perp_moments" in v:
                line += " max_rel_err_p_perp=%.3e" % v["max_rel_err_p_perp_moments"]
            print(line)
    return 0


def cmd_cross(args):
    res = {"test": TEST_ID, "part": PART, "a": os.path.abspath(args.a), "b": os.path.abspath(args.b)}
    try:
        ma, ra = read_run(args.a)
        mb, rb = read_run(args.b)
        if set(ra) != set(rb):
            raise EvalError("marker sets differ")
        u, _ = units(ma)
        markers = {m["id"]: m for m in ma["markers"]}
        dJ = 0.0
        dM = 0.0
        bound = 0.0
        for mid in sorted(ra):
            o = marker_oracle(ma, u, markers[mid])
            bound = max(bound, 2.0 * o["delta_J"])
            for ic in ra[mid]:
                Ja, Jb = ra[mid][ic]["J"], rb[mid][ic]["J"]
                dJ = max(dJ, max(abs(Ja[k] - Jb[k]) for k in range(3)) / o["J_scale"])
                if ma["moments_on_corner"]:
                    Ma, Mb = ra[mid][ic]["mom"], rb[mid][ic]["mom"]
                    dM = max(dM, max(abs(Ma[q] - Mb[q]) for q in range(4, 10)) / o["P_scale"])
        if bound > DECIDABLE_FACTOR * TOL:
            raise EvalError("not decidable: R5 bound %.3e" % bound)
        res.update({"n_ranks_a": ma["n_ranks"], "n_ranks_b": mb["n_ranks"],
                    "R5": {"max_rel_dJ": dJ, "threshold": TOL, "apriori_bound": bound, "pass": dJ <= TOL}})
        if ma["moments_on_corner"]:
            res["R5"]["max_rel_dM"] = dM
            res["R5"]["pass"] = res["R5"]["pass"] and dM <= TOL
        res["status"] = "PASS" if res["R5"]["pass"] else "FAIL"
    except (EvalError, OSError, ValueError, KeyError, ZeroDivisionError) as e:
        res["status"] = "ERROR"
        res["error"] = "%s: %s" % (type(e).__name__, e)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print("%s AMR cross %s vs %s -> %s" % (TEST_ID, args.a, args.b, res["status"]))
    return 0


def cmd_probe(args):
    """Information only (README section 19.13): never PASS."""
    d = args.dir
    res = {"test": TEST_ID, "part": PART, "probe": "ECSIM::BuildMatrix() on the AMR mesh", "dir": os.path.abspath(d),
           "status": "SKIPPED / NOT VALIDATED",
           "meaning": "the ECSIM field operator at a refinement jump is not verified by GCV-01; a return of BuildMatrix() "
                      "is no evidence that the operator is correct"}
    try:
        with open(os.path.join(d, "run_manifest.json")) as f:
            man = json.load(f)
        out = open(os.path.join(d, "stdout.txt"), errors="replace").read()
        err = open(os.path.join(d, "stderr.txt"), errors="replace").read()
        res["exit_code"] = int(str(man.get("exit_code")).strip())
        res["wall_seconds"] = man.get("wall_seconds")
        res["build_matrix_called"] = "GCV-01-AMR probe: calling ECSIM::BuildMatrix()" in out
        res["build_matrix_returned"] = "GCV-01-AMR probe: ECSIM::BuildMatrix() returned" in out
        res["returned_line"] = [l for l in out.splitlines() if "BuildMatrix() returned" in l][:1]
        res["error_lines"] = [l.strip() for l in (out + err).splitlines() if ("rror" in l or "Signal" in l or "signal" in l)][:12]
        res["observation"] = ("BuildMatrix() returned" if res["build_matrix_returned"] else
                              "BuildMatrix() did not return (exit code %d)" % res["exit_code"])
    except (OSError, ValueError, KeyError) as e:
        res["observation"] = "probe files missing or unreadable: %s: %s" % (type(e).__name__, e)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print("%s AMR probe %s -> %s (%s)" % (TEST_ID, d, res["status"], res.get("observation")))
    return 0


def sha256(path):
    hh = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            hh.update(chunk)
    return hh.hexdigest()


def cmd_bytecmp(args):
    """Byte comparison of the science output files (*.dat, *.meta.json) of two run directories."""
    pats = ("*.dat", "*.meta.json")
    fa = sorted(os.path.basename(p) for q in pats for p in glob.glob(os.path.join(args.a, q)))
    fb = sorted(os.path.basename(p) for q in pats for p in glob.glob(os.path.join(args.b, q)))
    res = {"a": os.path.abspath(args.a), "b": os.path.abspath(args.b), "files": {}}
    if fa != fb or not fa:
        res["status"] = "ERROR"
        res["error"] = "file sets differ or are empty: only in a %s, only in b %s" % (sorted(set(fa) - set(fb)), sorted(set(fb) - set(fa)))
    else:
        same = True
        for n in fa:
            ha, hb = sha256(os.path.join(args.a, n)), sha256(os.path.join(args.b, n))
            res["files"][n] = {"sha256_a": ha, "sha256_b": hb, "identical": ha == hb}
            same = same and ha == hb
        res["n_files"] = len(fa)
        res["status"] = "IDENTICAL" if same else "DIFFERENT"
    with open(args.out, "w") as f:
        json.dump(res, f, indent=2)
    print("bytecmp %s vs %s -> %s (%d files)" % (args.a, args.b, res["status"], len(res["files"])))
    return 0


def cmd_summary(args):
    summ = {"test": TEST_ID, "part": PART, "root": os.path.abspath(args.root), "configurations": {}}
    for cfg in sorted(glob.glob(os.path.join(args.root, "*"))):
        if not os.path.isdir(cfg):
            continue
        entry = {"runs": {}, "cross_np": None, "status": None}
        sf = os.path.join(cfg, "config_status.json")
        if os.path.isfile(sf):
            with open(sf) as f:
                entry["config_status"] = json.load(f)
        for rj in sorted(glob.glob(os.path.join(cfg, "np*", "result.json"))):
            with open(rj) as f:
                r = json.load(f)
            e = {"status": r["status"], "error": r.get("error")}
            if r["status"] != "ERROR":
                e["criteria"] = {k: {"value": v["value"], "pass": v["pass"]} for k, v in r["criteria"].items()}
                e["groups"] = {g: v["max_rel_err_dipole"] for g, v in r["groups"].items()}
            entry["runs"][os.path.basename(os.path.dirname(rj))] = e
        cj = os.path.join(cfg, "cross_np.json")
        if os.path.isfile(cj):
            with open(cj) as f:
                entry["cross_np"] = json.load(f)["status"]
        for pj in sorted(glob.glob(os.path.join(cfg, "probe_np*", "probe.json"))):
            with open(pj) as f:
                p = json.load(f)
            entry.setdefault("probe_information", {})[os.path.basename(os.path.dirname(pj))] = {
                "status": p["status"], "observation": p.get("observation"), "exit_code": p.get("exit_code")}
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
        summ["configurations"][os.path.basename(cfg)] = entry
    counts = {}
    for e in summ["configurations"].values():
        counts[e["status"]] = counts.get(e["status"], 0) + 1
    summ["counts"] = counts
    with open(args.out, "w") as f:
        json.dump(summ, f, indent=2)
    for n, e in summ["configurations"].items():
        print("%-32s %s" % (n, e["status"]))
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
    pr = sub.add_parser("probe")
    pr.add_argument("--dir", required=True)
    pr.add_argument("--out", required=True)
    bc = sub.add_parser("bytecmp")
    bc.add_argument("--a", required=True)
    bc.add_argument("--b", required=True)
    bc.add_argument("--out", required=True)
    s = sub.add_parser("summary")
    s.add_argument("--root", required=True)
    s.add_argument("--out", required=True)
    args = p.parse_args()
    if args.cmd == "evaluate":
        return cmd_evaluate(args)
    if args.cmd == "cross":
        return cmd_cross(args)
    if args.cmd == "probe":
        return cmd_probe(args)
    if args.cmd == "bytecmp":
        return cmd_bytecmp(args)
    if args.cmd == "summary":
        return cmd_summary(args)
    p.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
