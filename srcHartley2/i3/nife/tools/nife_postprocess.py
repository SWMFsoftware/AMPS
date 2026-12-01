#!/usr/bin/env python3
"""Post-processing of i3_nife runs: outflow speed for the source-rate rescaling (proposal eq. 4) and the
comparison of the modelled Ni and Fe window brightness with the MAVEN/IUVS case-2 profiles.

  speed    RUN [--out K]                    mean radial speed of the Fe and Ni atoms at 1e3-1e4 km and the
                                            rescaled carbonyl source rates Q_AMPS = Q_pub v_AMPS / v_pub
  budget   RUN --out K                      steady-state source/loss balance of Fe, Ni and their parents
  compare  RUN --out K [--eq4-scale] [--plot PNG] [--csv CSV] [--json JSON]
                                            --plot P writes P (linear axes) and P_loglog (log-log axes), and the
                                            normalized residuals P_residuals (linear distance) and
                                            P_residuals_logx (log distance)
  overlay  --table LABEL=CSV ... --reference LABEL=CSV --plot PNG
                                            model pixel radiance of up to three comparison tables (e.g. runs with
                                            other collision diameters) against the IUVS profiles, with their
                                            relative difference from the reference table; P and P_loglog

Model brightness of an IUVS window (user decision 2026-11-30: the IUVS radiance is all emission in the window):
  Ni window 227.0-237.0 nm  =  NI_227 (Ni I photons, pic.NI.brightness) + FE_227 (Fe I photons, pic.FE.brightness)
  Fe window 245.0-255.5 nm  =  FE_245 (Fe I) + NI_245 (Ni I)
Outer coma (user decision): AMPS integrates the line of sight inside the 3e5-km domain only.  Beyond it the atoms
move collisionlessly, so each atom species is continued analytically as
  n(r) = A exp(-r/L) / r^2,   L = u tau,   r > R
u: density-weighted mean radial bulk speed of the species at 0.5-0.95 R; tau = 1/k_ion(r_h) (the deck's rate);
A: least-squares match of n r^2 exp(r/L) over 0.5-0.95 R.  The added column is 2 int_{z0}^{inf} n dz with
z0 = sqrt(R^2 - rho^2) (0 for rho > R); its photons use the effective g-factor that AMPS applied at 0.5-0.9 R
(column-weighted, Swings effect included), as the I3 edge correction does.  Radiation pressure is not included
(1-D model; see the proposal, section 4.5).
Pixel average (user decision): each IUVS spatial element is a square of side DELTA = 27,842 km (measured from the
figure's tick marks) centred at the element's distance d from the comet along the slit:
  B_pix(d) = DELTA^-2 int int B(sqrt(x^2 + y^2)) dx dy = DELTA^-2 int_0^inf B(rho) l(rho) d rho,
where l(rho) is the length of the circle of radius rho inside the square (handles the 1/rho centre exactly).
Observations: reference/iuvs_case2_ni_fe_profiles_digitized.csv; negative distances are folded onto positive
ones (spherical symmetry, user specification).
Source-rate scaling (--eq4-scale; user decision 2026-11-30): Fe(CO)5, Ni(CO)4 and their products are trace species
(source rates < 1e-4 of Q(H2O), product CO < 1e-3; metal-metal collisions ~1e-4 as frequent as metal-H2O), so the
H2O flow does not depend on them and every metal density, column and brightness is proportional to its parent's
source rate.  A run made with the published carbonyl rates is brought to the eq. 4 rates of
reference/nife_case2_sources.csv (column amps_rate_s-1, written by `speed --update-sources`) by the factor
  f_FE = Q_AMPS(FECO5) / Q_run(FECO5),   f_NI = Q_AMPS(NICO4) / Q_run(NICO4)
applied to the Fe and Ni photons of both windows (inside the domain and the continuation) and to the optical depth.
Q_run is read from the run's own deck.
Optical depth (diagnostic, never applied; the model is optically thin): per window, the largest impact parameter
where the line-centre tau of the named atom's strongest line (Ni I 232.07 nm, Fe I 248.40 nm; Doppler b = 1 km/s;
from AMPS) exceeds TAU_LIMIT = 0.1, and the share of the centre pixel's model radiance that comes from lines of sight
inside it.  The radiance from there is an upper limit (self-absorption is not modelled).
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NIFE = HERE.parent
OBS_CSV = NIFE / "reference" / "iuvs_case2_ni_fe_profiles_digitized.csv"
SOURCES_CSV = NIFE / "reference" / "nife_case2_sources.csv"
PIXEL_KM = 27842.0
SPEED_RANGE_M = (1.0e6, 1.0e7)          # proposal eq. 4: 1e3-1e4 km
FIT_RANGE = (0.5, 0.95)                 # continuation: fit range in units of R
G_RANGE = (0.5, 0.9)                    # continuation: effective g range in units of R
TAU_LIMIT = 0.1                         # optical-depth diagnostic: line-centre tau above which thin is doubtful
AMPS_ROOT = NIFE.parents[2]
WINDOWS = {
    "Ni window 227.0-237.0 nm": (("NI", "NI_I_227.0-237.0NM_IUVS"), ("FE", "FE_I_227.0-237.0NM_IUVS")),
    "Fe window 245.0-255.5 nm": (("FE", "FE_I_245.0-255.5NM_IUVS"), ("NI", "NI_I_245.0-255.5NM_IUVS")),
}
OBS_ATOM = {"Ni window 227.0-237.0 nm": "Ni", "Fe window 245.0-255.5 nm": "Fe"}


# ---------------------------------------------------------------- reading AMPS output
def read_tecplot(path: Path) -> tuple[list[str], np.ndarray, dict[str, str]]:
    names, rows, aux = [], [], {}
    with path.open() as f:
        for line in f:
            s = line.strip()
            if s.startswith("VARIABLES"):
                names = re.findall(r'"([^"]*)"', s)
            elif s.startswith("DATASETAUXDATA"):
                m = re.match(r'DATASETAUXDATA\s+(\S+)="(.*)"', s)
                if m:
                    aux[m.group(1)] = m.group(2)
            elif s.startswith(("TITLE", "ZONE")) or not s:
                continue
            else:
                rows.append([float(x) for x in s.split()])
    return names, np.array(rows), aux


def find_file(run: Path, species: str, kind: str, out: int) -> Path:
    pattern = f"pic.{species}.brightness.s=*.out={out}.dat" if kind == "brightness" else f"pic.{species}.s=*.out={out}.dat"
    hits = sorted(glob.glob(str(run / "PT" / "plots" / pattern)))
    if len(hits) != 1:
        raise SystemExit(f"expected one {pattern} in {run}/PT/plots, found {len(hits)}")
    return Path(hits[0])


def radial_profile(run: Path, species: str, out: int):
    names, data, _ = read_tecplot(find_file(run, species, "profile", out))
    col = {n: i for i, n in enumerate(names)}
    return data[:, col["X"]], data[:, col["Number Density[1/m^3]"]], data[:, col["Vx [m/s]"]]


def brightness_line(run: Path, species: str, transition: str, out: int):
    names, data, aux = read_tecplot(find_file(run, species, "brightness", out))
    col = {n: i for i, n in enumerate(names)}
    rho = data[:, col["Impact Parameter [m]"]]
    n = data[:, col[f"Column Density {transition} [m^-2]"]]
    g = data[:, col[f"Effective Photon g Factor {transition} [s^-1]"]]
    b = data[:, col[f"Brightness {transition} [R]"]]
    tau_name = f"Line Center Tau {transition}"
    flag_name = f"Tau Threshold Exceeded {transition}"
    excluded = data[:, col[f"Excluded Column Fraction {transition}"]]
    tau = data[:, col[tau_name]]
    return dict(rho=rho, column=n, g=g, B=b, tau=tau, flag=data[:, col[flag_name]], excluded=excluded, aux=aux)


def deck_value(run: Path, key: str) -> float:
    for deck in sorted(run.glob("*.in")):
        for line in deck.read_text().splitlines():
            m = re.match(rf"\s*{re.escape(key)}\s*=\s*(\S+)", line)
            if m:
                return float(m.group(1))
    raise SystemExit(f"{key} not found in the deck of {run}")


# ---------------------------------------------------------------- physics helpers
def mean_radial_speed(r, n, v, lo, hi):
    """Density-weighted mean radial bulk speed over lo <= r <= hi: int n v r^2 dr / int n r^2 dr."""
    m = (r >= lo) & (r <= hi) & np.isfinite(n) & (n > 0)
    if m.sum() < 5:
        raise SystemExit(f"fewer than 5 populated grid points in {lo:.3g}-{hi:.3g} m: the run has not developed there")
    w = n[m] * r[m] ** 2
    return float(np.trapezoid(w * v[m], r[m]) / np.trapezoid(w, r[m]))


def continuation(r, n, v, R, tau):
    """Collisionless continuation n(r) = A exp(-r/L)/r^2 beyond R; returns (A, L, u, fit diagnostics)."""
    u = mean_radial_speed(r, n, v, FIT_RANGE[0] * R, FIT_RANGE[1] * R)
    L = u * tau
    m = (r >= FIT_RANGE[0] * R) & (r <= FIT_RANGE[1] * R) & (n > 0)
    y = n[m] * r[m] ** 2 * np.exp(r[m] / L)
    A = float(np.mean(y))
    # diagnostic: free slope of ln(n r^2) against the collisionless value -1/L
    slope = float(np.polyfit(r[m], np.log(n[m] * r[m] ** 2), 1)[0])
    return A, L, u, dict(fit_scatter=float(np.std(y) / A), slope_ratio=slope * L * -1.0 if slope != 0 else float("nan"))


def outer_column(rho, R, A, L):
    """2 int_{z0}^{inf} A exp(-r/L)/r^2 dz, r = sqrt(rho^2 + z^2), z0 = sqrt(R^2 - rho^2) or 0 (rho >= R)."""
    out = np.zeros_like(rho, dtype=float)
    zmax_extra = 40.0 * L
    for i, p in enumerate(rho):
        z0 = math.sqrt(R * R - p * p) if p < R else 0.0
        # integrate in s = ln(z + c) to resolve the steep start; dense grid is enough (smooth integrand)
        z = z0 + np.concatenate(([0.0], np.logspace(math.log10(max(1.0, 1e-6 * R)), math.log10(zmax_extra + R), 4000)))
        rr = np.sqrt(p * p + z * z)
        f = A * np.exp(-rr / L) / rr ** 2
        out[i] = 2.0 * float(np.trapezoid(f, z))
    return out


def circle_length_in_square(rho_m, d_m, half_m, nang=7200):
    """Length of the circle of radius rho (centred at the comet) inside [d-h, d+h] x [-h, h]."""
    th = (np.arange(nang) + 0.5) * (2 * math.pi / nang)
    c, s = np.cos(th), np.sin(th)
    out = np.empty_like(rho_m)
    for i, p in enumerate(rho_m):
        x, y = p * c, p * s
        inside = (np.abs(x - d_m) <= half_m) & (np.abs(y) <= half_m)
        out[i] = p * inside.mean() * 2 * math.pi
    return out


def pixel_average(Bfun, d_m, side_m, nrho=3000):
    """Mean of B(rho) over the square of side `side` centred at (d, 0)."""
    h = 0.5 * side_m
    lo = max(abs(d_m) - h, 0.0)
    hi = math.hypot(abs(d_m) + h, h)
    rmin = max(lo, 1.0)
    rho = np.unique(np.concatenate(([lo] if lo > 0 else [0.0], np.logspace(math.log10(rmin), math.log10(hi), nrho))))
    l = circle_length_in_square(rho, abs(d_m), h)
    return float(np.trapezoid(Bfun(rho) * l, rho) / side_m ** 2)


def inside_brightness(rho_q, rho, B, R):
    """Brightness of the inside-domain line of sight at rho_q from the AMPS impact-parameter table (rho, B).

    Near the domain edge the inside chord is 2 sqrt(R^2 - rho^2), so B -> 0 at rho = R with an infinite slope that
    a log-log interpolation between the last table points (0.943 R and R for the 200-point AMPS grid) does not
    follow.  The smooth quantity B / sqrt(1 - (rho/R)^2) is interpolated in log-log instead (linear extrapolation
    from the last two points between the last tabulated rho < R and R), and the chord factor is restored.
    Table points at rho >= R are not used; for rho_q below the first table point the first value is held."""
    m = (rho < R * (1.0 - 1e-9)) & (B > 0)
    x = rho[m]
    lx = np.log(x)
    ly = np.log(B[m] / np.sqrt(1.0 - (x / R) ** 2))
    q = np.log(np.clip(rho_q, x[0], None))
    val = np.interp(q, lx, ly)
    beyond = q > lx[-1]
    val[beyond] = ly[-1] + (ly[-1] - ly[-2]) / (lx[-1] - lx[-2]) * (q[beyond] - lx[-1])
    chord = np.sqrt(np.clip(1.0 - (rho_q / R) ** 2, 0.0, None))
    return np.where(rho_q < R, np.exp(val) * chord, 0.0)


def loglog_interp(xq, x, y):
    """Interpolate y(x) in log-log where y > 0; outside [x0, x1] hold the end values (rho < x0: nucleus)."""
    m = y > 0
    xs, ys = np.log(x[m]), np.log(y[m])
    q = np.log(np.clip(xq, x[m][0], x[m][-1]))
    return np.exp(np.interp(q, xs, ys))


def thick_radius(rho, tau, limit=TAU_LIMIT):
    """Largest impact parameter (m) with line-centre tau > limit (0 if nowhere)."""
    above = rho[tau > limit]
    return float(above.max()) if above.size else 0.0


def centre_share_inside(Bfun, r_m, side_m):
    """Share of the centre pixel's mean radiance that comes from lines of sight with rho <= r."""
    total = pixel_average(Bfun, 0.0, side_m)
    inner = pixel_average(lambda x: np.where(x <= r_m, Bfun(x), 0.0), 0.0, side_m)
    return inner / total if total > 0 else float("nan")


def display_path(path: Path) -> str:
    """Path relative to the AMPS root when inside it (reference tables are kept in git), else absolute."""
    p = path.resolve()
    try:
        return str(p.relative_to(AMPS_ROOT))
    except ValueError:
        return str(p)


# ---------------------------------------------------------------- commands
def cmd_speed(args):
    run, out = Path(args.run), args.out
    v_pub = 0.85 / math.sqrt(deck_value(run, "heliocentric_distance_au")) * 1e3
    sources = Path(args.sources) if args.sources else SOURCES_CSV
    rows = {r["species"]: r for r in csv.DictReader(sources.open())}
    res = {}
    for atom, parent in (("FE", "FECO5"), ("NI", "NICO4")):
        r, n, v = radial_profile(run, atom, out)
        u = mean_radial_speed(r, n, v, *SPEED_RANGE_M)
        q_pub = float(rows[parent]["published_rate_s-1"])
        res[atom] = dict(v_amps_m_s=u, v_pub_m_s=v_pub, factor=u / v_pub, parent=parent, q_pub=q_pub,
                         q_amps=q_pub * u / v_pub)
    r, n, v = radial_profile(run, "H2O", out)
    res["H2O_reference_speed_m_s"] = mean_radial_speed(r, n, v, *SPEED_RANGE_M)
    print(json.dumps(res, indent=1))
    if args.json:
        Path(args.json).write_text(json.dumps(res, indent=1) + "\n")
    if args.update_sources:
        # Write Q_AMPS (4 significant digits) and the measurement into the source table (default
        # reference/nife_case2_sources.csv; --sources names another copy, e.g. for an interim output).
        table = list(csv.DictReader(sources.open()))
        fields = list(table[0])
        if "eq4_measurement" not in fields:
            fields.append("eq4_measurement")
        for row in table:
            row.setdefault("eq4_measurement", "")
            for atom in ("FE", "NI"):
                if row["species"].upper() == res[atom]["parent"]:
                    row["amps_rate_s-1"] = f"{res[atom]['q_amps']:.4g}"
                    row["eq4_measurement"] = (f"v_AMPS({atom}) = {res[atom]['v_amps_m_s']:.1f} m/s, density-weighted mean "
                                              f"radial bulk speed at 1e3-1e4 km; run {display_path(Path(args.run))}, output {out}")
        with sources.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(table)
        print("updated", sources)


def cmd_budget(args):
    """Steady-state particle budget of each atom species (and its parent).

    Parent P (direct source, rate Q_P): Q_P = 4 pi R^2 n_P u_P (R) + int k_P n_P dV   (photolysis inside)
    Atom A (product only):  int k_P n_P dV = 4 pi R^2 n_A u_A (R) + int k_A n_A dV
    k = k(1 AU) (1 AU/r_h)^2 from the deck; dV = 4 pi r^2 dr over the radial profile (trapezoid on the output
    grid).  The outflow uses the mean of the outermost 3% of the grid, below R (the last cell is a boundary)."""
    run, out = Path(args.run), args.out
    r_h = deck_value(run, "heliocentric_distance_au")
    R = deck_value(run, "mesh.outer_radius_m")
    res = {}
    for atom, parent, kp_key, ka_key in (("FE", "FECO5", "FECO5_FE_5CO", "FE_ION"), ("NI", "NICO4", "NICO4_NI_4CO", "NI_ION")):
        kp = deck_value(run, f"chemistry.rate.{kp_key}_1au_s-1") / r_h ** 2
        ka = deck_value(run, f"chemistry.rate.{ka_key}_1au_s-1") / r_h ** 2
        q = deck_value(run, f"source.{parent}.rate_s-1")
        rp, npar, vp = radial_profile(run, parent, out)
        ra, na, va = radial_profile(run, atom, out)
        photolysis = float(np.trapezoid(kp * npar * 4 * np.pi * rp ** 2, rp))
        ionization = float(np.trapezoid(ka * na * 4 * np.pi * ra ** 2, ra))
        def outflow(r, n, v):
            m = (r > 0.97 * R) & (r < R)
            return float(np.mean(4 * np.pi * r[m] ** 2 * n[m] * v[m]))
        res[atom] = dict(Q_parent=q, parent_photolysis=photolysis, parent_outflow=outflow(rp, npar, vp),
                         parent_balance=(photolysis + outflow(rp, npar, vp)) / q,
                         atom_outflow=outflow(ra, na, va), atom_ionization=ionization,
                         atom_balance=(outflow(ra, na, va) + ionization) / photolysis,
                         fraction_ionized_inside=ionization / photolysis)
    print(json.dumps(res, indent=1))
    if args.json:
        Path(args.json).write_text(json.dumps(res, indent=1) + "\n")


def model_window(run: Path, out: int, rho_eval: np.ndarray):
    R = deck_value(run, "mesh.outer_radius_m")
    r_h = deck_value(run, "heliocentric_distance_au")
    k = {"FE": deck_value(run, "chemistry.rate.FE_ION_1au_s-1"), "NI": deck_value(run, "chemistry.rate.NI_ION_1au_s-1")}
    cont = {}
    for atom in ("FE", "NI"):
        r, n, v = radial_profile(run, atom, out)
        tau = r_h ** 2 / k[atom]
        A, L, u, diag = continuation(r, n, v, R, tau)
        cont[atom] = dict(A=A, L_m=L, u_m_s=u, tau_s=tau, **diag)
    result = {}
    for wname, comps in WINDOWS.items():
        parts = []
        for atom, transition in comps:
            line = brightness_line(run, atom, transition, out)
            m = (line["rho"] >= G_RANGE[0] * R) & (line["rho"] <= G_RANGE[1] * R) & (line["column"] > 0)
            g_edge = float(np.sum(line["g"][m] * line["column"][m]) / np.sum(line["column"][m]))
            c = cont[atom]
            add = outer_column(rho_eval, R, c["A"], c["L_m"]) * g_edge / 1e10
            inside = inside_brightness(rho_eval, line["rho"], line["B"], R)
            parts.append(dict(atom=atom, transition=transition, line=line, g_edge=g_edge, inside_R=inside, outer_R=add))
        result[wname] = parts
    return result, cont, R


def eq4_factors(run: Path, sources_csv: Path | None = None) -> dict:
    """Trace-species scaling to the eq. 4 source rates: {atom: {factor, q_run, q_eq4, measurement}}.

    factor = Q_AMPS(parent) / Q_run(parent), Q_AMPS from the amps_rate_s-1 column of the source table, Q_run from
    the run's deck.  Refuses while the table still says PENDING_EQ4."""
    table = {r["species"].upper(): r for r in csv.DictReader((sources_csv or SOURCES_CSV).open())}
    res = {}
    for atom, parent in (("FE", "FECO5"), ("NI", "NICO4")):
        target = table[parent]["amps_rate_s-1"]
        if target == "PENDING_EQ4":
            raise SystemExit(f"{parent}: the eq. 4 rate is pending; run `speed RUN --out K --update-sources` first")
        q_run = deck_value(run, f"source.{parent}.rate_s-1")
        res[atom] = dict(parent=parent, q_run=q_run, q_eq4=float(target), factor=float(target) / q_run,
                         measurement=table[parent].get("eq4_measurement", ""))
    return res


def optical_depth_diagnostic(named, f_window, side_m):
    """tau of the window's named atom (its strongest line), r(tau > TAU_LIMIT), and the share of the centre-pixel
    window radiance from lines of sight inside that radius (an upper-limit part of the optically thin model)."""
    line = named["line"]
    r_thick = thick_radius(line["rho"], line["tau"])
    i = int(np.argmax(line["tau"]))
    return dict(transition=named["transition"], tau_limit=TAU_LIMIT, max_tau=float(line["tau"][i]),
                rho_of_max_tau_m=float(line["rho"][i]), r_tau_above_limit_m=r_thick,
                centre_pixel_share_inside=centre_share_inside(f_window, r_thick, side_m) if r_thick > 0 else 0.0)


def cmd_compare(args):
    run, out = Path(args.run), args.out
    obs = list(csv.DictReader(OBS_CSV.open()))
    # fine rho grid for the pixel integrals (m)
    rho_grid = np.unique(np.concatenate(([0.0], np.logspace(3.0, math.log10(1.2e9), 1500))))
    model, cont, R = model_window(run, out, rho_grid)
    scale = eq4_factors(run, Path(args.sources) if args.sources else None) if args.eq4_scale else None
    if scale:
        # linear in the parent source rate (trace species): photons inside the domain, continuation, optical depth
        for parts in model.values():
            for p in parts:
                f = scale[p["atom"]]["factor"]
                p["inside_R"] = p["inside_R"] * f
                p["outer_R"] = p["outer_R"] * f
                p["line"] = dict(p["line"], tau=p["line"]["tau"] * f)
        print("eq. 4 scaling:", json.dumps({a: round(v["factor"], 6) for a, v in scale.items()}))
    side = PIXEL_KM * 1e3
    rows, summary = [], {"run": str(run), "output": out, "R_m": R, "pixel_km": PIXEL_KM, "continuation": cont,
                         "eq4_scaling": scale, "windows": {}}
    curves = {}
    for wname, parts in model.items():
        tot_trunc = sum(p["inside_R"] for p in parts)
        tot_full = tot_trunc + sum(p["outer_R"] for p in parts)
        named = parts[0]["inside_R"] + parts[0]["outer_R"]
        f_trunc = lambda x, y=tot_trunc: np.interp(x, rho_grid, y)
        f_full = lambda x, y=tot_full: np.interp(x, rho_grid, y)
        f_named = lambda x, y=named: np.interp(x, rho_grid, y)
        curves[wname] = dict(rho=rho_grid, full=tot_full, trunc=tot_trunc, named=named)
        atom = OBS_ATOM[wname]
        sel = [o for o in obs if o["atom"] == atom]
        chi, used = [], 0
        for o in sel:
            d = float(o["distance_km"]) * 1e3
            bp_full = pixel_average(f_full, d, side) / 1e3   # kR
            bp_trunc = pixel_average(f_trunc, d, side) / 1e3
            bp_named = pixel_average(f_named, d, side) / 1e3
            sig = float(o["sigma_kR"]) if o["sigma_kR"] else float("nan")
            val = float(o["radiance_kR"])
            rows.append(dict(window=wname, spatial_element=o["spatial_element"], distance_km=o["distance_km"],
                             folded_distance_km=f"{abs(d) / 1e3:.0f}",
                             pixel_mean_rho_km=f"{pixel_average(lambda x: x, d, side) / 1e3:.0f}",
                             obs_kR=val, obs_sigma_kR=sig,
                             circled=o["circled"], model_pixel_kR=f"{bp_full:.5g}",
                             model_pixel_truncated_kR=f"{bp_trunc:.5g}", model_pixel_named_atom_kR=f"{bp_named:.5g}",
                             model_over_obs=f"{bp_full / val:.4g}" if val > 0 else ""))
            if math.isfinite(sig) and sig > 0:
                chi.append(((val - bp_full) / sig) ** 2)
                used += 1
        peak = [r for r in rows if r["window"] == wname and r["spatial_element"] == "13"][0]
        summary["windows"][wname] = dict(
            chi2_per_point=float(np.mean(chi)) if chi else None, points=used,
            centre_model_kR=float(peak["model_pixel_kR"]), centre_obs_kR=float(peak["obs_kR"]),
            named_atom_share_at_centre=float(peak["model_pixel_named_atom_kR"]) / float(peak["model_pixel_kR"]),
            continuation_share_at_centre=1.0 - float(peak["model_pixel_truncated_kR"]) / float(peak["model_pixel_kR"]),
            max_tau=float(max(np.max(p["line"]["tau"]) for p in parts)),
            optical_depth=optical_depth_diagnostic(parts[0], f_full, side),
            g_edge={p["transition"]: p["g_edge"] for p in parts})
    if args.csv:
        with open(args.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    if args.json:
        Path(args.json).write_text(json.dumps(summary, indent=1, default=float) + "\n")
    print(json.dumps(summary["windows"], indent=1))
    if args.plot:
        # Two versions of every comparison figure: linear axes (P) and log-log axes (P with "_loglog").
        plot(rows, curves, args.plot, run, out, R, scale, args.note, loglog=False)
        stem = Path(args.plot)
        plot(rows, curves, str(stem.with_name(stem.stem + "_loglog" + stem.suffix)), run, out, R, scale, args.note,
             loglog=True)
        for suffix, logx in (("_residuals", False), ("_residuals_logx", True)):
            plot_residuals(rows, str(stem.with_name(stem.stem + suffix + stem.suffix)), run, out, R, scale,
                           args.note, logx=logx)


INK, MUTED, GRID = "#1f2328", "#6e7781", "#d0d7de"
# overlay series: the first three slots of the dataviz reference categorical palette (validated for all pairs,
# both colour modes), each with its own line style as a second encoding
OVERLAY_STYLES = (("#2a78d6", "-"), ("#eb6834", "--"), ("#1baf7a", ":"))


def x_of(r, loglog):
    """Plotted abscissa of a table row: |d| in 1e5 km (linear figures) or <rho> in km (log figures)."""
    return float(r["pixel_mean_rho_km"]) if loglog else abs(float(r["distance_km"])) / 1e5


def draw_observations(ax, sel, loglog, ylo):
    """IUVS points of one window (filled: distance > 0; open: distance < 0, folded), 1-sigma bars.  On log axes
    values below ylo cannot be drawn: they are left out and their number is returned."""
    hidden = 0
    for side, mk, lab in ((1, "o", "IUVS, distance > 0"), (-1, "s", "IUVS, distance < 0 (folded)")):
        pts = [r for r in sel if (float(r["distance_km"]) >= 0) == (side > 0)]
        if loglog:
            hidden += sum(1 for r in pts if float(r["obs_kR"]) < ylo)
            pts = [r for r in pts if float(r["obs_kR"]) >= ylo]
        x = np.array([x_of(r, loglog) for r in pts])
        y = np.array([float(r["obs_kR"]) for r in pts])
        e = np.array([r["obs_sigma_kR"] if r["obs_sigma_kR"] != "" else "nan" for r in pts], dtype=float)
        elo = np.clip(np.minimum(e, y - 0.5 * ylo), 0.0, None) if loglog else e
        ax.errorbar(x, y, yerr=[elo, e], fmt=mk, ms=5, mfc=INK if side > 0 else "white", mec=INK, ecolor=MUTED,
                    elinewidth=1, capsize=2, lw=0, label=lab + " (1$\\sigma$)", zorder=3)
    return hidden


def model_points(sel, key, loglog):
    """One model value per distinct plotted abscissa (both sides of the comet are symmetric in the model)."""
    pairs = sorted({(x_of(r, loglog), i) for i, r in enumerate(sel)})
    xs = []
    for x, i in pairs:
        if not xs or abs(x - xs[-1][0]) > 1e-9:
            xs.append((x, i))
    return np.array([x for x, _ in xs]), np.array([float(sel[i][key]) for _, i in xs])


def style_axes(ax, wname, R, loglog, ylo, yhi, ylabel=None):
    if loglog:
        ax.axvline(R / 1e3, color=GRID, lw=1.0, zorder=0)
        ax.set_xscale("log")
        ax.set_xlim(3e3, 7e5)
    else:
        ax.axvline(R / 1e8, color=GRID, lw=1.0, zorder=0)
        ax.set_xlim(0, 5.2)
    if ylo is not None:
        ax.set_ylim(ylo, yhi)
    ax.set_ylabel(ylabel or (("Ni" if wname.startswith("Ni") else "Fe") + " radiance (kR)"))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(color=GRID, lw=0.5, alpha=0.6, which="major")


def xlabel(loglog):
    return ("distance from the comet, folded (km)\neach pixel at its mean distance from the comet (area average)"
            if loglog else "distance from the comet along the slit, folded (10$^5$ km)")


def plot_residuals(rows, path, run, out, R, scale=None, note=None, logx=False):
    """(IUVS - model)/sigma of every pixel against the folded distance (linear |d|, or log <rho>), with the
    +-1 and +-2 sigma bands.  Unlike the log-log comparison it shows the pixels with IUVS values <= 0.
    Pixels without a sigma are counted in the panel."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 3.8), constrained_layout=True)
    for ax, wname in zip(axes, WINDOWS):
        sel = [r for r in rows if r["window"] == wname]
        sig = lambda r: float(r["obs_sigma_kR"]) if r["obs_sigma_kR"] not in ("", None) else float("nan")
        good = [r for r in sel if math.isfinite(sig(r)) and sig(r) > 0]
        z_all = [(float(r["obs_kR"]) - float(r["model_pixel_kR"])) / sig(r) for r in good]
        ax.axhspan(-2, 2, color=GRID, alpha=0.25, lw=0, zorder=0)
        ax.axhspan(-1, 1, color=GRID, alpha=0.45, lw=0, zorder=0)
        ax.axhline(0, color=MUTED, lw=0.8, zorder=1)
        for side, mk, lab in ((1, "o", "IUVS, distance > 0"), (-1, "s", "IUVS, distance < 0 (folded)")):
            pts = [r for r in good if (float(r["distance_km"]) >= 0) == (side > 0)]
            ax.plot([x_of(r, logx) for r in pts],
                    [(float(r["obs_kR"]) - float(r["model_pixel_kR"])) / sig(r) for r in pts], mk, ms=5,
                    mfc=INK if side > 0 else "white", mec=INK, lw=0, label=lab, zorder=3)
        lim = max(3.0, math.ceil(max(abs(z) for z in z_all)) + 2.0)     # free band at the bottom for the note
        style_axes(ax, wname, R, logx, -lim, lim, ylabel="(IUVS $-$ model) / $\\sigma$")
        if not logx:
            ax.set_xlim(-0.12, 5.2)                                    # the centre pixel off the axis line
        ax.set_xlabel(xlabel(logx))
        ax.set_title(f"{wname}  (case 2, 2025-10-03 07:25)", fontsize=10)
        text = f"$\\chi^2$/N = {np.mean(np.square(z_all)):.2f}, N = {len(z_all)}"
        missing = [r["spatial_element"] for r in sel if r not in good]
        if missing:
            text += f"; element {', '.join(missing)} has no $\\sigma$, not shown"
        ax.text(0.02, 0.03, text, transform=ax.transAxes, color=MUTED, fontsize=7.5)
    axes[0].legend(frameon=False, fontsize=7.5, loc="upper right")
    if note:
        fig.suptitle(note, fontsize=10, color="#b35900", x=0.01, ha="left")
    rates = (" Model with the eq. 4 rates Q(Fe(CO)5) = %.3g, Q(Ni(CO)4) = %.3g s$^{-1}$ (linear trace scaling)."
             % (scale["FE"]["q_eq4"], scale["NI"]["q_eq4"])) if scale else ""
    fig.text(0.01, -0.03, f"AMPS i3_nife {Path(run).name}, output {out}: model with the continuation beyond 3e5 km, "
             f"pixel mean.{rates} Bands: 1 and 2 $\\sigma$. Vertical line: domain edge.", fontsize=7, color=MUTED,
             va="top")
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
    print("wrote", path)


def plot_overlay(tables, reference, path, R, loglog=False):
    """Model pixel radiance of several comparison tables over the IUVS profiles (top) and their relative
    difference from the reference table (bottom, %)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ref_label, ref_rows = reference
    ylo, yhi = (3e-4, 0.3) if loglog else (-0.02, 0.10)
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 6.2), sharex="col", constrained_layout=True,
                             gridspec_kw=dict(height_ratios=[3, 1.4]))
    for col, wname in enumerate(WINDOWS):
        ax, axr = axes[0, col], axes[1, col]
        sel_ref = [r for r in ref_rows if r["window"] == wname]
        hidden = draw_observations(ax, sel_ref, loglog, ylo)
        xr, yr = model_points(sel_ref, "model_pixel_kR", loglog)
        ax.plot(xr, yr, "-", color=MUTED, lw=1.0, label=ref_label, zorder=2)
        axr.axhline(0, color=MUTED, lw=1.0)
        span = 0.0
        for (label, rows), (colour, ls) in zip(tables, OVERLAY_STYLES):
            sel = [r for r in rows if r["window"] == wname]
            x, y = model_points(sel, "model_pixel_kR", loglog)
            if not np.allclose(x, xr):
                raise SystemExit(f"{label}: pixel distances differ from the reference table")
            ax.plot(x, y, ls, color=colour, lw=1.8, label=label, zorder=2)
            d = 100.0 * (y / yr - 1.0)
            span = max(span, float(np.max(np.abs(d))))
            axr.plot(x, d, ls, color=colour, lw=1.6)
        if loglog:
            ax.set_yscale("log")
            if hidden:
                ax.text(0.02, 0.03, f"{hidden} IUVS value(s) $\\leq$ 0 or below {ylo:g} kR not shown",
                        transform=ax.transAxes, color=MUTED, fontsize=7.5)
        else:
            ax.axhline(0, color=GRID, lw=0.8, zorder=0)
        style_axes(ax, wname, R, loglog, ylo, yhi)
        lim = max(1.0, math.ceil(span * 1.2 * 2) / 2)
        style_axes(axr, wname, R, loglog, -lim, lim, ylabel=f"model / {ref_label.split(' (')[0]} $-$ 1 (%)")
        axr.yaxis.label.set_fontsize(8)
        axr.set_xlabel(xlabel(loglog))
        ax.set_title(f"{wname}  (case 2, 2025-10-03 07:25)", fontsize=10)
    axes[0, 0].legend(frameon=False, fontsize=7.5, loc="upper right")
    fig.text(0.01, -0.02, "Model pixel means with the continuation beyond 3e5 km, each run scaled to its own eq. 4 "
             "carbonyl rates (linear trace scaling). Vertical line: domain edge.", fontsize=7, color=MUTED, va="top")
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
    print("wrote", path)


def cmd_overlay(args):
    def load(spec):
        if "=" not in spec:
            raise SystemExit(f"--table/--reference expects LABEL=CSV, got {spec}")
        label, path = spec.split("=", 1)
        return label, list(csv.DictReader(open(path)))
    tables = [load(t) for t in args.table]
    if len(tables) > len(OVERLAY_STYLES):
        raise SystemExit(f"at most {len(OVERLAY_STYLES)} tables (distinguishable series)")
    reference = load(args.reference)
    key = lambda rows: [(r["window"], r["spatial_element"], r["obs_kR"], r["obs_sigma_kR"]) for r in rows]
    for label, rows in tables:
        if key(rows) != key(reference[1]):
            raise SystemExit(f"{label}: observations differ from the reference table")
    R = args.outer_radius_km * 1e3
    stem = Path(args.plot)
    plot_overlay(tables, reference, args.plot, R, loglog=False)
    plot_overlay(tables, reference, str(stem.with_name(stem.stem + "_loglog" + stem.suffix)), R, loglog=True)


def plot(rows, curves, path, run, out, R, scale=None, note=None, loglog=False):
    """Observed and modelled window radiance against the folded distance along the slit.

    linear: x = |d| (pixel-centre distance), y from -0.02 kR (negative IUVS values are shown).
    loglog: x = <rho>, the area-mean distance of the pixel from the comet (pixel_mean_rho_km; centre pixel
            0.383 x 27,842 km), so the centre pixel has a place on the log axis; IUVS values <= 0 (or below
            the axis floor) cannot be drawn and are counted in the panel; lower error bars that cross zero run to
            the bottom of the axis.
    Curves: the model pixel mean with the continuation beyond R, and without it (pixels centred inside R only).
    Each panel states the shares of the two atoms in the modelled window radiance at the centre pixel."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, muted, grid = "#1f2328", "#6e7781", "#d0d7de"
    c_model, c_trunc = "#2f6fd0", "#2f6fd0"
    xkey = "pixel_mean_rho_km" if loglog else "distance_km"
    xunit = 1.0 if loglog else 1e2            # km -> plotted unit (km or 1e5 km)
    ylo, yhi = (3e-4, 0.3) if loglog else (-0.02, 0.10)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), constrained_layout=True)
    for ax, (wname, cv) in zip(axes, curves.items()):
        sel = [r for r in rows if r["window"] == wname]
        hidden = draw_observations(ax, sel, loglog, ylo)
        pairs = sorted({(abs(float(r[xkey])), i) for i, r in enumerate(sel)})
        xs = []
        for x, i in pairs:                       # one model point per distinct |x| (both sides are symmetric)
            if not xs or abs(x - xs[-1][0]) > 1e-6:
                xs.append((x, i))
        X = np.array([x for x, _ in xs]) / (1.0 if loglog else xunit * 1e3)
        at = lambda key: np.array([float(sel[i][key]) for _, i in xs])
        ax.plot(X, at("model_pixel_kR"), "-", color=c_model, lw=2.0,
                label="AMPS model, including the atoms beyond 3e5 km (analytic continuation)")
        # The AMPS-only model exists for lines of sight inside the domain: drawn for the pixels centred there.
        in_domain = np.array([abs(float(sel[i]["distance_km"])) * 1e3 < R for _, i in xs])
        ax.plot(X[in_domain], at("model_pixel_truncated_kR")[in_domain], ":", color=c_trunc, lw=1.6,
                label="AMPS model, atoms inside the 3e5-km domain only")
        # What the modelled window radiance consists of (user decision 2026-11-30: all photons in the window):
        # the window's own atom and the other atom's lines that fall in the window, shares at the centre pixel.
        own, other = ("Ni I", "Fe I") if wname.startswith("Ni") else ("Fe I", "Ni I")
        centre = min(sel, key=lambda r: abs(float(r["distance_km"])))      # the pixel on the comet
        share = float(centre["model_pixel_named_atom_kR"]) / float(centre["model_pixel_kR"])
        ax.text(0.98, 0.96, f"model photons in this window (centre pixel):\n{own} {100 * share:.1f}%, "
                f"{other} {100 * (1 - share):.1f}% ({other} lines in the window)", transform=ax.transAxes,
                ha="right", va="top", fontsize=7.5, color=ink)
        if loglog:
            ax.axvline(R / 1e3, color=grid, lw=1.0, zorder=0)
            ax.text(R / 1e3, ylo * 1.15, " domain edge", color=muted, fontsize=7.5, va="bottom")
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(3e3, 7e5)
            ax.set_xlabel(xlabel(True))
            if hidden:
                ax.text(0.02, 0.03, f"{hidden} IUVS value(s) $\\leq$ 0 or below {ylo:g} kR not shown", transform=ax.transAxes,
                        color=muted, fontsize=7.5)
        else:
            ax.axvline(R / 1e8, color=grid, lw=1.0, zorder=0)
            ax.text(R / 1e8, -0.017, " domain edge", color=muted, fontsize=7.5, va="bottom")
            ax.axhline(0, color=grid, lw=0.8, zorder=0)
            ax.set_xlim(0, 5.2)
            ax.set_xlabel(xlabel(False))
        ax.set_ylim(ylo, yhi)
        ax.set_ylabel(("Ni" if wname.startswith("Ni") else "Fe") + " radiance (kR)")
        ax.set_title(f"{wname}  (case 2, 2025-10-03 07:25)", fontsize=10)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(color=grid, lw=0.5, alpha=0.6, which="major")
    # One legend for both panels, below them (inside a panel it covered IUVS points); model entries first.
    handles, labels = axes[0].get_legend_handles_labels()
    order = ([i for i, l in enumerate(labels) if not l.startswith("IUVS")] +
             [i for i, l in enumerate(labels) if l.startswith("IUVS")])
    legend = fig.legend([handles[i] for i in order], [labels[i] for i in order], loc="upper center",
                        bbox_to_anchor=(0.5, -0.01), ncol=2, frameon=False, fontsize=7.5)
    rates = ("Carbonyl source rates: eq. 4 values, Q(Fe(CO)5) = %.3g, Q(Ni(CO)4) = %.3g s$^{-1}$ (run at %.3g, %.3g; "
             "linear trace scaling). " % (scale["FE"]["q_eq4"], scale["NI"]["q_eq4"], scale["FE"]["q_run"],
                                          scale["NI"]["q_run"])) if scale else "Carbonyl source rates of the run's deck. "
    if note:
        fig.suptitle(note, fontsize=10, color="#b35900", x=0.01, ha="left")
    fig.canvas.draw()                                    # final layout: the footnote goes under the legend
    y_foot = fig.transFigure.inverted().transform(legend.get_window_extent())[0][1] - 0.02
    fig.text(0.01, y_foot, f"AMPS i3_nife {run.name}, output {out}. " + rates + "\nModel: all Ni I and Fe I photons that "
             "fall in the window, averaged over the 27,842 km square pixel. Beyond 3e5 km: n = A exp(-r/(u tau))/r$^2$, "
             "u and A from AMPS at 0.5-0.95 x 3e5 km, tau = ionization lifetime. Radiation pressure not modelled (1-D).",
             fontsize=7, color=muted, va="top")
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
    print("wrote", path)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("speed")
    a.add_argument("run")
    a.add_argument("--out", type=int, required=True)
    a.add_argument("--json")
    a.add_argument("--update-sources", action="store_true",
                   help="write Q_AMPS of the carbonyls into the source table")
    a.add_argument("--sources", help="source table to read/update (default reference/nife_case2_sources.csv)")
    a.set_defaults(func=cmd_speed)
    c = sub.add_parser("budget")
    c.add_argument("run")
    c.add_argument("--out", type=int, required=True)
    c.add_argument("--json")
    c.set_defaults(func=cmd_budget)
    b = sub.add_parser("compare")
    b.add_argument("run")
    b.add_argument("--out", type=int, required=True)
    b.add_argument("--eq4-scale", action="store_true",
                   help="scale the Fe and Ni photons from the run's carbonyl rates to the eq. 4 rates of the source table")
    b.add_argument("--sources", help="source table with the eq. 4 rates (default reference/nife_case2_sources.csv)")
    b.add_argument("--note", help="banner printed above the plot (e.g. INTERIM, not converged)")
    b.add_argument("--plot")
    b.add_argument("--csv")
    b.add_argument("--json")
    b.set_defaults(func=cmd_compare)
    o = sub.add_parser("overlay")
    o.add_argument("--table", action="append", required=True, help="LABEL=CSV of a compare table (up to three)")
    o.add_argument("--reference", required=True, help="LABEL=CSV of the table the differences refer to")
    o.add_argument("--outer-radius-km", type=float, default=3.0e5, help="domain edge drawn in the figure")
    o.add_argument("--plot", required=True)
    o.set_defaults(func=cmd_overlay)
    args = ap.parse_args()
    args.func(args)
    return 0


if __name__ == "__main__":
    sys.dont_write_bytecode = True
    raise SystemExit(main())
