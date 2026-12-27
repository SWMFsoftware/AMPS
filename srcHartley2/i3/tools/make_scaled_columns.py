#!/usr/bin/env python3
"""Scaled number densities, column densities and brightness of the q-fit runs on a uniform grid of the projected
distance from the nucleus, the "Relative Distance at Comet" of the MAVEN/IUVS figures (archive 122326).

Written 2026-12-24 at the user's request:
  "prepare 3 tar archives with 1) the original outputs (data files), 2) scaled density (data files and plots) and
  3) scaled column densities and brightness (data files and plots); write a script that calculates column density
  and place it in i3/tools; when calculating the column density use the step in "the relative distance at comet"
  of 2000 km"

What it does, for every case of the q-fit campaign (SA1982_VH, converged output of each run):

1. Number density n(r) of every species of the run (pic.<SP>.s=<i>.out=<K>.dat, column "Number Density[1/m^3]",
   at the radii "X" of the file, m), multiplied by the scaling factor of the species:
   - species that descend only from H2O through the run's reactions (H2O, OH, H, H2, O): q = Q_user/Q_run, with
     Q_user the "Table 2" water production rate of the user table (--user-table) and Q_run the run's
     source.H2O.rate_s-1. This is the scaling of the current comparison figures (srcHartley2/i3/LOG.md, section 3):
     it assumes that the density shape does not change with Q;
   - species with their own source and no H2O ancestor (CO, CO2 in this build, which has no CO/CO2 chemistry):
     factor 1;
   - a species with two different source ancestors, or none, stops the script (no defensible single factor).
   The ancestry is read from the run's own i3.conf (ChemistryReaction lines) and i3.in (source.<SP>.rate_s-1).

2. Column density N(b) of every species on b = 0, step, 2*step, ... < R (R = mesh.outer_radius_m, the domain
   edge), default step 2000 km (--step-km). The line of sight at projected distance b is integrated through the
   density of the run, taken as linear in r between the radii of the file (no quadrature error, see
   column_density()). Conventions as in the AMPS brightness sampler (srcHartley2/CometBrightness.cpp):
   - the nucleus (nucleus.radius_m, 2.5 km) is opaque: for b < r_nuc only the near side (toward the observer) is
     counted, so N(0) is the column from the nucleus surface to R on one side; for b >= r_nuc both sides;
   - the line of sight ends at the domain edge R.
   N(0) depends strongly on the innermost shells (for n ~ r^-2 it is ~ n(r_nuc) r_nuc); the points b >= 2000 km do
   not.

3. For OH, H and O, the edge-corrected column N C_edge(b) and the brightness:
   - C_edge(b) = N_full/N_truncated of srcHartley2/visualization/comet_edge_correction.py (the atoms that the finite
     domain removes), computed by that module on the AMPS impact-parameter grid and interpolated (log-log in b;
     b = 0 takes the value at the smallest AMPS b, 2.5 km; beyond the last AMPS b with a finite factor, about
     3.7e6 km, C_edge and everything derived from it are NaN: no extrapolation);
   - B = g N_scaled C_edge 1e-10 R (1 R = 1e10 photons m^-2 s^-1 into 4 pi sr), with g the user g-factor of the
     table (OH (0,0), H Ly-a for all cases; O I 130.4 nm for the cases where the table gives one);
   - O without a user g: g is the AMPS effective O I 130.4-nm g of the run at the same b, (direct KVB2022 + Ly-beta
     Bowen brightness) * 1e10 / column, interpolated linearly in log b. This equals the "AMPS brightness x C_edge x
     Q_user/Q_run" model of the figures up to the difference between the two columns (check below).
   These are the thin (no radiative transfer) models of srcHartley2/i3/tools/make_scaled_comparison.py on the
   2000-km grid; the figures use the AMPS columns on the AMPS grid instead.

4. Check (criterion declared here before the first run, 2026-12-24): the column of step 2, unscaled, evaluated at
   the AMPS impact parameters, against the AMPS column of the brightness tables (H Ly-a, OH (0,0), O I KVB2022
   columns), for 1e3 km <= b <= 2/3 R: |N/N_AMPS - 1| <= COLUMN_CHECK_TOL = 0.01. Both are averages over the same
   10,000-iteration sampling window; they differ by the representation of the density (node values linear in r
   here, shell averages in AMPS). PASS / FAIL is printed and written to the JSON; a FAIL stops nothing but is
   reported.

5. Comparison with MAVEN/IUVS (added 2026-12-24 at the user's request: "in the calculate brightness plots: add
   comparison with observations when available"). Both observation sets are raster digitizations of figures, not
   the numerical IUVS measurements. Selection rule, fixed before any model/obs value was computed:
   - a case present in --obs-archive (default inputs/iuvs_archive122326_digitized.csv: cases 3 and 5; H, O, OH;
     the observations of the current Figure 4, make_figure4.py) takes all its profiles from that file;
   - any other case takes OH and H from --obs-reference-dir (default
     srcHartley2/visualization/references/i3_brightness_MAVEN, digitized from Archive.zip; the observations of
     the q-fit comparison, make_qfit_comparison_linlog.py); it has no O I profile.
   The model for a point is its mean over the IUVS bin [lower, upper] (H.bin_average of the model evaluated at the
   AMPS impact parameters, 2.5 km to 4e6 km, with the same column, factor, C_edge and g as above), as in
   make_figure4.py; the model at the bin centre (log-log interpolation) is listed too. A bin reaching past the
   last finite model value gets NaN. The plots show the observations (bin width and, where the raster resolved
   it, the vertical uncertainty) and, in each panel title, model/obs = the geometric mean over the bins of
   (model bin mean)/observed. The plots draw nothing over the data; no criterion is applied (this is a
   comparison, not a test).

6. Radiative-transfer (RT) correction and Q(H2O) in the brightness plots (added 2026-12-24 at the user's request:
   "in the brightness comparison plots: 1) add scaled H2O source rate; 2) add also modeled brightness with RT
   correction"):
   - the figure title gives the scaled Q(H2O) = Q_user with Q_run and q;
   - B_RT(b) = B(b) C_RT(b), with C_RT the RT correction of --rt-json (default ../RT/reference/
     rt_correction_20261223.json, the RT production run of 2026-12-23; ../RT/README.md): azimuthal average, H Ly-a
     (entry "H") and O I 130.4 nm with all O in J = 2 (entry "O_J2", the baseline). C_RT is interpolated log-log
     in rho (finite positive values; clamped at the ends, 1.09 km and 3.67e6 km), as in ../RT/make_figure4_rt.py,
     and not smoothed: its Monte Carlo noise per rho bin shows where the curve is steep. At b = 0 there is no RT
     value: C_RT at rho < r_nuc contains the occultation by the nucleus, which the one-sided column at b = 0
     already counts;
   - it is applied only where the RT entry was computed for this run and this scaling: same density profile file
     (SHA-256) and the same q = Q_user/Q_run (relative 1e-9), because the optical depth uses the scaled density.
     A mismatch gives no RT curve and a note (printed and in the summary JSON). The stored run covers cases 3 and
     5. OH (0,0) has no RT correction: it is optically thin (../RT/README.md, section 7);
   - C_RT is a ratio of thick to thin brightness, so the constant g cancels;
   - the RT curve is dashed; the panel title adds its model/obs (RT); the RT model on the AMPS impact parameters
     is averaged over the IUVS bins as the thin model is.

Outputs (below --out; nothing is overwritten without --force):
  density/data/case<N>_density_scaled.csv        r (km) and the scaled n of every species (m^-3)
  density/plots/case<N>_density_scaled_{loglog,linear}.png
  columns/data/case<N>_column_brightness_scaled.csv
  columns/plots/case<N>_columns_scaled_{loglog,linear}.png, case<N>_brightness_scaled_{loglog,linear}.png
  columns/data/brightness_vs_iuvs_points.csv     every observed point with the model (items 5, 6)
  columns/data/case<N>_brightness_rt.csv         thin and RT brightness where the RT correction applies (item 6)
  columns/data/column_check_vs_amps.json         the check of item 4
  scaled_columns_summary.json                    factors, g-factors, inputs and their SHA-256, the check
  density/README.md, columns/README.md           what the files hold (written by this script)
Units: SI (m, m^-3, m^-2) as in AMPS; distances in km in the tables. 1 m^-3 = 1e-6 cm^-3, 1 m^-2 = 1e-4 cm^-2.

Usage (from the AMPS root; on Voyager on a compute node):
  python3 srcHartley2/i3/tools/make_scaled_columns.py --out OUT [--step-km 2000] [--user-table CSV]
          [--campaign DIR] [--obs-archive CSV] [--obs-reference-dir DIR] [--rt-json JSON]
          [--no-reference-check] [--force]
The common options are those of make_qfit_comparison_linlog.py; the reference check makes sure the documented
converged runs are used.
"""
import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import i3_figure_helpers as H  # noqa: E402
import make_qfit_comparison_linlog as L  # noqa: E402
import make_scaled_comparison as S  # noqa: E402

STEP_KM = 2000.0                 # --step-km: grid step of the relative distance at comet (km)
COLUMN_CHECK_TOL = 0.01          # item 4: |N/N_AMPS - 1| for 1e3 km <= b <= 2/3 R (declared before the first run)
CHECK_B_MIN_M = 1e6              # 1e3 km
CHECK_B_MAX_FRAC = 2.0 / 3.0     # of the domain radius R
LINE_COLUMN = {"H": "Column Density H_LYMAN_ALPHA [m^-2]", "OH": "Column Density OH_A2SIGMA_X2PI_00 [m^-2]",
               "O": f"Column Density {H.KVB} [m^-2]"}          # AMPS column of each emitting species
EMITTERS = ("OH", "H", "O")                                      # species with a brightness
UNIT = {"OH": "kR", "H": "kR", "O": "R"}                         # plotted brightness unit (as the IUVS figures)
LABEL = {"OH": "OH (0,0) 308.5 nm", "H": "H Ly-$\\alpha$ 121.6 nm", "O": "O I 130.4 nm"}
XMAX_LIN = {"OH": 10.0, "H": 20.0, "O": 15.0}                    # 1e5 km, the x ranges of the archive figures
SPECIES_ORDER = ("H", "H2", "O", "OH", "H2O", "CO", "CO2")       # fixed colour order (H.SLOTS)
OBS_ARCHIVE = HERE / "inputs/iuvs_archive122326_digitized.csv"   # --obs-archive (item 5)
OBS_REFERENCE_DIR = Path(H.P.DEFAULT_REFERENCE_DIR)              # --obs-reference-dir (item 5)
RT_JSON = HERE.parent / "RT/reference/rt_correction_20261223.json"   # --rt-json (item 6)
RT_ENTRY = {"H": "H", "O": "O_J2"}                               # RT entries applied; OH: optically thin, none
RT_SECTOR = "azimuthal_average"
RT_Q_RTOL = 1e-9                                                 # q of the RT entry vs this run's q
OBS_SOURCE = {"archive": "MAVEN/IUVS, raster-digitized from the archive-122326 figures",
              "reference": "MAVEN/IUVS, raster-digitized from the Archive.zip figures"}
CSV_FMT = "%.6e"


# ----------------------------------------------------------------------------------------------------------------
# column density
# ----------------------------------------------------------------------------------------------------------------
def column_density(r, n, b, r_nuc):
    """Column density N(b) (m^-2) along lines of sight at projected distances b (m, array).

    r : radii (m, increasing) at which the density n (m^-3) is given; n is taken as linear in r between them and
        zero outside [r[0], r[-1]]; the line of sight ends at r[-1] (the domain edge).
    r_nuc : radius (m) of the opaque nucleus. For b < r_nuc only the near side of the line of sight is counted
        (the far side is hidden); for b >= r_nuc both sides (AMPS convention).

    With s = sqrt(r^2 - b^2) the path length along the line of sight, a segment [lo, hi] on which n = A + B r adds,
    per side,
        integral_lo^hi (A + B r) r / sqrt(r^2 - b^2) dr
          = A (s_hi - s_lo) + (B/2) [hi s_hi - lo s_lo + b^2 ln((hi + s_hi)/(lo + s_lo))],
    which is exact for the linear interpolant. s_hi - s_lo is evaluated as (hi^2 - lo^2)/(s_hi + s_lo) and the
    logarithm as one log of a ratio, to avoid cancellation."""
    r = np.asarray(r, float)
    n = np.asarray(n, float)
    b = np.atleast_1d(np.asarray(b, float))
    if np.any(np.diff(r) <= 0):
        raise ValueError("radii must increase")
    slope = np.diff(n) / np.diff(r)                      # B of each segment
    icpt = n[:-1] - slope * r[:-1]                       # A of each segment
    out = np.zeros_like(b)
    for k, bk in enumerate(b):
        start = max(bk, r_nuc, r[0])
        lo = np.maximum(r[:-1], start)
        hi = r[1:]
        use = hi > lo
        if not use.any():
            continue
        lo, hi, A, B = lo[use], hi[use], icpt[use], slope[use]
        s_lo = np.sqrt(np.maximum(lo * lo - bk * bk, 0.0))
        s_hi = np.sqrt(np.maximum(hi * hi - bk * bk, 0.0))
        ssum = s_hi + s_lo
        ds = np.where(ssum > 0, (hi - lo) * (hi + lo) / np.where(ssum > 0, ssum, 1.0), 0.0)
        logterm = bk * bk * np.log((hi + s_hi) / (lo + s_lo)) if bk > 0 else 0.0
        seg = A * ds + 0.5 * B * (hi * s_hi - lo * s_lo + logterm)
        out[k] = (2.0 if bk >= r_nuc else 1.0) * float(np.sum(seg))
    return out


def edge_on_grid(x, xp, fp):
    """Edge correction fp (given at the AMPS impact parameters xp) at x: log-log interpolation between the finite,
    positive values; below the first one (only b = 0 here) the first value; beyond the last one NaN (no
    extrapolation: near the domain edge the truncated column goes to 0 and comet_edge_correction.py gives no
    finite factor there)."""
    ok = np.isfinite(fp) & (fp > 0) & (xp > 0)
    lo, hi = xp[ok][0], xp[ok][-1]
    val = np.exp(np.interp(np.log(np.clip(x, lo, hi)), np.log(xp[ok]), np.log(fp[ok])))
    return np.where(x > hi * (1 + 1e-12), np.nan, val), float(hi)


# ----------------------------------------------------------------------------------------------------------------
# run inputs
# ----------------------------------------------------------------------------------------------------------------
def read_profile(path):
    """(r m, n m^-3, number of duplicated block-boundary radii removed) of an AMPS DIM1 radial output file
    (columns "X" and "Number Density[1/m^3]")."""
    names, rows = None, []
    for line in path.read_text().splitlines():
        if line.startswith("VARIABLES"):
            names = [s.strip() for s in re.findall(r'"([^"]+)"', line)]
        elif line.strip() and line.lstrip()[0] in "0123456789-+.":
            rows.append(line.split())
    if names is None:
        raise SystemExit(f"{path}: no VARIABLES line")
    data = np.array(rows, dtype=float)
    if data.shape[1] != len(names):
        raise SystemExit(f"{path}: VARIABLES and data columns disagree")
    r, n = data[:, names.index("X")], data[:, names.index("Number Density[1/m^3]")]
    # A node shared by two AMR blocks is written twice (last node of one block, first of the next). Keep one copy;
    # the two copies must carry the same density (they did in every q-fit output, 26 per file).
    dup = np.where(np.diff(r) == 0)[0]
    if dup.size and not np.array_equal(n[dup], n[dup + 1]):
        raise SystemExit(f"{path}: different densities at a duplicated radius")
    keep = np.ones(r.size, bool)
    keep[dup + 1] = False
    r, n = r[keep], n[keep]
    if np.any(np.diff(r) <= 0) or np.any(n < 0) or not np.all(np.isfinite(n)):
        raise SystemExit(f"{path}: radii not increasing or invalid density")
    return r, n, int(dup.size)


def profiles_of(run, out):
    """{species: (index, path)} of the radial output files of output `out` (brightness tables excluded)."""
    found = {}
    for p in sorted((run / "PT/plots").glob(f"pic.*.s=*.out={out}.dat")):
        m = re.fullmatch(rf"pic\.(\w+)\.s=(\d+)\.out={out}\.dat", p.name)
        if m:
            found[m.group(1)] = (int(m.group(2)), p)
    missing = [sp for sp in SPECIES_ORDER if sp not in found]
    if missing or set(found) - set(SPECIES_ORDER):
        raise SystemExit(f"{run}: species files {sorted(found)}; expected {list(SPECIES_ORDER)}")
    return found


def source_ancestors(run, case):
    """{species: set of source species it descends from}, from the run's i3.conf reactions and i3.in sources."""
    inp = H.edge.parse_runtime_input(run / "i3.in", case)
    sources = {m.group(1) for k in inp if (m := re.fullmatch(r"source\.(\w+)\.rate_s-1", k))}
    children = {}
    for line in (run / "i3.conf").read_text().splitlines():
        line = line.split("!", 1)[0].strip()
        if not line.startswith("ChemistryReaction="):
            continue
        fields = [f.strip() for f in line.split("=", 1)[1].split("|")]
        parent, products = fields[1], fields[2]
        if products.upper() == "NONE":
            continue
        for term in products.split("+"):
            sp = term.strip().split("*")[-1].strip()
            children.setdefault(parent, set()).add(sp)
    anc = {sp: set() for sp in SPECIES_ORDER}
    for src in sources:
        todo, seen = [src], set()
        while todo:
            sp = todo.pop()
            if sp in seen:
                continue
            seen.add(sp)
            if sp in anc:
                anc[sp].add(src)
            todo.extend(children.get(sp, ()))
    return anc, sources, inp


def scaling_factors(anc, q):
    """Scaling factor and its reason for every species (see the module docstring, item 1)."""
    fac = {}
    for sp in SPECIES_ORDER:
        a = anc[sp]
        if a == {"H2O"}:
            fac[sp] = (q, "descends only from H2O: Q_user/Q_run")
        elif len(a) == 1:
            fac[sp] = (1.0, f"own source {next(iter(a))}, no H2O ancestor: not scaled")
        else:
            raise SystemExit(f"species {sp}: source ancestors {sorted(a)}; no single scaling factor")
    return fac


# ----------------------------------------------------------------------------------------------------------------
# plots
# ----------------------------------------------------------------------------------------------------------------
def read_obs_archive(path):
    """{(case, species): profile} of the archive digitization (inputs/iuvs_archive122326_digitized.csv). Profile:
    x, xl, xu (bin centre and edges, 1e5 km), y, yl, yu (radiance; NaN where no vertical bar was resolved), in the
    unit of UNIT (checked: the file's unit column must agree)."""
    obs = {}
    num = lambda s: float(s) if s.strip() else np.nan
    for r in H.read_commented_csv(path):
        c, sp = int(r["case"]), r["species"]
        if sp not in UNIT or r["unit"] != UNIT[sp]:
            raise SystemExit(f"{path}: case {c} {sp}: unit {r['unit']!r}, expected {UNIT.get(sp)!r}")
        o = obs.setdefault((c, sp), {f: [] for f in ("x", "xl", "xu", "y", "yl", "yu")})
        for f, col in (("x", "distance_1e5_km"), ("xl", "distance_lower_1e5_km"), ("xu", "distance_upper_1e5_km"),
                       ("y", "radiance"), ("yl", "radiance_lower"), ("yu", "radiance_upper")):
            o[f].append(num(r[col]))
    return {k: {f: np.array(v) for f, v in o.items()} for k, o in obs.items()}


def observations(c, archive, reference_dir):
    """(profiles by emitter, source key) of case c by the selection rule of item 5: the archive file if it has
    the case, else OH and H of the reference table (kR; no O I)."""
    if any(k[0] == c for k in archive):
        return {sp: archive[c, sp] for sp in EMITTERS if (c, sp) in archive}, "archive"
    obs = {}
    for sp in ("OH", "H"):
        _, ob = H.P.read_reference(reference_dir, c, sp)
        obs[sp] = {"x": ob["x"], "xl": ob["x_lower"], "xu": ob["x_upper"], "y": ob["y"], "yl": ob["y_lower"],
                   "yu": ob["y_upper"]}
    return obs, "reference"


def model_at_obs(bq_m, bright_q, ob):
    """Model at the observed bins: (mean over each bin, value at the bin centre), radiance in R. bq_m, bright_q:
    model on a fine b grid (m) starting above 0; NaN for a bin that reaches past the last finite model value."""
    ok = np.isfinite(bright_q) & (bright_q > 0)
    bq, Bq = bq_m[ok], bright_q[ok]
    mean = np.array([H.bin_average(bq, Bq, a * 1e8, b * 1e8) if b * 1e8 <= bq[-1] else np.nan
                     for a, b in zip(ob["xl"], ob["xu"])])
    centre = np.where(ob["x"] * 1e8 <= bq[-1], H.loglog_interp(np.minimum(ob["x"] * 1e8, bq[-1]), bq, Bq), np.nan)
    return mean, centre


def geomean(v):
    v = v[np.isfinite(v) & (v > 0)]
    return float(np.exp(np.mean(np.log(v)))) if v.size else float("nan")


def rt_corrections(rt, c, q, profile_sha):
    """({species: (rho_km, C)}, notes) of the RT run for case c (item 6). An entry is used only if it was computed
    from the same density profile (profile_sha: {species: SHA-256}) with the same q; otherwise a note says why."""
    rho = np.array(rt["rho_km"], dtype=float)
    out, notes = {}, []
    for sp, tag in RT_ENTRY.items():
        e = [x for x in rt["results"] if x["case"] == c and x["line"] == tag]
        if not e:
            continue
        e = e[0]
        if e.get("profile_sha256") != profile_sha.get(sp):
            notes.append(f"case {c} {sp}: RT entry {tag} was made from another density profile; no RT curve")
        elif abs(e["q_ratio"] / q - 1.0) > RT_Q_RTOL:
            notes.append(f"case {c} {sp}: RT entry {tag} has q = {e['q_ratio']:.6g}, this run q = {q:.6g}; no RT curve")
        else:
            out[sp] = (rho, np.array(e[RT_SECTOR]["C"], dtype=float))
    return out, notes


def rt_factor(b_m, rho_km, C):
    """C_RT at b (m): log-log interpolation in rho over the finite positive values, clamped at the ends. NaN at
    b = 0: C_RT at rho < r_nuc contains the occultation by the nucleus (the thin reference of the RT run has none),
    and the one-sided column at b = 0 already counts it, so the product would count it twice."""
    ok = np.isfinite(C) & (C > 0)
    pos = b_m > 0
    x = np.log(np.where(pos, b_m, 1.0) / 1e3)
    return np.where(pos, np.exp(np.interp(x, np.log(rho_km[ok]), np.log(C[ok]))), np.nan)


def colour(sp):
    return H.SLOTS[SPECIES_ORDER.index(sp)]


def legend_below(fig, handles, labels, ncol, y=0.0):
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, y), ncol=ncol, frameon=False, fontsize=7.5)


def shown(b_m, xmax_m):
    """Points up to one grid step past the right end of a linear axis (the axis clips the last segment), so that
    the y range follows the visible curve only."""
    return b_m <= xmax_m + (b_m[1] - b_m[0])


def plot_density(c, r_m, dens, fac, loglog, path):
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    hs = []
    for sp in SPECIES_ORDER:
        n = dens[sp]
        ok = n > 0
        x = r_m[ok] / 1e3 if loglog else r_m[ok] / 1e8
        hs.append(ax.plot(x, n[ok], color=colour(sp), lw=1.4)[0])
    ax.set_yscale("log")
    if loglog:
        ax.set_xscale("log")
        ax.set_xlim(r_m[0] / 1e3, r_m[-1] / 1e3)
        ax.set_xlabel("Distance from the nucleus centre r (km)")
    else:
        ax.set_xlim(0.0, r_m[-1] / 1e8)
        ax.set_xlabel("Distance from the nucleus centre r ($10^5$ km)")
    ax.set_ylabel("Number density (m$^{-3}$)")
    ax.set_title(f"Case {c}: number density, scaled to the user Q(H$_2$O)")
    H.style(ax)
    labels = [f"{sp} (x{fac[sp][0]:.4g})" for sp in SPECIES_ORDER]
    fig.subplots_adjust(bottom=0.30, top=0.92)
    legend_below(fig, hs, labels, 4, y=0.06)
    fig.text(0.5, 0.015, "Scaling factor in brackets: Q_user/Q_run for the water products; CO and CO2 have their own "
             "sources and are not scaled.", ha="center", fontsize=6.5, color=H.MUTED)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_columns(c, b_m, col, colc, loglog, path):
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    hs, labels = [], []
    sel = b_m > 0 if loglog else shown(b_m, 20e8)
    x = b_m / 1e3 if loglog else b_m / 1e8
    for sp in SPECIES_ORDER:
        ok = sel & (col[sp] > 0)
        hs.append(ax.plot(x[ok], col[sp][ok], color=colour(sp), lw=1.4)[0])
        labels.append(sp)
    for sp in EMITTERS:
        ok = sel & (colc[sp] > 0)
        ax.plot(x[ok], colc[sp][ok], color=colour(sp), lw=1.4, ls=(0, (5, 3)))
    hs += [plt.Line2D([], [], color=H.MUTED, lw=1.4), plt.Line2D([], [], color=H.MUTED, lw=1.4, ls=(0, (5, 3)))]
    labels += ["solid: inside the domain", "dashed: edge-corrected (OH, H, O)"]
    ax.set_yscale("log")
    if loglog:
        ax.set_xscale("log")
        ax.set_xlim(b_m[1] / 1e3, b_m[-1] / 1e3)
        ax.set_xlabel("Relative distance at comet (km)")
    else:
        ax.set_xlim(0.0, 20.0)
        ax.set_xlabel("Relative distance at comet ($10^5$ km)")
    ax.set_ylabel("Column density (m$^{-2}$)")
    ax.set_title(f"Case {c}: column density, scaled to the user Q(H$_2$O); step {b_m[1] / 1e3:g} km")
    H.style(ax)
    fig.subplots_adjust(bottom=0.27, top=0.92)
    legend_below(fig, hs, labels, 5, y=0.01)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def draw_obs(ax, ob, scale_x, x_left):
    """Observed points: centre dot, horizontal bar over the bin, vertical bar where resolved (all in INK).
    scale_x converts 1e5 km to the axis unit; bin edges left of x_left (log axis) start at the axis edge."""
    x, xl, xu = ob["x"] * scale_x, np.maximum(ob["xl"] * scale_x, x_left), ob["xu"] * scale_x
    ax.hlines(ob["y"], xl, xu, color=H.INK, lw=1.0, zorder=4)
    e = np.isfinite(ob["yl"]) | np.isfinite(ob["yu"])
    if e.any():
        lo = np.where(np.isfinite(ob["yl"]), ob["yl"], ob["y"])
        hi = np.where(np.isfinite(ob["yu"]), ob["yu"], ob["y"])
        ax.vlines(x[e], lo[e], hi[e], color=H.INK, lw=1.0, zorder=4)
    return ax.plot(x, ob["y"], "o", color=H.INK, ms=3.2, zorder=5, ls="none")[0]


def plot_brightness(c, b_m, bright, bright_rt, gsrc, obs, src, ratio, ratio_rt, qtxt, loglog, path):
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 4.5))
    hs, labels = [None, None, None], [None, None, None]
    for ax, sp in zip(axes, EMITTERS):
        y = bright[sp] / (1e3 if UNIT[sp] == "kR" else 1.0)
        ok = (y > 0) & ((b_m > 0) if loglog else shown(b_m, XMAX_LIN[sp] * 1e8))
        if loglog:
            hs[0] = ax.plot(b_m[ok] / 1e3, y[ok], color=H.SLOTS[7], lw=1.5, zorder=3)[0]
            if sp in bright_rt:
                yr = bright_rt[sp] / (1e3 if UNIT[sp] == "kR" else 1.0)
                hs[2] = ax.plot(b_m[ok] / 1e3, yr[ok], color=H.SLOTS[7], lw=1.3, ls=(0, (4, 2)), zorder=3)[0]
            ax.set_xscale("log")
            ax.set_xlim(b_m[1] / 1e3, b_m[-1] / 1e3)
            ax.set_xlabel("Relative distance at comet (km)")
            if sp in obs:
                hs[1] = draw_obs(ax, obs[sp], 1e5, b_m[1] / 1e3)
        else:
            hs[0] = ax.plot(b_m[ok] / 1e8, y[ok], color=H.SLOTS[7], lw=1.5, zorder=3)[0]
            if sp in bright_rt:
                yr = bright_rt[sp] / (1e3 if UNIT[sp] == "kR" else 1.0)
                hs[2] = ax.plot(b_m[ok] / 1e8, yr[ok], color=H.SLOTS[7], lw=1.3, ls=(0, (4, 2)), zorder=3)[0]
            ax.set_xlim(0.0, XMAX_LIN[sp])
            ax.set_xlabel("Relative distance at comet ($10^5$ km)")
            if sp in obs:
                hs[1] = draw_obs(ax, obs[sp], 1.0, 0.0)
        ax.set_yscale("log")
        ax.set_ylabel(f"{LABEL[sp]} radiance ({UNIT[sp]})")
        cmp = f"model/obs {ratio[sp]:.2f}" if sp in obs else "no IUVS profile"
        if sp in obs and sp in ratio_rt:
            cmp += f" (RT {ratio_rt[sp]:.2f})"
        ax.set_title(f"{LABEL[sp]}\ng {gsrc[sp]}; {cmp}", fontsize=8)
        H.style(ax)
    labels[0] = "Model: g x scaled column x edge correction (optically thin, no radiative transfer)"
    labels[1] = f"{OBS_SOURCE[src]} (bars: bin width; uncertainty where resolved)"
    labels[2] = ("Model with the radiative-transfer correction (" + ", ".join(sp for sp in EMITTERS if sp in bright_rt)
                 + "; azimuthal average; O I with all O in J=2)")
    order = (0, 2, 1)
    hl = [(hs[i], labels[i]) for i in order if hs[i] is not None]
    fig.suptitle(f"Case {c}: brightness from the scaled column; {qtxt}", fontsize=9)
    fig.subplots_adjust(bottom=0.33, top=0.845, wspace=0.34, left=0.07, right=0.975)
    legend_below(fig, [h for h, _ in hl], [l for _, l in hl], 1, y=0.05)
    notes = []
    if hs[1] is not None:
        notes.append("model/obs: geometric mean over the IUVS bins of (model mean over the bin) / observed")
    if bright_rt:
        notes.append("OH (0,0): optically thin, no RT correction")
    else:
        notes.append("no RT correction for this case (RT computed for cases 3 and 5)")
    fig.text(0.5, 0.008, ".   ".join(notes), ha="center", va="bottom", fontsize=7, color=H.MUTED)
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ----------------------------------------------------------------------------------------------------------------
def write_csv(path, header_lines, names, columns):
    with open(path, "w") as f:
        for line in header_lines:
            f.write(f"# {line}\n")
        f.write(",".join(names) + "\n")
        np.savetxt(f, np.column_stack(columns), delimiter=",", fmt=CSV_FMT)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    L.add_arguments(parser)
    S.add_user_argument(parser)
    parser.add_argument("--step-km", type=float, default=STEP_KM,
                        help="step of the relative distance at comet, km (default: %(default)s)")
    parser.add_argument("--obs-archive", type=Path, default=OBS_ARCHIVE,
                        help="digitized IUVS profiles that replace the reference table for the cases they contain "
                             "(default: %(default)s)")
    parser.add_argument("--obs-reference-dir", type=Path, default=OBS_REFERENCE_DIR,
                        help="directory of maven_iuvs_brightness.csv, OH and H of the other cases "
                             "(default: %(default)s)")
    parser.add_argument("--rt-json", type=Path, default=RT_JSON,
                        help="RT correction of ../RT/rt_thick_correction.py (default: %(default)s)")
    args = parser.parse_args(argv)
    L.configure_from(args)
    S.configure_user(args)
    if not args.step_km > 0:
        raise SystemExit("--step-km must be positive")
    step_m = args.step_km * 1e3

    runs, _, _ = L.load_runs()                    # converged SA1982_VH outputs; reference check unless disabled
    user = S.read_user()
    obs_archive_path = Path(args.obs_archive).resolve()
    obs_ref_dir = Path(args.obs_reference_dir).resolve()
    obs_ref_table = obs_ref_dir / H.P.REFERENCE_TABLE_NAME
    archive = read_obs_archive(obs_archive_path)
    obs_rows = []
    rt_path = Path(args.rt_json).resolve()
    rt = json.loads(rt_path.read_text())
    rt_notes = []
    summary = {"step_km": args.step_km, "column_check": {"criterion": f"|N/N_AMPS - 1| <= {COLUMN_CHECK_TOL} for "
               f"{CHECK_B_MIN_M / 1e3:g} km <= b <= {CHECK_B_MAX_FRAC:.4g} R (declared before the first run)"},
               "inputs": {"campaign": L.rel(L.CAMPAIGN), "user_table": L.rel(S.USER),
                          "user_table_sha256": H.sha256(S.USER), "script": L.rel(Path(__file__)),
                          "script_sha256": H.sha256(Path(__file__)),
                          "observations_archive": L.rel(obs_archive_path),
                          "observations_archive_sha256": H.sha256(obs_archive_path),
                          "observations_reference": L.rel(obs_ref_table),
                          "observations_reference_sha256": H.sha256(obs_ref_table),
                          "rt_correction": L.rel(rt_path), "rt_correction_sha256": H.sha256(rt_path)},
               "rt": {"applied": "B_RT = B x C_RT, C_RT of the RT run (" + RT_SECTOR + "; H: entry H, O: entry O_J2, "
                                 "all O in J = 2; OH: optically thin, none), log-log in rho, not smoothed; only for "
                                 "an entry with the same density profile (SHA-256) and the same q as this run"},
               "observations": {"note": "raster digitizations of figures, not the numerical IUVS measurements",
                                "selection": "a case present in the archive file takes all its profiles from it; "
                                             "any other case takes OH and H from the reference table (no O I)",
                                "model": "mean over the IUVS bin of the model evaluated at the AMPS impact "
                                         "parameters (as make_figure4.py); model/obs geometric mean over the bins"},
               "cases": {}}
    checks = {}
    for c in L.CASES:
        d, u = runs[c], user[c]
        S.check_tables(d, c)
        run, out = d["run"], d["out"]
        anc, sources, inp = source_ancestors(run, c)
        q = u["q"] / d["q_h2o"]
        fac = scaling_factors(anc, q)
        r_nuc = float(inp["nucleus.radius_m"])
        R = float(inp["mesh.outer_radius_m"])
        files = profiles_of(run, out)
        raw = {sp: read_profile(files[sp][1]) for sp in SPECIES_ORDER}
        prof = {sp: raw[sp][:2] for sp in SPECIES_ORDER}
        ndup = raw["H"][2]
        r0 = prof["H"][0]
        for sp in SPECIES_ORDER:
            if not np.array_equal(prof[sp][0], r0):
                raise SystemExit(f"case {c}: radii of {sp} differ from H")
        if abs(r0[0] - r_nuc) > 1e-6 * r_nuc or abs(r0[-1] - R) > 1e-6 * R:
            raise SystemExit(f"case {c}: profile spans {r0[0]}-{r0[-1]} m, deck nucleus {r_nuc} m, edge {R} m")

        # 1. scaled density
        dens = {sp: prof[sp][1] * fac[sp][0] for sp in SPECIES_ORDER}
        hdr = [f"I3 (3I/ATLAS) case {c}, q-fit run {L.rel(run)}, output {out} ({d['iterations']} iterations, converged)",
               f"number density scaled to the user Q(H2O): Q_user = {u['q']:.4e} s^-1 (table {S.USER.name}), "
               f"Q_run = {d['q_h2o']:.4e} s^-1, q = Q_user/Q_run = {q:.6f}",
               "factors: " + "; ".join(f"{sp} x{fac[sp][0]:.6g} ({fac[sp][1]})" for sp in SPECIES_ORDER),
               "r_km: distance from the nucleus centre (the radii X of the AMPS file; the node shared by two AMR "
               f"blocks is written twice there, with equal values, and once here: {ndup} removed); "
               "n_<SP>_scaled_m-3: number density x factor, m^-3 (1 m^-3 = 1e-6 cm^-3)",
               "source files: " + "; ".join(f"{files[sp][1].name} sha256 {H.sha256(files[sp][1])[:16]}..."
                                            for sp in SPECIES_ORDER),
               f"written by srcHartley2/i3/tools/{Path(__file__).name}"]
        write_csv(L.out_path(f"density/data/case{c}_density_scaled.csv"), hdr,
                  ["r_km"] + [f"n_{sp}_scaled_m-3" for sp in SPECIES_ORDER],
                  [r0 / 1e3] + [dens[sp] for sp in SPECIES_ORDER])
        for loglog in (True, False):
            plot_density(c, r0, dens, fac, loglog,
                         L.out_path(f"density/plots/case{c}_density_scaled_{'loglog' if loglog else 'linear'}.png"))

        # 2. column density on the uniform grid of the relative distance at comet
        b = np.arange(0.0, R, step_m)
        col_run = {sp: column_density(r0, prof[sp][1], b, r_nuc) for sp in SPECIES_ORDER}
        col = {sp: col_run[sp] * fac[sp][0] for sp in SPECIES_ORDER}

        # 4. check against the AMPS columns (unscaled, at the AMPS impact parameters)
        bA = d["b"]
        sel = (bA >= CHECK_B_MIN_M) & (bA <= CHECK_B_MAX_FRAC * R)
        checks[c] = {}
        for sp in EMITTERS:
            nA = d["cols"][sp][LINE_COLUMN[sp]]
            mine = column_density(r0, prof[sp][1], bA, r_nuc)
            ok = sel & (nA > 0)
            dev = mine[ok] / nA[ok] - 1.0
            checks[c][sp] = {"n_points": int(ok.sum()), "max_abs_dev": float(np.max(np.abs(dev))),
                             "median_dev": float(np.median(dev)),
                             "b_of_max_km": float(bA[ok][np.argmax(np.abs(dev))] / 1e3),
                             "status": "PASS" if np.max(np.abs(dev)) <= COLUMN_CHECK_TOL else "FAIL",
                             "dev_at_smallest_amps_b": float(mine[0] / nA[0] - 1.0) if nA[0] > 0 else None}

        # 3. edge correction and brightness
        cedge, colc, bright, gval, gsrc, edge_last = {}, {}, {}, {}, {}, {}
        for sp in EMITTERS:
            cedge[sp], edge_last[sp] = edge_on_grid(b, bA, H.edge_of(d, sp))
            colc[sp] = col[sp] * cedge[sp]
            g = u["g"][sp]
            if g is not None:
                gval[sp] = np.full_like(b, g)
                gsrc[sp] = f"{g:.3g} s$^{{-1}}$ (user)"
                gtxt = f"user g = {g:.4g} s^-1"
            else:                                  # AMPS effective O I g (direct KVB2022 + Bowen) at the same b
                nA = d["cols"]["O"][LINE_COLUMN["O"]]
                okA = nA > 0
                geff = 1e10 * H.bright(d, L.OKEY)[okA] / nA[okA]
                gval[sp] = np.interp(np.log(np.maximum(b, bA[okA][0])), np.log(bA[okA]), geff)
                gsrc[sp] = "AMPS (direct + Bowen)"
                gtxt = "AMPS effective g of the run (direct KVB2022 + Ly-beta Bowen) at the same b"
            bright[sp] = gval[sp] * colc[sp] * 1e-10   # R
            summary.setdefault("cases", {}).setdefault(str(c), {}).setdefault("g", {})[sp] = gtxt

        # 5. comparison with MAVEN/IUVS: the same model on the AMPS impact parameters (2.5 km to 4e6 km), averaged
        #    over each IUVS bin
        obs, src = observations(c, archive, obs_ref_dir)
        rtc, notes = rt_corrections(rt, c, q, {sp: H.sha256(files[sp][1]) for sp in EMITTERS})
        rt_notes += notes
        for n_ in notes:
            print("note:", n_)
        bright_rt = {sp: bright[sp] * rt_factor(b, *rtc[sp]) for sp in rtc}
        ratio, ratio_rt = {}, {}
        for sp, ob in obs.items():
            ce_A, _ = edge_on_grid(bA, bA, H.edge_of(d, sp))
            if u["g"][sp] is not None:
                g_A = np.full_like(bA, u["g"][sp])
            else:
                nA = d["cols"]["O"][LINE_COLUMN["O"]]
                okA = nA > 0
                g_A = np.interp(np.log(bA), np.log(bA[okA]), 1e10 * H.bright(d, L.OKEY)[okA] / nA[okA])
            B_A = g_A * (column_density(r0, prof[sp][1], bA, r_nuc) * fac[sp][0] * ce_A) * 1e-10   # R
            to_unit = 1e3 if UNIT[sp] == "kR" else 1.0
            mean, centre = model_at_obs(bA, B_A / to_unit, ob)
            ratio[sp] = geomean(mean / ob["y"])
            mean_rt = np.full(len(ob["x"]), np.nan)
            if sp in rtc:
                mean_rt, _ = model_at_obs(bA, B_A * rt_factor(bA, *rtc[sp]) / to_unit, ob)
                ratio_rt[sp] = geomean(mean_rt / ob["y"])
            for i in range(len(ob["x"])):
                obs_rows.append([c, sp, src, i + 1, ob["x"][i], ob["xl"][i], ob["xu"][i], ob["y"][i], ob["yl"][i],
                                 ob["yu"][i], UNIT[sp], centre[i], mean[i], mean[i] / ob["y"][i],
                                 centre[i] / ob["y"][i], mean_rt[i], mean_rt[i] / ob["y"][i]])

        names = ["relative_distance_km"] + [f"N_{sp}_scaled_m-2" for sp in SPECIES_ORDER]
        columns = [b / 1e3] + [col[sp] for sp in SPECIES_ORDER]
        for sp in EMITTERS:
            names += [f"C_edge_{sp}", f"N_{sp}_scaled_edge_corrected_m-2", f"g_{sp}_s-1", f"B_{sp}_R", f"B_{sp}_kR"]
            columns += [cedge[sp], colc[sp], gval[sp], bright[sp], bright[sp] / 1e3]
        hdr = [f"I3 (3I/ATLAS) case {c}, q-fit run {L.rel(run)}, output {out} ({d['iterations']} iterations, converged)",
               f"relative_distance_km: projected distance from the nucleus (impact parameter b), step {args.step_km:g} "
               f"km, 0 <= b < R = {R / 1e3:.6g} km (domain edge)",
               "N_<SP>_scaled_m-2: column density through the AMPS density (linear in r between the file radii), "
               "line of sight ends at R; for b < r_nuc = "
               f"{r_nuc / 1e3:g} km only the near side (b = 0: nucleus surface to R); m^-2 (1 m^-2 = 1e-4 cm^-2)",
               f"scaling: Q_user = {u['q']:.4e} s^-1, Q_run = {d['q_h2o']:.4e} s^-1, q = {q:.6f}; factors: "
               + "; ".join(f"{sp} x{fac[sp][0]:.6g}" for sp in SPECIES_ORDER),
               "C_edge_<SP>: edge correction N_full/N_truncated (comet_edge_correction.py), log-log interpolated "
               "from the AMPS b grid; b = 0 takes the value at 2.5 km; nan beyond the last AMPS b with a finite "
               "factor (" + ", ".join(f"{sp} {edge_last[sp] / 1e3:.4g} km" for sp in EMITTERS) + "), where the "
               "edge-corrected column and the brightness are nan too. Use b <= 2/3 R = "
               f"{2 * R / 3e3:.4g} km: closer to the domain edge the truncated column drops to 0 at R",
               "B_<SP>_R = g_<SP> x N_<SP>_scaled_edge_corrected x 1e-10 (R); kR = R/1e3; optically thin, no "
               "radiative transfer",
               "g: " + "; ".join(f"{sp}: {summary['cases'][str(c)]['g'][sp]}" for sp in EMITTERS),
               f"user table {S.USER.name} (sha256 {H.sha256(S.USER)[:16]}...)",
               f"written by srcHartley2/i3/tools/{Path(__file__).name}"]
        write_csv(L.out_path(f"columns/data/case{c}_column_brightness_scaled.csv"), hdr, names, columns)
        for loglog in (True, False):
            tag = "loglog" if loglog else "linear"
            plot_columns(c, b, col, colc, loglog, L.out_path(f"columns/plots/case{c}_columns_scaled_{tag}.png"))
            qtxt = (f"Q(H$_2$O) = {u['q']:.3g} s$^{{-1}}$ (run {d['q_h2o']:.3g} s$^{{-1}}$ x {q:.4f})")
            plot_brightness(c, b, bright, bright_rt, gsrc, obs, src, ratio, ratio_rt, qtxt, loglog,
                            L.out_path(f"columns/plots/case{c}_brightness_scaled_{tag}.png"))
        if bright_rt:
            names_rt, cols_rt = ["relative_distance_km"], [b / 1e3]
            for sp in EMITTERS:
                if sp in bright_rt:
                    k_ = UNIT[sp]
                    s_ = 1e3 if k_ == "kR" else 1.0
                    names_rt += [f"C_RT_{sp}", f"B_{sp}_thin_{k_}", f"B_{sp}_RT_{k_}"]
                    cols_rt += [rt_factor(b, *rtc[sp]), bright[sp] / s_, bright_rt[sp] / s_]
            write_csv(L.out_path(f"columns/data/case{c}_brightness_rt.csv"),
                      [f"I3 (3I/ATLAS) case {c}: thin and RT-corrected brightness on the grid of "
                       f"case{c}_column_brightness_scaled.csv",
                       f"Q(H2O): Q_user = {u['q']:.4e} s^-1 (scaled), Q_run = {d['q_h2o']:.4e} s^-1, q = {q:.6f}",
                       "B_<SP>_thin: g x N_scaled x C_edge x 1e-10 (as B_<SP>_R/kR there); C_RT_<SP>: RT correction "
                       f"of {L.rel(rt_path)} (sha256 {H.sha256(rt_path)[:16]}...), {RT_SECTOR}, H: entry H, O: entry "
                       "O_J2 (all O in J = 2), log-log in rho, clamped at the ends, not smoothed; B_<SP>_RT = "
                       "B_<SP>_thin x C_RT_<SP>; nan at b = 0 (C_RT inside the nucleus radius contains the "
                       "occultation by the nucleus, which the one-sided column at b = 0 already counts)",
                       "OH (0,0): optically thin, no RT correction; nan where the edge correction is not defined",
                       f"written by srcHartley2/i3/tools/{Path(__file__).name}"], names_rt, cols_rt)

        summary["cases"][str(c)].update({
            "run": L.rel(run), "output": out, "iterations": d["iterations"], "q_run_s-1": d["q_h2o"],
            "q_user_s-1": u["q"], "q_ratio": q, "nucleus_radius_m": r_nuc, "domain_radius_m": R,
            "n_grid_points": int(b.size), "sources": sorted(sources), "duplicate_radii_removed": ndup,
            "edge_factor_last_b_km": {sp: edge_last[sp] / 1e3 for sp in EMITTERS},
            "observations": {"source": OBS_SOURCE[src], "species": sorted(obs),
                             "model_over_obs_geomean_bin_mean": {sp: ratio[sp] for sp in EMITTERS if sp in ratio},
                             "model_rt_over_obs_geomean_bin_mean": {sp: ratio_rt[sp] for sp in EMITTERS
                                                                    if sp in ratio_rt}},
            "rt_species": sorted(rtc), "rt_notes": notes,
            "factors": {sp: {"factor": fac[sp][0], "reason": fac[sp][1], "source_ancestors": sorted(anc[sp])}
                        for sp in SPECIES_ORDER},
            "profile_files": {sp: {"file": L.rel(files[sp][1]), "sha256": H.sha256(files[sp][1])}
                              for sp in SPECIES_ORDER},
            "brightness_files_sha256": d["sha256"],
            "values_at_km": {f"{km:g}": {**{f"N_{sp}_scaled_m-2": float(col[sp][int(round(km / args.step_km))])
                                            for sp in SPECIES_ORDER},
                                         **{f"B_{sp}_R": float(bright[sp][int(round(km / args.step_km))])
                                            for sp in EMITTERS}}
                             for km in (0.0, 2e3, 2e4, 1e5, 1e6) if int(round(km / args.step_km)) < b.size}})
        print(f"case {c}: q = {q:.4f}; {b.size} distances; column check "
              + ", ".join(f"{sp} max |dev| {checks[c][sp]['max_abs_dev']:.2e} ({checks[c][sp]['status']})"
                          for sp in EMITTERS)
              + f"; model/obs ({src}) " + ", ".join(f"{sp} {ratio[sp]:.3f}" for sp in EMITTERS if sp in ratio)
              + ("; RT " + ", ".join(f"{sp} {ratio_rt[sp]:.3f}" for sp in EMITTERS if sp in ratio_rt)
                 if ratio_rt else ""))

    with open(L.out_path("columns/data/brightness_vs_iuvs_points.csv"), "w") as fo:
        for line in ["MAVEN/IUVS radial brightness profiles vs the scaled thin model (B = g N_scaled C_edge 1e-10 R)",
                     "observations: raster digitizations of figures, not the numerical IUVS measurements; "
                     f"source 'archive': {L.rel(obs_archive_path)} (sha256 {H.sha256(obs_archive_path)[:16]}...), "
                     f"source 'reference': {L.rel(obs_ref_table)} (sha256 {H.sha256(obs_ref_table)[:16]}...)",
                     "selection (fixed before any model/obs value was computed): a case present in the archive file "
                     "takes all its profiles from it; any other case takes OH and H from the reference table",
                     "distances in 1e5 km (bin centre, lower and upper edge); radiance in the unit column (kR for OH "
                     "and H, R for O); blank observed_lower/upper: no vertical bar resolved in the raster",
                     "model_bin_mean: mean of the model over [lower, upper] (model evaluated at the AMPS impact "
                     "parameters, as make_figure4.py); model_at_centre: log-log interpolation at the bin centre",
                     "model_rt_bin_mean: the same for the RT-corrected model (blank where no RT correction applies: "
                     f"OH, and cases without an RT entry for this run); RT file {L.rel(rt_path)}",
                     f"written by srcHartley2/i3/tools/{Path(__file__).name}"]:
            fo.write(f"# {line}\n")
        fo.write("case,species,source,bin,distance_1e5_km,distance_lower_1e5_km,distance_upper_1e5_km,observed,"
                 "observed_lower,observed_upper,unit,model_at_centre,model_bin_mean,model_over_observed_bin_mean,"
                 "model_over_observed_at_centre,model_rt_bin_mean,model_rt_over_observed_bin_mean\n")
        for r in obs_rows:
            fo.write(",".join("" if isinstance(v, float) and not np.isfinite(v) else
                              (f"{v:.6g}" if isinstance(v, (float, np.floating)) else str(v)) for v in r) + "\n")

    status = [v["status"] for cc in checks.values() for v in cc.values()]
    summary["column_check"].update({"result": {s: status.count(s) for s in ("PASS", "FAIL")}, "cases": checks})
    L.out_path("columns/data/column_check_vs_amps.json").write_text(json.dumps(summary["column_check"], indent=1) + "\n")
    summary["rt"]["notes"] = rt_notes
    L.out_path("scaled_columns_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    write_readmes(args, summary)
    print(f"column check vs AMPS: {summary['column_check']['result']}")


def write_readmes(args, summary):
    c0 = summary["cases"]
    fac_lines = "\n".join(f"| {c} | {v['q_run_s-1']:.4e} | {v['q_user_s-1']:.4e} | {v['q_ratio']:.6f} |"
                          for c, v in c0.items())
    common = (f"Made by `srcHartley2/i3/tools/make_scaled_columns.py` (AMPS repository) from the converged q-fit runs "
              f"(`{summary['inputs']['campaign']}`, SA1982_VH) and the user table `{Path(summary['inputs']['user_table']).name}` "
              f"(SHA-256 `{summary['inputs']['user_table_sha256']}`). The run inputs and the method are in "
              f"`srcHartley2/i3/LOG.md` and in the script's docstring; `scaled_columns_summary.json` records every "
              f"input file with its SHA-256.\n\n"
              "Scaling: water products (H2O, OH, H, H2, O; derived from the run's reaction list) x q = Q_user/Q_run; "
              "CO and CO2 have their own source rates and no chemistry in this build: not scaled.\n\n"
              "| Case | Q_run (s^-1) | Q_user (s^-1) | q |\n|---|---|---|---|\n" + fac_lines + "\n\n"
              "Units: SI as in AMPS (m^-3, m^-2); distances in km. 1 m^-3 = 1e-6 cm^-3; 1 m^-2 = 1e-4 cm^-2.\n")
    (L.out_path("density/README.md")).write_text(
        "# Scaled number densities of the I3 q-fit runs\n\n" + common +
        "\n## Files\n\n"
        "- `data/case<N>_density_scaled.csv`: `r_km` (distance from the nucleus centre, the radii of the AMPS radial "
        "output file) and `n_<SP>_scaled_m-3` for H, H2, O, OH, H2O, CO, CO2. The header lines (#) give the run, "
        "output, Q values, factors and the SHA-256 of the source files.\n"
        "- `plots/case<N>_density_scaled_loglog.png` (log r) and `_linear.png` (linear r); the factor of each "
        "species is in the legend.\n\n"
        "The densities are those of the AMPS output, multiplied by the factor; nothing is smoothed or interpolated. "
        "The AMPS file lists the node shared by two AMR blocks twice (equal values); it is listed once here.\n")
    (L.out_path("columns/README.md")).write_text(
        "# Scaled column densities and brightness of the I3 q-fit runs\n\n" + common +
        f"\n## Grid\n\nRelative distance at comet (projected distance from the nucleus, impact parameter b): "
        f"0, {args.step_km:g}, {2 * args.step_km:g}, ... km up to the domain edge (4e6 km, excluded).\n\n"
        "## Column density\n\n"
        "N(b) = integral of n along the line of sight through the AMPS density of the converged output, taken as "
        "linear in r between the radii of the file (integrated analytically). The line of sight ends at the domain "
        "edge. The nucleus (2.5 km) is opaque: for b < 2.5 km (only b = 0 here) only the near side is counted, as in "
        "AMPS; N(0) therefore depends strongly on the innermost shells.\n\n"
        "Check: the same integration at the AMPS impact parameters reproduces the AMPS column of the brightness tables "
        f"(H, OH, O) to {summary['column_check']['criterion']}: result {summary['column_check']['result']} "
        "(`data/column_check_vs_amps.json`).\n\n"
        "## Brightness (OH, H, O)\n\n"
        "B = g x N_scaled x C_edge x 1e-10 R (optically thin; no radiative transfer). C_edge is the edge correction "
        "of `srcHartley2/visualization/comet_edge_correction.py` (atoms removed by the finite domain), interpolated "
        "from the AMPS b grid; beyond the last AMPS b with a finite factor (about 3.7e6 km) C_edge, the "
        "edge-corrected column and the brightness are blank (nan): they are not extrapolated. Use b <= 2/3 R "
        "(2.67e6 km); closer to the domain edge the column inside the domain drops to 0 at R. g: the user g-factors (OH (0,0), H Ly-a; O I 130.4 nm where given: cases 3, 5, 6); "
        "O of cases 1, 2, 4: the AMPS effective O I g of the run (direct + Ly-beta Bowen) at the same b.\n\n"
        "## Files\n\n"
        "- `data/case<N>_column_brightness_scaled.csv`: `relative_distance_km`; `N_<SP>_scaled_m-2` for all seven "
        "species; for OH, H, O: `C_edge_<SP>`, `N_<SP>_scaled_edge_corrected_m-2`, `g_<SP>_s-1`, `B_<SP>_R`, "
        "`B_<SP>_kR`.\n"
        "- `data/brightness_vs_iuvs_points.csv`: every MAVEN/IUVS point with the model (mean over the IUVS bin and "
        "value at the bin centre), the RT-corrected model (bin mean, where it applies) and model/observed.\n"
        "- `data/case<N>_brightness_rt.csv` (cases with an RT correction): C_RT and the thin and RT-corrected "
        "brightness of H and O on the grid.\n"
        "- `data/column_check_vs_amps.json`: the check above.\n"
        "- `plots/case<N>_columns_scaled_{loglog,linear}.png`: all columns (solid: inside the domain; dashed: "
        "edge-corrected OH, H, O).\n"
        "- `plots/case<N>_brightness_scaled_{loglog,linear}.png`: OH, H, O brightness: thin model (solid), "
        "RT-corrected model (dashed, where computed) and MAVEN/IUVS where available; the title gives the scaled "
        "Q(H2O); the linear versions use the x ranges of the archive figures.\n\n"
        "## Radiative-transfer correction\n\n"
        "B_RT = B x C_RT, with C_RT the RT correction of `" + summary["inputs"]["rt_correction"] + "` (azimuthal "
        "average; H Ly-a; O I 130.4 nm with all O in J = 2; `srcHartley2/i3/RT/README.md`), interpolated log-log in "
        "rho and not smoothed (its Monte Carlo noise shows where the curve is steep). It is applied only where the "
        "RT entry was computed from the same density profile with the same Q_user/Q_run: cases " +
        ", ".join(c for c, v in c0.items() if v["rt_species"]) + ". OH (0,0) is optically thin and has no "
        "correction.\n\n"
        "## Comparison with MAVEN/IUVS\n\n"
        "Both observation sets are raster digitizations of figures, not the numerical IUVS measurements. Cases 3 "
        "and 5: H, O and OH from the archive-122326 figures (`srcHartley2/i3/tools/inputs/"
        "iuvs_archive122326_digitized.csv`, the observations of the current Figure 4). Cases 1, 2, 4, 6: OH and H "
        "from the Archive.zip figures (`srcHartley2/visualization/references/i3_brightness_MAVEN/`, the observations "
        "of the q-fit comparison); there is no O I profile for these cases. This rule was fixed before any "
        "model/obs value was computed.\n\n"
        "The model for a point is its mean over the IUVS bin. The panel titles give model/obs, the geometric mean "
        "over the bins of (model bin mean)/observed. No criterion is applied.\n\n"
        "| Case | Source | OH | H | O |\n|---|---|---|---|---|\n" +
        "\n".join(f"| {c} | {v['observations']['source'].split('from the ')[-1]} | " + " | ".join(
            (f"{v['observations']['model_over_obs_geomean_bin_mean'][sp]:.3f}"
             + (f" (RT {v['observations']['model_rt_over_obs_geomean_bin_mean'][sp]:.3f})"
                if sp in v['observations']['model_rt_over_obs_geomean_bin_mean'] else ""))
            if sp in v['observations']['model_over_obs_geomean_bin_mean'] else "no profile"
            for sp in ("OH", "H", "O")) + " |" for c, v in c0.items()) + "\n")


if __name__ == "__main__":
    main()
