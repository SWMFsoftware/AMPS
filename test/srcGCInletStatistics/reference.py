#!/usr/bin/env python3
"""Independent static GCV-18 reference, in the declared AMPS code units."""

import argparse
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
from scipy.special import ndtr


NX, NY, NZ = 16, 8, 8
INV_SQRT2PI = 1 / math.sqrt(2 * math.pi)
FEATURES = ("count", "v", "mu", "v2", "v_mu", "mu_B", "ex", "ez")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass
class Fixture:
    p: dict
    case: str
    centre_record: dict = None

    def __post_init__(self):
        p = self.p
        require(p["schema"] == "gcv18-static-v1", "unsupported input schema")
        require(p["count_law"] == "Poisson", "this engine supports the Poisson count law")
        self.h, self.m, self.q = (p[k] for k in ("h", "m", "q"))
        self.B0, self.ey = (p[k] for k in ("B0", "Ey"))
        self.n = p["upstream_density"]
        self.dt, self.w = (p[k] for k in ("dt", "represented_weight"))
        self.tpar, self.tperp = (p[k] for k in ("temperature_parallel", "temperature_perpendicular"))
        self.Q = p["maximum_torsion_defect"]
        self.ns = p["seeds_per_ensemble"]
        require(type(self.ns) is int and self.ns >= 8, "at least eight seeds are required")
        require(all(math.isfinite(x) and x > 0 for x in (
            self.h, self.m, -self.q, self.B0, self.ey, self.n, self.dt, self.w,
            self.tpar, self.tperp, self.Q, 1 - self.Q,
        )), "invalid dimensional parameters for the static electron fixture")
        self.bulk = np.asarray(p["upstream_bulk"], dtype=float)
        require(self.bulk.shape == (3,) and np.all(np.isfinite(self.bulk)), "invalid reservoir bulk velocity")
        a = math.radians(p["alpha_degrees"])
        require(0 < a < math.pi / 2 and self.case in ("a", "a-prime"), "invalid obliquity or case")
        self.b_x, self.b_z0 = self.B0 * math.sin(a), self.B0 * math.cos(a)
        self.vt = math.sqrt(self.tpar / self.m)
        self.lx, self.ly, self.lz = (n * self.h for n in (NX, NY, NZ))
        self.mu_cap = self.tperp / self.B0 * p["mu_cap_Tperp_over_B0"]
        require(math.isfinite(self.mu_cap) and self.mu_cap > 0, "invalid moment cap")
        self.slabs = np.asarray(p["slab_edges_h"]) * self.h
        require(self.slabs[0] == 0 and self.slabs[-1] == self.lx and np.all(np.diff(self.slabs) > 0),
                "slab bins must partition the x domain")
        slab_steps, plane_steps = p["slab_steps"], p["plane_window_steps"]
        require(slab_steps and all(type(j) is int and j > 0 for j in slab_steps)
                and len(set(slab_steps)) == len(slab_steps) and len(plane_steps) == 2
                and all(type(j) is int and j >= 0 for j in plane_steps) and plane_steps[0] < plane_steps[1],
                "sampling clocks must be declared on distinct step boundaries")
        self.plane_x = p["plane_x_h"] * self.h
        require(0 < self.plane_x < self.lx, "plane must be within the x domain")
        self.final_step = max(*slab_steps, *plane_steps)
        self.final_time = self.final_step * self.dt
        self.v_edges = np.asarray(p["conditional_v_edges_vt"]) * self.vt
        require(np.all(np.diff(self.v_edges) > 0), "conditional velocity bins must be ordered")
        self.L = self.length_for_drift_margin() if self.case == "a-prime" else math.inf
        self.slope = self.b_z0 / self.L
        # The future linked fixture writes the actual raw centre values.
        # The development input predicts them from its declared field.
        self.expected_centres = self.b_z0 + self.slope * self.h * (np.arange(NY) + 0.5)
        self.centres = self.expected_centres.copy()
        points = [0, self.h, 7 * self.h, self.ly]
        if self.slope > 0:
            # In the lower strip write B_z=c+g*y^2/(2h); the derivative
            # of kappa is zero when B_x^2-5*B_z^2+6*c*B_z=0.
            c = self.b_z0 + self.slope * self.h / 2
            z = (3 * c + math.hypot(3 * c, math.sqrt(5) * self.b_x)) / 5
            y = math.sqrt(2 * self.h * max(0.0, z - c) / self.slope)
            if 0 < y < self.h:
                points.append(y)
        self.kappa_y = max(points, key=lambda y: self.field(y)[4])
        self.kappa = float(self.field(self.kappa_y)[4])
        self.kappa_bound = self.kappa
        if self.centre_record is not None:
            self.read_centres(self.centre_record)
            # S2 positive weights give |delta B_z| <= delta, and the
            # sum of absolute derivative weights is at most 2/h.
            delta = float(np.max(np.abs(self.centres-self.expected_centres)))
            B_lower = self.B0-delta
            self.kappa_bound = self.kappa*(self.B0/B_lower)**3 + 2*self.b_x*delta/(self.h*B_lower**3)
        self.support = self.Q * abs(self.q) / (self.m * self.kappa) if self.kappa else math.inf
        # Retain explicitly the machine headroom at the inclusive D32 edge.
        support_guard = (self.Q*abs(self.q)/(self.m*self.kappa_bound) if self.kappa_bound else math.inf)
        support_guard *= 1 - 32*np.finfo(float).eps
        self.v_max = min(self.vt * p["parallel_speed_window_vt"], support_guard)
        require(0 < self.v_max <= self.support and np.isfinite(self.v_max), "empty or invalid velocity window")
        require(np.all(np.abs(self.v_edges) < self.v_max), "conditional velocity edge is outside the window")

    def read_centres(self, record):
        """Read a checked producer centre row and retain its actual samples."""
        require(record["case"] == self.case and record["units"] == self.p["units"], "centre record fixture mismatch")
        bx, by, bz = np.array(record["B_centres"], dtype=float).T
        require(bz.shape == (NY,) and np.all(np.isfinite([bx, by, bz])), "missing or corrupt centre row")
        scale = max(self.B0, float(np.max(np.abs(self.expected_centres))))
        eps = 32*np.finfo(float).eps*scale
        require(np.max(np.abs(bx-self.b_x)) <= eps and np.max(np.abs(by)) <= eps and
                np.max(np.abs(bz-self.expected_centres)) <= eps, "centre values do not match the declared field")
        self.centres = bz

    def check_linked_gather(self):
        if self.centre_record is None:
            return None
        gather = np.asarray(self.centre_record["folded_gather_y_bz_dybz"], dtype=float)
        strip = self.h*np.array([0, 0.25, 0.5, 0.75, 1])
        expected_y = np.sort(np.r_[strip, 4*self.h, self.ly-strip])
        require(gather.shape == (expected_y.size, 3) and np.all(np.isfinite(gather)), "incomplete folded gather check")
        gather = gather[np.argsort(gather[:, 0])]
        y, bz, derivative = gather.T
        require(np.max(np.abs(y-expected_y)) <= 32*np.finfo(float).eps*self.ly, "folded gather locations do not match")
        B, _, b_z, dy_b, _ = self.field(y)
        errors = np.array([np.max(np.abs(B*b_z-bz)), np.max(np.abs(dy_b/b_z-derivative))])
        scale = max(self.B0, float(np.max(np.abs(self.centres))))
        require(np.all(errors <= 64*np.finfo(float).eps*scale*np.array([1, 1/self.h])),
                "linked field check disagrees with independent S2/D25 reconstruction")
        return errors.tolist()

    def drift_ratio(self, y, length):
        bz = self.b_z0 * (1 + y / length)
        return 3 * self.tperp * bz * (self.b_z0 / length) / (abs(self.q) * self.ey * (self.b_x**2 + bz**2))

    def length_for_drift_margin(self):
        # At fixed L the function of y is maximal at B_z=B_x. Thus the
        # minimum on [h,7h] is attained at an endpoint. At fixed y it
        # decreases monotonically with L. Solve for the binding endpoint.
        p = self.p
        target = p["drift_ratio_minimum"] + p["drift_ratio_margin"]
        y0, y1 = self.h, 7 * self.h
        require(0 < p["drift_ratio_minimum"] < target < 3 * self.tperp / (abs(self.q) * self.ey * y1),
                "declared whole-interior drift and margin are unattainable")
        lo, hi = 0.0, self.h
        while min(self.drift_ratio(y0, hi), self.drift_ratio(y1, hi)) >= target:
            hi *= 2
        for _ in range(70):
            mid = (lo + hi) / 2
            if min(self.drift_ratio(y0, mid), self.drift_ratio(y1, mid)) >= target:
                lo = mid
            else:
                hi = mid
        return lo

    def field(self, y, unfolded=False):
        """Return |B|, b_x, b_z, d_y|B|, (b dot curl b)/|B|. Rebuild S2/D25."""
        ys = np.asarray(y)
        if unfolded:
            z, dz = self.b_z0 + self.slope * ys, np.full_like(ys, self.slope, dtype=float)
        else:
            # Integrate out the constant x/z centre rows. The 1-D D25
            # self-fold maps each missing physical neighbour to the boundary cell.
            j = np.arange(-1, NY + 1)
            centre_idx = np.clip(j, 0, NY - 1)
            distance = ys[..., None] / self.h - (j + 0.5)
            a = np.abs(distance)
            w = np.where(a <= 0.5, 0.75 - distance**2, 0.5 * np.maximum(0, 1.5 - a)**2)
            dw = np.where(a <= 0.5, -2 * distance, -np.sign(distance) * np.maximum(0, 1.5 - a))
            z = w @ self.centres[centre_idx]
            dz = (dw @ (self.centres[centre_idx] - self.centres[0])) / self.h
        B = np.hypot(self.b_x, z)
        bx, bz = self.b_x / B, z / B
        return B, bx, bz, bz * dz, bx * dz / B**2

    def characteristic(self, y, v, mu, additive=False, unfolded=False):
        """Return x,z speeds with B* parallel to b, and the phase measure."""
        B, bx, bz, grad, kappa = self.field(y, unfolded=unfolded)
        bstar = B * (1 + self.m / self.q * v * kappa)
        require(np.all(bstar > 0), "nonpositive B*parallel in reference characteristic")
        drift = (self.ey - mu * grad / self.q) / (B if additive else bstar)
        return bx * v + bz * drift, bz * v - bx * drift, bstar

    def phase_measure(self, y, v):
        B, _, _, _, kappa = self.field(y)
        return B * (1 + self.m / self.q * v * kappa)

    def measure_ratio(self, y_enter, v_enter, y_here, v_here):
        return self.phase_measure(y_here, v_here) / self.phase_measure(y_enter, v_enter)


def fixture_from_reference(p, case, prepared):
    """Reproduce the exact geometry/window used for quadrature."""
    f = Fixture(p, case)
    bz = np.asarray(prepared.get("used_bz_centres", f.expected_centres), dtype=float)
    scale = max(f.B0, np.max(np.abs(f.expected_centres)))
    require(bz.shape == (NY,) and np.all(np.isfinite(bz)) and
            np.max(np.abs(bz-f.expected_centres)) <= 32*np.finfo(float).eps*scale,
            "reference used incompatible centre values")
    lo, hi = prepared["v_window"]
    require(lo == -hi and 0 < hi <= f.v_max*(1+64*np.finfo(float).eps) and prepared["mu_max"] == f.mu_cap,
            "reference used incompatible sampling window")
    f.centres = bz
    f.v_max = hi
    if prepared["d32_support"] is not None:
        f.support = prepared["d32_support"][1]
    return f


def geometry_report(f):
    eps = np.finfo(float).eps
    max_rho = math.sqrt(2*f.m*f.mu_cap/f.B0)/abs(f.q)
    omega0 = abs(f.q)*f.B0/f.m
    c_sim = f.p.get("c_sim")
    if c_sim is not None:
        require(math.isfinite(c_sim) and c_sim > 0, "invalid reduced light speed")
    return {
        "L": None if f.slope == 0 else f.L, "h": f.h, "kappa_max": f.kappa, "kappa_y": f.kappa_y, "kappa_bound_including_centre_residual": f.kappa_bound,
        "d32_support": None if math.isinf(f.support) else [-f.support, f.support],
        "v_window": [-f.v_max, f.v_max], "mu_max": f.mu_cap,
        "expected_bz_centres": f.expected_centres.tolist(), "used_bz_centres": f.centres.tolist(),
        "ordering": {"thermal_rho_per_cell_parallel_vt_over_Omega_h": f.vt/(omega0*f.h),
                     "thermal_rho_per_cell_perpendicular": math.sqrt(f.tperp/f.m)/(omega0*f.h),
                     "marker_rho_per_cell_upper": max_rho/f.h,
                     "epsilon_grad_upper": max_rho*f.slope/f.B0,
                     "curvature_zero": True, "constant_E_and_zero_parallel_E": True,
                     "E_over_c_sim_B_upper": None if c_sim is None else f.ey/(c_sim*f.B0),
                     "maximum_parallel_thermal_speed_over_c_sim": None if c_sim is None else f.v_max/c_sim,
                     "maximum_perpendicular_thermal_speed_over_c_sim": None if c_sim is None else
                            math.sqrt(2*f.mu_cap*math.hypot(f.b_x,f.b_z0+f.slope*f.ly)/f.m)/c_sim,
                     "omega0_dt": omega0*f.dt,
                     "min_interior_drift_ratio": 0 if f.slope == 0 else min(f.drift_ratio(f.h,f.L), f.drift_ratio(7*f.h,f.L)),
                     "declared_D3_bounds_met": None if c_sim is None else bool(max_rho/f.h <= 0.4+eps
                                      and max_rho*f.slope/f.B0 <= 0.1+eps and f.ey/(c_sim*f.B0) < 1)},
    }


def residence_duration(vx, vz, x0, x1, time, lz):
    """Integrate P(z survives | age) over the ages in the stated x slab."""
    vx_positive = np.where(vx > 0, vx, 1)
    lo = x0 / vx_positive
    hi = np.minimum(time, x1 / vx_positive)
    z_rate = np.abs(vz) / lz
    hi = np.minimum(hi, np.divide(1.0, z_rate, where=z_rate > 0, out=np.full_like(z_rate, np.inf)))
    span = np.maximum(0, hi - lo)
    return np.where(vx > 0, span * np.maximum(0, 1 - 0.5 * z_rate * (hi + lo)), 0)


def plane_duration(vx, vz, x, time, lz):
    travel = x / np.where(vx > 0, vx, 1)
    return np.where(vx > 0, np.maximum(0, time - travel) * np.maximum(0, 1 - np.abs(vz) * travel / lz), 0)


@dataclass
class Group:
    name: str
    kind: str
    values: tuple


def groups(f):
    result = [Group("attempt", "attempt", ()), Group("immediate_exit", "immediate", ()),
              Group("accepted", "accepted", ()), Group("later_exit", "later", ())]
    result.extend(Group(f"conditional_v_{i}", "conditional", (lo, hi))
                  for i, (lo, hi) in enumerate(zip(f.v_edges[:-1], f.v_edges[1:])))
    for step in f.p["slab_steps"]:
        result.extend(Group(f"slab_{step}_{i}", "slab", (lo, hi, step * f.dt))
                      for i, (lo, hi) in enumerate(zip(f.slabs[:-1], f.slabs[1:])))
    start, stop = (s * f.dt for s in f.p["plane_window_steps"])
    result.append(Group("plane", "plane", (f.plane_x, start, stop)))
    return result


def duration(f, group, v, vx, vz, ratio, no_exits=False):
    t = f.final_time
    if group.kind == "attempt":
        return t
    if group.kind == "conditional":
        lo, hi = group.values
        return t * ((lo <= v) & (v < hi))
    z = np.zeros_like(vz) if no_exits else vz
    if group.kind == "slab":
        x0, x1, at = group.values
        return residence_duration(vx, z, x0, x1, at, f.lz) * ratio
    if group.kind == "plane":
        x, start, stop = group.values
        return plane_duration(vx, z, x, stop, f.lz) - plane_duration(vx, z, x, start, f.lz)
    accepted = f.final_step * residence_duration(vx, z, 0, f.lx, f.dt, f.lz)
    if group.kind == "accepted":
        return accepted
    if group.kind == "immediate":
        return t - accepted
    if group.kind == "later":
        return np.maximum(0, accepted - residence_duration(vx, z, 0, f.lx, t, f.lz))
    raise ValueError(f"unknown group {group.kind}")


def integrate(f, order, fault="truth"):
    """Integrate compound Poisson first and raw second per-marker moments."""
    gn, gw = leggauss(order)
    mn, mw = leggauss(max(8, min(order, 16)))
    yn, yw = leggauss(max(6, min(order // 2, 24)))
    bins = groups(f)
    moments = np.zeros((len(bins), len(FEATURES)))
    covariance = np.zeros((len(bins), len(FEATURES), len(FEATURES)))
    element_rates = np.zeros(NY)
    # Split at conditional bins and thermal-width v intervals. Further split
    # the moment integration where speed/exit geometry changes branch.
    vcuts = np.unique(np.clip(np.r_[f.v_edges, f.vt * np.arange(-12, 13), -f.v_max, f.v_max], -f.v_max, f.v_max))
    lines = geometry_lines(f, bins)
    for y_cell in range(1 if f.slope == 0 else NY):
        if f.slope == 0:
            y_local, y_weight = [f.h / 2], [f.h]
        else:
            y_local, y_weight = rule(yn, yw, y_cell * f.h, (y_cell + 1) * f.h)
        for y, wy in zip(y_local, y_weight):
            B, bx, bz, grad, kappa = f.field(y, unfolded=fault == "unfolded")
            cuts = velocity_cuts(f, lines, vcuts, B, bx, bz, grad, 0 if fault == "additive" else f.m/f.q*kappa)
            vnodes, vweights = rule(gn, gw, cuts[:-1], cuts[1:])
            v, wv = vnodes.ravel(), vweights.ravel()
            mean = f.bulk[0] * bx + f.bulk[2] * bz
            normalized_v = (v - mean) / f.vt
            pdf_v = INV_SQRT2PI / f.vt * np.exp(-0.5 * normalized_v**2)
            vx0, vz0, _ = f.characteristic(y, v, 0, additive=fault == "additive", unfolded=fault == "unfolded")
            vx1, vz1, _ = f.characteristic(y, v, f.mu_cap, additive=fault == "additive", unfolded=fault == "unfolded")
            pdf_mu_scale = (f.B0 if fault == "mu_B0" else B) / f.tperp * f.mu_cap
            cuts = mu_cuts(lines, vx0, vx1, vz0, vz1, pdf_mu_scale)
            j, k = np.nonzero(cuts[:, 1:] > cuts[:, :-1])
            u, wu = rule(mn, mw, cuts[j, k], cuts[j, k + 1])
            mu = f.mu_cap * u
            pdf_mu = pdf_mu_scale * np.exp(-pdf_mu_scale * u)
            vv = np.broadcast_to(v[j, None], mu.shape)
            vx = interp(vx0[j], vx1[j], u)
            vz = interp(vz0[j], vz1[j], u)
            flux = np.maximum(0, vx)
            if fault == "parallel_weight":
                flux = np.where(vx > 0, np.abs(vv), 0)
            measure_ratio = f.measure_ratio(y, vv, y, vv)
            dmeasure = wy * (wv[j] * pdf_v[j])[:, None] * wu * pdf_mu * flux * f.n * f.lz / f.w
            element_rates[y_cell] += np.sum(dmeasure) / NZ
            feat = np.stack((np.ones_like(mu), vv, mu, vv**2, vv*mu, mu*B,
                             np.full_like(mu, f.ey*bz/B), np.full_like(mu, -f.ey*bx/B)), axis=-1)
            flat = feat.reshape((-1, len(FEATURES)))
            for i, group in enumerate(bins):
                value = duration(f, group, vv, vx, vz, measure_ratio, no_exits=fault == "no_exits")
                weight = (dmeasure * value).ravel()
                moments[i] += np.einsum("i,ij->j", weight, flat)
                covariance[i] += flat.T @ (weight[:, None] * flat)
    if f.slope == 0:
        moments *= NY
        covariance *= NY
        element_rates[:] = element_rates[0]
    return moments, covariance, element_rates


def interp(a, b, u):
    return a[:, None] + (b - a)[:, None] * u


def rule(gn, gw, a, b):
    a, b = np.asarray(a), np.asarray(b)
    half = (b - a)[..., None] / 2
    return a[..., None] + half * (1 + gn), half * gw


def geometry_lines(f, bins):
    # Each line identifies a branch transition k.x*V_x+k.z*V_z = c.
    lines = {(1, 0, 0), (0, 1, 0)}
    xt = {(f.lx, f.dt), (f.lx, f.final_time)}
    for group in bins:
        if group.kind == "slab":
            x0, x1, t = group.values
            xt.update(((x0, t), (x1, t)))
        elif group.kind == "plane":
            x, start, stop = group.values
            xt.update(((x, start), (x, stop)))
    for x, t in xt:
        if t:
            lines.add((1, 0, x/t))
    for t in {t for _, t in xt if t}:
        for sign in (-1, 1):
            lines.add((0, 1, sign*f.lz/t))
    for x in {x for x, _ in xt if x}:
        for sign in (-1, 1):
            lines.add((-sign*f.lz, x, 0))
    return sorted(lines)


def velocity_cuts(f, lines, base_cuts, B, bx, bz, grad, torsion):
    # For a fixed mu, the numerator on a branch is a quadratic in v.
    # Split at the roots on both moment-window edges. Uniform-field
    # branches are integrated exactly to the accuracy of the smooth rule.
    cuts = list(base_cuts)
    for kx, kz, threshold in lines:
        d = kx*bx+kz*bz
        a, b = d*torsion, d-threshold*torsion
        for mu in (0, f.mu_cap):
            c = (kx*bz-kz*bx)*(f.ey-mu*grad/f.q)/B-threshold
            if a == 0:
                if b:
                    cuts.append(-c/b)
                continue
            discriminant = b*b-4*a*c
            if discriminant >= 0:
                u = -0.5*(b+math.copysign(math.sqrt(discriminant), b))
                if u:
                    cuts.extend((u/a, c/u))
                else:
                    cuts.append(-b/(2*a))
    return np.unique(np.clip(cuts, -f.v_max, f.v_max))


def mu_cuts(lines, vx0, vx1, vz0, vz1, depth):
    # At fixed v the speed components are affine in u=mu/mu_cap.
    cuts = [np.full_like(vx0, k/depth) for k in (0, 1, 4, 12, 24) if k < depth]
    cuts.append(np.ones_like(vx0))
    for kx, kz, c in lines:
        lo, hi = kx*vx0+kz*vz0-c, kx*vx1+kz*vz1-c
        delta = hi-lo
        roots = np.divide(-lo, delta, where=delta != 0, out=np.zeros_like(lo))
        cuts.append(np.clip(roots, 0, 1))
    return np.sort(np.stack(cuts, axis=1), axis=1)


@dataclass
class Observable:
    name: str
    group_index: int
    stat_class: str
    form: str
    feature: int
    physical_scale: float = 1.0

    def value(self, m):
        n, v_sum = m[..., 0], m[..., 1]
        if self.form == "ratio":
            value = safe_ratio(m[..., self.feature], n)
        elif self.form == "pressure":
            value = m[..., 3] - safe_ratio(v_sum**2, n)
        else:
            value = m[..., self.feature]
        return value * self.physical_scale

    def derivative(self, m):
        d = np.zeros(len(FEATURES))
        if self.form == "ratio":
            require(m[0] > 0, f"empty reference support for {self.name}")
            d[0], d[self.feature] = -m[self.feature] / m[0]**2, 1 / m[0]
        elif self.form == "pressure":
            require(m[0] > 0, f"empty reference support for {self.name}")
            average = m[1] / m[0]
            d[0], d[1], d[3] = average**2, -2*average, 1
        else:
            d[self.feature] = 1
        return d * self.physical_scale


def safe_ratio(a, b):
    # The statistic is defined as zero in an empty observed bin. Class-C
    # reference draws use the same definition and retain its probability.
    return np.divide(a, b, where=b > 0, out=np.zeros_like(a, dtype=float))


def observables(f):
    out = []
    for i, g in enumerate(groups(f)):
        def add(label, cl, form, feature, scale=1.0):
            out.append(Observable(f"{g.name}.{label}", i, cl, form, FEATURES.index(feature), scale))
        if g.kind in ("attempt", "immediate", "accepted", "later"):
            add("count", "B", "sum", "count")
        if g.kind == "attempt":
            for key in ("v", "mu", "v2", "v_mu"):
                add(f"{key}_sum", "A", "sum", key)
        if g.kind == "conditional":
            add("mu_mean", "C", "ratio", "mu")
        if g.kind == "slab":
            volume = (g.values[1] - g.values[0]) * f.ly * f.lz
            volume_weight = f.w / (f.ns * volume)
            add("density", "A", "sum", "count", volume_weight)
            add("v_mean", "C", "ratio", "v")
            if f.slope > 0:
                add("exb_x_mean", "C", "ratio", "ex")
                add("exb_z_mean", "C", "ratio", "ez")
            add("p_parallel", "C", "pressure", "v2", volume_weight * f.m)
            add("p_perp", "A", "sum", "mu_B", volume_weight)
        if g.kind == "plane":
            _, start, stop = g.values
            add("flux", "A", "sum", "count", f.w / (f.ns * (stop-start) * f.ly * f.lz))
    return out


def absolute_normal_moment(k, cutoff):
    if cutoff == math.inf:
        return 0.0
    radius_density = 2 * INV_SQRT2PI * math.exp(-cutoff**2 / 2)
    if k == 0:
        return 2 * ndtr(-cutoff)
    if k == 1:
        return radius_density
    return cutoff**(k - 1) * radius_density + (k - 1) * absolute_normal_moment(k - 2, cutoff)


def omitted_feature_bound(f):
    """Positive bound on the total omitted S\\W contribution per ensemble."""
    mean = np.linalg.norm(f.bulk)  # bounds |u dot b| along the entire inlet
    cut = max(0.0, (f.v_max - mean) / f.vt)
    normal_mom = lambda k, c: sum(math.comb(k, j) * mean**(k - j) * f.vt**j * absolute_normal_moment(j, c)
                                  for j in range(k + 1))
    all_v = [normal_mom(k, 0) for k in range(4)]
    if math.isinf(f.support):
        tail_v = [normal_mom(k, cut) for k in range(4)]
    else:
        # Count both finite strips between W and D32 and bound their pdf.
        tail_v = [2 * (f.support-f.v_max) * f.support**k * INV_SQRT2PI / f.vt * math.exp(-cut**2 / 2)
                  for k in range(4)]
    B_min = f.B0
    B_max = math.hypot(f.b_x, f.b_z0 + f.slope*f.ly)
    scale = f.tperp / B_min
    tail_x = f.mu_cap / scale
    all_mu = [math.factorial(k) * scale**k for k in range(3)]
    tail_mu = [all_mu[k] * math.exp(-tail_x) * sum(tail_x**j / math.factorial(j) for j in range(k+1))
               for k in range(3)]
    vmax_e = f.ey / B_min
    e_coefficient = vmax_e / (1 - f.Q)
    mu_coefficient = f.slope / (abs(f.q) * B_min * (1 - f.Q))

    def missing(v, mu):
        return tail_v[v] * all_mu[mu] + all_v[v] * tail_mu[mu]

    def flux(v, mu):
        return missing(v+1, mu) + e_coefficient*missing(v, mu) + mu_coefficient*missing(v, mu+1)

    # Residence, timed plane and all exit subsets count each attempt at
    # most once. Using the entire inlet/time for every bin is conservative.
    prefactor = f.final_time * f.ns * f.n * f.ly * f.lz / f.w
    return prefactor * np.array([flux(0, 0), flux(1, 0), flux(0, 1), flux(2, 0), flux(1, 1),
                                B_max*flux(0, 1), vmax_e*flux(0, 0), vmax_e*flux(0, 0)])


def score_inputs(observable, m, c, tail, f):
    d = observable.derivative(m)
    mean = float(observable.value(m))
    sigma = math.sqrt(max(0, d @ c @ d))
    require(sigma > 0, f"degenerate stochastic observable {observable.name}")
    if observable.form == "ratio":
        tail_shift = (tail[observable.feature] + abs(mean)*tail[0]) / m[0]
    elif observable.form == "pressure":
        # p_parallel = min_a sum m(v-a)^2, a in the physical support.
        # Bound the increase using the optimum for the retained window.
        centre = m[1] / m[0]
        tail_shift = observable.physical_scale * (tail[3] + 2*abs(centre)*tail[1] + centre**2*tail[0])
    else:
        tail_shift = float(np.abs(d) @ tail)
    bounds = (1, f.v_max, f.mu_cap, f.v_max**2, f.v_max*f.mu_cap,
              f.mu_cap*math.hypot(f.b_x, f.b_z0 + f.slope*f.ly), f.ey/f.B0, f.ey/f.B0)
    return {"name": observable.name, "class": observable.stat_class, "mean": mean,
            "sigma": sigma, "omitted_support_bound": tail_shift,
            "contribution_bound": abs(observable.physical_scale) * bounds[observable.feature]
            if observable.stat_class == "A" else None}


def development_references(p, order_override=None, centres=None):
    fixtures = [Fixture(p, case, None if centres is None else centres[case]) for case in ("a", "a-prime")]
    out = {}
    orders = order_override or p["quadrature_orders"]
    require(len(orders) >= 3 and all(type(i) is int and i > 1 for i in orders)
            and np.all(np.diff(orders) > 0), "three or more increasing quadrature orders are required")
    for f in fixtures:
        linked_gather_errors = f.check_linked_gather()
        results = [integrate(f, order) for order in orders]
        m, cov, rates = results[-1]
        tail = omitted_feature_bound(f)
        rows = []
        for o in observables(f):
            j = o.group_index
            row = score_inputs(o, m[j]*f.ns, cov[j]*f.ns, tail, f)
            estimates = [score_inputs(o, u[j] * f.ns, v[j] * f.ns, tail, f) for u, v, _ in results]
            comparison = [abs(row["mean"] - candidate["mean"]) for candidate in estimates[-3:-1]]
            sigma_comparison = [abs(row["sigma"] - candidate["sigma"]) for candidate in estimates[-3:-1]]
            row["quadrature_estimate"] = max(comparison)
            row["quadrature_estimate_sigma_fraction"] = max(comparison) / row["sigma"]
            row["sigma_quadrature_relative_change"] = max(sigma_comparison) / row["sigma"]
            rows.append(row)
        excluded = None
        if math.isfinite(f.support):
            yn, yw = leggauss(orders[-1])
            y, w = rule(yn, yw, np.arange(NY)*f.h, (np.arange(NY)+1)*f.h)
            _, bx, bz, _, _ = f.field(y)
            mean = f.bulk[0]*bx + f.bulk[2]*bz
            lower = ndtr((-f.support - mean) / f.vt)
            upper = ndtr((mean - f.support) / f.vt)
            excluded = {"negative": float(np.sum(w*lower)/f.ly), "positive": float(np.sum(w*upper)/f.ly)}
        threshold = p["integration_sigma_budget_fraction"]
        budget = p["omitted_sigma_budget_fraction"]
        out[f.case] = {
            **geometry_report(f), "excluded_fraction_by_side": excluded,
            "linked_gather_error_bz_dybz": linked_gather_errors, "attempt_element_rates_by_y": rates.tolist(),
            "attempt_plane_average_flux": float(np.sum(rates)*NZ*f.w/(f.ly*f.lz)),
            "refinement_orders": orders,
            "quadrature_error_status": "estimated",
            "quadrature_error_assessment": "max change versus previous two orders, not a certified enclosure",
            "development_error_budgets_met": all(r["quadrature_estimate_sigma_fraction"] <= threshold
                                                   and r["omitted_support_bound"]/r["sigma"] <= budget for r in rows),
            "groups": [g.name for g in groups(f)], "features": FEATURES,
            "mean_per_seed": m.tolist(), "covariance_per_seed": cov.tolist(), "observables": rows,
        }
    return out


def self_check(p):
    f = Fixture(p, "a")
    result = {}
    m, _, rates = integrate(f, 32)
    B, bx, bz, _, _ = f.field(f.h/2)
    mu_mass = -math.expm1(-B*f.mu_cap/f.tperp)
    upar = f.bulk[0]*bx + f.bulk[2]*bz
    vx_mean = bx*upar + f.ey*bz/B
    vx_std = bx*f.vt
    lo = (max(-f.v_max, -f.ey*bz/(B*bx))-upar)/f.vt
    hi = (f.v_max-upar)/f.vt
    expected_rate = f.n*mu_mass*(vx_mean*(ndtr(hi)-ndtr(lo)) + vx_std*INV_SQRT2PI*(math.exp(-lo**2/2)-math.exp(-hi**2/2)))
    observed_rate = np.sum(rates)*NZ*f.w/(f.ly*f.lz)
    require(abs(observed_rate-expected_rate) < 2e-13*max(1, abs(expected_rate)), "uniform closed-form flux disagrees")
    require(abs(m[0, 0] - m[1, 0] - m[2, 0]) < 2e-13*m[0, 0], "attempt ledger does not close")
    result["uniform_flux"] = {"quadrature": float(observed_rate), "independent_closed_form": float(expected_rate)}
    result["transverse_survival"] = [float(plane_duration(np.array(1.), np.array(1.), x, x+1, 8)) for x in (4, 8)]
    require(result["transverse_survival"] == [0.5, 0.0], "incorrect transverse loss")
    speed = np.array([1.0, 2.0])
    weights = speed * residence_duration(speed, np.zeros(2), 0, 1, 2, 8) * f.measure_ratio(f.h, speed, f.h, speed)
    result["two_strip_resident"] = float(np.average(speed, weights=weights))
    require(result["two_strip_resident"] == 1.5, "crossing speed counted twice in resident reference")

    f = Fixture(p, "a-prime")
    y = np.r_[np.array([0, 0.25, 0.5, 0.75, 1])*f.h, 4*f.h, f.ly-np.array([0, 0.25, 0.5, 0.75, 1])*f.h]
    B, _, bz, grad, _ = f.field(y)
    s = np.minimum(y, f.ly-y)
    offset = np.where(y <= f.ly/2, 1, -1)*f.slope*f.h/2*np.maximum(0, 1-s/f.h)**2
    expected_bz, expected_dz = f.b_z0 + f.slope*y + offset, f.slope*np.minimum(1, s/f.h)
    err_bz, err_dz = np.max(np.abs(B*bz-expected_bz)), np.max(np.abs(grad/bz-expected_dz))
    require(err_bz <= 8*np.spacing(np.max(expected_bz)) and err_dz <= 16*np.spacing(f.slope),
            "S2 fold disagrees with the exact strip formula")
    k_grid = np.max(f.field(np.linspace(0, f.ly, 10001))[4])
    require(k_grid <= f.kappa*(1+32*np.finfo(float).eps), "closed-form maximum does not bound folded face")
    result["fold"] = {"field_max_abs_error": float(err_bz), "slope_max_abs_error": float(err_dz),
                      "kappa_grid_max": float(k_grid), "kappa_max": f.kappa, "kappa_y": f.kappa_y,
                      "geometry_check_points": np.column_stack((y, B*bz, grad/bz)).tolist()}
    result["phase_measure"] = phase_measure_self_check(f)
    return result


def phase_measure_self_check(f):
    """Development (a-double-prime) control for the same measure routine."""
    # An explicit E_z creates transverse y motion and parallel
    # acceleration. Integrate the flow map independently of B* ratios.
    initial = np.array([2*f.h, 0.5*f.vt])
    Ez = 0.05*f.B0*f.vt
    duration_time = 20*f.m/(abs(f.q)*f.B0)

    def flow(initial_state, ez):
        def rhs(_, state):
            y, v = state
            B, bx, bz, _, kappa = f.field(y)
            return [ez*bx/(B*(1+f.m/f.q*v*kappa)), f.q/f.m*ez*bz]
        output = solve_ivp(rhs, (0, duration_time), initial_state, method="DOP853", rtol=2e-13, atol=1e-14)
        require(output.success and np.all((f.h < output.y[0]) & (output.y[0] < 7*f.h)), "measure-control path left interior")
        return output.y[:, -1]

    terminal = flow(initial, Ez)
    det = []
    for refinement in (1e-3, 5e-4, 2.5e-4):
        displacement = np.diag([f.h, f.vt])*refinement
        jacobian = np.column_stack([(flow(initial+dx, Ez)-flow(initial-dx, Ez))/(2*dv)
                                   for dx, dv in zip(displacement, np.diag(displacement))])
        det.append(float(np.linalg.det(jacobian)))
    m = float(f.measure_ratio(*initial, *terminal))
    product = m*det[-1]
    # This is a development sanity limit and FD refinement check. The
    # final test requires an independently budgeted numerical enclosure.
    require(abs(product-1) < 1e-6 and abs(det[-1]-det[-2]) < abs(det[-2]-det[-3]), "phase-measure refinement control failed")
    require(min(abs(det[-1]-1), abs(det[-1]**2-1)) >= 1e-4, "phase measure control is insensitive")
    require(f.measure_ratio(*initial, *flow(initial, 0)) == 1, "static characteristic changes phase measure")
    return {"flow_determinant_by_refinement": det, "density_ratio": m, "product": product,
            "omitted_density_ratio_product": det[-1], "inverted_density_ratio_product": det[-1]**2}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--self-test-only", action="store_true")
    mode.add_argument("--geometry-only", action="store_true")
    parser.add_argument("--centre-record", type=Path)
    args = parser.parse_args()
    p = json.loads(args.config.read_text())
    result = {"status": "development", "source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
              "input_sha256": sha256(args.config), "reference_sha256": sha256(__file__)}
    if args.geometry_only:
        result["geometry"] = {case: geometry_report(Fixture(p,case)) for case in ("a", "a-prime")}
    else:
        result["self_checks"] = self_check(p)
    if not (args.self_test_only or args.geometry_only):
        centres = None if args.centre_record is None else json.loads(args.centre_record.read_text())
        result["centre_record_sha256"] = None if args.centre_record is None else sha256(args.centre_record)
        result["cases"] = development_references(p, centres=centres)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
