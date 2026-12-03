#!/usr/bin/env python3
"""Independent periodic C2 and GCV-10 U, W, and W-db trajectory and remainder replay.

Builds fields and particles solely from declared inputs. The particle and
field kernels below use mover units except for the Gaussian field solve and
energy ledger. The optional linked result is read only after the replay.
"""

import argparse
import hashlib
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from gcv05_oracle import build_model, ecsim_form, read_params
from gcv10_preflight import load_uniform, wave_seed


CORNERS = np.array(list(product(range(2), repeat=3)))
CENTRES = np.array(list(product(range(-1, 2), repeat=3)))
I3 = np.eye(3)


def dot(a, b):
    return np.einsum("...d,...d->...", a, b)


def matvec(a, b):
    return np.einsum("...ij,...j->...i", a, b)


def outer(a, b):
    return a[..., :, None] * b[..., None, :]


def cross_right(b):
    """Matrix of v -> v × b."""
    x, y, z = b.T
    return np.stack((0*x, z, -y, -z, 0*x, x, y, -x, 0*x), axis=1).reshape(-1, 3, 3)


class Grid:
    def __init__(self, n, lower, h):
        self.n = n
        self.lower = lower
        self.h = h
        k, j, i = np.indices((n, n, n)).reshape(3, -1)
        self.ijk = np.column_stack((i, j, k))
        # The 27 possible mass taps are indexed by (offset + 1), with x
        # fastest. This indexing is local to the oracle.
        dz, dy, dx = np.indices((3, 3, 3)).reshape(3, -1) - 1
        self.taps = self.index(self.ijk[:, None, :] + np.column_stack((dx, dy, dz)))
        self.mass_rows = np.broadcast_to(
            3 * np.arange(n**3)[:, None, None, None] + np.arange(3)[None, None, :, None],
            (n**3, 27, 3, 3)).ravel()
        self.mass_cols = np.broadcast_to(
            3 * self.taps[:, :, None, None] + np.arange(3), (n**3, 27, 3, 3)).ravel()
        difference = CORNERS[None, :, :] - CORNERS[:, None, :]
        self.deposit_taps = (difference + 1) @ np.array([1, 3, 9])

    def index(self, ijk):
        return (ijk % self.n) @ np.array([1, self.n, self.n**2])

    def wrap(self, x):
        return self.lower + (x - self.lower) % (self.h * self.n)

    def cell(self, x):
        return np.floor((x - self.lower) / self.h).astype(np.int64)

    def cic(self, x, centre=False, gradient=False):
        t = (x - self.lower) / self.h - (0.5 if centre else 0.0)
        ijk = np.floor(t).astype(np.int64)
        u = (t - ijk)[:, None, :]
        factors = np.where(CORNERS, u, 1-u)
        w = np.prod(factors, axis=2)
        ids = self.index(ijk[:, None, :] + CORNERS)
        if not gradient:
            return ids, w
        dw = np.stack([
            (2*CORNERS[:, j]-1)*factors[:, :, (j+1)%3]*factors[:, :, (j+2)%3]/self.h
            for j in range(3)], axis=2)
        return ids, w, dw

    def s2(self, x):
        t = (x - self.lower) / self.h
        ijk = np.floor(t).astype(np.int64)
        d = t[:, None, :] - ijk[:, None, :] - 0.5 - CENTRES
        inner = np.abs(d) <= 0.5
        factors = np.where(inner, 0.75-d*d, 0.5*(1.5-np.abs(d))**2)
        df = np.where(inner, -2*d, -(1.5-np.abs(d))*np.sign(d))/self.h
        w = np.prod(factors, axis=2)
        dw = np.stack([df[:, :, j]*factors[:, :, (j+1)%3]*factors[:, :, (j+2)%3]
                       for j in range(3)], axis=2)
        return self.index(ijk[:, None, :]+CENTRES), w, dw

    def curl(self, length_conv):
        # Each centre derivative averages the four corner differences
        # across its two faces. A corner contributes grad(shape) × E.
        # C2 = C1^T for a periodic grid in the uniform cell-volume norm.
        operator = sparse.lil_matrix((3*self.n**3, 3*self.n**3))
        row = 3*np.arange(self.n**3)
        h = length_conv*self.h
        for corner in CORNERS:
            col = 3*self.index(self.ijk+corner)
            for component in range(3):
                j, k = (component+1)%3, (component+2)%3
                operator[row+component, col+k] = (2*corner[j]-1)/(4*h)
                operator[row+component, col+j] = -(2*corner[k]-1)/(4*h)
        return operator.tocsr()

    def scatter(self, ids, weights, source):
        weighted = weights[:, :, None] * source[:, None, :]
        return np.column_stack([
            np.bincount(ids.ravel(), weights=weighted[:, :, d].ravel(), minlength=self.n**3)
            for d in range(3)])

    def deposit_mass(self, ids, w, response):
        # For a marker with affine response R = dVbar/dE the two CIC
        # weights form W_c W_d R. Preserve the tensor orientation.
        address = ids[:, :, None] * 27 + self.deposit_taps
        pair_weights = w[:, :, None] * w[:, None, :]
        taps = np.empty((self.n**3*27, 3, 3))
        for i, j in product(range(3), repeat=2):
            weighted = pair_weights * response[:, None, None, i, j]
            taps[:, i, j] = np.bincount(address.ravel(), weights=weighted.ravel(),
                                        minlength=self.n**3*27)
        nvar = 3*self.n**3
        return sparse.coo_matrix((taps.ravel(), (self.mass_rows, self.mass_cols)),
                                 shape=(nvar, nvar)).tocsr()


def gather(stencil, field):
    ids, w = stencil[:2]
    return np.einsum("pa,pai->pi", w, field[ids])


def gradient(stencil, field):
    ids, _, dw = stencil
    return np.einsum("paj,pai->pji", dw, field[ids])


def gc_geometry(stencil, perturbation, background):
    # Gather the perturbation and add the uniform field analytically.
    # This uses partition of unity and keeps gradient roundoff from a
    # large constant field out of the independent reference.
    magnetic = gather(stencil, perturbation) + background
    jacobian = gradient(stencil, perturbation)
    bmag = np.linalg.norm(magnetic, axis=1)
    if not np.all(np.isfinite(bmag) & (bmag > 0)):
        raise ValueError("GC replay encountered a magnetic null or invalid field")
    direction = magnetic / bmag[:, None]
    dbmag = matvec(jacobian, direction)
    db = (jacobian - outer(dbmag, direction))/bmag[:, None, None]
    curl_b = np.column_stack((db[:, 1, 2]-db[:, 2, 1],
                              db[:, 2, 0]-db[:, 0, 2],
                              db[:, 0, 1]-db[:, 1, 0]))
    return magnetic, bmag, direction, dbmag, curl_b


def gc_response(geometry, q, m, dt, pol, vp, mu, en, dbdt=None):
    # B* = B + (m vp/q) curl b, h* = B*/(b·B*).
    # With E* = E - (mu/q) grad |B|, the affine laws are
    # vbar_par = p_hat + a·E and Vbar = h* vbar_par + E*×b/B*_par
    # + P(E-En), where P = m(I-bb)/(q |B|² theta dt).
    # With direction lag the effective E also includes
    # -(m vp/q) db/dt. The rate is frozen at the deposit position for
    # both the work response and the predictor transport response.
    magnetic, bmag, direction, dbmag, curl_b = geometry
    bstar = magnetic + (m/q * vp)[:, None]*curl_b
    bstar_par = dot(direction, bstar)
    if not np.all(np.isfinite(bstar_par) & (bstar_par > 0)):
        raise ValueError("GC replay encountered a nonpositive or invalid B-star parallel")
    hstar = bstar / bstar_par[:, None]
    a = (dt*q/(2*m))*hstar
    p_hat = vp - (dt/(2*m))*mu*dot(hstar, dbmag)
    p = ((m/(q*0.5*dt*bmag**2))[:, None, None] * (I3-outer(direction, direction))
         if pol else np.zeros((len(vp), 3, 3)))
    drift = -(mu/(q*bstar_par))[:, None]*np.cross(dbmag, direction)
    if dbdt is not None:
        p_hat -= (0.5*dt)*vp*dot(hstar, dbdt)
        drift -= (m*vp/(q*bstar_par))[:, None]*np.cross(dbdt, direction)
    v_hat = p_hat[:, None]*hstar + drift - matvec(p, en)
    response = outer(hstar, a) + cross_right(direction)/bstar_par[:, None, None] + p
    return p_hat, a, v_hat, response, hstar, p


def ion_response(b, q, m, dt, v):
    # Lapenta2017: alpha = (I - beta [×B])^(-1), beta = q dt/(2m).
    # Sherman–Morrison identity for the skew cross-product matrix.
    bdt = (dt*q/(2*m))*b
    alpha = (I3 + cross_right(bdt) + outer(bdt, bdt))/(1+dot(bdt, bdt))[:, None, None]
    return matvec(alpha, v), (dt*q/(2*m))*alpha


def load(grid, model, params):
    # The physical cell key and subcell key use x-fastest order. Generate
    # deterministic positions and moments without a linked particle trace.
    nl = model["nl"]
    z, y, x = np.indices((nl, nl, nl)).reshape(3, -1)
    subsites = np.column_stack((x, y, z))
    population = grid.n**3 * nl**3
    seeds = params.get("gcv10_thermal_seed", [])
    wave = params["case"][0] in {"W", "W-db"}
    if bool(seeds) != (params["case"] == ["U"] or wave):
        raise ValueError("the declared thermal fixture needs exactly its counter seed")
    bg = np.array(model["B0"], dtype=float)
    bmag = np.linalg.norm(bg)
    base_mu = float(params["mu_electron"][0])
    result = []
    for species, name in enumerate(("electron", "ion")):
        offsets = np.array(params[f"lattice_offset_{name}"], dtype=float)
        x = grid.lower + grid.h * (grid.ijk[:, None, :] + (subsites+offsets)/nl)
        x = x.reshape(-1, 3)
        vp = np.full(population, float(params["v_parallel0_electron"][0]))
        mu = np.full(population, base_mu)
        v = vp[:, None]*(bg/bmag) if species == 0 else np.tile(
            np.array(params["v0_ion"], dtype=float), (population, 1))
        if seeds:
            seed = int(seeds[0])
            factor = float(params["gcv10_temperature_factors"][species])
            if not 0 <= seed < 2**64 or factor < 0 or (not wave and factor == 0):
                raise ValueError("unsupported counter seed or thermal factor")
            keys = range(species*population, (species+1)*population)
            uniforms = np.array([[load_uniform(seed, key, slot) for slot in range(4)] for key in keys])
            temp = factor * base_mu * bmag
            sigma = math.sqrt(temp/float(model["m"][species]))
            r = sigma * np.sqrt(-2*np.log(uniforms[:, 0]))
            phi = (2*np.pi)*uniforms[:, 1]
            if species == 0:
                vp = r*np.cos(phi)
                mu = -temp*np.log(uniforms[:, 2])/bmag
                v = vp[:, None]*(bg/bmag)
            else:
                v = np.column_stack((r*np.cos(phi), r*np.sin(phi),
                    sigma*np.sqrt(-2*np.log(uniforms[:, 2]))*np.cos((2*np.pi)*uniforms[:, 3])))
        result.append((x, v, vp, mu))
    return result


def polar_energy_change(e, geometry, db, de):
    # Differential of |P_b E|²/B², with delta b = P_b delta B / B.
    _, bmag, b = geometry[:3]
    e_par = dot(e, b)
    ep = e-e_par[:, None]*b
    dbmag = dot(b, db)
    return 2*(dot(ep, de) - (e_par*dot(ep, db) + dot(ep, ep)*dbmag)/bmag)/bmag**2


def exb(e, geometry):
    return np.cross(e, geometry[2])/geometry[1][:, None]


def integrated_gather_delta(grid, start, end, stencil, field, order):
    """Integrate the field derivative over cell pieces of a line segment."""
    x0, x1 = (start-grid.lower)/grid.h, (end-grid.lower)/grid.h
    knots = {0.0, 1.0}
    for a, b in zip(x0, x1):
        lo, hi = min(a, b), max(a, b)
        for boundary in range(math.floor(lo)+1, math.ceil(hi)):
            knots.add((boundary-a)/(b-a))
    cuts = sorted(knots)
    nodes, weights = np.polynomial.legendre.leggauss(order)
    displacement = end-start
    result = np.zeros(3)
    # Along a line inside a cell, tensor CIC has degree at most three,
    # and tensor S2 degree at most six. The derivative has degree at
    # most two or five respectively, so Gauss 2 or 3 integrates each
    # polynomial segment exactly in real arithmetic.
    for lo, hi in zip(cuts, cuts[1:]):
        midpoint, radius = (lo+hi)/2, (hi-lo)/2
        positions = start+(midpoint+radius*nodes)[:, None]*displacement
        jacobian = gradient(stencil(positions), field)
        result += radius*np.einsum("p,pji,j->i", weights, jacobian, displacement)
    return result


def remainder_terms(grid, x, x_end, midpoint, dt, b0, b1, bg, e1,
                    geometry, stencil, polarization, mu_weight, kinetic_factor):
    b1_start = gc_geometry(stencil, b1, bg)
    end_stencil = grid.s2(x_end)
    b1_end = gc_geometry(end_stencil, b1, bg)

    # R_bet2 is the norm's convex remainder at a fixed X. Evaluate
    # |P_b delta B|² / (|B1| + b0·B1) to avoid subtracting norms.
    delta_b = gather(stencil, b1-b0)
    direction = geometry[2]
    # Form the radial component from the perturbation. The perpendicular
    # component of the full initial field is identically zero.
    parallel = geometry[1]+dot(direction, delta_b)
    tangent = delta_b-dot(direction, delta_b)[:, None]*direction
    bet = np.empty_like(parallel)
    positive = parallel > 0
    bet[positive] = dot(tangent[positive], tangent[positive])/(b1_start[1][positive]+parallel[positive])
    bet[~positive] = b1_start[1][~positive]-parallel[~positive]

    # R_tr = mu*(|B1(X_end)|-|B1(X)|-dt Vbar·grad |B0|(X)).
    # Only perturbations enter the difference of the gathered vectors.
    # Subtract gradients one contribution at a time so the transport
    # staging and the spatial and temporal corrections are visible.
    delta_bx = gather(end_stencil, b1)-gather(stencil, b1)
    mag_change = dot(delta_bx, b1_end[0]+b1_start[0])/(b1_end[1]+b1_start[1])
    dx = x_end-x
    midpoint_dx = dt*midpoint
    spatial = mag_change-dot(b1_start[3], dx)
    temporal = dot(b1_start[3]-geometry[3], dx)
    staging = dot(geometry[3], dx-midpoint_dx)
    mirror_pol = dt*dot(geometry[3], polarization)
    tr_terms = (spatial, temporal, staging)

    # The frozen E^{n+1} field is sampled at both endpoints. Subtract
    # D_pol dt at the old position and the directional derivative along
    # dt*Vbar using the original CIC and S2 basis derivatives there.
    e_stencil = grid.cic(x, gradient=True)
    e_start = gather(e_stencil, e1)
    e_end = gather(grid.cic(x_end), e1)
    crossed = np.flatnonzero(np.any(grid.cell(x_end) != grid.cell(x), axis=1))
    knot_b, knot_e = 0.0, 0.0
    for i in crossed:
        b_path = integrated_gather_delta(grid, x[i], x_end[i], grid.s2, b1, order=3)
        e_path = integrated_gather_delta(
            grid, x[i], x_end[i], lambda y: grid.cic(y, gradient=True), e1, order=2)
        knot_b = max(knot_b, float(np.max(np.abs(b_path-delta_bx[i]))))
        knot_e = max(knot_e, float(np.max(np.abs(e_path-(e_end[i]-e_start[i])))))
    speed0 = exb(e_start, geometry)
    speed1 = exb(e_end, b1_end)
    pol_b = dot(speed1-speed0, speed1+speed0)
    dt_pol = polar_energy_change(e_start, geometry, delta_b, np.zeros_like(delta_b))
    dbx_linear = np.einsum("pj,pji->pi", midpoint_dx, gradient(stencil, b0))
    dex_linear = np.einsum("pj,pji->pi", midpoint_dx, gradient(e_stencil, e1))
    spatial_pol = polar_energy_change(e_start, geometry, dbx_linear, dex_linear)

    # The path integral checks the actual cell crossings independently
    # of endpoint subtraction. The card still uses the initial-point
    # derivative in its polarization diagnostic. Neither the integral
    # nor the fsum cancellations provide a bound on trajectory error.
    rs_tr = [math.fsum(mu_weight*t) for t in tr_terms]
    betatron_energy = math.fsum(mu_weight*geometry[1])
    return {
        "R_bet2": math.fsum(mu_weight*bet),
        "s_bet": math.fsum(mu_weight*bet)/betatron_energy if betatron_energy > 0 else 0.0,
        "R_tr": math.fsum(rs_tr),
        "R_tr_displacement": math.fsum(mu_weight*mag_change),
        "R_tr_spatial": rs_tr[0],
        "R_tr_time": rs_tr[1],
        "R_tr_transport": rs_tr[2],
        "R_polmu": math.fsum(mu_weight*mirror_pol),
        "R_polB": kinetic_factor*math.fsum(pol_b),
        "D_pol_dt": kinetic_factor*math.fsum(dt_pol),
        "pol_transport_dt": kinetic_factor*math.fsum(spatial_pol),
        "R_pol_subtracted": kinetic_factor*math.fsum(
            math.fsum((a, -b, -c)) for a, b, c in zip(pol_b, dt_pol, spatial_pol)),
        "CIC_crossings": len(crossed),
        "knot_check_abs_B_error_mover_units": knot_b,
        "knot_check_abs_E_error_mover_units": knot_e,
    }


def certified_stored_residual(matrix, rhs, solution):
    # Binary64 inputs extend exactly to longdouble. The bound charges
    # each sparse row for products, summation and RHS subtraction. Also
    # enclose the computed positive scales and both norm reductions.
    # This applies to stored A, b and x only, with normal arithmetic.
    # Assembly and transport perturbations require separate bounds.
    extended = np.longdouble
    data = matrix.data.astype(extended)
    extended_rhs = rhs.astype(extended)
    products = data*solution[matrix.indices].astype(extended)
    starts = matrix.indptr[:-1]
    residual = extended_rhs-np.add.reduceat(products, starts)
    magnitude = np.abs(extended_rhs)+np.add.reduceat(np.abs(products), starts)
    u = np.finfo(extended).eps/2
    count = int(np.max(np.diff(matrix.indptr)))
    gamma = (count+3)*u/(1-(count+3)*u)
    row_bound = np.abs(residual)+(gamma/(1-gamma))*magnitude
    gamma_norm = (len(rhs)+3)*u/(1-(len(rhs)+3)*u)
    rhs_norm = np.linalg.norm(extended_rhs)
    if rhs_norm <= 0.0:
        raise ValueError("relative residual unavailable for the replay RHS")
    upper = np.linalg.norm(row_bound)/rhs_norm/((1-gamma)*(1-gamma_norm)**2)
    return float(np.linalg.norm(residual)/rhs_norm), float(np.nextafter(float(upper), np.inf))


def direction_rate(stencil, previous, geometry, background, dt):
    previous_geometry = gc_geometry(stencil, previous, background)
    direction = geometry[2]
    chord = direction-previous_geometry[2]
    return (chord-dot(direction, chord)[:, None]*direction)/dt


def run(params, sparse_ordering="COLAMD", seed_directory=None, fault=None):
    model = build_model(params)
    case = params["case"][0]
    wave, lag = case in {"W", "W-db"}, case == "W-db"
    if case not in {"C2", "U", "W", "W-db"} or model["ncell"] != 8 or model["nl"] != 2:
        raise ValueError("periodic replay requires a declared 8^3 C2, U, W, or W-db load")
    if fault is not None and not lag:
        raise ValueError("the counterfactual direction faults require W-db")
    h, dt, weight = (float(model[name]) for name in ("h", "dt", "weight"))
    grid = Grid(8, float(params["xmin"][0]), h)
    m, q = np.array(model["m"], dtype=float), np.array(model["q"], dtype=float)
    si = model["mode"] == "SI"
    length, mass_conv, b_conv = (100.0, 1000.0, 1e4) if si else (1.0, 1.0, 1.0)
    light_speed = float(model["c_unit"])*length
    e_conv = float(model["E_to_gauss"])
    q_conv = 0.1*light_speed if si else 1.0
    mu_conv = mass_conv*length**2/b_conv
    volume = (h*length)**3
    current_factor = q*q_conv*weight*length/volume
    moment_factor = -weight*mu_conv/volume
    kinetic = weight*(0.5*m*mass_conv*length**2)
    theta = 0.5
    fourpi_dt = 4*np.pi*theta*dt
    curl = grid.curl(length)
    magnetic_operator = (theta*light_speed*dt)**2*(curl.T @ curl)
    maxwell_matrix = sparse.eye(3*grid.n**3, format="csr")+magnetic_operator
    (xe, _, vp, mu), (xi, vi, _, _) = load(grid, model, params)
    bg = np.array(model["B0"], dtype=float)
    electric = np.zeros((grid.n**3, 3))
    magnetic = np.zeros_like(electric)
    if wave:
        if seed_directory is None:
            raise ValueError("wave replay needs its declared sidecar seed")
        seed = np.array(wave_seed(seed_directory, params))
        phase = 2*math.pi/grid.n * grid.ijk.sum(axis=1)
        corners = np.exp(1j*phase[:, None])
        centres = np.exp(1j*(phase[:, None]+3*math.pi/grid.n))
        electric = (corners*seed[0]).real
        magnetic = (centres*seed[2]).real
        previous_magnetic = (centres*seed[3]).real
        modal_states = []
        # The material ion arrays stay in initial cell/site order. Match
        # the linked Fourier observer without any trajectory matching.
        def record_modes():
            projected = np.vstack((
                np.mean(electric*corners.conj(), axis=0),
                np.mean(magnetic*centres.conj(), axis=0),
                np.mean(vi.reshape(grid.n**3, -1, 3)*corners[:, None, :].conj(), axis=0),
            ))*2
            modal_states.append(np.stack((projected.real, projected.imag), axis=-1).tolist())

        # Lagged velocity starts from the same old-position unpolarized
        # GC response at E^0 used to define the W-db startup.
        vi += (corners[:, None, :]*seed[None, 4:]).real.reshape(-1, 3)
        record_modes()
        old_e = grid.cic(xe)
        start = grid.s2(xe)
        geo0 = gc_geometry(start, magnetic, bg)
        electric0 = gather(old_e, electric)
        e_v_squared = dot(exb(electric0, geo0), exb(electric0, geo0)) if model["pol"] else 0.0
        initial_mu_energy = weight*mu_conv*b_conv*math.fsum(mu*geo0[1])
        initial_energy = (volume/(8*np.pi)*math.fsum(dot(electric*e_conv, electric*e_conv) +
            dot((magnetic+bg)*b_conv, (magnetic+bg)*b_conv)) +
            kinetic[0]*math.fsum(vp**2+e_v_squared) +
            initial_mu_energy + kinetic[1]*math.fsum(dot(vi, vi)))
        physical_k = 2*math.pi*math.sqrt(3)/(grid.n*grid.h)
        omega_e = abs(q[0])*np.linalg.norm(bg)/m[0]
        ordering = {"k_rho_max": float(physical_k*np.max(np.sqrt(2*mu*geo0[1]/m[0]))/omega_e),
                    "k_parallel_speed_ratio_max": float(physical_k*np.max(abs(vp))/omega_e),
                    "min_Bstar_parallel_over_B": math.inf,
                    "initial_mu_energy_over_W0": initial_mu_energy/initial_energy}
        if lag:
            rate0 = direction_rate(start, previous_magnetic, geo0, bg, dt)
            if fault == "reverse-lag":
                rate0 = -rate0
            _, _, ev0, eva, _, _ = gc_response(geo0, q[0], m[0], dt, False,
                                                vp, mu, electric0, rate0)
            committed = ev0+matvec(eva, electric0)
    else:
        initial_energy = (volume*(grid.n**3)*dot(bg*b_conv, bg*b_conv)/(8*np.pi) +
            kinetic[0]*math.fsum(vp**2) + weight*mu_conv*b_conv*np.linalg.norm(bg)*math.fsum(mu) +
            kinetic[1]*math.fsum(dot(vi, vi)))
    wmu = weight*mu_conv*b_conv*mu
    steps = []
    cold_error = []
    if params["case"] == ["C2"]:
        x0 = [0.0, 0.0, 0.0, float(params["v_parallel0_electron"][0]),
              *map(float, params["v0_ion"])]
        cold = ecsim_form(model, x0, int(params["n_steps"][0]))

    for n in range(int(params["n_steps"][0])):
        old_e = grid.cic(xe)
        old_i = grid.cic(xi)
        b_e = grid.s2(xe)
        geo = gc_geometry(b_e, magnetic, bg)
        e0_e = gather(old_e, electric)
        dbdt = direction_rate(b_e, previous_magnetic, geo, bg, dt) if lag else None
        if fault == "reverse-lag":
            dbdt = -dbdt
        phat, a, ev0, eva, hstar, p = gc_response(
            geo, q[0], m[0], dt, model["pol"], vp, mu, e0_e, dbdt)
        b_i = gather(grid.cic(xi, centre=True), magnetic)+bg
        iv0, iva = ion_response(b_i, q[1], m[1], dt, vi)

        # Gaussian Jhat, M and J_M = c C1^T(-sum_p w mu b S2/V).
        ids = np.concatenate((old_e[0], old_i[0]))
        weights = np.concatenate((old_e[1], old_i[1]))
        jhat = grid.scatter(ids, weights,
            np.concatenate((current_factor[0]*ev0, current_factor[1]*iv0))).ravel()
        mag_moment = grid.scatter(b_e[0], b_e[1], (moment_factor*mu)[:, None]*geo[2])
        jhat += light_speed * (curl.T @ mag_moment.ravel())
        if lag:
            # D34 m_v=w(m vp/|B|)(I-bb^T) V_gc^lag, in integrated
            # Gaussian moment units. Scatter the density and apply the
            # same adjoint curl as for the intrinsic -w mu b moment.
            direction = geo[2]
            perpendicular = committed-dot(direction, committed)[:, None]*direction
            dipole = (weight*mu_conv*m[0]*vp/geo[1])[:, None]*perpendicular
            moving_moment = grid.scatter(b_e[0], b_e[1], dipole/volume)
            moving_current = light_speed*(curl.T @ moving_moment.ravel())
            if fault != "omit-moving-current":
                jhat += moving_current
        mass = grid.deposit_mass(ids, weights, np.concatenate((
            (current_factor[0]/e_conv)*eva, (current_factor[1]/e_conv)*iva)))

        # ECSIM increment A x = b, x = E^theta - E^n (Gaussian).
        # A = I + (theta c dt)^2 C1^T C1 + 4pi theta dt M
        # b = theta c dt C1^T B^n - 4pi theta dt (Jhat+M E^n)
        #     - (theta c dt)^2 C1^T C1 E^n.
        matrix = maxwell_matrix+fourpi_dt*mass
        en_g = electric.ravel()*e_conv
        bn_g = magnetic.ravel()*b_conv  # C1^T annihilates the uniform B0
        rhs = (theta*light_speed*dt*(curl.T @ bn_g) -
               fourpi_dt*(jhat+mass @ en_g) - magnetic_operator @ en_g)
        solve = splu(matrix.tocsc(), permc_spec=sparse_ordering)
        delta = solve.solve(rhs)
        res, res_bound = certified_stored_residual(matrix, rhs, delta)
        ehalf = electric + delta.reshape(-1, 3)/e_conv
        next_e = electric+delta.reshape(-1, 3)/(theta*e_conv)
        next_b = magnetic - (light_speed*dt*e_conv/b_conv)*(curl @ ehalf.ravel()).reshape(-1, 3)

        # Ion B^n is cell-centred CIC, while GC B^n is quadratic and has
        # an analytic gradient. The solves and pushes share the old
        # positions and midpoint responses. R1's predictor changes only
        # the GC endpoint transport.
        ehalf_e = gather(old_e, ehalf)
        vpar_bar = phat+dot(a, ehalf_e)
        vbar = ev0+matvec(eva, ehalf_e)
        vpol = matvec(p, ehalf_e-e0_e)
        vp1 = 2*vpar_bar-vp
        vprime = vbar+(vp1-vpar_bar)[:, None]*hstar
        predictor = xe + (0.5*dt)*vprime
        xstar = grid.cic(predictor)
        geo_star = gc_geometry(grid.s2(predictor), magnetic, bg)
        if wave:
            for velocity, geometry in ((vp, geo), (vp1, geo_star)):
                # B*_parallel/B_h = 1 + (m vpar / q B_h) (b·curl b).
                local_ratio = 1 + (m[0]*velocity/(q[0]*geometry[1]))*dot(geometry[2], geometry[4])
                ordering["min_Bstar_parallel_over_B"] = min(
                    ordering["min_Bstar_parallel_over_B"], float(local_ratio.min()))
                ordering["k_parallel_speed_ratio_max"] = max(
                    ordering["k_parallel_speed_ratio_max"], float(physical_k*np.max(abs(velocity))/omega_e))
                local_rho = np.sqrt(2*mu*geometry[1]/m[0])/omega_e
                ordering["k_rho_max"] = max(ordering["k_rho_max"], float(physical_k*local_rho.max()))
        e0_star = gather(xstar, electric)
        ps, astar, vhats, vas, hs, pstar = gc_response(
            geo_star, q[0], m[0], dt, model["pol"], vp1, mu, e0_star, dbdt)
        es = gather(xstar, ehalf)
        vt = vhats+matvec(vas, es)+(vp1-ps-dot(astar, es))[:, None]*hs
        xe1 = xe+dt*vt
        vi1 = 2*(iv0+matvec(iva, gather(old_i, ehalf)))-vi
        xi1 = xi+dt*vi1

        terms = remainder_terms(grid, xe, xe1, vbar, dt, magnetic, next_b, bg, next_e,
            geo, b_e, vpol, wmu, kinetic[0])
        if lag:
            # The two signed terms in R_db live at the old deposit
            # position. The full moving-dipole magnetic increment
            # equals minus its corner work by discrete Faraday/adjoint.
            increment = math.fsum(dot(dipole, b_conv*gather(b_e, next_b-magnetic)))
            lag_work = 2*kinetic[0]*dt*math.fsum(vp*dot(dbdt, vbar-vpol))
            signed_work = dt*volume*math.fsum(moving_current*(ehalf.ravel()*e_conv))
            terms.update(R_db=math.fsum((increment, -lag_work)), R_db_moving_work=signed_work,
                         R_db_adjoint_defect=math.fsum((increment, signed_work)))
            committed = vt if fault == "retain-polarization" else vt-matvec(pstar, es-e0_star)
            previous_magnetic = magnetic
        if not model["pol"]:
            for name in ("R_polB", "D_pol_dt", "pol_transport_dt", "R_pol_subtracted"):
                terms.pop(name)
        step = {name: (value/initial_energy if name.startswith(("R_", "D_", "pol_")) else value)
                for name, value in terms.items()}
        step["n"] = n
        step["relative_residual"] = res
        step["relative_stored_residual_upper_bound"] = res_bound
        steps.append(step)
        xe, xi, vp, vi = grid.wrap(xe1), grid.wrap(xi1), vp1, vi1
        electric, magnetic = next_e, next_b
        if wave:
            record_modes()
        if params["case"] == ["C2"]:
            cold_error.append((float(np.max(np.abs(electric-cold["E"][n+1]))),
                               float(np.max(np.abs(vp-cold["vpar"][n+1]))),
                               float(np.max(np.abs(vi-cold["vi"][n+1]))),
                               float(np.max(np.abs(magnetic)))))
    rtr_times = np.cumsum([step["R_tr"] for step in steps])
    metrics = {
        "S_bet": math.fsum(step["R_bet2"] for step in steps),
        "s_bet": min(step["s_bet"] for step in steps),
        "S_tr": float(np.max(np.abs(rtr_times))),
        "sum_R_polmu": math.fsum(step["R_polmu"] for step in steps),
        "CIC_crossings": sum(step["CIC_crossings"] for step in steps),
        "max_knot_check_abs_B_error_mover_units": max(step["knot_check_abs_B_error_mover_units"] for step in steps),
        "max_knot_check_abs_E_error_mover_units": max(step["knot_check_abs_E_error_mover_units"] for step in steps),
        "max_relative_stored_residual_upper_bound": max(
            step["relative_stored_residual_upper_bound"] for step in steps),
    }
    if model["pol"]:
        metrics["S_pol"] = abs(math.fsum(step["R_pol_subtracted"] for step in steps))
    if lag:
        metrics["S_db"] = abs(math.fsum(step["R_db"] for step in steps))
        metrics["max_signed_moving_work_abs"] = max(abs(step["R_db_moving_work"]) for step in steps)
        metrics["max_moving_work_adjoint_defect_abs"] = max(abs(step["R_db_adjoint_defect"]) for step in steps)
    if cold_error:
        metrics["uniform_C2_max_abs_errors_E_vparallel_vion_deltaB"] = list(np.max(cold_error, axis=0))
    common_params = {key: value for key, value in params.items()
                     if key not in {"dt", "n_steps"} and not key.startswith("solver_")}
    common_param_hash = hashlib.sha256(
        json.dumps(common_params, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    seed_text = params.get("gcv10_thermal_seed", [])
    result = {"scope": "independent discrete development replay", "case": case,
            "unit_mode": model["mode"], "polarization": model["pol"], "dt": dt,
            "thermal_seed": int(seed_text[0]) if seed_text else None,
            "common_parameter_sha256": common_param_hash,
            "sparse_ordering": sparse_ordering, "W0": float(initial_energy),
            "metrics": metrics, "steps": steps,
            "support": "stored linear solve only; trajectory and order enclosures pending"}
    if fault is not None:
        result["counterfactual_fault"] = fault
    if wave:
        result["wave_ordering"] = ordering
        result["wave_fourier_state"] = modal_states
        result["wave_seed_sha256"] = hashlib.sha256(
            (seed_directory/"gcv10_wave.seed").read_bytes()).hexdigest()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("params", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--ordering", choices=("COLAMD", "MMD_AT_PLUS_A"), default="COLAMD")
    parser.add_argument("--fault", choices=("reverse-lag", "omit-moving-current", "retain-polarization"),
                        help="apply one W-db counterfactual in the independent replay")
    args = parser.parse_args()
    result = run(read_params(args.params), args.ordering, args.params.parent, args.fault)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
