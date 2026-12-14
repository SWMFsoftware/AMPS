#!/usr/bin/env python3
"""Dense P3 development oracle on production bounded CompositeNodal exports.

Use a homogeneous tangential PEC cavity (scalar trace fixed at the wall)
and separately measure the traces required by a wind boundary that fixes
all three electric components. All lengths, fields, times and charges are
Gaussian NORM, with c=1. A prescribed trajectory drives the midpoint field
advance. No mover, material model or production elliptic solver is enabled.
"""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy import linalg, sparse


TOL = 1e-11  # Resolved forward-action target from P3 A1 / B1.
CORNERS = np.array([[(c >> d) & 1 for d in range(3)] for c in range(8)])
AXES = range(3)


def rms(a, weight):
    """Volume-weighted norm for scalar or grouped Cartesian samples."""
    return np.linalg.norm(np.sqrt(weight).reshape(-1) * np.asarray(a).reshape(-1))


def maxabs(a):
    return float(np.max(np.abs(a))) if a.size else 0.0


def rank_and_gap(singular_values):
    """Check that two separated numerical cutoffs give the same rank."""
    relative = singular_values / singular_values[0]
    rank = int(np.count_nonzero(relative > 1e-9))
    if rank != np.count_nonzero(relative > 1e-11):
        raise ValueError("Unresolved rank")
    return rank, float(relative[rank-1]), float(relative[rank]) if rank < len(relative) else 0.


def shape(relative, width):
    """Independently evaluate Q1 hats and their physical derivatives.

    A local coordinate lies in [0,1] on the leaf. The derivative of its
    hat in direction d is a signed product over the two transverse
    directions divided by the physical width. The physical gradient
    therefore has a constant trace in its own coordinate within a cell.
    Mixed derivatives commute on each leaf. Hanging-node restrictions
    enforce tangential trace continuity for the gradient across leaves.
    """
    factors = np.where(CORNERS, relative, 1. - relative)
    w = np.prod(factors, axis=1)
    g = np.empty((3, 8))
    for d in AXES:
        a, b = (d+1)%3, (d+2)%3
        g[d] = (2*CORNERS[:, d]-1) * factors[:, a] * factors[:, b] / width
    return w, g


def quadrature(order):
    point, weight = np.polynomial.legendre.leggauss(order)
    return list(zip((point+1.)/2, weight/2.))


class Mesh:
    """Read the nodal_preconditioner_check.cpp charge-study export.

    The only imported geometry is the leaf chart and constrained corner
    trace. We independently integrate shape products, derivative products
    and curl rows before comparing to the original exported curl. All
    electric vector columns are node-major with x, y, z components.
    """

    def __init__(self, path, coarse_count):
        nodes, leaves, trace, curl = [], [], [], []
        for line in path.read_text().splitlines():
            key, *entries = line.split()
            if key == "N":
                nodes.append([float(v) for v in entries])
            elif key == "L":
                leaves.append([int(v) for v in entries])
            elif key in ("P", "C"):
                i, j, value = entries
                (trace if key == "P" else curl).append((int(i), int(j), float(value)))
            else:
                raise ValueError(f"Unknown operator record {key}")
        nodes = np.asarray(nodes)
        leaves = np.asarray(leaves)
        tick = 16./coarse_count
        self.xyz = nodes[:, :3]*tick
        self.d = np.repeat(nodes[:, 3], 3)
        self.lower = leaves[:, :3]*tick
        self.h = leaves[:, 3]*tick
        self.v = self.h**3
        self.nc, self.ns = len(leaves), len(nodes)
        self.trace = self.mat(trace, (8*self.nc, self.ns))
        self.curl = self.mat(curl, (3*self.nc, 3*self.ns)).toarray()
        if maxabs(np.asarray(self.trace.sum(axis=1)) - 1.) != 0:
            raise ValueError("Hanging constraints fail partition of unity")
        vert = self.lower[:, None, :] + self.h[:, None, None]*CORNERS[None, :, :]
        if maxabs(self.trace @ self.xyz - vert.reshape(-1, 3)) != 0:
            raise ValueError("Hanging constraints fail affine trace")
        self.wall = np.abs(self.xyz) == 16.
        self.free_s = ~np.any(self.wall, axis=1)
        self.free_e = ~np.column_stack([
            np.any(self.wall[:, [a for a in AXES if a != d]], axis=1) for d in AXES
        ]).reshape(-1)
        self.wind_free = np.repeat(self.free_s, 3)
        self.corner = [self.trace[8*i:8*(i+1)].toarray() for i in range(self.nc)]

    @staticmethod
    def mat(entries, size):
        row, col, val = zip(*entries)
        return sparse.csr_matrix((val, (row, col)), shape=size)

    def leaf(self, point):
        # Exact face points have two traces. Path quadrature calls leaf at
        # open segment interiors. Force probes supply their leaf explicitly.
        ok = np.all((point >= self.lower) & (point <= self.lower+self.h[:, None]), axis=1)
        if not np.any(ok):
            raise ValueError(f"Outside mesh at {point}")
        return np.flatnonzero(ok)[0]

    def evaluate(self, leaf, point):
        w, g = shape((point-self.lower[leaf])/self.h[leaf], self.h[leaf])
        return w @ self.corner[leaf], g @ self.corner[leaf]

    def assemble(self, order):
        """Assemble sampled operators using tensor Gauss on each leaf.

        Two points per axis integrate every product (Q1 with Q1, Q1 with a
        derivative, or two derivatives) exactly. A separate three-point
        integration reassembles the same continuous forms. Each weight
        includes the physical Jacobian h**3, so a fine LEAF contributes
        one eighth of the coarse LEAF volume for a constant field.
        """
        base = quadrature(order)
        rows, gradrows, points, weight = [], [], [], []
        independently_integrated_curl = np.zeros_like(self.curl)
        for i in range(self.nc):
            for q in product(base, repeat=3):
                rel, w = np.asarray(q).T
                point = self.lower[i] + self.h[i]*rel
                val, grad = self.evaluate(i, point)
                rows.append(val)
                gradrows.extend(grad)
                points.append(point)
                weight.append(np.prod(w)*self.v[i])
                for d in AXES:
                    a, b = (d+1)%3, (d+2)%3
                    independently_integrated_curl[3*i+d, b::3] += np.prod(w)*grad[a]
                    independently_integrated_curl[3*i+d, a::3] -= np.prod(w)*grad[b]
        s = sparse.csr_matrix(rows)
        n = sparse.kron(s, sparse.eye(3), format="csr")
        return (n, sparse.csr_matrix(gradrows), np.asarray(points),
                np.repeat(weight, 3), independently_integrated_curl)

    def path(self, start, finish):
        """Split at all leaf planes and exactly integrate path current.

        In a leaf, Q1 is at most cubic on a straight path. A derivative
        is at most quadratic. Three samples per segment independently
        resolve both terms and implement the line integral of the basis
        against dx. This gives density change in the scalar test space by
        the fundamental theorem of calculus. The particle charge is a
        caller's factor, and the integral contains no division by time.
        """
        dx = finish-start
        cuts = {0., 1.}
        for d in AXES:
            if dx[d] != 0.:
                planes = np.unique(np.r_[self.lower[:, d], self.lower[:, d]+self.h])
                t = (planes-start[d])/dx[d]
                cuts.update(t[(t>0.) & (t<1.)])
        cuts = sorted(cuts)
        vector = np.zeros((self.ns, 3))
        gradient = np.zeros(self.ns)
        for t0, t1 in zip(cuts, cuts[1:]):
            leaf = self.leaf(start+(.5*(t0+t1))*dx)
            for xi, w in quadrature(3):
                val, grad = self.evaluate(leaf, start+(t0+(t1-t0)*xi)*dx)
                factor = w*(t1-t0)
                vector += factor*val[:, None]*dx
                gradient += factor*(dx @ grad)
        return vector.reshape(-1), gradient


def transverse_columns(c, lumped_metric):
    """Select a D-orthonormal complement of the OLD free curl kernel.

    C includes volume weighting on the range, which does not change the
    kernel. D is the existing electric lumped metric and only determines
    the complement. The new electric metric is assembled independently.
    Its off-diagonal blocks generally do not vanish.
    """
    d = np.sqrt(lumped_metric)
    _, singular, vh = linalg.svd(c/d, full_matrices=False)
    rank, retained, rejected = rank_and_gap(singular)
    return vh[:rank].T/d[:, None], (rank, retained, rejected)


def check_scalar_complex(mesh):
    """Resolve curl-grad on all scalar columns and both hanging traces.

    Integrate each leaf face's oriented edge circulation with all scalar
    columns present. Independently compare tangential derivatives on
    overlapping leaf faces. The normal derivatives on the two sides need
    not agree for a continuous Q1 scalar.
    """
    residual = scalar_jump = tangent_jump = 0.
    hanging = 0
    for leaf in range(mesh.nc):
        h = mesh.h[leaf]
        lower = mesh.lower[leaf]
        upper = lower+h
        for d in AXES:
            a, b = (d+1)%3, (d+2)%3
            tangent = [a,b]
            for side in (0., 1.):
                perimeter = []
                for u,v in ((0,0),(1,0),(1,1),(0,1)):
                    p = lower.copy()
                    p[d] += side*h
                    p[a] += u*h
                    p[b] += v*h
                    perimeter.append(p)
                circulation = np.zeros(mesh.ns)
                for start, stop in zip(perimeter, perimeter[1:]+perimeter[:1]):
                    for xi,w in quadrature(2):
                        _, grad = mesh.evaluate(leaf, start+xi*(stop-start))
                        circulation += w*((stop-start) @ grad)
                residual = max(residual, maxabs(circulation))
            for other in np.flatnonzero(mesh.lower[:,d] == upper[d]):
                q0 = np.maximum(lower, mesh.lower[other])
                q1 = np.minimum(upper, mesh.lower[other]+mesh.h[other])
                if np.any(q0[tangent] >= q1[tangent]):
                    continue
                hanging += int(h != mesh.h[other])
                for u,v in product((.125, .5, .875), repeat=2):
                    probe = q0.copy()
                    probe[tangent] += np.array([u,v])*(q1[tangent]-q0[tangent])
                    w,g = mesh.evaluate(leaf, probe)
                    wp,gp = mesh.evaluate(other, probe)
                    scalar_jump = max(scalar_jump, maxabs(w-wp))
                    tangent_jump = max(tangent_jump, maxabs(g[tangent]-gp[tangent]))
    if max(residual, scalar_jump, tangent_jump) > TOL:
        raise AssertionError("Scalar exactness or interface trace")
    return dict(full_column_circulation=residual, hanging_interface_count=hanging,
                scalar_value_jump=scalar_jump, tangential_gradient_jump=tangent_jump)


def manufactured_solution(mesh, gradient, weight, alt_gradient, alt_weight, scalar_mass):
    """Compare independently assembled Dirichlet weak source and lift.

    The formula supplies nodal samples of a quartic polynomial and its
    scalar boundary trace in Q1. The oracle computes the weak load by
    three-point Gauss quadrature of Grad(w)^T Grad(phi). The candidate
    uses two-point quadrature and solves for the free scalar coefficients.
    Neither numerical result establishes physical charge accuracy.
    """
    x,y,z = (mesh.xyz/16.).T
    exact = x*y+(.25+x*x)*(1.-y*y)*(1.-z*z)
    s = mesh.free_s
    lift = exact.copy()
    lift[s] = 0.
    independent = alt_gradient[:, s].T @ (alt_weight*(alt_gradient @ exact))
    lift_action = gradient[:, s].T @ (weight*(gradient @ lift))
    computed = lift.copy()
    computed[s] = linalg.solve(scalar_mass, independent-lift_action, assume_a="pos")
    err = maxabs(gradient @ (computed-exact))
    wrong = lift.copy()
    wrong[s] = linalg.solve(scalar_mass, independent, assume_a="pos")
    fault = maxabs(gradient @ (wrong-exact))
    if err > TOL or fault < TOL*100:
        raise AssertionError("Manufactured solve or lift fault")
    return dict(max_field_error=err, ignored_lift_field_error=fault)


def wall_checks(mesh, scalar_stiffness):
    """Test free scalar columns as well as a nonconstant prescribed lift.

    A scalar with zero wall trace has zero tangential gradient on the
    wall. Its normal derivative generally survives. The same electrostatic
    gradient space is therefore incompatible with a full fixed-vector
    wall without modifying either the scalar space or the wall closure.
    """
    tangential = normal = lift_error = dropped_lift_error = 0.
    phi = (mesh.xyz[:, 0]*mesh.xyz[:, 1] + mesh.xyz[:, 1]*mesh.xyz[:, 2] +
           mesh.xyz[:, 0]) / 16.
    # Deliberately erase all nonzero prescribed scalar coefficients,
    # leaving the interior untouched. The harmonic wall trace test would
    # miss the fault if it inspected only homogeneous columns.
    fault = phi.copy()
    fault[~mesh.free_s] = 0.
    witnesses = []
    normal_rows = []
    for i in range(mesh.nc):
        for d in AXES:
            a, b = (d+1)%3, (d+2)%3
            for side in (0., 1.):
                if abs(mesh.lower[i,d]+side*mesh.h[i]) != 16.:
                    continue
                for u, v in product((.125, .5, .875), repeat=2):
                    rel = np.empty(3)
                    rel[d], rel[a], rel[b] = side, u, v
                    point = mesh.lower[i]+mesh.h[i]*rel
                    _, g = mesh.evaluate(i, point)
                    tangential = max(tangential, maxabs(g[[a,b]][:,mesh.free_s]))
                    normal_row = g[d, mesh.free_s]
                    normal_rows.append(normal_row)
                    n = maxabs(normal_row)
                    if n > normal:
                        normal = n
                        witnesses = [point.tolist(), mesh.xyz[mesh.free_s][np.argmax(np.abs(g[d, mesh.free_s]))].tolist(), int(d)]
                    x,y,z = point
                    exact = np.asarray([y+1., x+z, y])/16.
                    lift_error = max(lift_error, maxabs(g @ phi-exact))
                    dropped_lift_error = max(dropped_lift_error, maxabs((g @ fault-exact)[[a,b]]))
    if max(tangential, lift_error) > TOL or dropped_lift_error < 1e-3:
        raise AssertionError("Incorrect wall trace or insensitive wall-column fault")
    # Diagnostic only. Forcing zero normal trace by *restricting* the
    # scalar space is equivalent to putting every free potential in the
    # nullspace of the sampled wall derivative matrix. Nine samples per
    # face resolve a bilinear wall trace. This removes charge constraints.
    # Measure the lost response in the original weak test space, with no
    # change to the P3 wind gate or the production boundary.
    normal_matrix = np.array(normal_rows)
    retained = linalg.null_space(normal_matrix, rcond=1e-11)
    if maxabs(normal_matrix @ retained) > TOL:
        raise AssertionError("Restricted scalar basis still has wall leakage")
    original = linalg.cho_factor(scalar_stiffness)
    reduced = retained.T @ scalar_stiffness @ retained
    restricted = linalg.cho_factor(reduced) if len(reduced) else None
    near = []
    wall = []
    for axis in AXES:
        direction = np.eye(3)[axis]
        side = np.roll([0., .5, .75], axis)
        for sign in (-1,1):
            near.append(mesh.evaluate(mesh.leaf(sign*4*direction+side), sign*4*direction+side)[0][mesh.free_s])
            wall.append(mesh.evaluate(mesh.leaf(sign*15*direction+side), sign*15*direction+side)[0][mesh.free_s])
    def charge_loss(sources):
        losses = []
        for q in sources:
            phi = linalg.cho_solve(original, q)
            response = retained @ linalg.cho_solve(restricted, retained.T @ q) if restricted else np.zeros_like(phi)
            # Compare vectors of weak charges on the original test rows.
            losses.append(np.linalg.norm(scalar_stiffness @ response-q)/np.linalg.norm(q))
        rows = np.array(sources)
        rank = lambda a: int(np.linalg.matrix_rank(a, tol=1e-11))
        return dict(original_rank=rank(rows), restricted_rank=rank(rows @ retained),
                    min_relative_weak_charge_error=float(min(losses)),
                    max_relative_weak_charge_error=float(max(losses)))
    return dict(pec_tangential_leak=tangential, compatible_lift_error=lift_error,
                omitted_wall_lift_error=dropped_lift_error, wind_normal_leak=normal,
                wind_status="FAIL" if normal > TOL else "PASS", wind_witness=witnesses,
                wind_restricted_gradient_dofs=int(retained.shape[1]),
                wind_discarded_scalar_dofs=int(normal_matrix.shape[1]-retained.shape[1]),
                wind_restriction_diagnostic=dict(near_sphere=charge_loss(near), near_wall=charge_loss(wall)))


def test_dispersion(c, small_mass, physical_mass, nt):
    """Direct modes versus eliminating electrostatic coefficients.

    A vacuum mode with nonzero frequency is M-orthogonal to the gradient
    space. Eliminating its gradient coefficient produces the Schur
    complement, or the full pencil can solve it without that reduction.
    For implicit midpoint with timestep dt the rotation per step is
    2 atan(dt sqrt(lambda)/2). This tests algebraic mode response on the
    declared common mesh. A linked wave through this basis is a separate
    verification gate.
    """
    gg = physical_mass[nt:, nt:]
    gt = physical_mass[nt:, :nt]
    tt = physical_mass[:nt, :nt]
    schur = tt-gt.T @ linalg.solve(gg, gt, assume_a="pos")
    k = c.T @ c
    all_k = np.zeros_like(physical_mass)
    all_k[:nt, :nt] = k
    value, direction = linalg.eigh(k, schur)
    full = linalg.eigvalsh(all_k, physical_mass)
    if maxabs(full[:-nt]) > TOL or np.min(value) <= 0.:
        raise AssertionError("Unexpected vacuum modes")
    agree = maxabs((value-full[-nt:])/value)
    mode = direction[:, :8]
    es = np.vstack([mode, -linalg.solve(gg, gt @ mode, assume_a="pos")])
    residual = np.linalg.norm(all_k @ es-(physical_mass @ es)*value[:8])/np.linalg.norm(all_k @ es)
    if max(agree, residual) > TOL:
        raise AssertionError("Schur or reconstructed eigenmode discrepancy")
    wrong = linalg.eigvalsh(k, tt)
    reference = linalg.eigvalsh(k, small_mass)
    phase = lambda lam: 2*np.arctan(.5*.125*np.sqrt(lam))
    cavity_first = 2*np.arctan(.5*.125*np.pi*np.sqrt(2.)/32.)
    defect = maxabs(phase(value)-phase(wrong))
    if defect < 1e-8:
        raise AssertionError("Ignoring Gram cross terms had no resolved effect")
    return dict(eigenvalue_relative_error=agree, reconstructed_mode_error=residual,
                first_midpoint_phases=phase(value[:5]).tolist(),
                old_first_midpoint_phases=phase(reference[:5]).tolist(),
                continuum_lowest_nonzero_phase=float(cavity_first),
                modes_below_half_continuum=int(np.count_nonzero(phase(value)<.5*cavity_first)),
                omitted_cross_term_phase_error=defect,
                relative_old_phase_difference=maxabs((phase(value)-phase(reference))/phase(reference)))


def test_vacuum_path(mesh, trial, mass, curl, nt, patch_name):
    """Deliver one prescribed signed current impulse and evolve 8 quiet steps.

    In energy coordinates the Ampère kick is -4*pi integral Psi^T dx.
    The weak charge change for gradient test columns is the matching
    difference in scalar shape. The exact proof uses the symmetry of
    midpoint equations, checked independently here from endpoint states.
    The same measured current enters the work ledger. No contact root
    depends on a field in this machine-verification test.
    """
    crossing = {"uniform": 0., "central": -8., "shifted": 0., "wall": 0.}[patch_name]
    start = np.asarray([crossing-1.75, .5, .375])
    finish = np.asarray([crossing+.625, 1.125, .625])
    vec, grad = mesh.path(start, finish)
    w0, _ = mesh.evaluate(mesh.leaf(start), start)
    w1, _ = mesh.evaluate(mesh.leaf(finish), finish)
    diff = (w1-w0)[mesh.free_s]
    dt = .125
    l = np.column_stack([curl, np.zeros((curl.shape[0], len(diff)))])
    update = linalg.cho_factor(mass + .25*dt*dt*(l.T @ l))
    continuity = maxabs(grad[mesh.free_s]-diff)
    j = np.r_[trial.T @ vec[mesh.free_e], grad[mesh.free_s]]
    def advance(e, b, source):
        em = linalg.cho_solve(update, mass @ e + .5*dt*(l.T @ b)-2*np.pi*source)
        return 2*em-e, b-dt*(l @ em), em
    zero_e = np.zeros(len(j))
    zero_b = np.zeros(curl.shape[0])
    runs = {}
    for sign in (-1,1):
        expected = linalg.solve(mass[nt:, nt:], -4*np.pi*sign*diff, assume_a="pos")
        e,b = zero_e.copy(),zero_b.copy()
        peak_work = peak_drift = 0.
        for step in range(9):
            source = sign*j if step == 0 else zero_e
            e_next,b_next,em = advance(e, b, source)
            before = e @ mass @ e+b @ b
            after = e_next @ mass @ e_next+b_next @ b_next
            if step == 0:
                scale = after
            # Units before division by 8*pi. Field energy loss equals
            # 8*pi times integrated electric work on the current.
            peak_work = max(peak_work, abs(after-before+8*np.pi*(em @ source))/scale)
            peak_drift = max(peak_drift, abs(after-scale)/scale)
            e,b = e_next,b_next
        held = linalg.solve(mass[nt:, nt:], mass[nt:] @ e, assume_a="pos")
        dynamic = np.linalg.norm(held-expected)/np.linalg.norm(expected)
        held_charge = np.linalg.norm(-mass[nt:] @ e/(4*np.pi)-sign*diff)/np.linalg.norm(diff)
        if max(dynamic, held_charge, continuity, peak_work, peak_drift) > TOL:
            raise AssertionError("Prescribed impulse violates charge or work identity")
        runs[sign] = dict(held_relative_error=float(dynamic), held_charge_relative_error=held_charge,
                          max_relative_work_error=peak_work, max_relative_energy_drift=peak_drift)
    missing,_,_ = advance(zero_e, zero_b, zero_e)
    missing_error = np.linalg.norm(-mass[nt:] @ missing/(4*np.pi)-diff)/np.linalg.norm(diff)
    if missing_error < 100*TOL:
        raise AssertionError("Omitted field current evaded held-charge gate")
    start_h, end_h = mesh.h[[mesh.leaf(start), mesh.leaf(finish)]]
    return dict(path_leaves_differ=bool(mesh.leaf(start)!=mesh.leaf(finish)), continuity=continuity,
                initial_leaf_width=start_h, final_leaf_width=end_h, signed_runs=runs,
                omitted_impulse_relative_error=missing_error)


def test_affine(constant, gradient, point, weight, centre_x):
    """Measure provably representable affine fields and a model limitation.

    A constant may be supplied by the wall lift. Grad(x*y), Grad(y*z)
    and Grad(z*x) follow from Q1 exactly on this box. Conversely the
    zero-curl part Grad(Q1) cannot give E_x=x on one leaf since its x
    derivative is independent of x there. Use the exact L2 shortcut to
    record that best admissible affine-field error as a diagnostic.
    """
    x,y,z = point.T
    zeros = np.zeros_like(x)
    ones = np.ones_like(x)
    test = [np.column_stack([ones, 2*ones, -ones]), np.column_stack([y,x,zeros]),
            np.column_stack([zeros,z,y]), np.column_stack([z,zeros,x])]
    coeff = [constant, gradient[:, 0], gradient[:, 1], gradient[:, 2]]
    # Both fields include their matching nonzero scalar wall lift. No
    # projection of arbitrary analytic electric wall samples is used.
    error = max(maxabs(np.asarray(k).ravel()-t.ravel()) for k,t in zip(coeff,test))
    if error > TOL:
        raise AssertionError("Constant or representable affine response")
    # The best cellwise approximation independent of x is its transverse
    # function plus the exact x average at the cell centre. Requiring shared
    # scalar coefficients may increase this error.
    remaining = np.column_stack([x-centre_x, zeros, zeros])
    axial_lower_bound = rms(remaining, weight)/rms(np.column_stack([x,zeros,zeros]), weight)
    return dict(representable_max_error=error, axial_affine_zero_curl_relative_lower_bound=axial_lower_bound)


def force_probes(mesh, mass, other, reference_mass):
    """Self-force from a CIC scalar point source in a grounded cavity.

    U = (Q*phi(x))/2. Since phi is a symmetric linear solve of the source,
    -dU/dx equals -Q gather(grad phi). The direct, energy-based comparator
    differentiates the scalar functional independently on each leaf.
    A centred reference across all faces stays separate from this
    identity. It estimates physical-image plus numerical force.
    """
    solve = linalg.cho_factor(mass)
    ref = linalg.cho_factor(reference_mass)
    step = 2**-13 * min(mesh.h)
    error = excess = signed_kick = 0.
    samples = 0
    state = []
    # For a centred patch x=+8 is an interface. The chosen y,z offsets
    # cover a face, near an edge and near a corner in all axis rotations.
    # Also record positions inside and just outside a radius-four sphere.
    paths = ((8., .625, .875), (8., 7.625, .875), (8., 7.625, 7.875), (4., .25, .375))
    for axis in AXES:
        for path in paths:
            offset = np.roll(path, axis).astype(float)
            unit = np.eye(3)[axis]
            def score(owner, point, factor):
                w, g = owner.evaluate(owner.leaf(point), point)
                a = w[owner.free_s]
                phi = 4*np.pi*linalg.cho_solve(factor, a)
                return .5*a @ phi, -(g[:,owner.free_s] @ phi)
            local = []
            for k in range(-16,16):
                # Half-increment offsets put the derivative stencil on an
                # open leaf even where a fixture centre is on a face.
                point = offset + (k+.5)*min(mesh.h)/16*unit
                en, force = score(mesh, point, solve)
                _, fine = score(other, point, ref)
                for d in AXES:
                    variation = np.eye(3)[d]
                    e0, _ = score(mesh, point-step*variation, solve)
                    e1, _ = score(mesh, point+step*variation, solve)
                    error = max(error, abs(force[d]+(e1-e0)/(2*step)))
                excess = max(excess, maxabs(force-fine))
                local.append((float(np.dot(point,unit)), float((force-fine) @ unit)))
                samples += 1
            signed_kick = max(signed_kick, abs(float(np.trapz(
                [v for _,v in local], [s for s,_ in local]
            ))))
            lower = offset-2*step*unit
            upper = offset+2*step*unit
            _, left = score(mesh, lower, solve)
            _, right = score(mesh, upper, solve)
            state.append(maxabs(right-left))
    if error > TOL:
        raise AssertionError(f"Electrostatic self force fails energy derivative: {error}")
    return dict(count=samples, max_force_derivative_error=error, max_force_excess_vs_uniform_fine=excess,
                max_sampled_jump=max(state), max_integrated_excess_force_per_unit_path_speed=signed_kick)


def audit(mesh, companion, fine_stiffness, patch_name):
    N, G, x, weight, independent_curl = mesh.assemble(2)
    alt_N, alt_G, _, alt_weight, really_independent_curl = mesh.assemble(3)
    VBhalf = np.repeat(np.sqrt(mesh.v), 3)
    L = mesh.curl[:, mesh.free_e] * VBhalf[:, None]
    T, (nt, smallest_curl, rejected_curl) = transverse_columns(L, mesh.d[mesh.free_e])
    # Analytic Grad(xy), Grad(yz), Grad(zx), and the constant field.
    sc = mesh.xyz.T
    psi = G @ np.column_stack([sc[0]*sc[1], sc[1]*sc[2], sc[2]*sc[0]])
    constant = N @ np.tile([1., 2., -1.], mesh.ns)
    local_centre = np.repeat(mesh.lower[:, 0]+.5*mesh.h, 8)
    affine = test_affine(constant, psi, x, weight, local_centre)
    regular = N[:, mesh.free_e] @ T
    free_grad = G[:, mesh.free_s].toarray()
    physical = np.column_stack([regular, free_grad])
    m = physical.T @ (weight[:,None]*physical)
    another = np.column_stack([alt_N[:, mesh.free_e] @ T, alt_G[:,mesh.free_s].toarray()])
    m_ref = another.T @ (alt_weight[:,None]*another)
    mass_agree = maxabs(m-m_ref)/maxabs(m_ref)
    mass_spectrum = linalg.eigvalsh(m)
    _, r, _ = linalg.qr(L, mode="economic", pivoting=True)
    independent_rank, *_ = rank_and_gap(np.abs(np.diag(r)))
    ng = int(np.count_nonzero(mesh.free_s))
    rs, least_grad, bad_grad = rank_and_gap(linalg.svdvals(weight[:,None]**.5*free_grad))
    if rs != ng or nt != independent_rank or np.min(mass_spectrum) <= 0:
        raise AssertionError("Enrichment rank or mass")
    c = L @ T
    rank_c, *_ = rank_and_gap(linalg.svdvals(c))
    curl_err = max(maxabs(mesh.curl-independent_curl), maxabs(mesh.curl-really_independent_curl))
    if rank_c != nt or max(mass_agree, curl_err) > TOL:
        raise AssertionError("Curl rank or independent quadrature")
    # Compact topology/order control for a lost hanging-node transpose.
    # Removing one hanging contribution preserves linear curl matrix sizes
    # but breaks the independently integrated physical curl.
    hanging = np.flatnonzero(np.diff(mesh.trace.indptr) > 1)
    fault = 0.
    if hanging.size:
        row = hanging[0]
        node = mesh.trace.indices[mesh.trace.indptr[row]]
        leaf, corner = divmod(row, 8)
        c0 = mesh.curl[3*leaf:3*leaf+3, 3*node:3*node+3].copy()
        c0[0,2] -= (2*CORNERS[corner,1]-1)*mesh.trace[row,node]/(4*mesh.h[leaf])
        fault = maxabs(c0-independent_curl[3*leaf:3*leaf+3, 3*node:3*node+3])
        if fault < 1e-3:
            raise AssertionError("Dropped hanging contribution invisible")
    poses = wall_checks(mesh, m[nt:,nt:])
    electric = np.sin(np.arange(physical.shape[1])*.425)
    point_gather = physical[9:12]  # one point, all physical components
    current = np.array([.75, -1., 1.5])
    work = abs(electric @ (point_gather.T @ current)-current @ (point_gather @ electric))
    if work > TOL:
        raise AssertionError("Scatter and gather are not power adjoints")
    return dict(
        pec_algebra_status="PASS", leaves=mesh.nc, nodes=mesh.ns,
        original_pec_free_electric=int(mesh.free_e.sum()), original_wind_free_electric=int(mesh.wind_free.sum()),
        original_pec_curl_nullity=int(mesh.free_e.sum())-nt, gradient_rank=rs,
        enriched_free_electric=nt+ng, enriched_pec_curl_nullity=nt+ng-rank_c,
        curl_rank_gap=[smallest_curl, rejected_curl], gradient_rank_gap=[least_grad,bad_grad],
        full_mass_condition=float(mass_spectrum[-1]/mass_spectrum[0]),
        physical_curl_oracle_error=curl_err, hanging_fault_error=fault, mass_quadrature_agreement=mass_agree,
        gram_cross_block_relative_norm=float(linalg.norm(m[:nt,nt:])/linalg.norm(m)),
        transpose_work_error=work,
        wall=poses, affine=affine, scalar_complex=check_scalar_complex(mesh),
        manufactured=manufactured_solution(mesh, G, weight, alt_G, alt_weight, m[nt:,nt:]),
        dispersion=test_dispersion(c, T.T @ (mesh.d[mesh.free_e,None]*T), m, nt),
        prescribed_impulse=test_vacuum_path(mesh, T, m, c, nt, patch_name),
        self_force=force_probes(mesh, m[nt:,nt:], companion, fine_stiffness))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coarse_count", type=int)
    parser.add_argument("uniform_fine", type=Path)
    parser.add_argument("exports", type=Path, nargs="+")
    args = parser.parse_args()
    fine = Mesh(args.uniform_fine, args.coarse_count)
    _, gq, _, weight, _ = fine.assemble(3)
    g = gq[:, fine.free_s].toarray()
    stiffness = g.T @ (weight[:,None]*g)
    result = {}
    for path in args.exports:
        mesh = Mesh(path, args.coarse_count)
        result[path.stem] = audit(mesh, fine, stiffness, path.stem)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
