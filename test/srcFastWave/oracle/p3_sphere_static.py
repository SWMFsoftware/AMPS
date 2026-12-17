#!/usr/bin/env python3
"""Independent static insulating-shell oracle on the AMPS scalar chart.

No mover or candidate field solver is called. Read only leaf geometry and
scalar hanging constraints from a B1 export. Form the scalar stiffness and
wall projection by separate quadrature. All lengths, potentials, electric
fields and charges are Gaussian NORM in the sphere rest frame.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.fft import dstn
from scipy.sparse.linalg import LinearOperator, cg, splu

from p3_b1_forms import CORNERS, HALF, PATCH, ScalarChart, fold, hats, rule


RADIUS = 4.
FOUR_PI = 4.*np.pi
SHELLS = {
    "positive": (1., None),
    "negative": (-1., None),
    "dipole_x": (1., np.array([1., 0., 0.])),
    "dipole_y": (1., np.array([0., 1., 0.])),
    "dipole_z": (1., np.array([0., 0., 1.])),
}
TOL = 1.e-11


def shell_fields(points, amplitude, axis):
    """Continuous phi and the two physical E traces of a thin charge sheet."""
    radius = np.linalg.norm(points, axis=-1)
    exterior = radius > RADIUS
    denominator = np.maximum(radius, RADIUS)
    if axis is None:
        phi = amplitude/denominator
        field = amplitude*points/denominator[..., None]**3
        return phi, field*exterior[..., None]
    dot = points@axis
    scale = (RADIUS/denominator)**3
    phi = amplitude*dot*scale
    exterior_field = -axis + 3*points*(dot/denominator**2)[..., None]
    field = amplitude*scale[..., None]*np.where(exterior[..., None], exterior_field, -axis)
    return phi, field


def intervals(breaks, order, smooth=False):
    """Map a Legendre rule onto each listed segment.

    Smooth the latitude at both ends, where an azimuth intersection can
    appear as sqrt(latitude - endpoint) when a ring grazes a mesh plane.
    """
    p, w = np.polynomial.legendre.leggauss(order)
    mid = (breaks[1:]+breaks[:-1])/2
    half = (breaks[1:]-breaks[:-1])/2
    if smooth:
        w = w*(np.pi/2)*np.cos(p*np.pi/2)
        p = np.sin(p*np.pi/2)
    return (mid[:, None]+half[:, None]*p).ravel(), (half[:, None]*w).ravel()


def shell_rule(spacing, order):
    """Integrate spherical panels whose edges track intersections with leaves.

    Extend finest-grid planes across the entire sphere. This can split one
    coarse leaf into several integration panels without changing its basis.
    For each latitude ring, split the azimuth wherever x or y reaches such
    a plane. In latitude split at z planes, tangencies to x or y planes and
    intersections with grid edges. The area element in latitude and azimuth
    is R^2 cos(latitude). Keeping these breakpoints prevents a low-order
    donor shape from changing just inside a quadrature panel at AMR faces.
    """
    interior = spacing*np.arange(-int(np.ceil(RADIUS/spacing))+1,
                                 int(np.ceil(RADIUS/spacing)))
    radius_xy = np.hypot(interior[:, None], interior[None, :]).ravel()
    tilted = np.arccos(np.minimum(1., radius_xy/RADIUS))
    latitude_breaks = np.unique(np.r_[[-np.pi/2, np.pi/2],
                                      np.arcsin(interior/RADIUS), tilted, -tilted])
    lats, lat_weights = intervals(latitude_breaks, order, smooth=True)
    points, areas = [], []
    for lat, weight in zip(lats, lat_weights):
        rho = RADIUS*np.cos(lat)
        ordinates = interior[abs(interior) < rho]/rho
        from_x = np.arccos(ordinates)
        from_y = np.arcsin(ordinates)
        angles = np.unique(np.r_[np.linspace(0, 2*np.pi, 9), from_x,
                                 2*np.pi-from_x, np.remainder(from_y, 2*np.pi),
                                 np.pi-from_y])
        phi, phi_weights = intervals(angles, order)
        points.append(np.column_stack((rho*np.cos(phi), rho*np.sin(phi),
                                       np.full(len(phi), RADIUS*np.sin(lat)))))
        areas.append(weight*RADIUS*rho*phi_weights)
    return np.concatenate(points), np.concatenate(areas)


class PoissonOracle:
    """Independent conforming Q1 solve with projected analytic wall potential."""

    def __init__(self, mesh, *, factor_ordering="COLAMD"):
        self.mesh = mesh
        self.tick = min(mesh.h)
        n = round(2*HALF/self.tick)
        self.leaves = np.full((n,n,n), -1, np.int32)
        starts = np.rint((mesh.lower+HALF)/self.tick).astype(int)
        sizes = np.rint(mesh.h/self.tick).astype(int)
        for leaf, ((i,j,k), width) in enumerate(zip(starts, sizes)):
            slab = self.leaves[i:i+width,j:j+width,k:k+width]
            if np.any(slab != -1):
                raise ValueError("overlapping leaves")
            slab[:] = leaf
        if self.leaves.min() != 0:
            raise ValueError("uncovered physical volume")
        # The derivative tensor is exact by two-point Gauss in each axis.
        # 3-D scaling of the leaf integral for each gradient product is h.
        points, weights = rule(2)
        _, grad = hats(points)
        stiffness = np.einsum('g,gid,gjd->ij', weights, grad, grad)
        self.stiffness = fold(mesh.trace, stiffness, mesh.h)
        self.free = np.flatnonzero(mesh.free_s)
        self.wall = np.flatnonzero(~mesh.free_s)
        self.aa = self.stiffness[self.free][:, self.free].tocsc()
        self.ab = self.stiffness[self.free][:, self.wall].tocsr()
        # Direct sparse factors provide the compact oracle. On the parent
        # refinement grids, 3-D factor fill can dominate memory. For these
        # larger SPD scalar problems use Jacobi CG and reapply the original
        # rows before accepting a reference. No iterative output is reused
        # as the left-hand side in the residual check.
        self.factor = splu(self.aa, permc_spec=factor_ordering) if len(self.free)<=65536 else None
        self.separable = None
        if self.factor is None:
            n = round(2*HALF/self.tick)-1
            if np.ptp(mesh.h)==0 and len(self.free)==n**3:
                # Dirichlet line stiffness and mass have the same sine
                # eigenvectors. Their tensor products give the exact
                # uniform finite-element inverse without sparse fill.
                ijk = np.rint((mesh.xyz[self.free]+HALF)/self.tick).astype(int)-1
                rows = np.ravel_multi_index(ijk.T,(n,n,n))
                if len(np.unique(rows))!=n**3:
                    raise ValueError("uniform sine solve chart is incomplete")
                angle = np.pi*np.arange(1,n+1)/(n+1)
                k = 2-2*np.cos(angle)
                m = 2/3+np.cos(angle)/3
                eig = self.tick*(k[:,None,None]*m[None,:,None]*m[None,None,:]
                                +m[:,None,None]*k[None,:,None]*m[None,None,:]
                                +m[:,None,None]*m[None,:,None]*k[None,None,:])
                self.separable = rows,eig
            else:
                diagonal = self.aa.diagonal()
                self.preconditioner = LinearOperator(self.aa.shape, matvec=lambda v: v/diagonal)
        self.prepare_wall()

    def locate(self, points):
        tick = np.floor((points+HALF)/self.tick).astype(int)
        if np.any(tick < 0) or np.any(tick > self.leaves.shape[0]):
            raise ValueError("probe outside the cube")
        return self.leaves[tuple(np.minimum(tick, self.leaves.shape[0]-1).T)]

    def prepare_wall(self):
        """L2 project the scalar trace, so E=-grad(phi) has compatible circulation.

        Integrate on each physical wall leaf face. Its four scalar nodal
        values are constrained by the same trace as the interior elements.
        The restriction includes hanging columns if a face is refined.
        """
        xi, wi = np.polynomial.legendre.leggauss(4)
        uv = np.stack(np.meshgrid((xi+1)/2, (xi+1)/2, indexing="ij"), -1).reshape(-1,2)
        weights = (wi[:, None]*wi[None, :]).ravel()/4
        chart, mesh = [], self.mesh
        offset = np.arange(8)
        for direction in range(3):
            for side in (0,1):
                leaves = np.flatnonzero(mesh.lower[:,direction]+side*mesh.h == (2*side-1)*HALF)
                local = np.full((len(uv),3), side, dtype=float)
                local[:,[i for i in range(3) if i != direction]] = uv
                basis, _ = hats(local)
                tracing = mesh.trace[(8*leaves[:,None]+offset).ravel()][:,self.wall]
                wall_samples = mesh.lower[leaves,None,:]+mesh.h[leaves,None,None]*local
                chart.append((leaves, basis, tracing.tocsr(), wall_samples.reshape(-1,3)))
        self.wall_chart, self.wall_weights = chart, weights
        surface_mass = sum(fold(tracing, (basis.T*weights)@basis,
                                mesh.h[leaves]**2) for leaves,basis,tracing,_ in chart)
        self.wall_factor = splu(surface_mass.tocsc())

    def project_wall(self, spec):
        rhs = np.zeros(len(self.wall))
        for leaves, basis, tracing, samples in self.wall_chart:
            phi, _ = shell_fields(samples, *spec)
            local = ((phi.reshape(len(leaves),-1)*self.wall_weights)@basis
                     * self.mesh.h[leaves,None]**2)
            rhs += tracing.T@local.ravel()
        return self.wall_factor.solve(rhs)

    def shell_loads(self, order):
        """Four independent loads from sigma times each constrained nodal hat."""
        points, areas = shell_rule(self.tick, order)
        mesh = self.mesh
        leaves = self.locate(points)
        values, _ = hats((points-mesh.lower[leaves])/mesh.h[leaves,None])
        bins = 8*leaves[:,None]+np.arange(8)
        densities = np.column_stack((np.full(len(points), 1/(FOUR_PI*RADIUS**2)),
                                     3*points/(FOUR_PI*RADIUS)))
        loads = [
            mesh.trace.T@np.bincount(bins.ravel(), (values*(areas*density)[:,None]).ravel(),
                                    minlength=8*mesh.nc) for density in densities.T
        ]
        return dict(zip(("positive","dipole_x","dipole_y","dipole_z"),loads))

    def solve(self, q, wall):
        phi = np.zeros(self.mesh.ns)
        phi[self.wall] = wall
        rhs = FOUR_PI*q[self.free]-self.ab@wall
        if self.factor is not None:
            phi[self.free] = self.factor.solve(rhs)
        elif self.separable is not None:
            rows,eig = self.separable
            grid = np.empty(len(rows))
            grid[rows] = rhs
            value = dstn(dstn(grid.reshape(eig.shape),type=1,norm="ortho")/eig,
                        type=1,norm="ortho").ravel()[rows]
            if np.linalg.norm(self.aa@value-rhs)>TOL*np.linalg.norm(rhs):
                raise ValueError("independent uniform sine solve residual")
            phi[self.free] = value
        else:
            try:
                value,info = cg(self.aa,rhs,M=self.preconditioner,rtol=2e-13,atol=0.,maxiter=4000)
            except TypeError:  # SciPy prior to 1.12 spells the relative tolerance tol.
                value,info = cg(self.aa,rhs,M=self.preconditioner,tol=2e-13,atol=0.,maxiter=4000)
            if info or np.linalg.norm(self.aa@value-rhs)>TOL*np.linalg.norm(rhs):
                raise ValueError("independent shell Poisson residual or iteration cap")
            phi[self.free] = value
        return phi

    def sample(self, phi, points):
        leaves = self.locate(points)
        # Expand through the constrained trace before differentiating the local
        # polynomial. Ownership matters only for gradient probes on a leaf
        # face. Common off-face sample locations avoid an arbitrary side.
        corner = (self.mesh.trace@phi).reshape(-1,8)
        _, grad = hats((points-self.mesh.lower[leaves])/self.mesh.h[leaves,None])
        return -np.einsum('gi,gid->gd', corner[leaves], grad)/self.mesh.h[leaves,None]


def probes(geometry, first_band):
    """Fixed spatial samples shared by every spacing and companion mesh."""
    grid = np.arange(-12.,12.,.375)+.117
    x = np.stack(np.meshgrid(grid,grid,grid,indexing='ij'),-1).reshape(-1,3)
    radius = np.linalg.norm(x,axis=1)
    groups = {
        "interior": radius < .5*RADIUS,
        "exterior": (radius > 1.25*RADIUS)&(radius < 1.75*RADIUS),
        "first_exterior": (radius > RADIUS)&(radius < RADIUS+first_band),
    }
    if geometry in PATCH:
        low, high = map(np.asarray,PATCH[geometry])
        inside = np.all((x > low)&(x < high), axis=1)
        proximity = np.minimum(abs(x-low),abs(x-high)).min(axis=1)
        extended = np.all((x > low-first_band)&(x < high+first_band), axis=1)
        for name, side in (("coarse",~inside),("fine",inside)):
            groups["interface_"+name] = extended&side&(proximity < first_band)
        # Distance to the box surface is the nearest face inside the
        # patch and the Euclidean distance to the box outside it. Both
        # resolution pairs use this fixed two-unit clearance from the
        # coarse interface and avoid the outer wall. The smooth fine
        # region and smooth coarse exterior have independent rate gates.
        distance_outside = np.linalg.norm(np.maximum(0.,np.maximum(low-x,x-high)),axis=1)
        smooth = (radius < .5*RADIUS)|((radius > 1.25*RADIUS)&(radius < 1.75*RADIUS))
        groups["far_fine"] = inside&(proximity>=2)&smooth
        groups["far_coarse"] = ~inside&(distance_outside>=2)&(radius>1.25*RADIUS)
    selected = np.logical_or.reduce(list(groups.values()))
    return x[selected], {key: mask[selected] for key, mask in groups.items()}


def cap_flux(oracle, phi, spec, width, axis):
    """Flux through radial cap faces and the conical side, scaled by 4*pi.

    The cap selects normals within 60 degrees of a Cartesian axis. The
    conical normal points toward larger polar angle. Nodes are midpoint
    panels on the fixed physical cap. Refine independently of source scatter.
    """
    def direction(mu, azimuth):
        tangents = np.sqrt(1-mu**2)
        local = np.stack((tangents*np.cos(azimuth),tangents*np.sin(azimuth),mu),-1)
        return np.roll(local, axis-2, axis=-1)

    amplitude, dipole = spec
    mu_min = .5
    ideal = amplitude*(1-mu_min)/2 if dipole is None else (
        3*amplitude*RADIUS**2*(1-mu_min**2)*dipole[axis]/4
    )
    sums = []
    analytic = []
    for order in (6,12):
        azimuth, da = intervals(np.linspace(0,2*np.pi,65),order)
        mu, dm = intervals(np.linspace(mu_min,1.,17),order)
        mm, aa = np.meshgrid(mu,azimuth,indexing='ij')
        unit = direction(mm.ravel(),aa.ravel())
        weights = (dm[:,None]*da).ravel()
        radial = []
        radial_analytic = []
        for sign in (-1,1):
            rad = RADIUS+sign*width
            values = oracle.sample(phi, rad*unit)
            radial.append(float(sign*rad**2*np.sum(weights*np.einsum('gd,gd->g',values,unit))))
            exact = shell_fields(rad*unit,*spec)[1]
            radial_analytic.append(float(sign*rad**2*np.sum(weights*np.einsum('gd,gd->g',exact,unit))))
        # Split the side at the charged sheet. Its area is r sin(theta) dr da.
        radius, dr = intervals(np.linspace(RADIUS-width,RADIUS+width,33),order)
        unit = direction(np.full(len(azimuth),mu_min),azimuth)
        sp = np.sqrt(1-mu_min**2)
        side_normal = np.roll(np.column_stack((mu_min*np.cos(azimuth),mu_min*np.sin(azimuth),
                                               np.full(len(azimuth),-sp))),axis-2,axis=-1)
        side_x = (radius[:,None,None]*unit).reshape(-1,3)
        side_weight = dr[:,None]*radius[:,None]*sp*da

        def side_flux(vectors):
            return np.sum(side_weight*np.einsum('rad,ad->ra',vectors.reshape(len(radius),-1,3),
                                                side_normal))

        side = side_flux(oracle.sample(phi,side_x))
        exact_side = side_flux(shell_fields(side_x,*spec)[1])
        sums.append(np.array([*radial,side])/FOUR_PI)
        analytic.append(float((sum(radial_analytic)+exact_side)/FOUR_PI))
    if max(abs(value-ideal) for value in analytic) > TOL:
        raise ValueError("analytic closed-cap flux mismatch")
    return {"radial_inner":float(sums[-1][0]),"radial_outer":float(sums[-1][1]),
            "lateral":float(sums[-1][2]),"net":float(sums[-1].sum()),
            "analytic_charge":float(ideal),
            "analytic_cap_flux_check":analytic[-1],
            "quadrature_variation":float(np.linalg.norm(sums[-1]-sums[0],ord=1))}


def describe(path, count, geometry, width, reference=None):
    mesh = ScalarChart(path,count)
    if geometry in PATCH:
        low, high = map(np.asarray,PATCH[geometry])
        centre = mesh.lower+mesh.h[:,None]/2
        refined = np.all((centre > low)&(centre < high),axis=1)
        if not refined.any() or not np.array_equal(refined,mesh.h==min(mesh.h)):
            raise ValueError("export does not match the requested refined patch")
        if max(mesh.h) != 2*min(mesh.h):
            raise ValueError("source map must be a fixed 2:1 chart")
    elif min(mesh.h) != max(mesh.h):
        raise ValueError("expected uniform geometry")
    if width < max(mesh.h):
        raise ValueError("cap half-width must span at least a coarse cell")
    oracle = PoissonOracle(mesh)
    lo = oracle.shell_loads(12)
    hi = oracle.shell_loads(16)
    x, masks = probes(geometry,width)
    report = {}
    # A linked initializer can be tested against these independently solved
    # coefficients and common physical probes. Do not load them as its state.
    snapshot = dict(master_xyz=mesh.xyz, leaf_lower=mesh.lower, leaf_width=mesh.h,
                    free_indices=oracle.free, wall_indices=oracle.wall, probes=x)
    for name,spec in SHELLS.items():
        q = -hi["positive"] if name=="negative" else hi[name]
        coarse_q = -lo["positive"] if name=="negative" else lo[name]
        value, axis = spec
        total_expected = value if axis is None else 0.
        first_expected = np.zeros(3) if axis is None else value*RADIUS**3*axis
        total_err = abs(q.sum()-total_expected)
        first_err = float(np.max(np.abs(q@mesh.xyz-first_expected)))
        wall = oracle.project_wall(spec)
        phi = oracle.solve(q,wall)
        residual = oracle.aa@phi[oracle.free]+oracle.ab@wall-FOUR_PI*q[oracle.free]
        scale = max(np.max(np.abs(FOUR_PI*q)),1.)
        balance = float(np.linalg.norm(residual,ord=np.inf)/scale)
        sampled = oracle.sample(phi,x)
        error = sampled-shell_fields(x,*spec)[1]
        if reference is not None:
            snapshot[name+"_phi"] = phi
            snapshot[name+"_weak_charge"] = q
            snapshot[name+"_field_at_probes"] = sampled
        field_scale = 1/RADIUS**2 if axis is None else 1.
        fields = {}
        radius = np.linalg.norm(x,axis=1)
        unit = x/radius[:,None]
        normal = np.einsum('gd,gd->g',error,unit)
        tangent_squared = np.maximum(0.,np.sum(error*error,axis=1)-normal**2)
        for key, mask in masks.items():
            count_mask = int(mask.sum())
            if count_mask < 8 and not key.startswith("far_"):
                raise ValueError(f"insufficient probes in {key}")
            if count_mask < 8 or any(len(np.unique(x[mask,i]))<2 for i in range(3)):
                fields[key] = dict(count=count_mask,status="SKIPPED")
                continue
            fields[key] = dict(count=count_mask,
                               vector=float(np.linalg.norm(error[mask])/(np.sqrt(count_mask)*field_scale)),
                               radial=float(np.linalg.norm(normal[mask])/(np.sqrt(count_mask)*field_scale)),
                               tangential=float(np.sqrt(tangent_squared[mask].mean())/field_scale))
        faults = {}
        for fault,multiplier in (("omitted",0),("reversed",-1),("duplicated",2)):
            wrong = oracle.solve(multiplier*q,wall)
            miss = (oracle.stiffness@wrong-FOUR_PI*q)[oracle.free]
            faults[fault] = float(np.linalg.norm(miss,ord=np.inf)/scale)
        if max(total_err,first_err,balance) > TOL or min(faults.values()) <= TOL:
            raise ValueError(f"oracle balance or fault detection failure for {name}: "
                             f"{total_err=}, {first_err=}, {balance=}, {faults=}")
        report[name] = dict(source_total=float(q.sum()), source_first_moment=(q@mesh.xyz).tolist(),
                            source_moment_max_error=max(float(total_err),first_err),
                            surface_scatter_change=float(np.linalg.norm(q-coarse_q)/np.linalg.norm(q)),
                            poisson_residual=balance, source_fault_residuals=faults,
                            rms_relative_to_field_scale=fields,
                            cap_flux_over_four_pi=cap_flux(oracle,phi,spec,width,0))
    # Scalar traces integrate to zero around a closed loop by telescoping.
    # A vector lift that samples analytic E and linearly interpolates it
    # loses this property in general. Use an asymmetric loop on x=+HALF.
    loop = np.array([[HALF,1.,2.],[HALF,5.,2.],[HALF,5.,5.],[HALF,1.,5.]])
    spec = SHELLS["dipole_y"]
    scalar, electric = shell_fields(loop,*spec)
    gradient_circulation = float(np.sum(scalar - np.roll(scalar,-1)))
    sampled_circulation = float(np.sum(.5*(electric+np.roll(electric,-1,axis=0))*
                                        (np.roll(loop,-1,axis=0)-loop)))
    if abs(gradient_circulation) > TOL or abs(sampled_circulation) <= TOL:
        raise ValueError("incompatible wall fault missed")
    if reference is not None:
        np.savez_compressed(reference,**snapshot)
    return dict(geometry=geometry,leaf_count=mesh.nc,coarse_width=float(max(mesh.h)),
                finest_width=float(min(mesh.h)), free_scalar_nodes=len(oracle.free),
                wall_scalar_nodes=len(oracle.wall), cap_half_width=width,
                export_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                wall_fault=dict(compatible=gradient_circulation,sampled_vector=sampled_circulation),
                shells=report)


def far_rates(geometry, coarse_chart, fine_chart):
    """Evaluate two fixed smooth regions using the same physical probes."""
    probes_xyz, regions = probes(geometry,2.)
    estimates = []
    for chart,count in ((coarse_chart,32),(fine_chart,64)):
        oracle = PoissonOracle(ScalarChart(chart,count))
        low, high = oracle.shell_loads(12),oracle.shell_loads(16)
        values = {}
        for shell,spec in SHELLS.items():
            key = "positive" if shell=="negative" else shell
            sign = -1. if shell=="negative" else 1.
            wall = oracle.project_wall(spec)
            theory = shell_fields(probes_xyz,*spec)[1]
            field = oracle.sample(oracle.solve(sign*high[key],wall),probes_xyz)
            uncertainty = field-oracle.sample(oracle.solve(sign*low[key],wall),probes_xyz)
            values[shell] = {}
            for label in ("far_fine","far_coarse"):
                mask = regions[label]
                count_probes = int(mask.sum())
                if count_probes<8 or any(len(np.unique(probes_xyz[mask,i]))<2 for i in range(3)):
                    values[shell][label] = dict(count=count_probes,status="SKIPPED")
                    continue
                rms = lambda v: float(np.linalg.norm(v[mask])/np.sqrt(count_probes))
                values[shell][label] = dict(count=count_probes,error=rms(field-theory),
                                             quadrature_delta=rms(uncertainty))
        estimates.append(values)
    rows = {}
    for shell in SHELLS:
        rows[shell] = {}
        for region in ("far_fine","far_coarse"):
            first,last = (data[shell][region] for data in estimates)
            result = dict(parent=first,refined=last)
            if "error" not in first or "error" not in last:
                result["status"] = "SKIPPED"
            else:
                factor = first["error"]/last["error"]
                resolved = max(first["quadrature_delta"],last["quadrature_delta"]) < .1*abs(
                    first["error"]-last["error"])
                result.update(factor=factor,status=("PASS" if factor>=2 else "FAIL") if resolved else "SKIPPED")
            rows[shell][region] = result
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("export", type=Path)
    parser.add_argument("count", type=int, help="coarse count along a 32-unit wall")
    parser.add_argument("geometry", choices=("uniform","fine","central","shifted"))
    parser.add_argument("--band", type=float, default=2.,
                        help="fixed radial half-width for caps and physical comparison band")
    parser.add_argument("--reference", type=Path, help="optional NPZ of independently solved states")
    args = parser.parse_args()
    if args.count < 1:
        parser.error("count must be positive")
    if not 0 < args.band < RADIUS:
        parser.error("band must give a positive inner radius")
    print(json.dumps(describe(args.export,args.count,args.geometry,args.band,args.reference),indent=2))


if __name__=="__main__":
    main()
