"""Independent sparse oracle for the bounded AMPS cochain crossing cards.

The reference takes a launch, physical leaf catalogue and exact tensor
trace rules. It does not use measured particle paths or assembled fields
to evolve the expected solution. A second ledger evaluates measured
states against the original Maxwell equations.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import gmres

import fo_amr_cochain_transfer as cochain
from fo_amr_linked_audit import mesh_geometry
from fo_amr_linked_vacuum import launch_potential
from fo_amr_particle_work import particle_row


ATOL, RTOL = 2e-13, 2e-11
TICK = .25
Q = np.tile([-1., 1.], 4)
M = np.tile([1., 25.], 4)
W = 1/64
FIELDS = ("j0", "electron_current", "ion_current", "midpoint", "electric", "magnetic")


def launch(geometry, direction, dt, loading):
    axis = {"y": 1, "z": 2}.get(geometry, 0)
    x = np.zeros((8, 3))
    v = np.zeros_like(x)
    x[:, axis] = 4 - direction*(1/64 + (1/256 if dt == 1/16 else 0))
    for i, (y, z) in enumerate(product((13/8, 19/8), (11/8, 21/8))):
        x[2*i:2*i+2, (axis+1)%3] = y
        x[2*i:2*i+2, (axis+2)%3] = z
    if geometry in ("edge", "corner"):
        x[:2, 1:] = (4-1/16, 13/8 if geometry == "edge" else 4-1/16)
    v[:, axis] = direction/4
    if loading == "driven":
        v[0, (axis+1)%3] = 1/16
    return x, v, axis


def periodic_leaves(mesh):
    """Enumerate the intended physical cells independently of AMPS images."""
    leaves = []
    stride = 2 if mesh == "fine" else 4
    for key in product(range(0, 64, stride), repeat=3):
        if mesh == "mixed" and all(16 <= p < 32 for p in key):
            leaves.extend(cochain.Leaf(tuple(a+b for a,b in zip(key, offset)), 2, "fine")
                          for offset in product((0, 2), repeat=3))
        else:
            leaves.append(cochain.Leaf(key, stride, "fine" if stride == 2 else "coarse"))
    return sorted(leaves, key=lambda leaf: leaf.lower)


def periodic_launch(geometry, direction, dt, loading):
    x, v, axis = launch(geometry, direction, dt, "neutral")
    axes = range(3) if geometry == "corner" else (0,1) if geometry == "edge" else (axis,)
    for d in axes:
        x[:,d] = (4 if geometry == "patch" else 16 if direction > 0 else 0)-direction*dt/8
        v[:,d] = direction/4
    if geometry == "patch":
        x[:,1:] += 4
    if loading == "driven":
        v[0,(axis+1)%3] += 1/16
    return x,v,axis


def identify_periodic(trace, ticks):
    """Quotient bounded coefficient columns by an independent seam map.

    Form M and d from the resulting local expansion. Each trace row
    retains its original reference-cell orientation and length.
    """
    matrix, keys, representatives = trace
    owners, rows, new_keys, new_representatives = {}, [], [], []
    for key, row in zip(keys, representatives):
        axes, lower, size = key
        canonical = axes, tuple(i % ticks for i in lower), size
        if canonical not in owners:
            owners[canonical] = len(new_keys)
            new_keys.append(canonical)
            new_representatives.append(row)
        rows.append(owners[canonical])
    fold = sparse.csr_matrix((np.ones(len(rows)), (np.arange(len(rows)), rows)),
                             shape=(len(rows), len(new_keys)))
    return matrix @ fold, new_keys, new_representatives


class Reference:
    def __init__(self, mesh, periodic=False):
        self.periodic = periodic
        self.side = 16 if periodic else 8
        self.leaves = (mesh_geometry(mesh == "mixed") if mesh != "fine" else
                       [cochain.Leaf(p, 2, "fine") for p in product(range(0, 32, 2), repeat=3)])
        if periodic:
            self.leaves = periodic_leaves(mesh)
        self.trace = [cochain.transfers(self.leaves, d) for d in range(4)]
        if periodic:
            self.trace = [identify_periodic(trace, 64) for trace in self.trace]
        (self.G, self.C, self.D), _, defects = cochain.differentials(self.leaves, self.trace)
        if any(defects):
            raise ArithmeticError("noncommuting independent trace")
        self.metric = [cochain.metric(self.leaves, self.trace[d][0], d, TICK).tocsr()
                       for d in (1, 2)]
        self.ME, self.MB = self.metric
        self.amp = self.C.T @ self.MB
        self.curlcurl = self.amp @ self.C
        self.reorder = []
        for _, keys, _ in self.trace:
            key_order = lambda i: (sum(1 << a for a in keys[i][0]), *keys[i][1], keys[i][2])
            self.reorder.append(np.argsort(sorted(range(len(keys)), key=key_order)))
        n = 2*self.side
        self.cells = np.full((n, n, n), -1)
        for i, leaf in enumerate(self.leaves):
            self.cells[tuple(slice(x//2, (x+leaf.size)//2) for x in leaf.lower)] = i
        self.key_sets = [set(t[1]) for t in self.trace]

    def owners(self, x):
        indices = np.floor(2*x).astype(int)
        if np.any(indices < 0) or np.any(indices >= 2*self.side):
            raise ValueError("reference marker escaped")
        return self.cells[tuple(indices.T)]

    def shapes(self, degree, x, ids):
        trace, _, _ = self.trace[degree]
        return sparse.vstack([
            sparse.csr_matrix(particle_row(self.leaves[i], i, p, degree, trace,
                                           self.key_sets[degree])[0])
            for p, i in zip(x, ids)], format="csr")

    def scalar(self, x, ids):
        # Evaluate Q = P0^T times the point masses with tensor nodal
        # interpolation, independent of the force and of the current.
        trace = self.trace[0][0]
        out = np.zeros(trace.shape[1])
        for p, i, q in zip(x, ids, Q):
            leaf = self.leaves[i]
            r = (p/TICK-np.asarray(leaf.lower))/leaf.size
            l = np.array(((1-r)*(1-2*r), 4*r*(1-r), r*(2*r-1))).T
            factors = np.einsum("i,j,k->ijk", *l).ravel()
            out += (trace[27*i:27*(i+1)].T @ factors)*(q*W)
        return out

    def mass_at_launch(self, dt, positions, old_b):
        ids = self.owners(positions)
        H = self.shapes(1, positions, ids)
        B = (self.shapes(2, positions, ids) @ old_b).reshape(8, 3) + (.5, 0., 0.)
        response = []
        for (bx, by, bz), q, m in zip(B, Q, M):
            rotation = np.array(((0., bz, -by), (-bz, 0., bx), (by, -bx, 0.)))
            factor = dt*q/(2*m)
            response.append((W*q*factor)*np.linalg.solve(np.eye(3)-factor*rotation, np.eye(3)))
        return H.T @ sparse.block_diag(response) @ H

    def vacuum_residual_bound(self, dt, e, b, midpoint):
        """Upper estimate of the residual in the dual electric Gram norm.

        For the local nodal Gram Q, the leading principal minors of
        Q - I/16 are 17/240, 37/1280 and 101/110592. The smallest
        integral-basis Gram eigenvalue is 2. Hence each local electric
        tensor Gram has eigenvalue at least h/128. Every global master
        appears in an identity trace row, so the smallest physical
        leaf gives the same lower bound for the assembled Gram.
        """
        lower = min(leaf.size*TICK for leaf in self.leaves)/128
        half = np.longdouble(dt/2)
        m, old, magnetic = (np.asarray(a,dtype=np.longdouble) for a in (midpoint,e,b))
        electric_term = self.ME @ (m-old)
        magnetic_term = self.C.T @ (self.MB @ (half*(self.C@m)-magnetic))
        residual = electric_term+half*magnetic_term
        return float(np.linalg.norm(residual)/np.sqrt(lower))

    def leaf_flux(self, start, end):
        # Split the chord on the common width-half grid, then classify
        # each open interval by its physical leaf. Successive subfaces of
        # the same leaf contribute no flux. We store extensive q/W in
        # integer units of one represented marker charge.
        tally=np.zeros((2,len(self.leaves)),dtype=int)
        velocities=end-start
        if self.periodic:
            velocities = (velocities+self.side/2)%self.side-self.side/2
        for a,b,v,q in zip(start,end,velocities,Q.astype(int)):
            cut={0.,1.}
            for d in range(3):
                if v[d]:
                    for face in np.arange(0 if self.periodic else .5, self.side+.5 if self.periodic else self.side, .5):
                        t=(face-a[d])/v[d]
                        if 0<t<1:
                            cut.add(t)
            cut=sorted(cut)
            interior=[a+((lo+hi)/2)*v for lo,hi in zip(cut,cut[1:])]
            path=np.vstack((a,interior,b))
            ids=self.owners(path % self.side if self.periodic else path)
            species=int(q>0)
            tally[species,ids[0]]-=q
            tally[species,ids[-1]]+=q
            for before,after in zip(ids,ids[1:]):
                tally[species,before]+=q
                tally[species,after]-=q
        return int(np.max(np.abs(tally)))

    def independent(self, dt, loading, geometry, direction):
        vacuum = loading == "vacuum"
        e = np.zeros(self.C.shape[1])
        keys = self.trace[1][1]
        if vacuum and self.periodic:
            b = self.C @ np.array([np.sin(np.pi/32*(2*p[0]+p[1]+p[2]))*h/64
                                   for _,p,h in keys])
        elif vacuum:
            b = self.C @ np.array([launch_potential(k) for k in keys])
        else:
            b = np.zeros(self.C.shape[0])
        initial = periodic_launch if self.periodic else launch
        x, v, axis = initial(geometry, direction, dt, loading)
        half = dt/2
        base = self.ME + half**2*self.curlcurl
        precond = sparse.diags(1/base.diagonal())
        for _ in range(round(.5/dt)):
            rhs = self.ME @ e + half*(self.amp @ b)
            if not vacuum:
                ids = self.owners(x)
                H = self.shapes(1, x, ids)
                B = (self.shapes(2, x, ids) @ b).reshape(8, 3) + (.5, 0., 0.)
                blocks = []
                a = half*Q/M
                for (bx, by, bz), scale in zip(B, a):
                    R = np.array(((0., bz, -by), (-bz, 0., bx), (by, -bx, 0.)))
                    blocks.append(np.linalg.solve(np.eye(3)-scale*R, np.eye(3)))
                j0 = H.T @ ((W*Q)[:, None]*np.einsum("ijk,ik->ij", blocks, v)).ravel()
                K = H.T @ sparse.block_diag(blocks*a[:, None, None]*(W*Q)[:, None, None]) @ H
                lhs = base+4*np.pi*half*K
                rhs -= 4*np.pi*half*j0
            else:
                j0 = np.zeros_like(e)
                lhs = base
            mid, info = gmres(lhs, rhs, M=precond, x0=e, restart=60, maxiter=4, tol=1e-14, atol=0.)
            error = np.linalg.norm(lhs @ mid-rhs)/max(np.linalg.norm(rhs), np.finfo(float).tiny)
            if info != 0 or error > 4e-14:
                raise ArithmeticError(f"independent sparse residual {error:.4g}, SciPy status {info}")
            next_e, next_b = 2*mid-e, b-dt*(self.C @ mid)
            if not vacuum:
                E = (H @ mid).reshape(8, 3)
                vhalf = np.einsum("ijk,ik->ij", blocks, v+a[:, None]*E)
                current = []
                for choose in (Q<0, Q>0):
                    current.append(H.T @ ((W*Q*choose)[:, None]*vhalf).ravel())
                nv = 2*vhalf-v
                nx = x+dt*nv
                if self.periodic:
                    nx %= self.side
                particle = (x, v, E, B, nx, nv, ids, self.owners(nx))
                x, v = nx, nv
            else:
                current = [j0, j0]
                particle = None
            yield (j0, *current, mid, next_e, next_b), particle, axis
            e, b = next_e, next_b


def score(path, ref, args, expected=None):
    data = np.fromfile(path/"coupled.f64", dtype="<f8")
    dt = args.dt
    width = round(.5/dt)
    e_order, b_order = ref.reorder[1:3]
    ne, nb = len(e_order), len(b_order)
    if len(data) < 8 or not np.isfinite(data).all():
        raise ValueError("missing or nonfinite binary receipt")
    version, n, m, steps, actual_dt, ranks, length, cells = data[:8]
    probes = 4*ne if version==2 else 0
    if (version not in (1,2) or (n,m,steps,actual_dt,cells) != (ne,nb,width,dt,len(ref.leaves))
            or len(data) != 8+ne+nb+probes+width*(3+5*ne+nb+320)):
        raise ValueError("incomplete or incompatible binary receipt")
    layout = np.loadtxt(path/"coupled-geometry.tsv", dtype=int)
    keys = np.array([(*l.lower,l.size) for l in ref.leaves])
    if not np.array_equal(layout[:, :4],keys) or set(layout[:,4])!=set(range(int(ranks))):
        raise ValueError("incorrect physical leaf catalogue or rank ownership")
    checks, scales, failures = {}, {}, set()
    max_residual = max_residual_report = max_work = max_gauss = max_div_b = max_velocity_current = 0.
    max_dual_residual_estimate = 0.
    min_endpoint_clearance = float("inf")
    cross_ranks = crossings = max_iter = 0
    wraps = remote_wraps = 0
    time_positions = []
    e, b = data[8:8+ne][e_order], data[8+ne:8+ne+nb][b_order]
    total_initial = None
    max_leaf_defect = 0
    max_same_path = 0.
    max_same_path_ratio = 0.
    # Common coarse vertex shape centred on the crossed face. Evaluate
    # its exact prolongation by its values at the target master vertices.
    axis = {"y": 1, "z": 2}.get(args.geometry,0)
    center = np.full(3,2.)
    center[axis]=4.
    def coarse_shape(points):
        r=np.abs(points-center)
        l=np.where(r<1,(1-r)*(1-2*r),0.)
        return np.prod(l,axis=1)
    vertices=np.array([key[1] for key in ref.trace[0][1]])*TICK
    phi=coarse_shape(vertices)
    phi_gradient=ref.G @ phi
    def compare(name, actual, reference):
        checks[name] = max(checks.get(name, 0.), float(np.max(np.abs(actual-reference))))
        scales[name] = max(scales.get(name, 0.), float(np.max(np.abs(reference))))
    if expected is None:
        expected=list(ref.independent(dt,args.loading,args.geometry,args.direction))
    if probes:
        p1,k1,p2,k2 = [v[e_order] for v in data[8+ne+nb:8+ne+nb+probes].reshape(4,ne)]
        if args.loading=="vacuum":
            for k in (k1,k2):
                compare("mass_probe",k,np.zeros(ne))
        else:
            mass=ref.mass_at_launch(dt,expected[0][1][0],b)
            for probe,k in ((p1,k1),(p2,k2)):
                compare("mass_probe",k,mass@probe)
    for n, ((reference, particle, axis), raw) in enumerate(zip(
            expected,data[8+ne+nb+probes:].reshape(width,-1))):
        step, reported_residual, it = raw[:3]
        if step!=n or it<0 or it>120:
            raise ValueError("bad solve counter")
        max_iter=max(max_iter,int(it))
        max_residual_report=max(max_residual_report,float(reported_residual))
        j0, je, ji, mid, new_e = [col[e_order] for col in raw[3:3+5*ne].reshape(5,ne)]
        new_b=raw[3+5*ne:3+5*ne+nb][b_order]
        pre, post=raw[-320:].reshape(2,8,20)
        values=(j0,je,ji,mid,new_e,new_b)
        for name, found, oracle in zip(FIELDS,values,reference):
            compare(name,found,oracle)
        j=je+ji
        r_e=ref.ME @ (new_e-e)-dt*(ref.amp @ (.5*(b+new_b))-4*np.pi*j)
        r_b=new_b-b+dt*(ref.C @ mid)
        if ref.periodic:
            compare("ampere_row",r_e,np.zeros_like(r_e))
            compare("faraday_row",r_b,np.zeros_like(r_b))
        midpoint_rhs=ref.ME @ e+dt/2*(ref.amp @ b-4*np.pi*j0)
        defect = r_e/2 + dt/4*(ref.amp @ r_b)
        max_residual=max(max_residual, float(np.linalg.norm(defect)/
                        max(np.linalg.norm(midpoint_rhs), np.finfo(float).tiny)))
        if ref.periodic and args.loading=="vacuum":
            max_dual_residual_estimate=max(max_dual_residual_estimate,
                                          ref.vacuum_residual_bound(dt,e,b,mid))
        max_div_b=max(max_div_b,float(np.max(np.abs(ref.D@(new_b-b)))))
        kinetic = 0.
        if particle is not None:
            x,v,E,B,nx,nv,leaf,next_leaf=particle
            for name,arr,col in (("position",x,pre[:,6:9]),("old_velocity",v,pre[:,9:12]),
                                  ("particle_E",E,pre[:,12:15]),("particle_B",B,pre[:,15:18]),
                                  ("position",nx,post[:,6:9]),("new_velocity",nv,post[:,9:12])):
                compare(name,col,arr)
            for found,indices in ((pre,leaf),(post,next_leaf)):
                if (not np.array_equal(found[:,0],np.ones(8)) or
                        not np.array_equal(found[:,1],indices) or
                        not np.array_equal(found[:,2],layout[indices,4]) or
                        not np.array_equal(found[:,5],np.full(8,W)) or
                        np.max(np.abs(found[:,3:5]-np.stack((Q,M),axis=-1)))>5e-14):
                    failures.add("ownership_or_weight")
            x_actual,nx_actual=pre[:,6:9],post[:,6:9]
            time_positions.append(x_actual)
            new_velocity = post[:,9:12]
            old_velocity = pre[:,9:12]
            max_leaf_defect=max(max_leaf_defect,ref.leaf_flux(x_actual,nx_actual))
            q_shape=coarse_shape(x_actual)
            q_vertex=phi @ ref.scalar(x_actual,ref.owners(x_actual))
            q_exact=W*np.dot(Q,q_shape)
            # Differentiate the same coarse polynomial on the stored
            # path. The current side uses the recorded midpoint velocity,
            # hence the identity measures the actual scatter, including
            # hanging transfers, without comparing different physical paths.
            rel=x_actual-center
            u=np.abs(rel)
            term=np.where(u<1,(1-u)*(1-2*u),0.)
            deriv=np.where(u<1,np.where(rel>=0,1.,-1.)*(4*u-3),0.)
            grad=deriv*np.roll(term,1,axis=1)*np.roll(term,2,axis=1)
            velocity_mid=.5*(old_velocity+new_velocity)
            for select,cur in ((Q<0,je),(Q>0,ji)):
                products=W*Q[select,None]*(grad[select]*velocity_mid[select])
                defect_current=abs(float(phi_gradient @ cur-np.sum(products)))
                # Roundoff allowance on absolute contractions, with a
                # fixed near-zero scale of one marker times a unit speed.
                # Keep the measured defect and allowance ratio separate.
                allowance=128*np.finfo(float).eps*(W+np.abs(products).sum()+
                                      np.abs(phi_gradient*cur).sum())
                max_same_path=max(max_same_path,defect_current/W,abs(q_vertex-q_exact)/W)
                max_same_path_ratio=max(max_same_path_ratio,defect_current/allowance,
                                        abs(q_vertex-q_exact)/(128*np.finfo(float).eps*W))
            kinetic=.5*W*np.sum(M[:,None]*(new_velocity**2-old_velocity**2))
            k0=.5*W*np.sum(M[:,None]*old_velocity**2)
            if ref.periodic:
                wrap = np.any(abs(nx-x) > ref.side/2, axis=1)
                wraps += int(np.count_nonzero(wrap))
                remote_wraps += int(np.count_nonzero(wrap & (layout[leaf,4]!=layout[next_leaf,4])))
            if args.mesh=="mixed":
                cross=layout[leaf,3]!=layout[next_leaf,3]
                crossings+=int(np.sum(cross))
                cross_ranks+=int(np.sum(cross & (layout[leaf,4]!=layout[next_leaf,4])))
            min_endpoint_clearance=min(min_endpoint_clearance,float(np.min(np.abs(nx[:,axis]-4))))
            if n and args.loading=="driven":
                max_velocity_current=max(max_velocity_current,float(np.max(np.abs(j))))
            if n:
                charge_delta=.5*(ref.scalar(nx_actual,ref.owners(nx_actual))-
                                  ref.scalar(time_positions[-2],ref.owners(time_positions[-2])))
                Dq=charge_delta-dt*(ref.G.T @ j)
                R_delta=-ref.G.T@(ref.ME@(new_e-e))/(4*np.pi)-charge_delta
                ledger=R_delta+Dq+ref.G.T @ r_e/(4*np.pi)
                max_gauss=max(max_gauss,float(np.max(np.abs(ledger))))
        else:
            k0=0.
        field_energy=lambda E,B: (E @ (ref.ME @ E)+B @ (ref.MB @ B))/(8*np.pi)
        f0,f1=field_energy(e,b),field_energy(new_e,new_b)
        if total_initial is None:
            total_initial=f0+k0
        residual_work=(mid @ r_e+(.5*(b+new_b)) @ (ref.MB @ r_b))/(4*np.pi)
        max_work=max(max_work,float(abs(f1-f0+kinetic-residual_work)/max(total_initial,np.finfo(float).tiny)))
        e,b=new_e,new_b
    for key,val in checks.items():
        if val>ATOL+RTOL*scales[key]:
            failures.add(key)
    if max(max_residual,max_residual_report)>5e-13:
        failures.add("field_residual")
    if max_work>2e-11 or max_div_b>ATOL or max_gauss>ATOL:
        failures.add("conservation_ledger")
    if max_leaf_defect!=0 or max_same_path_ratio>1:
        failures.add("path_charge_identity")
    if args.mesh=="mixed" and args.loading!="vacuum" and not crossings and (not ref.periodic or args.geometry=="patch"):
        failures.add("absent_crossing")
    if args.loading=="driven" and (min_endpoint_clearance<1/1024 or max_velocity_current<100*ATOL):
        failures.add("launch_clearance_or_destination_signal")
    if ref.periodic and args.loading!="vacuum" and args.geometry!="patch" and not wraps:
        failures.add("absent_wrap")
    return dict(wraps=wraps, remote_wraps=remote_wraps, failures=sorted(failures), checks=checks, iterations=max_iter,
                dual_residual_estimate=max_dual_residual_estimate,
                residual=max_residual, reported_residual=max_residual_report, work=max_work,
                gauss=max_gauss, div_b=max_div_b, remote_crossings=cross_ranks,
                leaf_charge_defect=max_leaf_defect, same_path=max_same_path,
                same_path_roundoff_ratio=max_same_path_ratio,
                crossings=crossings, destination_current=max_velocity_current)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("path",type=Path)
    p.add_argument("--mesh",choices=("coarse","mixed","fine"),default="mixed")
    p.add_argument("--geometry",choices=("x","y","z","edge","corner"),default="x")
    p.add_argument("--loading",choices=("driven","neutral","vacuum"),default="driven")
    p.add_argument("--direction",type=int,choices=(-1,1),default=1)
    p.add_argument("--dt",type=float,choices=(.125,.0625),default=.125)
    args=p.parse_args()
    result=score(args.path,Reference(args.mesh),args)
    print(json.dumps(result,sort_keys=True,indent=2))
    return bool(result["failures"])


if __name__=="__main__":
    raise SystemExit(main())
