"""Independent sparse verification of the bounded composite nodal step.

The operator uses tensor-product face averages on individual leaves and
a separate sparse prolongation. The reference evolves from the input
launch, using measured histories only to score the result.
"""
import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import gmres, splu

from fo_amr_coupled_crossing import ATOL, RTOL, M, Q, W, launch, mesh_geometry, periodic_launch, periodic_leaves
from fo_amr_cochain_transfer import Leaf


CORNERS = np.array(list(product((0, 1), repeat=3)))
DRIVER_TARGET = 9e-15
CERTIFICATE = Fraction(1, 10**14)
WIDE = np.longdouble
HAS_WIDER_PRECISION = np.finfo(WIDE).nmant > np.finfo(float).nmant


class CertificateError(ValueError):
    """The original equation could not be certified."""


class PhysicsMismatch(ArithmeticError):
    """A certified receipt exceeded a field or particle gate."""


def exact_dot(matrix, vector):
    return [sum((Fraction(float(matrix.data[k])) * vector[matrix.indices[k]]
                 for k in range(start, end)), Fraction(0))
            for start, end in zip(matrix.indptr[:-1], matrix.indptr[1:])]


def exact_weighted_square(vector, volume):
    return sum(value*value / weight for value, weight in zip(vector, volume))


def gamma(count):
    nu = count * (np.finfo(WIDE).eps / 2)
    return nu / (1 - nu)


class VacuumEquation:
    """Reconstruct the volume-integrated physical Schur equation.

    With s=dt/2, D the nodal electric metric and L the constrained curl,
    f=D e_old+s L^T V_B b_old and A=D+s^2 L^T V_B L. The norm of the
    residual uses D^(-1), since the Schur rows are integrated over the
    corresponding node volumes. A Euclidean norm of those rows can give
    too little weight to large electric errors at a small-volume corner.
    The dyadic fixture coefficients are binary-exact in sparse assembly.
    """

    def __init__(self, base, adjoint, volume, half):
        self.matrix = base.tocsr()
        self.adjoint = adjoint.tocsr()
        self.volume = volume
        self.half = half
        self.D = volume.astype(WIDE)
        self.A = self.matrix.astype(WIDE)
        self.LtV = self.adjoint.astype(WIDE)
        self.abs_A = abs(self.A)
        self.abs_LtV = abs(self.LtV)
        width = max(np.diff(self.A.indptr).max(), np.diff(self.LtV.indptr).max())
        # Allow for sparse row products, sums, and the arithmetic that
        # combines the curl and metric terms into f and A m - f. Evaluate
        # the two weighted sums of squares with a separate reduction bound.
        self.row_gamma = gamma(2*int(width)+12)
        self.sum_gamma = gamma(2*len(volume)+12)

    def rhs(self, electric, magnetic):
        return self.D*electric.astype(WIDE) + self.half*(self.LtV@magnetic.astype(WIDE))

    def squared_bounds(self, vector, error):
        # Bound component subtraction, squaring, division and the sum too.
        lo = np.maximum(abs(vector)-error, 0)
        hi = abs(vector)+error
        return (np.sum(lo*lo/self.D)*(1-self.sum_gamma),
                np.sum(hi*hi/self.D)*(1+self.sum_gamma))

    def exact_equation(self, electric, magnetic, midpoint):
        e, b, m = ([Fraction(float(value)) for value in field]
                   for field in (electric, magnetic, midpoint))
        f = [Fraction(w)*x+Fraction(self.half)*y
             for w, x, y in zip(self.volume.tolist(), e, exact_dot(self.adjoint, b))]
        r = [a-f_i for a, f_i in zip(exact_dot(self.matrix, m), f)]
        return r, f

    def certify(self, electric, magnetic, midpoint, target=CERTIFICATE):
        if not (np.any(electric) or np.any(magnetic) or np.any(midpoint)):
            return 0.
        # The input arrays are the exact stored binary64 values. Widen
        # before applying any sparse operator. A narrow longdouble falls
        # through to the same exact test used for a threshold overlap.
        if HAS_WIDER_PRECISION:
            m = midpoint.astype(WIDE)
            f = self.rhs(electric, magnetic)
            f_scale = self.D*abs(electric.astype(WIDE)) + self.half*(self.abs_LtV@abs(magnetic.astype(WIDE)))
            r = self.A@m-f
            rl, ru = self.squared_bounds(r, self.row_gamma*(self.abs_A@abs(m)+f_scale))
            fl, fu = self.squared_bounds(f, self.row_gamma*f_scale)
            threshold = (WIDE(target.numerator)/WIDE(target.denominator))**2
            if fl > 0 and ru <= fl*threshold*(1-gamma(8)):
                return float(np.sqrt(ru/fl))
            if rl > fu*threshold*(1+gamma(8)):
                raise CertificateError("weighted original residual exceeds certificate")
        r, f = self.exact_equation(electric, magnetic, midpoint)
        d = [Fraction(value) for value in self.volume.tolist()]
        r2, f2 = exact_weighted_square(r, d), exact_weighted_square(f, d)
        # Compare squared norms exactly. This handles equality, including
        # zero RHS, without a binary square root or a rounded threshold.
        if r2 > target**2 * f2:
            raise CertificateError("weighted original residual exceeds certificate")
        return float(np.sqrt(float(r2/f2))) if f2 else 0.


class Reference:
    def __init__(self, mesh, periodic=False):
        self.periodic = periodic
        self.leaves = (mesh_geometry(mesh == "mixed") if mesh != "fine" else
                       [Leaf(key, 2, "fine") for key in product(range(0, 32, 2), repeat=3)])
        if periodic:
            self.leaves = periodic_leaves(mesh)
        self.width = np.array([leaf.size/4 for leaf in self.leaves])
        self.lower = np.array([leaf.lower for leaf in self.leaves])/4
        self.V = self.width**3
        points = self.lower[:, None, :] + self.width[:, None, None]*CORNERS
        coarse = {leaf.lower for leaf in self.leaves if leaf.size==4}
        rules = {}
        for point in sorted({tuple(p) for p in points.reshape(-1, 3)}):
            # Pick the incident coarse cell by an integer search in ticks.
            # An incident coarse corner itself is a master.
            k = tuple(int(4*d) for d in point)
            offsets = [(d-4,d) if d%4==0 else (4*(d//4),) for d in k]
            cell = next((lower for lower in product(*offsets) if lower in coarse), None)
            if cell is None:
                rules[point] = {point: 1.}
            else:
                cell = np.asarray(cell)/4
                relative = point-cell
                weights = np.prod(np.where(CORNERS,relative,1-relative),axis=1)
                rules[point] = {tuple(cell+corner):w for corner,w in zip(CORNERS,weights) if w}
        def canonical(point):
            return tuple(x % 16 for x in point) if periodic else point
        self.nodes = sorted({canonical(p) for p,r in rules.items() if r=={p:1.}})
        node_index = {p:i for i,p in enumerate(self.nodes)}
        rows,cols,values = [],[],[]
        for i,p in enumerate(points.reshape(-1,3)):
            for master,value in rules[tuple(p)].items():
                rows.append(i)
                cols.append(node_index[canonical(master)])
                values.append(value)
        self.P = sparse.csr_matrix((values,(rows,cols)),shape=(len(self.leaves)*8,len(self.nodes)))
        self.vol = self.P.T @ np.repeat(self.V/8,8)
        self.D = np.repeat(self.vol,3)
        self.Vb = np.repeat(self.V,3)
        local = np.zeros((3,8,3))
        for d in range(3):
            a,b=(d+1)%3,(d+2)%3
            local[d,:,b]=(2*CORNERS[:,a]-1)/4
            local[d,:,a]=-(2*CORNERS[:,b]-1)/4
        raw = sparse.kron(sparse.eye(len(self.leaves)),local.reshape(3,24),format="csr")
        self.curl = sparse.diags(np.repeat(1/self.width,3)) @ raw @ sparse.kron(self.P,sparse.eye(3),format="csr")
        self.adjoint = self.curl.T @ sparse.diags(self.Vb)
        self.cells=np.full((32 if periodic else 16,)*3,-1)
        for i,leaf in enumerate(self.leaves):
            self.cells[tuple(slice(x//2,(x+leaf.size)//2) for x in leaf.lower)]=i

    def gather(self, x):
        leaf=self.cells[tuple(np.floor(2*x).astype(int).T)]
        relative=(x-self.lower[leaf])/self.width[leaf,None]
        local=np.prod(np.where(CORNERS,relative[:,None,:],1-relative[:,None,:]),axis=2)
        rows=[sparse.csr_matrix(w) @ self.P[8*l:8*(l+1)] for l,w in zip(leaf,local)]
        return sparse.kron(sparse.vstack(rows),sparse.eye(3),format="csr")

    def energy(self,e,b):
        return (e @ (self.D*e) + b @ (self.Vb*b))/(8*np.pi)

    def affine_magnetic_projector(self):
        # Independently compute the four affine reproduction constraints
        # by a weighted least-squares inverse of the full moment matrix.
        # The C++ implementation uses the centered 3-by-3 covariance.
        brokencenter = sparse.kron(sparse.eye(len(self.V)),np.ones((8,1)),format="csr")
        volume = self.P.T @ sparse.diags(np.repeat(self.V/8,8)) @ brokencenter
        volume = volume.tocsr()
        if not self.periodic:
            # The closed-box extrapolant augments only wall masters. A
            # positive centre-volume prior on the adjacent one-ring support
            # precedes the four independent affine constraints below.
            incidence=volume.copy()
            incidence.data[:]=1
            wide=(incidence @ incidence.T @ incidence).tocsr()
            nodes=np.asarray(self.nodes)
            wall=np.any((nodes==nodes.min(axis=0))|(nodes==nodes.max(axis=0)),axis=1)
            rows=[]
            for i,on_wall in enumerate(wall):
                row=(wide if on_wall else volume).getrow(i)
                if on_wall:
                    row.data=self.V[row.indices].copy()
                rows.append(row)
            volume=sparse.vstack(rows,format="csr")
        center = self.lower+self.width[:,None]/2
        for i,point in enumerate(self.nodes):
            lo,hi=volume.indptr[i:i+2]
            dx=center[volume.indices[lo:hi]]-point
            if self.periodic:
                dx=(dx+8)%16-8
            constraints=np.vstack((np.ones(hi-lo),dx.T))
            w=volume.data[lo:hi]/self.vol[i]
            inverse=np.linalg.solve((constraints*w)@constraints.T,np.array([1.,0.,0.,0.]))
            volume.data[lo:hi]=w*(constraints.T@inverse)
        return volume

    def score(self, path, loading, geometry="x", direction=1, magnetic_gather="volume"):
        raw=np.fromfile(path/"nodal.f64",dtype="<f8")
        version,ne,nb,steps,dt=raw[:5]
        vacuum = loading == "vacuum"
        projector = self.affine_magnetic_projector() if magnetic_gather=="affine" else None
        v2 = version == 2
        if (not np.isfinite(raw).all() or version not in (1, 2) or (v2 and not vacuum)
                or ne != len(self.D) or nb != len(self.Vb)
                or (dt, steps) not in ((1/8, 4), (1/16, 8))):
            raise ValueError("unexpected nodal receipt format")
        ne,nb,steps=map(int,(ne,nb,steps))
        header, prefix = (8, 11) if v2 else (5, 7)
        if v2 and (raw[5] not in (0, 1) or tuple(raw[6:8]) != (DRIVER_TARGET, float(CERTIFICATE))):
            raise ValueError("unexpected vacuum convergence settings")
        zero_launch = v2 and raw[5] == 1
        layout=np.loadtxt(path/"nodal-geometry.tsv",dtype=int)
        if not np.array_equal(layout[:,:4],np.array([(*leaf.lower,leaf.size) for leaf in self.leaves])):
            raise ValueError("AMPS did not realize the declared physical leaf catalogue")
        initial = periodic_launch if self.periodic else launch
        x,v,_=initial(geometry,direction,dt,loading)
        if vacuum:
            x,v=x[:0],v[:0]
        e,b=np.zeros(ne),np.zeros(nb)
        if vacuum and not zero_launch:
            p=4*np.asarray(self.nodes)
            if self.periodic:
                e[1::3]=np.sin(np.pi/32*(2*p[:,0]+p[:,1]+p[:,2]))/16
            else:
                e[1::3]=(p[:,0]*(32-p[:,0]))*(p[:,2]*(32-p[:,2]))/1048576
        s=.5*dt
        base=sparse.diags(self.D)+s*s*(self.adjoint @ self.curl)
        preconditioner=sparse.diags(1/base.diagonal())
        prior_e,prior_b=raw[header:header+ne],raw[header+ne:header+ne+nb]
        rows = raw[header+ne+nb:].reshape(steps,prefix+3*ne+nb+320)
        metrics={"wraps": 0, "remote_wraps": 0} if self.periodic else {}
        comparison_step = -1
        def record(key, value):
            metrics[key] = max(metrics.get(key, 0.), float(value))

        def compare(key,actual,expected):
            error=float(np.max(np.abs(actual-expected),initial=0.))
            scale=float(np.max(np.abs(expected),initial=0.))
            limit = ATOL+RTOL*scale
            record(key, error)
            if v2:
                fraction = error/limit
                if fraction >= metrics.get(key+"_gate_fraction", -1):
                    metrics[key+"_gate_fraction"] = fraction
                    metrics[key+"_worst_step"] = comparison_step
            if error>limit:
                raise PhysicsMismatch(f"{path.name} {key} difference {error:g}")

        if vacuum:
            equation = VacuumEquation(base, self.adjoint, self.D, s)
            ref_factor = splu(equation.matrix.tocsc(), permc_spec="MMD_AT_PLUS_A")
            reference_curl = self.curl.astype(WIDE).tocsr()
            curl_gamma = gamma(2*int(np.diff(reference_curl.indptr).max())+10)
            abs_curl = abs(reference_curl)
            receipt_e, receipt_b = prior_e, prior_b
            # Complete certification before the first physics comparison.
            # A false low receipt must not turn a solver error into FAIL.
            for n, row in enumerate(rows):
                midpoint, _, endpoint_e, endpoint_b = np.split(row[prefix:-320], [ne,2*ne,3*ne])
                try:
                    ratio = equation.certify(receipt_e, receipt_b, midpoint)
                except CertificateError as ex:
                    raise CertificateError(f"{path.name} step {n}: {ex}") from ex
                record("certified_weighted_residual", ratio)
                receipt_e, receipt_b = endpoint_e, endpoint_b
        for n, row in enumerate(rows):
            step, achieved, iterations = row[:3]
            limit = DRIVER_TARGET if v2 else 5e-13
            if step!=n or not 0<=achieved<=limit or iterations!=int(iterations) or not 0<=iterations<=120:
                raise CertificateError(f"{path.name} step {n}: invalid GMRES receipt")
            if v2:
                numerator, denominator, unweighted, restarts = row[7:11]
                reported_ratio = numerator/denominator if denominator else numerator
                if (min(numerator, denominator, unweighted, restarts) < 0
                        or restarts != int(restarts) or restarts > max(0, iterations-1)
                        or not np.isclose(achieved, reported_ratio, rtol=1e-14, atol=0)):
                    raise CertificateError(f"{path.name} step {n}: inconsistent GMRES diagnostics")
                record("driver_weighted_residual", achieved)
                record("max_iterations", iterations)
                record("max_restarts", restarts)

        compare("initial_e",prior_e,e)
        compare("initial_b",prior_b,b)
        if v2:
            audit = np.fromfile(path/"nodal-scaling.f64", dtype="<f8").reshape(4, ne)
            if not np.isfinite(audit).all():
                raise ValueError("nonfinite scaling receipt")
            scale = 1/np.sqrt(self.D)
            probe = (np.arange(ne)%11-5)/16.
            # Rebuild S A S, S f, the scaled guess and the mapping back
            # to physical E from the independent sparse matrices. Even a
            # vacuum trajectory with zero forcing exercises the operator
            # check because the audit vector is nonzero.
            compare("scaled_action", audit[0], scale*(base@(scale*probe)))
            compare("scaled_rhs", audit[1], scale*equation.rhs(e, b))
            compare("scaled_guess", audit[2], e/scale)
            compare("recovered_midpoint", rows[0,prefix:prefix+ne], scale*audit[3])
        for comparison_step, row in enumerate(rows):
            work_particle,work_field,work_current,work_resid=row[3:7]
            em,j,e1,b1=np.split(row[prefix:-320],[ne,2*ne,3*ne])
            old,new=row[-320:].reshape(2,8,20)
            rhs=self.D*e+s*(self.adjoint@b)
            a=base
            if len(x):
                H=self.gather(x)
                centers=b.reshape(-1,3)
                if projector is None:
                    bnodes=(self.P.T @ np.repeat(self.V[:,None]*centers/8,8,axis=0))/self.vol[:,None]
                else:
                    bnodes=projector@centers
                B=(H @ bnodes.ravel()).reshape(8,3)+(.5,0,0)
                blocks=[]
                scale=s*Q/M
                for (bx,by,bz),q in zip(B,scale):
                    rotation=np.array(((0,bz,-by),(-bz,0,bx),(by,-bx,0)))
                    blocks.append(np.linalg.inv(np.eye(3)-q*rotation))
                j0=H.T @ ((W*Q)[:,None]*np.einsum("pij,pj->pi",blocks,v)).ravel()
                K=H.T @ sparse.block_diag((W*Q*scale)[:,None,None]*blocks) @ H
                a=base+4*np.pi*s*K
                rhs-=4*np.pi*s*j0
            else:
                j0=np.zeros(ne)
            if vacuum:
                f = equation.rhs(e,b)
                midpoint = ref_factor.solve(f.astype(float))
                # Correct the sparse factorization using the wider residual.
                # Advance the reference from its own endpoints. Borrowing
                # the measured prior field here would hide accumulation of
                # solve error over the four- or eight-step AMR history.
                if HAS_WIDER_PRECISION:
                    correction = (f-equation.A@midpoint.astype(WIDE)).astype(float)
                else:
                    defect, _ = equation.exact_equation(e, b, midpoint)
                    correction = np.array([-float(value) for value in defect])
                midpoint += ref_factor.solve(correction)
                ratio = equation.certify(e, b, midpoint, Fraction(1, 10**16))
                record("reference_weighted_residual", ratio)
                exact_e = 2*midpoint.astype(WIDE)-e
                exact_b = b-dt*(reference_curl@midpoint.astype(WIDE))
                en,bn = exact_e.astype(float),exact_b.astype(float)
                # Bound reference endpoint storage in the Maxwell energy
                # metric. Include rounding while evaluating the update
                # itself, even on platforms where WIDE aliases binary64.
                electric_error = abs(en-exact_e) + gamma(4)*(2*abs(midpoint)+abs(e))
                magnetic_error = abs(bn-exact_b) + curl_gamma*(abs(b)+dt*(abs_curl@abs(midpoint)))
                record("reference_endpoint_storage",
                       np.sqrt(np.sum(self.D*electric_error**2) + np.sum(self.Vb*magnetic_error**2)))
            else:
                midpoint,code=gmres(a,rhs,M=preconditioner,x0=e,restart=60,maxiter=4,tol=1e-14,atol=0.)
                if code:
                    raise CertificateError("independent sparse solve did not converge")
                en,bn=2*midpoint-e,b-dt*(self.curl@midpoint)
            compare("e_mid",em,midpoint)
            compare("e_next",e1,en)
            compare("b_next",b1,bn)
            kin=0.
            if len(x):
                E=(H@midpoint).reshape(8,3)
                half_velocity=np.einsum("pij,pj->pi",blocks,v+scale[:,None]*E)
                vn=2*half_velocity-v
                xn=x+dt*vn
                if self.periodic:
                    xn %= 16
                    wrap = np.any(abs(xn-x)>8,axis=1)
                    metrics["wraps"] += int(np.count_nonzero(wrap))
                    metrics["remote_wraps"] += int(np.count_nonzero(wrap & (old[:,2]!=new[:,2])))
                compare("j",j,j0+K@midpoint)
                compare("x_old",old[:,6:9],x)
                compare("x_new",new[:,6:9],xn)
                compare("v_new",new[:,9:12],vn)
                compare("gather_e",old[:,12:15],E)
                compare("gather_b",old[:,15:18],B)
                kin=.5*W*np.sum(M[:,None]*(new[:,9:12]**2-old[:,9:12]**2))
                for state in (old,new):
                    owners=self.cells[tuple(np.floor(2*state[:,6:9]).astype(int).T)]
                    if (not np.array_equal(state[:,0],np.ones(8)) or
                            not np.array_equal(state[:,5],np.full(8,W)) or
                            not np.array_equal(state[:,1],owners) or
                            not np.array_equal(state[:,2],layout[owners,4])):
                        raise PhysicsMismatch("marker weight or physical ownership receipt differs")
                x,v=xn,vn
            else:
                compare("vacuum_current",j,np.zeros(ne))
            field=self.energy(e1,b1)-self.energy(prior_e,prior_b)
            # Check the original Maxwell rows on measured endpoints and
            # midpoint. Faraday uses L E_mid. Ampere uses L^T V_B B_mid
            # and the measured current. These checks expose errors in the
            # endpoint updates even if the electric Schur solve is sound.
            electric=self.D*(e1-prior_e)-dt*(self.adjoint@(.5*(prior_b+b1))-4*np.pi*j)
            faraday=b1-prior_b+dt*(self.curl@em)
            compare("ampere_row",electric,np.zeros(ne))
            compare("faraday_row",faraday,np.zeros(nb))
            compare("particle_work",np.array([kin]),np.array([work_particle]))
            compare("field_work",np.array([field]),np.array([work_field]))
            compare("work_balance",np.array([kin+field]),np.array([work_resid]))
            compare("current_work",np.array([dt*em@j]),np.array([work_current]))
            e,b,prior_e,prior_b=en,bn,e1,b1
        if self.periodic and not vacuum and geometry!="patch" and not metrics["wraps"]:
            raise PhysicsMismatch("periodic fixture has no wrapped marker")
        return metrics


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign",type=Path)
    args=parser.parse_args()
    refs, out={},{}
    for path in sorted(args.campaign.glob("composite-nodal-*")):
        _,_,mesh,_,loading=path.name.split("-")
        if mesh not in refs:
            refs[mesh]=Reference(mesh)
        try:
            out[path.name]=refs[mesh].score(path,loading)
        except PhysicsMismatch as ex:
            print(f"FAIL: {ex}", file=sys.stderr)
            return 1
        except (ValueError, OSError, RuntimeError) as ex:
            print(f"ERROR: {ex}", file=sys.stderr)
            return 2
    if not out:
        raise ValueError("no nodal runs found")
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=="__main__":
    sys.exit(main())
