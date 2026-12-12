"""Small bounded AMR operator comparison, in Gaussian NORM units.

Read the *actual* C++ master trace and curl from nodal_preconditioner_check.
Independently construct their trilinear coefficients before trusting them.
The bounded PEC box extends through the sphere. Only the positive plasma
coefficient tapers there. This is a frozen linear experiment: it does not
absorb particles, advance the sheath, or measure distributed MPI speed.
"""
import argparse
from itertools import product
import json
import inspect
from pathlib import Path
import time

import numpy as np
from scipy import sparse as sp
from scipy.linalg import cho_factor, cho_solve
from scipy.sparse.linalg import LinearOperator, gmres, splu

# Bit order matches Corner(leaf,c) in the geometry export, x is bit 0.
BITS = np.array([[(c >> i) & 1 for i in range(3)] for c in range(8)])
I3 = np.eye(3)
TAU = 4.5e-13


def maximum(m):
    return float(np.abs(m.data).max(initial=0))


def read_rows(path, *, geometry_only=False):
    rows = {k: [] for k in "NLPCI"}
    for line in path.read_text().splitlines():
        kind, *vals = line.split()
        rows[kind].append(tuple(map(float, vals)))
    def matrix(key, shape):
        i, j, w = np.array(rows[key]).T
        return sp.csr_matrix((w, (i.astype(int), j.astype(int))), shape=shape)
    nodes = np.array(rows["N"])
    leaves = np.array(rows["L"]).astype(int)
    return (nodes[:, :3].astype(int), nodes[:, 3], leaves,
            matrix("P", (8*len(leaves), len(nodes))),
            matrix("C", (3*len(leaves), 3*len(nodes))),
            None if geometry_only else matrix("I", (3*len(nodes), 3)).toarray().reshape(-1,3,3))


def basis(points, master):
    """Represent points (in coarse-cell units) by coarse Q1 hats at masters."""
    rows, cols, weights = [], [], []
    for i, point in enumerate(points):
        base = np.floor(point).astype(int)
        t = point-base
        for offset, w in zip(BITS, np.prod(np.where(BITS,t,1-t),axis=1)):
            if w:
                rows.append(i)
                cols.append(master[tuple(base+offset)])
                weights.append(w)
    return sp.csr_matrix((weights,(rows,cols)), shape=(len(points),len(master)))


def free_indices(nodes, extent):
    # E_normal is free at face interiors. At an edge two tangential
    # restrictions together constrain all three components.
    face = np.abs(nodes)==extent
    return np.flatnonzero(np.column_stack([~np.any(face[:,np.arange(3)!=d],axis=1)
                                          for d in range(3)]).ravel())


def node_sets(ids):
    return np.split(np.arange(len(ids)),np.flatnonzero(np.diff(ids//3))+1)


def patches(trace, ids):
    # A vertex star is the union of the master supports of the incident
    # physical leaves. Hanging traces can bring in a coarse master not
    # among the geometric corners of an adjacent fine cell.
    nc = trace.shape[0]//8
    group = sp.kron(sp.eye(nc),np.ones((1,8)),format="csr") @ trace
    neighbors = (group.T @ group).tocsr()
    node = ids//3
    spans = {node[g[0]]:g for g in node_sets(ids)}
    return [np.concatenate([spans[v] for v in neighbors.indices[a:b] if v in spans])
            for i,(a,b) in enumerate(zip(neighbors.indptr,neighbors.indptr[1:])) if i in spans]


def additive(a, groups):
    """SPD Schwarz map S=sum R^T W A_patch^-1 W R.

    Use the positive principal submatrix on each truncated star. Weights
    1/sqrt(multiplicity) on both sides make restriction/prolongation
    adjoints. Accumulate in batches to limit transient assembly memory.
    """
    cover = np.bincount(np.concatenate(groups), minlength=a.shape[0])
    if (cover==0).any():
        raise ValueError("incomplete free-row coverage")
    w = 1/np.sqrt(cover)
    parts = []
    slices = {}
    for start in range(0,len(groups),48):
        rows,cols,data = [],[],[]
        for g in groups[start:start+48]:
            local = a[g][:,g].toarray()
            key = local.tobytes()
            inv = slices.get(key)
            if inv is None:
                inv = cho_solve(cho_factor(local,check_finite=False),np.eye(len(g)),check_finite=False)
                if len(slices)<128:
                    slices[key] = inv
            rows.append(np.repeat(g,len(g)))
            cols.append(np.tile(g,len(g)))
            data.append((inv*np.outer(w[g],w[g])).ravel())
        partial = sp.csr_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),shape=a.shape)
        # Balanced pairwise reductions avoid copying the whole accumulated
        # matrix after every batch on the linked 134,592-row periodic mesh.
        level = 0
        while level < len(parts) and parts[level] is not None:
            partial += parts[level]
            parts[level] = None
            level += 1
        if level == len(parts):
            parts.append(partial)
        else:
            parts[level] = partial
    return sum(x for x in parts if x is not None)


def stable_relaxation(s,a):
    # SA is similar to a positive symmetric matrix. Its infinity norm
    # bounds its spectral radius. Inflate for floating sparse dot products
    # and cancellation using |S| |A| 1, then take 90% of 2/lambda_upper.
    # The bound covers a dot in S A, absolute row sums, and evaluation of
    # the positive majorant. Verify the chosen guard covers the actual
    # row lengths (including possible fill of S A) on this hierarchy.
    sf=int(np.diff(s.indptr).max()); af=int(np.diff(a.indptr).max())
    # Blocks of S A can extend over a fifth-order neighborhood. Count
    # the actual row width below as well, before accepting the bound.
    u=np.finfo(float).eps/2
    inflated = 2e-12*(abs(s)@(abs(a)@np.ones(a.shape[0])))
    upper = 0.
    for start in range(0,a.shape[0],512):
        rows = slice(start,start+512)
        product=s[rows]@a
        operations=4*sf+2*af+2*int(np.diff(product.indptr).max())+12
        if operations*u/(1-operations*u)>2e-12:
            raise ValueError("row lengths exceed the certified relaxation rounding guard")
        upper = max(upper, np.max(np.asarray(abs(product).sum(axis=1)).ravel()+inflated[rows]))
    return min(1.,1.8/upper)


def hierarchy(nodes, trace, free, extent):
    """Q1 prolongation from the uniform parent mesh onto mixed masters.
    The small two-level cycle solves its Galerkin parent directly. Both
    smoothers share exactly this prolongation and its transpose.
    """
    coarse = np.array(list(product(range(-extent//2,extent//2+1),repeat=3)))
    scalar = basis(nodes/2,{tuple(p):i for i,p in enumerate(coarse)})
    q = sp.kron(scalar,I3,format="csr")[free][:,free_indices(coarse,extent//2)]
    return q, node_sets(free), patches(trace, free)


def gcycle(a,s,omega,q,coarse):
    def apply(r):
        z = omega*(s@r)
        z += q@coarse.solve(q.T@(r-a@z))
        return z+omega*(s@(r-a@z))
    return apply


def certified_solve(a, aw, pc, rhs, initial, volume, zero_rhs_limits=None):
    """Right GMRES(60), at most 1200 columns, independently checked at restart.

    Keep the original unknown x when restarting. Accumulate the residual of
    the stored rows in extended precision. Restart on f-Ax whenever either
    physical norm misses. A loose internal estimate only requests a check.
    """
    if np.finfo(np.longdouble).nmant<=np.finfo(float).nmant:
        raise ValueError("extended residual accumulation is unavailable")
    x=initial.copy()
    root=np.sqrt(volume.astype(np.longdouble))
    norm=np.linalg.norm(rhs.astype(np.longdouble))
    dual=np.linalg.norm(rhs.astype(np.longdouble)/root)
    if not norm:
        # A zero RHS has no relative scale. Supply two positive absolute
        # limits in the units of the original integrated rows and their
        # inverse-volume norm respectively. Never infer them from the guess.
        if zero_rhs_limits is None or len(zero_rhs_limits)!=2 or not all(
                np.isfinite(limit) and limit>0 for limit in zero_rhs_limits):
            raise ValueError("zero RHS requires both absolute residual limits")
        norm,dual=np.array(zero_rhs_limits,dtype=np.longdouble)/TAU
    action=LinearOperator(a.shape,matvec=lambda y:a@pc(y),dtype=float)
    count=0
    calls=0
    kw="rtol" if "rtol" in inspect.signature(gmres).parameters else "tol"
    # Sum-of-magnitudes enclosure for the stored CSR rows in long
    # double. Bound dot/subtraction error and norm summation. Keep the
    # point estimate and conservative upper limits separately in receipts.
    u=np.finfo(np.longdouble).eps/2
    max_ops=2*int(np.diff(aw.indptr).max())+3
    gamma=(max_ops*u)/(1-max_ops*u)
    norms_guard=1+4*len(rhs)*u+8*np.finfo(float).eps
    while True:
        residual=rhs.astype(np.longdouble)-aw@x.astype(np.longdouble)
        calls+=1
        eta=float(np.linalg.norm(residual)/norm)
        weighted=float(np.linalg.norm(residual/root)/dual)
        if max(eta,weighted)<=TAU or count==1200:
            margin=gamma*(abs(aw)@np.abs(x.astype(np.longdouble))+abs(rhs))
            upper2=float(norms_guard*(np.linalg.norm(residual)+np.linalg.norm(margin))/norm)
            upperM=float(norms_guard*(np.linalg.norm(residual/root)+np.linalg.norm(margin/root))/dual)
            if max(upper2,upperM)<=TAU or count==1200:
                result=dict(columns=count,certifications=calls,eta2=eta,etaM=weighted,
                            upper2=upper2,upperM=upperM,
                            status="PASS" if max(upper2,upperM)<=TAU else "FAIL")
                if not np.any(rhs):
                    result.update(absolute_upper2=float(upper2*norm),absolute_upperM=float(upperM*dual),
                                  zero_rhs_limits=list(zero_rhs_limits))
                return x,result
        r=residual.astype(float)
        # SciPy uses the correction RHS as its relative scale. Keep the
        # model's absolute target across restarts and force progress when
        # the weighted norm alone missed the previous certificate.
        trigger=min(.5,.9*TAU/max(eta,weighted,np.finfo(float).tiny))
        previous=count
        def column(_):
            nonlocal count
            count+=1
        y,info=gmres(action,r,restart=min(60,1200-count),maxiter=min(60,1200-count),
                     atol=0.,callback=column,callback_type="legacy",**{kw:trigger})
        if info<0 or count==previous:
            raise ValueError("GMRES failed to generate a correction")
        x+=pc(y)


def schwarz_fallback(a,q,coarse,nodes,free,extent):
    """Overlap tiles (two coarse cells/side) by one layer of fine nodes.

    Local sparse LU factors of SPD principal submatrices are used as direct
    solvers. The additive global parent solve transmits electric errors
    across tile boundaries. Symmetric multiplicity weights leave the
    additive correction SPD, so the same fixed map can be used throughout
    flexible GMRES. Physical current and row certification remain external.
    """
    coordinates=nodes[free//3]
    pieces=[]
    count=np.zeros(len(free))
    for lo in product(range(-extent,extent,4),repeat=3):
        inside=np.all((coordinates>=np.array(lo)-1)&(coordinates<=np.array(lo)+5),axis=1)
        ids=np.flatnonzero(inside)
        if len(ids):
            pieces.append((ids,splu(a[ids][:,ids].tocsc())))
            count[ids]+=1
    if not np.all(count):
        raise ValueError("uncovered Schwarz tile row")
    w=1/np.sqrt(count)
    def apply(r):
        z=q@coarse.solve(q.T@r)
        for ids,factor in pieces:
            z[ids]+=w[ids]*factor.solve(w[ids]*r[ids])
        return z
    return apply,sum(f.L.nnz+f.U.nnz for _,f in pieces)


def independent_geometry(nodes, leaves, trace, curl, vol, tick):
    master = {tuple(p):i for i,p in enumerate(nodes)}
    pts = (leaves[:,None,:3]+leaves[:,None,3:]*BITS).reshape(-1,3)
    # Independent trilinear interpolation on the coarse parent for each
    # non-master point. On a coarse face, weights normal to the face
    # collapse, so incident coarse cells give the identical row.
    coarse_ids = {tuple(np.array(p)//2):v for p,v in master.items() if not any(np.array(p)%2)}
    rr, cc, ww = [],[],[]
    for i, p in enumerate(pts):
        if tuple(p) in master:
            rr.append(i); cc.append(master[tuple(p)]); ww.append(1.)
        else:
            base=p//2
            for off,w in zip(BITS,np.prod(np.where(BITS,p/2-base,1-p/2+base),axis=1)):
                if w:
                    rr.append(i); cc.append(coarse_ids[tuple(base+off)]); ww.append(w)
    ref = sp.csr_matrix((ww,(rr,cc)),shape=trace.shape)
    lg = np.zeros((3,8,3))
    for d in range(3):
        j,k=(d+1)%3,(d+2)%3
        lg[d,:,k]=(2*BITS[:,j]-1)/4
        lg[d,:,j]=-(2*BITS[:,k]-1)/4
    h = leaves[:,3]*tick
    c = sp.diags(np.repeat(1/h,3)) @ sp.kron(sp.eye(len(h)),lg.reshape(3,24)) @ sp.kron(ref,I3)
    errors = [maximum(ref-trace), maximum(c-curl), np.max(abs(ref.T@np.repeat(h**3/8,8)-vol))]
    if max(errors)>1e-11:
        raise ValueError(f"geometry does not reproduce the independent rows: {errors}")
    return h


def operator_faults(trace, curl, volumes, h):
    """Plant assembly errors on the reduced mixed mesh before solving.

    Missing a hanging scatter breaks adjointness for a prescribed local
    corner source. Dropping fine curl rows changes a true vacuum diagonal;
    reusing the operator after halving dt changes the curl term by four.
    A deterministic broadband vector probes the actual integrated rows.
    """
    rng=np.random.default_rng(1218)
    load=rng.normal(size=trace.shape[0])
    scattered=trace.T@load
    missing=trace.T@(load*(np.diff(trace.indptr)>1))
    mass=sp.diags(np.repeat(volumes,3))
    stiffness=.25*curl.T@sp.diags(np.repeat(h**3,3))@curl
    a=mass+stiffness
    fine=.25*curl.T@sp.diags(np.repeat((h<h.max())*h**3,3))@curl
    field=rng.normal(size=a.shape[0])
    faults=dict(missing_hanging_transpose=float(np.max(abs(missing))/np.max(abs(scattered))),
                missing_fine_diagonal=float(np.max(fine.diagonal()/a.diagonal())),
                stale_half_step=float(.75*np.max(abs(stiffness@field))/np.max(abs(a@field))))
    if any(not np.isfinite(err) or err<=1e-11 for err in faults.values()):
        raise ValueError("insufficient discrimination of a planted nodal assembly error")
    return faults


def stop_controls():
    """Exercise the production-study stopping loop with opposite supports."""
    v=np.array([.125,1.])
    a=sp.eye(2,format="csr")
    aw=a.astype(np.longdouble)
    cases=[(np.array([0.,1.]),np.array([.7*TAU,0.])),
           (np.array([1.,0.]),np.array([0.,1.4*TAU]))]
    for rhs,residual in cases:
        ratios=[np.linalg.norm(residual)/np.linalg.norm(rhs),
                np.linalg.norm(residual/np.sqrt(v))/np.linalg.norm(rhs/np.sqrt(v))]
        if sum(r>TAU for r in ratios)!=1:
            raise ValueError("dual-norm fault has insufficient discrimination")
        _,result=certified_solve(a,aw,lambda x:x,rhs,rhs-residual,v)
        if result["status"]!="PASS" or not result["columns"]:
            raise ValueError("single bad residual norm did not force continuation")
    _,result=certified_solve(a,aw,lambda x:x,rhs,rhs,v)
    if result["columns"] or result["status"]!="PASS":
        raise ValueError("exact initial iterate was rejected")
    for guess,expect_iterations in [(np.zeros(2),False),(np.array([1.,-2.]),True)]:
        _,rec=certified_solve(a,aw,lambda x:x,np.zeros(2),guess,v,zero_rhs_limits=(1e-14,2e-14))
        if (bool(rec["columns"])!=expect_iterations or rec["status"]!="PASS" or
                rec["absolute_upper2"]>1e-14 or rec["absolute_upperM"]>2e-14):
            raise ValueError("zero RHS failed the two absolute tests")


def diagnose(nodes, free, trace, curl, h, taper, rotation, volume, vacuum, a, dt, manufactured):
    """Separate electric mass, vacuum stiffness and particle response at fixed load.

    The level-local control deliberately drops *only* the fine-leaf curl and
    response contributions to masters with support on both levels. It retains
    the full electric volume so a positive pivot survives even in vacuum.
    This is a preconditioner experiment. All arms solve A x = A x_star on
    the same constrained 3-D mesh. The physical matrix keeps the Hall term.
    """
    mass=sp.diags(volume,format="csr")
    components={"mass":mass,"vacuum":vacuum,"mass_and_response":mass+(a-vacuum),"full":a}
    out={}
    for label,operator in components.items():
        operator=operator.tocsr()
        wide=operator.astype(np.longdouble)
        values={}
        for name,xstar in manufactured.items():
            rhs=operator@xstar
            x,rec=certified_solve(operator,wide,lambda z:z/volume,rhs,np.zeros_like(rhs),volume)
            rec["error"]=float(np.linalg.norm(np.sqrt(volume)*(x-xstar))/np.linalg.norm(np.sqrt(volume)*xstar))
            if rec["error"]>1e-8:
                rec["status"]="FAIL"
            values[name]=rec
        out[label]=values

    fine=h<h.max()
    touched=lambda mask: np.asarray(trace.T@np.repeat(mask.astype(float),8)).ravel()>0
    interface=(touched(fine)&touched(~fine))[free//3]
    if not interface.any():
        raise ValueError("level-local control has no mixed-support nodes")
    local=np.prod(np.where(BITS[:,None,:]==BITS,1/3,1/6),axis=2)
    moment=trace.T@sp.kron(sp.diags(fine*taper*h**3),local,format="csr")@trace
    c=curl[:,free]
    fine_rows=(dt/2)**2*c.T@sp.diags(np.repeat(fine*h**3,3))@c
    fine_rows+=sp.kron(moment,(rotation+rotation.T)/2,format="csr")[free][:,free]
    mask=sp.diags(interface.astype(float))
    reference=((a+a.T)/2).tocsr()
    local_reference=(reference-mask@fine_rows@mask).tocsr()
    groups=node_sets(free)
    omitted=fine_rows.diagonal()[interface]/reference.diagonal()[interface]
    controls={}
    for name,matrix in [("constrained",reference),("level-local",local_reference)]:
        inverse=additive(matrix,groups)
        records={}
        for load,xstar in manufactured.items():
            rhs=a@xstar
            x,rec=certified_solve(a,a.astype(np.longdouble),lambda z:inverse@z,
                                  rhs,np.zeros_like(rhs),volume)
            rec["error"]=float(np.linalg.norm(np.sqrt(volume)*(x-xstar))/np.linalg.norm(np.sqrt(volume)*xstar))
            if rec["error"]>1e-8:
                rec["status"]="FAIL"
            records[load]=rec
        controls[name]=records
    # Apply one sweep and one complete cycle to identical error vectors.
    # The energy norm here is sqrt(e^T Aref e). It can observe a static
    # curl-null error through M_E. The comparison complements the actual
    # nonsymmetric solves, whose iteration histories also depend on Hall
    # response and the relative size of each mode in the right-hand side.
    extent=int(nodes.max())
    xyz=nodes[free//3]
    checker=1.-2.*((xyz[:,0]+xyz[:,1])%2)
    near_wall=np.max(abs(xyz),axis=1)>=extent-1
    near_corner=np.all(abs(abs(xyz)-extent/2)<=1,axis=1)
    probes={"two_axis_grid":checker,"interface":checker*interface,
            "wall":checker*near_wall,"patch_corners":checker*near_corner}
    prolong,point,patch=hierarchy(nodes,trace,free,extent)
    coarse=splu((prolong.T@reference@prolong).tocsc())
    smoothing={}
    for name,groups in (("C-point",point),("C-patch",patch)):
        s=additive(reference,groups)
        omega=stable_relaxation(s,reference)
        cycle=gcycle(reference,s,omega,prolong,coarse)
        factors={}
        for label,x in probes.items():
            r=reference@x
            energy=x@r
            if energy<=0:
                raise ValueError("missing energy in masked smoothing probe")
            after_sweep=x-omega*(s@r)
            after_cycle=x-cycle(r)
            factors[label]=dict(sweep=float(np.sqrt(after_sweep@(reference@after_sweep)/energy)),
                                cycle=float(np.sqrt(after_cycle@(reference@after_cycle)/energy)))
        smoothing[name]=dict(omega=float(omega),energy_ratios=factors)
    return dict(operators=out,point_block_control=controls,smoothing=smoothing,interface_components=int(interface.sum()),
                max_fraction_diagonal_omitted=float(omitted.max()))


def run(path, dt, fallback=False, diagnostics=False):
    stop_controls()
    nodes,volume,leaves,p,curl,cpp_inverse = read_rows(path)
    extent=int(nodes.max())
    tick=16./extent
    h=independent_geometry(nodes,leaves,p,curl,volume,tick)
    faults=operator_faults(p,curl,volume,h)
    free=free_indices(nodes,extent)
    v=np.repeat(volume,3)
    gram=sp.diags(v)
    vacuum=gram+(.5*dt)**2*curl.T@sp.diags(np.repeat(h**3,3))@curl
    # Integral of Q1_i Q1_j factors into three 1-D moments, exactly
    # integrated by the 2x2x2 Gauss sites of the quiet loading.
    local=np.prod(np.where(BITS[:,None,:]==BITS,1/3,1/6),axis=2)
    def mass(density):
        return (p.T@sp.kron(sp.diags(density*h**3),local,format="csr")@p).tocsr()
    t=np.array([.75,-.25,1.])
    test=(gram+.25*curl.T@sp.diags(np.repeat(h**3,3))@curl+sp.kron(mass(1.),I3+np.outer(t,t))).tocsr()
    for i,inv in enumerate(cpp_inverse):
        if np.max(abs(test[3*i:3*i+3,3*i:3*i+3].toarray()@inv-I3))>1e-11:
            raise ValueError("C++ principal block disagrees with independent quadrature")
    q,blocks,stars=hierarchy(nodes,p,free,extent)
    center=tick*(leaves[:,:3]+leaves[:,3:]*.5)
    distance=np.linalg.norm(center,axis=1)-4
    # Signed distance to a closed finite cylinder (caps at x=4 and 12).
    radial=np.linalg.norm(center[:,1:],axis=1)-2
    axial=abs(center[:,0]-8)-4
    d_w=np.hypot(np.maximum(radial,0),np.maximum(axial,0))+np.minimum(np.maximum(radial,axial),0)
    taper=np.clip(distance/2,0,1)*np.clip(d_w/2,0,1)
    m=mass(taper)
    if not np.any(taper==0) or not np.any(taper==1):
        raise ValueError("manufactured mesh did not sample both vacuum and full density")
    vac=vacuum[free][:,free].tocsr()
    v=v[free]
    coord=tick*nodes[free//3]
    d=free%3
    # Prescribe the same physical functions and support on both meshes.
    # Their exact discrete solutions are known, avoiding a reference fit
    # from any candidate. Traces at eliminated PEC rows are zero.
    phase=coord@np.array([1.,2.,3.])*np.pi/32
    manufactured={"oblique":np.sin(phase+.5*d),
                  "gradient":(d+1)*np.cos(phase),
                  "interface":np.exp(-((coord[:,0]-8)/3)**2)*np.cos(phase+d),
                  "wake":np.exp(-np.sum((coord-[8,0,0])**2,axis=1)/25)*np.cos(phase+d),
                  "broadband":np.random.default_rng(34027).normal(size=len(free))}
    cases=[]
    for omega_pe,omega_e in [(2.5,2),(10.,10),(30.,10)]:
        for direction in ([0,0,1],[1,0,2]):
            unit=np.array(direction)/np.linalg.norm(direction)
            rotation=np.zeros((3,3))
            for q_over_m,mass_ratio in [(-1.,1.),(1./25,25.)]:
                t=.5*dt*q_over_m*omega_e*unit
                skew=np.column_stack([np.cross(e,t) for e in I3])
                rotation+=(.5*dt*omega_pe)**2/mass_ratio*(I3+np.outer(t,t)+skew)/(1+t@t)
            # Retain the Hall/skew term in every outer matrix product.
            # Symmetrize only the matrix used to construct the right inverse.
            a=(vac+sp.kron(m,rotation,format="csr")[free][:,free]).tocsr()
            if diagnostics:
                cases.append(dict(omega_pe=omega_pe,omega_e=omega_e,direction=direction,
                                  diagnostics=diagnose(nodes,free,p,curl,h,taper,rotation,
                                                       v,vac,a,dt,manufactured)))
                continue
            ar=((a+a.T)*.5).tocsr()
            aw=a.astype(np.longdouble)
            shared_start=time.perf_counter()
            coarse=splu((q.T@ar@q).tocsc())
            coarse_s=time.perf_counter()-shared_start
            case=dict(omega_pe=omega_pe,omega_e=omega_e,direction=direction,arms={})
            arms=(["D-Schwarz"] if fallback else ["identity","volume","vacuum-diagonal","scalar-jacobi",
                                                  "point-jacobi","two-sweep","C-point","C-patch"])
            for arm in arms:
                start=time.perf_counter()
                omega=None
                fill=0
                if arm=="D-Schwarz":
                    pc,fill=schwarz_fallback(ar,q,coarse,nodes,free,extent)
                elif arm in ("identity","volume","vacuum-diagonal","scalar-jacobi"):
                    diag={"identity":np.ones_like(v),"volume":v,"vacuum-diagonal":vac.diagonal(),
                          "scalar-jacobi":ar.diagonal()}[arm]
                    pc=lambda r:r/diag
                else:
                    s=additive(ar,stars if arm=="C-patch" else blocks)
                    if arm=="point-jacobi":
                        pc=lambda r:s@r
                    else:
                        omega=stable_relaxation(s,ar)
                        if arm=="two-sweep":
                            def pc(r):
                                z=omega*(s@r)
                                return z+omega*(s@(r-ar@z))
                        else:
                            pc=gcycle(ar,s,omega,q,coarse)
                setup=time.perf_counter()-start+(coarse_s if arm.startswith("C-") or fallback else 0.)
                vals={}
                for name,truth in manufactured.items():
                    rhs=a@truth
                    start=time.perf_counter()
                    x,stats=certified_solve(a,aw,pc,rhs,np.zeros_like(truth),v)
                    stats["seconds"]=time.perf_counter()-start
                    stats["error"]=float(np.linalg.norm(np.sqrt(v)*(x-truth))/np.linalg.norm(np.sqrt(v)*truth))
                    if stats["error"]>1e-8:
                        stats["status"]="FAIL"
                    vals[name]=stats
                case["arms"][arm]=dict(setup_s=setup,omega=omega,local_lu_nonzeros=fill,rhs=vals)
            cases.append(case)
    return dict(cells=len(h),dofs=len(free),dt=dt,coarse_cells_per_axis=extent,assembly_faults=faults,
                vacuum_leaves=int(sum(taper==0)), cases=cases)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geometry",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--dt",type=float,choices=(.5,1.),default=1.)
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument("--fallback",action="store_true",help="test additive Schwarz after the primary cycles")
    modes.add_argument("--diagnostics",action="store_true",help="isolate operator terms and fine-leaf contributions to the nodal blocks")
    arg=parser.parse_args()
    result=run(arg.geometry,arg.dt,arg.fallback,arg.diagnostics)
    arg.output.write_text(json.dumps(result,indent=2)+"\n")
    if arg.diagnostics:
        raise SystemExit(int(any(r["status"]!="PASS" for case in result["cases"]
                             for group in ("operators","point_block_control")
                             for runs in case["diagnostics"][group].values() for r in runs.values())))
    raise SystemExit(int(any(r["status"]!="PASS" for case in result["cases"]
                             for arm in case["arms"].values() for r in arm["rhs"].values())))
