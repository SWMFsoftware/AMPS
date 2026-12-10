"""Independent, linearized nodal fast wave on the fixed periodic AMR mesh.

The quiet equilibrium has zero velocity. At first order the field gather and
velocity deposit therefore use the undisplaced Gauss sites, and the rotation
uses only the guide. The code works in Gaussian units with |q|=m_e=c=1 and
B0=2. It assembles sparse matrices from the analytic leaf shapes, independent
of AMPS's mesh, constraints, MPI exchange and Krylov implementation.
"""

from itertools import product
from math import comb
from inspect import signature
from types import SimpleNamespace

import numpy as np
from scipy import sparse
from scipy.linalg import solve
from scipy.sparse.linalg import LinearOperator, gmres, splu

import score_analytic_wave as uniform
import fw_bloch as bloch


CORNERS = np.array(list(product((0, 1), repeat=3)))


def assembly(meta):
    """Return a full 3-D leaf tiling and the periodic corner trace P."""
    tick = meta["h"] / 2
    period = np.rint(np.array(meta["periods"]) / tick).astype(int)
    lows, widths = [], []
    lo,hi=meta.get("packet_patch",(256,512))
    patch_min = (lo, 0, 0) if meta["packet"] else (16, 4, 2)
    patch_max = (hi, *meta["periods"][1:]) if meta["packet"] else (48, 12, 6)
    coarse = set()
    for x in product(*(range(0, p, 2) for p in period)):
        inside = all(lo <= (d+1)*tick < hi for lo, d, hi in zip(patch_min, x, patch_max))
        if inside and meta["fine_cells"]:
            lows.extend(np.array(x) + CORNERS)
            widths.extend([1]*8)
        else:
            lows.append(x)
            widths.append(2)
            coarse.add(x)
    lows, widths = np.array(lows), np.array(widths)
    assert len(lows) == meta["cells"]
    points = (lows[:, None, :] + widths[:, None, None]*CORNERS) % period
    keys, inverse = np.unique(points.reshape(-1, 3), axis=0, return_inverse=True)
    rows, cols, weights, rules, masters = [], [], [], [], {}
    for v in keys:
        # A coarse-cell trace extends to this vertex if its lower
        # coordinate is below v by 0, 1 or 2 ticks in every direction.
        opts = [[1] if u % 2 else [0, 2] for u in v]
        parents = [a for a in product(*opts) if tuple((v-a) % period) in coarse]
        rule = {tuple(v): 1.}
        if parents and any(v % 2):
            parent = np.array(parents[0])
            rule = {}
            for corner, weight in zip((v-parent+2*CORNERS) % period,
                                      np.prod(np.where(CORNERS, parent/2, 1-parent/2), axis=1)):
                if weight:
                    # The two ends of a coarse transverse edge can
                    # become one master in a single-tile torus.
                    key = tuple(corner)
                    rule[key] = rule.get(key,0.)+weight
        rules.append(rule)
        for key in rule:
            if key not in masters:
                masters[key] = len(masters)
    for row, idx in enumerate(inverse):
        for key, weight in rules[idx].items():
            rows.append(row)
            cols.append(masters[key])
            weights.append(weight)
    trace = sparse.csr_matrix((weights, (rows, cols)), shape=(8*len(lows), len(masters)))
    return lows, widths, trace, np.array(list(masters))*tick


def centre_support(trace, volume):
    # Shape integrals distribute V/8 including to constrained masters.
    n = len(volume)
    return (trace.T @ sparse.csr_matrix((np.repeat(volume/8, 8),
            (np.arange(8*n),np.repeat(np.arange(n),8))))).tocsr()


def affine_centres(meta, lows, widths, masters, support, needed):
    tick = meta["h"]/2
    domain = np.array(meta["periods"])
    rows, cols, weights = [], [], []
    for i in needed:
        row = support.getrow(i)
        dx = tick*(lows[row.indices]+widths[row.indices,None]*.5)-masters[i]
        dx -= domain*np.floor(dx/domain+.5)
        w = row.data/row.data.sum()
        # Minimize sum((w_affine-w0)^2/w0) subject to unit zeroth
        # moment and zero first moments. Solve the full four moments.
        features = np.column_stack((np.ones(len(dx)),dx))
        coeff = solve((features.T*w) @ features,[1.,0.,0.,0.],assume_a="pos")
        rows.extend([i]*len(w))
        cols.extend(row.indices)
        weights.extend(w*(features @ coeff))
    return sparse.csr_matrix((weights,(rows,cols)),shape=(len(masters),len(lows)))


def pick_probes(meta, lows, widths, trace, masters):
    """Independent CIC and affine-exact centre reconstruction at probes."""
    tick = meta["h"]/2
    support = centre_support(trace,(tick*widths)**3)
    cells = {tuple(low): i for i, low in enumerate(lows)}
    picked = []
    for x in np.array(meta["probes"]):
        low = np.floor(x/(2*tick)).astype(int)*2
        leaf = cells[tuple(low)]
        if widths[leaf] == 1:
            leaf = cells[tuple(np.floor(x/tick).astype(int))]
        pos = (x/tick-lows[leaf])/widths[leaf]
        local = np.prod(np.where(CORNERS,pos,1-pos),axis=1)
        picked.append(sparse.csr_matrix(local) @ trace[8*leaf:8*(leaf+1)])
    pick_e = sparse.vstack(picked).tocsr()
    needed = np.unique(pick_e.indices)
    return pick_e, pick_e @ affine_centres(meta,lows,widths,masters,support,needed)


def tiled_probes(meta, geometry, larger):
    """Observe one dynamical tile with the affine support in its neighbours."""
    lows,widths,trace,masters = geometry
    ll,lw,lp,lm = assembly(larger)
    electric,magnetic = pick_probes(larger,ll,lw,lp,lm)
    tick = meta["h"]/2
    period = np.rint(np.array(meta["periods"])/tick).astype(int)
    # The affine B reconstruction uses distinct neighbouring cells
    # even if their evolving centre DOFs are periodic copies. Fold
    # the observation maps only after reconstructing on the two-tile
    # support, so both signs of half-cell displacement are retained.
    def repetition(points, other, integer_period):
        key = {tuple(p):i for i,p in enumerate(points)}
        indices = [key[tuple(p % integer_period)] for p in other]
        return sparse.csr_matrix((np.ones(len(other)),(np.arange(len(other)),indices)),
                                 shape=(len(other),len(points)))
    repeat_e = repetition(np.rint(masters/tick).astype(int),np.rint(lm/tick).astype(int),period)
    repeat_b = repetition(lows,ll,period)
    return electric @ repeat_e, magnetic @ repeat_b

def launch_modes(meta):
    """Reference-unit magnetic, electric and velocity phasors."""
    centre,power=meta.get("packet_spectrum",(32,20))
    first=centre-power//2
    numbers = range(first,first+power+1) if meta["packet"] else (int(meta["periods"][0]/32),)
    wave_modes = []
    for m in numbers:
        k = 2*np.pi*m/meta["periods"][0]
        if meta.get("reverse"):
            k = -k
        if meta["vacuum"]:
            w = k
            ep = np.array([0,1,0],complex)
            vp = np.zeros((2,3),complex)
        else:
            _, w, ep, bp, vp = uniform.continuum(k)
            ep, vp = ep/bp[2], np.asarray(vp)/bp[2]
        b = 2*meta["amplitude"]
        if meta["packet"]:
            b *= (comb(power,m-first)/2**power)*np.exp(-1j*k*meta.get("packet_centre",-128.))
        wave_modes.append((k,w,b,b*ep,b*vp))
    return wave_modes


def startup_moments(meta):
    """Integrate the declared marker moments without using any AMPS labels."""
    h = meta["h"]
    _, ly, lz = meta["periods"]
    area = ly*lz
    patch_start, patch_end, patch_area = (*meta.get("packet_patch",(256,512)),area) if meta["packet"] else (16,48,32)
    sites, weights = [], []
    gauss = .5+np.array([-1,1])*np.sqrt(3)/6
    for left in np.arange(0,meta["periods"][0],h):
        fine_area = patch_area if meta["fine_cells"] and patch_start<=left<patch_end else 0.
        if area>fine_area:
            sites.extend(left+h*gauss)
            weights.extend([h*(area-fine_area)/2]*2)
        if fine_area:
            for start in (left,left+h/2):
                sites.extend(start+h/2*gauss)
                weights.extend([h*fine_area/4]*2)
    x = np.array(sites)
    basis = np.array(weights)*np.exp(-2j*np.pi*x/32)
    moments = np.zeros((2,4),complex)
    for k,w,_,_,velocity in launch_modes(meta):
        phase = np.exp(1j*k*x)
        for s in range(2):
            for d in range(2):
                moment = velocity[s,d]*phase
                moments[s,d] += basis @ moment.real
                moments[s,d+2] += basis @ (1j/w*moment*np.exp(-1j*w*meta["dt"]/2)).real
    return moments

def linear_history(meta, fault=None, observe_on=None, finite_amplitude=False):
    """Advance E, B and the integrated per-species velocity moments.

    Let S=P^T M_CIC P, D=diag(S 1) and C be the leaf-centre curl.
    The mechanical moment is U_s=P^T H^T W v_s and its midpoint value
    is R_s (U_s + dt q_s n0 S E_mid/(2 m_s)). Since R_s is the same at
    all equilibrium sites, this compressed moment evolves exactly in
    the linearized system. Eliminate B_mid=B-dt C E_mid/2 before the solve.
    """
    lows, widths, trace, masters = assembly(meta)
    if observe_on is None:
        pick_e, pick_b = pick_probes(meta,lows,widths,trace,masters)
    else:
        pick_e, pick_b = tiled_probes(meta,(lows,widths,trace,masters),observe_on)
    tick = meta["h"]/2
    h = widths*tick
    centers = (lows+widths[:,None]/2)*tick
    volume = h**3
    half = meta["dt"]/2
    pi4 = 4*np.pi
    reference_density = 6.25/pi4
    components = len(masters)
    curl_deriv = []
    for d in range(3):
        leaf_derivative = sparse.csr_matrix((np.tile(2*CORNERS[:,d]-1,len(lows))/np.repeat(4*h,8),
                             (np.repeat(np.arange(len(lows)),8),np.arange(8*len(lows)))))
        curl_deriv.append(leaf_derivative @ trace)
    dx,dy,dz = curl_deriv
    curl = sparse.bmat([[None,-dz,dy],[dz,None,-dx],[-dy,dx,None]],format="csr")
    curl_dual = curl.T @ sparse.diags(np.tile(volume,3))
    entries = np.prod(np.where(CORNERS[:,None,:]==CORNERS[None,:,:],1/3,1/6),axis=2)
    # Fault variant for checking observable sensitivity before looking
    # at the linked histories. Scale one fine leaf's response only.
    mass_vol = volume.copy()
    scatter = trace
    if fault == "fine-response":
        mass_vol[widths==1] *= 1.01
    elif fault == "hanging-transpose":
        # Keep the same gather and Maxwell curl, but drop the current
        # from a dependent fine corner instead of summing it to masters.
        keep = np.diff(trace.indptr)==1
        scatter = trace.multiply(keep[:,None]).tocsr()
    mass = scatter.T @ sparse.kron(sparse.diags(mass_vol),entries,format="csr") @ trace
    d = np.asarray(trace.T @ np.repeat(volume/8,8)).ravel()
    electric_metric = sparse.diags(np.tile(d,3))
    rotators, velocity = [], []
    modes = [(k,b,ep,vp) for k,_,b,ep,vp in launch_modes(meta)]
    e = sum(np.real(np.exp(1j*k*masters[:,0,None])*ep) for k,_,ep,_ in modes)
    b = np.zeros((len(h),3))
    b[:,2] = sum(np.real(np.exp(1j*k*centers[:,0])*amp) for k,amp,_,_ in modes)
    if not meta["vacuum"]:
        for s, (q,mass_s) in enumerate(((1.,25.),(-1.,1.))):
            gyro = 2*q/mass_s
            rotators.append(np.linalg.inv(np.eye(3) + half*gyro*np.array([[0,-1,0],[1,0,0],[0,0,0]])))
            # Integrate the quiet marker velocities with two Gauss
            # points per axis, exactly the declared eight-site lattice.
            local = np.zeros((len(lows),8,3))
            for gauss in .5+(2*CORNERS-1)*np.sqrt(3)/6:
                xv = (lows[:,0]+widths*gauss[0])*tick
                v = sum(np.real(np.exp(1j*k*xv[:,None])*vp[s]) for k,_,_,vp in modes)
                w = np.prod(np.where(CORNERS,gauss,1-gauss),axis=1)
                local += v[:,None,:]*w[None,:,None]*(reference_density*volume[:,None,None]/8)
            velocity.append(scatter.T @ local.reshape(-1,3))
    response = sum((reference_density/m)*r for m,r in zip((25.,1.),rotators)) if rotators else np.zeros((3,3))
    matrix = (electric_metric+half**2*(curl_dual @ curl+pi4*sparse.kron(response,mass))).tocsc()
    direct = splu(matrix,permc_spec="MMD_AT_PLUS_A")
    if finite_amplitude:
        if fault is not None or meta["vacuum"] or observe_on is not None:
            raise ValueError("finite-amplitude calibration needs the full loaded geometry")
        affine = affine_centres(meta,lows,widths,masters,centre_support(trace,volume),range(components))
        return finite_history(meta,trace,affine,pick_e,pick_b,lows*tick,h,e,b,
                              curl,curl_dual,electric_metric,direct)
    history, relative = [], []
    for n in range(meta["steps"]+1):
        history.append(np.column_stack((pick_e @ e,pick_b @ b)))
        if n == meta["steps"]:
            break
        j0 = sum(q*v @ r.T for q,v,r in zip((1.,-1.),velocity,rotators)) if rotators else np.zeros_like(e)
        rhs = electric_metric @ e.T.ravel()+half*(curl_dual @ b.T.ravel()-pi4*j0.T.ravel())
        x = direct.solve(rhs)
        residual = rhs-matrix @ x
        # Direct reference refinement and a separate residual readback.
        x += direct.solve(residual)
        relative.append(np.linalg.norm(rhs-matrix @ x)/max(np.linalg.norm(rhs),np.finfo(float).tiny))
        mid = x.reshape(3,components).T
        b -= 2*half*(curl @ x).reshape(3,len(h)).T
        e = 2*mid-e
        for s, (q,m,r) in enumerate(zip((1.,-1.),(25.,1.),rotators)):
            velocity[s] = 2*(velocity[s]+half*q/m*reference_density*(mass @ mid)) @ r.T-velocity[s]
    # Match the AMPS field unit by the guide-field ratio. Time and
    # spatial units are locked by c, the frequencies and the mesh.
    return np.array(history)*(meta["guide"]/2), max(relative,default=0.)



def finite_history(meta, trace, affine, pick_e, pick_b, lower, h, e, b,
                   curl, curl_dual, electric_metric, direct):
    """Advance independent moving Gauss particles on the nodal pilot mesh."""
    half = meta["dt"]/2
    n = len(h)
    q = np.array([1.,-1.])[:,None,None,None]
    a = half*q/np.array([25.,1.])[:,None,None,None]
    w = (6.25/(4*np.pi))*h**3/8
    gauss = .5+(2*CORNERS-1)*np.sqrt(3)/6
    label = lower[:,None,:]+h[:,None,None]*gauss[None,:,:]
    pos = np.broadcast_to(label,(2,n,8,3)).copy()
    v = np.zeros_like(pos)
    for k,omega,_,_,mode in launch_modes(meta):
        phase = np.exp(1j*k*label[:,:,0])
        v += np.real(mode[:,None,None,:]*phase[None,:,:,None])
        pos += np.real((1j/omega)*mode[:,None,None,:]*phase[None,:,:,None]*np.exp(-1j*omega*half))
    history,residuals = [], []
    stiffness = half**2*(curl_dual @ curl).tocsr()
    maxwell = electric_metric+stiffness
    predict = LinearOperator(maxwell.shape,matvec=direct.solve,dtype=np.float64)
    tolerance = {"rtol" if "rtol" in signature(gmres).parameters else "tol":5e-14}
    for step in range(meta["steps"]+1):
        history.append(np.column_stack((pick_e @ e,pick_b @ b)))
        if step==meta["steps"]:
            break
        relative_pos = (pos-lower[None,:,None,:])/h[None,:,None,None]
        if np.any(relative_pos<0) or np.any(relative_pos>=1):
            raise ValueError("finite-amplitude reference marker crossed a leaf")
        shape = np.prod(np.where(CORNERS[None,None,None,:,:],
                        relative_pos[:,:,:,None,:],1-relative_pos[:,:,:,None,:]),axis=-1)

        def gather(field):
            local = (trace @ field).reshape(n,8,3)
            return np.einsum('slpj,ljd->slpd',shape,local)

        def scatter(motion):
            deposited = np.einsum('slpj,slpd,l->ljd',shape,q*motion,w)
            return trace.T @ deposited.reshape(8*n,3)

        t = a*gather(affine @ b + [0.,0.,2.])
        norm = 1+(t*t).sum(axis=-1,keepdims=True)

        def rotate(source):
            return (source+np.cross(source,t)+t*(source*t).sum(axis=-1,keepdims=True))/norm

        def schur(x):
            field = x.reshape(3,-1).T
            return maxwell @ x+4*np.pi*half*scatter(rotate(a*gather(field))).T.ravel()

        rhs = electric_metric @ e.T.ravel()+half*(curl_dual @ b.T.ravel()
              -4*np.pi*scatter(rotate(v)).T.ravel())
        solve_op = LinearOperator(maxwell.shape,matvec=schur,dtype=np.float64)
        midpoint, info = gmres(solve_op,rhs,x0=direct.solve(rhs),M=predict,
                               atol=0.,restart=12,maxiter=3,**tolerance)
        residual = np.linalg.norm(schur(midpoint)-rhs)/np.linalg.norm(rhs)
        if info!=0 or residual>1e-13:
            raise ValueError(f"finite-amplitude reference solve {step} has residual {residual}")
        residuals.append(residual)
        mid = midpoint.reshape(3,-1).T
        b -= 2*half*(curl @ midpoint).reshape(3,n).T
        e = 2*mid-e
        v = 2*rotate(v+a*gather(mid))-v
        pos += 2*half*v
    return np.array(history)*(meta["guide"]/2),max(residuals,default=0.)

def uniform_control():
    """Cross-check the full sparse step and probe against the Bloch oracle."""
    k,w,e,b,v = uniform.continuum()
    meta = dict(h=1.,periods=[32.,2.,2.],cells=128,fine_cells=0,packet=0,
                vacuum=0,probes=[[0.,.375,.375]],dt=2*np.pi/(128*w),
                steps=16,amplitude=2.5e-5,guide=2.)
    actual, residual = linear_history(meta)
    model = SimpleNamespace(h=1.,k=k,sites=bloch.lattice("gauss"))
    generator, _ = bloch.generator(model,native=True)
    scale = 2*meta["amplitude"]/b[2]
    fields = bloch.native_init(model,e*scale,b*scale)
    state = np.concatenate((*fields,bloch.velocities(model,np.array(v)*scale)))
    identity = np.eye(len(state))
    step = np.linalg.solve(identity-meta["dt"]/2*generator,identity+meta["dt"]/2*generator)
    reference = []
    for _ in actual:
        # At x=0, E is the corner value and a uniform magnetic
        # reconstruction averages the two neighbouring centre samples.
        reference.append(np.r_[state[:3],state[3:6]*(1+np.exp(-1j*k))/2].real)
        state = step @ state
    error = np.max(abs(actual[:,0,:]-reference))/(2*meta["amplitude"])
    return dict(normalized_error=error,residual=residual,
                status="PASS" if error<=1e-12 and residual<=1e-14 else "FAIL")


def slab_tile(meta, transverse=(2.,2.)):
    """Reduce only by coarse-cell translations in the transverse plane.

    The slab, material, quadrature, launch and constraints are invariant
    under these translations. Retain all fine parity groups and at least
    two coarse cells in each transverse direction for the affine B probe.
    """
    size = np.array([meta["periods"][0],*transverse])
    step = meta["h"]
    coarse_x = int(size[0]/step)
    lo,hi=meta.get("packet_patch",(256,512))
    patch_x = int((hi-lo)/step) if meta["fine_cells"] else 0
    section = int(np.prod(size[1:])/step**2)
    return dict(meta,periods=size.tolist(),cells=(coarse_x+7*patch_x)*section,
                fine_cells=8*patch_x*section,
                probes=(np.array(meta["probes"])%size).tolist())


def slab_history(meta, fault=None):
    tile = (meta["h"],meta["h"])
    return linear_history(slab_tile(meta,tile),fault=fault,
                          observe_on=slab_tile(meta,(2*tile[0],2*tile[1])))


def slab_control(meta):
    """The production packet has no transverse variation on the coarse lattice."""
    # Seed directly at the interface for this mathematical reduction
    # control. The operational packet starts 384 units upstream.
    probes = [[x,y,z] for x,y,z in product((255.375,256.375,257.375),(.125,.625),(.125,.625))]
    short = dict(meta,steps=4,packet_centre=256.,probes=probes)
    small, r1 = slab_history(short)
    large, r2 = linear_history(slab_tile(short,(4.,4.)))
    error = np.max(abs(small-large))/abs(meta["guide"]*meta["amplitude"])
    return dict(tiled_probe_error=error,residual=max(r1,r2),status="PASS" if error<1e-12 else "FAIL")
