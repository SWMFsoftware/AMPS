"""Independent linearized Bloch models of the cold quiet-start fast wave.

Written for the review of test/srcFastWave/ANALYTIC_FAST_WAVE_PROPOSAL.md.
Nothing here is AMPS output. The models are my own reading of the two
discretizations:

  native / composite nodal  E at cell corners, B at cell centres,
                            trilinear (CIC) gather and deposit, lumped
                            node volume h^3, second-order curl pair.
  edge/face                 half-cell cochains. An edge basis is linear
                            "integral" (psi_0 = 3-4t, psi_1 = 4t-1) along
                            its own direction and quadratic Lagrange
                            (nodes 0, 1/2, 1) across it; a face basis is
                            psi along both in-face directions and Lagrange
                            along the normal (compatible_field.h:94,
                            compatible_field_gather.h:43-60). Exact Gram
                            matrices, exact incidence curl, gather and
                            deposit as transposes.

Linearization. With zero equilibrium drift, E0 = 0 and a uniform guide
field, every first-order term is independent of the marker displacement:
the gather of E, the deposit of v and the rotation by B0 are all evaluated
at the unperturbed sites. Midpoint ECSIM (theta = 1/2, Lapenta2017
rotation) is then exactly the implicit midpoint rule applied to the
semi-discrete linear system below.

Geometry. k is along x. The box is one cell thick in y and z with
periodic wrap, i.e. the Bloch reduction at k_y = k_z = 0 that keeps the
within-cell transverse structure (the vertex and mid half-nodes).
Variables are the +k Bloch amplitudes of cell 0.

Reference units (proposal section 1): c = 1, Gaussian, m_e = 1,
m_i = 25, q = +-1, B0 = 2 along z, n0 = 6.25/(4 pi) per species.
"""
from itertools import product

import numpy as np

C_LIGHT = 1.0
B0 = 2.0
SPECIES = ((1.0, 25.0), (-1.0, 1.0))          # (charge, mass): ion, electron
N0 = 6.25/(4*np.pi)
GL3 = (np.array([0.5 - np.sqrt(15)/10, 0.5, 0.5 + np.sqrt(15)/10]),
       np.array([5/18, 8/18, 5/18]))          # 3-point Gauss-Legendre on [0, 1]


def psi(a, t):
    return 3 - 4*t if a == 0 else 4*t - 1


def dpsi(a, t):
    return -4.0 if a == 0 else 4.0


def lag(n, t):
    return (2*(t - .5)*(t - 1), 4*t*(1 - t), 2*t*(t - .5))[n]


def dlag(n, t):
    return (4*t - 3, 4 - 8*t, 4*t - 1)[n]


def lattice(kind):
    """Reference-coordinate marker sites in one cell."""
    one = {"quarter": [.25, .75],
           "eighth": [.125, .375, .625, .875],
           "gauss": [.5 - np.sqrt(3)/6, .5 + np.sqrt(3)/6]}
    if kind == "legacy-z":                    # 1/4, 3/4 in x and y, z at the cell centre
        return [np.array((x, y, .5)) for x in one["quarter"] for y in one["quarter"]]
    s = one[kind]
    return [np.array(p) for p in product(s, s, s)]


# ------------------------------------------------------------------ edge/face element
def element():
    """Element-local edges and faces of one cell (3 directions, 3 half-nodes)."""
    edges, faces = [], []
    for c in range(3):
        t1, t2 = [d for d in range(3) if d != c]
        for a in (0, 1):
            for n1 in range(3):
                for n2 in range(3):
                    nodes = {t1: n1, t2: n2}
                    edges.append((c, a, nodes))
        for n in range(3):
            for a1 in (0, 1):
                for a2 in (0, 1):
                    faces.append((c, n, {t1: a1, t2: a2}))
    return edges, faces


def edge_value(edge, p, h):
    c, a, nodes = edge
    f = psi(a, p[c])/h
    for d, n in nodes.items():
        f *= lag(n, p[d])
    out = np.zeros(3)
    out[c] = f
    return out


def face_value(face, p, h):
    c, n, ints = face
    f = lag(n, p[c])/h**2
    for d, a in ints.items():
        f *= psi(a, p[d])
    out = np.zeros(3)
    out[c] = f
    return out


def edge_curl(edge, p, h):
    """Physical curl of one edge basis function at reference point p."""
    c, a, nodes = edge
    grad = np.zeros(3)
    for j in range(3):
        f = (dpsi(a, p[c]) if j == c else psi(a, p[c]))
        for d, n in nodes.items():
            f *= dlag(n, p[d]) if j == d else lag(n, p[d])
        grad[j] = f/h/h
    unit = np.zeros(3)
    unit[c] = 1.
    return np.cross(grad, unit)


def local_incidence(edges, faces):
    """Element-local Stokes incidence, faces x edges."""
    index = {(c, a, tuple(sorted(n.items()))): i for i, (c, a, n) in enumerate(edges)}
    C = np.zeros((len(faces), len(edges)))
    for f, (c, n, ints) in enumerate(faces):
        d1, d2 = (c + 1) % 3, (c + 2) % 3
        a1, a2 = ints[d1], ints[d2]
        terms = ((+1, d1, a1, {d2: a2, c: n}), (+1, d2, a2, {d1: a1 + 1, c: n}),
                 (-1, d1, a1, {d2: a2 + 1, c: n}), (-1, d2, a2, {d1: a1, c: n}))
        for sign, comp, a, nodes in terms:
            C[f, index[(comp, a, tuple(sorted(nodes.items())))]] += sign
    return C


def unique_edge(edge):
    """Map an element-local edge to (unique key, x shift)."""
    c, a, nodes = edge
    shift = 0
    key = {}
    for d, n in nodes.items():
        if n == 2:
            n = 0
            shift += (d == 0)
        key[d] = n
    return (c, a, tuple(sorted(key.items()))), shift


def unique_face(face):
    c, n, ints = face
    shift = 0
    if n == 2:
        n, shift = 0, int(c == 0)
    return (c, n, tuple(sorted(ints.items()))), shift


class EdgeFace:
    def __init__(self, h, k, sites):
        self.h, self.k = h, k
        self.edges, self.faces = element()
        self.Cloc = local_incidence(self.edges, self.faces)
        ue = [unique_edge(e) for e in self.edges]
        uf = [unique_face(f) for f in self.faces]
        self.ekeys = sorted({u for u, _ in ue})
        self.fkeys = sorted({u for u, _ in uf})
        eidx = {u: i for i, u in enumerate(self.ekeys)}
        fidx = {u: i for i, u in enumerate(self.fkeys)}
        self.emap = [(eidx[u], np.exp(1j*k*h*s)) for u, s in ue]
        self.fmap = [(fidx[u], np.exp(1j*k*h*s)) for u, s in uf]
        ne, nf = len(self.ekeys), len(self.fkeys)
        # Gram matrices by 3-point Gauss quadrature (exact for these degrees).
        pts = [(np.array(p), wx*wy*wz) for (p, (wx, wy, wz)) in
               ((tuple(GL3[0][list(i)]), tuple(GL3[1][list(i)])) for i in product(range(3), repeat=3))]
        Ev = np.array([[edge_value(e, p, h) for e in self.edges] for p, _ in pts])
        Fv = np.array([[face_value(f, p, h) for f in self.faces] for p, _ in pts])
        w = np.array([wq for _, wq in pts])*h**3
        ME_loc = np.einsum("q,qad,qbd->ab", w, Ev, Ev)
        MB_loc = np.einsum("q,qad,qbd->ab", w, Fv, Fv)
        Pe = np.zeros((ne, len(self.edges)), complex)
        for a, (i, ph) in enumerate(self.emap):
            Pe[i, a] = ph
        Pf = np.zeros((nf, len(self.faces)), complex)
        for a, (i, ph) in enumerate(self.fmap):
            Pf[i, a] = ph
        self.ME = Pe.conj() @ ME_loc @ Pe.T
        self.MB = Pf.conj() @ MB_loc @ Pf.T
        # A unique face's boundary lies in this element; take each face from
        # its unshifted copy only.
        rows = [a for a, face in enumerate(self.faces) if face[1] != 2]
        self.C = np.zeros((nf, ne), complex)
        for a in rows:
            i = self.fmap[a][0]
            self.C[i] = self.Cloc[a] @ Pe.T
        self.cell_mean_E = np.einsum("q,qad->da", w, Ev) @ Pe.T / h**3     # 3 x ne
        self.cell_mean_B = np.einsum("q,qad->da", w, Fv) @ Pf.T / h**3     # 3 x nf
        self.sites = sites
        self.gather = np.array([[edge_value(e, p, h) for e in self.edges] for p in sites]
                               ).transpose(0, 2, 1) @ Pe.T                  # site x 3 x ne
        self.ne, self.nf = ne, nf

    def init_fields(self, Ehat, Bhat):
        """Exact edge integrals and face fluxes of Re[f exp(ikx)] (cell-0 amplitudes)."""
        h, k = self.h, self.k
        e = np.zeros(self.ne, complex)
        for i, (c, a, nodes) in enumerate(self.ekeys):
            nodes = dict(nodes)
            if c == 0:
                x0 = a*h/2
                e[i] = Ehat[0]*np.exp(1j*k*(x0 + h/4))*(h/2)*np.sinc(k*h/4/np.pi)
            else:
                e[i] = Ehat[c]*np.exp(1j*k*nodes[0]*h/2)*(h/2)
        b = np.zeros(self.nf, complex)
        for i, (c, n, ints) in enumerate(self.fkeys):
            ints = dict(ints)
            if c == 0:
                b[i] = Bhat[0]*np.exp(1j*k*n*h/2)*(h/2)**2
            else:
                x0 = ints[0]*h/2
                b[i] = Bhat[c]*np.exp(1j*k*(x0 + h/4))*(h/2)**2*np.sinc(k*h/4/np.pi)
        return e, b

    def forbidden_raw(self, e, b):
        ez = [i for i, key in enumerate(self.ekeys) if key[0] == 2]
        ey = [i for i, key in enumerate(self.ekeys) if key[0] == 1]
        bxy = [i for i, key in enumerate(self.fkeys) if key[0] in (0, 1)]
        bz = [i for i, key in enumerate(self.fkeys) if key[0] == 2]
        rms = lambda v: np.sqrt(np.mean(np.abs(v)**2))
        return rms(e[ez])/rms(e[ey]), rms(b[bxy])/rms(b[bz])

    def forbidden_profile(self, e, b):
        """Largest single forbidden DOF and largest transverse mean of forbidden DOFs.

        Both relative to the largest transverse mean of the carrier (E_y, B_z).
        Groups are DOFs at the same x location (node or half interval)."""
        def groups(keys, vals, comp, edge):
            out = {}
            for key, val in zip(keys, vals):
                if key[0] != comp:
                    continue
                x = (("i", key[1]) if comp == 0 else ("n", dict(key[2])[0])) if edge else \
                    (("n", key[1]) if comp == 0 else ("i", dict(key[2])[0]))
                out.setdefault(x, []).append(val)
            return out
        car_e = max(abs(np.mean(g)) for g in groups(self.ekeys, e, 1, True).values())
        car_b = max(abs(np.mean(g)) for g in groups(self.fkeys, b, 2, False).values())
        single, mean = 0., 0.
        for keys, vals, comp, edge, car in ((self.ekeys, e, 2, True, car_e), (self.fkeys, b, 0, False, car_b),
                                            (self.fkeys, b, 1, False, car_b)):
            for g in groups(keys, vals, comp, edge).values():
                single = max(single, np.max(np.abs(g))/car)
                mean = max(mean, abs(np.mean(g))/car)
        return single, mean

    def transverse_spread(self, e):
        """Max relative difference between the four transverse copies of each E_y edge."""
        groups = {}
        for i, (c, a, nodes) in enumerate(self.ekeys):
            if c == 1:
                nodes = dict(nodes)
                groups.setdefault((a, nodes[0]), []).append(e[i])
        scale = max(abs(v) for g in groups.values() for v in g)
        return max(max(abs(v - np.mean(g)) for v in g) for g in groups.values())/scale


def generator(model, native=False):
    """Continuous-time generator dy/dt = G y for (E dofs, B dofs, velocities)."""
    h, k = model.h, model.k
    sites = model.sites
    ns = len(sites)
    w = N0*h**3/ns
    if native:
        D = (np.exp(1j*k*h) - 1)/h
        ne = nf = 3
        ME = np.eye(3)*h**3
        MB = np.eye(3)*h**3
        Cm = np.zeros((3, 3), complex)          # B_cell = C E_node (curl)
        Cm[2, 1] = D                            # (curl E)_z = d_x E_y
        Cm[1, 2] = -D                           # (curl E)_y = -d_x E_z
        gather = np.array([np.eye(3)*((1 - p[0]) + p[0]*np.exp(1j*k*h)) for p in sites])
    else:
        ne, nf = model.ne, model.nf
        ME, MB, Cm, gather = model.ME, model.MB, model.C, model.gather
    nv = 2*ns*3
    G = np.zeros((ne + nf + nv, ne + nf + nv), complex)
    MEi = np.linalg.inv(ME)
    G[:ne, ne:ne+nf] = C_LIGHT*MEi @ Cm.conj().T @ MB
    G[ne:ne+nf, :ne] = -C_LIGHT*Cm
    off = ne + nf
    for s, (q, m) in enumerate(SPECIES):
        Om = q*B0/(m*C_LIGHT)
        for p in range(ns):
            j = off + 3*(s*ns + p)
            P = gather[p]                       # 3 x ne
            G[j:j+3, :ne] = (q/m)*P
            G[:ne, j:j+3] += -4*np.pi*MEi @ P.conj().T*q*w
            G[j, j+1] = Om
            G[j+1, j] = -Om
    return G, (ME, MB, Cm, gather, ne, nf, w)


def physical_mode(G, omega_guess):
    lam, vec = np.linalg.eig(G)
    om = 1j*lam                                  # exp(lam t) = exp(-i om t)
    i = np.argmin(np.abs(om - omega_guess))
    return om, i, vec


def native_init(model, Ehat, Bhat):
    h, k = model.h, model.k
    return np.array(Ehat, complex), np.array(Bhat, complex)*np.exp(1j*k*h/2)


def velocities(model, uhat):
    """uhat[s] = 3-vector amplitude; marker in cell 0 at site p."""
    h, k = model.h, model.k
    out = []
    for s in range(2):
        for p in model.sites:
            out.extend(np.array(uhat[s])*np.exp(1j*k*p[0]*h))
    return np.array(out)


def observables(model, y, native, ne, nf):
    """Cell-centre Fourier coefficients of the cell-mean Cartesian fields."""
    h, k = model.h, model.k
    e, b = y[:ne], y[ne:ne+nf]
    if native:
        mE = e*(1 + np.exp(1j*k*h))/2
        mB = b
    else:
        mE = model.cell_mean_E @ e
        mB = model.cell_mean_B @ b
    shift = np.exp(-1j*k*h/2)
    return mE*shift, mB*shift
