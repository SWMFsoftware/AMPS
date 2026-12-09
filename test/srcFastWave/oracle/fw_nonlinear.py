"""Nonlinear real-space emulation of midpoint ECSIM for the cold fast wave.

Written for review 2 of test/srcFastWave/ANALYTIC_FAST_WAVE_PROPOSAL.md.
This is my own emulation, not AMPS output. It reuses the element basis,
Gram quadrature and incidence of the first review's fw_bloch.py (imported
read-only), but it is assembled in real space on N = 2 pi/(k h) cells along
x, so it checks that model's Bloch reduction independently, and it keeps
every nonlinear term:

  * gather and deposit at the displaced marker positions x^{n+1/2};
  * the Lapenta2017 rotation with the total B = B0 z + gathered delta B^n;
  * the exact ECSIM mass-matrix solve for E^{n+1/2} (theta = 1/2).

Geometry. x is periodic with N cells. y and z are one cell thick with
periodic wrap. A y,z-uniform plane wave with the same quiet sites in every
cell stays invariant under translation by h in y and z, so the thin box
holds the full nonlinear solution of the proposed 32 x 8 x 4 box.

One step (c = 1, Gaussian):
  B_p   = B0 z + G_p b^n,  beta_p = q dt/(2 m)
  alpha_p v = (v + beta v x B_p + beta^2 (B_p.v) B_p)/(1 + beta^2 |B_p|^2)
  [ (2/dt) M_E + (dt/2) C^T M_B C + 4 pi sum_p q w beta H_p^T alpha_p H_p ] e^{n+1/2}
        = (2/dt) M_E e^n + C^T M_B b^n - 4 pi sum_p q w H_p^T alpha_p v^n
  vbar = alpha_p (v^n + beta H_p e^{n+1/2}),  v^{n+1} = 2 vbar - v^n
  e^{n+1} = 2 e^{n+1/2} - e^n,  b^{n+1} = b^n - dt C e^{n+1/2}
  x^{n+3/2} = x^{n+1/2} + dt v^{n+1}
This conserves the discrete energy exactly (checked per step).

Native: corner E, centre B, CIC gather/deposit, lumped h^3. The B gather
for the rotation is my choice and enters only at second order: "centre"
is cell-centred CIC, "corner" averages centre B to corners and applies
corner CIC. Composite nodal differs from native only in that gather, so the
two variants bracket how much a B-gather difference shows at finite
amplitude. Neither is claimed to be AMPS's exact gather.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import fw_bloch as fb

FOUR_PI = 4*np.pi


def _lagrange(T):
    return (2*(T - .5)*(T - 1), 4*T*(1 - T), 2*T*(T - .5))


def _psi(T):
    return (3 - 4*T, 4*T - 1)


class Line:
    """Global operators and gathers on the x-periodic line of cells."""

    def __init__(self, h, k, sites, native, bgather="centre"):
        self.h, self.k, self.native = h, k, native
        self.bgather = bgather                             # native only: "centre" or "corner"
        N = int(round(2*np.pi/(k*h)))
        assert abs(N*k*h - 2*np.pi) < 1e-12
        self.N = N
        self.sites = np.array(sites, float)
        self.cell = fb.EdgeFace(h, k, sites)           # key order, Bloch reference
        (self._native if native else self._edge_face)()
        self.nE, self.nB = self.ME.shape[0], self.MB.shape[0]

    # ------------------------------------------------------------ edge/face
    def _edge_face(self):
        h, N, cell = self.h, self.N, self.cell
        edges, faces = cell.edges, cell.faces
        ne, nf = cell.ne, cell.nf
        self.ne, self.nf = ne, nf
        eidx = {u: i for i, u in enumerate(cell.ekeys)}
        fidx = {u: i for i, u in enumerate(cell.fkeys)}
        ue = [fb.unique_edge(e) for e in edges]
        uf = [fb.unique_face(f) for f in faces]
        self.egl = np.array([[((i + s) % N)*ne + eidx[u] for u, s in ue] for i in range(N)])
        self.fgl = np.array([[((i + s) % N)*nf + fidx[u] for u, s in uf] for i in range(N)])
        self.ecomp = np.array([c for c, _, _ in edges])
        self.fcomp = np.array([c for c, _, _ in faces])
        # Local Gram matrices by 3-point Gauss in each direction (exact here).
        g, wg = fb.GL3
        pts = np.array([[g[i], g[j], g[l]] for i in range(3) for j in range(3) for l in range(3)])
        wq = np.array([wg[i]*wg[j]*wg[l] for i in range(3) for j in range(3) for l in range(3)])*h**3
        Ev, Fv = self.e_basis(pts), self.f_basis(pts)
        ME_loc = self._gram(wq, Ev, self.ecomp)
        MB_loc = self._gram(wq, Fv, self.fcomp)
        self.ME = self._assemble(ME_loc, self.egl, self.egl, N*ne, N*ne)
        self.MB = self._assemble(MB_loc, self.fgl, self.fgl, N*nf, N*nf)
        rows, cols, data = [], [], []
        for i in range(N):
            for a, face in enumerate(faces):
                if face[1] == 2:
                    continue
                nz = np.nonzero(cell.Cloc[a])[0]
                rows += [self.fgl[i, a]]*len(nz)
                cols += list(self.egl[i, nz])
                data += list(cell.Cloc[a, nz])
        self.C = sp.coo_matrix((data, (rows, cols)), shape=(N*nf, N*ne)).tocsr()

    @staticmethod
    def _gram(wq, V, comp):
        same = (comp[:, None] == comp[None, :]).astype(float)
        return np.einsum("q,qa,qb->ab", wq, V, V)*same

    @staticmethod
    def _assemble(loc, gr, gc, nr, nc):
        N, m = gr.shape
        mc = gc.shape[1]
        rows = np.broadcast_to(gr[:, :, None], (N, m, mc)).ravel()
        cols = np.broadcast_to(gc[:, None, :], (N, m, mc)).ravel()
        data = np.broadcast_to(loc[None], (N, m, mc)).ravel()
        return sp.coo_matrix((data, (rows, cols)), shape=(nr, nc)).tocsr()

    def e_basis(self, T):
        """Edge basis values (Np x 54); each edge points along self.ecomp."""
        if self.native:
            t = T[:, 0]
            return np.stack([1 - t]*3 + [t]*3, axis=1)
        h, L, P = self.h, _lagrange(T), _psi(T)
        out = np.empty((len(T), len(self.cell.edges)))
        for j, (c, a, nodes) in enumerate(self.cell.edges):
            f = P[a][:, c]/h
            for d, n in nodes.items():
                f = f*L[n][:, d]
            out[:, j] = f
        return out

    def f_basis(self, T):
        h, L, P = self.h, _lagrange(T), _psi(T)
        out = np.empty((len(T), len(self.cell.faces)))
        for j, (c, n, ints) in enumerate(self.cell.faces):
            f = L[n][:, c]/h**2
            for d, a in ints.items():
                f = f*P[a][:, d]
            out[:, j] = f
        return out

    # ------------------------------------------------------------ native
    def _native(self):
        h, N = self.h, self.N
        self.ne = self.nf = 3
        self.egl = np.array([[3*i + c for c in range(3)] + [3*((i + 1) % N) + c for c in range(3)]
                             for i in range(N)])
        self.ecomp = np.array([0, 1, 2, 0, 1, 2])
        self.fcomp = np.array([0, 1, 2]*(3 if self.bgather == "corner" else 2))
        self.ME = sp.identity(3*N, format="csr")*h**3
        self.MB = sp.identity(3*N, format="csr")*h**3
        rows, cols, data = [], [], []
        for i in range(N):
            j = (i + 1) % N
            rows += [3*i + 2, 3*i + 2, 3*i + 1, 3*i + 1]
            cols += [3*j + 1, 3*i + 1, 3*j + 2, 3*i + 2]
            data += [1/h, -1/h, -1/h, 1/h]
        self.C = sp.coo_matrix((data, (rows, cols)), shape=(3*N, 3*N)).tocsr()

    def b_gather(self, T, cells):
        """(values Np x m, global indices Np x m) of the B gather."""
        N = self.N
        if not self.native:
            return self.f_basis(T), self.fgl[cells]
        t = T[:, 0]
        if self.bgather == "corner":
            # Centre B averaged to corners, then corner CIC:
            # B_p = (1-t)/2 b_{i-1} + 1/2 b_i + t/2 b_{i+1}.
            cl, cr = (cells - 1) % N, (cells + 1) % N
            vals = np.stack([(1 - t)/2]*3 + [np.full_like(t, .5)]*3 + [t/2]*3, axis=1)
            idx = np.stack([3*cl + c for c in range(3)] + [3*cells + c for c in range(3)] +
                           [3*cr + c for c in range(3)], axis=1)
            return vals, idx
        up = t >= .5
        lo_cell = np.where(up, cells, (cells - 1) % N)
        w_hi = np.where(up, t - .5, t + .5)
        hi_cell = (lo_cell + 1) % N
        vals = np.stack([1 - w_hi]*3 + [w_hi]*3, axis=1)
        idx = np.stack([3*lo_cell + c for c in range(3)] + [3*hi_cell + c for c in range(3)], axis=1)
        return vals, idx

    # ------------------------------------------------------------ initial data
    def bloch_init(self, Ehat, Bhat):
        if self.native:
            return fb.native_init(self.cell, Ehat, Bhat)
        return self.cell.init_fields(Ehat, Bhat)

    def real_field(self, amp):
        """Real DOFs Re[amp_j exp(i k h i)] in cell-major order."""
        ph = np.exp(1j*self.k*self.h*np.arange(self.N))
        return np.real(np.outer(ph, amp)).ravel()

    def fourier(self, f, per):
        """+k Bloch amplitude of a cell-major real array with `per` entries per cell."""
        ph = np.exp(-1j*self.k*self.h*np.arange(self.N))
        return 2*(ph @ f.reshape(self.N, per))/self.N


def simulate(line, Ehat, Bhat, uhat, omega, dt, nsteps, record_every=1):
    """Run the nonlinear emulation; return Bloch-space histories and energy drift.

    uhat[s] are the species velocity phasors (3-vectors) at full amplitude.
    Displacements follow the proposal: xi_s = i u_s/omega, stored at t = dt/2.
    """
    h, k, N = line.h, line.k, line.N
    sites = line.sites
    ns = len(sites)
    w = fb.N0*h**3/ns
    q = np.array([s[0] for s in fb.SPECIES])
    m = np.array([s[1] for s in fb.SPECIES])
    # markers ordered (cell, species, site)
    cells = np.repeat(np.arange(N), 2*ns)
    spec = np.tile(np.repeat(np.arange(2), ns), N)
    site = np.tile(np.arange(ns), 2*N)
    X = (cells[:, None] + 0.0)*np.array([h, 0, 0]) + sites[site]*h
    U = np.array([np.asarray(uhat[s], complex) for s in range(2)])[spec]
    phase = np.exp(1j*k*X[:, 0])
    v = np.real(U*phase[:, None])
    x = X + np.real(1j*U/omega*(phase*np.exp(-1j*omega*dt/2))[:, None])
    qp, mp = q[spec], m[spec]
    beta = qp*dt/(2*mp)
    e = line.real_field(line.bloch_init(Ehat, Bhat)[0])
    b = line.real_field(line.bloch_init(Ehat, Bhat)[1])
    ME, MB, C = line.ME, line.MB, line.C
    Afield = (2/dt)*ME + (dt/2)*(C.T @ MB @ C)
    CtMB = (C.T @ MB).tocsr()
    egl, ecomp = line.egl, line.ecomp
    m_loc = egl.shape[1]
    rows = np.broadcast_to(egl[:, :, None], (N, m_loc, m_loc)).ravel()
    cols = np.broadcast_to(egl[:, None, :], (N, m_loc, m_loc)).ravel()
    sel = (ecomp[None, :] == np.arange(3)[:, None]).astype(float)        # 3 x m

    def energy(e, b, v):
        return 0.5*np.sum(mp*w*np.sum(v*v, 1)) + (e @ (ME @ e) + b @ (MB @ b))/(8*np.pi)

    W0 = energy(e, b, v)
    hist, drift, crossing = [], 0.0, False
    for n in range(nsteps + 1):
        if n % record_every == 0:
            hist.append(np.concatenate((line.fourier(e, line.ne), line.fourier(b, line.nf),
                                        _vel_fourier(line, v, ns))))
        drift = max(drift, abs(energy(e, b, v) - W0)/W0)
        if n == nsteps:
            break
        fl = np.floor(x/h)
        crossing |= bool(np.any((fl[:, 0].astype(int) % N) != cells) or np.any(fl[:, 1:] != 0))
        T = x/h - fl
        Ev = line.e_basis(T)                                  # Np x m
        Bv, Bidx = line.b_gather(T, cells)
        Bp = np.zeros((len(x), 3))
        bcomp = line.fcomp
        for c in range(3):
            jc = bcomp == c
            Bp[:, c] = np.sum(Bv[:, jc]*b[Bidx[:, jc]], 1)
        Bp[:, 2] += fb.B0
        K = np.zeros((len(x), 3, 3))                          # v x B = K v
        K[:, 0, 1], K[:, 0, 2] = Bp[:, 2], -Bp[:, 1]
        K[:, 1, 0], K[:, 1, 2] = -Bp[:, 2], Bp[:, 0]
        K[:, 2, 0], K[:, 2, 1] = Bp[:, 1], -Bp[:, 0]
        alpha = (np.eye(3)[None] + beta[:, None, None]*K +
                 (beta**2)[:, None, None]*Bp[:, :, None]*Bp[:, None, :])/(1 + beta**2*np.sum(Bp*Bp, 1))[:, None, None]
        coef = FOUR_PI*qp*w*beta
        Mp = coef[:, None, None]*Ev[:, :, None]*alpha[:, ecomp[:, None], ecomp[None, :]]*Ev[:, None, :]
        Mcell = Mp.reshape(N, 2*ns, m_loc, m_loc).sum(1)
        A = Afield + sp.coo_matrix((Mcell.ravel(), (rows, cols)), shape=Afield.shape).tocsr()
        av = np.einsum("pij,pj->pi", alpha, v)                # alpha v^n
        jt = (qp*w)[:, None]*Ev*av[:, ecomp]                  # Np x m
        J = np.zeros(line.nE)
        np.add.at(J, egl[cells].ravel(), jt.ravel())
        rhs = (2/dt)*(ME @ e) + CtMB @ b - FOUR_PI*J
        eh = spla.spsolve(A.tocsc(), rhs)
        Ep = np.einsum("cm,pm->pc", sel, Ev*eh[egl[cells]])
        vbar = np.einsum("pij,pj->pi", alpha, v + beta[:, None]*Ep)
        v = 2*vbar - v
        b = b - dt*(C @ eh)
        e = 2*eh - e
        x = x + dt*v
    return np.array(hist), drift, crossing


def _vel_fourier(line, v, ns):
    """Bloch amplitudes of velocities in fw_bloch order (species, site, component)."""
    N = line.N
    ph = np.exp(-1j*line.k*line.h*np.arange(N))
    vv = v.reshape(N, 2*ns*3)
    return 2*(ph @ vv)/N
