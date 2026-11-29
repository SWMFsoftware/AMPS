#!/usr/bin/env python3
"""
Linear (von Neumann) stability of three couplings of guiding-centre (GC) electrons to
Maxwell's equations, Gaussian units with c=1, single Fourier mode, spectral curl.
Ions immobile (high-frequency electron modes are the stiff ones).

Mode 1: parallel electrostatic Langmuir oscillation, k || B0 (GC parallel inertia).
Mode 2: parallel-propagating transverse mode, k || B0 (GC E x B Hall current) -> whistler.

Schemes
  AMPS-now : ECSIM theta-scheme for E,B; electron current EXPLICIT, lagged one solve
             (deposited after the mover, which read E^{n+1}); electrons absent from M.
  GC-impl  : same field scheme, electron response inside the solve (GC mass matrix):
             parallel  v^{n+1} = v^n + (q dt/m) E^{n+theta}, J = q n (v^n+v^{n+1})/2
             E x B     J = rho_e c E^{n+theta} x B0 / B0^2
  explicit : Yee/leapfrog fields + explicit electrons (standard explicit PIC).
Spectral radius > 1 + 1e-12 means exponential growth.
"""
import numpy as np

def langmuir(scheme, wpe_dt, theta=0.5):
    # state (E, v) ; 4*pi*n*q*q/m = wpe^2 ; work with u = 4*pi*n*q*v (current-like)
    w2 = wpe_dt**2
    if scheme == "AMPS-now":
        # E^{n+th} = E^n - th*dt*u^n ; E^{n+1} = E^n - dt*u^n ; u^{n+1} = u^n + w2/dt^2*dt*E^{n+1}
        A = np.array([[1.0, -1.0], [w2, 1.0 - w2]])        # (E, dt*u) variables
    elif scheme == "GC-impl":
        # u^{n+1} = u^n + w2 E^{n+th}/dt (scaled); J = (u^n+u^{n+1})/2
        # E^{n+th} = E^n - th*( u^n + 0.5*w2*E^{n+th} )   [dt*u scaled]
        # -> E^{n+th} (1 + 0.5*th*w2) = E^n - th*U^n
        a = 1.0 + 0.5 * theta * w2
        Eth = np.array([1.0 / a, -theta / a])
        Un1 = np.array([0.0, 1.0]) + w2 * Eth
        En1 = (Eth - (1 - theta) * np.array([1.0, 0.0])) / theta
        A = np.vstack([En1, Un1])
    elif scheme == "explicit":
        A = np.array([[1.0, -1.0], [w2, 1.0 - w2]])        # leapfrog
    return max(abs(np.linalg.eigvals(A)))

def whistler(scheme, k, dt, wpe_over_wce, wce=1.0, theta=0.5):
    """transverse k||B0 mode; variables (Ex,Ey,Bx,By); c=1; Hall: 4piJ = -(wpe^2/wce) E x z"""
    H = wpe_over_wce**2 * wce            # wpe^2/wce
    # curl operators for exp(ikz): (curl F)_x = -ik F_y, (curl F)_y = ik F_x
    C = np.array([[0, -1j * k], [1j * k, 0]])
    # E x z : (Ey, -Ex)
    X = np.array([[0, 1], [-1, 0]], dtype=complex)
    I2 = np.eye(2)
    if scheme in ("AMPS-now", "GC-impl"):
        # unknown Eth. B^{n+th} = B^n - th*dt*C Eth.
        # Eth - E^n = th*dt*( C B^{n+th} - 4piJ )
        if scheme == "AMPS-now":
            # 4piJ = -H X E^n (lagged)
            L = I2 + (theta * dt)**2 * C @ C
            R_E = I2 + theta * dt * H * X
            R_B = theta * dt * C
        else:
            # 4piJ = -H X Eth
            L = I2 + (theta * dt)**2 * C @ C - theta * dt * H * X
            R_E = I2
            R_B = theta * dt * C
        Li = np.linalg.inv(L)
        Eth_E, Eth_B = Li @ R_E, Li @ R_B
        En1_E = (Eth_E - (1 - theta) * I2) / theta
        En1_B = Eth_B / theta
        Bn1_E = -dt * C @ Eth_E
        Bn1_B = I2 - dt * C @ Eth_B
        A = np.block([[En1_E, En1_B], [Bn1_E, Bn1_B]])
    else:
        # leapfrog: B^{n+1/2} = B^{n-1/2} - dt C E^n ; E^{n+1} = E^n + dt(C B^{n+1/2} + H X E^n)
        BE, BB = -dt * C, I2
        EE = I2 + dt * C @ BE + dt * H * X
        EB = dt * C @ BB
        A = np.block([[EE, EB], [BE, BB]])
    return max(abs(np.linalg.eigvals(A)))

print("Mode 1: parallel Langmuir oscillation (k||B), spectral radius")
print(f"{'wpe*dt':>8} {'AMPS-now':>10} {'GC-impl':>10} {'explicit':>10}")
for wdt in [0.5, 1.0, 1.9, 2.1, 5.0, 20.0, 200.0]:
    print(f"{wdt:8.1f} {langmuir('AMPS-now', wdt):10.4f} {langmuir('GC-impl', wdt):10.4f} {langmuir('explicit', wdt):10.4f}")

print()
print("Mode 2: whistler (k||B0), wpe/wce = 100, wce = 1; k in units of 1/d_e (d_e = c/wpe)")
r = 100.0
de = 1.0 / (r * 1.0)            # c/wpe with c=1, wce=1
for kde in [0.3, 1.0, 3.0]:
    k = kde / de
    w_wh = (k * de)**2 * 1.0 / (1.0)   # GC-EMHD whistler (no electron inertia): w = k^2 d_e^2 wce
    print(f"  k d_e = {kde}: GC whistler frequency = {w_wh:.2f} wce ; c k = {k:.1f} wce")
    print(f"  {'wce*dt':>8} {'AMPS-now':>10} {'GC-impl':>10} {'explicit':>10}")
    for dt in [1e-3, 1e-2, 0.1, 1.0, 10.0]:
        print(f"  {dt:8.0e} {whistler('AMPS-now', k, dt, r):10.4f} {whistler('GC-impl', k, dt, r):10.4f} {whistler('explicit', k, dt, r):10.4f}")

# ---------------------------------------------------------------------------------
# Continuous-model eigenfrequencies (no time discretization), k || B0 transverse.
# GC electrons: J_perp = rho_e c E x B0/B0^2 (+ optional polarization current
# J_pol = (n m c^2/B0^2) dE/dt -> eps_perp = 1 + wpe^2/wce^2).  Ions immobile.
#   eps_perp dE/dt = curl B - 4 pi J_Hall ,  dB/dt = -curl E      (c = 1)
# Compare with the cold full-orbit electron fluid (exact cold-plasma R/L branches).
# ---------------------------------------------------------------------------------
def continuous_modes(k, r, polarization):
    H = r**2                      # wpe^2/wce with wce=1
    eps = 1.0 + (r**2 if polarization else 0.0)
    C = np.array([[0, -1j * k], [1j * k, 0]])
    X = np.array([[0, 1], [-1, 0]], dtype=complex)
    M = np.block([[H * X / eps, C / eps], [-C, np.zeros((2, 2))]])
    w = np.linalg.eigvals(M) / 1j            # d/dt = -i w  ->  eigenvalue = -i w
    return np.sort(np.abs(w.real))

def cold_fullorbit_modes(k, r):
    # exact cold electron fluid, ions immobile, k||B0: n^2 = R or L ; solve for w>0
    wpe2 = r**2
    roots = []
    for sgn in (+1, -1):   # R: w^2 - k^2 - wpe2 w/(w - wce)=0 ; L: ... (w + wce)
        # (w^2 - k^2)(w - s*wce) - wpe2 w = 0  -> cubic in w
        coeffs = [1.0, -sgn * 1.0, -(k**2 + wpe2), sgn * k**2 * 1.0]
        rr = np.roots(coeffs)
        roots += [x.real for x in rr if abs(x.imag) < 1e-9 and x.real > 0]
    return np.sort(roots)

print()
print("Continuous k||B0 transverse eigenfrequencies |w|/wce, wpe/wce = 100")
for kde in [0.3, 1.0, 3.0]:
    k = kde * r                   # k d_e = kde with d_e = 1/r
    print(f"  k d_e={kde}:")
    print(f"     GC, no electron polarization : {np.round(continuous_modes(k, r, False), 3)}")
    print(f"     GC, with electron polarization: {np.round(continuous_modes(k, r, True), 3)}")
    print(f"     cold full-orbit electrons     : {np.round(cold_fullorbit_modes(k, r), 3)}")

# explicit leapfrog with a locally time-centred (pointwise Crank-Nicolson) Hall term
def whistler_explicit_centred(k, dt, r):
    H = r**2
    C = np.array([[0, -1j * k], [1j * k, 0]]); X = np.array([[0, 1], [-1, 0]], dtype=complex); I2 = np.eye(2)
    BE, BB = -dt * C, I2
    Li = np.linalg.inv(I2 - 0.5 * dt * H * X)
    EE = Li @ (I2 + 0.5 * dt * H * X + dt * C @ BE)
    EB = Li @ (dt * C @ BB)
    A = np.block([[EE, EB], [BE, BB]])
    return max(abs(np.linalg.eigvals(A)))

print()
print("Explicit leapfrog fields + time-centred (pointwise CN) Hall current, k d_e=0.3, wpe/wce=100")
k = 0.3 * r
for dt in [1e-3, 5e-3, 1e-2, 6e-2, 7e-2, 1e-1, 1.0]:
    print(f"  wce*dt={dt:7.0e}  c k dt={k*dt:7.3f}  spectral radius={whistler_explicit_centred(k, dt, r):.4f}")
