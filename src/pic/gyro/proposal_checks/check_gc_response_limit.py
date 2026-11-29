#!/usr/bin/env python3
"""
Check that the proposed guiding-centre (GC) linear response tensor
    A_GC = (q dt/2m) b b^T  - [b]_x/|B|  + (m/(q |B|^2 theta dt)) (I - b b^T)
(SI form; [b]_x E = b x E; theta = 1/2) equals the large-(Omega dt) asymptotic limit of
the ECSIM full-orbit response used in ProcessCell (src/pic/pic_field_solver_ecsim.cpp,
alpha[] built from P=-(q dt/2m)B, BB=(q dt/2m)^2 B B^T, c0=1/(1+(q dt/2m)^2 B^2)):
    J = (q^2 dt/2m) alpha E   (per unit weight and shape factor)
i.e.  (q dt/2m) alpha  ->  A_GC  +  O((Omega dt)^-3).
"""
import numpy as np
def alpha_code(q, m, dt, B):
    k = q*dt/(2*m); P = -k*B; BB = k*k*np.outer(B, B); c0 = 1/(1 + k*k*B.dot(B))
    a = np.empty((3, 3))
    a[0] = c0*np.array([1+BB[0,0], -P[2]+BB[0,1],  P[1]+BB[0,2]])
    a[1] = c0*np.array([P[2]+BB[1,0], 1+BB[1,1], -P[0]+BB[1,2]])
    a[2] = c0*np.array([-P[1]+BB[2,0], P[0]+BB[2,1], 1+BB[2,2]])
    return a
def A_gc(q, m, dt, B, theta=0.5):
    Bm = np.linalg.norm(B); b = B/Bm
    bx = np.array([[0, -b[2], b[1]], [b[2], 0, -b[0]], [-b[1], b[0], 0]])   # bx @ E = b x E
    return (q*dt/(2*m))*np.outer(b, b) - bx/Bm + (m/(q*Bm**2*theta*dt))*(np.eye(3) - np.outer(b, b))
rng = np.random.default_rng(1)
B = rng.normal(size=3); q, m = -1.0, 1.0           # electron-like, signed charge
print(f"{'Omega*dt':>10} {'max|(q dt/2m)alpha - A_GC| / max|A_GC|':>40}")
for Wdt in [1, 3, 10, 30, 100, 1000]:
    dt = Wdt*m/(abs(q)*np.linalg.norm(B))
    r = (q*dt/(2*m))*alpha_code(q, m, dt, B) - A_gc(q, m, dt, B)
    print(f"{Wdt:10.0f} {np.abs(r).max()/np.abs(A_gc(q, m, dt, B)).max():40.3e}")
