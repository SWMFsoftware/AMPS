#!/usr/bin/env python3
"""
Order-of-magnitude plasma scales and time-step limits for the proposal.
INPUTS ARE ILLUSTRATIVE NOMINAL VALUES (not validation data, not campaign forcing);
any campaign must take forcing from authoritative data packages.
SI units throughout.  v_t = sqrt(T/m) (1-D thermal speed).
"""
import math
e=1.602176634e-19; me=9.1093837015e-31; mp=1.67262192369e-27; eps0=8.8541878128e-12
mu0=1.25663706212e-6; c=2.99792458e8; amu=1.66053906660e-27

cases = {
 # name: n [m^-3], B [T], Te [eV], Ti [eV], mi [kg], flow [m/s], dx candidates [m]
 "Moon: solar wind (nominal 1 AU)":      dict(n=5e6,  B=5e-9,   Te=12., Ti=8.,  mi=mp,      u=4.0e5, dx=5e3),
 "Moon: terrestrial plasma sheet (nom.)": dict(n=3e5,  B=5e-9,   Te=500.,Ti=3000.,mi=mp,     u=1.0e5, dx=2e4),
 "Enceladus: cold torus (nominal)":      dict(n=7e7,  B=3.25e-7,Te=2.,  Ti=35., mi=18*amu,  u=2.6e4, dx=1e3),
}
for name,p in cases.items():
    n,B,Te,Ti,mi,u,dx = p["n"],p["B"],p["Te"],p["Ti"],p["mi"],p["u"],p["dx"]
    wpe=math.sqrt(n*e*e/(eps0*me)); wpi=math.sqrt(n*e*e/(eps0*mi))
    Wce=e*B/me; Wci=e*B/mi
    vte=math.sqrt(Te*e/me); vti=math.sqrt(Ti*e/mi)
    lDe=vte/wpe; de=c/wpe; di=c/wpi
    rhoe=vte/Wce; rhoi=vti/Wci; rho_pick=u/Wci
    vA=B/math.sqrt(mu0*n*mi)
    wLH=math.sqrt(Wce*Wci)/math.sqrt(1+Wce**2/wpe**2)
    # explicit limits (3-D Yee + leapfrog particles)
    dt_cfl=dx/(math.sqrt(3)*c); dt_pe=2/wpe; dt_s=2*Wce/wpe**2   # spurious mode w_s=wpe^2/Wce if centred
    # implicit accuracy limits
    dt_ion=0.1/Wci; dt_ion_cfl=dx/max(u,vti); dt_e_transit=dx/vte
    print(f"\n=== {name} ===")
    print(f" n={n:.2e} m^-3  B={B:.2e} T  Te={Te} eV  Ti={Ti} eV  mi={mi/amu:.1f} amu  flow={u:.2e} m/s")
    print(f" w_pe={wpe:.3e}  W_ce={Wce:.3e}  w_pe/W_ce={wpe/Wce:.1f}  W_ci={Wci:.3e} rad/s (T_ci={2*math.pi/Wci:.3g} s)")
    print(f" w_LH={wLH:.3e} rad/s ; w_s=w_pe^2/W_ce={wpe**2/Wce:.3e} rad/s (spurious GC mode w/o e-polarization)")
    print(f" lambda_De={lDe:.3g} m  d_e={de:.3g} m  d_i={di:.3g} m  rho_e={rhoe:.3g} m  rho_i(th)={rhoi:.3g} m  rho_i(pickup,u)={rho_pick:.3g} m")
    print(f" v_te={vte:.3e} m/s (v_te/c={vte/c:.2e})  v_A={vA:.3e} m/s  S_e=w_pe^2/W_ce^2={wpe**2/Wce**2:.3g}  S_i=c^2/v_A^2={c**2/vA**2:.3g}")
    print(f" chosen dx={dx:.3g} m : dx/lambda_De={dx/lDe:.3g}  dx/rho_e={dx/rhoe:.3g}  dx/d_e={dx/de:.3g}  dx/d_i={dx/di:.3g}")
    print(f" EXPLICIT: dt_CFL={dt_cfl:.3e} s  dt(w_pe)={dt_pe:.3e} s  -> steps per ion gyro-period ~{2*math.pi/Wci/min(dt_cfl,dt_pe):.2e}")
    print(f" IMPLICIT accuracy: dt(W_ci dt=0.1)={dt_ion:.3e} s  dt(ion dx/u)={dt_ion_cfl:.3e} s  dt(e transit dx/v_te)={dt_e_transit:.3e} s")
    print(f"   ratio implicit(min of ion limits & e-transit)/explicit = {min(dt_ion,dt_ion_cfl,dt_e_transit)/min(dt_cfl,dt_pe):.3g}"
          f" ; without e-transit limit (e-subcycling) = {min(dt_ion,dt_ion_cfl)/min(dt_cfl,dt_pe):.3g}")
    print(f"   W_ce*dt at implicit dt = {Wce*min(dt_ion,dt_ion_cfl,dt_e_transit):.3g} ; w_pe*dt = {wpe*min(dt_ion,dt_ion_cfl,dt_e_transit):.3g} ; c dt/dx = {c*min(dt_ion,dt_ion_cfl,dt_e_transit)/dx:.3g}")
