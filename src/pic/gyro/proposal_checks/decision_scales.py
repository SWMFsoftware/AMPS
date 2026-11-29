#!/usr/bin/env python3
"""
decision_scales.py -- decision support for GC-electron validity (proposal Sec. 9 items 1-5).

ALL INPUTS ARE ILLUSTRATIVE.  Each input carries a source key:
  [Lxx]  value quoted from a published paper (see REFS below; verification status there),
  [ASM]  ASSUMED FOR ILLUSTRATION (no published value found / parametric scan),
  [NOM]  nominal value reused from plasma_scales.py (itself illustrative).
Nothing here is validation data or campaign forcing.  Literature values are single
quoted numbers or ranges, not statistics of the environment.

Conventions (SI):
  v_t   = sqrt(T/m)            1-D thermal speed (as in plasma_scales.py); rho = v_t/Omega
  v(E)  = sqrt(2E/m)           speed of a particle of kinetic energy E (used for kappa)
  v_mean= sqrt(8T/(pi m))      mean speed (used for collision frequency)
  eps_rho = rho_e/L ; kappa = sqrt(R_c,min/rho_max) (Buechner & Zelenyi 1989)
Run:  /usr/bin/python3 -I decision_scales.py > decision_scales.out.txt
"""
import math
e=1.602176634e-19; me=9.1093837015e-31; mp=1.67262192369e-27; eps0=8.8541878128e-12
mu0=1.25663706212e-6; c=2.99792458e8; amu=1.66053906660e-27

REFS = {
 "L01":"Kamaletdinov, Artemyev, Runov, Angelopoulos 2024 JGR 129 e2023JA032130 (arXiv:2309.16194 full text, read by sub-agent)",
 "L02":"Vasko et al. 2015 JGR 120 8663 (abstract)",
 "L03":"Poppe et al. 2012 GRL 39 L01102 (full text)",
 "L04":"Halekas et al. 2011 JGR 116 A07103 (full text)",
 "L05":"Tsunakawa et al. 2015 JGR Planets 120 1160 (abstract)",
 "L06":"Hood et al. 2001 JGR 106 27825 (full text)",
 "L07":"Deca et al. 2018 Commun. Phys. 1, 12 (full text; PIC MODEL OUTPUT, not observation)",
 "L08":"Saito et al. 2012 EPS 64 83 (full text)",
 "L09":"Bamford et al. 2012 PRL 109 081101 (arXiv:1207.2076; theory estimate)",
 "L10":"Halekas et al. 2005 JGR 110 A07222 (abstract)",
 "L11":"Ogilvie et al. 1996 GRL 23 1255 (abstract)",
 "L12":"Kriegel et al. 2011 JGR 116 A10223 (full text)",
 "L13":"Khurana et al. 2007 JGR 112 (abstract)",
 "L14":"Dong et al. 2011 JGR 116 (abstract)",
 "L15":"Teolis et al. 2017 Astrobiology 17 926 (full text)",
 "L16":"Morooka et al. 2011 JGR 116 A12221 (full text)",
 "L17":"Song et al. 2021 J. Phys. Chem. Ref. Data 50 023103, Tables 3-4 (full text; supersedes Itikawa & Mason 2005)",
 "L18":"Feuerbacher et al. 1972, as quoted by Poppe et al. 2012 (secondary)",
 "L19":"Wieser et al. 2010 GRL 37 (abstract); Lin et al. 1998 Science 281 1480 (abstract)",
 "L20":"Futaana et al. 2013 GRL 40 262 (abstract + arXiv:1302.5771)",
}
def Wc(B,m=me,q=e): return q*B/m
def vt(T,m=me): return math.sqrt(T*e/m)
def vE_(E,m=me): return math.sqrt(2*E*e/m)
def rho(T,B,m=me): return vt(T,m)/Wc(B,m)
def hdr(s): print("\n"+"="*len(s)+"\n"+s+"\n"+"="*len(s))

print("Literature thresholds used for comparison (definitions in DECISION_SUPPORT_RESEARCH.md, item 1):")
print("  eps_rho = rho/L_B : 1e-2 (CHIMP, Sorathia et al. 2021; Oyre et al. 2025), 0.073 (Pfefferle et al. 2015,"
      " general criterion), 0.1 (PLUTO warning, Mignone et al. 2023; Gamma=0.1 in Ricketson & Chacon 2020)")
print("  rho/dx   : 0.4 and 1 (Bacchini et al. 2020, f_rho)")
print("  kappa    : >3 adiabatic (Delcourt et al. 2017), >2.5 fully magnetized (Munoz & Buechner 2018), ~1 chaotic (BZ 1989)")
print("  E_perp/B : < c (Bacchini 2020: E/B<f_E=1 in c=1 units; PLUTO deletes at E_perp>=B)")

# ---------------------------------------------------------------------------
hdr("PART B. Grid/time-step level GC parameters at the nominal regimes of plasma_scales.py [NOM]")
NOMR = {"Moon SW":(5e6,5e-9,12.,4.0e5,5e3,3.442e-3), "Moon PS":(3e5,5e-9,500.,1.0e5,2e4,2.133e-3),
        "Enc torus":(7e7,3.25e-7,2.,2.6e4,1e3,1.686e-3)}
print(f"{'regime':10s} {'rho_e/dx':>9s} {'k_max rho_e':>11s} {'k_max d_e':>9s} {'w_wh(k_max)/W_e':>15s}"
      f" {'W_e dt':>7s} {'(pi/dt)/W_e':>11s} {'u/v_te':>7s}   dx needed for w_wh(k_max)/W_e<=0.1")
for k_,(n,B,Te,u,dx,dt) in NOMR.items():
    wpe=math.sqrt(n*e*e/(eps0*me)); de=c/wpe; re=rho(Te,B); km=math.pi/dx; We=Wc(B)
    wwh=(km*de)**2/(1+(km*de)**2)
    dxreq=math.pi*de/math.sqrt(0.1/0.9)
    print(f"{k_:10s} {re/dx:9.3g} {km*re:11.3g} {km*de:9.3g} {wwh:15.3g} {We*dt:7.3g} {math.pi/(We*dt):11.3g}"
          f" {u/vt(Te):7.3g}   {dxreq/1e3:.3g} km (= {dxreq/de:.3g} d_e; current dx = {dx/1e3:.3g} km)")
print(" w_wh: cold parallel whistler with electron inertia, w = W_e k^2 d_e^2/(1+k^2 d_e^2) (w << w_pe form).")

# ---------------------------------------------------------------------------
hdr("PART A. Application cases (a)-(e)")
# (a) lunar wake boundary / rarefaction region
print("\n(a) Lunar wake boundary/rarefaction. Published: central-wake potential ~ -300 V [L10]; E ~ 2e-4 V/m at 6.5 R_L [L11];")
print("    B enhancement and boundary gradient scale: NOT FOUND in sources read -> L scanned [ASM]. B=5 nT, Te=12 eV [NOM];")
print("    wake Te 'increased' [L10] without number -> Te x2 shown [ASM].")
for Te in (12.,24.):
    re=rho(Te,5e-9)
    row=" ".join(f"L={L/1e3:6.0f} km: eps={re/L:8.2e}" for L in (5e3,1e5,4.3e5,1.737e6))
    print(f"    Te={Te:4.0f} eV rho_e={re:7.1f} m | {row}")
for Te in (12.,24.):
    print(f"    E-ordering |E|/(v_te B) with |E|=2e-4 V/m [L11; direction not stated, so an upper bound for E_par], Te={Te:.0f} eV: {2e-4/(vt(Te)*5e-9):.3g}"
          f" ; -300 V over L=R_M (1737 km) [ASM geometry] -> E={300/1.737e6:.2e} V/m")

# (b) crustal anomalies
print("\n(b) Lunar crustal magnetic anomalies.")
print("    B: 718 nT surface max, Crisium antipode (SVM map) [L05]; 40 nT at 24 km (Crisium antipode) [L06];")
print("       16 nT at ~25 km over SPA, standoff field 45 nT [L08]; Reiner Gamma surface field 'several hundred nT' [L07].")
print("    Scales: mini-magnetosphere 100 to several hundred km [L19]; barrier width ~ d_e = 1-2 km [L09, theory];")
print("            PIC charge-separation layer E_x>40 mV/m, max thickness 8.2 km, peak E_x=141 mV/m [L07 model].")
print("    Source depth: NOT FOUND -> near-surface L_B = d/3 (dipole at depth d) scanned [ASM].")
LB2=24e3/math.log(718/40)
print(f"    Cross-study two-altitude estimate L_B ~ 24 km/ln(718/40) = {LB2/1e3:.1f} km (718 nT [L05] and 40 nT [L06] are"
      " from different maps; ILLUSTRATIVE ONLY; [L07] states the SVM map overestimates spatial scales ~2.5x)")
Te=13.  # [L07] input value (solar wind)
for B in (16e-9,45e-9,300e-9,718e-9):
    re=rho(Te,B)
    s=" ".join(f"{lab}:{re/L:8.2e}" for lab,L in (("L=1.5km",1.5e3),("L=8.2km",8.2e3),(f"L={LB2/1e3:.1f}km",LB2),
                                                  ("d=5km",5e3/3),("d=25km",25e3/3)))
    print(f"    Te=13 eV [L07], B={B*1e9:5.0f} nT: rho_e={re:7.1f} m, eps_rho {s}")
for B in (45e-9,):
    E=0.141; vE=E/B; We=Wc(B); re=rho(Te,B)
    print(f"    At B=45 nT [L08] with E=141 mV/m [L07 model]: v_E={vE:.3g} m/s, v_E/v_te={vE/vt(Te):.3g},"
          f" rho_e/L_E(8.2 km)={re/8.2e3:.3g}, v_E/(W_e L_E)={vE/(We*8.2e3):.3g}, e E rho_e/T_e={E*re/Te:.3g}")
print(f"    Potential >135 V (Gerasimovic, ENA) [L20] and ~150 V/q deceleration at ~25 km (SPA) [L08]; over the ~100 km"
      f" anomaly size [L08] that is E ~ {150/1e5:.1e} V/m [ASM: uniform drop].")

# (c) magnetotail current sheet at lunar distance
print("\n(c) Magnetotail current sheet at ~60 R_E. L~1000 km (mean), B_lobe~10 nT, B0=60-90% of B_lobe, |Bn|<~1 nT,")
print("    |Bn|/B0<0.1 for 60% [L01]; weak sheets Bz~1.5 nT [L02]; Te 60->320 eV (event) [L01], 59 and 247 eV [L03].")
print("    Harris-type model [ASM]: R_c,min = L Bn/B0 ; rho_max = m v/(e Bn) ; kappa = sqrt(R_c,min/rho_max).")
print("    Electron energies: E=T_e and E=10 T_e [ASM tail].")
B0=7.5e-9   # midpoint of 60-90% of 10 nT [L01]
for L in (1.0e6,):
    for Bn in (0.3e-9,0.75e-9,1.0e-9,1.5e-9):
        Rc=L*Bn/B0; out=[]
        for Te in (60.,320.):
            for fac in (1,10):
                rmax=me*vE_(fac*Te)/(e*Bn); out.append(f"Te={Te:.0f},E={fac}T:{math.sqrt(Rc/rmax):5.2f}")
        print(f"    L={L/1e3:.0f} km, B0={B0*1e9:.1f} nT, Bn={Bn*1e9:4.2f} nT: R_c,min={Rc/1e3:6.1f} km | kappa_e "+"  ".join(out))
for L in (3.0e6,12.0e6):
    Rc=L*1.5e-9/B0; rmax=me*vE_(320.)/(e*1.5e-9)
    print(f"    L={L/1e3:.0f} km [L02 flank range], Bn=1.5 nT: kappa_e(320 eV)={math.sqrt(Rc/rmax):.2f}")
print("    Bn for kappa_e=3 at L=1000 km, B0=7.5 nT (kappa^2 = L Bn^2 e/(B0 m v)):")
for Te in (60.,320.):
    for fac in (1,10):
        Bn3=math.sqrt(9*B0*me*vE_(fac*Te)/(e*1.0e6)); print(f"      Te={Te:.0f} eV, E={fac}T_e: Bn >= {Bn3*1e9:.2f} nT")

# (d) Enceladus plume
print("\n(d) Enceladus. B0=325 nT, cold Te 1.35-2.3 eV, hot 100 eV (0.5% of n0), dB up to 30 nT (E5) [L12];")
print("    obstacle diameter >= 6 R_Enc [L13] (R_Enc=252 km); H2O up to ~1e9 cm^-3 (INMS, E3/E5/E7) [L14],")
print("    max ~3e14 m^-3 at 66-90 km [L15]; plume n_e=300 cm^-3, n_i=30000 cm^-3, Te=2 eV, n_e/n_i<0.01 [L16].")
B=325e-9; We=Wc(B)
for Te in (2.,100.):
    re=rho(Te,B)
    for Ld in (252e3,1512e3):
        LB=(325/30)*Ld   # [ASM] gradient scale = (B0/dB) x draping length
        print(f"    Te={Te:5.1f} eV rho_e={re:6.1f} m; L_B=(B0/dB)*{Ld/1e3:.0f} km={LB/1e3:.0f} km [ASM]: eps_rho={re/LB:.2e}")
sig = {1.:(119.3,17.8),2.:(63.1,9.11),10.:(20.8,8.37)}   # [L17] elastic integral, effective momentum transfer [1e-20 m^2]
print("    Electron-H2O collisions, nu = n_n sigma v_mean [L17 cross sections at E listed; E~T_e is ASM]:")
for nn,lab in ((3e14,"3e14 m^-3 [L15]"),(1e15,"1e15 m^-3 [L14]")):
    for Te in (1.,2.):
        si,sm=sig[Te]; vm=math.sqrt(8*Te*e/(math.pi*me))
        nui=nn*si*1e-20*vm; num=nn*sm*1e-20*vm
        print(f"      n_n={lab}, Te={Te:.0f} eV: nu_int={nui:7.3g} s^-1 (nu/W_e={nui/We:.2e}, mfp={vm/nui/1e3:6.2f} km),"
              f" nu_mt={num:7.3g} s^-1 (nu/W_e={num/We:.2e}, mfp={vm/num/1e3:6.2f} km); nu_int*dt(1.686 ms [NOM])={nui*1.686e-3:.2f}")
for Te in (1.,2.):
    si,sm=sig[Te]; vm=math.sqrt(8*Te*e/(math.pi*me))
    print(f"      n_n needed for nu/W_e=1 at Te={Te:.0f} eV: {We/(si*1e-20*vm):.2e} m^-3 (integral), {We/(sm*1e-20*vm):.2e} m^-3 (mt)")
lD=math.sqrt(eps0*2*e/(3e8*e*e)); print(f"    plume lambda_De(n_e=300 cm^-3, 2 eV [L16])={lD:.2f} m; rho_e(2 eV)={rho(2.,B):.1f} m")

# (e) photoelectron sheath
print("\n(e) Lunar dayside photoelectron sheath. T_ph~2.2 eV [L18]; sunlit potential +5-10 V expected [L04];")
print("    plasma-sheet surface potentials -180 to -450 V at Te~400 eV [L04]. Photoelectron density: NOT FOUND -> scanned [ASM].")
Tph=2.2
for nph in (1e7,1e8,1e9):
    lD=math.sqrt(eps0*Tph*e/(nph*e*e))
    s=" ".join(f"B={B*1e9:.0f}nT: rho_e/lD={rho(Tph,B)/lD:7.3g}" for B in (5e-9,45e-9,718e-9))
    print(f"    n_ph={nph:.0e} m^-3 [ASM]: lambda_D={lD:5.2f} m | {s}")
print(f"    rho_e(2.2 eV) = {rho(Tph,5e-9):.0f} m (5 nT), {rho(Tph,718e-9):.1f} m (718 nT); grid dx=5 km [NOM].")

# ---------------------------------------------------------------------------
hdr("PART C0. Replica of units/pic_units_normalization.h: which scales change when c_sim = u_SI")
def norm(lSI,uSI,mSI):
    L0=100*lSI; U0=100*uSI; M0=1000*mSI; rho0=M0/L0**3; B0G=math.sqrt(rho0)*U0; T0=L0/U0; m0=M0*1e-3
    return dict(L0=L0,B0G=B0G,T0=T0,m0=m0,Si2NoQ=(B0G*1e-4)*T0/m0)
n,B=5e6,5e-9
for u in (4e5,3e6,c):
    f=norm(1e6,u,mp); qno=e*f["Si2NoQ"]; mno=me/f["m0"]; nno=n*1e-6*f["L0"]**3
    wpe_no=math.sqrt(4*math.pi*nno*qno**2/mno); Bno=B*1e4/f["B0G"]; We_no=qno*Bno/mno
    wpe=math.sqrt(n*e*e/(eps0*me))
    print(f"  u_SI={u:9.3g}: w_pe,code/(w_pe T0)={wpe_no/(wpe*f['T0']):.6g} (u_SI/c={u/c:.6g}); "
          f"W_e,code/(W_e T0)={We_no/(Wc(B)*f['T0']):.6g}; d_e,code/(d_e/L0_m)={(1/wpe_no)/((c/wpe)/(f['L0']/100)):.6g}")

# ---------------------------------------------------------------------------
hdr("PART C. Reduced speed of light: dimensionless consequences (nominal inputs [NOM]; tail energy 10 T_e [ASM])")
REG = {"Moon SW":dict(n=5e6,B=5e-9,Te=12.,mi=mp,u=4.0e5,dx=5e3,dt=3.442e-3),
       "Moon PS":dict(n=3e5,B=5e-9,Te=500.,mi=mp,u=1.0e5,dx=2e4,dt=2.133e-3),
       "Enc torus":dict(n=7e7,B=3.25e-7,Te=2.,mi=18*amu,u=2.6e4,dx=1e3,dt=1.686e-3)}
print("cols: label c_sim c/c_sim | v_te v_tail v_Ae v_A u (each / c_sim) | w_pe,sim/W_e S_e,sim S_i,sim |"
      " lD_sim[m] lD_sim/dx lD_sim/rho_e | v_ph,wh(k=pi/dx)/c_sim | c_sim dt/dx")
for name,p in REG.items():
    n,B,Te,mi,u,dx,dt=(p[k] for k in ("n","B","Te","mi","u","dx","dt"))
    wpe=math.sqrt(n*e*e/(eps0*me)); We=Wc(B); v_te=vt(Te); vtail=vE_(10*Te)
    vAe=B/math.sqrt(mu0*n*me); vA=B/math.sqrt(mu0*n*mi); lD=v_te/wpe; de=c/wpe; re=v_te/We; k=math.pi/dx
    vph=We*k*de*de/(1+(k*de)**2)
    print(f"-- {name}: v_te={v_te:.3g} v_tail={vtail:.3g} v_Ae={vAe:.3g} v_A={vA:.3g} u={u:.3g} m/s; d_e={de:.3g} m,"
          f" rho_e={re:.3g} m (both invariant); lambda_De(true c)={lD:.3g} m; whistler v_ph(k=pi/dx)={vph:.3g} m/s")
    for lab,cs in (("u_SI=u",u),("c/100",c/100),("c/30",c/30),("c/10",c/10),("c/3",c/3),("c",c)):
        f_=c/cs; lDs=lD*f_
        print(f"   {lab:7s} {cs:9.3g} {f_:7.3g} | {v_te/cs:7.3g} {vtail/cs:7.3g} {vAe/cs:7.3g} {vA/cs:8.3g} {u/cs:8.3g} |"
              f" {cs/vAe:8.3g} {(cs/vAe)**2:9.3g} {(cs/vA)**2:9.3g} | {lDs:9.3g} {lDs/dx:8.3g} {lDs/re:8.3g} |"
              f" {vph/cs:7.3g} | {cs*dt/dx:8.3g}")

# ---------------------------------------------------------------------------
hdr("PART D. Item 5: GC equation forms in a static field (ODE-property check; NOT production code)")
def gc_forms_check():
    import numpy as np
    q=-1.0; m=1.0; Bg=0.3; Bn=0.1; phi0=0.01; kk=1.0
    def fields(X):
        x,z=X[:,0],X[:,2]; t=np.tanh(z); s2=1-t*t; N=len(z)
        B=np.stack([t,np.full(N,Bg),np.full(N,Bn)],1); dB=np.stack([s2,0*t,0*t],1)
        Bm=np.sqrt(t*t+Bg*Bg+Bn*Bn); dBm=t*s2/Bm
        b=B/Bm[:,None]; db=dB/Bm[:,None]-B*(dBm/Bm**2)[:,None]
        gB=np.stack([0*t,0*t,dBm],1); kap=b[:,2:3]*db; curlb=np.stack([-db[:,1],db[:,0],0*t],1)
        A=-np.log(np.cosh(z))+Bn*x; phi=phi0*np.cos(kk*A)
        gA=np.stack([np.full(N,Bn),0*t,-t],1); E=(phi0*kk*np.sin(kk*A))[:,None]*gA   # E=-grad phi, E.B=0
        return B,Bm,b,gB,kap,curlb,phi,E
    dot=lambda a,c_:np.sum(a*c_,1)
    def rhs(Y,mu,form):
        X=Y[:,:3]; vp=Y[:,3]; B,Bm,b,gB,kap,curlb,phi,E=fields(X); Es=E-(mu/q)[:,None]*gB
        if form in ("A","B"):
            Bs=B+(m*vp/q)[:,None]*curlb; J=dot(b,Bs) if form=="A" else Bm
            Xd=(vp[:,None]*Bs+np.cross(Es,b))/J[:,None]; vd=(q/m)*dot(Bs,Es)/J
        else:
            J=Bm; Xd=vp[:,None]*b+np.cross(Es,b)/Bm[:,None]+(m*vp*vp/(q*Bm))[:,None]*np.cross(b,kap)
            vd=(q/m)*dot(b,Es)
            if form=="D": vd=vd+vp*dot(kap,np.cross(Es,b))/Bm
        return np.concatenate([Xd,vd[:,None]],1),J
    def H(Y,mu):
        B,Bm,b,gB,kap,curlb,phi,E=fields(Y[:,:3]); return 0.5*m*Y[:,3]**2+mu*Bm+q*phi
    print(" Normalized: B0=1, L=1, electron q=-1, m=1. Static B=(tanh z, 0.3, 0.1); phi=0.01 cos(A), A=-ln cosh z+0.1x (E.B=0).")
    print(" A: Littlejohn/Cary-Brizard (B*, B*par)   B: A with B*par->|B| in both denominators")
    print(" C: Northrop form as in gyro_mover.cpp and proposal 6.2/6.7 (m dv/dt = q b.E*)   D: C + v kappa.(E* x b)/B in dv/dt")
    rng=np.random.default_rng(12345); N=64; v=0.03
    X0=np.stack([rng.uniform(-3,3,N),np.zeros(N),rng.uniform(-1,1,N)],1); pa=rng.uniform(0.1,np.pi-0.1,N)
    _,Bm0,*_=fields(X0); mu=0.5*m*(v*np.sin(pa))**2/Bm0
    print(f" v=0.03 (rho/L ~ {v/math.sqrt(Bg**2+Bn**2):.3f} at |B|min); v_E/v up to ~{phi0*kk*math.sqrt(1+Bn**2)/math.sqrt(Bg**2+Bn**2)/v:.2f};"
          f" seed 12345, N={N} markers, t=400/Omega0, RK4")
    for form in "ABCD":
        for dt in (0.2,0.1):
            Y=np.concatenate([X0,(v*np.cos(pa))[:,None]],1); H0=H(Y,mu); K0=0.5*m*v*v; err=np.zeros(N); minr=1.0
            f=lambda Z: rhs(Z,mu,form)[0]
            for i in range(int(400/dt)):
                k1=f(Y);k2=f(Y+0.5*dt*k1);k3=f(Y+0.5*dt*k2);k4=f(Y+dt*k3); Y=Y+dt*(k1+2*k2+2*k3+k4)/6
                err=np.maximum(err,np.abs(H(Y,mu)-H0)/K0)
                B,Bm,b,gB,kap,curlb,phi,E=fields(Y[:,:3]); minr=min(minr,np.min(1+(m*Y[:,3]/(q*Bm))*dot(b,curlb)))
            print(f"  form {form} dt={dt}: max_t|H-H0|/K0 median {np.median(err):.2e} max {err.max():.2e}; min B*par/B {minr:.3f}")
    h=1e-5; P=rng.uniform([-3,0,-1,-v],[3,0,1,v],(200,4)); mup=0.5*m*(0.7*v)**2/fields(P[:,:3])[1]
    for form in "ABCD":
        div=np.zeros(len(P)); sc=np.zeros(len(P)); f0,J0=rhs(P,mup,form)
        for j in (0,2,3):
            ej=np.zeros(4); ej[j]=h; fp,Jp=rhs(P+ej,mup,form); fm,Jm=rhs(P-ej,mup,form)
            div+=(Jp*fp[:,j]-Jm*fm[:,j])/(2*h); sc+=np.abs(J0*f0[:,j])
        r=np.abs(div)/sc
        print(f"  form {form}: Liouville |div(J zdot)|/sum_j|J zdot_j| (J=B*par for A, |B| otherwise) median {np.median(r):.2e} max {r.max():.2e}")
gc_forms_check()
print("\nReferences keys:"); [print(f"  [{k}] {v}") for k,v in REFS.items()]
