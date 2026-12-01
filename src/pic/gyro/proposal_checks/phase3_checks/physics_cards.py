#!/usr/bin/env python3
"""
REPLICA / MODEL CHECK (not production evidence).  Phase-3 design, physics cards GCV-07 and GCV-09: the continuum
references and the a-priori sizing numbers quoted in the cards.

(1) GCV-07, lower-hybrid oscillation (k perpendicular to B, electrostatic), cold plasma, Gaussian units.
    Model of the scheme: full-orbit cold ions, eps_i = -w_pi^2/(w^2 - W_i^2); GC electrons with the linear polarization
    drift, eps_e = +w_pe^2/W_e^2 = S_e (the w << W_e limit, which is the model, not an approximation of it).
        1 + S_e - w_pi^2/(w^2 - W_i^2) = 0   =>   w_GC^2 = W_i^2 + w_pi^2/(1 + S_e).
    Compared with the root of the full cold dispersion (electron inertia kept),
        1 - w_pe^2/(w^2 - W_e^2) - w_pi^2/(w^2 - W_i^2) = 0   (lower root),
    and with the textbook w_LH^2 = W_e W_i/(1 + W_e^2/w_pe^2).  m_i/m_e = 1836, S_e in {10, 1e3}.
    Time discretization of the theta = 1/2 scheme for a harmonic mode: w_num = (2/dt) atan(w dt/2) (proposal 4.5):
    the largest w dt for which the shift is <= 2e-3 (a tenth of the 2 % criterion).
(2) GCV-09, ion-acoustic wave along B with electron Landau damping.  Electrostatic kinetic dispersion for Maxwellians,
        1 + sum_s [1 + zeta_s Z(zeta_s)]/(k lambda_Ds)^2 = 0,   zeta_s = w/(k v_ts sqrt 2),  v_ts = sqrt(T_s/m_s),
    Z the plasma dispersion function, Z(zeta) = i sqrt(pi) w(zeta), with the Faddeeva function w evaluated by the
    Weideman (1994) rational approximation (N = 40) for Im >= 0 and w(z) = 2 exp(-z^2) - w(-z) below the real axis.
    Self-tests of Z: Z(0) = i sqrt(pi); Z' = -2(1 + zeta Z) against a centred difference; the large-argument expansion.
    Roots by Newton iteration from nine starting points (the least-damped converged root is kept), for T_e/T_i in {1, 5, 10}, k lambda_De in {0.1, 0.3},
    m_i/m_e = 1836: w_r/(k c_s) with c_s = sqrt(T_e/m_i), the damping ratio -gamma/w_r, and the number of wave periods
    in which the amplitude falls by 1/e.
NumPy only.
"""
import numpy as np

# ---------------- (1) lower hybrid ----------------
print("REPLICA CHECK - Phase-3 physics cards: continuum references")
print("(1) lower hybrid, m_i/m_e = 1836, frequencies in units of |W_e|")
mi = 1836.0
for Se in (10.0, 1.0e3):
    We = 1.0; Wi = We / mi; wpe2 = Se * We ** 2; wpi2 = wpe2 / mi
    w_gc = np.sqrt(Wi ** 2 + wpi2 / (1.0 + Se))
    # full cold: (w^2 - We^2)(w^2 - Wi^2) - wpe2 (w^2 - Wi^2) - wpi2 (w^2 - We^2) = 0, quadratic in w^2
    bq = -(We ** 2 + Wi ** 2 + wpe2 + wpi2); cq = We ** 2 * Wi ** 2 + wpe2 * Wi ** 2 + wpi2 * We ** 2
    w_full = np.sqrt((-bq - np.sqrt(bq * bq - 4 * cq)) / 2.0)
    w_text = np.sqrt(We * Wi / (1.0 + We ** 2 / wpe2))
    print("    S_e = %-6g w_GC = %.9f, full cold = %.9f (GC/full - 1 = %+.2e), textbook w_LH = %.9f (GC/textbook - 1 = %+.2e); "
          "w_GC/W_i = %.3f" % (Se, w_gc, w_full, w_gc / w_full - 1, w_text, w_gc / w_text - 1, w_gc / Wi))
lo, hi = 1e-3, 1.0
for _ in range(200):
    mid = 0.5 * (lo + hi)
    if abs(2.0 * np.arctan(mid / 2.0) / mid - 1.0) <= 2e-3: lo = mid
    else: hi = mid
print("    time discretization: |w_num/w - 1| <= 2e-3 for w dt <= %.4f (w_num/w - 1 = -(w dt)^2/12 to leading order: %.2e)"
      % (lo, -lo * lo / 12))

# ---------------- (2) ion acoustic ----------------
NW = 40
Lw = 2.0 ** -0.25 * np.sqrt(NW)
kk = np.arange(-2 * NW + 1, 2 * NW)
tw = Lw * np.tan(kk * np.pi / (4 * NW))
fw = np.concatenate(([0.0], np.exp(-tw ** 2) * (Lw ** 2 + tw ** 2)))
aw = np.real(np.fft.fft(np.fft.fftshift(fw))) / (4 * NW)
aw = aw[1:NW + 1][::-1]                                     # polynomial coefficients, highest power first


def faddeeva(z):
    z = complex(z)
    if z.imag < 0: return 2.0 * np.exp(-z * z) - faddeeva(-z)
    Z_ = (Lw + 1j * z) / (Lw - 1j * z)
    return 2.0 * np.polyval(aw, Z_) / (Lw - 1j * z) ** 2 + (1.0 / np.sqrt(np.pi)) / (Lw - 1j * z)


def Zf(zeta): return 1j * np.sqrt(np.pi) * faddeeva(zeta)


print("(2) plasma dispersion function self-tests")
print("    |Z(0) - i sqrt(pi)| = %.1e" % abs(Zf(0.0) - 1j * np.sqrt(np.pi)))
d = 0.0
for z in (0.3 + 0.2j, 1.5 - 0.4j, -2.0 + 0.1j, 0.7 - 1.1j):
    hh = 1e-5
    d = max(d, abs((Zf(z + hh) - Zf(z - hh)) / (2 * hh) - (-2.0 * (1.0 + z * Zf(z)))))
print("    max |Z' + 2(1 + zeta Z)| at four points (centred difference, step 1e-5) = %.1e" % d)
z = 8.0 + 0.5j
print("    large argument, zeta = 8 + 0.5i: |Z - (-1/zeta - 1/(2 zeta^3) - 3/(4 zeta^5))|/|Z| = %.1e"
      % (abs(Zf(z) - (-1 / z - 1 / (2 * z ** 3) - 3 / (4 * z ** 5))) / abs(Zf(z))))


def disp(w, k, TeTi):                                        # units: lambda_De = 1, w_pe = 1 -> v_te = 1; m_i/m_e = 1836
    vte, vti = 1.0, np.sqrt(1.0 / (TeTi * mi))
    ze, zi = w / (k * vte * np.sqrt(2)), w / (k * vti * np.sqrt(2))
    return 1.0 + (1.0 + ze * Zf(ze)) / k ** 2 + TeTi * (1.0 + zi * Zf(zi)) / k ** 2


print("    ion-acoustic roots, m_i/m_e = 1836 (c_s = sqrt(T_e/m_i))")
for TeTi in (1.0, 5.0, 10.0):
    for k in (0.1, 0.3):
        cs = np.sqrt(1.0 / mi)
        best = None
        with np.errstate(all="ignore"):
            for a0 in (1.2, 1.6, 2.0):                       # multi-start; the least-damped converged root is kept
                for g0 in (0.03, 0.1, 0.4):
                    w = k * cs * a0 * (1.0 - g0 * 1j)
                    ok = False
                    for _ in range(200):
                        f = disp(w, k, TeTi); hh = 1e-7 * abs(w)
                        df = (disp(w + hh, k, TeTi) - disp(w - hh, k, TeTi)) / (2 * hh)
                        dw = f / df
                        if not np.isfinite(abs(dw)): break
                        w = w - dw
                        if abs(dw) <= 1e-13 * abs(w): ok = True; break
                    if ok and w.real > 0 and w.imag < 0 and abs(disp(w, k, TeTi)) < 1e-10:
                        if best is None or (-w.imag / w.real) < (-best.imag / best.real): best = w
        w = best
        res = abs(disp(w, k, TeTi))
        print("    T_e/T_i = %-4g k lambda_De = %.1f: w_r/(k c_s) = %.6f, -gamma/w_r = %.6f, 1/e in %.2f periods, "
              "k v_te/w_r = %.1f, |D(w)| = %.1e" % (TeTi, k, w.real / (k * cs), -w.imag / w.real, w.real / (2 * np.pi * (-w.imag)),
                                                    k / w.real, res))
