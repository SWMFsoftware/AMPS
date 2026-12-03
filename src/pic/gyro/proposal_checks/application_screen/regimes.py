#!/usr/bin/env python3
"""Physical plasma regimes of the application-screen targets (indicative typical values; SI inputs).

Columns: w_pe/Omega_e, body-frame bulk speed over ion and electron thermal speeds, v_te/c,
Alfven Mach number, beta, electron and ion inertial lengths, thermal ion and electron gyroradii,
Debye length. Usage: /usr/bin/python3 -I -B regimes.py
"""
import math

E, ME, MP, C, MU0, EPS0 = 1.602e-19, 9.109e-31, 1.673e-27, 2.998e8, 4e-7 * math.pi, 8.854e-12
# name, n [cm^-3], B [T], Te [eV], Ti [eV], u [m/s], ion mass [amu]
CASES = [("Moon, solar wind 1 AU", 5, 5e-9, 12, 8, 4.0e5, 1),
         ("Lunar wake, bulk (n=0.05)", 0.05, 5e-9, 12, 8, 4.0e5, 1),
         ("Lunar wake, bulk (n=0.5)", 0.5, 5e-9, 12, 8, 4.0e5, 1),
         ("Mercury, 0.39 AU", 40, 30e-9, 15, 15, 4.0e5, 1),
         ("Venus, 0.72 AU", 12, 10e-9, 12, 10, 4.0e5, 1),
         ("Mars, 1.52 AU", 2, 3e-9, 10, 5, 4.0e5, 1),
         ("Enceladus (Saturn)", 70, 325e-9, 2, 30, 2.6e4, 17),
         ("Europa (Jupiter)", 100, 450e-9, 20, 100, 1.0e5, 20),
         ("Corona ~2 Rs", 3e6, 7e-5, 129, 129, 1.2e5, 1),
         ("Active-region corona", 1e9, 5e-3, 129, 129, 1.0e4, 1)]

if __name__ == "__main__":
    print(f"{'case':30s} {'wpe/Oe':>7s} {'u/vti':>6s} {'u/vte':>6s} {'vte/c':>7s} {'M_A':>6s} {'beta':>6s} "
          f"{'d_e km':>8s} {'d_i km':>8s} {'rho_i km':>9s} {'rho_e km':>9s} {'lamD m':>8s}")
    for name, n_cm3, b, te, ti, u, a in CASES:
        n, mi = n_cm3 * 1e6, a * MP
        wpe = math.sqrt(n * E * E / (EPS0 * ME))
        wpi = math.sqrt(n * E * E / (EPS0 * mi))
        oe, oi = E * b / ME, E * b / mi
        vte, vti = math.sqrt(te * E / ME), math.sqrt(ti * E / mi)
        va = b / math.sqrt(MU0 * n * mi)
        beta = 2 * MU0 * n * E * (te + ti) / b ** 2
        print(f"{name:30s} {wpe / oe:7.3g} {u / vti:6.3g} {u / vte:6.3g} {vte / C:7.2g} {u / va:6.3g} {beta:6.2g} "
              f"{C / wpe / 1e3:8.3g} {C / wpi / 1e3:8.3g} {vti / oi / 1e3:9.3g} {vte / oe / 1e3:9.3g} {vte / wpe:8.3g}")
