#!/usr/bin/env python3
"""
REPLICA / MODEL CHECK -- NOT PRODUCTION EVIDENCE.

Phase-2 design support for GCV-10 (energy budget of the semi-implicit scheme), src/pic/gyro/PHASE2_DESIGN.md
section 9.  Two channels of the GC energy W_gc = m v_par^2/2 + mu|B(X)| + m|v_E|^2/2 that are NOT exact in the
Phase-2 scheme, with their predicted form (seeded random states, SI-form consistent units):

C-bet2  betatron remainder at fixed X with b frozen at b^n (the M deposit uses b^n):
            R_bet2 = mu (|B^n + dB| - |B^n| - b^n.dB) >= 0   (convexity of the norm; Cauchy-Schwarz)
                   = mu |dB_perp|^2 / (2|B^n|) + O(|dB|^3/|B|^2)
        It is sign-definite: the GC energy gains at least what the field loses through J_M (identity I4), every
        step, so it accumulates secularly at a rate O(dt) per unit time when B_perp varies in time.
C-polB  polarization energy with the LINEAR polarization drift of the model (proposal section 5.1,
            v_pol = (m/(q|B|^2))(I - bb) d_tE):  the field work on J_pol is q E.v_pol = (m/|B|^2) E_perp.d_tE, while
            d/dt (m|v_E|^2/2) = (m/|B|^2)[E_perp.d_tE - (b.E)(E_perp.d_tb)] - m|v_E|^2 d_t|B|/|B|.
        The difference D_pol = -(m/|B|^2)(b.E)(E_perp.d_tb) - m|v_E|^2 d_t|B|/|B| is a property of the continuous
        model (it vanishes only for a static B), not of the time discretization.
Checks: (1) R_bet2 >= 0 for all samples and its ratio to mu|dB_perp|^2/(2|B|) -> 1 as |dB| -> 0;
        (2) D_pol formula vs a centred finite difference of m|v_E|^2/2 along a smooth E(t), B(t) (relative residual,
            O(h^2) with h = 1e-4).
Run:  /usr/bin/python3 -I gcv10_channels_check.py > gcv10_channels_check.out.txt
"""
import math
import random


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def nrm(a):
    return math.sqrt(dot(a, a))


rng = random.Random(1129)
print("REPLICA / MODEL CHECK -- not production evidence (PHASE2_DESIGN.md section 9, GCV-10)")
print()
print("C-bet2: R_bet2 = mu(|B+dB| - |B| - b.dB) at 20000 random (B, dB), |dB|/|B| = 10^U(-6,-1), mu = 1:")
neg = 0
ratios = {}
for _ in range(20000):
    B = [rng.uniform(-1, 1) for _ in range(3)]
    if nrm(B) < 0.1:
        continue
    eps = 10 ** rng.uniform(-6, -1)
    d = [rng.uniform(-1, 1) for _ in range(3)]
    s = eps * nrm(B) / nrm(d)
    dB = [s * c for c in d]
    b = [c / nrm(B) for c in B]
    Bn = [B[k] + dB[k] for k in range(3)]
    R = nrm(Bn) - nrm(B) - dot(b, dB)
    dperp2 = dot(dB, dB) - dot(b, dB) ** 2
    pred = dperp2 / (2.0 * nrm(B))
    if R < -4.0 * 2.0 ** -53 * nrm(B):
        neg += 1
    if pred > 1e3 * 2.0 ** -53 * nrm(B):
        key = int(math.floor(math.log10(eps)))
        ratios.setdefault(key, []).append(R / pred)
print("  samples with R_bet2 < -4u|B| (round-off allowance): %d" % neg)
for key in sorted(ratios):
    r = ratios[key]
    print("  |dB|/|B| in [1e%d, 1e%d): R/(|dB_perp|^2/2|B|) min %.6f max %.6f (n = %d)" % (key, key + 1, min(r), max(r), len(r)))
print("  (ratio -> 1 as |dB| -> 0; deviations at small |dB| are round-off of the O(|dB|^2) difference)")
print()

print("C-polB: D_pol = d/dt(m|v_E|^2/2) - q E.v_pol along E(t) = E0 + E1 t, B(t) = B0 + B1 t (random, seed 1129), m = 1:")
worst = 0.0
size = []
for _ in range(2000):
    E0 = [rng.uniform(-1, 1) for _ in range(3)]
    E1 = [rng.uniform(-1, 1) for _ in range(3)]
    B0 = [rng.uniform(-1, 1) for _ in range(3)]
    if nrm(B0) < 0.3:
        continue
    B1 = [0.3 * rng.uniform(-1, 1) for _ in range(3)]
    m = 1.0

    def wpol(t):
        E = [E0[k] + E1[k] * t for k in range(3)]
        B = [B0[k] + B1[k] * t for k in range(3)]
        b = [c / nrm(B) for c in B]
        Ep = [E[k] - b[k] * dot(b, E) for k in range(3)]
        return 0.5 * m * dot(Ep, Ep) / dot(B, B)

    h = 1e-4
    fd = (wpol(h) - wpol(-h)) / (2 * h)
    absB = nrm(B0)
    b = [c / absB for c in B0]
    Ep = [E0[k] - b[k] * dot(b, E0) for k in range(3)]
    dtabsB = dot(b, B1)
    dtb = [(B1[k] - b[k] * dtabsB) / absB for k in range(3)]
    work = (m / absB ** 2) * dot(Ep, E1)  # q E.v_pol with v_pol = (m/(q|B|^2))(I - bb) d_tE
    Dpred = -(m / absB ** 2) * dot(b, E0) * dot(Ep, dtb) - m * (dot(Ep, Ep) / absB ** 2) * dtabsB / absB
    res = (fd - work) - Dpred
    worst = max(worst, abs(res) / max(abs(fd) + abs(work) + abs(Dpred), 1e-300))
    size.append(abs(Dpred) / max(abs(work), 1e-300))
size.sort()
print("  max relative residual of the D_pol formula vs the finite difference: %.2e (truncation O(h^2), h = 1e-4)" % worst)
print("  |D_pol| / |q E.v_pol|: median %.2e, 90%% %.2e (unordered O(1) sample; in the GC ordering D_pol/(qE.v_pol) ~ (d_t|B|/|B|)/(d_t|E|/|E|))"
      % (size[len(size) // 2], size[int(0.9 * len(size))]))
print()
print("Interpretation (model statements):")
print("  * the semi-implicit betatron remainder is non-negative at every step (secular gain, O(dt^2) per step, O(dt)")
print("    per unit time); a GCV-10 order criterion >= 1.8 for the total energy is therefore not supported a priori")
print("    whenever B_perp varies in time; the channel has to be predicted and accounted for, not bounded by an order;")
print("  * with the linear polarization drift the model itself does not conserve m v_par^2/2 + mu|B| + m|v_E|^2/2 + field")
print("    energy when |B| or b changes in time; the defect D_pol is a model term (independent of dt) and has to be")
print("    accounted for separately in GCV-10 (it is an open physics item, not a discretization error).")
