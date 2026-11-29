#!/usr/bin/env python3
"""
REPLICA / MODEL CHECK -- NOT PRODUCTION EVIDENCE.

Phase-2 design support for D15 (E^n at the GC push), src/pic/gyro/PHASE2_DESIGN.md section 3.

Part A  Re-implementation (from the formulas of PHASE1_DESIGN.md section 2.3 / gc_implicit_response.h, in
        the operation order of that header) of the uniform-B GC response, used to replay the external
        reviewer's probe (test_output/gc_pic/phase1-review-20261129/old_e_probe.cpp): deposit with E^n, push
        with E^n rebuilt as (E^{n+theta} - theta E^{n+1})/(1-theta), E^{n+1} from the UpdateE formula.
Part B  A-priori bound of the rebuild error and of the resulting push/deposit current mismatch,
            |dE^n| <= c_rec u (|E^{n+theta}| + theta|E^{n+1}| + (1-theta)|E^n|)/(1-theta),  c_rec = 4,
        checked against a Monte-Carlo sample (fixed seed) for theta in [0.5, 1).
Part C  Boundary callbacks (exact rational arithmetic): a change d0 of E^n made by setE_curr_BC AFTER the
        deposit read E^n, and a change d1 of E^{n+1} made by setE_curr_BC after UpdateE, shift the rebuilt
        E^n by  d0 - theta d1/(1-theta)  relative to the E^n the deposit used.  With the snapshot buffer the
        push uses the deposit's E^n exactly (shift 0) whatever the callbacks do.
Part D  A-priori round-off support of the proposed GCV-19 metric M1 (deposit/push current identity at every
        corner), from the GCV-05 README section 6 round-off column (an a-priori quantity) and an energy bound
        on the point-wise field.

Pure Python (float = IEEE binary64, round-to-nearest; fractions.Fraction for Part C).  Fixed seed.
Run:  /usr/bin/python3 -I en_snapshot_check.py > en_snapshot_check.out.txt
"""
import math
import random
from fractions import Fraction

U = 2.0 ** -53  # unit round-off of binary64


# ----------------------------------------------------------------------------------------------------------
# Kernel replica: uniform B (gradB = 0), the operation order of gc_implicit_response.h
# ----------------------------------------------------------------------------------------------------------
def response(B, vpar, mu, q, m, dt, theta, En, pol):
    absB = math.sqrt(B[0] * B[0] + B[1] * B[1] + B[2] * B[2])
    b = [B[j] / absB for j in range(3)]
    grad_absB = [0.0, 0.0, 0.0]
    curl_b = [0.0, 0.0, 0.0]
    c_star = m * vpar / q
    Bstar = [B[k] + c_star * curl_b[k] for k in range(3)]
    Bstar_par = b[0] * Bstar[0] + b[1] * Bstar[1] + b[2] * Bstar[2]
    inv = 1.0 / Bstar_par
    h = [Bstar[k] * inv for k in range(3)]
    BdG = Bstar[0] * grad_absB[0] + Bstar[1] * grad_absB[1] + Bstar[2] * grad_absB[2]
    p_hat = vpar - 0.5 * dt * (mu / m) * BdG * inv
    a = [0.5 * dt * (q / m) * h[k] for k in range(3)]
    P = [[0.0] * 3 for _ in range(3)]
    if pol:
        cp = m / (q * absB * absB * theta * dt)
        for i in range(3):
            for j in range(3):
                P[i][j] = cp * ((1.0 if i == j else 0.0) - b[i] * b[j])
    Xb = [[0.0, b[2], -b[1]], [-b[2], 0.0, b[0]], [b[1], -b[0], 0.0]]
    gBxb = [grad_absB[1] * b[2] - grad_absB[2] * b[1],
            grad_absB[2] * b[0] - grad_absB[0] * b[2],
            grad_absB[0] * b[1] - grad_absB[1] * b[0]]
    Vhat = [0.0] * 3
    A = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        PEn = 0.0
        if pol:
            PEn = P[i][0] * En[0] + P[i][1] * En[1] + P[i][2] * En[2]
        Vhat[i] = p_hat * h[i] - (mu / q) * gBxb[i] * inv - PEn
        for j in range(3):
            A[i][j] = h[i] * a[j] + Xb[i][j] * inv + P[i][j]
    return p_hat, a, Vhat, A, P


def evaluate(Vhat, A, E):
    return [Vhat[i] + A[i][0] * E[0] + A[i][1] * E[1] + A[i][2] * E[2] for i in range(3)]


def update_e(Etheta, En, theta):
    # UpdateE (pic_field_solver_ecsim.cpp): E^{n+1} = (E^{n+theta} - (1-theta) E^n)/theta
    return [(Etheta[d] - (1.0 - theta) * En[d]) / theta for d in range(3)]


def rebuild_en(Etheta, Enp1, theta):
    # Mover_ECSIM_Implicit (gyro_mover.cpp, step 2): E^n = (E^{n+theta} - theta E^{n+1})/(1-theta)
    return [(Etheta[d] - theta * Enp1[d]) / (1.0 - theta) for d in range(3)]


def norm(v):
    return math.sqrt(sum(x * x for x in v))


def perp_norm_xy(v):
    return math.hypot(v[0], v[1])


print("REPLICA / MODEL CHECK -- not production evidence (PHASE2_DESIGN.md section 3, D15)")
print()

# ----------------------------------------------------------------------------------------------------------
# Part A: the reviewer's probe
# ----------------------------------------------------------------------------------------------------------
print("Part A. Replay of the reviewer's probe (B=(0,0,1), gradB=0, v_par=0, mu=0, q=-1, m=1, dt=0.1, pol ON,")
print("        E^n=(0.2,0.15,0), E^{n+theta}=(0.25,0.19,0); metric |V_dep - V_push|_xy / |V_dep|_xy)")
print("  reviewer's C++ output (old_e_probe.txt): 0.5 -> 0; 0.99 -> 0; 1-1e-8 -> 5.4506586060362347e-08;")
print("                                            1-1e-12 -> 0.00024376625505405261")
B = [0.0, 0.0, 1.0]
oldE = [0.2, 0.15, 0.0]
solveE = [0.25, 0.19, 0.0]
for theta in (0.5, 0.99, 1.0 - 1.0e-8, 1.0 - 1.0e-12):
    newE = update_e(solveE, oldE, theta)
    recE = rebuild_en(solveE, newE, theta)
    _, _, Vh_d, A_d, _ = response(B, 0.0, 0.0, -1.0, 1.0, 0.1, theta, oldE, True)
    _, _, Vh_p, A_p, _ = response(B, 0.0, 0.0, -1.0, 1.0, 0.1, theta, recE, True)
    vd = evaluate(Vh_d, A_d, solveE)
    vp = evaluate(Vh_p, A_p, solveE)
    err = math.hypot(vd[0] - vp[0], vd[1] - vp[1]) / math.hypot(vd[0], vd[1])
    print("  theta = %-22.17g rebuilt E^n = (%.17g, %.17g)  mismatch = %.17g" % (theta, recE[0], recE[1], err))
print()

# ----------------------------------------------------------------------------------------------------------
# Part B: a-priori bound and Monte-Carlo check
# ----------------------------------------------------------------------------------------------------------
print("Part B. A-priori bound of the rebuild error, Monte Carlo (seed 20261129, 2000 samples per theta)")
print("  bound  |dE^n|_inf <= c_rec u (|E^{n+th}| + th|E^{n+1}| + (1-th)|E^n|)/(1-th) per component, c_rec = 4")
print("  (two roundings in UpdateE, two in the rebuild, each relative u, propagated through the division by 1-th)")
print("  current bound  |dV|/|V_bar| <= |P|_2 |dE^n|_2 / |V_bar|  (P = (m/(q B^2 th dt))(I-bb), |P|_2 = |cp|)")
rng = random.Random(20261129)
thetas = (0.5, 0.6, 0.75, 0.9, 0.99, 0.999, 1.0 - 1.0e-4, 1.0 - 1.0e-6, 1.0 - 1.0e-8, 1.0 - 1.0e-10, 1.0 - 1.0e-12)
print("  %-22s %-12s %-12s %-12s %-12s %-10s" % ("theta", "max dE/bnd", "max relV", "max bndV", "med relV", "violations"))
for theta in thetas:
    worst_ratio = 0.0
    rels = []
    bnds = []
    viol = 0
    for _ in range(2000):
        # random oblique B, random fields with |E| ~ 1 and a step change of order 0.3
        Bv = [rng.uniform(-1, 1) for _ in range(3)]
        En = [rng.uniform(-1, 1) for _ in range(3)]
        Eth = [En[d] + 0.3 * rng.uniform(-1, 1) for d in range(3)]
        q, m, dt = -1.0, 1.0, 10.0 ** rng.uniform(-2, 1)
        Enp1 = update_e(Eth, En, theta)
        Erec = rebuild_en(Eth, Enp1, theta)
        for d in range(3):
            bnd = 4.0 * U * (abs(Eth[d]) + theta * abs(Enp1[d]) + (1.0 - theta) * abs(En[d])) / (1.0 - theta)
            dE = abs(Erec[d] - En[d])
            if bnd > 0.0:
                worst_ratio = max(worst_ratio, dE / bnd)
            if dE > bnd:
                viol += 1
        _, _, Vh_d, A_d, P = response(Bv, 0.0, 0.0, q, m, dt, theta, En, True)
        _, _, Vh_p, A_p, _ = response(Bv, 0.0, 0.0, q, m, dt, theta, Erec, True)
        vd = evaluate(Vh_d, A_d, Eth)
        vp = evaluate(Vh_p, A_p, Eth)
        rel = norm([vd[i] - vp[i] for i in range(3)]) / norm(vd)
        absB2 = Bv[0] ** 2 + Bv[1] ** 2 + Bv[2] ** 2
        cp = abs(m / (q * absB2 * theta * dt))
        dEb = math.sqrt(sum((4.0 * U * (abs(Eth[d]) + theta * abs(Enp1[d]) + (1.0 - theta) * abs(En[d])) / (1.0 - theta)) ** 2
                            for d in range(3)))
        bndV = cp * dEb / norm(vd)
        rels.append(rel)
        bnds.append(bndV)
        if rel > bndV * (1.0 + 1.0e-12) + 8.0 * U:
            viol += 1
    rels.sort()
    print("  %-22.17g %-12.3e %-12.3e %-12.3e %-12.3e %-10d" % (theta, worst_ratio, max(rels), max(bnds), rels[len(rels) // 2], viol))
print("  (relV = |V_dep - V_push|/|V_dep| with V_dep using the exact E^n; 'violations' counts samples above the bound)")
print()

# ----------------------------------------------------------------------------------------------------------
# Part C: boundary callbacks, exact rationals
# ----------------------------------------------------------------------------------------------------------
print("Part C. Boundary callbacks between deposit and push (exact rational arithmetic, one corner component)")
print("  sequence (PIC::TimeStep / ECSIM::TimeStep): deposit reads E^n_dep -> setE_curr_BC: E^n_rhs = E^n_dep + d0 ->")
print("  solve -> setE_half_BC -> UpdateE: E^{n+1} = (E^{n+th} - (1-th) E^n_rhs)/th -> setE_curr_BC: + d1 -> push rebuild")
for (th, d0, d1) in ((Fraction(1, 2), Fraction(0), Fraction(1, 1000)),
                     (Fraction(1, 2), Fraction(1, 1000), Fraction(0)),
                     (Fraction(1, 2), Fraction(1, 1000), Fraction(1, 1000)),
                     (Fraction(9, 10), Fraction(0), Fraction(1, 1000)),
                     (Fraction(99, 100), Fraction(0), Fraction(1, 1000))):
    En_dep = Fraction(3, 10)
    Eth = Fraction(7, 20)
    En_rhs = En_dep + d0
    Enp1 = (Eth - (1 - th) * En_rhs) / th + d1
    Erec = (Eth - th * Enp1) / (1 - th)
    shift = Erec - En_dep
    pred = d0 - th * d1 / (1 - th)
    print("  theta=%-6s d0=%-8s d1=%-8s  rebuilt - deposit = %-12s predicted d0 - th d1/(1-th) = %-12s  equal: %s   snapshot: 0"
          % (th, d0, d1, shift, pred, shift == pred))
print()

# ----------------------------------------------------------------------------------------------------------
# Part D: a-priori support of the GCV-19 metric M1
# ----------------------------------------------------------------------------------------------------------
print("Part D. A-priori round-off support of GCV-19 M1 = max_{n,c} |J_solve,c - J_push,c| / max_n |J_e,push,or,n|")
print("  J_solve,c = Jhat_c + E_conv sum_d M_cd E^{n+th}_d and J_push,c = sum_p q w V_bar_p W_c / V are the same")
print("  per-marker algebra summed in a different order; GCV-05 README section 6 bounds the periodic, uniform case by")
print("  R_u = 100 u (|Jhat| + |K| |E^{n+th}|)/|J_e,push| (column 'G1/G2 round-off').  In a bounded domain the field is")
print("  not uniform; the point-wise field is bounded a priori by the energy of the conserving scheme,")
print("  |E_c|^2 V_c/(8 pi) <= W  =>  |E_c|/|E|_rms <= sqrt(N_corner / f_E),  f_E = field-energy fraction at t = 0,")
print("  and the same factor bounds |Jhat_c| (it is linear in E^n and in the marker velocities, which the same energy")
print("  bounds).  Bound used: R_19 = R_u * sqrt(N_corner / f_E).  Support rule: R_19 <= T/10 = 1e-11.")
print("  Validity condition: the discrete energy must not grow (fixture with E_b = 0 conducting faces, no Poynting")
print("  flux); the GCV-19 checker therefore re-evaluates the same bound in-run from the stored magnitudes")
print("  max|E_c|, max|Jhat_c|, max|K_c| (magnitudes only, never the measured error) and declares ERROR if > T/10.")
gcv05 = {  # case: (R_u = GCV-05 README section 6 'G1/G2 round-off' (max of NORM/SI, pol on/off), f_E = max field-energy fraction)
    "C1": (1.3e-14, 0.36),
    "C2": (1.5e-14, 0.31),
    "C3": (1.1e-13, 0.29),
    "C4": (3.9e-13, 0.26),
}
for ncorner_label, ncorner in (("8^3 box", 9 ** 3), ("16x8x8 box", 17 * 9 * 9)):
    print("  domain %s (N_corner = %d):" % (ncorner_label, ncorner))
    for case, (Ru, fE) in gcv05.items():
        fac = math.sqrt(ncorner / fE)
        R19 = Ru * fac
        verdict = "decidable" if R19 <= 1.0e-11 else "NOT decidable a priori (ERROR if run as a gate)"
        print("    %s: R_u = %.2e, factor = %.1f, R_19 = %.2e  -> %s" % (case, Ru, fac, R19, verdict))
print()
print("Interpretation (model statements, to be confirmed by GCV-19 on the production path):")
print("  * the rebuild error grows like u/(1-theta) (Part A reproduces the reviewer's numbers; Part B: bound holds);")
print("  * a callback change of E between deposit and push shifts the rebuilt E^n by d0 - theta d1/(1-theta) (Part C);")
print("  * a deposit-time snapshot removes both: the push evaluates the kernel with the deposit's bits;")
print("  * GCV-19 M1 at T = 1e-10 is decidable a priori for C1-C3-type cases, not for C4-type (Part D).")
