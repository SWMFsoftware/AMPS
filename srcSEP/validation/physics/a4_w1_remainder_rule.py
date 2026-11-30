#!/usr/bin/env python3
"""Planning analysis of the FWE22 remainder rule (A4 plan, sections 6 and 7).

Written from A4_SHARED_WAVES_PLAN.md only. It reads the committed A4.8
attempt-1 receipt, a4_w1_rejected_calibration.json, and does not include or
call any srcSEP code. It evaluates:

  1. the original calibration-range check (non-increasing N^p |R| over
     N = 6, 7, 8), reproducing the attempt-1 rejection;
  2. why that check is not a test of the remainder model: N^p |R| =
     |a + b/N + ...| rises with N whenever b and a have opposite signs;
  3. the revised rule of the twelfth revision:
     - per-time constants C_m(t_k), C_v(t_k) = 2 max_{N=4..8} N^p |R|;
     - the local-order check p_eff(N -> N+1) >= p - 1/2 at 6 -> 7 and 7 -> 8;
     - the hold-out check: constants from N = 4..7 alone bound N = 8;
     - strict term ordering of the computed terms at N = 32 and 128;
  4. the model allowances at N = 32 and 128, global versus per-time, against
     the planning SE_ref (65,536 replicas, leading linear-noise variance,
     Gaussian fourth moment), i.e. the one-third margin A_model <= SE_ref;
  5. the preflight sizing at alpha_2 = 2.5e-10 (attempt 2).

Quantities: omega is dimensionless; R_m is the survivor-mean remainder and
R_v the remainder of N Var(omega). p = 4 for the mean and 3 for N Var.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
R_REF = 65536
SIZES = (4, 5, 6, 7, 8)
ORDER = (4, 3)                       # remainder order: mean, N Var
NAMES = ("mean", "N Var")
# Leading linear-noise moments (A4 plan 5.4): mean field and N Var at t1..t3.
LNA = ((4.28025267, 5.867880), (5.18294270, 28.228221), (6.96079373, 58.448486))


def load(path):
    raw = Path(path).read_bytes()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def residual_tables(receipt):
    """signed[N][k][j] and scaled[N][k][j] = N^p |R| from the receipt."""
    signed, scaled = {}, {}
    for row in receipt["exact_survivor_residuals"]:
        n = row["particles"]
        signed[n] = row["signed_error"]
        scaled[n] = [[n**ORDER[j] * abs(row["signed_error"][k][j]) for j in range(2)]
                     for k in range(3)]
    return signed, scaled


def original_rule(scaled):
    print("1. Original calibration-range check: N^p |R| non-increasing over N = 6, 7, 8")
    ok_all = True
    for k in range(3):
        for j in range(2):
            seq = [scaled[n][k][j] for n in (6, 7, 8)]
            ok = seq[0] >= seq[1] >= seq[2]
            ok_all &= ok
            print("   t%d %-6s %s -> %s" % (k + 1, NAMES[j], ", ".join("%.6g" % s for s in seq),
                                          "pass" if ok else "FAIL"))
    print("   outcome: %s (attempt 1 of 2026-11-29)" % ("pass" if ok_all else "REJECTED"))


def sign_argument(scaled):
    print("\n2. Why the original check is a sign test, not a model test")
    print("   If R = a N^-p + b N^-(p+1) + ..., then N^p |R| = |a + b/N + ...|, which")
    print("   rises with N whenever b and a have opposite signs, at any N, for a")
    print("   correct model. Two-parameter fit a + b/N through N = 6 and 8:")
    for k in range(3):
        for j in range(2):
            s6, s7, s8 = (scaled[n][k][j] for n in (6, 7, 8))
            b = (s8 - s6) / (1 / 8 - 1 / 6)
            a = s8 - b / 8
            print("   t%d %-6s a = %.6g, b = %.6g; predicts N = 7: %.6g (exact %.6g)"
                  % (k + 1, NAMES[j], a, b, a + b / 7, s7))


def local_order(signed):
    print("\n3a. Local order p_eff(N -> N+1) = -ln(|R(N+1)|/|R(N)|) / ln((N+1)/N)")
    print("    rule: p_eff >= p - 1/2 at 6 -> 7 and 7 -> 8 (midpoint between the")
    print("    declared order p and the order p - 1 of an omitted term)")
    ok_all = True
    for k in range(3):
        for j in range(2):
            p = ORDER[j]
            vals = []
            for n in (5, 6, 7):
                r0, r1 = abs(signed[n][k][j]), abs(signed[n + 1][k][j])
                vals.append(-math.log(r1 / r0) / math.log((n + 1) / n))
            ok = vals[1] >= p - 0.5 and vals[2] >= p - 0.5
            ok_all &= ok
            print("    t%d %-6s p = %d: 5->6 %.3f, 6->7 %.3f, 7->8 %.3f -> %s"
                  % (k + 1, NAMES[j], p, vals[0], vals[1], vals[2], "pass" if ok else "FAIL"))
    print("    outcome: %s" % ("pass" if ok_all else "FAIL"))
    print("    a wrong last computed term gives p_eff near p - 1 (%d for the mean, %d for"
          " N Var); a wrong 1/N coefficient gives about 1" % (ORDER[0] - 1, ORDER[1] - 1))
    return ok_all


def holdout(scaled):
    print("\n3b. Hold-out: per-time constants from N = 4..7 alone must bound N = 8")
    ok_all = True
    for k in range(3):
        for j in range(2):
            c47 = 2 * max(scaled[n][k][j] for n in (4, 5, 6, 7))
            s8 = scaled[8][k][j]
            ok = s8 <= c47
            ok_all &= ok
            print("    t%d %-6s N^p|R(8)| = %.6g <= C(4..7) = %.6g (ratio %.3f) -> %s"
                  % (k + 1, NAMES[j], s8, c47, s8 / c47, "pass" if ok else "FAIL"))
    print("    outcome: %s" % ("pass" if ok_all else "FAIL"))
    return ok_all


def term_ordering(receipt):
    print("\n3c. Strict term ordering of the computed terms at N = 32 and 128")
    ok_all = True
    for k, c in enumerate(receipt["coefficients"]):
        for n in (32, 128):
            mean_terms = [abs(c[i]) / n**i for i in (1, 2, 3)]
            var_terms = [abs(c[4 + i]) / n**i for i in (1, 2)]
            ok = (mean_terms[0] > mean_terms[1] > mean_terms[2]) and (var_terms[0] > var_terms[1])
            ok_all &= ok
            print("    t%d N = %3d: mean %s; N Var %s -> %s"
                  % (k + 1, n, ", ".join("%.3g" % x for x in mean_terms),
                     ", ".join("%.3g" % x for x in var_terms), "pass" if ok else "FAIL"))
    print("    outcome: %s" % ("pass" if ok_all else "FAIL"))
    return ok_all


def allowances(receipt, scaled):
    print("\n4. Model allowance A_model = C N^-p + atom versus planning SE_ref"
          " (one-third margin A_model <= SE_ref)")
    c_global = receipt["remainder_constants"]
    print("   global constants (original rule): C_m = %.6g, C_v = %.6g" % tuple(c_global))
    per_time = [[2 * max(scaled[n][k][j] for n in SIZES) for j in range(2)] for k in range(3)]
    for k in range(3):
        print("   per-time t%d: C_m = %.6g, C_v = %.6g" % (k + 1, per_time[k][0], per_time[k][1]))
    results = {"global": True, "per-time": True}
    for n in (32, 128):
        atom = receipt["targets"][str(n)]["atom"]
        for k in range(3):
            mu, v = LNA[k]
            se = (math.sqrt(v / n / R_REF), v * math.sqrt(2 / R_REF))
            for label, consts in (("global", c_global), ("per-time", per_time[k])):
                a = [consts[j] / n**ORDER[j] + atom[j] for j in range(2)]
                ok = all(a[j] <= se[j] for j in range(2))
                results[label] &= ok
                print("   N = %3d t%d %-8s: A_m = %.3e (SE %.3e), A_v = %.3e (SE %.3e) -> %s"
                      % (n, k + 1, label, a[0], se[0], a[1], se[1], "pass" if ok else "FAIL"))
    print("   outcome: global %s, per-time %s" % tuple("pass" if results[x] else "FAIL"
                                                    for x in ("global", "per-time")))


def sizing(alpha):
    print("\n5. Preflight sizing at alpha = %.3g (attempt 2)" % alpha)
    import sys
    sys.path.insert(0, str(HERE))
    import a4_shared_waves_reference as model
    model.w1_preflight_coverage(total_alpha=alpha)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--receipt", default=str(HERE / "a4_w1_rejected_calibration.json"))
    parser.add_argument("--alpha", type=float, default=2.5e-10)
    args = parser.parse_args()
    receipt, digest = load(args.receipt)
    print("A4.8 attempt-1 receipt %s, SHA-256 %s, passed = %s\n"
          % (Path(args.receipt).name, digest, receipt["passed"]))
    signed, scaled = residual_tables(receipt)
    original_rule(scaled)
    sign_argument(scaled)
    local_order(signed)
    holdout(scaled)
    term_ordering(receipt)
    allowances(receipt, scaled)
    sizing(args.alpha)


if __name__ == "__main__":
    main()
