#!/usr/bin/env python3
"""Propagate independently supplied first-step assembly bounds for GCV-22(b)."""

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np

from gcv05_oracle import build_model, read_params
from gcv22_first_step import compare, first_step
from phase2_solve_certificate import display_sqrt, evaluate as certify_pair


def residual_upper(certificate):
    rhs = Fraction(certificate["rhs_norm_squared_exact"])
    residual = Fraction(certificate["residual_norm_squared_exact"])
    if not rhs:
        raise ValueError("relative layout budget is undefined for a zero RHS")
    exact_ratio = residual/rhs
    root = display_sqrt(exact_ratio)
    while Fraction(root)**2 < exact_ratio:
        root = float(np.nextafter(root, math.inf))
    return root


def solve_bound(kappa, epsilon_a, epsilon_b, rho_a, rho_b):
    """The relative forward bound from design §6.3, using the returned x_A."""
    kappa, epsilon_a, epsilon_b, rho_a, rho_b = map(
        Fraction, (kappa, epsilon_a, epsilon_b, rho_a, rho_b))
    if kappa*epsilon_a >= 1 or rho_a >= 1:
        raise ValueError("the proposed forward solve bound has a nonpositive denominator")
    return kappa/(1-kappa*epsilon_a) * (
        epsilon_a + (rho_a + (1+epsilon_b)*rho_b + epsilon_b)/(1-rho_a))


def maximum_vector(values):
    return float(np.sqrt(np.max(np.sum(values*values, axis=-1))))


def periodic_cic_lipschitz(nodal_field, n, h):
    # Derivatives in each coordinate are convex combinations of the
    # corresponding adjacent-nodal differences divided by h. The Euclidean
    # spatial Lipschitz constant is bounded by the norm of the three
    # directional maxima. Continuity keeps the bound valid across CIC knots.
    field = nodal_field.reshape(n,n,n,3)
    directional = [maximum_vector(np.roll(field,-1,axis=i) - field)/h for i in range(3)]
    return math.hypot(*directional)


def scaled(error, scale):
    return {"absolute": error, "scale": scale, "relative": error/scale if scale else None}


def evaluate(reference, candidate, support):
    required = ("kappa", "epsilon_A", "epsilon_b", "b_update_arithmetic", "midpoint_arithmetic",
                "endpoint_arithmetic", "parallel_arithmetic")
    numbers = [float(support[key]) for key in required]
    if not all(math.isfinite(value) and value >= 0 for value in numbers) or numbers[0] < 1:
        raise ValueError("expected finite nonnegative supplied bounds and kappa >= 1")
    kappa, ea, eb, b_round, v_round, x_round, vp_round = numbers
    result = certify_pair(candidate,reference)["solves"][0]
    direct, baseline = result["direct"], result["reference"]
    rho_a, rho_b = residual_upper(baseline), residual_upper(direct)
    planned = solve_bound(kappa,ea,eb,result["tolerance"],result["tolerance"])
    realized = solve_bound(kappa,ea,eb,rho_a,rho_b)

    a, b = first_step(reference), first_step(candidate)
    observed = compare(a,b)
    model = build_model(read_params(reference/"gcv05.params"))
    dt, h, b0 = (float(model[name]) for name in ("dt","h","absB"))
    qe, qi = map(float,model["q"])
    me, mi = map(float,model["m"])
    half_e = a["K"][:,3:6]
    e_conv = result["electric_conversion"]
    x_scale = result["unknown_comparison"]["reference_l2_scale"]

    # x is Gaussian E^theta-E^n. Here E^n=0 and theta=1/2, so the
    # only half-E conversion is division by E_conv. The next E is
    # exactly twice that stored field unless a range exception occurs.
    # The counted values are far inside the normal range of binary64.
    u = 2**-53
    if x_scale == 0 or np.max(abs(half_e)) > np.finfo(float).max/2:
        raise ValueError("zero solve scale or electric storage overflow")
    dx = float(realized)*x_scale
    d_half = (dx+u*(2*x_scale+dx))/e_conv
    d_full = 2*d_half
    # Each row and column of the periodic face-averaged curl has sum
    # of magnitudes at most 4/h. After matching Gaussian length,
    # electric and magnetic factors, the ratio c*E_conv/(length*B_conv)
    # is one in both solver configurations. Faraday therefore contributes
    # at most 4*dt/h times the half-E error in mover units.
    d_b = 4*dt/h*d_half+b_round

    # The convex CIC gather maps a nodal l2 bound into the same bound at
    # each marker. R1 has a second gather at the predicted position.
    l_e = periodic_cic_lipschitz(half_e,model["ncell"],h)
    abs_a = abs(qe)*dt/(2*me)
    pol = me/(abs(qe)*b0*b0*0.5*dt) if model["pol"] else 0.0
    transverse = math.hypot(1/b0,pol)
    d_x_star = dt/2*max(2*abs_a,transverse)*d_half
    gc_mid = max(abs_a,transverse)*d_half
    gc_end = dt*(2*abs_a*d_half+transverse*(d_half+l_e*d_x_star))
    # Lapenta2017 rotation has ||alpha||_2 <= 1. The endpoint velocity
    # includes twice the midpoint difference for agreed old velocity.
    ion_mid = abs(qi)*dt/(2*mi)*d_half
    ion_end = 2*dt*ion_mid
    v_scale = maximum_vector(np.array(list(a["midpoint"].values()),dtype=np.longdouble))
    vp_scale = max(abs(row[7]) for key,row in a["end"].items() if key[0]==a["electron"])
    e_half_scale = float(np.sqrt(np.sum(half_e*half_e)))
    e_full_scale = float(np.sqrt(np.sum(a["F1"][:,:3]**2)))
    b_scale = float(np.sqrt(np.sum(a["F1"][:,3:6]**2)))
    return {
        "scope": "conditional planner propagation using caller-supplied support",
        "rho_A_upper": rho_a, "rho_B_upper": rho_b,
        "solve_bound_relative_using_declared_tolerance": float(planned),
        "solve_bound_relative_using_certified_residuals": float(realized),
        "solve_difference": result["unknown_comparison"],
        "cross_on_reference": result["cross_on_reference"],
        "field_bounds": {"half_E": scaled(d_half,e_half_scale),
                         "advanced_E": scaled(d_full,e_full_scale),
                         "advanced_B": scaled(d_b,b_scale)},
        "push_bounds": {"reference_cic_lipschitz":l_e, "predictor_position_absolute":d_x_star,
                        "midpoint_velocity":scaled(max(gc_mid,ion_mid)+v_round,v_scale),
                        "endpoint_position":scaled(max(gc_end,ion_end)+x_round,h),
                        "parallel_velocity":scaled(2*abs_a*d_half+vp_round,vp_scale)},
        "observed":observed,
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference",type=Path)
    parser.add_argument("candidate",type=Path)
    parser.add_argument("--support",type=Path,required=True,help="independent assembly and arithmetic bounds")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    result=evaluate(args.reference,args.candidate,json.loads(args.support.read_text()))
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
