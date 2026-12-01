#!/usr/bin/env python3
"""Preflight for a proposed nonuniform GCV-17 fixture. No linked score."""

import argparse
import json
import math
from pathlib import Path

from gcv04_oracle import add, cross, dot, nrm, scl, sub


SIGMA = -672.0
SHEAR = 0.1
GUIDE = 7e-6
TAU = math.pi / 2
U0 = 1 / 512
BOX = 0.02
EZ = [0.0, 0.0, 1.0]
COUNTS = (128, 256, 512, 1024)
TIME_TICKS = 2 * max(COUNTS)


def projection(direction, vector):
    return sub(vector, scl(dot(direction, vector), direction))


def magnetic(phase, x):
    return [math.cos(phase) + SHEAR*x[1], math.sin(phase) - SHEAR*x[0], GUIDE]


def electric(phase, x):
    return [0.0, 0.0, math.cos(phase)*x[0] + math.sin(phase)*x[1]]


def magnetic_time_derivative(phase):
    return [-math.sin(phase), math.cos(phase), 0.0]


def local_geometry(phase, x, u):
    field = magnetic(phase, x)
    beta = nrm(field)
    b = scl(1/beta, field)
    grad_beta = [-SHEAR*b[1], SHEAR*b[0], 0.0]
    bx = scl(-SHEAR/beta, projection(b, [0.0, 1.0, 0.0]))
    by = scl(SHEAR/beta, projection(b, [1.0, 0.0, 0.0]))
    curl = [by[2], -bx[2], bx[1]-by[0]]
    star = add(field, scl(u/SIGMA, curl))
    star_parallel = dot(star, b)
    if not star_parallel > 0.0:
        raise ValueError("nonpositive B* parallel in the reference")
    return b, beta, grad_beta, star_parallel, scl(1/star_parallel, star)


def effective(electric_value, grad_beta, u, rate):
    return sub(electric_value, add(scl(0.5/SIGMA, grad_beta), scl(u/SIGMA, rate)))


def transport(b, star_parallel, direction, force, pol, u):
    return add(add(scl(u, direction), scl(1/star_parallel, cross(force, b))), pol)


def continuous_rhs(phase, state, on):
    x, u = state[:3], state[3]
    b, beta, grad_beta, star_parallel, direction = local_geometry(phase, x, u)
    field_rate = magnetic_time_derivative(phase)
    rate = scl(1/beta, projection(b, field_rate)) if on else [0.0]*3
    e = electric(phase, x)
    # Eulerian derivative at fixed x. This is the linear polarization
    # model declared by the card, in units v_perp0 and omega.
    pol = scl((field_rate[0]*x[0]+field_rate[1]*x[1])/(SIGMA*beta**2), projection(b, EZ))
    force = effective(e, grad_beta, u, rate)
    return transport(b, star_parallel, direction, force, pol, u) + [SIGMA*dot(direction, force)]


def rk4(phase, step, state, on):
    a = continuous_rhs(phase, state, on)
    trial = [y + step*z/2 for y,z in zip(state, a)]
    b = continuous_rhs(phase+step/2, trial, on)
    trial = [y + step*z/2 for y,z in zip(state, b)]
    c = continuous_rhs(phase+step/2, trial, on)
    trial = [y + step*z for y,z in zip(state, c)]
    d = continuous_rhs(phase+step, trial, on)
    return [y + step/6*(k1+2*k2+2*k3+k4) for y,k1,k2,k3,k4 in zip(state, a,b,c,d)]


def o1(initial, subdivisions, on):
    # Common dyadic ticks include every reference position and velocity
    # time on all four ladders, including their final half-steps.
    h = TAU/(TIME_TICKS*subdivisions)
    states = [initial]
    state = initial
    for index in range((TIME_TICKS+max(COUNTS)//min(COUNTS))*subdivisions):
        state = rk4(index*h, h, state, on)
        if (index+1) % subdivisions == 0:
            states.append(state)
    return states


def discrete_lag(phase, h, x, b):
    old = magnetic(phase-h, x)
    return scl(1/h, projection(b, sub(b, scl(1/nrm(old), old))))


def discrete_fields(phase, h, x, u):
    b, beta, grad_beta, star_parallel, direction = local_geometry(phase, x, u)
    # The static shear has zero time derivative. The interval-average of
    # the remaining affine E gives the exact interior Faraday increment.
    e = scl(math.sin(h/2)/(h/2), electric(phase+h/2, x))
    pol = scl(2*(e[2]-electric(phase, x)[2])/(SIGMA*h*beta**2), projection(b, EZ))
    return b, grad_beta, star_parallel, direction, e, pol


def replay(reference, steps, variant):
    h, start = TAU/steps, max(COUNTS)//steps
    x, u = reference[start][:3], reference[0][3]
    e_v, radius, wrong_gap, max_u, min_star = 0.0, nrm(x), 0.0, abs(u), math.inf
    for step in range(steps):
        phase = step*h
        b, grad, star, direction, e, pol = discrete_fields(phase, h, x, u)
        lag = discrete_lag(phase, h, x, b) if variant != "off" else [0.0]*3
        if variant == "exact-rate":
            lag = scl(1/nrm(magnetic(phase,x)), projection(b, magnetic_time_derivative(phase)))
        force = effective(e, grad, u, lag)
        u_next = u + h*SIGMA*dot(direction, force)
        x_star = add(x, scl(h/2, transport(b, star, direction, force, pol, u_next)))
        bs, grads, stars, directions, es, pols = discrete_fields(phase, h, x_star, u_next)
        alternate = discrete_lag(phase, h, x_star, bs)
        wrong_gap = max(wrong_gap, nrm(sub(lag, alternate)))
        force = effective(es, grads, u_next, alternate if variant == "wrong-point" else lag)
        x = add(x, scl(h, transport(bs, stars, directions, force, pols, u_next)))
        u = u_next
        e_v = max(e_v, abs(u-reference[2*start*(step+1)][3]))
        max_u = max(max_u, abs(u))
        min_star = min(min_star, star, stars)
        radius = max(radius, nrm(x_star), nrm(x))
    return {"end": x, "e_v": e_v, "max_radius": radius, "max_abs_parallel": max_u,
            "min_bstar_parallel": min_star, "max_wrong_point_rate_gap": wrong_gap}


def guiding_center(x, v, phase):
    B = magnetic(phase, x)
    return add(x, scl(1/(SIGMA*dot(B,B)), cross(v, B)))


def o2(initial, steps, phases):
    h = TAU/steps
    x0 = initial[:3]
    B = magnetic(0.0, x0)
    beta = nrm(B)
    b = scl(1/beta, B)
    e1 = scl(1/nrm(cross(EZ,b)), cross(EZ,b))
    e2 = cross(b,e1)
    steady = continuous_rhs(0.0, initial, True)[:3]
    final, max_radius, max_speed, max_gyro_step = [], 0.0, 0.0, 0.0
    for index in range(phases):
        angle = 2*math.pi*index/phases
        gyro = scl(math.sqrt(beta), add(scl(math.cos(angle), e1), scl(math.sin(angle), e2)))
        v = add(steady, gyro)
        x = sub(x0, scl(1/(SIGMA*beta), cross(v,b)))
        for n in range(steps):
            phase = (n+0.5)*h
            mid = add(x, scl(h/2, v))
            electric_half = scl(SIGMA*h/2, electric(phase, mid))
            magnetic_half = scl(SIGMA*h/2, magnetic(phase, mid))
            minus = add(v, electric_half)
            prime = add(minus, cross(minus, magnetic_half))
            rotate = scl(2/(1+dot(magnetic_half, magnetic_half)), magnetic_half)
            v = add(add(minus, cross(prime, rotate)), electric_half)
            x = add(mid, scl(h/2, v))
            max_radius = max(max_radius, nrm(mid), nrm(x))
            max_speed = max(max_speed, nrm(v))
            max_gyro_step = max(max_gyro_step, 2*nrm(magnetic_half))
        final.append(guiding_center(x,v,TAU))
    mean = [math.fsum(row[d] for row in final)/phases for d in range(3)]
    subset = [math.fsum(row[d] for row in final[::2])/(phases//2) for d in range(3)]
    return {"end": mean, "coarser_gyrophase_mean": subset, "steps": steps, "gyrophases": phases,
            "max_gyro_step": max_gyro_step, "max_radius": max_radius, "max_speed": max_speed}


def orders(results):
    return [math.log2(a/b) for a,b in zip(results,results[1:])]


def plan():
    initial = [U0*TAU/2, -2*U0, 0.0, U0]
    on = o1(initial, 16, True)
    off = o1(initial, 16, False)
    on_half = o1(initial, 32, True)
    off_half = o1(initial, 32, False)
    delta = sub(on_half[TIME_TICKS][:3], off_half[TIME_TICKS][:3])
    signal = nrm(delta)
    refinements = [max(nrm(sub(a[:3],b[:3])) for a,b in zip(coarse,fine))
                   for coarse,fine in ((on,on_half),(off,off_half))]
    parallel_refinement = max(abs(a[3]-b[3]) for a,b in zip(on,on_half))
    rows = []
    for steps in COUNTS:
        h = TAU/steps
        end_tick = TIME_TICKS+max(COUNTS)//steps
        on_run = replay(on_half, steps, "on")
        off_run = replay(on_half, steps, "off")
        wrong = replay(on_half, steps, "wrong-point")
        exact_rate = replay(on_half, steps, "exact-rate")
        exact = on_half[end_tick][:3]
        error = sub(on_run["end"], exact)
        rows.append({"steps": steps, "h": h, "e_db": nrm(error)/signal, "e_db_over_h": nrm(error)/(signal*h),
                     "e_v": on_run["e_v"], "signed_error_over_h": scl(1/h, error),
                     "signed_lag_error_over_h": scl(1/h, sub(on_run["end"],exact_rate["end"])),
                     "off_e_db": nrm(sub(off_run["end"],exact))/signal,
                     "wrong_point_position_difference": nrm(sub(on_run["end"], wrong["end"])),
                     "wrong_point_rate_difference": on_run["max_wrong_point_rate_gap"],
                     "max_radius": on_run["max_radius"], "max_abs_parallel": on_run["max_abs_parallel"],
                     "min_bstar_parallel": on_run["min_bstar_parallel"]})
    min_b = 1-SHEAR*math.sqrt(2.0)*BOX
    max_b = math.hypot(1.0,GUIDE) + SHEAR*math.sqrt(2.0)*BOX
    fo_steps = math.ceil(TAU*abs(SIGMA)*max_b/0.05)
    fo = [o2(initial, fo_steps, 8), o2(initial, 2*fo_steps, 8), o2(initial, 4*fo_steps, 16)]
    for item in fo:
        item["difference_from_o1"] = nrm(sub(item["end"],on_half[TIME_TICKS][:3]))
    fo_time = [nrm(sub(fo[0]["end"],fo[1]["end"])),
               nrm(sub(fo[1]["end"],fo[2]["coarser_gyrophase_mean"]))]
    db_order = orders([row["e_db"] for row in rows])
    v_order = orders([row["e_v"] for row in rows])
    return {"scope": "independent preflight only, candidate pending review and linked arithmetic support",
            "initial": initial, "sigma": SIGMA, "shear": SHEAR, "guide": GUIDE, "normalized_duration": TAU,
            "domain_half_width": BOX, "field_magnitude_extrema_bound": [min_b, max_b],
            "fixed_position_turn_bound_rad": TAU/(min(COUNTS)*min_b),
            "o1_position_at_fixed_end": on_half[TIME_TICKS][:3], "o1_direction_signal": delta,
            "signal_norm": signal, "reference_change_over_signal": [value/signal for value in refinements],
            "o1_parallel_refinement_error": parallel_refinement,
            "o1_max_radius": max(nrm(state[:3]) for state in on_half+off_half),
            "endpoint_orders": db_order, "parallel_replica_orders": v_order, "levels": rows,
            "meets_nominal_old_preflight": max(row["e_db_over_h"] for row in rows)<=1 and
                min(db_order)>=0.9 and min(row["off_e_db"] for row in rows)>=0.5 and max(refinements)/signal<=1e-10,
            "o2_diagnostic": fo, "o2_change_halving_time_at_eight_phases": fo_time,
            "o2_change_doubling_gyrophases_at_finest_step": nrm(sub(fo[2]["end"],fo[2]["coarser_gyrophase_mean"]))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.write_text(json.dumps(plan(), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
