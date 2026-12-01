#!/usr/bin/env python3
"""Score the prescribed-field M-lin and M-bot controls of GCV-10."""

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

from gcv04_oracle import COL, read_run


CHANNEL_LIMIT = 1e-10
LINEAR_LIMIT = 1e-10
ORDER_LIMIT = 0.9
CASES = ("m-lin", "m-bot")
LEVELS = range(5)


def fixture(case, level):
    # Express the independent plan in (rho0, v_perp, Omega0^-1).
    n = (4 if case == "m-lin" else 291) * 2**level
    horizon = 64.0 if case == "m-lin" else 9.25 * 2 * math.pi * 100.0
    h = 100.0 / (16 if case == "m-lin" else 8)
    lo = tuple(h*x for x in ((-8, -8, -8) if case == "m-lin" else (-4, -4, -7)))
    return n, horizon / n, h, lo, 0.25 if case == "m-lin" else 0.5


def predict(case, level):
    n, dt, h, lo, v = fixture(case, level)
    z, max_z, max_v, max_change = 0.0, 0.0, abs(v), 0.0
    mid = 0.0
    initial_energy = 0.5*v*v + 0.5
    if case == "m-bot":
        initial_energy += 0.5*(h/200)**2  # S2 adds B0 h^2/(4 L^2)
    margin = math.inf
    for _ in range(n):
        v -= dt*(0.005 if case == "m-lin" else z/10000)
        mid = z + 0.5*dt*v
        z += dt*v
        max_z, max_v = max(max_z, abs(z), abs(mid)), max(max_v, abs(v))
        margin = min(margin, z-lo[2], lo[2]+16*h-z, mid-lo[2], lo[2]+16*h-mid)
        potential = 0.5 * (1 + z/100) if case == "m-lin" else 0.5*(1 + (z*z+(h/2)**2)/10000)
        max_change = max(max_change, abs(0.5*v*v+potential-initial_energy))
    margin_h = min(margin, *(-x for x in lo[:2]), *(x+16*h for x in lo[:2])) / h
    if margin_h < 2:
        raise ValueError("mirror fixture enters a folded wall layer")
    predicted = {"steps": n, "Omega0_dt": dt, "T_Omega0": n*dt,
                 "wall_margin_cells": margin_h, "S_tr": max_change/initial_energy}
    if case == "m-lin":
        # Rounded transport dominates near the finest dt. Use 24 roundings
        # at the z/dt*v scale. In the force, sum |d_i w_i B_i| <= 3 B0/h
        # and the analytic gradient is B0/L. The velocity kick and its
        # arithmetic use a separate 16-rounding bound at max |v|.
        u = 2**-53
        gamma = lambda k: k*u/(1-k*u)
        bound = (gamma(24)*(max_z+dt*max_v)/(0.5*0.005*dt*dt)
                 + gamma(64)*3*100/h + gamma(16)*max_v/(0.005*dt))
        if bound > LINEAR_LIMIT/10:
            raise ValueError("M-lin relative energy error is undecidable at this level")
        predicted["e_lin_roundoff_bound"] = bound
    return predicted


def check_run(path, case, level):
    meta, rows = read_run(path)
    n, dt_norm, h_norm, lo_norm, v0_norm = fixture(case, level)
    if (meta["case"], meta["level_index"], meta["magnetic_pair"], meta["n_ranks"], meta["push_path"]) != (case, level, "s2", 1, "direct"):
        raise ValueError("wrong mirror build or run configuration")
    if meta["driver_status"] != "complete" or meta["nsteps"] != n or len(rows) != n+1:
        raise ValueError("incomplete mirror orbit")
    if meta["theta"] != 0.5 or any(meta["E"]) or any(meta["x0"]) or not meta["geometry_ok"]:
        raise ValueError("mirror electric field, position, theta or geometry differs from the fixture")
    values = [meta["dt"]*meta["Omega0"], meta["h"]/meta["rho0"], meta["L"]/meta["rho0"], meta["vpar0"]/meta["vperp0"]]
    values.extend(x/meta["rho0"] for x in meta["lo"])
    expected = [dt_norm, h_norm, 100.0, v0_norm, *lo_norm]
    if any(not math.isclose(x,y,rel_tol=1e-12) for x,y in zip(values,expected)):
        raise ValueError("mirror dimensionless parameters differ from the plan")

    F = Fraction.from_float
    m,mu,dt,h,B,L = (F(meta[k]) for k in ("m","mu","dt","h","B0","L"))
    lo,hi = meta["lo"],meta["hi"]
    kinds = ["k", "x", "y", "z", "vpar", "mu", "count"]
    if any(row[COL["k"]] != i or row[COL["count"]] != 1 or row[COL["mu"]] != meta["mu"] or
           not all(math.isfinite(row[COL[k]]) for k in kinds) for i,row in enumerate(rows)):
        raise ValueError("invalid marker state or magnetic-moment record")
    z0,v0 = F(rows[0][COL["z"]]),F(rows[0][COL["vpar"]])
    if z0 != 0 or v0 != F(meta["vpar0"]):
        raise ValueError("initial marker state differs from the fixture")

    def field(z):
        return B*(1+z/L) if case == "m-lin" else B*(1+(z*z+h*h/4)/(L*L))

    def energy(z,v):
        return m*v*v/2 + mu*field(z)

    W0 = energy(z0,v0)
    total = max_total = G = transport = invariant = Fraction(0)
    z,v = z0,v0
    for row in rows[1:]:
        w,s = F(row[COL["z"]]),F(row[COL["vpar"]])
        # Use the exact rational form of the stored binary64 states.
        gradient = B/L if case == "m-lin" else 2*B*z/(L*L)
        work = mu*dt*gradient*(v+s)/2
        G = max(G,abs(m*(s*s-v*v)/2+work)/W0)
        transport = max(transport,abs(w-z-dt*s)/h)
        x,y = (row[COL[k]] for k in ("x","y"))
        if max(abs(x),abs(y)) > 1e-10*float(h) or not lo[2]+2*float(h) <= w <= hi[2]-2*float(h):
            raise ValueError("mirror orbit leaves its declared interior axis")
        total += mu*(field(w)-field(z))-work
        max_total = max(max_total, abs(total))
        if case == "m-bot":
            shift = dt*mu*B*(w*s-z0*v0)/(L*L)
            invariant = max(invariant, abs(energy(w,s)-W0-shift)/W0)
        z,v = w,s
    e_lin = 0.0
    if case == "m-lin":
        ideal = -n*(mu*B*dt/L)**2/(2*m)
        e_lin = float(abs(total/ideal-1))
    rho = max(float(G), float(transport), float(invariant))
    return {"status": "PASS" if rho <= CHANNEL_LIMIT and e_lin <= LINEAR_LIMIT else "FAIL",
            "case": case, "level": level, "steps": n, "rho_G": float(G), "rho_transport": float(transport),
            "rho_invariant": float(invariant), "S_tr": float(max_total/W0), "e_lin": e_lin}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs",type=Path,help="directory with <case>_L<level> run folders")
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    report = {"test": "GCV-10 prescribed mirrors", "thresholds": {"rho": CHANNEL_LIMIT, "e_lin": LINEAR_LIMIT, "order": ORDER_LIMIT}}
    try:
        report["plan"] = {c:[predict(c,l) for l in LEVELS] for c in CASES}
        for case, rows in report["plan"].items():
            if any(math.log2(a["S_tr"]/b["S_tr"]) < ORDER_LIMIT for a,b in zip(rows[:-1],rows[1:])):
                raise ValueError(f"{case} does not support its frozen transport-order limit")
        if args.runs:
            cases = {c:[check_run(args.runs/f"{c}_L{l}",c,l) for l in LEVELS] for c in CASES}
            order = {c:[math.log2(a["S_tr"]/b["S_tr"]) for a,b in zip(rows[:-1],rows[1:])] for c,rows in cases.items()}
            passed = all(x["status"] == "PASS" for rows in cases.values() for x in rows)
            passed = passed and all(o >= ORDER_LIMIT for values in order.values() for o in values)
            report.update(status="PASS" if passed else "FAIL",cases=cases,order=order)
        else:
            report["status"] = "PLAN"
    except (ArithmeticError, ValueError, KeyError, OSError, RuntimeError) as err:
        report.update(status="ERROR",error=str(err))
    args.out.write_text(json.dumps(report,indent=2)+"\n")
    print(report["status"])
    return 0 if report["status"] in ("PASS","PLAN") else 1


if __name__ == "__main__":
    raise SystemExit(main())
