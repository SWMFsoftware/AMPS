#!/usr/bin/env python3
"""Reproduce the independent B7 reference, with no native output as input."""

import argparse
from decimal import Decimal as D, localcontext
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT = HERE / "b7_legacy_transport_candidate.json"
FIXTURE = HERE / "b7_legacy_transport_fixture.json"


def make_receipt(data):
    """Evaluate pulse characteristics, mirror controls and centered projection."""
    geometry, grid, pulse = (data[key] for key in ("geometry", "legacy_grid", "pulse"))
    with localcontext() as ctx:
        ctx.prec = data["reference_precision_decimal_digits"]
        beta = D(geometry["dimensionless_speed_slope"])
        tau = D(pulse["dimensionless_duration"])
        center, width = D(pulse["center"]), D(pulse["half_width"])

        def primitive(x):
            # The average of A W_B is calculated from a compact
            # polynomial with q0 L=1 J. This is a spatial primitive,
            # so no sampled W or numerical upwind flux enters the receipt.
            y = min(D(1), max(D(-1), (x-center)/width))
            return width*(y-y**3+3*y**5/5-y**7/7)

        probes = {}
        for sign, name in ((1, "increasing_s"), (-1, "decreasing_s")):
            d = pulse[name]
            f = D(d["face"])
            a, b = map(D, d["cell"])
            base, cases = None, {}
            for multiplier in ("1", *[u for u in pulse["speed_multipliers"] if u != "1"]):
                # x0 + 1/beta = (x + 1/beta) exp(-sign*v0*T*beta/L).
                # The exact flux is the signed interval swept past f.
                def back(x):
                    return ((1+beta*x)*(-D(multiplier)*sign*beta*tau).exp()-1)/beta

                x, xl, xr = map(back, (f, a, b))
                margin = min(width-abs(t-center) for t in (x, xl, xr))
                if margin < D(pulse["minimum_dimensionless_support_margin"]):
                    raise ValueError("a B7 flux or cell probe misses the certified pulse margin")
                flux, cell = primitive(f)-primitive(x), primitive(xr)-primitive(xl)
                if flux*sign <= 0 or cell <= 0:
                    raise ValueError("B7 oracle branch flux or energy has the wrong sign")
                if base is None:
                    base = flux, cell
                df, dc = abs(flux/base[0]-1), abs(cell/base[1]-1)
                if multiplier != "1" and (df < D(pulse["minimum_relative_flux_control_change"])
                                          or dc < D(pulse["minimum_relative_cell_control_change"])):
                    raise ValueError("B7 speed control cannot discriminate the specified defect")
                cases[multiplier] = {
                    "signed_flux_magnetic_j": str(flux),
                    "cell_magnetic_j": str(cell),
                    "traced_point_support_margin_over_l": str(margin),
                    "relative_flux_defect": str(df),
                    "relative_cell_defect": str(dc),
                }
            probes[name] = cases

        count = grid["centers"]
        h = (D(grid["last_per_m"])/D(grid["first_per_m"])).ln()/(count-1)
        r = (-2*h/3).exp()
        norm = (1-r**count)/(1-r)
        fractions = [r**j/norm for j in range(count)]
        if abs(sum(fractions)-1) > D("1e-42"):
            raise ValueError("centered Kolmogorov fractions do not preserve branch energy")
        return {
            "schema": 1,
            "fixture_sha256": sha256(FIXTURE.read_bytes()).hexdigest(),
            "generator_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "pulse_oracles": probes,
            "kolmogorov_fractions": [str(f) for f in fractions],
            "log_cell_width": str(h),
            "first_edge_per_m": str(D(grid["first_per_m"])*(-h/2).exp()),
            "last_edge_per_m": str(D(grid["last_per_m"])*(h/2).exp()),
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("write", "verify"))
    parser.add_argument("--receipt", type=Path, default=DEFAULT)
    args = parser.parse_args()
    result = make_receipt(json.loads(FIXTURE.read_text()))
    if args.action == "write":
        with args.receipt.open("x") as stream:
            stream.write(json.dumps(result, indent=2) + "\n")
        print(f"PASS B7 independent receipt wrote {args.receipt}")
    elif result != json.loads(args.receipt.read_text()):
        raise SystemExit("B7 reference differs from its frozen receipt")
    else:
        print(f"PASS B7 independent receipt {args.receipt}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
