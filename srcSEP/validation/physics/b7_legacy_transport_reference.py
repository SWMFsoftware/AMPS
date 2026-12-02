#!/usr/bin/env python3
"""Reproduce the independent B7 reference, with no native output as input."""

import argparse
from decimal import Decimal as D, ROUND_HALF_UP, localcontext
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT = HERE / "b7_legacy_transport_candidate.json"
FIXTURE = HERE / "b7_legacy_transport_fixture.json"


def native_face_probes(native, beta, tau):
    """Freeze the native face indices and certify every scored channel."""
    spec = native["variable_face_probe"]
    if (spec["selection_rule"], spec["tie_rule"]) != (
            "nearest_face_to_advected_scale_weighted_center", "larger_face_index"):
        raise ValueError("unsupported B7 native face selection rule")
    limit = D(spec["absolute_flux_tolerance_magnetic_j"])
    margin_limit = D(spec["minimum_support_margin_over_l"])
    slower, nominal, faster = map(D,spec["speed_multipliers"])
    if not (limit > 0 and margin_limit > 0 and 0 < slower < nominal == 1 < faster):
        raise ValueError("invalid B7 native face allowances or speed controls")

    def flow(x, time):
        # Exact characteristic for dx/dtau = 1 + beta*x. Its inverse
        # sweeps the signed interval whose initial integral is the flux.
        return ((1+beta*x)*(beta*time).exp()-1)/beta

    def primitive(x, center, width):
        y = min(D(1), max(D(-1), (x-center)/width))
        return width*(y-y**3+3*y**5/5-y**7/7)

    tables = {}
    for model, resolved in (("integrated", False), ("wave-number-resolved", True)):
        channels = {}
        for p in spec["profiles"]:
            channel = p["branch"], p["bin"] if resolved else 0
            channels.setdefault(channel, []).append(tuple(D(p[k]) for k in
                ("scale_j", "center_over_l", "width_over_l")))
        tables[model] = {}
        for polarity in native["polarity_cases"]:
            rows = []
            for (branch, bin_index), profiles in sorted(channels.items()):
                direction = polarity*(1-2*branch)
                center = sum(w*c for w,c,_ in profiles)/sum(w for w,_,_ in profiles)
                face = int((native["cells"]*flow(center,direction*tau)).to_integral_value(
                    rounding=ROUND_HALF_UP))
                if not 0 < face < native["cells"]:
                    raise ValueError("B7 variable-tube probe must be an internal face")
                fixed = D(face)/native["cells"]
                departures = [flow(fixed,-direction*tau*f) for f in (slower,nominal,faster)]
                margin = min(d-abs(x-c) for x in departures for _,c,d in profiles)
                flux = [sum(w*(primitive(fixed,c,d)-primitive(x,c,d))
                            for w,c,d in profiles) for x in departures]
                shift = min(abs(flux[0]-flux[1]),abs(flux[2]-flux[1]))
                if margin < margin_limit or shift <= limit:
                    raise ValueError(f"B7 native face {model}/{polarity}/{branch}/{bin_index} lacks sensitivity")
                rows.append({"branch":branch,"bin":bin_index,"face":face,
                             "minimum_backtrace_margin_over_l":str(margin),
                             "minimum_analytic_speed_shift_magnetic_j":str(shift)})
            tables[model][str(polarity)] = rows
    return tables


def make_receipt(data):
    """Evaluate pulse characteristics, mirror controls and centered projection."""
    if data["schema"] != 2:
        raise ValueError("unsupported B7 fixture schema")
    geometry, grid, pulse, native = (data[key] for key in ("geometry", "legacy_grid", "pulse", "native"))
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
        native_tau = (D(geometry["alfven_speed_at_inner_face_m_per_s"])*native["varying_host_steps"]*
                      D(native["varying_host_step_s"])/D(geometry["length_m"]))
        return {
            "schema": 2,
            "fixture_sha256": sha256(FIXTURE.read_bytes()).hexdigest(),
            "generator_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "pulse_oracles": probes,
            "native_face_probes": native_face_probes(native,beta,native_tau),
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
