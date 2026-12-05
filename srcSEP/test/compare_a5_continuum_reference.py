#!/usr/bin/env python3
"""Compare controlled orbit and chart histories with the independent A5 solver."""

import argparse
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation" / "physics"))
import a5_continuum_chronology_reference as plan


def compare_stopped_orbit(directory):
    """Verify the stopped Green-function and discrete backward solutions in SI."""
    orbit, _, _ = plan.a2_orbit()
    lo, start, hi = 0.25, 0.5, 0.75
    energy = orbit.a / 4
    # The continuum mean exit time integrates the speed measure J times
    # the absorbing Green function G(z0,z) over both sides of the start.
    # The source solver instead sums the discrete Green kernel at dual
    # nodes. Independently solve W sum_j kappa_ij(T_i-T_j) = m_i for the
    # mesh values, with T=0 at both absorbing endpoints. The (probability)
    # harmonic Dirichlet problem has P(lo)=0, P(hi)=1 and the exact scale
    # P(start)=ln(5/4)/ln(15/7). These are different observables.
    green = float(plan.exact_exit_time_fixed_w(orbit, lo, start, hi, energy))
    green_ulp = math.ldexp(1.0, math.frexp(green)[1] - sys.float_info.mant_dig)
    continuous_hit = math.log(1.25) / math.log(15/7)
    largest = 0.0
    with (directory / "r1-independent-comparison.csv").open("w", newline="") as report:
        out = csv.writer(report)
        out.writerow(("faces", "cpp_exit_s", "backward_exit_s", "green_exit_s",
                      "cpp_minus_backward_s", "allowance_s", "cpp_hit", "scale_hit"))
        for faces in (8, 16, 32, 64, 128, 256, 512):
            with (directory / f"r1-{faces}.csv").open() as source:
                rows = list(csv.DictReader(source))
            if [r["quantity"] for r in rows] != ["hit_probability", "mean_exit_s"]:
                raise ValueError(f"R1 {faces}: missing, duplicated or out-of-order quantity")
            if any(float(r["delta"]) != (hi-lo)/faces for r in rows):
                raise ValueError(f"R1 {faces}: wrong pitch mesh")
            nodes = [lo + i * (hi-lo)/faces for i in range(faces + 1)]
            mesh_exit = plan.fv_exit_time(orbit, nodes, energy)[faces//2]
            mesh_hit = plan.fv_hit_probability(orbit, nodes)[faces//2]
            cpp_hit, cpp_exit = (float(r["cpp"]) for r in rows)
            # The binary64 backward solve is a diffusive Dirichlet system
            # with conditioning O(faces^2). The FWE24 bound on the physical
            # exit error is separate, and is checked by the C++ convergence
            # test. This comparison diagnoses the solver at the identical h.
            exit_allowance = green_ulp * faces**2
            hit_allowance = 1e-13 * continuous_hit
            diff = cpp_exit - mesh_exit
            if not (abs(float(rows[1]["reference"]) - green) <= green_ulp
                    and abs(cpp_hit - continuous_hit) <= hit_allowance
                    and abs(cpp_hit - mesh_hit) <= hit_allowance
                    and abs(diff) <= exit_allowance):
                raise ValueError(f"R1 {faces}: stopped-orbit comparison failed")
            out.writerow((faces, cpp_exit, mesh_exit, green, diff, exit_allowance, cpp_hit, mesh_hit))
            largest = max(largest, abs(diff))
    print(f"R1 independent stopped-orbit comparison PASS; 7 meshes, "
          f"largest difference {largest:.5g} s, continuum exit {green:.15g} s")


def compare_shared_orbits(directory, meshes=(16, 32)):
    # Time is measured in multiples of the original W1 holding time, fixed
    # across both meshes and in E1. Use the independent Radau discretization
    # on exactly the reported mesh so the discrepancy measures integration
    # and implementation error without mixing in spatial truncation.
    orbit, _, k_star = plan.a2_orbit()
    hold = (1/32)**2 / (2 * orbit.a/8 * orbit.d(0.5))
    cuts = (5, 20, 80)
    reference_times = [cut * hold for cut in cuts]
    fixtures = (("w1", [], [7.0], [orbit.a/8]),
              ("e1", [0.625], [6.4, 0.6], [orbit.a/8, orbit.a/16]))
    largest = 0.0
    count = 0
    with (directory / "shared-orbit-comparison.csv").open("w", newline="") as report:
        out = csv.writer(report)
        out.writerow(("fixture", "faces", "cut", "quantity", "cpp", "radau", "difference", "bound"))
        for name, edges, widths, initial in fixtures:
            bins = plan.OneBranchBins(orbit, edges, [width * k_star for width in widths])
            for faces in meshes:
                with (directory / f"{name}-{faces}.csv").open() as source:
                    rows = list(csv.DictReader(source))
                if [int(row["cut"]) for row in rows] != list(cuts):
                    raise ValueError(f"{name} {faces}: incorrect cut times")
                result = plan.mean_field_run(plan.build_fv_mf, bins, 0.25, 0.75, 0.5,
                                             0.5/faces, initial, reference_times)
                for row, cut, ref in zip(rows, cuts, result):
                    waves, stopped, _, _ = ref
                    expected = {"stopped": stopped}
                    expected.update({f"omega{i}": 32 * w/orbit.a for i, w in enumerate(waves)})
                    if not math.isclose(float(row["seconds"]), cut * hold, rel_tol=1e-14):
                        raise ValueError(f"{name} {faces}: physical time mismatch")
                    for quantity, physical_value in expected.items():
                        actual = float(row[quantity])
                        diff = actual - physical_value
                        # Development readback: 100 times the solvers' 1e-11
                        # relative local target, in normalized wave units or
                        # probability. A5.9 derives the scored allowances.
                        scale = max(abs(physical_value), 1.0)
                        bound = 1e-9 * scale
                        out.writerow((name, faces, cut, quantity, actual, physical_value, diff, bound))
                        if not math.isfinite(diff) or abs(diff) > bound:
                            raise ValueError(f"{name} {faces} cut {cut}: {quantity} difference {diff}")
                        largest = max(largest, abs(diff) / scale)
                        count += 1
    print(f"Shared orbit independent comparison PASS; {count} quantities, largest scaled error {largest:.4g}")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--shared-orbits", action="store_true", help="compare W1 and E1 evolving-bin histories")
    parser.add_argument("--orbit-faces", type=int, choices=(16, 32, 64, 128, 256, 512),
                        help="compare the fine-grid orbit campaign at this single resolution")
    args = parser.parse_args()
    if args.orbit_faces:
        if args.shared_orbits:
            parser.error("choose the bounded stopped/shared check or one campaign resolution")
        return compare_shared_orbits(args.directory, (args.orbit_faces,))
    if args.shared_orbits:
        compare_stopped_orbit(args.directory)
        return compare_shared_orbits(args.directory)
    fixture = plan.f2_setup()
    reference = plan.section_s5b(fixture["k_lo"], fixture["k_hi"], fixture["w_bins"],
                                 plan.S5_SIG0, fixture["t_end"])
    fields = (("plus_ratio", "W+/W+0"), ("minus_ratio", "W-/W-0"),
              ("delta_var_j2", "DeltaVar(E)"))
    largest = 0.0
    failed = False
    for side, delta in zip((81, 161, 321), plan.S5_DELTAS):
        with (args.directory / f"f2-{side}.csv").open() as source:
            rows = list(csv.DictReader(source))
        if [row["time"] for row in rows] != ["T", "2T"]:
            raise ValueError(f"F2 {side}: expected T and 2T")
        with (args.directory / f"f2-{side}-comparison.csv").open("x", newline="") as report:
            out = csv.writer(report)
            out.writerow(("delta", "time", "quantity", "cpp", "python", "difference", "development_bound"))
            for row in rows:
                if not math.isclose(float(row["delta"]), delta, rel_tol=1e-15):
                    raise ValueError(f"F2 {side}: mesh spacing mismatch")
                for field, quantity in fields:
                    key = quantity, row["time"]
                    value = float(row[field])
                    expected = reference["cont"][key] + reference["err"][key][delta]
                    difference = value - expected
                    # For development, require agreement within 1% of the
                    # finest resolved mesh correction. A5.9 independently
                    # estimates the solver error for the formal allowance.
                    bound = abs(reference["err"][key][plan.S5_DELTAS[-1]]) / 100
                    failed |= not math.isfinite(value) or abs(difference) > bound
                    largest = max(largest, abs(difference) / abs(expected))
                    out.writerow((delta, row["time"], quantity, value, expected, difference, bound))
    print(f"F2 independent mesh comparison {'FAIL' if failed else 'PASS'}; "
          f"largest relative difference {largest:.6g}")
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
