#!/usr/bin/env python3
"""Compare F2 mesh outputs with the independent A5 Python discretization."""

import argparse
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation" / "physics"))
import a5_continuum_chronology_reference as plan


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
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
