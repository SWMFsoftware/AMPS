#!/usr/bin/env python3
"""Report the slab profile pilot and its time-step or phase sensitivity."""

import argparse
from decimal import Decimal
import json
import math
from pathlib import Path

from slab_eq_plan import AMPLITUDE, CELLS


def profile_indices(directory, steps, window=None, windows_file="windows.input"):
    if window is None:
        return 9*steps//10, steps
    windows = {}
    for line in (directory/windows_file).read_text().splitlines():
        if not line.strip():
            continue
        name, first, last = line.split()
        first, last = int(first), int(last)
        if name in windows or not 0 <= first < last <= steps:
            raise ValueError("invalid or duplicate diagnostic profile window")
        windows[name] = first, last
    if window not in windows:
        raise ValueError("requested diagnostic profile window was not declared")
    return windows[window]


def read_profile(directory, window=None, windows_file="windows.input", cells=CELLS):
    parameters = (directory/"slab-eq.input").read_text().split()
    beta, count = Decimal(parameters[0]), int(parameters[1])
    omega_dt, seed_amplitude = map(Decimal, parameters[2+cells:4+cells])
    rho_over_h = Decimal(parameters[4+cells]) if len(parameters)>4+cells else Decimal(1)/64
    name = "slab-profile.dat" if window is None else f"slab-profile-{window}.dat"
    first, last = profile_indices(directory, count, window, windows_file)
    with (directory/name).open() as data:
        header = data.readline().split()
        if header[:4] != ["#", str(last-first), "solved", "samples,"]:
            raise ValueError("unexpected number of solved samples in the declared window")
        rows = []
        for index, line in enumerate(data):
            key, *values = line.split()
            row = tuple(map(float,values))
            if int(key)!=index or len(row)!=3 or not all(map(math.isfinite,row)):
                raise ValueError("invalid current or magnetic profile row")
            rows.append(row)
    if len(rows)!=cells or (directory/"exit_code").read_text().strip()!="0":
        raise ValueError("incomplete linked slab profile")
    return rows, (beta, rho_over_h, count*omega_dt, seed_amplitude)


def reference(beta, cells=CELLS):
    # B is sampled at x=(i+1/2)h, J_y at x=ih. Return the fractional
    # ripple directly, avoiding subtraction of two nearly equal fields.
    k = 2*math.pi/cells
    wave = float(beta)*AMPLITUDE
    centre = [wave*math.cos(k*(i+0.5)) for i in range(cells)]
    ripple = [-v/(1+math.sqrt(1-v)) for v in centre]
    current = [-wave*k*math.sin(k*i)/(2*math.sqrt(1-wave*math.cos(k*i))) for i in range(cells)]
    return current, ripple


def score(directory, compare, cells=CELLS):
    profiles, setup = read_profile(directory, cells=cells)
    _, jy, bz = zip(*profiles)
    expected_j, expected_b = reference(setup[0], cells)
    j_peak, b_range = max(map(abs,expected_j)), max(expected_b)-min(expected_b)
    result = {
        "scope": "linked profile pilot over the final tenth",
        "beta": str(setup[0]),
        "rho_over_h": str(setup[1]),
        "duration_times_reference_electron_cyclotron_frequency": str(setup[2]),
        "e_J": max(abs(a-b) for a,b in zip(jy,expected_j))/j_peak,
        "e_B": max(abs(a-b) for a,b in zip(bz,expected_b))/b_range,
        "radial_current_over_peak": max(abs(row[0]) for row in profiles)/j_peak,
    }
    if compare:
        other, other_setup = read_profile(compare, cells=cells)
        if other_setup!=setup:
            raise ValueError("compared profiles must span the same physical setup and duration")
        result.update(
            current_difference_over_peak=max(abs(a[1]-b[1]) for a,b in zip(profiles,other))/j_peak,
            radial_difference_over_peak=max(abs(a[0]-b[0]) for a,b in zip(profiles,other))/j_peak,
            ripple_difference_over_range=max(abs(a[2]-b[2]) for a,b in zip(profiles,other))/b_range,
        )
    return result


def null_profile_drift(directory, plan, window):
    """Measure the change of the solved profiles from the discrete load."""
    cells = plan["cells_x"]
    rows, setup = read_profile(directory, window, cells=cells)
    with (directory/"stdout.log").open() as log:
        if setup[3] != 0 or any(line.startswith("SLAB_EQ_ORBIT_J ") for line in log):
            raise ValueError("the discrete null comparison requires an unseeded GC run")
    parameters = (directory/"slab-eq.input").read_text().split()
    centre_field = list(map(float, parameters[2:2+cells]))
    if (cells not in (CELLS, 2*CELLS) or plan["pressure_modulation"] != AMPLITUDE or
            float(setup[0]) != plan["beta_perpendicular"] or centre_field != plan["centre_field"] or
            len(plan["four_pi_current_over_c"]) != cells):
        raise ValueError("the null-evolution reference must describe the exact loaded slab")
    _, jy, bz = zip(*rows)
    expected_j, expected_b = reference(setup[0], cells)
    j_peak, b_range = max(map(abs, expected_j)), max(expected_b)-min(expected_b)
    first, last = profile_indices(directory, int(parameters[1]), window)
    # The planner's fields are B/B_ref at centres and 4*pi*h*J/(c B_ref)
    # at corners. The linked profile stores the B ripple directly, so
    # remove the same constant unit field from the planner's centres.
    return {
        "scope": "linked null-evolution drift from the discrete initial slab",
        "transition_window": [first, last],
        "current_drift_from_discrete_plan_over_peak": max(
            abs(a-b) for a, b in zip(jy, plan["four_pi_current_over_c"]))/j_peak,
        "magnetic_drift_from_discrete_plan_over_ripple": max(
            abs(a-(b-1)) for a, b in zip(bz, centre_field))/b_range,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    target = parser.add_mutually_exclusive_group()
    target.add_argument("--compare", type=Path)
    target.add_argument("--initial-plan", type=Path, help="compare a linked null run with its discrete load")
    parser.add_argument("--window", help="named null-evolution diagnostic window (default final tenth)")
    parser.add_argument("--cells-x", type=int, choices=(CELLS, 2*CELLS),
                        help="axial cells for analytic scoring (default 64 or the initial plan's mesh)")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.window and not args.initial_plan:
        parser.error("--window requires --initial-plan")
    if args.initial_plan:
        plan = json.loads(args.initial_plan.read_text())
        if args.cells_x is not None and args.cells_x != plan["cells_x"]:
            parser.error("--cells-x must agree with the initial plan")
        result = null_profile_drift(args.directory, plan, args.window)
    else:
        result = score(args.directory,args.compare,args.cells_x or CELLS)
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
