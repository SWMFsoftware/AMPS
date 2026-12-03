"""Development checks for the signed GCV-12 launch transient and solved current."""

import argparse
from itertools import product
import json
import math
from pathlib import Path

from slab_profiles import profile_indices, read_profile, reference


def launch_comparison(archived, staggered, window=None, windows_file="windows.input"):
    parameters = (archived/"slab-eq.input").read_text()
    if (staggered/"slab-eq.input").read_text() != parameters:
        raise ValueError("the launch pair must have identical fields and timesteps")
    steps = int(parameters.split()[1])
    previous, setup = read_profile(archived, window, windows_file)
    corrected, _ = read_profile(staggered, window, windows_file)
    first, last = profile_indices(archived, steps, window, windows_file)
    if (first, last) != profile_indices(staggered, steps, window, windows_file):
        raise ValueError("different averaging indices in launch pair")

    # The archived orbit centre is displaced by -dt*v^0/2. Its
    # leading effect in a locally uniform B is the signed coefficient
    # s*cos(psi/2)*R^(n+1/2)*xhat multiplying the equilibrium Jy.
    omega_dt = float(setup[2]/steps)
    s = -omega_dt/2
    psi = 2*math.atan(s)
    gain = s*math.cos(psi/2)/(last-first)
    predicted = [
        gain*math.fsum(math.cos((n+0.5)*psi) for n in range(first, last)),
        -gain*math.fsum(math.sin((n+0.5)*psi) for n in range(first, last)),
    ]
    jref, bref = reference(setup[0])
    jnorm = math.fsum(j*j for j in jref)
    scales = [max(map(abs, jref))]*2 + [max(bref)-min(bref)]
    old_projection = [math.fsum(row[d]*j for row, j in zip(previous, jref))/jnorm for d in range(2)]
    new_projection = [math.fsum(row[d]*j for row, j in zip(corrected, jref))/jnorm for d in range(2)]
    observed = [a-b for a, b in zip(old_projection, new_projection)]
    return {
        "scope": "signed launch-offset pilot; leading locally uniform-field model",
        "omega_dt": omega_dt,
        "transition_interval": [first, last],
        "duration_times_omega": (last-first)*omega_dt,
        "component_order": ["radial_current", "tangential_current", "magnetic_ripple"],
        "predicted_old_minus_staggered_current_projection": predicted,
        "observed_old_minus_staggered_current_projection": observed,
        "old_current_projection": old_projection,
        "staggered_current_projection": new_projection,
        "observed_old_minus_staggered_profile_difference": [
            max(abs(a[d]-b[d]) for a, b in zip(previous, corrected))/scale
            for d, scale in enumerate(scales)
        ],
    }


def solved_current(path):
    """Reconstruct the push current using independent CIC and binary64 sums."""
    with path.open() as stream:
        if stream.readline().strip() != "# GCV12_ORBIT_AUDIT 1":
            raise ValueError("unrecognized orbit audit format")
        tag, *geometry, h, length, expected_count = stream.readline().split()
        if tag != "U" or len(geometry) != 3:
            raise ValueError("missing orbit audit geometry")
        nx, ny, nz = (int(d) for d in geometry)
        h, conversion = float.fromhex(h), float.fromhex(length)
        volume = (h*conversion)**3
        corner_count = nx*ny*nz
        current = [None]*corner_count
        contributions = [[[], []] for _ in current]
        key = None
        count = 0
        offsets = tuple(product((0, 1), repeat=3))
        for line in stream:
            tag, event, *values = line.split()
            if key is None:
                key = int(event)
            if key == 0 or int(event) != key:
                raise ValueError("unpaired solved current and marker deposit keys")
            if tag == "J":
                corner, jx, jy = values
                corner = int(corner)
                if not 0 <= corner < corner_count or current[corner] is not None:
                    raise ValueError("invalid or duplicate owner corner")
                current[corner] = float.fromhex(jx), float.fromhex(jy)
            elif tag == "P":
                x, y, z, charge, weight, vx, vy, _ = map(float.fromhex, values[1:])
                pos = [v/h for v in (x, y, z)]
                cell = [math.floor(v) for v in pos]
                frac = [v-i for v, i in zip(pos, cell)]
                # J_{p,c} = (q_G w_p/V_G) S_c(x^{n+1/2}) vbar_G.
                coefficient = charge*weight*conversion/volume
                for ox, oy, oz in offsets:
                    stencil = math.prod(f if o else 1-f for o, f in zip((ox, oy, oz), frac))
                    corner = (cell[0]+ox) % nx + nx*((cell[1]+oy) % ny + ny*((cell[2]+oz) % nz))
                    contributions[corner][0].append(coefficient*stencil*vx)
                    contributions[corner][1].append(coefficient*stencil*vy)
                count += 1
            else:
                raise ValueError("unknown orbit audit record")
    if count != int(expected_count) or any(row is None for row in current):
        raise ValueError("incomplete orbit audit")

    difference = [0.0, 0.0]
    absolute = [0.0, 0.0]
    for solved, terms in zip(current, contributions):
        for d in range(2):
            difference[d] = max(difference[d], abs(solved[d]-math.fsum(terms[d])))
            absolute[d] = max(absolute[d], math.fsum(map(abs, terms[d])))
    scale = max(abs(row[1]) for row in current)
    related = [v/scale for v in difference] if scale > 0 else None
    return {
        "scope": "first solved transition, full-orbit push current consistency",
        "deposit_key": key,
        "owner_corners": corner_count,
        "markers": count,
        "max_abs_Jx_Jy_difference": difference,
        "max_abs_Jx_Jy_contribution_sum": absolute,
        "peak_solved_Jy": scale,
        "max_Jx_Jy_difference_over_peak_Jy": related,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    launch = commands.add_parser("launch")
    launch.add_argument("archived", type=Path)
    launch.add_argument("staggered", type=Path)
    launch.add_argument("--window")
    launch.add_argument("--windows-file", default="windows.input")
    current = commands.add_parser("current")
    current.add_argument("records", type=Path)
    args = parser.parse_args()
    if args.command == "launch":
        result = launch_comparison(args.archived, args.staggered, args.window, args.windows_file)
    else:
        result = solved_current(args.records)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
