#!/usr/bin/env python3
"""Replay typed GC deposit or transport-predictor failures from the saved field levels."""
import argparse
import itertools
from pathlib import Path
import re

import numpy as np

from application_screen import sha, write_json


def reconstruct(path, shape, ranks, *, previous_b=False):
    magnetic = np.full((*shape, 3), np.nan)
    time_and_layout = None
    sources = {}
    for rank in range(ranks):
        name = path / f"application-terminal-{rank}.dat"
        sources[name.name] = sha(name)
        with name.open() as stream:
            label, step, actual_rank, *offsets = stream.readline().split()
            layout = [int(step), *map(int, offsets)]
            if label != "APP_TERMINAL" or int(actual_rank) != rank or len(layout) != 6:
                raise ValueError(f"invalid terminal header in {name}")
            if time_and_layout is not None and layout != time_and_layout:
                raise ValueError("terminal witnesses disagree on time level or field offsets")
            time_and_layout = layout
            for words in map(str.split, stream):
                xyz = tuple(map(int, words[:3]))
                if (len(words) != 18 or any(not 0 <= x < n for x, n in zip(xyz, shape))
                        or np.isfinite(magnetic[xyz]).any()):
                    raise ValueError(f"invalid or duplicate terminal index {xyz}")
                # E^{n+1}, E_theta, B^{n+1}, B^n, E^n deposit snapshot.
                values = np.array([float.fromhex(x) for x in words[3:]])
                if not np.all(np.isfinite(values)):
                    raise ValueError(f"nonfinite terminal fields at {xyz}")
                magnetic[xyz] = values[9:12] if previous_b else values[6:9]
    if not np.all(np.isfinite(magnetic)):
        raise ValueError("terminal witnesses do not cover the canonical periodic grid")
    return time_and_layout, magnetic, sources


def gather(magnetic, x, h):
    """Differentiate the analytic tensor-product cardinal quadratic spline."""
    origin = np.floor(x/h).astype(int)
    shape = np.array(magnetic.shape[:3])
    field, gradient = np.zeros(3), np.zeros((3, 3))
    for offset in itertools.product((-1, 0, 1), repeat=3):
        centre = origin + offset
        distance = x/h - centre - .5
        absolute = np.abs(distance)
        weight = np.where(absolute <= .5, .75-distance**2, .5*(1.5-absolute)**2)
        derivative = np.where(absolute <= .5, -2*distance, -np.sign(distance)*(1.5-absolute))/h
        b = magnetic[tuple(centre % shape)]
        field += np.prod(weight)*b
        for d in range(3):
            gradient[d] += derivative[d]*weight[(d+1)%3]*weight[(d+2)%3]*b
    return field, gradient


def combined_filter(field):
    """Apply the canonical periodic F to the raw centre-level witness."""
    def smooth(values):
        for axis in range(3):
            values = (np.roll(values, -1, axis) + 2*values + np.roll(values, 1, axis))/4
        return values

    once = smooth(field)
    return 2*once-smooth(once)


def replay_predictor(path):
    """Use B^n at X* and v_parallel^(n+1), as the transport predictor does.

    The terminal dump is written after Faraday rotates the buffers. Its
    fourth vector is the old integer-time B; the following particle deposit
    would use the third vector instead. A full-periodic gather acts on F B^n.
    The six decimal places in the guard's %e velocity limit the precision
    of the recovered Jacobian. Bound that rounding when deciding its sign.
    """
    log = (path/"stdout.log").read_text()
    lines = log.splitlines()
    setup = next(line.split()[1:] for line in lines if line.startswith("APP_SETUP "))
    shape, ranks, h = tuple(map(int, setup[:3])), int(setup[4]), float(setup[5])
    charge, mass = float(setup[10]), float(setup[12])  # electron, in fixture units
    last = max(int(line.split()[1]) for line in lines if line.startswith("APP_STATE "))
    layout, magnetic, sources = reconstruct(path, shape, ranks, previous_b=True)
    if layout[0] != last+1:
        raise ValueError("predictor and terminal field witness do not belong to the same step")
    arms = [line.split()[-1] for line in lines if line.startswith("APP_CLOSURE_FILTER ")]
    if arms == ["combined"]:
        magnetic = combined_filter(magnetic)
    elif arms:
        raise ValueError(f"unsupported magnetic gather in predictor replay: {arms}")

    number = r"([-+.\deE]+)"
    vector = ",".join([number]*3)
    pattern = (r"X\*=\("+vector+r"\): v_par\^\{n\+1\}="+number+r" mu="+number+
               r" q="+number+r" m="+number+r".*?B\(X\*\)=\("+vector+r"\)")
    failures = []
    lines.extend((path/"stderr.log").read_text().splitlines())
    for line in dict.fromkeys(lines):
        if "transport predictor, status=NonPositiveBstarPar" not in line:
            continue
        match = re.search(pattern, line)
        if match is None:
            raise ValueError("incomplete transport-predictor failure record")
        values = np.asarray(match.groups(), float)
        x, vpar = values[:3], values[3]
        if not np.allclose(values[5:7], [charge, mass], rtol=5.1e-7, atol=0):
            raise ValueError("predictor particle does not match fixture electron mass and charge")
        field, grad = gather(magnetic, x, h)
        magnitude = np.linalg.norm(field)
        curl = np.array([grad[1,2]-grad[2,1], grad[2,0]-grad[0,2], grad[0,1]-grad[1,0]])
        torsion = field @ curl / magnitude**2
        coefficient = mass*torsion/charge
        bstar = magnitude + coefficient*vpar
        velocity_rounding = 0.5*10.**(int(match.group(4).lower().split("e")[1])-6)
        upper = bstar + abs(coefficient)*velocity_rounding
        same = np.allclose(field, values[7:], rtol=5.1e-7, atol=5e-15)
        failures.append(dict(x_star=x.tolist(), v_parallel=vpar, B=field.tolist(), B_reported=values[7:].tolist(),
                             B_magnitude=magnitude, torsion=torsion, Bstar_parallel=bstar,
                             Bstar_parallel_over_B=bstar/magnitude, upper_from_velocity_rounding=upper,
                             reproduced=bool(same and upper<=0)))
    return dict(case=path.name, terminal_step=layout[0], last_completed_step=last, source_sha256=sources,
                filter="combined" if arms else "off", failures=failures,
                status=("PASS" if all(f["reproduced"] for f in failures) else "FAIL") if failures else "SKIPPED")


def replay(path):
    log = (path/"stdout.log").read_text()
    setup = next(line.split() for line in log.splitlines() if line.startswith("APP_SETUP "))
    shape = tuple(map(int, setup[1:4]))
    h, ranks = float(setup[6]), int(setup[5])
    layout, magnetic, sources = reconstruct(path, shape, ranks)
    filtered = "APP_CLOSURE_FILTER combined" in log.splitlines()
    if filtered:
        magnetic = combined_filter(magnetic)
    last_completed = max(int(line.split()[1]) for line in log.splitlines() if line.startswith("APP_STATE "))
    if layout[0] != last_completed + 1:
        raise ValueError("terminal record is not the field advance immediately following the last state")
    lines = (log + "\n" + (path/"stderr.log").read_text()).splitlines()
    details = {}
    for line in lines:
        if not line.startswith("SW1_GC_DEPOSIT_FAILURE "):
            continue
        _, rank, generation, b_offset, e_offset, *hex_values = line.split()
        if int(generation) != layout[0] or [int(b_offset), int(e_offset)] != [layout[3], layout[5]]:
            raise ValueError("failure witness has a different deposit generation or field offset")
        values = np.asarray([float.fromhex(value) for value in hex_values])
        if len(values) != 18 or not np.all(np.isfinite(values)):
            raise ValueError("invalid full-precision deposit failure witness")
        details[tuple(values[:3])] = (int(rank), values[3:])
    have_details = bool(details)
    f = r"([+-]?[0-9.]+(?:[eE][+-]?[0-9]+)?)"
    xyz = ",".join([f]*3)
    pattern = (r"implicit GC response failed: status=3 \(NonPositiveBstarPar\).*? x=\(" + xyz
               + r"\).*? B=\(" + xyz + r"\).*? v_par=" + f + ", mu=" + f + ", q=" + f + ", m=" + f)
    results = []
    for line in dict.fromkeys(lines):
        match = re.search(pattern, line)
        if match is None:
            continue
        values = np.asarray(match.groups(), float)
        x, reported = values[:3], values[3:6]
        vpar, mu, q, mass = values[6:]
        b, grad = gather(magnetic, x, h)
        magnitude = np.linalg.norm(b)
        curl = np.array([grad[1, 2]-grad[2, 1], grad[2, 0]-grad[0, 2], grad[0, 1]-grad[1, 0]])
        # For b = B/|B|, b·curl b = (B·curl B)/|B|². In NORM c=1,
        # B*_parallel/|B| = 1 + m v_parallel (b·curl b)/(q |B|).
        torsion = b @ curl/magnitude**2
        ratio = 1 + mass*vpar*torsion/(q*magnitude)
        same_field = bool(np.allclose(b, reported, rtol=5.1e-7, atol=5e-15))
        diagnostic = {}
        if have_details:
            if tuple(x) not in details:
                raise ValueError("no full-precision deposit witness for reported marker")
            rank, precise = details.pop(tuple(x))
            # Prefer the full-precision velocity when evaluating a ratio
            # near zero. The legacy printed v_parallel has six decimals.
            ratio = 1 + mass*precise[12]*torsion/(q*magnitude)
            roundoff = 512*np.finfo(float).eps
            same_field = same_field and bool(
                np.allclose(b, precise[:3], rtol=roundoff, atol=roundoff*magnitude))
            same_gradient = bool(np.allclose(grad, precise[3:12].reshape(3, 3),
                                             rtol=roundoff, atol=roundoff*magnitude/h))
            diagnostic = {"rank": rank, "same_gradient": same_gradient, "production_torsion": precise[13],
                          "production_ratio": precise[14],
                          "same_geometry": bool(np.allclose([torsion, ratio], precise[13:],
                                                            rtol=roundoff, atol=roundoff))}
        results.append(dict(position=x.tolist(), v_parallel=vpar, mu=mu, charge=q, mass=mass,
                            B=b.tolist(), B_reported=reported.tolist(), gradient=grad.tolist(),
                            torsion=torsion, Bstar_parallel_over_B=ratio,
                            same_field=same_field, **diagnostic,
                            reproduced=bool(same_field and ratio <= 0 and
                                            all(diagnostic.get(check, True)
                                                for check in ("same_gradient", "same_geometry")))))
    if details:
        raise ValueError("unmatched full-precision deposit failure records")
    return {"case": path.name, "terminal_step": layout[0], "field_offsets": layout[1:],
            "last_completed_step": last_completed, "filter": "combined" if filtered else "off",
            "source_sha256": sources, "failures": results,
            "status": ("PASS" if results and all(r["reproduced"] for r in results)
                       else "FAIL" if results else "SKIPPED")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", type=Path, nargs="+")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--predictor", action="store_true", help="replay a transport predictor with the previous B buffer")
    args = parser.parse_args()
    result = []
    for case in args.cases:
        try:
            result.append(replay_predictor(case) if args.predictor else replay(case))
        except (OSError, ValueError, StopIteration) as error:
            result.append({"case": case.name, "status": "ERROR", "detail": str(error)})
    write_json(args.out, result)
    return int(any(r["status"] in ("FAIL", "ERROR") for r in result))


if __name__ == "__main__":
    raise SystemExit(main())
