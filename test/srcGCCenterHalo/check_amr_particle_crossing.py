#!/usr/bin/env python3
"""Score linked production particle transit from prescribed-field records."""

import argparse
import cmath
import json
import math
from pathlib import Path


CASES = ("straight", "gyro-base", "gyro-half")
LAYOUTS = (1, 4)
MESHES = ("uniform", "mixed")
TOL = 1e-12


class TestFailure(Exception):
    """The requested run completed, but a declared invariant did not hold."""


def require(value, message):
    if not value:
        raise TestFailure(message)


def case_setup(case):
    gyro = case != "straight"
    dt = 1 / 16 if case == "gyro-half" else 1 / 8
    steps = int(2 / dt)
    if gyro:
        launches = [
            ((4 - s * 15 / 128, y, 5 / 4), (s / 4, s / 16, s / 16))
            for y in (5 / 4, 13 / 4) for s in (1, -1)
        ]
    else:
        # Enumerate all nonempty sets of coordinate planes crossed by the
        # line. The selected coordinates reach x_d=4 simultaneously.
        launches = []
        for axes in ({0}, {1}, {0, 1}, {2}, {0, 2}, {1, 2}, {0, 1, 2}):
            for s in (1, -1):
                x = tuple(4 - s * 15 / 128 if d in axes else 5 / 4 for d in range(3))
                v = tuple(s / 4 if d in axes else 0 for d in range(3))
                launches.append((x, v))
    return dt, steps, 0.5 if gyro else 0.0, launches


def component_error(observed, expected):
    return max(abs(a - b) for a, b in zip(observed, expected, strict=True))


def analytic_state(x, v, field, dt, n, *, continuum=False):
    """Independent complex-plane solution of rotation and velocity drift.

    Lapenta stores the old velocity at time -dt/2, then rotates and uses
    the new velocity for the entire drift. The discrete displacement is
    the sum of r through r**n for r=exp(-2i atan(Omega*dt/2)).
    The continuum comparison instead integrates the physical v(t) and
    samples its velocity at the same half-integer time as the marker.
    """
    t = dt * n
    if field == 0:
        return tuple(a + t * b for a, b in zip(x, v, strict=True)), v
    vp = complex(*v[:2])
    if continuum:
        advanced = vp * cmath.exp(-1j * field * (t - dt / 2))
        displacement = vp * (1 - cmath.exp(-1j * field * t)) / (1j * field)
    else:
        initial = vp * cmath.exp(1j * field * dt / 2)
        r = cmath.exp(-2j * math.atan(field * dt / 2))
        advanced = initial * r ** n
        displacement = dt * initial * r * (1 - r ** n) / (1 - r)
    return (
        (x[0] + displacement.real, x[1] + displacement.imag, x[2] + t * v[2]),
        (advanced.real, advanced.imag, v[2]),
    )


def read_case(path, mesh, ranks, case, *, local_weights=False, fine_base=8., charge_sign=1):
    dt, steps, field, launches = case_setup(case)
    species = set()
    leaves = []
    states = {}
    for rank in range(ranks):
        prefix = "negative" if charge_sign < 0 else "crossing"
        filename = path / f"{prefix}-rank-{rank:03}.txt"
        with filename.open(encoding="utf8") as file:
            tag, r, nr, mixed, run_case, hdt, ns, b, total, spec, mover, route = file.readline().split()
            if (tag, int(r), int(nr), int(mixed), run_case, float(hdt), int(ns), float(b),
                    int(total), mover) != ("I", rank, ranks, int(mesh == "mixed"), case,
                                           dt, steps, field, len(launches), "Lapenta2017"):
                raise ValueError(f"unexpected run configuration in {filename}")
            if route not in {"legacy", "callback", "mpi-multithread"}:
                raise ValueError(f"unrecognized mover route {route}")
            species.add(int(spec))
            for row in file:
                tag, *values = row.split()
                if tag == "L":
                    owner, *extent = values
                    h = tuple(map(float, extent))
                    require(int(owner) == rank, f"{filename} leaf belongs to another rank")
                    leaves.append((rank, h[:3], h[3:]))
                    continue
                if tag != "P":
                    raise ValueError(f"unrecognized record in {filename}")
                n, marker, owner, width, p_spec, correction, weight, q, m, *data = values
                n, marker = int(n), int(marker)
                require(0 <= n <= steps and 0 <= marker < len(launches),
                        f"{filename} unexpected step={n} or marker={marker}")
                require((n, marker) not in states, f"duplicate marker {marker} at step {n}")
                require(int(owner) == rank and int(p_spec) == int(spec),
                        f"wrong owner or species for marker {marker}, step {n}")
                x, v = tuple(map(float, data[:3])), tuple(map(float, data[3:]))
                if len(data) != 6 or not all(math.isfinite(z) for z in (*x, *v)):
                    raise ValueError(f"invalid particle coordinates in {filename}")
                width, correction, weight, q, m = map(float, (width, correction, weight, q, m))
                base = fine_base if local_weights and width == 0.5 else 2
                require(q == charge_sign and m == 1 and math.isfinite(correction) and correction > 0
                        and weight == base * correction,
                        f"wrong weight, represented charge, or mass receipt at {(n, marker)}")
                if not local_weights:
                    require(correction == 1 + marker / 16,
                            f"wrong uniform-block correction at {(n, marker)}")
                states[n, marker] = (rank, width, weight, x, v)
    require(len(species) == 1, "species index differs across ranks")
    return leaves, states


def score_case(path, mesh, ranks, case, *, local_weights=False, fine_base=8., charge_sign=1):
    dt, steps, field, launches = case_setup(case)
    leaves, states = read_case(path, mesh, ranks, case, local_weights=local_weights, fine_base=fine_base, charge_sign=charge_sign)
    require(len(states) == (steps + 1) * len(launches), "missing particle record")
    expected_block_width = 2.0 if mesh == "mixed" else 4.0
    require(len(leaves) == (15 if mesh == "mixed" else 8) and
            min(hi[0] - lo[0] for _, lo, hi in leaves) == expected_block_width
            and sum(math.prod(b - a for a, b in zip(lo, hi, strict=True)) for _, lo, hi in leaves) == 512,
            "incorrect bounded mesh volume or leaf widths")
    max_error = dict(x=0.0, v=0.0, momentum=0.0, energy=0.0)
    physical_endpoint = dict(x=0.0, v=0.0)
    transitions = []
    for marker, (x0, v0) in enumerate(launches):
        for step in range(steps + 1):
            rank, h, represented_mass, x, v = states[step, marker]
            # No B or E array enters this ownership oracle. It compares the
            # trajectory with the mesh leaf records, and separately compares
            # the found leaf width with the declared physical cube.
            local = [(own, (hi[0] - lo[0]) / 4) for own, lo, hi in leaves
                     if all(a <= p < b for a, p, b in zip(lo, x, hi, strict=True))]
            expect_h = 0.5 if mesh == "mixed" and max(x) < 4 else 1.0
            require(local == [(rank, h)] and h == expect_h,
                    f"wrong geometric leaf for marker {marker}, step {step}")
            xe, ve = analytic_state(x0, v0, field, dt, step)
            max_error["x"] = max(max_error["x"], component_error(x, xe))
            max_error["v"] = max(max_error["v"], component_error(v, ve))
            max_error["momentum"] = max(max_error["momentum"],
                                       represented_mass * component_error(v, ve))
            kinetic_change = represented_mass / 2 * (sum(z*z for z in v) - sum(z*z for z in v0))
            max_error["energy"] = max(max_error["energy"], abs(kinetic_change))
            if step:
                old_owner, old_h = states[step - 1, marker][:2]
                if old_h != h:
                    transitions.append(dict(marker=marker, step=step, origin=old_owner, destination=rank,
                                            h_before=old_h, h_after=h))
            if step == steps and field:
                xe, ve = analytic_state(x0, v0, field, dt, step, continuum=True)
                physical_endpoint["x"] = max(physical_endpoint["x"], component_error(x, xe))
                physical_endpoint["v"] = max(physical_endpoint["v"], component_error(v, ve))
    require(all(value <= TOL for value in max_error.values()), f"discrete or invariant errors {max_error}")
    if mesh == "mixed":
        require(sorted(t["marker"] for t in transitions) == list(range(len(launches))),
                "each mixed marker must cross the refinement interface exactly once")
        if ranks == 4:
            for direction in (0.5, 1.0):
                require(any(t["h_before"] == direction and t["origin"] != t["destination"]
                            for t in transitions), f"no true interrank crossing from h={direction}")
    return {
        "steps": steps, "trajectory_records": len(states), "max_errors": max_error,
        "physical_endpoint_errors": physical_endpoint, "transitions": transitions,
    }, states


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    cases = {}
    groups = {}
    reports = {}
    for mesh in MESHES:
        for ranks in LAYOUTS:
            for case in CASES:
                label = f"{mesh}-{ranks}-{case}"
                try:
                    record, cases[mesh, ranks, case] = score_case(args.campaign / label, mesh, ranks, case)
                    reports[label] = dict(status="PASS", **record)
                except TestFailure as exc:
                    reports[label] = dict(status="FAIL", reason=str(exc))
                except (OSError, ValueError) as exc:
                    reports[label] = dict(status="ERROR", reason=str(exc))
                print(label, reports[label]["status"], reports[label].get("reason", ""))
    if all(r["status"] == "PASS" for r in reports.values()):
        try:
            for case in CASES:
                baseline = cases["uniform", 1, case]
                for mesh in MESHES:
                    for ranks in LAYOUTS:
                        current = cases[mesh, ranks, case]
                        diff = max(component_error(reference[d], current[key][d])
                                   for key, reference in baseline.items() for d in (3, 4))
                        require(diff <= TOL, f"decomposition/mesh trajectory error {diff}")
                        groups[f"difference-{mesh}-{ranks}-{case}"] = diff
            for mesh in MESHES:
                for ranks in LAYOUTS:
                    base = reports[f"{mesh}-{ranks}-gyro-base"]["physical_endpoint_errors"]
                    half = reports[f"{mesh}-{ranks}-gyro-half"]["physical_endpoint_errors"]
                    ratio = {key: base[key] / half[key] for key in ("x", "v")}
                    require(all(3.5 <= r <= 4.5 for r in ratio.values()),
                            f"incorrect physical refinement ratio {ratio}")
                    groups[f"gyro-refinement-{mesh}-{ranks}"] = ratio
        except TestFailure as exc:
            groups["failed"] = str(exc)
    statuses = [r["status"] for r in reports.values()]
    verdict = ("ERROR" if "ERROR" in statuses else "FAIL" if "FAIL" in statuses
               or "failed" in groups else "PASS")
    payload = dict(verdict=verdict, counts={s: statuses.count(s) for s in ("PASS", "FAIL", "ERROR")},
                   runs=reports, comparisons=groups)
    args.output.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf8")
    print(verdict)
    return verdict != "PASS"


if __name__ == "__main__":
    raise SystemExit(main())
