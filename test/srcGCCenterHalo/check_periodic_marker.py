#!/usr/bin/env python3
"""Supporting B-1 periodic S2 marker-path integrity and independent R1 replay."""

from collections import defaultdict
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np


F = np.longdouble
U = F(np.finfo(float).eps)/2
SIDE = 8
CELLS = tuple(product(range(SIDE), repeat=3))
VERTICES = tuple(product(range(2), repeat=3))
WAVE = np.array([0, 1, 2, 3, 4, 3, 2, 1])


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def match(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def numbers(tokens):
    value = np.array([float.fromhex(token) for token in tokens], dtype=F)
    require(np.all(np.isfinite(value)), "non-finite trace value")
    return value


def norm(x):
    return np.sqrt(np.sum(x*x))


def gamma(count):
    return count*U/(1-count*U)


def wraps(index):
    return tuple(i % SIDE for i in index)


def read(directory):
    files = sorted(directory.glob("center-production-rank-*.txt"))
    ranks = len(files)
    require(ranks in (1, 4), "test requires one or four rank traces")
    fields = defaultdict(dict)
    pushes, deposits, samples = defaultdict(list), defaultdict(list), defaultdict(list)
    copies, leaves = defaultdict(list), defaultdict(dict)
    headers = []
    for rank, path in enumerate(files):
        lines = path.read_text().splitlines()
        require(lines[0].split()[:4] == ["I", str(rank), str(ranks), "1"], "bad driver header")
        require(lines[-1] == "END", "incomplete linked run")
        for line in lines[1:-1]:
            tag, *a = line.split()
            if tag == "T":
                headers.append(a)
            elif tag == "L":
                owner, *origin = map(int, a)
                leaves[rank][tuple(origin)] = owner
            elif tag == "F":
                step, generation, *cell = map(int, a[:5])
                corner = tuple(cell)
                require(corner not in fields[step], "duplicate owner field record")
                fields[step][corner] = (rank, generation, numbers(a[5:]).reshape(5, 3))
            elif tag == "P":
                pushes[int(a[0])].append((rank, int(a[1]), int(a[2]), numbers(a[3:])))
            elif tag == "D":
                deposits[int(a[0])].append((rank, int(a[1]), int(a[2]), numbers(a[3:])))
            elif tag == "S":
                step, predictor, owner, i, j, k, polarization = map(int, a[:7])
                samples[step, predictor].append((rank, owner, (i, j, k), polarization, numbers(a[7:])))
            elif tag == "C":
                step, predictor, *cell = map(int, a[:5])
                copies[step, predictor].append((rank, tuple(cell), numbers(a[5:])))
            else:
                raise ValueError(f"unknown marker trace record {tag}")
    require(len(headers) == ranks and all(h == headers[0] for h in headers), "inconsistent inputs")
    require(set(fields) == {0, 1} and all(set(f) == set(CELLS) for f in fields.values()), "missing physical fields")
    name, polarization, *params = headers[0]
    return ranks, name, int(polarization), numbers(params), fields, pushes, deposits, samples, copies, leaves


def interpolation(x, quadratic):
    base = np.floor(x).astype(int)
    frac = x-base
    if not quadratic:
        for offset in VERTICES:
            yield tuple(base+offset), np.prod([frac[d] if v else 1-frac[d] for d, v in enumerate(offset)]), None
        return
    # For u=(X/h)-i in [0,1), the three centred S2 sites have raw
    # indices i-1,i,i+1. This evaluator uses only canonical owner data.
    values = np.stack(((1-frac)**2/2, (1+2*frac-2*frac**2)/2, frac**2/2), axis=1)
    slopes = np.stack((frac-1, 1-2*frac, frac), axis=1)
    for offset in product(range(3), repeat=3):
        pieces = values[np.arange(3), offset]
        gradient = np.array([slopes[d, offset[d]]*np.prod(np.delete(pieces, d)) for d in range(3)], dtype=F)
        yield tuple(base+offset-1), np.prod(pieces), gradient


def gather(x, grid, quadratic):
    values = []
    for cell, weight, derivative in interpolation(x, quadratic):
        coefs = np.append(weight, derivative) if quadratic else np.array([weight])
        values.append(coefs[:, None]*grid[wraps(cell)][None, :])
    return np.sum(values, axis=0), np.sum(np.abs(values), axis=0)


def response(b, gradient, en, e, rate, v, mu, q, mass, dt, pol):
    mag = norm(b)
    unit = b/mag
    grad_abs = gradient@unit
    deriv = (gradient-grad_abs[:, None]*unit)/mag
    curl = np.array([deriv[1, 2]-deriv[2, 1], deriv[2, 0]-deriv[0, 2], deriv[0, 1]-deriv[1, 0]])
    bstar = b+(mass*v/q)*curl
    denom = unit@bstar
    require(denom > 0, "independent response encountered a nonpositive parallel field")
    direction = bstar/denom
    effective_e = e-(mu/q)*grad_abs-(mass*v/q)*rate
    parallel_mid = v+dt/2*(q/mass)*(direction@effective_e)
    polarization = np.zeros(3, dtype=F)
    if pol:
        difference = e-en
        polarization = (2*mass/(q*mag**2*dt))*(difference-unit*(unit@difference))
    drift = np.cross(effective_e, unit)/denom+polarization
    return parallel_mid, parallel_mid*direction+drift, v*direction+drift, direction, polarization, denom/mag


def depth(cell, owned):
    return min(max(max(lo-i, 0, i-(lo+3)) for i, lo in zip(cell, origin)) for origin in owned)


def score(directory):
    ranks, scenario, pol, param, rows, pushes, deposits, samples, copies, leaves = read(directory)
    dt, weight, mu = param
    require(dt == 64 and weight == 2**-40 and mu == 2**-25, "undeclared fixture parameters")
    require(scenario in ("face", "edge") and pol in (0, 1), "invalid scenario or polarization")
    previous = None
    faraday_error = frac_error = 0.0
    result_steps = []
    for step in (0, 1):
        owner_fields = rows[step]
        field = [{key: row[2][i] for key, row in owner_fields.items()} for i in range(5)]
        for cell in CELLS:
            i, j, k = cell
            if previous is None:
                expected_old_b = np.array([0, .00625+2**-17*WAVE[k], .0046875+2**-17*WAVE[j]], dtype=F)
                expected_old_e = np.array([2**-20*(WAVE[j]+WAVE[k]), 0, 0], dtype=F)
            else:
                expected_old_b, expected_old_e = previous[1][cell], previous[4][cell]
            match(np.array_equal(field[0][cell], expected_old_b), f"old B history mismatch at {step} {cell}")
            match(np.array_equal(field[2][cell], expected_old_e), f"saved E history mismatch at {step} {cell}")
            derivative = np.zeros((3, 3), dtype=F)
            absolute = np.zeros_like(derivative)
            for corner in VERTICES:
                coefs = (2*np.array(corner)-1)/F(4)
                contribution = coefs[:, None]*field[3][wraps(np.array(cell)+corner)][None, :]
                derivative += contribution
                absolute += abs(contribution)
            curl = np.array([derivative[1, 2]-derivative[2, 1], derivative[2, 0]-derivative[0, 2], derivative[0, 1]-derivative[1, 0]])
            error = abs(field[1][cell]-(field[0][cell]-dt*curl))
            bound = gamma(128)*(abs(field[0][cell])+dt*np.array([absolute[1, 2]+absolute[2, 1],
                absolute[2, 0]+absolute[0, 2], absolute[0, 1]+absolute[1, 0]]))
            match(np.all(error <= bound), f"Faraday update differs at {step} {cell}")
            faraday_error = max(faraday_error, float(max(error)))
        require(len(pushes[step]) == 1 and all(len(samples[step, kind]) == 1 for kind in (0, 1)), "missing actual R1 sample")
        push_rank, generation, species, p = pushes[step][0]
        q, mass, vpar, push_mu, *r = p
        x, midpoint = np.array(r[:3]), np.array(r[3:6])
        require(push_mu == mu and mass > 0 > q, "invalid same-marker or response inputs")
        if step == 0:
            require(np.array_equal(x,[1.25,3.5,0.5 if scenario == "face" else 7.5]) and
                    vpar == (5 if scenario == "face" else 6)/dt, "birth differs from the declared fixture")
        require({row[1] for row in owner_fields.values()} == {generation}, "push and field generations differ")
        used = [d for v in deposits.values() for d in v if d[1] == generation]
        require(len(used) == 1 and used[0][0] == push_rank and used[0][2] == species and
                np.array_equal(used[0][3][:3],x), "missing matching marker deposit generation")
        terminal = [d for d in deposits[step] if d[1] == generation+1]
        require(len(terminal) == 1, "absent or duplicated post-exchange marker")
        rank, _, terminal_species, particle = terminal[0]
        require(terminal_species == species and particle[7] == mu and particle[8] == weight, "migration changed marker identity or weight")
        forecasts = []
        for kind in (0, 1):
            reader, image_owner, origin, has_en, s = samples[step, kind][0]
            require(reader == push_rank and leaves[reader][origin] == image_owner and has_en == pol, "wrong sampled replica or polarization")
            px, pb, pg, pe = s[:3], s[3:6], s[6:15].reshape(3, 3), s[15:18]
            saved = s[18:21] if pol else None
            rate, move = s[-6:-3], s[-3:]
            canonical = tuple(np.floor(px).astype(int) % SIDE)
            reference = [gather(px, f, j==0) for j, f in enumerate((field[0], field[2], field[3]))]
            for recorded, (want, support) in zip((np.vstack((pb,pg)), saved, pe), reference):
                if recorded is not None:
                    residual = abs(recorded-want)
                    match(np.all(residual <= gamma(256)*support), f"owner-grid gather differs at step {step} point {kind}")
                    frac_error = max(frac_error, float(np.max(residual)))
            owned = [o for o, authority in leaves[reader].items() if authority == reader]
            active_cells = []
            for copy_reader, cell, values in copies[step, kind]:
                require(copy_reader == reader, "stencil trace came from a different reader than the sample")
                match(np.array_equal(values[-3:], field[0][wraps(cell)]), "actual selected S2 B buffer differs from canonical owner")
                if values[0] > 0:
                    active_cells.append(cell)
            require(active_cells, "no live S2 support at sampled point")
            shift = float(0 if previous is None else norm(reference[0][0][0]-gather(px,previous[0],True)[0][0]))
            forecasts.append(dict(position=px, observed_v=move, field=reference[0][0],
                old_e=reference[1][0][0], half_e=reference[2][0][0], rate=rate,
                replica_depth=max(depth(c, owned) for c in active_cells),
                cross_periodic=any(c<0 or c>=SIDE for c in origin), image_owner=image_owner,
                canonical_owner=owner_fields[canonical][0], stale_B_difference=shift))
        x0, star = forecasts
        b0, grad0 = x0["field"][0], x0["field"][1:]
        unit = b0/norm(b0)
        prior = b0 if previous is None else gather(x,previous[0],True)[0][0]
        chord = unit-prior/norm(prior)
        lag = (chord-unit*(unit@chord))/dt
        vm, v_mid, _, direction, _, denominator = response(b0,grad0,x0["old_e"],x0["half_e"],lag,vpar,mu,q,mass,dt,pol)
        v_next = 2*vm-vpar
        v_guess = v_mid+(v_next-vm)*direction
        independent_xstar = x+(dt/2)*v_guess
        bstar, gradstar = star["field"][0], star["field"][1:]
        _, _, v_final, _, polarization, terminal_denom = response(bstar,gradstar,star["old_e"],star["half_e"],
            lag,v_next,mu,q,mass,dt,pol)
        unwrapped = x+dt*star["observed_v"]
        canonical_vector = unwrapped % SIDE
        wrap_count = int(np.count_nonzero(np.floor(unwrapped/SIDE)))
        match(rank == owner_fields[tuple(np.floor(canonical_vector).astype(int))][0], "marker did not reach the canonical leaf owner")
        match(np.array_equal(particle[3:6], star["observed_v"]), "exchange changed transport velocity bits")
        match(np.all(abs(particle[:3]-canonical_vector) <= gamma(8)*(abs(x)+dt*abs(star["observed_v"])+SIDE)),
              "committed wrap differs from the observed physical segment")
        leaf_margin = min(min(abs(point-4*np.round(point/4))) for point in (star["position"],unwrapped))
        gyroradius = np.sqrt(2*mu*mass*norm(bstar))/(abs(q)*norm(bstar))
        require(leaf_margin > F("0.1") and norm(star["observed_v"]) < F("0.1") and gyroradius < F("0.01"),
                "linked state left the declared no-tie, slow and magnetized fixture regime")
        result_steps.append(dict(step=step, sender=push_rank, receiver=rank, generation=generation,
            predictor=star["position"].tolist(), predictor_replica_depth=star["replica_depth"],
            predictor_is_periodic_image=star["cross_periodic"], predictor_image_owner=star["image_owner"],
            predictor_canonical_owner=star["canonical_owner"], endpoint_wrap_axes=wrap_count,
            endpoint_unwrapped=unwrapped.tolist(), endpoint_canonical=canonical_vector.tolist(),
            midpoint_velocity_abs_error=float(max(abs(midpoint-v_mid))),
            predictor_position_abs_error=float(max(abs(star["position"]-independent_xstar))),
            transport_velocity_abs_error=float(max(abs(star["observed_v"]-v_final))),
            parallel_velocity_abs_error=float(abs(particle[6]-v_next)),
            max_direction_rate_abs_error=float(max(abs(x0["rate"]-lag))),
            polarization_speed=float(norm(polarization)), stale_B_signal=float(star["stale_B_difference"]),
            speed=float(norm(star["observed_v"])), minimum_Bstar_ratio=float(min(denominator, terminal_denom)),
            minimum_leaf_margin_in_h=float(leaf_margin), gyroradius_over_h=float(gyroradius)))
        previous = field
    first, second = result_steps
    if scenario == "face":
        require(first["endpoint_wrap_axes"] == 0 and second["endpoint_wrap_axes"] == 1 and
                second["predictor_is_periodic_image"], "missing interior-face or later periodic-face crossing")
    else:
        require(first["endpoint_wrap_axes"] == 2 and first["predictor_is_periodic_image"], "missing two-axis edge wrap")
    if ranks == 4:
        require(first["predictor_replica_depth"] >= 2 and first["sender"] != first["receiver"], "missing deep replica or remote migration")
        if scenario == "face":
            require(second["predictor_replica_depth"] >= 2 and second["predictor_image_owner"] != second["predictor_canonical_owner"] and
                    second["stale_B_signal"] > gamma(256)*.01, "later periodic replica is not sensitive to old B")
    if pol:
        require(max(s["polarization_speed"] for s in result_steps) > gamma(256), "polarization control has no signal")
    return dict(status="PASS", scope="linked path and owner-buffer integrity; independent R1 errors reported",
                ranks=ranks, scenario=scenario, polarization=pol, max_faraday_abs=faraday_error,
                max_gather_abs=frac_error, steps=result_steps)


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    try:
        result = score(directory)
    except ArithmeticError as error:
        result = dict(status="FAIL", reason=str(error))
    except (OSError, ValueError, KeyError, IndexError) as error:
        result = dict(status="ERROR", reason=str(error))
    (directory/"result.json").write_text(json.dumps(result, indent=2, default=float)+"\n")
    print(result["status"], result.get("reason", ""))
    sys.exit({"PASS":0, "FAIL":1, "ERROR":2}[result["status"]])
