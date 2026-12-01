#!/usr/bin/env python3
"""Linked deterministic GCV-18(c) routing and D36 owner-verdict controls."""

import argparse
from collections import Counter
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess
import sys

CASES = ("local", "synchronized", "exit", "missing-route",
         "sender-out", "owner-out", "sender-nan", "owner-nan")
ACCEPTED = {"local", "synchronized", "sender-out", "sender-nan"}
TYPED_ERRORS = {"missing-route": "OutsideParticleExchangeLayer",
                "owner-nan": "InvalidOwnerEndpoint"}
CROSSING, DIAGNOSTIC, ACCEPT, EXCLUDE, EXIT = range(5)
LIMIT = 1e-10
KEY = (17, 0, 3)


def close(a, b):
    return math.isclose(a, b, rel_tol=LIMIT, abs_tol=LIMIT)


def vector_close(a, b):
    return all(close(x, y) for x, y in zip(a, b))


def verify_field(row, expected, v, charge, mass):
    status = row[2]
    epsilon, *values = map(float.fromhex, row[3:])
    if len(values) != 15:
        raise ValueError("invalid field copy record")
    electric, magnetic, gradient = values[:3], values[3:6], values[6:]
    assert status == expected, (status, expected)
    if expected == "InvalidField":
        assert any(math.isnan(value) for value in electric)
        return
    assert all(math.isfinite(value) for value in values)
    # grad[d][j] = d_d B_j. The term from d(1/|B|) in curl(b)
    # is perpendicular to B, so its contraction vanishes exactly.
    curl = [gradient[5] - gradient[7], gradient[6] - gradient[2], gradient[1] - gradient[3]]
    reference = (mass * v / charge) * sum(b*c for b, c in zip(magnetic, curl)) / math.hypot(*magnetic)**3
    assert close(reference, 0.2 if expected == "OutOfSupport" else 0)
    assert close(reference, epsilon), (reference, epsilon)
    assert vector_close(electric, [0, 0, 0])


def score(folder, name, ranks, returncode, restart=False):
    rank_rows = []
    for rank in range(ranks):
        path = folder/f"gcv18-rank-{rank:03d}.trace"
        rank_rows.append([line.split() for line in path.read_text().splitlines()])
    indexed = [(rank, row) for rank, rows in enumerate(rank_rows) for row in rows]
    headers = [row for _, row in indexed if row[0] == "C"]
    if len(headers) != ranks or any(header != headers[0] for header in headers):
        raise ValueError("missing or disagreeing fixture headers")
    _, case, units, sender, owner, across, *receipt = headers[0]
    sender, owner, across = map(int, (sender, owner, across))
    dt, v, weight, mass, charge, mu, *positions = map(float.fromhex, receipt)
    face, endpoint = positions[:3], positions[3:]
    assert case == name and units in {"SI", "NORM"}
    assert 0 <= sender < ranks and 1 <= across <= 2 and len(positions) == 6
    assert charge < 0 < mass and dt > 0 and mu >= 0 and weight > 0
    assert close(v*dt, 2.5)
    assert close(face[0], 0)
    displacement = [1.5, 0, 0]
    displacement[across] = 2.0
    assert vector_close(endpoint, [x+d for x, d in zip(face, displacement)])
    if name == "exit":
        assert owner == -1 and endpoint[across] > 8
    elif name == "local":
        assert owner == sender and 0 < endpoint[across] < 4
    else:
        assert 0 <= owner < ranks and owner != sender and 4 < endpoint[across] < 8

    face_probes = [(rank, row) for rank, row in indexed if row[:2] == ["F", "face"]]
    assert len(face_probes) == 1 and face_probes[0][0] == sender
    verify_field(face_probes[0][1], "Success", v, charge, mass)
    Bface = math.hypot(*map(float.fromhex, face_probes[0][1][7:10]))
    expected_energy = weight*(0.5*mass*v*v + mu*Bface)
    assert math.isclose(abs(charge)*Bface/mass*dt, 4.0, rel_tol=LIMIT)
    endpoint_probes = [(rank, row) for rank, row in indexed if row[:2] == ["F", "endpoint"]]
    expected_probe_ranks = set() if name in {"exit", "missing-route"} else {sender, owner}
    assert {rank for rank, _ in endpoint_probes} == expected_probe_ranks
    assert len(endpoint_probes) == len(expected_probe_ranks)
    for rank, row in endpoint_probes:
        bad_rank = (name.startswith("sender") and rank == sender) or (name.startswith("owner") and rank == owner)
        state = "Success"
        if bad_rank:
            state = "InvalidField" if name.endswith("nan") else "OutOfSupport"
        verify_field(row, state, v, charge, mass)

    events = [(rank, int(row[4]), row[5], tuple(map(float.fromhex, row[6:])))
              for rank, row in indexed if row[0] == "I"]
    assert all(tuple(map(int, row[1:4])) == KEY for _, row in indexed if row[0] == "I")
    expected = Counter({(sender, CROSSING): 1})
    if name not in {"local", "exit", "missing-route"}:
        expected[(sender, DIAGNOSTIC)] = 1
    if name in ACCEPTED:
        expected[(owner, ACCEPT)] = 1
    elif name == "owner-out":
        expected[(owner, EXCLUDE)] = 1
    elif name == "exit":
        expected[(sender, EXIT)] = 1
    counts = Counter((rank, kind) for rank, kind, _, _ in events)
    assert counts == expected, (counts, expected)
    for _, kind, event_status, (w, energy, *position) in events:
        assert w == weight
        assert vector_close(position, face if kind == CROSSING else endpoint)
        if kind == DIAGNOSTIC:
            expected_status = {"sender-nan": "InvalidField", "sender-out": "OutOfSupport"}.get(name, "Success")
            assert event_status == expected_status, (event_status, expected_status)
        if kind == EXCLUDE:
            assert event_status == "OutOfSupport"
        if kind in (CROSSING, ACCEPT):
            assert math.isclose(energy, expected_energy, rel_tol=LIMIT)

    deposits = [(rank, row) for rank, row in indexed if row[0] == "D"]
    pushes = [(rank, row) for rank, row in indexed if row[0] == "P"]
    errors = folder/"PT"/"amps_error.log"
    error_text = errors.read_text() if errors.is_file() else ""
    error_text += (folder/"stdout.log").read_text() + (folder/"stderr.log").read_text()
    if name in TYPED_ERRORS:
        assert returncode != 0 and TYPED_ERRORS[name] in error_text
        assert "element=17 step=0 ordinal=3" in error_text
        assert not deposits and not pushes
        if name == "owner-nan":
            assert "status=InvalidField" in error_text and f"rank={owner}" in error_text
            assert (owner, "R") not in {(rank, row[0]) for rank, row in indexed}
        return {"status": "PASS", "expected_error": TYPED_ERRORS[name],
                "crossings": 1, "accepted": 0, "deposits": 0}

    if returncode or sum(row == ["END"] for _, row in indexed) != ranks:
        raise ValueError(f"incomplete linked run, exit {returncode}")
    tracked = [(rank, tuple(map(int, row[1:]))) for rank, row in indexed if row[0] == "T"]
    assert len(tracked) == ranks
    for rank, value in tracked:
        assert value == ((1, 1, 0) if name in ACCEPTED and rank == owner else (0, 0, 0)), (rank, value)
    replays = {(rank, int(row[1])): row[2:] for rank, row in indexed if row[0] == "R"}
    assert len(replays) == 2*ranks
    for (rank, index), columns in replays.items():
        for kind, (count, represented) in enumerate(zip(columns[::2], columns[1::2])):
            expected_count = counts[rank, kind] if index == 0 else 0
            assert int(count) == expected_count
            assert float.fromhex(represented) == expected_count * weight

    m1 = reference = roundoff = None
    currents = [(rank, row) for rank, row in indexed if row[0] == "J"]
    if name in ACCEPTED:
        assert len(deposits) == len(pushes) == 1 and deposits[0][0] == pushes[0][0] == owner
        row = deposits[0][1]
        pos, base, correction, parallel, deposit_mu = (
            list(map(float.fromhex, row[1:4])), *map(float.fromhex, row[4:8]))
        track_rank, point_count = map(int, row[8:])
        assert base == math.ldexp(weight, 1 + owner) and correction == math.ldexp(1.0, -1-owner)
        assert base*correction == weight and parallel == v and deposit_mu == mu
        assert track_rank == owner and point_count == 1
        assert vector_close(pos, endpoint)
        push_position = list(map(float.fromhex, pushes[0][1][1:4]))
        assert vector_close(push_position, endpoint)
        m1, reference, roundoff = map(float.fromhex, pushes[0][1][4:])
        if not (math.isfinite(reference) and reference > 0 and 0 < roundoff <= LIMIT/10):
            raise ValueError("first-push reference current is below the fixture's round-off requirement")
        assert len(currents) == 8 and {r for r, _ in currents} == {owner}
        assert {int(row[1]) for _, row in currents} == set(range(8))
        assert math.isfinite(m1) and 0 <= m1 <= LIMIT, (m1, LIMIT)
    else:
        assert not deposits and not pushes and not currents
    checkpoints = [(rank, row[1], int(row[2]), *map(float.fromhex, row[3:]))
                   for rank, row in indexed if row[0] == "W"]
    if restart:
        identifier = (2 << 62) + (KEY[0]*16 + KEY[1])*32 + KEY[2]
        base, correction = math.ldexp(weight, 1+owner), math.ldexp(1.0, -1-owner)
        assert checkpoints == [(owner, "save", identifier, base, correction),
                               (owner, "restore", identifier, base, correction)]
        assert (folder/"gcv18-particles.restart").is_file()
    else:
        assert not checkpoints
    return {"status": "PASS", "crossings": 1, "accepted": int(name in ACCEPTED),
            "deposits": len(deposits), "first_pushes": len(pushes), "m1_inj": m1,
            "reference_current": reference, "roundoff_indicator": roundoff,
            "owner_rank": owner, "sender_rank": sender, "units": units,
            "native_restart": restart}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--build-identity", type=Path, required=True)
    parser.add_argument("--case", choices=CASES, required=True)
    parser.add_argument("--ranks", type=int, choices=(1, 4), default=4)
    parser.add_argument("--restart", action="store_true", help="requires the optional D37 identifier build")
    args = parser.parse_args()
    if args.ranks == 1 and args.case != "local":
        parser.error("only the local control is supported at one rank")
    if args.restart and args.case != "synchronized":
        parser.error("the restart witness uses the synchronized cross-rank route")
    exe = args.executable.resolve(strict=True)
    receipt = args.build_identity.resolve(strict=True)
    folder = args.output.resolve()
    (folder/"PT"/"plots").mkdir(parents=True)
    (folder/"build-identity.txt").write_bytes(receipt.read_bytes())
    command = ["mpiexec", "-n", str(args.ranks), str(exe)]
    environment = {"GCV18_CASE": args.case, "OMP_NUM_THREADS": "1"}
    if args.restart:
        environment["GCV18_RESTART"] = "1"
    child_environment = {**os.environ, **environment}
    if not args.restart:
        child_environment.pop("GCV18_RESTART", None)
    manifest = {"test": "GCV-18(c)", "command": command,
                "build_identity_sha256": sha256(receipt.read_bytes()).hexdigest(),
                "executable_sha256": sha256(exe.read_bytes()).hexdigest(),
                "environment": environment, "random_seed": 100}
    try:
        with (folder/"stdout.log").open("w") as out, (folder/"stderr.log").open("w") as err:
            process = subprocess.run(command, cwd=folder, env=child_environment,
                                     stdout=out, stderr=err, timeout=120)
        manifest["exit_code"] = process.returncode
        result = score(folder, args.case, args.ranks, process.returncode, args.restart)
    except AssertionError as exc:
        _, _, traceback = sys.exc_info()
        while traceback.tb_next:
            traceback = traceback.tb_next
        result = {"status": "FAIL", "reason": f"line {traceback.tb_lineno}: {exc}"}
    except (OSError, ValueError, KeyError, IndexError, subprocess.TimeoutExpired) as exc:
        result = {"status": "ERROR", "reason": str(exc)}
    (folder/"run_manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
    (folder/"result.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result))
    return {"PASS": 0, "FAIL": 1, "ERROR": 2}[result["status"]]


if __name__ == "__main__":
    sys.exit(main())
