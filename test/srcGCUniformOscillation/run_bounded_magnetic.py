#!/usr/bin/env python3
"""Check magnetic sampling in the two linked bounded full-orbit advances.

Run from a freshly configured 4^3-block, nonperiodic, nonuniform sphere
build. A two-rank exchange has only one remote sender per receiver. That
makes a byte comparison useful on the same build and host. With multiple
senders, message arrival order can change the last bits of deposited sums.
Never reinterpret stochastic agreement as validation of a lunar surface.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

import numpy as np

INPUTS = Path(__file__).resolve().parents[2] / "input/test/ecsim-method"
METHODS = {"native": "native-constrained-amr", "nodal": "composite-nodal"}
# The base has 17^3 nodes, with 15^3 strictly interior. The patch boundary
# has 17^3-15^3 fine points and 9^3-7^3 coarse ones. An interface point
# coincident across levels must still supply two distinct sample slots.
WALL = 17**3 - 15**3
INTERFACE = WALL + 9**3 - 7**3
RANKS = 2
STEPS = 5
CASES = {
    # Each row gives the face policy, interpolation, mask, pinned count
    # and number of level-specific samples. Empty strings omit a key.
    "control": ("", "", 0, 0, 0),
    "explicit": ("interior-average", "constrained", 0, 0, 0),
    "outlet": ("x-min", "", 1, 17**2, 0),
    "wall": ("prescribed", "", 63, WALL, 0),
    "patch": ("", "level-local", 0, 0, INTERFACE),
    "both": ("prescribed", "level-local", 63, WALL, INTERFACE),
    "cold": ("prescribed", "level-local", 63, WALL, INTERFACE),
    "uniform": ("x-min y-max z-min", "level-local", 25, 17**3-16**3, 0),
    "invalid": ("x-min x-min", "", 0, 0, 0),
}


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def deck(solver, arm):
    source = INPUTS / (METHODS[solver] + "-bounded-magnetic.in")
    text = source.read_text()
    if arm == "both":
        return text
    text = text.split("#begin bounded_magnetic:")[0]
    if arm in ("uniform", "cold"):
        text = text.split("#begin material:")[0]
    boundary, recon = CASES[arm][:2]
    if boundary or recon:
        text += "#begin bounded_magnetic: ecsim\n"
        if boundary:
            text += "boundary = " + boundary + "\n"
        if recon:
            text += "reconstruction = " + recon + "\n"
        text += "#end bounded_magnetic\n"
    return text


def launch(exe, path, solver, arm, replay):
    """Keep individual inputs and logs, including the intentional rejection.

    Replaying a packet reads the solver receipts and cell files again.
    Refuse stale decks, executable paths and launch settings even if the run
    directory has the expected name.
    """
    kind = {"cold": "mixed-cold", "uniform": "cold"}.get(arm, "mixed-body")
    steps = STEPS if kind == "mixed-body" else 1
    command = ["mpiexec", "-n", str(RANKS), str(exe), "--bounded-wind", "-i",
               "wind.in", kind, "16", str(steps), ".1", "fine", "8054"]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    if replay:
        require((path / "wind.in").read_text() == deck(solver, arm), "input changed")
        require(json.loads((path / "command.json").read_text()) == command,
                "command changed")
        return steps
    (path / "PT/plots").mkdir(parents=True)
    (path / "wind.in").write_text(deck(solver, arm))
    (path / "command.json").write_text(json.dumps(command))
    with (path / "run.log").open("wb") as f:
        result = subprocess.run(command, cwd=path, stdout=f, stderr=subprocess.STDOUT,
                                env=env, timeout=900, check=False)
    (path / "exit.status").write_text(str(result.returncode) + "\n")
    return steps


def score(path, solver, arm, steps, original=False):
    log = (path / "run.log").read_text()
    rc = int((path / "exit.status").read_text())
    key = "WIND_NATIVE_AMR_SOLVE" if solver == "native" else "WIND_NODAL_SOLVE"
    if arm == "invalid":
        require(rc != 0 and "unknown or duplicate bounded magnetic face" in log
                and key not in log, "duplicate face must be refused before solving")
        return {}
    if rc:
        raise RuntimeError("linked run exited %d, see %s" % (rc, path / "run.log"))
    if not original:
        _, recon, mask, walls, samples = CASES[arm]
        expected = (f"ECSIM_BOUNDED_MAGNETIC_V1 prescribed_mask={mask} wall_nodes={walls} "
                    f"reconstruction={recon or 'constrained'} interface_samples={samples}")
        require(log.splitlines().count(expected) == 1, "wrong magnetic policy or geometry")

    # The two methods evaluate the same physical work balance but build
    # the field action differently. Score the measured certificate at each
    # step, including the cold push where a uniform drift must remain in
    # force balance. The driver also checks both cold perturbations <1e-14.
    rows = [s.split()[1:] for s in log.splitlines() if s.startswith(key + " ")]
    require(len(rows) == steps, "missing solve")
    hist = np.array(rows, dtype=float)
    require(np.isfinite(hist).all() and np.array_equal(hist[:, 0], np.arange(1, steps+1)),
            "nonfinite or misordered solve")
    require(np.all((hist[:, 1] >= 0) & (hist[:, 1] <= 1e-10))
            and np.max(np.abs(hist[:, 3:5])) <= 2e-11, "field or work certificate")
    if arm in ("uniform", "cold"):
        return {}

    # Physical leaves only. Require the same launch, inlet and signed
    # collection for the two default settings. An input switch that logs
    # a changed policy but never uses it must fail the effect checks below.
    receipts = [s for s in log.splitlines() if s.startswith(("WIND_TUPLES ", "WIND_SPHERE_STEP "))]
    launches = [s.split()[1:3] for s in receipts if s.startswith("WIND_TUPLES ")]
    require(launches == [["launch", "0"]] + [["inlet", str(k)] for k in range(1, steps+1)],
            "missing or duplicated loading receipt")
    hits = [s.split()[1:] for s in receipts if s.startswith("WIND_SPHERE_STEP ")]
    require([r[0] for r in hits] == list(map(str, range(steps+1))) and
            "geometry=endpoint" in log, "missing or duplicated collection receipt")
    # An endpoint hit removes exactly one marker. The field solver must
    # preserve its signed represented weight on either level. The last
    # column is unavailable because there is no trajectory contact store.
    config = [s for s in log.splitlines() if s.startswith("WIND_CONFIGURATION ")]
    require(len(config) == 1 and "fine seed=8054 weight_f=" in config[0], "wrong particle loading")
    weight = float(config[0].split("weight_f=", 1)[1])
    tally = np.array([r[1:5] for r in hits], dtype=float)
    require(np.all(np.diff(tally[:, :2], axis=0) >= 0) and
            all(r[5] == "unavailable" for r in hits), "invalid impact history")
    np.testing.assert_allclose(tally[:, 2:], tally[:, :2] * [-weight, weight],
                               atol=0., rtol=2e-13)
    moments = [s.split()[1:] for s in log.splitlines() if s.startswith("LUNAR_MOMENTS ")]
    require([r[0] for r in moments] == ["0", str(steps)], "missing moment snapshot")
    snapshot = {}
    for step, census in zip((0, steps), moments):
        files = [path / f"cells-{step}-r{i}.tsv" for i in range(RANKS)]
        cells = np.vstack([np.loadtxt(p, ndmin=2) for p in files])
        require(cells.shape == (7680, 26) and np.isfinite(cells).all(), "leaf snapshot")
        require(np.sum(cells[:, -1]**3) == 4**3, "volume mismatch")
        np.testing.assert_array_equal(cells[:, [10, 18]].sum(axis=0),
                                      np.array(census[2:4], dtype=int))
        snapshot[step] = [hashlib.sha256(p.read_bytes()).hexdigest() for p in files]
        if step == 0:
            require(cells[:, [10, 18]].sum() == 519424, "initial population")
    return {"hashes": snapshot, "receipts": receipts,
            "inlet": [s for s in receipts if s.startswith("WIND_TUPLES ")]}


def run(args):
    if not args.replay:
        args.output.mkdir(parents=True, exist_ok=False)
    for solver in METHODS:
        data = {}
        for arm in CASES:
            path = args.output / (solver + "-" + arm)
            steps = launch(args.exe.resolve(), path, solver, arm, args.replay)
            data[arm] = score(path, solver, arm, steps)
            print("PASS", path.name, flush=True)
        base = data["control"]
        require(base == data["explicit"], "implicit and explicit defaults differ")
        if args.baseline:
            path = args.output / ("original-" + solver)
            steps = launch(args.baseline.resolve(), path, solver, "control", args.replay)
            require(base == score(path, solver, "control", steps, original=True),
                    "original and current defaults differ")
        fields = set()
        for arm in ("control", "outlet", "wall", "patch", "both"):
            candidate = data[arm]
            require(base["inlet"] == candidate["inlet"] and
                    base["hashes"][0] == candidate["hashes"][0], "loading changed")
            fields.add(tuple(candidate["hashes"][STEPS]))
        require(len(fields) == 5, "no response to a magnetic option")
        print("PASS", solver, "default compatibility and independent effects", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("output", type=Path, help="new evidence directory")
    parser.add_argument("--baseline", type=Path, help="pre-change binary built with identical options")
    parser.add_argument("--replay", action="store_true", help="rescore existing raw records without launching")
    try:
        run(parser.parse_args())
    except AssertionError as error:
        raise SystemExit("FAIL " + str(error))
    except (ValueError, RuntimeError, OSError, subprocess.SubprocessError) as error:
        raise SystemExit("ERROR " + str(error))
