"""Score linked periodic Gauss correction against a dense rank-revealing reference.

Invoke with the executable and a new results directory, or --score-existing
with the same directory to inspect preserved MPI receipts. Start Python with
OPENBLAS_NUM_THREADS=1 for these small dense symmetric eigensystems.
"""
import argparse
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np

from fo_gauss_deposit import digest, write_json

CASES = ("axial", "field", "oblique", "mixed", "capped", "mean", "blind",
         "sparse", "knot-cross", "bin-cross", "knot-start")
N = 8
CENTRES = np.indices((N, N, N))[::-1].reshape(3, -1).T + 0.5
TOL = 2e-11
GAMMA = 0.51


def maxabs(a):
    return float(np.max(np.abs(a), initial=0))


def shapes(x, gradient=False):
    """Direct periodic cardinal hats in physical coordinates, no stencil indexing."""
    distance = (x[:, None, :] - CENTRES + N / 2) % N - N / 2
    hats = np.maximum(1 - abs(distance), 0)
    if not gradient:
        return np.prod(hats, axis=2)
    slopes = np.where(abs(distance) < 1, -np.sign(distance), 0)
    return np.stack([slopes[:, :, d] * hats[:, :, (d+1) % 3] * hats[:, :, (d+2) % 3]
                     for d in range(3)], axis=-1)


def read_case(path, ranks):
    grid = np.loadtxt(path / "gauss-centres.tsv", ndmin=2)
    files = sorted(path.glob("gauss-markers-*.tsv"))
    if len(files) != ranks:
        raise ValueError("missing MPI owner record")
    markers = np.concatenate([np.loadtxt(p, ndmin=2) for p in files if p.stat().st_size])
    if grid.shape != (512, 7) or markers.shape[1] != 15 or not np.array_equal(grid[:, 0], np.arange(512)):
        raise ValueError("invalid centre or marker records")
    if not np.isfinite(markers).all() or not np.isfinite(grid).all():
        raise ValueError("nonfinite linked state")
    return grid, markers[np.lexsort((markers[:, 1], markers[:, 0]))]


def score(path, case, species, ranks, transaction=False):
    grid, p = read_case(path, ranks)
    records = [line.split() for line in (path / "run.log").read_text().splitlines()
               if line.startswith("FO_GAUSS_PROJECTION_V1 ")]
    if len(records) != 1 or records[0][1:3] != [case, species]:
        raise ValueError("missing or inconsistent linked receipt")
    state = records[0][3]
    rec = dict(x.split("=") for x in records[0][4:])
    if not all(np.isfinite(float(v)) for v in rec.values()):
        raise ValueError("nonfinite solve diagnostics")
    old, before, div, b, linear, after = grid[:, 1:].T
    active = p[:, 1] == 1
    charge, xold, x, trial, end = p[:, 2], p[:, 3:6], p[:, 6:9], p[:, 9:12], p[:, 12:15]
    ids = np.arange(512)
    if case == "sparse":
        ids = ids[ids % 4 < 2]
    if not np.array_equal(p[:, 0], np.repeat(ids, 2)) or not np.array_equal(p[:, 1], np.tile([0, 1], len(ids))):
        raise ValueError("incomplete or duplicate particles")
    failures = []

    def require(condition, label):
        if not condition:
            failures.append(label)

    # Check the independently specified loading before using its recorded
    # charges in the inverse. An empty run or swapped species cannot pass.
    index = CENTRES[p[:, 0].astype(int)] - .5
    ix = index[:, 0]
    checker = (-1.) ** np.sum(index, axis=1) / 128
    amp = .25 if case == "capped" else 1/32 if case in ("knot-cross", "bin-cross") else 1/256
    modulation = amp * np.cos(2*np.pi*ix/N)
    if case in ("oblique", "blind"):
        modulation = checker
    if case == "mixed":
        modulation += checker + np.sin(4*np.pi*ix/N)/256
    if case == "mean":
        modulation = np.full_like(ix, 1/64)
    if case in ("field", "zero"):
        modulation = np.zeros_like(ix)
    if case == "sparse":
        modulation = np.where(ix < 4, 1., -1.)/64 + (-1.)**ix/256
    sign = -1 if species == "electron" else 1
    expect_x = index + .75
    if case == "blind":
        expect_x[active, 1:] -= .75
    if case in ("knot-cross", "bin-cross", "knot-start"):
        offset = {"knot-cross": .5+1/512, "bin-cross": 1-1/512, "knot-start": .5}[case]
        expect_x[active, 0] = index[active, 0] + offset
    expect_old = expect_x.copy()
    if case != "zero":
        expect_old[~active, 0] += 1/32
    require(maxabs(charge - sign*np.where(active, 1., -1.-modulation)) <= TOL, "represented charge")
    require(np.array_equal(expect_x, x) and np.array_equal(expect_old, xold), "fixture coordinates")
    expected_div = np.zeros(512)
    if case == "field":
        corners = np.arange(9)*2*np.pi/8
        expected_div = np.tile(np.diff(np.sin(corners))/32, 64)
    old_ref = charge @ shapes(xold)
    new_ref = charge @ shapes(x)
    deposited = charge @ shapes(end)
    target = .5*(expected_div/(4*np.pi) - (1-GAMMA)*old_ref-GAMMA*new_ref)/GAMMA
    require(maxabs(expected_div-div) <= TOL and maxabs(target-b) <= TOL, "time-centred source / divergence")
    deposit_error = max(maxabs(old_ref-old), maxabs(new_ref-before), maxabs(deposited-after))
    charge_error = abs(float(np.sum(after-before)))
    require(deposit_error <= TOL and charge_error <= TOL, "production endpoint charge")
    require(np.array_equal(x[~active], end[~active]), "spectator moved")
    expected = {"blind": "incompatible", "mean": "incompatible", "sparse": "incompatible",
                "bin-cross": "bin-crossing", "knot-start": "initial-knot"}.get(case, "applied")
    if transaction:
        if case == "bin-cross":
            expected = "applied"
        elif case == "zero":
            expected = "no-request"
        header = [l for l in (path / "run.log").read_text().splitlines() if l.startswith("FO_GAUSS_CONFIG_V1 ")]
        if len(header) != 1:
            raise ValueError("missing or duplicate transaction settings")
        actual = dict(token.split("=") for token in header[0].split()[1:])
        names = dict(mode="constrained", units="NORM", legacy="off", active="periodic",
                     compatibility="strict", bound="absolute-shape-sum-v1", body="none")
        numbers = dict(species=int(species=="electron"), cadence=.25, eta=.5, gamma=GAMMA,
                       cap=1/64, normal=1e-14, compatible=1e-10, iterations=1024,
                       ratio=.25, halvings=6, abs_budget=0, sphere_x=0, sphere_y=0, sphere_z=0, sphere_R=0)
        require(set(actual) == set(names) | set(numbers) and
                all(actual.get(k) == v for k,v in names.items()) and
                all(float(actual.get(k, np.nan)) == v for k,v in numbers.items()), "transaction settings")
        trace = (path / "gauss-trials.tsv").read_text().splitlines()
        require(len(trace) == int(expected == "applied"), "endpoint trial count")
        if trace:
            length, ratio, pl, ph, hl, hh, fl, fh, decision = map(float, trace[-1].split())
            require(np.isfinite([length, ratio, pl, ph, hl, hh, fl, fh, decision]).all(), "finite endpoint ledger")
            initial = expected_div - 4*np.pi*((1-GAMMA)*old_ref+GAMMA*new_ref)
            target_r = .5*initial
            realized = expected_div - 4*np.pi*((1-GAMMA)*old_ref+GAMMA*deposited)
            predicted = initial - 4*np.pi*GAMMA*length*linear
            def decrease(before, after):
                return np.dot(before-after, before+after)/2
            pred = decrease(initial-target_r, predicted-target_r)
            earned = decrease(initial-target_r, realized-target_r)
            full = decrease(initial, realized)
            require(pl > 0 and pl-TOL <= pred <= ph+TOL and hl-TOL <= earned <= hh+TOL and
                    fl-TOL <= full <= fh+TOL and hl >= .25*ph and fh >= 0 and decision == 0 and
                    abs(ratio-earned/pred) <= TOL, "Gauss-Newton endpoint ledger")
    require(state == expected, "transaction disposition")
    if expected != "applied":
        require(np.array_equal(x, end), "non-atomic marker refusal")
        require(maxabs(before-after) <= TOL, "refused-state charge re-deposition")
    metrics = dict(disposition=state, iterations=int(rec["iterations"]), deposit_error=deposit_error,
                   charge_error=charge_error, scale=float(rec["scale"]), knot_crossings=int(rec["knot"]),
                   bin_crossings=int(rec["bin"]))
    if case == "zero":
        require(np.array_equal(x, end) and not np.any(trial) and maxabs(b) <= TOL, "zero-request no-op")
    elif case == "knot-start":
        require(int(rec["invalid"]) == len(ids) and not np.any(trial), "undefined launch tangent")
    else:
        # A maps charge-weighted displacements to delta-rho. The self-adjoint
        # Gram matrix is small enough to diagonalize directly. Test both the
        # null projection and the actual minimum-norm direction chosen by CGLS.
        g = shapes(x[active], gradient=True)
        amp_q = np.sqrt(abs(charge[active]))
        a = (amp_q[:, None, None]*g).transpose(1, 0, 2).reshape(512, -1)
        eig, vec = np.linalg.eigh(a @ a.T)
        keep = eig > 1e-12*eig[-1]
        require(eig[0] >= -1e-12*eig[-1], "Gram positivity")
        require(np.linalg.norm(a.T @ np.ones(512)) < TOL, "constant gauge")
        v = vec[:, keep]
        coeff = v.T @ target
        projected = v @ coeff
        dx = (a.T @ (v @ (coeff/eig[keep]))).reshape((-1, 3)) * (sign/amp_q)[:, None]
        incompatible = np.linalg.norm(target-projected) / np.linalg.norm(target)
        smallest_scale = min(1., (1/64)/maxabs(dx)) if maxabs(dx) else 1.
        require(abs(float(rec["unresolved"])-incompatible) <= TOL, "null projection")
        require((transaction and state != "applied" or abs(smallest_scale-metrics["scale"]) <= TOL) and int(rec["invalid"]) == 0, "cap / valid launch")
        metrics.update(rank=int(sum(keep)), unresolved_relative=float(incompatible),
                       displacement_error=maxabs(trial[active]-dx), projected_error=maxabs(projected-linear))
        require(metrics["displacement_error"] <= TOL and metrics["projected_error"] <= TOL, "Moore-Penrose solution")
        if state == "applied":
            require(maxabs((end[active]-x[active]-smallest_scale*dx+N/2)%N-N/2 if transaction else end[active]-x[active]-smallest_scale*dx) <= TOL, "actual displacement")
            require(maxabs((end-x+N/2)%N-N/2 if transaction else end-x) <= 1/64+TOL, "per-axis cap")
        if case == "capped":
            require(0 < smallest_scale < 1, "inactive cap control")
        if case == "knot-cross":
            require(metrics["knot_crossings"] > 0, "missing CIC knot crossing")
        if case == "bin-cross" and transaction:
            observed = np.count_nonzero(np.any(np.floor(x[active]) != np.floor(end[active]), axis=1))
            require(observed > 0 and metrics["bin_crossings"] == observed, "committed bin crossing")
        elif case == "bin-cross":
            require(metrics["bin_crossings"] > 0, "missing bin refusal witness")
        if case == "sparse":
            require(0.01 < incompatible < 0.99 and abs(np.sum(target)) < TOL, "mixed disconnected null")
        if case in ("mean", "blind"):
            require(incompatible > 1-1e-10, "missing blind/constant null")
        if case == "blind":
            require(abs(np.sum(target)) < TOL, "blind target must have zero mean")
        if case == "mixed":
            require(metrics["iterations"] >= 3, "multimode Krylov solve")
        r = div - 4*np.pi*((1-GAMMA)*old + GAMMA*before)
        final = div - 4*np.pi*((1-GAMMA)*old + GAMMA*after)
        gain = float(np.dot(r, final)/np.dot(r, r))
        metrics.update(gain=gain, modal_leakage=float(np.linalg.norm(final-gain*r)/np.linalg.norm(r)),
                       residual_before=maxabs(r), residual_after=maxabs(final),
                       residual_half_before=maxabs(div-2*np.pi*(old+before)),
                       residual_half_after=maxabs(div-2*np.pi*(old+after)),
                       nonlinear_density_change=maxabs(after-before-smallest_scale*projected) if state=="applied" else None)
        if case in ("axial", "oblique"):
            require(abs(gain-.5) <= .001, "uncapped modal gain")
    return {"status": "FAIL" if failures else "PASS", "failures": failures, **metrics}


def score_fault_controls(source, output):
    """Corrupt independent copies of one four-rank mixed-mode transaction."""
    output.mkdir()
    results = {}
    for fault, required in (("wrong-settings", "transaction settings"),
                            ("stale-old-charge", "production endpoint charge"),
                            ("false-ratio", "Gauss-Newton endpoint ledger"),
                            ("same-axial-mode", "production endpoint charge")):
        path = output / fault
        path.mkdir()
        for file in (source / "run.log", *source.glob("gauss-*.tsv")):
            shutil.copyfile(file, path / file.name)
        if fault == "wrong-settings":
            log = path / "run.log"
            log.write_text(log.read_text().replace(" eta=0.5 ", " eta=0.25 "))
        elif fault == "false-ratio":
            file = path / "gauss-trials.tsv"
            data = np.loadtxt(file, ndmin=2)
            data[-1, 1] *= 1.25
            np.savetxt(file, data, fmt="%.17g")
        else:
            file = path / "gauss-centres.tsv"
            data = np.loadtxt(file)
            if fault == "stale-old-charge":
                data[:, 1] = data[:, 2]
            else:
                # Opposite signs at identical x preserve the net charge and
                # every purely x-directed Fourier coefficient. A full endpoint
                # redeposit must still detect the transverse discrepancy.
                data[0, -1] += 1/1024
                data[N, -1] -= 1/1024
            np.savetxt(file, data, fmt="%.17g")
        verdict = score(path, "mixed", "electron", 4, transaction=True)
        results[fault] = dict(status="PASS" if required in verdict["failures"] else "FAIL",
                              expected_failure=required, observed=verdict["failures"])
    write_json(output / "summary.json", results)
    return int(any(row["status"] != "PASS" for row in results.values()))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("binary", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--score-existing", action="store_true")
    cli.add_argument("--transaction", action="store_true", help="score the nonlinear work package and its receipts")
    cli.add_argument("--fault-controls-from", type=Path, metavar="MIXED_ELECTRON_4",
                     help="score planted faults on copies of a linked transaction in a new output directory")
    args = cli.parse_args()
    if args.fault_controls_from:
        return score_fault_controls(args.fault_controls_from, args.output)
    binary = args.binary.resolve()
    if not args.score_existing:
        args.output.mkdir()
    env = {k: v for k, v in os.environ.items() if not k.startswith("AMPS_SCREEN_")}
    env.update(OMP_NUM_THREADS="1", AMPS_SCREEN_CURRENT_ESTIMATOR="laboratory")
    cases, pairs = {}, {}
    for case in (CASES + ("zero",) if args.transaction else CASES):
        for species in ("electron", "ion"):
            key = f"{case}-{species}"
            paths = []
            for ranks in (1, 4):
                path = args.output / f"{key}-{ranks}"
                paths.append(path)
                try:
                    if not args.score_existing:
                        path.mkdir()
                        cmd = ["mpiexec", "-n", str(ranks), str(binary), "--fo-gauss-transaction" if args.transaction else "--fo-gauss-projection", case, species]
                        with (path / "run.log").open("x") as f:
                            subprocess.run(cmd, env=env, cwd=path, stdout=f, stderr=subprocess.STDOUT,
                                           check=True, timeout=240)
                    cases[path.name] = score(path, case, species, ranks, args.transaction)
                except (OSError, ValueError, KeyError, np.linalg.LinAlgError, subprocess.SubprocessError) as exc:
                    cases[path.name] = {"status": "ERROR", "reason": str(exc)}
            if any(cases[p.name]["status"] != "PASS" for p in paths):
                pairs[key] = {"status": "SKIPPED"}
            else:
                left, right = [read_case(p, r) for p, r in zip(paths, (1, 4))]
                err = max(maxabs(a-b) for a, b in zip(left, right))
                pairs[key] = {"status": "PASS" if err <= TOL else "FAIL", "max_error": err}
    report = {"linked": cases, "layouts": pairs}
    # An offline re-score certifies the records only. A later binary at the
    # same path cannot establish the provenance of a previously recorded run.
    if not args.score_existing:
        report["binary_sha256"] = digest(binary)
    filename = "rescored.json" if args.score_existing else "summary.json"
    write_json(args.output / filename, report)
    for title, group in (("linked", cases), ("MPI comparisons", pairs)):
        print(title, {s: sum(r["status"] == s for r in group.values()) for s in ("PASS", "FAIL", "ERROR", "SKIPPED")})
    return int(any(r["status"] != "PASS" for g in (cases, pairs) for r in g.values()))


if __name__ == "__main__":
    raise SystemExit(main())
