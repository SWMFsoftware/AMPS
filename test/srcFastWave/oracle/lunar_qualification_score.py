"""Score completed cases and report queued and active work without editing logs."""
import argparse
import json
from pathlib import Path

import numpy as np

from lunar_qualification_run import CASES
from p3_lunar_campaign_score import GUIDE_CODE, MARKER_WEIGHT, fields, records, require, statistics, summarize

def read_snapshot(path, step, scale, weight, pop, geometry):
    x, h, rows = fields(path, step, scale, False)
    if pop == "fine":
        np.testing.assert_allclose(rows[:, [3, 11]], weight*rows[:, [10, 18]],
                                   atol=0, rtol=2e-13)
    else:
        # Conservative transport leaves a mixture of valid launch and
        # inlet weights. The ratio of the largest and smallest is eight.
        counts = rows[:, [10, 18]]
        mass = rows[:, [3, 11]]
        require(np.all(mass >= (1-2e-13)*weight*counts) and
                np.all(mass <= (8+2e-12)*weight*counts), "invalid mixed marker weight")
    if geometry == "endpoint":
        solid = np.linalg.norm(x, axis=1) < 1737400/3396000
        require(np.all(rows[solid][:, [10, 18]] == 0), "endpoint solid has markers")
    return x, h, rows

def score(path, case):
    name, solver, _, n, seed, pop, geometry, boundary, scale = case
    logfile = path / "run.log"
    if not logfile.is_file():
        return {"status": "QUEUED"}
    log = logfile.read_text(errors="replace")
    key = "WIND_NATIVE_AMR_SOLVE" if solver == "native" else "WIND_NODAL_SOLVE"
    history = records(log, key)
    if not (path / "exit.status").is_file():
        return {"status": "RUNNING", "step": len(history), "of": n}
    process_exit = int((path / "exit.status").read_text())
    if process_exit:
        return {"status": "ERROR", "exit": process_exit, "step": len(history)}
    a = np.array(history, dtype=float)
    require(a.shape == (n, 11 if solver == "native" else 6) and np.isfinite(a).all() and
            np.array_equal(a[:, 0], np.arange(1, n+1)), "solver record shape or order")
    require(np.all((a[:, 1] >= 0) & (a[:, 1] <= 1e-10)) and
            np.max(abs(a[:, 3:5])) <= 2e-11, "field and work limits")
    load = records(log, "WIND_CONFIGURATION")
    require(len(load) == 1 and load[0][:2] == [pop, f"seed={seed}"], "wrong loading")
    weight = MARKER_WEIGHT/2 if name.startswith("native-ppc-16-") else MARKER_WEIGHT
    np.testing.assert_allclose(float(load[0][2].split("=")[1]), weight, atol=0, rtol=2e-13)
    size = 16*scale
    wall = 1538 if scale == 1 else (size+1)**3-(size-1)**3
    mask, wall = (1, (size+1)**2) if boundary == "x-min" else (63, wall)
    require(records(log, "ECSIM_BOUNDED_MAGNETIC_V1") ==
            [[f"prescribed_mask={mask}", f"wall_nodes={wall}", "reconstruction=level-local",
              "interface_samples=1924"]], "wrong magnetic policy receipt")
    tuples = records(log, "WIND_TUPLES")
    require([r[:2] for r in tuples] == [["launch", "0"]] +
            [["inlet", str(s)] for s in range(1, n+1)], "missing loading tuple")
    x0, _, before = read_snapshot(path, 0, scale, weight, pop, geometry)
    x, h, final = read_snapshot(path, n, scale, weight, pop, geometry)
    require(final.shape == before.shape, "changed physical mesh")
    require(float(tuples[0][2]) == before[:, [10, 18]].sum(), "launch particle census")
    meta = records(log, "LUNAR_MOMENTS")
    for step, array in ((0, before), (n, final)):
        row = [r for r in meta if int(r[0]) == step]
        require(len(row) == 1 and
                np.array_equal(np.asarray(row[0][2:4], dtype=int), array[:, [10, 18]].sum(0)),
                "global versus cell particle census")
    o = statistics(final, h, x[:, 0] < -1.5)
    # statistics returns signed x velocities. Downwind here means -x.
    o["speed_e_i_km_s"] = [-v for v in o["speed_e_i_km_s"]]
    result = {"status": "PASS", "step": n, "max_residual": float(a[:, 1].max()),
              "max_work": float(np.max(abs(a[:, 3:5]))),
              "mean_columns": float(a[:, 2].mean()), "max_columns": int(a[:, 2].max()),
              "outlet": o, "region": summarize(x, h, final)}
    hits = records(log, "WIND_SPHERE_STEP")
    if geometry is None:
        require(not hits, "body in empty-domain run")
        return result
    require(f"geometry={geometry}" in log and len(hits) == n+1, "body configuration or hits")
    counts = np.array([r[:5] for r in hits], dtype=float)
    require(np.isfinite(counts).all() and np.array_equal(counts[:, 0], np.arange(n+1)) and
            np.all(np.diff(counts[:, 1:3], axis=0) >= 0), "invalid collection census")
    np.testing.assert_allclose(counts[:, 3:5], counts[:, 1:3]*[-weight, weight],
                               atol=0, rtol=2e-13)
    inside = np.array(records(log, "WIND_SPHERE_ANALYTIC_INTERIOR"), dtype=int)
    require(np.array_equal(inside[:, 0], [0, n]), "missing inside-sphere count")
    if geometry == "trajectory":
        retained = np.array([r[5] for r in hits], dtype=float)
        gross = abs(counts[:, 3:5]).sum(axis=1)
        require(np.max(inside[:, 1:]) == 0 and
                np.all(abs(retained-counts[:, 3:5].sum(axis=1)) <=
                       130*np.finfo(float).eps*gross), "analytic interior or retained charge")
        result["retained_charge"] = float(retained[-1])
    else:
        require(all(r[5] == "unavailable" for r in hits), "unexpected trajectory store")
    result.update(hits_e_i=counts[-1, 1:3].astype(int).tolist(),
                  inside_e_i=inside[-1, 1:].tolist())
    return result

def inspect_all(campaign, save=False):
    results = {}
    for stream, cases in CASES.items():
        for case in cases:
            path = campaign / case[0]
            try:
                result = score(path, case)
            except (AssertionError, ValueError) as exc:
                result = {"status": "FAIL", "message": str(exc)}
            except (OSError, IndexError) as exc:
                result = {"status": "ERROR", "message": str(exc)}
            results[case[0]] = {"stream": stream, **result}
            if save and result["status"] in ("PASS", "FAIL", "ERROR"):
                (path / "result.json").write_text(json.dumps(result, indent=2)+"\n")
    return results

def comparisons(campaign, results, native_reference, external_summary):
    base_case = ("baseline", "native", "mixed-body", 1000, 8054,
                 "fine", "endpoint", "prescribed", 1)
    base = score(native_reference, base_case)
    ext = json.loads(external_summary.read_text())["1000"]
    out = {"native_8054_reference": base, "external_100s_reference": ext}
    # A comparison is made on identical physical cells, with received inlet
    # streams strictly checked. The all-face archived run is reused unchanged.
    for name in ("nodal-endpoint", "native-trajectory", "nodal-trajectory", "native-outlet"):
        if results[name]["status"] != "PASS":
            continue
        ref_tuples = records((native_reference / "run.log").read_text(), "WIND_TUPLES")
        tuples = records((campaign/name/"run.log").read_text(), "WIND_TUPLES")
        require(ref_tuples[1:] == tuples[1:], name+" inlet mismatch")
        if "trajectory" not in name:
            require(ref_tuples[0] == tuples[0], name+" launch mismatch")
    if all(results[k]["status"] == "PASS" for k in ("nodal-endpoint", "nodal-empty")):
        body, empty = (campaign / name for name in ("nodal-endpoint", "nodal-empty"))
        body_log, empty_log = ((p / "run.log").read_text() for p in (body, empty))
        require(records(body_log, "WIND_TUPLES")[1:] ==
                records(empty_log, "WIND_TUPLES")[1:], "empty control inlet mismatch")
        x, h, with_body = read_snapshot(body, 1000, 1, MARKER_WEIGHT, "fine", "endpoint")
        xx, hh, without_body = read_snapshot(empty, 1000, 1, MARKER_WEIGHT, "fine", None)
        np.testing.assert_array_equal(x, xx)
        np.testing.assert_array_equal(h, hh)
        wake = (x[:, 0] > -1.) & (x[:, 0] < -.625) & (np.linalg.norm(x[:, 1:], axis=1) < .375)
        squared_field = ((with_body[:, 19:22]-without_body[:, 19:22])**2).sum(axis=1)
        out["nodal_sphere_minus_empty_B_nT"] = {
            name: float(1.5 / GUIDE_CODE * np.sqrt(np.average(squared_field[mask],
                                                            weights=h[mask]**3)))
            for name, mask in (("wake", wake), ("outlet", x[:, 0] < -1.5))}
    small = campaign / "native-box-1"
    large = campaign / "native-box-2"
    if all(results[p.name]["status"] == "PASS" for p in (small, large)):
        _, _, ref = read_snapshot(small, 0, 1, MARKER_WEIGHT, "original", None)
        x, _, expanded = read_snapshot(large, 0, 2, MARKER_WEIGHT, "original", None)
        comp = expanded[np.max(abs(x), axis=1) < 2.]
        np.testing.assert_allclose(ref, comp, atol=2e-12, rtol=2e-12)
        a, b = (results[p.name]["region"] for p in (small, large))
        out["box_size"] = {"max_launch_difference": float(np.max(abs(ref-comp))),
                           "common_leaves": len(comp),
                           "rms_B_change_nT": {region: b[region]["magnetic_rms_nt"]-
                                               a[region]["magnetic_rms_nt"] for region in a}}
    d8 = [base] + [results[f"native-ppc-8-{s}"] for s in range(8055, 8058)]
    d16 = [results[f"native-ppc-16-{s}"] for s in range(8054, 8058)]
    if all(d["status"] == "PASS" for d in d8+d16):
        out["population"] = {}
        for name, extract in {
            "wake_density_i": lambda r: r["region"]["wake"]["density_e_i"][1],
            "wake_B_nT": lambda r: r["region"]["wake"]["magnetic_rms_nt"],
            "outlet_speed_i_km_s": lambda r: r["outlet"]["speed_e_i_km_s"][1],
        }.items():
            p0 = np.array([extract(r) for r in d8])
            p1 = np.array([extract(r) for r in d16])
            paired = p1-p0
            out["population"][name] = {
                "eight": p0.tolist(), "sixteen": p1.tolist(),
                "mean_delta": float(np.mean(paired)),
                "paired_t95_halfwidth": float(3.1824463*np.std(paired, ddof=1)/2.)}
    return out

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--save", action="store_true", help="write per-case scores into the campaign")
    parser.add_argument("--native-reference", type=Path, help="archived native endpoint run directory")
    parser.add_argument("--external-summary", type=Path, help="archived external regional history JSON")
    args = parser.parse_args()
    if (args.native_reference is None) != (args.external_summary is None):
        parser.error("provide both reference inputs for the campaign comparisons")
    cases = inspect_all(args.campaign, args.save)
    out = {"cases": cases}
    if args.native_reference is not None:
        out["comparisons"] = comparisons(args.campaign, cases, args.native_reference,
                                         args.external_summary)
    print(json.dumps(out, indent=2, allow_nan=False))
    raise SystemExit(int(any(v["status"] in ("FAIL", "ERROR") for v in cases.values())))
