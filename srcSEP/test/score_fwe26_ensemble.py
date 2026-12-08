#!/usr/bin/env python3
"""FWE26 independent finite-population freeze and sixteen equal-(N,h) tests.

The engine and independent F2 simulator follow two resonant wave branches
coupled through the same finite population. Floating-point reductions always
follow increasing global replica ID; MPI rank, completion order and partition
size must never change the statistics. A partial job cannot produce a score.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
LIMITS = ROOT / "srcSEP/validation/physics/a5_reference/FWE24.limits"
SIZES = {64: 14043, 256: 3928}
REF_ATTEMPT = "dc03170edc6fb7b3fb19039c2a2af496274afc562cdb298069d6ac52de19c180"
QUAL_SPEC = "dda7c810c8a899800e441465ba183f792d11d92c3a4edb46de99bdcf485becf3"
QUAL_PASS = "5e78f30dcdb42af83dd92ac7980db74086d55057c1183bc6cccddbe1a00922c2"
SI_FREEZE = "1a72392cbc8051063ec1eab5b22055991ba54cf5f027c873f1e604a81cf3ad8d"
PILOT = {
    "design.json": "793cb01cbd2c3374d4b2622eedec23519700284cf85bf941da6592983eb8b54d",
    "pilot-summary.json": "3fd100552ec9cdd432be67738c411ba1cdc25ccc3bb01b3df8bb6ee7894c0c45",
    "tree-summary.json": "c44298bca8a308c60d42416447ff063f97cd0ccfd2bfd7657b8c1d38f6e2b535",
}
TIMES = ("T", "2T")
MEANS = ("plus", "minus", "dvar")
COORDINATES = tuple(q + "_" + t for t in TIMES for q in MEANS)
COUNTS = ("events", "plus_events", "depletions", "redraws")
ENGINE_COLUMNS = ("id", *COORDINATES, "delta_mean_E_T", "delta_mean_E_2T", *COUNTS)
REFERENCE_COLUMNS = ("id", *COORDINATES, "mean_E", "events", "plus_events", "fallback",
                     "depletions", "redraws", "delta_mean_T_J", "delta_mean_2T_J")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as src:
        for block in iter(lambda: src.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load(path):
    return json.loads(path.read_text())


def publish(path, obj):
    """Link a complete new record atomically; an identical rerun is harmless."""
    data = (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()
    path.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.NamedTemporaryFile(dir=path.parent) as tmp:
        tmp.write(data)
        tmp.flush()
        try:
            os.link(tmp.name, path)
        except FileExistsError:
            require(path.read_bytes() == data, "existing result differs: " + str(path))


# Reconstructed files match the original build provenance byte for byte.
# Comparison of the complete qualified and successor TUs shows that only
# ReplayX1 and its X1Event declaration changed (encoded WKB edges and trace
# component labels). Neither is used by Simulate(F2). Bind both complete
# pairs explicitly: an unreviewed later source change still blocks scoring.
F2_EQUIVALENT_X1_REVISION = {
    "srcSEP/util/sep_finite_wave_a5_simulator.cpp": "d2f02ec7de43dce741d55a2c01702b99f6e29c397fe381e99d5650d1dda99eac",
    "srcSEP/util/sep_finite_wave_a5_simulator.h": "98b21587e964610042fa2f758573b035dcb92e07e66952c40081fcac05500290",
}


def check_qualification(directory):
    require(digest(directory / "attempt.json") == QUAL_SPEC and
            digest(directory / "result.json") == QUAL_PASS, "stale A5.9 continuum qualification")
    spec = load(directory / "attempt.json")
    result = load(directory / "result.json")
    require(result["status"] == "PASS" and len(result["checks"]) == 30 and
            all(v["passes"] for v in result["checks"]), "failed/incomplete A5.9 qualification")
    # Bind the physical solver and its explicit F2 sampler to the qualified executable.
    for name, expected in spec["source_build"]["source_sha256"].items():
        if "simulator." in name or name.endswith("/a5_reference_samples.cpp"):
            require(digest(ROOT / name) in (expected, F2_EQUIVALENT_X1_REVISION.get(name)),
                    "stale finite-process sampler: " + name)
    return spec


def plan(directory, reference=False):
    spec = load(directory / "attempt.json")
    if reference:
        require(digest(directory / "attempt.json") == REF_ATTEMPT, "wrong 16R attempt")
        sizes = {n: 16 * r for n, r in SIZES.items()}
        require(len(spec["jobs"]) == 32, "reference requires all 32 shards")
    else:
        require(spec["schema"] == 1 and spec["test"] == "FWE26", "unexpected campaign")
        require(spec["mode"] in ("qualification", "bounded"), "unknown run mode")
        sizes = {int(n): r for n, r in spec["sizes"].items()}
        require(set(sizes) == set(SIZES) and all(type(r) is int and r > 0 for r in sizes.values()),
                "invalid engine coverage")
        require(spec["mode"] == "bounded" or sizes == SIZES, "underpowered qualification sizes")
        require(spec["layout"] in ("strict", "sanitized", "native-1", "native-2"), "bad layout")
        require(type(spec["seed"]) is int and 0 <= spec["seed"] < 2**64, "bad seed")
        require(isinstance(spec["input_sha256"], dict) and spec["input_sha256"], "no build inputs")
        hashes = [spec["binary_sha256"], *spec["input_sha256"].values()]
        if spec["mode"] == "qualification" or spec["reference_sha256"] is not None:
            hashes.append(spec["reference_sha256"])
        for v in hashes:
            require(isinstance(v, str) and re.fullmatch("[a-f0-9]{64}", v), "invalid input digest")
    jobs = sorted(spec["jobs"], key=lambda j: (j["n"], j["begin"]))
    cursor = {n: 0 for n in sizes}
    paths = []
    for job in jobs:
        n, first, count = (job[k] for k in ("n", "begin", "count"))
        require(all(type(v) is int for v in (n, first, count)) and
                n in sizes and first == cursor[n] and count > 0, "gap/overlap/bad range")
        cursor[n] += count
        name = f"N{n}-{first}"
        if reference:
            require(job["h"] == 256 and job["seed"] == 0x4657452600000000 + n,
                    "reference lattice or stream changed")
            name = "h256-" + name
        paths.append((job, directory / (name + ".csv"), directory / (name + ".json")))
    require(cursor == sizes, "incorrect total replica coverage")
    pattern = "h*-N*-*" if reference else "N*-*"
    for suffix, index in ((".json", 2), (".csv", 1)):
        require(set(directory.glob(pattern + suffix)) == {p[index] for p in paths},
                "missing or unexpected shard " + suffix)
    # First barrier: verify EVERY receipt and every opaque data hash, including the
    # other size, before parsing a single science column. An interrupted run can
    # resume only at the same IDs; a missing shard is never compensated by another.
    manifest_hash = digest(directory / "attempt.json")
    for job, data, receipt in paths:
        require(load(receipt) == {"job": job, "csv_sha256": digest(data),
                                 "manifest_sha256": manifest_hash}, "stale shard: " + data.name)
    return spec, paths


def read_ensemble(directory, reference=False):
    spec, paths = plan(directory, reference)
    columns = REFERENCE_COLUMNS if reference else ENGINE_COLUMNS
    counts = (*COUNTS, "fallback") if reference else COUNTS
    blocks = {n: [] for n in SIZES}
    sha = hashlib.sha256()
    for job, data, receipt in paths:
        n, first, count = (job[k] for k in ("n", "begin", "count"))
        # Hash exact ordered sample text, prefixing each population and its
        # heading exactly once; changing only the partition preserves this digest.
        with data.open("rb") as stream:
            heading = stream.readline()
            require(tuple(heading.decode().strip().split(",")) == columns, "incorrect CSV schema")
            if first == 0:
                sha.update(f"N={n}\n".encode() + heading)
            for row in stream:
                require(row.endswith(b"\n"), "unterminated row")
                sha.update(row)
        values = np.loadtxt(data, delimiter=",", skiprows=1, ndmin=2)
        require(values.shape == (count, len(columns)) and np.isfinite(values).all(),
                "malformed/nonfinite replica data")
        require(np.array_equal(values[:, 0], np.arange(first, first+count)), "wrong replica ID")
        for key in counts:
            v = values[:, columns.index(key)]
            require((v >= 0).all() and (v <= 2**53 - 1).all() and (np.floor(v) == v).all(),
                    "invalid event counter")
        require((values[:, columns.index("plus_events")] <= values[:, columns.index("events")]).all(),
                "more plus events than total events")
        require(digest(data) == load(receipt)["csv_sha256"], "shard changed during read")
        blocks[n].append(values)
    return spec, {n: np.vstack(blocks[n]) for n in SIZES}, sha.hexdigest()


def summarize(arrays, reference, initial_plus):
    columns = REFERENCE_COLUMNS if reference else ENGINE_COLUMNS
    result = {}
    for n, array in arrays.items():
        r = len(array)
        stats = {}
        for key in COORDINATES:
            sample = array[:, columns.index(key)]
            stats[key] = dict(value=float(sample.mean()), se=float(sample.std(ddof=1)/math.sqrt(r)))
        for time in TIMES:
            # x is W+/W+0.  The reported N Var(W+) is in J^2. Scale only
            # after the stable centered reductions to avoid tiny fourth powers
            # in physical units. Both ensembles estimate their own fourth moment.
            x = array[:, columns.index("plus_" + time)]
            centered = x - x.mean()
            m2 = np.mean(centered**2)
            m4 = np.mean(centered**4)
            # Var(s^2)=[mu4-(r-3)/(r-1) sigma^4]/r for the unbiased
            # variance estimator. Plug in central population moments m2,m4.
            scale = n * initial_plus**2
            stats["N_var_plus_" + time] = dict(value=float(scale * x.var(ddof=1)),
                se=float(scale * math.sqrt((m4 - (r-3)/(r-1)*m2*m2)/r)))
        delta_names = ("delta_mean_T_J", "delta_mean_2T_J") if reference else (
                       "delta_mean_E_T", "delta_mean_E_2T")
        result[str(n)] = dict(replicas=r, stats=stats,
            counters={k: sum(map(int, array[:, columns.index(k)]))
                      for k in (COUNTS + (("fallback",) if reference else ()))},
            delta_mean_j={t: float(array[:, columns.index(k)].mean()) for t,k in zip(TIMES, delta_names)})
    return result


def freeze(args):
    qualification = check_qualification(args.qualification)
    for name, expected in PILOT.items():
        require(digest(args.pilot / name) == expected, "pilot/analytic-law provenance differs: " + name)
    require(digest(LIMITS) == SI_FREEZE, "stale SI fixture")
    initial_plus = next(float(x.split()[2]) for x in LIMITS.read_text().splitlines()
                        if x.startswith("value si.wplus "))
    spec, arrays, data_hash = read_ensemble(args.source, True)
    for filename, key in (("run_fwe26_reference_ensemble.py", "launcher_sha256"),
                          ("run_a5_f2_reference_qualification.py", "shard_runner_sha256")):
        require(digest(Path(__file__).with_name(filename)) == spec[key], "stale reference generator")
    require(spec["binary_sha256"] == qualification["binary_sha256"], "different reference executable")
    stats = summarize(arrays, True, initial_plus)
    mde = {k: 0.2*abs(qualification["targets"][k+"_2T"]-(0 if k=="dvar" else 1)) for k in MEANS}
    return dict(schema=1, test="FWE26", status="ERROR" if any(
        s["counters"]["depletions"] for s in stats.values()) else "PASS", reference_only=True,
        reference_attempt_sha256=REF_ATTEMPT, qualification_sha256=QUAL_PASS,
        qualification_attempt_sha256=QUAL_SPEC, pilot_sha256=PILOT, si_sha256=SI_FREEZE,
        data_sha256=data_hash, binary_sha256=spec["binary_sha256"], initial_plus_j=initial_plus,
        mde_means=mde, ensembles=stats,
        shards_sha256={p.name:digest(p) for p in sorted(args.source.glob("h*-N*-*.json"))})


def verify(args):
    require(digest(args.reference) == args.sha256, "frozen reference hash changed")
    ref = load(args.reference)
    qual = check_qualification(args.qualification)
    require(ref["schema"] == 1 and ref["test"] == "FWE26" and ref["reference_only"] is True and
            ref["status"] == "PASS" and ref["binary_sha256"] == qual["binary_sha256"] and
            ref["qualification_sha256"] == QUAL_PASS and ref["reference_attempt_sha256"] == REF_ATTEMPT
            and ref["pilot_sha256"] == PILOT and ref["si_sha256"] == digest(LIMITS) == SI_FREEZE,
            "unqualified/stale FWE26 oracle")
    require(all(ref["ensembles"][str(n)]["replicas"] == 16*r for n,r in SIZES.items()),
            "incomplete scoring reference")
    return ref


def compare(engine, ref):
    checks = []
    for n in SIZES:
        a, b = engine[str(n)], ref["ensembles"][str(n)]
        for t in TIMES:
            for q in (*MEANS,"N_var_plus"):
                key = q+"_"+t
                x, y = a["stats"][key], b["stats"][key]
                # Disjoint engine/reference streams: variances of independent
                # estimators add. The fluctuation MDE uses the oracle at this
                # N and time; the other three MDEs use their own 2T continuum.
                combined = math.hypot(x["se"], y["se"])
                mde = 0.2*y["value"] if q=="N_var_plus" else ref["mde_means"][q]
                require(combined > 0 and mde > 0, "degenerate uncertainty/effect")
                checks.append(dict(population=n,time=t,quantity=q,
                    unit="J^2" if q in ("dvar","N_var_plus") else "1",
                    engine=x["value"],reference=y["value"],engine_se=x["se"],reference_se=y["se"],
                    combined_se=combined,six_se=6*combined,mde=mde,mde_over_se=mde/combined,
                    power_ok=8.326*combined<=mde,
                    agreement_ok=abs(x["value"]-y["value"])<=6*combined))
    depleted = any(e["counters"]["depletions"] for ensemble in (engine, ref["ensembles"])
                   for e in ensemble.values())
    status = "PASS"
    if depleted or not all(x["power_ok"] for x in checks):
        status = "ERROR"
    elif not all(x["agreement_ok"] for x in checks):
        status = "FAIL"
    return status, checks


def score(args):
    ref = verify(args)
    raw = load(args.engine / "attempt.json")
    require(raw["mode"] == "qualification" and raw["reference_sha256"] == args.sha256,
            "bounded or different reference attempt cannot be scored")
    require(raw.get("attempt") == 1 and raw["seed"] == 20261129 and
            re.fullmatch("[a-f0-9]{64}", raw.get("fwe24_sha256", "")),
            "incorrect seed, attempt or same-build FWE24 receipt")
    # Authenticate current physics and scorer inputs a second time at merge,
    # including a change between the final shard and the verdict.
    for name, expected in raw["input_sha256"].items():
        path = (ROOT / name).resolve()
        require(ROOT in path.parents and digest(path) == expected, "stale qualification input: " + name)
    require("srcSEP/test/score_fwe26_ensemble.py" in raw["input_sha256"], "missing scorer fingerprint")
    spec, arrays, data_hash = read_ensemble(args.engine)
    engine = summarize(arrays, False, ref["initial_plus_j"])
    status, checks = compare(engine, ref)
    return dict(schema=1,test="FWE26",status=status,checks=checks,ensembles=engine,
        layout=spec["layout"],seed=spec["seed"],binary_sha256=spec["binary_sha256"],
        manifest_sha256=digest(args.engine/"attempt.json"), reference_sha256=args.sha256,
        qualification_sha256=QUAL_PASS,reference_ensembles=ref["ensembles"],data_sha256=data_hash)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    subs = p.add_subparsers(dest="action",required=True)
    for action in ("freeze","verify","score"):
        s = subs.add_parser(action)
        s.add_argument("--qualification",type=Path,required=True)
        if action=="freeze":
            s.add_argument("--source",type=Path,required=True)
            s.add_argument("--pilot",type=Path,required=True)
        else:
            s.add_argument("--reference",type=Path,required=True)
            s.add_argument("--sha256",required=True)
        if action=="score":
            s.add_argument("--engine",type=Path,required=True)
        if action!="verify":
            s.add_argument("--output",type=Path,required=True)
    args = p.parse_args()
    try:
        if args.action=="verify":
            verify(args)
            print("FWE26 reference verified")
            return 0
        product = freeze(args) if args.action=="freeze" else score(args)
        publish(args.output, product)
        print(product["status"], digest(args.output), args.output)
        return {"PASS":0, "FAIL":1, "ERROR":2}[product["status"]]
    except (OSError, ValueError, KeyError, TypeError) as e:
        print("FWE26 ERROR:", e, file=sys.stderr)
        return 2


if __name__=="__main__":
    sys.exit(main())
