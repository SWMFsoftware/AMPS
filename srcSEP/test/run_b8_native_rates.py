#!/usr/bin/env python3
"""Score the linked B8 queue, dimensional rate, and wave publication."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import struct
import sys

from run_b6_native_guards import run_case

PHYSICS = Path(__file__).resolve().parents[1] / "validation" / "physics"
sys.path.insert(0, str(PHYSICS))
import b8_legacy_rates_reference as oracle

ADMISSION_CONTROLS = ("guard-uncertified", "guard-momentum", "guard-exit")


def binary64_ulp(value):
    """Exact replacement for ``math.ulp`` (Python >= 3.9) on Python 3.8.

    The nightly and HPC hosts run this scorer with Python 3.8, which has no
    ``math.ulp``; the step then stopped with AttributeError before scoring
    (nightly 2026-12-02). This follows CPython's ``math_ulp`` exactly: NaN
    returns itself, +-inf returns +inf, otherwise the gap from |value| to
    the next binary64 value toward +inf, or toward zero for the largest
    finite double. Stepping the IEEE-754 bit pattern of a nonnegative double
    by one gives the adjacent representable value, so no tolerance is
    widened or narrowed: the result equals ``math.ulp(value)`` bit for bit,
    including 0.0 (smallest subnormal) and subnormal arguments.
    test_b8_native_rates_ulp.py checks this against an independent frexp
    formula and, where available, against ``math.ulp`` itself.
    """
    value = float(value)
    if math.isnan(value):
        return value
    value = abs(value)
    if math.isinf(value):
        return value
    bits = struct.unpack(">Q", struct.pack(">d", value))[0]
    above = struct.unpack(">d", struct.pack(">Q", bits + 1))[0]
    if math.isinf(above):
        return value - struct.unpack(">d", struct.pack(">Q", bits - 1))[0]
    return above - value


def write_input(path, experiment, branch, orientation, slope, base, slab, ref):
    """The file binds the physical input only. Expected rates stay in Python."""
    cell = base["cell"]
    values = (branch, orientation, slope, base["candidate_shell"]["wave_frame_sep_density_per_m3"],
              cell["volume_m3"], cell["number_density_per_m3"], cell["field_t"],
              slab["physical_proton"]["mass_kg"], slab["physical_proton"]["charge_c"],
              base["candidate_shell"]["time_s"], ref["frozen_history_duration_s"])
    with path.open("x", encoding="ascii") as stream:
        stream.write(f"srcsep-b8-native-v1 {experiment}\n")
        stream.write(" ".join(map(str, values)) + "\n")
        for row in ref["bins"]:
            stream.write(f"{row['fraction']:.17g}\n")


def load_trace(case_dir, ranks):
    records = []
    for rank in range(ranks):
        name = f"b8-trace-rank-{rank}.csv"
        paths = list(case_dir.rglob(name))
        if len(paths) != 1:
            raise ValueError(f"expected one committed trace for rank {rank}")
        trace = paths[0]
        manifest = trace.with_suffix(".csv.manifest").read_text().splitlines()
        if ("schema srcsep-b8-native-trace-v1" not in manifest or
                "complete true" not in manifest or f"bytes {trace.stat().st_size}" not in manifest):
            raise ValueError("invalid or incomplete B8 trace manifest")
        with trace.open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        if not rows or any(not math.isfinite(float(row[key])) for row in rows
                           for key in ("value","operand1","operand2","operand3","operand4","operand5")):
            raise ValueError("B8 trace has missing or nonfinite operands")
        records.append(rows)
    return records


def crossing_check(records, spec, base, ref):
    """Compare count and pitch residence with prescribed face times.

    On the stationary line the fixture times are H/4 and 3H/4 for the
    two crossing orbits. The finite stationary orbit lives entirely on
    the left. Each particle contributes w*dt'[1, mu_sigma] in its independently
    boosted speed panel. It is a residence test with waves held at zero.
    """
    branch, orientation = spec[2:4]
    clock = ref["host_wave_clock"]
    light = float(base["constants_si"]["c_m_per_s"])
    # Calculate v_A directly from SI values. The wave clock alone is too
    # close to unity to recover the boost accurately in binary64.
    cell = base["cell"]
    field, mass = (float(ref["native_constants_si"][i]) for i in (0, 2))
    permeability = float(base["constants_si"]["mu0_h_per_m"])
    density = float(cell["number_density_per_m3"])
    speed_alfven = field / math.sqrt(permeability*density*mass)
    u = branch*speed_alfven
    expected = [{}, {}]
    for vp, vn, weight, fractions in (
            (1e6, math.sqrt(3)*1e6, 0.2, (0.25, 0.75)),
            (-1e6, math.sqrt(3)*1e6, 0.3, (0.25, 0.75)),
            (0, 2e6, 0.5, (1, 0))):
        field_v = orientation*vp
        factor = 1-u*field_v/light**2
        parallel = (field_v-u)/factor
        normal = vn*clock/factor
        speed = math.hypot(parallel, normal)
        edges = ref["speed_edges_m_per_s"]
        panel = next(i for i in range(len(edges)-1) if edges[i] <= speed < edges[i+1])
        for i, fraction in enumerate(fractions):
            c = float(cell["volume_m3"])*weight*float(base["candidate_shell"]["time_s"])*fraction*factor/clock
            old_c, old_m = expected[i].get(panel, (0.0, 0.0))
            expected[i][panel] = (old_c+c, old_m+c*branch*parallel/speed)
    sources = [r for r in records[0] if r["step"] == "0" and r["kind"] == "cell"]
    cells = sorted(int(r["cell"]) for r in sources)
    if len(cells) != 2:
        raise ValueError("crossing trace lacks its two neighboring cells")
    for rows in records:
        for cell_index, cell_id in enumerate(cells):
            moments = [r for r in rows if r["step"] == "0" and r["kind"] == "moment"
                       and int(r["cell"]) == cell_id]
            if [int(row["index"]) for row in moments] != list(range(64)):
                raise ValueError("crossing trace lacks the complete ordered speed moments")
            for item in moments:
                c, m = expected[cell_index].get(int(item["index"]), (0.0, 0.0))
                scale = 3e-11*c
                if abs(c-float(item["value"])) > scale or abs(m-float(item["operand1"])) > scale:
                    raise ArithmeticError("crossing exposure differs from independent face-residence times")
    contributors = [sum(r["step"] == "0" and r["kind"] == "path" for r in rows) for rows in records]
    if len(records) == 2 and (not all(contributors) or len({r["index"] for r in sources}) != 2):
        raise ArithmeticError("the two-rank crossing must have both legal owner ranks contributing")
    return {"crossing_contributor_counts": contributors}


def score_trace(records, case_dir, spec, base, ref):
    model, experiment, branch, _orientation, slope = spec
    if experiment == "crossing":
        return crossing_check(records, spec, base, ref)

    # The continuum estimator and arithmetic replay answer different
    # questions. First test seeded exposure against the deck's independent
    # quadrature. Then compare rates computed from identical moments,
    # which resolves omission of 1/gamma_A without the speed-panel error.
    metrics = {}
    edited_records = 0
    for rank, rows in enumerate(records):
        first = [r for r in rows if r["step"] == "0"]
        cell = next(r for r in first if r["kind"] == "cell")
        volume, exposure = float(cell["value"]), float(cell["operand1"])
        moments = [r for r in first if r["kind"] == "moment"]
        by_bin = [r for r in first if r["kind"] == "rate"]
        if (len(moments) != 64 or len(by_bin) != 128 or
                abs(float(cell["operand3"])-ref["host_wave_clock"]) > 2*binary64_ulp(1.0)):
            raise ArithmeticError("frozen panel, bin, or host wave-clock readback does not match")
        moment_file = case_dir / f"moment-replay-rank-{rank}.csv"
        with moment_file.open("x", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("panel","count_seconds","pitch_count_seconds"))
            for l, r in enumerate(moments):
                if int(r["index"]) != l:
                    raise ValueError("B8 moment rows are missing or unordered")
                c, m = float(r["value"]), float(r["operand1"])
                want_c, want_m = ref["unit_shell_moments"][l]
                scale = volume*exposure
                if (abs(c/scale-want_c) > 3e-12*want_c or
                        abs(m/scale-want_m*slope/0.2) > 3e-12*want_c):
                    raise ArithmeticError(f"panel {l} moments disagree with independent shell quadrature")
                writer.writerow((l,r["value"],r["operand1"]))
        replay = oracle.replay(moment_file,volume,exposure)
        (case_dir / f"rate-replay-rank-{rank}.json").write_text(json.dumps(replay,indent=2)+"\n")
        rtol = ref["same_panel_rate_relative_tolerance"]
        maximum_error = 0.0
        slope_sign = slope/0.2
        for native, exact, reconstructed in zip(by_bin,ref["bins"],replay["bins"]):
            index = int(native["index"])
            if index != exact["bin"] or index != reconstructed["bin"]:
                raise ValueError("B8 bin ordering disagrees")
            g, fraction = float(native["value"]), float(native["operand1"])
            g_replay = reconstructed["rate_per_s"]
            g_exact = slope_sign*exact["exact_per_s"]
            if abs(fraction-exact["fraction"]) > rtol*exact["fraction"]:
                raise ArithmeticError(f"bin {index}: incorrect physical seed fraction")
            if g_exact:
                bound = exact["continuum_error_per_s"] + rtol*abs(g_replay)
                if abs(g-g_exact) > bound or g*g_exact <= 0 or bound >= abs(g_exact):
                    raise ArithmeticError(f"bin {index}: continuum rate or certified sign differs")
                error = abs(g-g_replay)/abs(g_replay)
                maximum_error = max(maximum_error,error)
                if error > rtol:
                    raise ArithmeticError(f"bin {index}: same-panel rate/clock error {error:.5e}")
            else:
                # Structural zeros are exact. The constructed wave-frame
                # isotropic null has only allowed boost/moment arithmetic.
                tolerance = 1e-20 if slope == 0 and exact["exact_per_s"] else 0.0
                if abs(g) > tolerance:
                    raise ArithmeticError(f"bin {index}: null or unsupported bin leaked")
        g = float(cell["operand2"])
        g_replay = replay["integrated_rate_per_s"]
        if abs(g-g_replay) > (rtol*abs(g_replay) if slope else 1e-20):
            raise ArithmeticError("integrated same-moment rate replay failed")
        if slope:
            g_continuum = slope_sign*ref["exact_integrated_rate_per_s"]
            bound = math.fsum(x.get("continuum_error_per_s",0)*x["fraction"] for x in ref["bins"])
            if g*g_continuum <= 0 or abs(g-g_continuum) > bound + rtol*abs(g_replay):
                raise ArithmeticError("integrated continuum rate or certified sign differs")

        # Read native stored magnetic joules independently of the source
        # evaluator's returned fractions or the C++ update's expected value.
        energies = [r for r in first if r["kind"] == "energy"]
        size = 1 if model == "integrated" else len(by_bin)
        active = 0 if branch == 1 else 1
        if [int(row["index"]) for row in energies] != list(range(2*size)):
            raise ValueError("B8 initial/final owner readback is incomplete")
        first_supported = next(row["bin"] for row in ref["bins"] if row["fraction"] > 0)
        for index, item in enumerate(energies):
            j = index % size
            seed = 0.0
            gamma = 0.0
            if index // size == active:
                seed = (1.0 if size == 1 else float(j == first_supported)
                        if experiment == "off-resonance" else ref["bins"][j]["fraction"])
                gamma = g_replay if size == 1 else replay["bins"][j]["rate_per_s"]
            if float(item["operand1"]) != seed:
                raise ArithmeticError(f"owner {index}: staged seed differs from the frozen seed")
            change = seed*math.expm1(gamma*exposure)
            observed = float(item["value"])-seed
            allowance = 4*binary64_ulp(seed) + rtol*abs(change)
            if abs(observed-change) > allowance or (abs(change) > allowance and observed*change <= 0):
                raise ArithmeticError(f"owner {index}: wave increment differs from independent rate replay")
        metrics[f"rank_{rank}_maximum_same_panel_relative_error"] = maximum_error
        if experiment in ADMISSION_CONTROLS:
            guard = [r for r in rows if r["kind"] == "guard" and r["step"] == "1"]
            if len(guard) != 1:
                raise ValueError("B8 admission control must report one refusal on every rank")
            receipt = guard[0]
            code, expected = int(receipt["value"]), int(receipt["operand1"])
            if (code <= 0 or code != expected or
                    any(float(receipt[f"operand{i}"]) != 1 for i in (2,3,4,5))):
                raise ArithmeticError("typed admission refusal or atomic wave publication failed")
            edited_records += int(receipt["index"])
            metrics[f"rank_{rank}_admission_refusal_code"] = code
        if experiment == "history":
            final = [float(r["value"]) for r in rows if r["kind"] == "energy" and r["step"] == "2"]
            history = next(x for x in ref["frozen_histories"]
                           if x["sign"] == slope_sign and x["rate_column"] == "rate_per_s")
            answer = history["integrated_j" if model == "integrated" else "resolved_j"]
            # Several rounded owner writes affect the 1 J readback. The
            # reconstructed-rate history is fixed before native scoring.
            margin = 4e-13
            if not final or abs(math.fsum(final)-answer) > margin:
                raise ArithmeticError("frozen native history disagrees with reconstructed-rate solution")
            metrics[f"rank_{rank}_history_magnetic_j"] = math.fsum(final)
    if experiment in ADMISSION_CONTROLS and edited_records != 1:
        raise ArithmeticError("B8 admission replay did not alter exactly one native record")
    return metrics


def canonical_wave_rows(trace):
    """The scored MPI/worker payload excludes the rank-specific path lists."""
    return [tuple(row[key] for key in ("step","kind","index","value",
                                     "operand1","operand2","operand3","operand4","operand5"))
            for row in trace if row["kind"] in ("moment","rate","energy")]


def compare_layouts(output, results):
    """Audit exact replicated reads and the same fixed-cell deck across ranks."""
    passed = {case["check"] for case in results if case["status"] == "PASS"}
    comparisons = {"replicas": {}, "one_vs_two_ranks": {}}
    for name in sorted(n for n in passed if "-n2-" in n):
        ranks = [canonical_wave_rows(rows) for rows in load_trace(output/name,2)]
        comparisons["replicas"][name] = ranks[0] == ranks[1]
        peer = name.replace("-n2-","-n1-")
        # The crossing fixture places its face at the actual MPI split.
        # Its geometric volumes differ from the one-rank crossing deck.
        # Each layout independently scores the signed residence and weights.
        if peer in passed and "-crossing-" not in name:
            comparisons["one_vs_two_ranks"][name] = (
                ranks[0] == canonical_wave_rows(load_trace(output/peer,1)[0]))
    return comparisons


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amps", type=Path, required=True)
    parser.add_argument("--build-revision", required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--ranks", nargs="+", type=int, choices=(1, 2), default=[1,2])
    parser.add_argument("--workers", nargs="+", type=int, choices=(1, 2), default=[1])
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--timeout-s", type=float, default=300)
    parser.add_argument("--case-contains", action="append", default=[])
    args = parser.parse_args()
    executable = args.amps.resolve(strict=True)
    output = args.output_dir.resolve()
    output.mkdir(parents=True,exist_ok=False)
    base = json.loads(oracle.DECK.read_text())
    slab = json.loads(oracle.SLAB.read_text())
    ref = json.loads(oracle.RECEIPT.read_text())
    for name, want in ref["inputs_sha256"].items():
        if sha256((PHYSICS / name).read_bytes()).hexdigest() != want:
            raise ValueError(f"B8 reference receipt is stale for {name}")
    jobs, metrics, inputs = [], {}, {}
    if args.jobs < 1 or not math.isfinite(args.timeout_s) or args.timeout_s <= 0:
        parser.error("--jobs and --timeout-s must be finite and positive")
    for ranks in args.ranks:
        for workers in args.workers:
            for model, source in (("integrated","self-consistent-integrated"),
                                  ("wave-number-resolved","self-consistent-spectral")):
                experiments = [("source",b,o,s) for b in (-1,1) for o in (-1,1) for s in (-0.2,0,0.2)]
                experiments += [("history",1,1,s) for s in (-0.2,0.2)]
                experiments += [("crossing",1,1,0),("off-resonance",1,1,0.2)]
                experiments += [(control,1,1,0.2) for control in ADMISSION_CONTROLS]
                for experiment, branch, orientation, slope in experiments:
                    name = f"{model}-{experiment}-b{branch}-o{orientation}-eps{slope}-n{ranks}-w{workers}"
                    if args.case_contains and not any(text in name for text in args.case_contains):
                        continue
                    spec = (model,experiment,branch,orientation,slope)
                    directory = output/name
                    directory.mkdir()
                    request = directory/"input.txt"
                    write_input(request,experiment,branch,orientation,slope,base,slab,ref)
                    inputs[name] = sha256(request.read_bytes()).hexdigest()
                    report = directory/"report"
                    command = [args.mpiexec,"-n",str(ranks),str(executable),"--test","B8N01",
                        "--test-input",str(request),"--test-output-dir",str(directory/"artifacts"),
                        "--test-output",str(report),"--shock-model","analytical",
                        "--turbulence-model",model,"--turbulence-source",source,
                        "--coupling","off","--reflection","off","--cascade","off"]

                    jobs.append((name, directory, report, spec, ranks, workers, command))
    if not jobs:
        raise ValueError("B8 selection matched no cases")
    def run(job):
        name, directory, report, spec, ranks, workers, command = job
        def score(code, _text):
            case, = json.loads((report/"results.json").read_text())["results"]
            if case["id"] != "B8N01" or case["status"] != "PASS" or code != 0:
                return (case["status"] if case["status"] in ("FAIL","SKIP") else "ERROR",
                        case["message"])
            try:
                metrics[name] = score_trace(load_trace(directory,ranks),directory,spec,base,ref)
            except ArithmeticError as error:
                return "FAIL", str(error)
            except (StopIteration, TypeError) as error:
                return "ERROR", f"native B8 trace does not have the declared schema: {error}"
            return "PASS", "native state and independent exposure/rate/readback predicates passed"
        # PIC writes startup logs into the working directory. A fresh per-case
        # working directory avoids sharing those files between MPI layouts.
        rows = []
        env = dict(os.environ,OMP_NUM_THREADS=str(workers))
        if args.jobs > 1:
            # Independent Open MPI jobs otherwise select the same default
            # rank cores. Respect any binding already chosen by the caller.
            env.setdefault("OMPI_MCA_hwloc_base_binding_policy","none")
        run_case(rows,directory,env,
                 name,command,score,timeout=args.timeout_s)
        rows[0]["log"] = str(Path(name)/rows[0]["log"])
        return rows[0]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(run,jobs))
    layouts = compare_layouts(output,results)
    summary = {"schema":1,"build_revision":args.build_revision,"executable":str(executable),
               "executable_sha256":sha256(executable.read_bytes()).hexdigest(),
               "receipt_sha256":sha256(oracle.RECEIPT.read_bytes()).hexdigest(),
               "parallel_case_jobs":args.jobs,"case_timeout_s":args.timeout_s,
               "input_sha256":inputs,"metrics":metrics,"layouts":layouts,"results":results}
    (output/"results.json").write_text(json.dumps(summary,indent=2)+"\n")
    return int(any(row["status"] != "PASS" for row in results) or
               any(not match for checks in layouts.values() for match in checks.values()))


if __name__ == "__main__":
    raise SystemExit(main())
