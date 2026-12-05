"""Score the B11 external-drive and onset observations from the actual B8N01 host step."""
import json
import math
from pathlib import Path
import tempfile

from b11_benchmark_contract import STORAGE, digest, source_keys
from run_b8_native_rates import load_trace, oracle, score_trace, write_input


def power_observation(rows, model, sign, contract, continuum, bins):
    """Compare dE_B/dt at zero time with the independent B11 weak-form integral.

    Integrated storage has one reservoir with initial power E_B g_int [J/s].
    Resolved storage pays E_B,j g_j to each initial bin. The conditioned B8
    panel error bounds are in s^-1; multiply by the actual seed energy before
    adding the independent B11 quadrature allowance. The exactly isotropic
    shell has zero derivative with only the certified moment roundoff left.
    """
    first = [item for item in rows if item["step"] == "0"]
    cell, = [item for item in first if item["kind"] == "cell"]
    total_seed = contract["initial_magnetic_j"]
    exposure = float(cell["operand1"])
    if exposure != contract["source_exposure_s"]:
        raise ValueError("B11 source exposure differs from the frozen deck")
    seed_fraction = {item["bin"]: item["fraction"] for item in bins}
    by_bin = {int(item["index"]): float(item["value"]) for item in first if item["kind"] == "rate"}
    if sorted(by_bin) != list(range(len(bins))):
        raise ValueError("incomplete source spectrum")
    target = {item["bin"]: sign*item["k_j_per_s"] for item in continuum}
    observed = [total_seed*seed_fraction[j]*by_bin[j] for j in sorted(by_bin)]
    common_allowance = contract["b6_quadrature_relative_allowance"]
    bounds = [total_seed*b["fraction"]*(b.get("continuum_error_per_s", 0.) if sign else 1e-20)
              + common_allowance*abs(target.get(b["bin"], 0.)) for b in bins]
    actual = (total_seed*float(cell["operand2"]) if model == "integrated" else math.fsum(observed))
    expected = math.fsum(target.values())
    error = abs(actual-expected)
    if error > math.fsum(bounds):
        raise ArithmeticError("branch-integrated magnetic onset exceeds continuum and panel allowances")
    if model == "wave-number-resolved":
        for j, power in enumerate(observed):
            if abs(power-target.get(j, 0.)) > bounds[j]:
                raise ArithmeticError(f"bin {j} magnetic onset exceeds continuum and panel allowances")
    return {"native_J_per_s": actual, "continuum_J_per_s": expected,
            "absolute_error_J_per_s": error, "allowance_J_per_s": math.fsum(bounds)}


def source_observations(report, revision, executable, contract, continuum):
    """Bind the 48 signed/null source cases to this build and rescore their raw traces.

    Four summary rows share these raw measurements. Every representation has
    2 branches × 2 line polarities × 3 angular slopes × 2 rank layouts.
    The B8 scorer replays the measured exposure moments and the actual
    pre/post owner energies, including exact zeros and externally supplied
    work. It writes its intermediate files into private scratch so replay
    cannot modify the earlier native evidence.
    """
    output = {key: {"check": key, "status": "PASS", "observations": {}}
              for key in source_keys()}
    try:
        reference = json.loads(oracle.RECEIPT.read_bytes())
        base = json.loads(oracle.DECK.read_bytes())
        slab = json.loads(oracle.SLAB.read_bytes())
        parent = json.loads(report.read_bytes())
        if (parent["schema"] != 1 or parent["build_revision"] != revision
                or parent["executable_sha256"] != digest(executable)
                or parent["receipt_sha256"] != digest(oracle.RECEIPT)
                or any(digest(oracle.RECEIPT.parent/name) != want
                       for name, want in reference["inputs_sha256"].items())):
            raise ValueError("B8 build or reference identity mismatch")
        by_name = {r["check"]: r for r in parent["results"]}
        if len(by_name) != len(parent["results"]):
            raise ValueError("duplicate B8 case in parent report")
    except (OSError, KeyError, ValueError, TypeError) as exc:
        return [dict(row, status="ERROR", reason=str(exc)) for row in output.values()]

    for model in STORAGE:
        source = output[f"{model}:externally-maintained-source"]
        onset = output[f"{model}:native-initial-slope"]
        for branch in (-1, 1):
            for orientation in (-1, 1):
                for sign in (-1, 0, 1):
                    slope = sign*contract["anisotropy"] if sign else 0
                    for ranks in contract["smoke"]["layouts"]:
                        name = f"{model}-source-b{branch}-o{orientation}-eps{slope}-n{ranks}-w1"
                        directory = report.parent/name
                        try:
                            parent_row = by_name[name]
                            if parent_row["status"] == "FAIL":
                                raise ArithmeticError("B8 source predicate failed: "+parent_row["reason"])
                            if parent_row["status"] != "PASS" or parent_row["exit_code"] != 0:
                                raise ValueError("missing successful native execution for "+name)
                            linked, = json.loads((directory/"report/results.json").read_bytes())["results"]
                            flags = linked["configuration"]
                            if (linked["id"] != "B8N01" or linked["status"] != "PASS"
                                    or "representation="+model not in flags or "fixture=source" not in flags
                                    or "source=controlled-signed-eq10;particle-payment=disabled" not in flags):
                                raise ValueError("unexpected host source, payment mode or representation")
                            with tempfile.TemporaryDirectory() as tmp:
                                work = Path(tmp)
                                write_input(work/"input", "source", branch, orientation, slope,
                                            base, slab, reference)
                                identity = digest(work/"input")
                                if parent["input_sha256"][name] != identity or digest(directory/"input.txt") != identity:
                                    raise ValueError("B8 native input disagrees with signed B11 preparation")
                                traces = load_trace(directory, ranks)
                                metrics = score_trace(traces, work,
                                    (model, "source", branch, orientation, slope), base, reference)
                                source["observations"][name] = dict(metrics=metrics, input_sha256=identity,
                                    trace_sha256={p.name: digest(p) for p in directory.rglob("b8-trace-rank-*.csv")})
                        except (OSError, KeyError, ValueError, TypeError, ArithmeticError, StopIteration) as exc:
                            status = "FAIL" if isinstance(exc, ArithmeticError) else "ERROR"
                            for row in (source, onset):
                                row.setdefault("errors", {})[name] = str(exc)
                                if row["status"] != "ERROR":
                                    row["status"] = status
                            continue
                        try:
                            onset["observations"][name] = [power_observation(trace, model, sign, contract,
                                                                           continuum, reference["bins"])
                                                           for trace in traces]
                        except (KeyError, ValueError, TypeError, ArithmeticError) as exc:
                            onset.setdefault("errors", {})[name] = str(exc)
                            if onset["status"] != "ERROR":
                                onset["status"] = "FAIL" if isinstance(exc, ArithmeticError) else "ERROR"
    for row in output.values():
        row["reason"] = ("same-build signed/null native exposures, owner increments and matched-panel rates"
                         if row["check"].endswith("source") else
                         "absolute magnetic J/s against independent B11 continuum and B8 panel bounds")
        row["parent_report_sha256"] = digest(report)
    return list(output.values())
