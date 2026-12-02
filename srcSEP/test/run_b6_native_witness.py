#!/usr/bin/env python3
"""Run the B6 native characterization and retain separate evidence by mode."""

import argparse
from decimal import Decimal
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

from run_b6_native_guards import run_case

PHYSICS = Path(__file__).resolve().parents[1] / "validation" / "physics"


def write_input(path, direction, reference, base, slab, purpose):
    """Write the typed SI fixture with exact projected fractions.

    Count is n_SEP*V. Each native particle receives one angular quadrature
    weight from (1+sigma*epsilon*mu)/2. The rate is a signed reference
    comparator; it never drives the native wave manager.
    """
    grid = reference["grids"][0]
    shell = base["candidate_shell"]
    cell = base["cell"]
    historical = base["constants_si"]
    # Preserve the legacy cohort boost for the diagnostic. The independent
    # proton reference computes its own v_A and has the native particle
    # constants, which the linked test verifies against the species table.
    legacy_va = Decimal(cell["field_t"]) / (
        Decimal(historical["mu0_h_per_m"]) * Decimal(cell["number_density_per_m3"]) *
        Decimal(historical["mass_kg"])).sqrt()
    # This larger *magnetic* seed makes the integrated energy payment
    # distinguishable from conversion roundoff. It is a separate native
    # experiment because increasing delta B² also changes mover scattering.
    # 5e3 J gives delta B/B about 0.71, within the provider's unit limit.
    seed_j = "5e3" if purpose == "integrated-exchange" else shell["branch_magnetic_energy_j"]
    speed = shell["wave_frame_speed_m_per_s"]
    count = Decimal(shell["wave_frame_sep_density_per_m3"]) * Decimal(cell["volume_m3"])
    selector = purpose
    if purpose == "resolved-same-bin":
        # The §3 historical orbit uses k_r=Omega/|v_parallel|=k_j and
        # v=2|v_parallel|. Its specified count keeps |2G dt| below the
        # per-record limiter yet resolves the requested particle payment.
        bin_index = base["legacy_grid"]["witness_indices"][0]
        k_min, k_max = map(Decimal, grid["band_per_m"])
        center = k_min * (bin_index*(k_max/k_min).ln()/(grid["centers"]-1)).exp()
        omega = Decimal(historical["charge_c"])*Decimal(cell["field_t"])/Decimal(historical["mass_kg"])
        speed, count = 2*omega/center, "1e11"
        selector = f"{purpose} {bin_index}"
    direction_label = "forward" if direction > 0 else "backward"
    values = (direction, cell["field_t"], cell["number_density_per_m3"],
              cell["volume_m3"], speed, count,
              shell["pitch_anisotropy"], legacy_va,
              seed_j, shell["time_s"], slab["operator_readback_absolute_j"],
              *grid["band_per_m"], grid["histories"][direction_label]["integrated_rate_per_s"],
              reference["physical_proton_mass_kg"], reference["physical_proton_charge_c"], grid["centers"])
    with path.open("x", encoding="ascii") as stream:
        stream.write(f"srcsep-b6-native-v2 {selector}\n")
        stream.write(" ".join(map(str, values)) + "\n")
        stream.write("\n".join(grid["energy_fraction_per_bin"]) + "\n")


def score(report, ranks):
    def read(code, _text):
        cases = json.loads(report.read_text())["results"]
        if len(cases) != 1 or cases[0]["id"] != "B6N01":
            return "ERROR", "unexpected native B6 result"
        status, reason = cases[0]["status"], cases[0]["message"]
        if (status not in ("PASS", "FAIL", "SKIP", "ERROR") or
                (status == "PASS" and code != 0) or (status == "FAIL" and code != 1)):
            return "ERROR", "invalid native status or exit-code disagreement"
        # The native runner scopes non-root artifacts under rank-N. Each
        # trace includes a completion marker even when physics assertions fail.
        if status in ("PASS", "FAIL"):
            for rank in range(ranks):
                name = f"b6-trace-rank-{rank}.csv"
                traces = list(report.parent.rglob(name))
                if len(traces) != 1:
                    return "ERROR", f"could not locate a unique {name}"
                trace = traces[0]
                manifest = trace.with_suffix(".csv.manifest").read_text().splitlines()
                if (not manifest or manifest[0] != "SEP_ARTIFACT 1" or
                        "schema srcsep-b6-native-trace-v2" not in manifest or
                        "complete true" not in manifest or
                        f"bytes {trace.stat().st_size}" not in manifest):
                    return "ERROR", f"missing or invalid completion marker for {name}"
        return status, reason
    return read


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amps", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--build-revision", required=True)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--ranks", nargs="+", type=int, choices=(1, 2), default=(1, 2))
    args = parser.parse_args()
    executable = args.amps.resolve(strict=True)
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    receipt = PHYSICS / "b6_legacy_slab_candidate.json"
    closure = PHYSICS / "b6_legacy_closure_candidate.json"
    with (output / "reference-verification.log").open("x") as log:
        for name, candidate in (("b6_legacy_slab_reference.py", receipt),
                                ("b6_legacy_closure_reference.py", closure)):
            verification = subprocess.run([sys.executable, "-B", str(PHYSICS / name),
                                           "verify", "--receipt", str(candidate)],
                                          stdout=log, stderr=subprocess.STDOUT, check=False)
            if verification.returncode:
                return verification.returncode
    data = json.loads(receipt.read_text())
    base = json.loads((PHYSICS / "b6_legacy_fixture.json").read_text())
    slab = json.loads((PHYSICS / "b6_legacy_slab_fixture.json").read_text())
    results = []
    input_digests = {}
    native_metrics = {}
    traces = {}
    for ranks in args.ranks:
        fixtures = [("integrated", "self-consistent-integrated", "source"),
                    ("wave-number-resolved", "self-consistent-spectral", "source")]
        if ranks == 1:
            fixtures.append(("integrated", "self-consistent-integrated", "integrated-exchange"))
            fixtures.append(("wave-number-resolved", "self-consistent-spectral", "resolved-same-bin"))
            fixtures.append(("integrated", "self-consistent-integrated", "integrated-crossing"))
        else:
            # Both managers must retire the non-owner source replicas. Use
            # forward damping so a stale source can also change a populated
            # bin during the empty step, even with no eligible recipient.
            fixtures.append(("integrated", "self-consistent-integrated", "no-replay"))
            fixtures.append(("wave-number-resolved", "self-consistent-spectral", "no-replay"))
        for model, source, purpose in fixtures:
            directions = {"integrated-crossing": (-1,), "no-replay": (1,)}.get(purpose, (1, -1))
            for direction in directions:
                label = model if purpose == "source" else f"{model}-no-replay" if purpose == "no-replay" else purpose
                name = f"{label}-{'plus' if direction > 0 else 'minus'}-n{ranks}"
                directory = output / name
                directory.mkdir()
                request = directory / "request.txt"
                write_input(request, direction, data["metrics"], base, slab, purpose)
                input_digests[name] = sha256(request.read_bytes()).hexdigest()
                artifacts = directory / "artifacts"
                report = directory / "report"
                command = [args.mpiexec, "-n", str(ranks), str(executable), "--test", "B6N01",
                           "--test-input", str(request), "--test-output-dir", str(artifacts),
                           "--test-output", str(report), "--shock-model", "analytical",
                           "--turbulence-model", model, "--turbulence-source", source,
                           "--coupling", "on", "--cascade", "off", "--reflection", "off"]
                run_case(results, output, dict(os.environ, OMP_NUM_THREADS="1"), name,
                         command, score(report / "results.json", ranks))
                if results[-1]["status"] in ("PASS", "FAIL"):
                    case = json.loads((report / "results.json").read_text())["results"][0]
                    native_metrics[name] = {metric["name"]: metric["value"]
                                            for metric in case["metrics"]}
                    traces[name] = {str(path.relative_to(output)): sha256(path.read_bytes()).hexdigest()
                                    for path in report.rglob("b6-trace-*.csv")}
    comparisons = {}
    for name, one_rank in native_metrics.items():
        if name.endswith("-n1") and (peer := name[:-1] + "2") in native_metrics:
            # Both layouts own the same one-cell cohort with the same keys,
            # and one nonzero MPI contribution per occupied source entry.
            # The canonical scalars must match exactly for this fixture.
            # Non-owner diagnostics exist only in the two-rank layout and
            # have their own assertion in the linked witness.
            two_ranks = native_metrics[peer]
            differences = {key: {"n1": one_rank.get(key), "n2": two_ranks.get(key)}
                           for key in sorted(one_rank.keys() | two_ranks.keys())
                           if not key.endswith("stage_ledger_nonowner_error") and
                           one_rank.get(key) != two_ranks.get(key)}
            comparisons[name[:-3]] = {"status": "FAIL" if differences else "PASS",
                                      "different_metrics": differences}
    result = {"schema": 1, "scope": "native characterization; physical closure open",
              "build_revision": args.build_revision, "executable": str(executable),
              "executable_sha256": sha256(executable.read_bytes()).hexdigest(),
              "reference_sha256": sha256(receipt.read_bytes()).hexdigest(),
              "closure_reference_sha256": sha256(closure.read_bytes()).hexdigest(),
              "request_sha256": input_digests, "trace_sha256": traces, "omp_threads": 1,
              "metrics": native_metrics, "one_vs_two_rank": comparisons, "results": results}
    (output / "results.json").write_text(json.dumps(result, indent=2) + "\n")
    return int(any(row["status"] != "PASS" for row in results) or
               any(row["status"] != "PASS" for row in comparisons.values()))


if __name__ == "__main__":
    raise SystemExit(main())
