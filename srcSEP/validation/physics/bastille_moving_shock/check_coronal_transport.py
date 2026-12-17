"""Replay smooth material Parker transport on a prescribed PFSS/Parker tube."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    out = parser.parse_args().output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    app = ROOT / "srcSEP"
    models = ROOT / "src/models"
    front = models / "sep_corona_swcme"
    coronal = models / "sep_coronal_cme"
    exe = out / "coronal-transport"
    sources = [HERE / "coronal_transport_case.cpp", app / "util/sep_coronal_transport.cpp",
               app / "util/sep_material_sheath.cpp",
               app / "util/sep_reduced_geometry.cpp", app / "adapters/reduced_shock_background_adapter.cpp"]
    deck = HERE / "conditional.event"
    receipt = {
        "scope": "Verification of material transport, prescribed-affine sheath and passive candidate",
        "parameters": {"radii_solar": [1.1], "observer_au": 1.0, "outer_au": 1.2, "duration_s": 30,
                       "rezone_duration_s": 180, "rezone_restart_s": 90,
                       "rezone_cell_volume_tolerance": 0.01,
                       "relative_ledger_tolerance": 1e-12, "deterministic": True},
        "inputs_sha256": {str(p.relative_to(ROOT)): sha(p) for p in [
            *sources, deck, HERE / "analytic_quadrupole.csv", app / "util/sep_coronal_transport.h",
            app / "util/sep_material_sheath.h",
            HERE / "curved_spacecraft_observer.h",
            app / "adapters/reduced_shock_background_adapter.h",
            coronal / "src/matched_shock_transport.cpp",
            coronal / "include/sep_coronal_cme/matched_shock_transport.h",
        ]},
        "commands": [], "runs": {},
    }

    def run(argv, log):
        argv = list(map(str, argv))
        receipt["commands"].append(argv)
        start = time.monotonic()
        with (out / log).open("w") as stream:
            subprocess.run(argv, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT, check=True)
        return time.monotonic() - start

    run(["make", "-C", coronal, f"BUILD={out / 'coronal'}", "lib"], "coronal.log")
    run(["make", "-C", front, f"BUILD={out / 'front'}", "lib"], "front.log")
    run([os.environ.get("MPICXX", "mpic++"), "-DOMPI_SKIP_MPICXX", "-DMPICH_SKIP_MPICXX",
         "-std=c++17", "-O2", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
         *("-I" + str(p) for p in (front / "shock_front", front / "include", coronal / "include",
                                  models / "sep_common", ROOT / "src/pic", app / "util")),
         *sources, out / "front/libsep_corona_swcme.a", out / "coronal/libsep_coronal_cme.a",
         "-o", exe], "build.log")
    evidence = None
    for ranks in (1, 4):
        log = f"tube-{ranks}.log"
        elapsed = run(["mpiexec", "-n", ranks, exe, deck], log)
        messages = (out / log).read_text().splitlines()
        required = ("[BDAY-C401] PASS", "[BDAY-C402] PASS", "[BDAY-ABCD-A301] PASS",
                    "[BDAY-ABCD-D304] PASS")
        report = [sorted(m for m in messages if m.startswith(prefix)) for prefix in required]
        if any(len(rows) != ranks or len(set(rows)) != 1 for rows in report):
            raise ValueError(f"{log} lacks identical evidence from all {ranks} ranks")
        current = [rows[0] for rows in report]
        if evidence is None:
            evidence = current
        elif current != evidence:
            raise ValueError(f"{log} changed the result with the MPI rank count")
        receipt["runs"][str(ranks)] = {"wall_s": elapsed, "log": log, "sha256": sha(out / log),
                                       "evidence": current}
    # Exercise a second production path that is impossible without
    # rezoning, then restore its half-run snapshot on a different layout.
    # Exact comparison covers the accepted faces, populations and the
    # cumulative losses/work stored in this prescribed-tube fixture.
    rezone_dir = out / "rezone"
    rezone_dir.mkdir()
    rezone_results = {}
    for mode, ranks in (("rezone", 1), ("resume", 4)):
        log = f"tube-{mode}.log"
        elapsed = run(["mpiexec", "-n", ranks, exe, deck, f"--{mode}", rezone_dir], log)
        lines = (out / log).read_text().splitlines()
        report = [[line for line in lines if line.startswith(f"[{case}] PASS")]
                  for case in ("BDAY-C404", "BDAY-ABCD-A401")]
        if any(len(rows) != ranks or len(set(rows)) != 1 for rows in report):
            raise ValueError(f"{log} lacks identical rezone evidence on all {ranks} ranks")
        rezone_results[mode] = {"ranks": ranks, "wall_s": elapsed, "log": log,
                                "sha256": sha(out / log), "evidence": [rows[0] for rows in report]}
    state_hashes = {p.name: sha(p) for p in (
        rezone_dir / "restart.txt", rezone_dir / "final-whole.txt",
        rezone_dir / "final-resumed.txt")}
    if (state_hashes["final-whole.txt"] != state_hashes["final-resumed.txt"] or
            rezone_results["rezone"]["evidence"] != rezone_results["resume"]["evidence"]):
        raise ValueError("fresh-process coronal rezone restart diverged")
    receipt["rezone"] = {"runs": rezone_results, "checkpoints_sha256": state_hashes}
    # Each rank owns a separate full tube replay in this test. Agreement
    # establishes rank-independent evaluation. It does not qualify particle
    # migration or a spatial decomposition of a single physical tube.
    receipt["exe_sha256"] = sha(exe)
    receipt["status"] = "PASS"
    pending = out / "coronal-transport.json.tmp"
    pending.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    pending.replace(out / "coronal-transport.json")
    print("\n".join(evidence))
    print(f"[BDAY-C403] PASS rank-independent full-tube results on one and four ranks, evidence={out}")
    print("\n".join(rezone_results["rezone"]["evidence"]))
    print(f"[BDAY-C405] PASS fresh four-rank restart matches the continuous one-rank state, evidence={rezone_dir}")


if __name__ == "__main__":
    main()
