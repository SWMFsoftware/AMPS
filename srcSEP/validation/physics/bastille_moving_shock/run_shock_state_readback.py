"""Audit the piston density and jump readback without changing the evolved state."""

import argparse
from contextlib import redirect_stdout
import csv
from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import time

from run_candidate_piston import DESIGN, ROOT, run, sha
from shock_state_readback import STENCILS, UnsupportedShock, balance, centroid_speed, local_limits


HERE = Path(__file__).resolve().parent
PERMEABILITY_N_PER_A2 = 1.25663706212e-6


def read_csv(path, expected_sha):
    # Bind the exact bytes that are parsed to the generating run. A
    # modified output must not silently replace a member of the hierarchy.
    encoded = path.read_bytes()
    if sha256(encoded).hexdigest() != expected_sha:
        raise ValueError(f"unverified piston artifact: {path}")
    return list(csv.DictReader(encoded.decode().splitlines()))


def audit(piston_dir, verify):
    design = json.loads(DESIGN.read_text())
    parent_path = piston_dir / "receipt.json"
    parent_bytes = parent_path.read_bytes()
    parent = json.loads(parent_bytes)
    if parent["status"] != "PASS" or parent["design_sha256"] != sha(DESIGN):
        raise ValueError("piston receipt has no successful run of the expected deck")
    want_levels = design["numerics"]["cells"]
    if verify:
        want_levels = want_levels[:1]
        scales = design["ambient"]["density_scales"][:1]
    else:
        want_levels = [*want_levels, 2*want_levels[-1]]
        scales = design["ambient"]["density_scales"]
        if parent.get("piston_numerics", {}).get("cfl") == design["numerics"]["cfl"]/2:
            want_levels = want_levels[-1:]
    expected = {f"{name}-density{n}-n{cells}" for name in design["hypotheses"]
                for n in scales for cells in want_levels}
    if sorted(c["label"] for c in parent["cases"]) != sorted(expected):
        raise ValueError("missing expected piston grid, density or trajectory")
    gamma = design["ambient"]["gamma"]
    cadence = design["numerics"]["cadence_s"]
    epochs = design["time_s"][1:]
    results = []
    for case in parent["cases"]:
        directory = piston_dir / case["label"]
        track = read_csv(directory / "timeline.csv", case["timeline_sha256"])
        profiles = read_csv(directory / "profiles.csv", case["profiles_sha256"])
        for epoch in epochs:
            selected = [i for i, row in enumerate(track) if float(row["epoch_s"]) == epoch]
            if len(selected) != 1:
                raise ValueError("missing or duplicate centroid at the requested cut")
            index = selected[0]
            old = track[index]
            profile = [p for p in profiles if float(p["epoch_s"]) == epoch]
            n = int(case["label"].rsplit("-n", 1)[1])
            if len(profile) != n:
                raise ValueError("incomplete piston profile")
            record = {"case": case["label"], "epoch_s": epoch, "legacy": old, "stencils": {}}
            for stencil in STENCILS:
                try:
                    if int(old["zone_count"]) != 1:
                        raise UnsupportedShock("centroid is not an isolated viscosity zone")
                    radius = float(old["detected_shock_m"])
                    (up, up_scatter), (down, down_scatter) = local_limits(profile, radius, stencil)
                    speed, left, right = centroid_speed(track, index, cadence)
                    jump = balance(up, down, speed, gamma, PERMEABILITY_N_PER_A2)
                    record["stencils"][stencil] = {
                        "status": "diagnostic", "upstream_si": asdict(up), "downstream_si": asdict(down),
                        "maximum_fit_residual_si": {"upstream": up_scatter, "downstream": down_scatter},
                        "centroid_speed_m_s": speed, "adjacent_secants_m_s": [left, right],
                        **jump,
                    }
                except UnsupportedShock as error:
                    record["stencils"][stencil] = {"status": "SKIP", "reason": str(error)}
            results.append(record)
    if verify:
        # The analytic test independently verifies values. This assertion
        # also ensures the solver outputs exercised the complete reader.
        for trajectory in design["hypotheses"]:
            result = next(r for r in results if r["case"].startswith(trajectory)
                          and r["epoch_s"] == epochs[-1])
            if any(item["status"] != "diagnostic" for item in result["stencils"].values()):
                raise ValueError(f"{trajectory} did not exercise both live profile readbacks")
    return {
        "schema": "bastille-piston-shock-readback-v1",
        "event_admission": "SKIP",
        "source_revision": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "piston_receipt_sha256": sha256(parent_bytes).hexdigest(),
        "piston_numerics": parent.get(
            "piston_numerics", {"cells": want_levels, "cfl": design["numerics"]["cfl"]}),
        "inputs_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                          (DESIGN, Path(__file__).resolve(), HERE / "shock_state_readback.py",
                           HERE / "test_shock_state_readback.py")},
        "stencils": STENCILS, "snapshots": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--piston", type=Path)
    mode.add_argument("--verify", action="store_true")
    arg = parser.parse_args()
    start = time.monotonic()
    arg.output.mkdir(parents=True, exist_ok=False)
    piston = arg.piston
    if arg.verify:
        check = subprocess.run([sys.executable, "-B", str(HERE / "test_shock_state_readback.py"), "-v"],
                               cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                               text=True, timeout=60)
        (arg.output / "analytic.log").write_text(check.stdout)
        if check.returncode:
            raise SystemExit(check.stdout)
        print("[BDAY-READBACK01] PASS analytic_shock_and_refusals")
        piston = arg.output / "piston"
        # The nested solver run has its own registered check. Keep its
        # receipt and console output without counting it again here.
        with (arg.output / "piston-verify.log").open("w") as log, redirect_stdout(log):
            run(piston, verify=True)
    receipt = audit(piston, arg.verify)
    receipt["wall_s"] = time.monotonic()-start
    receipt["verification"] = "PASS" if arg.verify else "diagnostic"
    path = arg.output / "shock-readback.json"
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(receipt, indent=2, allow_nan=False)+"\n")
    temp.replace(path)
    if arg.verify:
        print("[BDAY-READBACK02] PASS linked_spherical_piston_profile_readback")
