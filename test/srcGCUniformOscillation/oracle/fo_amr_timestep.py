"""Repeat the selected planar AMR vacuum packet with two finer timesteps."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
from datetime import datetime, timezone
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

from fo_amr_separated_wave import (
    DOMAINS, SCREEN_LIMIT, SETUPS, UNIFORM, WIDTHS, case_dir, case_path,
    digest, read, stamp, verify_lock,
)
from fo_amr_separated_wave_score import compare
from fo_amr_vacuum_wave import Geometry, Maxwell, fresh, write_json
from fo_amr_vacuum_wave_score import read_histories

STEPS = (160, 320)
PARENT_LOCK = "08365b28880c96e2c60054725f9fa02753db2641041598ad0796c77bb66ee618"
PARENT_RESULT = "635ede5ba68dd9e7f15ef6db25c7693c968c89f2720c819aca6266e674bbee48"
CARD = "741ac8bb155f6b452b107d909a80f8cad515b0d399b94edf61d4331d00ee3634"


def parent_check(root, parent):
    # Keep the source validating the old lock unchanged. A new lock records
    # fresh uniform traces at the new timesteps under the same selected setup.
    if digest(root / "card.md") != CARD or digest(parent / "result.json") != PARENT_RESULT:
        raise ValueError("Changed preregistration or parent score")
    if verify_lock(parent, "A") != PARENT_LOCK:
        raise ValueError("Changed parent selection")


def run_arm(root, name, domain, arm, width):
    config = SETUPS[name].domain(domain)
    allowed = (width in WIDTHS if arm == "mixed" else domain == "primary" and width in UNIFORM)
    if not allowed:
        raise ValueError("Unregistered mesh")
    lock = verify_lock(root, name) if name != "normal" and arm == "mixed" else None
    started = stamp()
    case_dir(root, name, domain).mkdir(parents=True, exist_ok=True)
    mesh = Geometry(arm, width, config.length, config.first, config.far)
    model = Maxwell(mesh, config.packet(), (config.up, config.down))
    write_json(case_path(root, name, domain, arm, width), {
        "topology": model.topology, "diagnostic_faults": model.diagnostic_faults(),
        "degrees": [len(t[1]) for t in model.trace], "leaves": len(mesh.leaves),
        "setup": asdict(config), "start_utc": started, "selection_sha256": lock})
    for steps in STEPS:
        output = fresh(case_path(root, name, domain, arm, width, steps))
        print(f"{datetime.now(timezone.utc).isoformat()} 1/{steps} {output}", flush=True)
        model.advance(steps, output, config.end_time)


def uniform_measure(root):
    setup = SETUPS["A"]
    fields, _, meta = read_histories(
        case_dir(root, "A", "primary"), [("uniform", n) for n in UNIFORM],
        [setup.angle], setup.end_time, STEPS)
    if any(m["setup"] != asdict(setup) for m in meta.values()):
        raise ValueError("Wrong geometry in uniform background control")
    result = {}
    paths = [root / "card.md"]
    for width in UNIFORM:
        paths.append(case_path(root, "A", "primary", "uniform", width))
        for steps in STEPS:
            paths.append(case_path(root, "A", "primary", "uniform", width, steps))
            upstream = fields["uniform", width, setup.angle, steps][:, 0, :]
            t = np.arange(len(upstream)) / steps
            incident, reflected, _ = setup.windows(t)
            ratios = np.max(abs(upstream[reflected]), axis=0) / np.max(abs(upstream[incident]), axis=0)
            if not np.isfinite(ratios).all():
                raise ValueError("Unresolved uniform incident or return amplitude")
            result[f"{width}-{steps}"] = dict(zip(("TE", "TM"), map(float, ratios)))
    return result, {str(p.relative_to(root)): digest(p) for p in paths}


def lock_selection(root):
    if any((root / "A").glob("*/mixed-*")):
        raise ValueError("The uniform controls must precede mixed propagation")
    backgrounds, hashes = uniform_measure(root)
    worst = max(x for row in backgrounds.values() for x in row.values())
    admitted = worst <= SCREEN_LIMIT
    receipt = root / "A" / "uniform-screen.json"
    write_json(receipt, {"name": "A", "setup": asdict(SETUPS["A"]), "backgrounds": backgrounds,
                         "max_background": worst, "admitted": admitted, "time_utc": stamp(),
                         "hashes": hashes, "limit": SCREEN_LIMIT, "parent_lock_sha256": PARENT_LOCK})
    if admitted:
        code = ("fo_amr_timestep.py", "fo_amr_separated_wave.py", "fo_amr_separated_wave_score.py",
                "fo_amr_vacuum_wave.py", "fo_amr_vacuum_wave_score.py", "fo_amr_cochain_transfer.py")
        hashes[str(receipt.relative_to(root))] = digest(receipt)
        write_json(root / "oblique-lock.json", {
            "name": "A", "setup": asdict(SETUPS["A"]), "parent_lock_sha256": PARENT_LOCK,
            "time_utc": stamp(), "mixed_records_present": False, "hashes": hashes,
            "source_hashes": {f: digest(Path(__file__).resolve().with_name(f)) for f in code}})
    return admitted


def compare_campaign(root, parent):
    parent_check(root, parent)
    backgrounds, hashes = uniform_measure(root)
    worst = max(x for row in backgrounds.values() for x in row.values())
    screen = read(root / "A" / "uniform-screen.json")
    if ((screen["backgrounds"], screen["max_background"], screen["hashes"]) != (backgrounds, worst, hashes)
            or screen["admitted"] != (worst <= SCREEN_LIMIT)):
        raise ValueError("Changed uniform screening data")
    normal = compare(root, "normal", STEPS)
    if screen["admitted"]:
        if read(root / "oblique-lock.json")["parent_lock_sha256"] != PARENT_LOCK:
            raise ValueError("Wrong parent for selected oblique geometry")
        oblique = compare(root, "A", STEPS)
    else:
        if (root / "oblique-lock.json").exists() or any((root / "A").glob("*/mixed-*")):
            raise ValueError("Oblique mixed propagation lacks its uniform control")
        oblique = {"checks": {"reflection": "SKIPPED"}}
    for result in (normal, oblique):
        if "rows" not in result:
            continue
        result["transmission_refinement_by_timestep"] = {}
        for steps in STEPS:
            result["transmission_refinement_by_timestep"][str(steps)] = {
                pol: (
                    "PASS" if result["rows"][f"16-{steps}-{pol}"]["mixed_vs_continuum"]["relative_waveform_l2"]
                    < result["rows"][f"8-{steps}-{pol}"]["mixed_vs_continuum"]["relative_waveform_l2"] else "FAIL")
                for pol in ("TE", "TM")}
    return {"normal": normal, "oblique": oblique, "steps_per_time": STEPS, "parent_result_sha256": PARENT_RESULT,
            "linked_amr_wave_and_particles": "SKIPPED"}


def run_campaign(root, parent, jobs):
    parent_check(root, parent)

    def launch(task):
        name, domain, arm, width = task
        log = root / f"{name}-{domain}-{arm}-{width}.log"
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        with log.open("xb") as stream:
            subprocess.run([sys.executable, "-B", __file__, str(root), "arm", name, domain, arm, str(width)],
                           stdout=stream, stderr=subprocess.STDOUT, env=env, check=True)

    def mixed(name):
        return [(name, domain, "mixed", width) for width in WIDTHS for domain in DOMAINS]

    with ThreadPoolExecutor(max_workers=jobs) as executor:
        references = [executor.submit(launch, (angle, "primary", "uniform", n))
                      for angle in ("A", "normal") for n in UNIFORM]
        main = [executor.submit(launch, task) for task in mixed("normal")]
        for reference in references[:len(UNIFORM)]:
            reference.result()
        if lock_selection(root):
            main.extend(executor.submit(launch, task) for task in mixed("A"))
        for future in references[len(UNIFORM):] + main:
            future.result()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run")
    run.add_argument("parent", type=Path)
    run.add_argument("--jobs", type=int, default=4)
    arm = sub.add_parser("arm")
    arm.add_argument("name", choices=("normal", "A"))
    arm.add_argument("domain", choices=DOMAINS)
    arm.add_argument("arm", choices=("mixed", "uniform"))
    arm.add_argument("width", type=int)
    score = sub.add_parser("score")
    score.add_argument("parent", type=Path)
    score.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command == "run":
        run_campaign(args.root, args.parent, args.jobs)
    elif args.command == "arm":
        run_arm(args.root, args.name, args.domain, args.arm, args.width)
    else:
        result = compare_campaign(args.root, args.parent)
        write_json(args.output, result)
        checks = {key: result[key]["checks"] for key in ("normal", "oblique")}
        print(checks, flush=True)
        return int(any("FAIL" in c.values() for c in checks.values()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
