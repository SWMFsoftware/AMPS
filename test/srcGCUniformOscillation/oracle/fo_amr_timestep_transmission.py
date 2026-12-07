"""Measure oblique transmission after a rejected oblique return-window screen."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

from fo_amr_separated_wave import DOMAINS, SCREEN_LIMIT, SETUPS, WIDTHS, case_dir, case_path, digest, read, stamp
from fo_amr_timestep import STEPS, parent_check, uniform_measure
from fo_amr_vacuum_wave import CENTER, Geometry, Maxwell, fresh, write_json
from fo_amr_vacuum_wave_score import history_checks, peak, read_histories, scorer_control, transmission

CARD = "5b81ccf0cc46e75a1f11fa7d2770ea37c604bcbe7d472732773e4e9d5cad0ec3"


def freeze(root, parent):
    diagnostic = root / "diagnostic-oblique"
    parent_check(root, parent)
    if digest(diagnostic / "card.md") != CARD:
        raise ValueError("Wrong prospective transmission protocol")
    screen = root / "A" / "uniform-screen.json"
    receipt = read(screen)
    uniform, hashes = uniform_measure(root)
    if (receipt["admitted"] or receipt["hashes"] != hashes or uniform != receipt["backgrounds"] or
            max(x for row in uniform.values() for x in row.values()) <= SCREEN_LIMIT or
            (root / "oblique-lock.json").exists() or any((root / "A").glob("*/mixed-*"))):
        raise ValueError("Expected a complete rejected formal oblique readiness record")
    lock = diagnostic / "transmission-lock.json"
    write_json(lock, {"time_utc": stamp(), "setup": asdict(SETUPS["A"]), "card_sha256": CARD,
                      "uniform_screen_sha256": digest(screen)})


def run_arm(root, domain, width):
    diagnostic = root / "diagnostic-oblique"
    lock = diagnostic / "transmission-lock.json"
    if digest(diagnostic / "card.md") != read(lock)["card_sha256"]:
        raise ValueError("Transmission-only protocol changed after freeze")
    setup = SETUPS["A"].domain(domain)
    started = stamp()
    case_dir(diagnostic, "A", domain).mkdir(parents=True, exist_ok=True)
    mesh = Geometry("mixed", width, setup.length, setup.first, setup.far)
    model = Maxwell(mesh, setup.packet(), (setup.up, setup.down))
    write_json(case_path(diagnostic, "A", domain, "mixed", width), {
        "topology": model.topology, "diagnostic_faults": model.diagnostic_faults(),
        "degrees": [len(t[1]) for t in model.trace], "leaves": len(mesh.leaves),
        "setup": asdict(setup), "start_utc": started, "selection_sha256": digest(lock)})
    for steps in STEPS:
        output = fresh(case_path(diagnostic, "A", domain, "mixed", width, steps))
        print(f"1/{steps} {output}", flush=True)
        model.advance(steps, output, setup.end_time)


def run(root, parent, jobs):
    freeze(root, parent)

    def launch(task):
        domain, width = task
        log = root / "diagnostic-oblique" / f"{domain}-{width}.log"
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        with log.open("xb") as stream:
            subprocess.run([sys.executable, "-B", __file__, str(root), "arm", domain, str(width)],
                           stdout=stream, stderr=subprocess.STDOUT, env=env, check=True)

    # Both primary grid widths start first so the common-window comparison
    # can be independently checked while the separate domain controls run.
    with ThreadPoolExecutor(max_workers=jobs) as executor:
        list(executor.map(launch, [(d, n) for d in DOMAINS for n in WIDTHS]))


def score(root):
    diagnostic = root / "diagnostic-oblique"
    lock = diagnostic / "transmission-lock.json"
    lock_record = read(lock)
    screen = root / "A" / "uniform-screen.json"
    if lock_record["uniform_screen_sha256"] != digest(screen) or lock_record["card_sha256"] != CARD:
        raise ValueError("Changed readiness record or diagnostic protocol")
    _, input_hashes = uniform_measure(root)
    if input_hashes != read(screen)["hashes"]:
        raise ValueError("Changed screened control inputs")
    setup = SETUPS["A"]
    packet = setup.packet()
    data, histories, topology = {}, {}, {}
    for domain in DOMAINS:
        f, h, m = read_histories(case_dir(diagnostic, "A", domain), [("mixed", n) for n in WIDTHS],
                                 [setup.angle], setup.end_time, STEPS)
        expected = asdict(setup.domain(domain))
        for meta in m.values():
            if (meta["setup"] != expected or meta["selection_sha256"] != digest(lock)
                    or meta["start_utc"] <= lock_record["time_utc"]):
                raise ValueError("Transmission run disagrees with frozen geometry or time")
        data[domain] = f
        histories.update({f"{domain}/{k}": v for k, v in h.items()})
        topology.update({f"{domain}/{k}": v for k, v in m.items()})
    uniform, _, _ = read_histories(case_dir(root, "A", "primary"), [("uniform", n) for n in (8, 16, 32)],
                                    [setup.angle], setup.end_time, STEPS)
    rows = {}
    for steps in STEPS:
        t = np.arange(setup.end_time * steps + 1) * (1 / steps)
        inc, _, tx = setup.windows(t)
        incident = peak(packet.analytic(setup.up, t[inc]))
        physical = packet.analytic(setup.down, t[tx])
        # Preserve the same launch spectrum and spatial phase. Replace each
        # continuous-time frequency with its exact midpoint phase per step.
        omega = 2 * steps * np.arctan(packet.w / (2 * steps))
        phase = packet.amplitude * np.exp(1j * packet.k * (setup.down - CENTER))
        midpoint = np.exp(-1j * np.outer(t[tx], omega)) @ phase
        for width in WIDTHS:
            for p, pol in enumerate(("TE", "TM")):
                mixed, period, far = (data[x]["mixed", width, setup.angle, steps][tx, 1, p] for x in DOMAINS)
                differences = {"period": mixed - period, "far_interface": period - far}
                rows[f"{width}-{steps}-{pol}"] = {
                    "continuum": transmission(mixed, physical), "midpoint": transmission(mixed, midpoint),
                    "midpoint_vs_continuum": transmission(midpoint, physical),
                    "uniform_coarse": transmission(mixed, uniform["uniform", width, setup.angle, steps][tx, 1, p]),
                    "uniform_fine": transmission(mixed, uniform["uniform", 2 * width, setup.angle, steps][tx, 1, p]),
                    "domain_peak_over_incident": {k: peak(d) / incident for k, d in differences.items()},
                    "domain_l2_over_transmitted": {
                        k: float(np.linalg.norm(d) / np.linalg.norm(physical)) for k, d in differences.items()}}
    checks = history_checks(histories, topology, scorer_control())
    return {"checks": checks, "histories": histories, "rows": rows, "oblique_reflection": "SKIPPED",
            "formal_waveform_qualification": "SKIPPED"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="formal timestep campaign root")
    actions = parser.add_subparsers(dest="command", required=True)
    runner = actions.add_parser("run")
    runner.add_argument("parent", type=Path)
    runner.add_argument("--jobs", type=int, default=3)
    worker = actions.add_parser("arm")
    worker.add_argument("domain", choices=DOMAINS)
    worker.add_argument("width", type=int, choices=WIDTHS)
    actions.add_parser("score").add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command == "run":
        run(args.root, args.parent, args.jobs)
    elif args.command == "arm":
        run_arm(args.root, args.domain, args.width)
    else:
        result = score(args.root)
        write_json(args.output, result)
        return int(not all(result["checks"].values()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
