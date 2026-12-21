#!/usr/bin/env python3
"""Prepare and run both declared HWM14 height branches for the 50 GOCE states."""

import argparse
import csv
from pathlib import Path
import re
import sys

from goce_hwm14_winds import (
    ALTITUDES, ANCHORS, RANKS, SCHEMA, STUDY, digest, load_design, read_json,
    render_case, reserved_rank_seeds, run, validate_hashes, write_json,
)


EPOCHS = tuple(f"two-orbits-{index:03d}" for index in range(1, 51))
LABELS = dict(zip(ALTITUDES, ("wgs84", "geopotential")))


def prepare(output, m3, roots, ledgers, first_seed):
    """Extend the verified wind-track inputs and retain the four prior wind runs."""
    if str(STUDY) not in sys.path:
        sys.path.insert(0, str(STUDY))
    from goce_snapshot_compare import evaluate
    from goce_hwm14_compare import read_runs

    # The established anchor comparison re-audits all seven native force
    # windows and confirms that both manifests use the identical wind track.
    _, historical_sources = read_runs(roots)
    historical_designs = [load_design(root) for root in roots]
    track_path = roots[0] / "wind-track.json"
    track = read_json(track_path)
    tracks = {(row["case"], row["altitude_convention"]): row for row in track}
    expected = {(epoch, altitude) for epoch in EPOCHS for altitude in ALTITUDES}
    if len(track) != len(expected) or tracks.keys() != expected:
        raise ValueError("The archived HWM14 tracks must each have all 50 GOCE states")

    campaign_path = m3 / "campaign.json"
    campaign = read_json(campaign_path)
    (entry,) = [r for r in campaign["runs"] if r["wall"] == "dria" and r["replicate"] == 1]
    reference = m3 / entry["path"]
    build_path = m3 / "build.json"
    manifest_path = reference / "run-manifest.json"
    manifest = read_json(manifest_path)
    build = read_json(build_path)
    original_deck = reference / "flight.in"
    wall = read_json(reference / "wall.json")
    verified_design = historical_designs[1]
    sources = dict(verified_design["source_sha256"])
    sources.update(historical_sources)
    sources[str(Path(__file__).resolve())] = digest(Path(__file__))

    # These files are already pinned by the original wind campaign. Require
    # the caller's baseline argument to resolve to that same archived study.
    if (verified_design["build"] != str(build_path) or verified_design["wall"] != wall
            or any(str(path) not in verified_design["source_sha256"]
                   for path in (campaign_path, manifest_path, original_deck))
            or manifest["executable_sha256"] != build["executable_sha256"]
            or (manifest["ranks_per_case"], manifest["threads_per_rank"]) != (RANKS, 1)):
        raise ValueError("The requested M3 setup differs from the verified wind setup")
    for root, design in zip(roots, historical_designs):
        run_manifest = read_json(root / "run-manifest.json")
        for field in ("executable_sha256", "mesh_sha256", "species_sha256", "wall"):
            if run_manifest[field] != manifest[field]:
                raise ValueError(f"Historical wind run disagrees with corotation on {field}")
        for job in design["jobs"]:
            base = reference / job["anchor"]
            if (job["baseline_conditions"] != str(base / "conditions.json")
                    or job["baseline_force"] != str(base / job["anchor"] / "PT/plots/force.json")):
                raise ValueError("The historical wind runs must use the same M3 baselines")

    pending = [(epoch, altitude) for epoch in EPOCHS if epoch not in ANCHORS for altitude in ALTITUDES]
    seed_ledgers = [campaign_path, *(root / "design.json" for root in roots), *ledgers]
    for path in seed_ledgers:
        sources[str(path)] = digest(path)
    reserved = reserved_rank_seeds(seed_ledgers)
    last_seed = first_seed + len(pending) * RANKS - 1
    if not 1 <= first_seed <= last_seed <= 2**31 - 1 or reserved.intersection(range(first_seed, last_seed + 1)):
        raise ValueError("Invalid or previously used MPI seed range")

    deck = original_deck.read_text()
    # The common application block carries wall/solver settings. Only case
    # velocity and the random stream should change from the archived deck.
    common = deck.split("  ! 2013-", 1)[0]
    common = common[common.index("#begin application"):].rstrip()
    blocks = {m[1]: m[0] for m in re.finditer(r"^  #begin case: (\S+)\n.*?^  #end case$", deck, re.M | re.S)}
    if set(blocks) != set(EPOCHS):
        raise ValueError("The archived DRIA flight deck lost a GOCE state")

    points = {}
    for epoch in EPOCHS:
        source = reference / epoch
        conditions_path = source / "conditions.json"
        sources[str(conditions_path)] = entry["conditions_sha256"][epoch]
        conditions = read_json(conditions_path)
        points[epoch] = conditions
        # Recheck every corotation run with the same audit as an AMPS launch,
        # including native components and all seven windows. Do not establish
        # a baseline from a force table whose inputs could not be verified.
        evaluate(source, dict(conditions, species_number_density_m3={
            f"{species}_NRLMSIS": number for species, number in conditions["species_number_density_m3"].items()
        }), mpi_ranks=RANKS, wall=wall, deck_path=original_deck, deck_sha256=entry["deck_sha256"],
            mesh_sha256=campaign["mesh_sha256"], require_components=True)
        plot = source / epoch / "PT/plots"
        for file in ("force.json", "force-history.jsonl", "force-components.jsonl"):
            path = plot / file
            sources[str(path)] = digest(path)
        if any(tracks[epoch, altitude]["utc"] != conditions["utc"] for altitude in ALTITUDES):
            raise ValueError(f"HWM14 and GOCE timestamps disagree at {epoch}")
    validate_hashes(sources)

    output.mkdir()
    jobs, cards = [], []
    keep = ("simulated_density_kg_m3", "species_number_density_m3", "along_grf", "mass_kg", "wall_K",
            "alpha", "mesh_sha256", "msis_result", "utc")
    for index, (epoch, altitude) in enumerate(pending):
        name = f"hwm14-{LABELS[altitude]}-{epoch[-3:]}"
        seed = first_seed + RANKS * index
        point = points[epoch]
        velocity = tracks[epoch, altitude]["flow_grf_m_s"]
        conditions = {key: point[key] for key in keep}
        conditions.update(flow_grf_m_s=velocity, cases={name: seed},
                          atmosphere=f"Conditional HWM14 neutral wind sensitivity, {altitude}")
        folder = output / name
        folder.mkdir()
        path = folder / "conditions.json"
        write_json(path, conditions)
        sources[str(path)] = digest(path)
        cards.append(render_case(name, blocks[epoch], velocity, point["msis_result"]["Tn"], seed))
        baseline = reference / epoch
        jobs.append({"case": name, "anchor": epoch, "variant": altitude,
                     "rank_seeds": list(range(seed, seed + RANKS)),
                     "baseline_force": str(baseline / epoch / "PT/plots/force.json"),
                     "baseline_conditions": str(baseline / "conditions.json")})
    (output / "flight.in").write_text("! GOCE HWM14 wind sensitivity at 50 archived states\n"
                                     + common + "\n\n" + "\n\n".join(cards) + "\n#end application\n")
    with (output / "epochs.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("case",))
        writer.writerows((job["case"],) for job in jobs)
    (output / "wind-track.json").write_bytes(track_path.read_bytes())
    for name in ("flight.in", "epochs.csv", "wind-track.json"):
        path = output / name
        sources[str(path)] = digest(path)
    write_json(output / "design.json", {
        "schema": SCHEMA, "build": str(build_path), "wall": wall, "ranks": RANKS,
        "altitude_conventions": ALTITUDES, "epoch_grid": EPOCHS,
        "native_nrl_altitude_datum": "undocumented in the archived release",
        "source_sha256": sources, "jobs": jobs, "historical_runs": [str(root) for root in roots],
        "verification": verified_design["verification"],
    })
    print(f"Prepared {len(jobs)} new wind cases and audited four existing cases and 50 baselines.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True, dest="command")
    setup = commands.add_parser("prepare")
    setup.add_argument("output", type=Path)
    setup.add_argument("m3", type=Path)
    setup.add_argument("wgs84", type=Path)
    setup.add_argument("geopotential", type=Path)
    setup.add_argument("--seed-ledger", type=Path, default=[], action="append")
    setup.add_argument("--first-seed", type=int, required=True)
    launch = commands.add_parser("run")
    launch.add_argument("output", type=Path)
    launch.add_argument("--lanes", type=int, default=3)
    args = parser.parse_args()
    output = args.output.resolve()
    if args.command == "prepare":
        prepare(output, args.m3.resolve(), [args.wgs84.resolve(), args.geopotential.resolve()],
                [path.resolve() for path in args.seed_ledger], args.first_seed)
    else:
        raise SystemExit(run(output, args.lanes))


if __name__ == "__main__":
    main()
