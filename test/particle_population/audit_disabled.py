#!/usr/bin/env python3
"""Independent particle-weight check for a completed, unchanged lunar Table run.

Read the physical cell volumes and the two *separate* species balances.
The face writer reports solver weights. The surface and spectrum products
already count physical particles. Applying the conversion a second time
would make the budgets depend on the choice of numerical units.

This is a regression and scorer test for the fixed central patch. It refuses
an adaptive run. Such a run requires actual per-marker weights at every
event and cannot infer those from the launch weight or sparse snapshots.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path

SPECIES = {"electron": ("e", -1), "proton": ("i", 1)}
FACES = {a + "-" + side for a in "xyz" for side in ("min", "max")}
FLUX = ("step time_s face species direction macro_count represented_number "
        "charge_norm px_norm py_norm pz_norm kinetic_norm").split()
TOL = 2e-13


def require(ok, why):
    if not ok:
        raise ValueError(why)


def rows(path, delimiter=","):
    with path.open(newline="") as stream:
        table = csv.DictReader(stream, delimiter=delimiter)
        names = table.fieldnames
        require(names and len(set(names)) == len(names), "invalid header")
        if delimiter == "\t":
            require(names == FLUX, "flux schema")
        for row in table:
            require(None not in row and None not in row.values(), "incomplete record")
            yield row


def complete(keys, expected, label):
    """Detect omissions and duplicates independently, including zero-work files."""
    seen = set()
    for key in keys:
        require(key not in seen, "duplicate " + label)
        seen.add(key)
    require(seen == expected, "missing or unexpected " + label)


def tiling(length, patch, base):
    """Geometry in metres. Remove covered coarse parents before adding fine cells."""
    coarse = length / base
    size = round(patch / coarse)
    require(0 < size < base and size * coarse == patch and (base - size) % 2 == 0,
            "unaligned central patch")
    leaves = set()
    for n, h in ((base, coarse), (2 * size, coarse / 2)):
        centres = [(i + .5 - n / 2) * h for i in range(n)]
        for xyz in itertools.product(centres, repeat=3):
            if n == base and h == coarse and max(map(abs, xyz)) < patch / 2:
                continue
            leaves.add((*xyz, h))
    return leaves


def flux_row(row, marker, dt):
    require(list(row) == FLUX, "flux schema")
    species, face, direction = (row[k] for k in ("species", "face", "direction"))
    step, count = int(row["step"]), int(row["macro_count"])
    require(species in SPECIES and direction in ("in", "out") and face in FACES,
            "invalid event key")
    require(count >= 0 and math.isclose(float(row["time_s"]), step * dt, rel_tol=TOL),
            "invalid count or clock")
    w = float(row["represented_number"])
    require(math.isclose(w, marker * count, rel_tol=TOL), "face weight units")
    require(math.isclose(float(row["charge_norm"]), w * SPECIES[species][1], rel_tol=TOL),
            "species charge sign")
    return (step, species, face, direction), w if direction == "in" else -w


def unique(log, prefix):
    entries = [s.split() for s in log if s.startswith(prefix + " ")]
    require(len(entries) == 1, "missing or duplicate " + prefix)
    return dict(pair.split("=", 1) for pair in entries[0] if "=" in pair)


def audit(wake):
    manifest = json.loads((wake / "run_manifest.json").read_text())
    receipt = json.loads((wake / "exit.json").read_text())
    require(receipt["returncode"] == 0 and manifest["body"], "unfinished sphere run")
    deck = (wake / "run.in").read_bytes()
    require(hashlib.sha256(deck).hexdigest() == manifest["input_sha256"], "input hash")
    cfg = dict(tuple(s.strip() for s in line.split("=", 1))
               for line in deck.decode().splitlines() if "=" in line and not line.startswith("!"))
    log = (wake / "stdout.log").read_text().splitlines()
    require(cfg["particle_population"] == "none" and
            unique(log, "ECSIM_AMR_POLICY_V1")["particle_population"] == "none",
            "requires unchanged population")
    unit = float(unique(log, "LUNAR_PILOT_SETUP")["marker_weight_unit"])
    marker = float(unique(log, "WIND_CONFIGURATION")["weight_f"])
    n = int(cfg["base_cells"])
    length = float(cfg["box_width_km"]) * 1000
    mesh = tiling(length, float(cfg["refined_width_km"]) * 1000, n)
    # Density is given per cubic centimetre. Counts per fine cell define
    # a weight independent of the runtime's internal unit receipt.
    launch = float(cfg["density_cm3"]) * 1e6 * (length / (2*n))**3 / int(cfg["markers_per_fine_cell"])
    require(0 < unit < math.inf and math.isclose(unit * marker, launch, rel_tol=TOL),
            "normalization or marker weight")
    last = int(cfg["steps"])
    interval = int(cfg["sample_every"])
    require(last > 0 and interval > 0 and last % interval == 0, "invalid sample clock")
    steps = range(0, last + 1, interval)
    ranks = range(receipt["mpi_processes"])
    complete((p.name for p in wake.glob("plasma-*-r*.csv")),
             {f"plasma-{k}-r{r}.csv" for k in steps for r in ranks}, "rank or sample")
    hits = [line.split()[1:] for line in log if line.startswith("WIND_SPHERE_STEP ")]
    require([int(a[0]) for a in hits] == list(range(last + 1)), "missing sphere event")
    # Use every face, both directions, including an entrant that leaves
    # through another face during the very same step.
    flux = [flux_row(row, marker, float(cfg["step_s"]))
            for row in rows(wake / "boundary-flux.tsv", "\t")]
    complete((k for k, w in flux),
             set(itertools.product(range(1, last+1), SPECIES, FACES, ("in", "out"))), "flux key")
    initial = {}
    worst = 0.
    for step in steps:
        cells = [row for r in ranks for row in rows(wake / f"plasma-{step}-r{r}.csv")]
        complete((tuple(float(row[d]) for d in ("x_m", "y_m", "z_m", "width_m"))
                  for row in cells), mesh, "leaf")
        spectrum = list(rows(wake / f"spectrum-{step}.csv"))
        surface = list(rows(wake / f"surface-{step}.csv"))
        for j, (species, (short, sign)) in enumerate(SPECIES.items(), 1):
            inventory = math.fsum(float(r[short + "_density_m3"]) * float(r["width_m"])**3
                                  for r in cells)
            count = sum(int(r[short + "_markers"]) for r in cells)
            require(math.isclose(inventory, count * launch, rel_tol=TOL), "species inventory")
            bins = [float(r["represented_particles"]) for r in spectrum if r["species"] == species]
            require(len(bins) == 66 and math.isclose(math.fsum(bins), inventory, rel_tol=1e-12),
                    "spectrum total")
            areas = [float(r["area_m2"]) * float(r["fluence_m2_inverse"])
                     for r in surface if r["species"] == species]
            collected = math.fsum(areas)
            require(len(areas) == 288 and math.isclose(collected, int(hits[step][j]) * launch,
                                                      rel_tol=TOL), "surface total")
            require(math.isclose(collected, sign * float(hits[step][j+2]) * unit, rel_tol=TOL),
                    "signed absorbed charge")
            if step == 0:
                initial[species] = inventory
            transfers = [w * unit for (k, s, _, _), w in flux if k <= step and s == species]
            # Scale with gross activity. Net transport can pass through zero.
            scale = initial[species] + math.fsum(map(abs, transfers)) + collected
            defect = math.fsum([inventory, -initial[species], collected, -math.fsum(transfers)])
            require(scale > 0 and abs(defect) <= TOL * scale, "physical budget")
            worst = max(worst, abs(defect) / scale)
    return dict(status="PASS", species_samples=len(steps)*2, faces=len(flux),
                leaves=len(mesh), max_scaled_defect=worst, weight_per_marker=launch)


def controls(wake):
    """Inject faults only in memory. Verify each specific rejection reason."""
    row = next(x for x in rows(wake / "boundary-flux.tsv", "\t") if int(x["macro_count"]))
    dt = float(row["time_s"]) / int(row["step"])
    marker = float(row["represented_number"]) / int(row["macro_count"])
    changed = "proton" if row["species"] == "electron" else "electron"
    planted = [
        ("duplicate leaf", lambda: complete([1, 1], {1}, "leaf")),
        ("missing or unexpected rank or sample", lambda: complete([0], {0, 1}, "rank or sample")),
        ("missing or unexpected flux key", lambda: complete([1, 3], {1, 2, 3}, "flux key")),
        ("flux schema", lambda: flux_row(dict(row, extra=""), marker, dt)),
        ("species charge sign", lambda: flux_row(dict(row, species=changed), marker, dt)),
        ("face weight units", lambda: flux_row(dict(row, represented_number="0"), marker, dt)),
    ]
    for reason, replay in planted:
        try:
            replay()
        except ValueError as exc:
            require(str(exc) == reason, "unexpected rejection " + str(exc))
        else:
            raise ValueError("fault escaped " + reason)
    return [reason for reason, _ in planted]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wake", type=Path, nargs="+")
    args = parser.parse_args()
    report = {str(wake): audit(wake) for wake in args.wake}
    report["expected_rejections"] = controls(args.wake[0])
    print(json.dumps(report, indent=2, sort_keys=True))
