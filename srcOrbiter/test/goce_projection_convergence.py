#!/usr/bin/env python3
"""Compare the production pixel-center raster with GEOS on the two-orbit GOCE arc."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import subprocess
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tool"))
from goce_drag_area_decomposition import geos_silhouette_areas, mesh_triangles


PIXELS = (250, 500, 1000, 2000, 4000, 8000)
TOLERANCE_PERCENT = 0.1
CORRECTED_DEFAULT_PIXELS = 4000


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raster_test_executable", type=Path)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("decomposition_table", type=Path,
                        help="drag-area.csv from the audited two-orbit decomposition")
    parser.add_argument("output", type=Path, help="fresh output directory")
    args = parser.parse_args()

    with args.decomposition_table.open(newline="") as f:
        dria = [r for r in csv.DictReader(f) if r["model"] == "dria"]
    records = {r["case"]: r for r in dria}
    if len(dria) != 50 or set(records) != {f"two-orbits-{i:03d}" for i in range(1, 51)}:
        raise ValueError("All 50 two-orbit reference directions are required")
    velocities = {case: np.array([float(row[f"flow_{axis}_m_s"]) for axis in "xyz"])
                  for case, row in records.items()}
    directions = {case: v / np.linalg.norm(v) for case, v in velocities.items()}
    mesh = mesh_triangles(args.mesh)
    areas, version = geos_silhouette_areas(mesh, directions)
    for case, row in records.items():
        if not math.isclose(areas[case], float(row["polygon_union_area_m2"]), rel_tol=2e-10):
            raise ValueError(f"The independent GEOS union disagrees with the archive for {case}")

    requests = [(case, n) for case in records for n in PIXELS]
    original_mesh = "\n".join(" ".join(format(x, ".17g") for x in t.ravel()) for t in mesh)
    input_lines = [str(len(mesh)), original_mesh, str(len(requests))]
    input_lines.extend(f"{n} " + " ".join(format(x, ".17g") for x in velocities[case])
                       for case, n in requests)
    executable = args.raster_test_executable.resolve(strict=True)
    fixture = subprocess.run([str(executable)], capture_output=True, check=True, text=True)
    result = subprocess.run([str(executable), "--stdin"], input="\n".join(input_lines) + "\n",
                            capture_output=True, check=True, text=True)
    lines = result.stdout.splitlines()
    if len(lines) != len(requests):
        raise ValueError("The production raster returned the wrong number of cases")
    values = []
    for (case, resolution), line in zip(requests, lines):
        n, hits, area = line.split()
        area, hits = float(area), int(hits)
        if int(n) != resolution or not 0 < hits <= resolution**2 or not math.isfinite(area) or area <= 0:
            raise ValueError(f"Invalid raster result for {case} at {resolution}")
        legacy = float(records[case]["projected_area_m2"])
        values.append(dict(case=case, pixels=resolution, center_count=hits,
                           pixel_center_m2=area, geos_union_m2=areas[case], legacy_m2=legacy,
                           pixel_center_relative_error_pct=100*(area/areas[case]-1),
                           legacy_relative_error_pct=100*(legacy/areas[case]-1)))

    summaries = {}
    for resolution in PIXELS:
        signed = [row["pixel_center_relative_error_pct"] for row in values if row["pixels"] == resolution]
        absolute = sorted(abs(x) for x in signed)
        summaries[resolution] = dict(signed_mean_percent=statistics.mean(signed),
                                     rms_percent=math.sqrt(statistics.mean(x*x for x in signed)),
                                     max_absolute_percent=absolute[-1])
    legacy = [row["legacy_relative_error_pct"] for row in values if row["pixels"] == 2000]
    # Check both the production default accuracy and statistical convergence
    # over directions. Individual grids may alias some mesh edges and their
    # errors are not required to be monotone.
    acceptable = (
        summaries[CORRECTED_DEFAULT_PIXELS]["max_absolute_percent"] <= TOLERANCE_PERCENT
        and summaries[CORRECTED_DEFAULT_PIXELS]["rms_percent"] < math.sqrt(statistics.mean(x*x for x in legacy))
        and summaries[8000]["rms_percent"] < summaries[1000]["rms_percent"]
    )
    summary = dict(
        mesh_sha256=sha256(args.mesh), executable_sha256=sha256(executable),
        decomposition_table_sha256=sha256(args.decomposition_table),
        independent_reference=f"GEOS {version} planar polygon union",
        directions=len(records), fixture_output=fixture.stdout.strip(),
        legacy_min_error_percent=min(legacy), legacy_max_error_percent=max(legacy),
        resolutions=summaries, corrected_default_pixels=CORRECTED_DEFAULT_PIXELS,
        max_default_error_limit_percent=TOLERANCE_PERCENT,
        result="PASS" if acceptable else "FAIL",
    )
    args.output.mkdir()
    with (args.output / "projection-convergence.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=values[0].keys())
        writer.writeheader()
        writer.writerows(values)
    (args.output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0 if acceptable else 1


if __name__ == "__main__":
    raise SystemExit(main())
