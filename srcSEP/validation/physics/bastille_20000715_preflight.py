"""Reproduce the Bastille Day proposal's data inventory and boundary-only sizing.

Read the two papers and four small archive extracts specified in the proposal.
The only science value read from Figure 2 is a calibration-window marker. The
coverage checks never compute an interior wave spectrum or a validation score.
"""
import argparse
from bisect import bisect_left
import csv
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from PIL import Image


EXPECTED = {
    "iop04.pdf": "db18fb73a1f31f3871d90ac145d87afce9a3da8cd67a1b7a5cda6321c6e5dc59",
    "bamert2008.pdf": "1e5e02f86c28cc010929f747d748840c417676eb6c826a12ff56bd71cd905557",
    "ace-mag.csv": "e3e1e99f817997f227372c166cf31e2d28c20ec5e32478c8715e0f86b8beec02",
    "ace-pos.csv": "cefafb08dad56693303263ae3db1e6e1eaea9ce9d010338a53afa1d18a60fea5",
    "ace-swe.csv": "c24bec4cc7e9c457d56cbf90f5eb09433982fc475dfe0ba0865a4b79466b58d0",
    "soho-pm.csv": "5e4fd74d07f6fe70bd60b205dd62c47173401bd5f01c1d7f89eba246db99ecdd",
}
STARTS = (585, 675, 765, 855)  # minutes UTC on 15 July; four original 90-min bins


def load_csv(path):
    with path.open(newline="") as stream:
        return [(datetime.strptime(row[0], "%Y-%m-%dT%H:%M:%S.%fZ"),
                 [float(x) for x in row[1:]]) for row in csv.reader(stream)]


def boundary_marker(pdf):
    """Read the printed marker closest to 0.5 MeV in the upstream boundary panel.

    The two x ticks at k/k1=1,2 and adjacent y decades give a log-log map.
    Coordinates use the original bitmap so PDF rendering DPI cannot move them.
    The rectangle excludes the neighboring markers. Its median ink position is
    a planning estimate; error bars and aperture uncertainty enter scoring.
    """
    with tempfile.TemporaryDirectory() as folder:
        prefix = Path(folder) / "fig"
        subprocess.run(["pdfimages", "-f", "3", "-l", "3", "-png", str(pdf), str(prefix)],
                       check=True)
        with Image.open(str(prefix) + "-000.png") as image:
            if image.size != (1736, 2099):
                raise ValueError("unexpected Figure 2 source raster")
            patch = np.asarray(image.convert("L"))[510+228:510+254, 472:495]
    ys, xs = np.nonzero(patch < 128)
    x, y = 472+float(np.median(xs)), 228+float(np.median(ys))
    return 2**((x-360.5)/(596-360.5)), 10**(-3-(y-229)/(305-229))


def preflight(root):
    for name, digest in EXPECTED.items():
        if hashlib.sha256((root/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"source changed: {name}; review before reproducing")
    coverage = {}
    for name in ("ace-mag.csv", "ace-swe.csv", "soho-pm.csv", "ace-pos.csv"):
        data = load_csv(root/name)
        coverage[name] = []
        for minute in STARTS:
            rows = [v for t, v in data if minute <= 60*t.hour+t.minute < minute+90]
            # The pinned HAPI products define -1e31 as the fill value.
            # A finite nonfill is an availability count, not a quality grade.
            coverage[name].append({"records": len(rows), "complete_nonfill": sum(
                all(math.isfinite(x) and x != -1e31 for x in row) for row in rows)})
    positions = load_csv(root/"ace-pos.csv")
    times = [t for t, _ in positions]
    separation = []
    for t, pm in load_csv(root/"soho-pm.csv"):
        i = bisect_left(times, t)
        near = min(positions[max(0, i-1):i+1], key=lambda row: abs((row[0]-t).total_seconds()))
        # Both positions are in GSE. SOHO supplies Earth radii and ACE km.
        separation.append(np.linalg.norm(np.array(near[1])-6371*np.array(pm[3:]))/149597870.7)

    k, boundary = boundary_marker(root/"iop04.pdf")
    # P is the one-dimensional magnetic PSD divided by a fixed B_ref^2,
    # in metres. F is in the authors' velocity-space units. The theoretical
    # coefficients below precede the empirical prefactor fits in section 3.
    ambient = 2e5*k**(-5/3)/10**2
    gamma = 5e7*k**-6
    h = 1.65*k**(4/3)  # AU^-1
    g = gamma*boundary/ambient
    predictions = []
    for distance in (.022, .066, .110):
        dz = distance-.022
        frozen = boundary*math.exp(-h*dz)
        live = frozen/(1+g*(-math.expm1(-h*dz)))
        predictions.append({"z_AU": distance, "F_live": live, "F_frozen": frozen,
                            "P_live_over_ambient": 1+gamma*live/ambient})
    return dict(scope="archive coverage and point predictions at bin centers; no holdout score",
                source_sha256=EXPECTED, coverage=coverage,
                separation_AU=[min(separation), max(separation)], k_over_k1=k,
                nominal_energy_MeV=1/k**2, F_boundary=boundary,
                gamma=gamma, ambient_normalized_m=ambient, h_per_AU=h,
                predictions=predictions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_directory", type=Path)
    print(json.dumps(preflight(parser.parse_args().input_directory), indent=2, allow_nan=False))
