#!/usr/bin/env python3
"""Report dayside diagnostics for the 72 × 36 native Mars M-GITM atmospheres.

The reviewer's two longitude contrasts and electron-density dipole use exact
native layers in km. The 118.75 km dipole is the orientation diagnostic.
The other layers illustrate sensitivity to altitude. SHA-256 identifies
the uncompressed native bytes for either a .dat or a .dat.gz input.
"""

import argparse
from collections import defaultdict
import gzip
import hashlib
import math
from pathlib import Path
import re


LAYERS_KM = (118.75, 138.75, 158.75, 198.75)
LONGITUDES = tuple(2.5 + 5 * i for i in range(72))
LATITUDES = tuple(-87.5 + 5 * i for i in range(36))
NATIVE_GRID = {(lon, lat) for lon in LONGITUDES for lat in LATITUDES}


def native_columns(line):
    """Return zero-based native indices for longitude, latitude, altitude and Ne."""
    labels = {label: int(number) - 1 for number, label in
              re.findall(r"(\d+)\.\s*([^\s]+)", line)}
    electrons = [name for name in ("Ne", "[e-]") if name in labels]
    if len(electrons) != 1 or not all(k in labels for k in ("Longitude", "Latitude", "Altitude")):
        raise ValueError("expected Longitude, Latitude, Altitude and one Ne or [e-] column")
    return tuple(labels[k] for k in ("Longitude", "Latitude", "Altitude", electrons[0]))


def read_layers(path):
    layers = {alt: {} for alt in LAYERS_KM}
    digest = hashlib.sha256()
    columns = None
    rows = 0
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        for line_no, raw in enumerate(stream, 1):
            digest.update(raw)
            line = raw.strip()
            if line.startswith(b"#"):
                if re.match(rb"#\s*1\.", line):
                    columns = native_columns(line.decode("ascii"))
                continue
            if not line:
                continue
            if columns is None:
                raise ValueError("missing numbered column header before first data row")
            fields = line.split()
            rows += 1
            ilon, ilat, ialt, ine = columns
            altitude = float(fields[ialt])
            if altitude in layers:
                point = (float(fields[ilon]), float(fields[ilat]))
                density = float(fields[ine])
                if point not in NATIVE_GRID or point in layers[altitude]:
                    raise ValueError(f"line {line_no}: unexpected or repeated coordinate {point}")
                if not math.isfinite(density) or density < 0:
                    raise ValueError(f"line {line_no}: invalid electron density {density}")
                layers[altitude][point] = density
    for alt, points in layers.items():
        if points.keys() != NATIVE_GRID:
            raise ValueError(f"layer {alt} km contains {len(points)} of {len(NATIVE_GRID)} points")
    return layers, columns, rows, digest.hexdigest()


def longitude_contrast(sums):
    high = max(sums, key=sums.get)
    low = min(sums.values())
    if low == 0:
        return high, math.inf if sums[high] > 0 else math.nan
    return high, sums[high] / low


def layer_metrics(densities):
    plain = defaultdict(float)
    weighted = defaultdict(float)
    moment = [[], [], []]
    for (lon, lat), density in sorted(densities.items()):
        phi, lam = math.radians(lat), math.radians(lon)
        area = math.cos(phi)
        plain[lon] += density
        weighted[lon] += density * area
        # Combine antipodal cells in the vector sum. They have equal areas
        # and opposite directions, so a spatially uniform floor cancels exactly.
        if lon < 180:
            difference = (density - densities[lon + 180, -lat]) * area
            for terms, component in zip(moment, (area * math.cos(lam), area * math.sin(lam), math.sin(phi))):
                terms.append(difference * component)
    x, y, z = map(math.fsum, moment)
    horizontal = math.hypot(x, y)
    lon = math.degrees(math.atan2(y, x)) % 360 if horizontal else math.nan
    lat = math.degrees(math.atan2(z, horizontal)) if horizontal or z else math.nan
    return longitude_contrast(plain), longitude_contrast(weighted), (lon, lat)


def unit_vector(lon_deg, lat_deg):
    lon, lat = math.radians(lon_deg), math.radians(lat_deg)
    return math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)


def self_test():
    """Check the finite-grid angular biases for the reviewer's analytic profiles."""
    # In the continuum the moment points along the prescribed axis for every
    # exponent. These independent review results give the grid error in degrees,
    # rounded to four decimal places, for the 72 x 36 cell-centred grid.
    exponents = (0.25, 0.5, 1.0, 4.0)
    cases = {
        (0.0, -24.0): (0.1032, 0.0452, 0.0203, 0.0027),
        (180.0, 0.0): (0.0000, 0.0000, 0.0000, 0.0000),
        (180.0, -25.19): (0.0232, 0.0089, 0.0210, 0.0032),
        (177.36, -23.47): (0.0471, 0.0309, 0.0200, 0.0025),
    }
    max_error = 0.0
    for axis, expected in cases.items():
        sun = unit_vector(*axis)
        cosines = {point: sum(a * b for a, b in zip(unit_vector(*point), sun))
                   for point in NATIVE_GRID}
        for exponent, reference in zip(exponents, expected):
            field = {point: 1.0 + 100.0 * max(mu, 0.0) ** exponent
                     for point, mu in cosines.items()}
            _, _, measured = layer_metrics(field)
            if not all(map(math.isfinite, measured)):
                raise ValueError(f"axis {axis}, p={exponent}: undefined dipole")
            dot = sum(a * b for a, b in zip(unit_vector(*measured), sun))
            error = math.degrees(math.acos(max(-1.0, min(1.0, dot))))
            if round(error, 4) != reference:
                raise ValueError(f"axis {axis}, p={exponent}: angular error {error:.4f} deg, "
                                 f"expected {reference:.4f} deg")
            max_error = max(max_error, error)
    print(f"PASS: {len(cases) * len(exponents)} analytic fields, "
          f"maximum finite-grid angular error {max_error:.4f} deg")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true",
                        help="check the angular estimator on analytic fields without input files")
    parser.add_argument("files", nargs="*", type=Path, help="native .dat or .dat.gz files")
    args = parser.parse_args()
    if args.self_test:
        if args.files:
            parser.error("--self-test takes no atmosphere files")
        try:
            self_test()
        except ValueError as exc:
            parser.exit(1, f"FAIL: {exc}\n")
        return
    if not args.files:
        parser.error("supply a native atmosphere file or --self-test")
    for path in args.files:
        try:
            layers, columns, rows, digest = read_layers(path)
        except (OSError, EOFError, ValueError, IndexError) as exc:
            parser.exit(1, f"{path}: {exc}\n")
        indices = ",".join(str(index + 1) for index in columns)
        print(f"{path}\n  native_sha256={digest} rows={rows} lon,lat,alt,Ne columns={indices}")
        for altitude, points in layers.items():
            plain, weighted, direction = layer_metrics(points)
            print(f"  {altitude:.2f} km | peak deg, max/min: unweighted {plain[0]:.1f}, {plain[1]:.2f}"
                  f" | cos-weighted {weighted[0]:.1f}, {weighted[1]:.2f}"
                  f" | dipole lon,lat deg: {direction[0]:.3f}, {direction[1]:.3f}")


if __name__ == "__main__":
    main()
