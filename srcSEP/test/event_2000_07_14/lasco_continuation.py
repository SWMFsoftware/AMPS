"""Prepare same-detector LASCO C3 difference profiles past the last Bastille fit.

Original reception times and coverage masks are preserved. A brightness edge
in this packet requires independent feature association and source-clock
conversion before it can supply a trajectory knot.
"""

import argparse
import gzip
import json
import math
from pathlib import Path
import re
import warnings

import numpy as np
from scipy.ndimage import map_coordinates

from prepare_coronal_imaging import FITS_BLOCK, fits_cards
from prepare_coronal_inputs import acquire, verify_asset
from prepare_event import digest, utc


MANIFEST = Path(__file__).with_name("coronal_lasco_continuation_v1.json")
CATALOG = "c3-level1-20000714.txt"
EVENT_DAY = "2000-07-14"
WCS = ("CRPIX1", "CRPIX2", "CDELT1", "CDELT2", "CROTA1", "CROTA2",
       "CTYPE1", "CTYPE2", "CUNIT1", "CUNIT2", "CRVAL1", "CRVAL2", "RSUN")
# Use the same detector annulus, support vanes, PA sectors and ray guard as
# the previous calibrated LASCO reduction. The masks precede feature picks.
ANNULUS_RSUN = (4.5, 26.0)
SUPPORT_PA_DEG = (120.0, 150.0)
SECTORS_DEG = np.arange(0, 360, 10)
OFFSETS_DEG = np.linspace(-5.0, 5.0, 21)
MIN_FINITE_FRACTION = 0.80


def catalog_times(path):
    """Extract same-day C3 Clear/Clear acquisition IDs and UTC reception."""
    entries = {}
    for line in path.read_text().splitlines():
        fields = line.split()
        if not fields or not re.fullmatch(r"\d{8}\.fts", fields[0]):
            continue
        name, date, clock, detector = fields[:4]
        date = date.replace("/", "-")
        if date != EVENT_DAY or detector != "C3":
            raise ValueError(f"C3 catalog event or detector mismatch: {line}")
        if fields[9:11] != ["Clear", "Clear"] or fields[5:7] != ["1024", "1024"]:
            continue
        epoch = f"{date}T{clock}Z"
        if name in entries or (entries and utc(epoch) <= utc(next(reversed(entries.values())))):
            raise ValueError("duplicate or nonmonotonic C3 acquisition")
        entries[name] = epoch
    return entries


def check_sequence(tables, anchor, later):
    """Select adjacent same-mode frames and expose any missing acquisition."""
    ids = list(tables)
    i = ids.index(anchor)
    if not later or ids[i + 1:i + 1 + len(later)] != later:
        raise ValueError("continuation must use the next same-mode C3 catalog rows")
    # NRL acquisition IDs carry the sequence suffix. A skipped sequence may
    # be a different filter or a lost frame. Keep a diagnostic flag for it.
    packet = [anchor, *later]
    missing = [int(b[:8]) - int(a[:8]) - 1 for a, b in zip(packet, packet[1:])]
    return packet, missing


def read_image(path, catalog_utc):
    """Verify FITS identity and preserve masks through native MSB scaling."""
    with gzip.open(path, "rb") as stream:
        h = fits_cards(stream)
        for key, expected in {
            "FILENAME": path.name, "TELESCOP": "SOHO", "DETECTOR": "C3",
            "FILTER": "Clear", "POLAR": "Clear", "LEVEL": "1.0", "BUNIT": "MSB",
            "BITPIX": "16", "NAXIS": "2", "NAXIS1": "1024", "NAXIS2": "1024",
        }.items():
            if h[key] != expected:
                raise ValueError(f"unexpected LASCO {key} in {path.name}: {h[key]}")
        exposure = utc(h["DATE-OBS"] + "Z")
        if exposure.replace(microsecond=0) != utc(catalog_utc):
            raise ValueError(f"FITS reception clock disagrees with C3 catalog: {path.name}")
        nbytes = 1024*1024*2
        padded = (nbytes + FITS_BLOCK - 1)//FITS_BLOCK*FITS_BLOCK
        data = stream.read(padded + 1)
        if len(data) != padded:
            raise ValueError(f"truncated image or unexpected extra FITS HDU: {path.name}")
    stored = np.frombuffer(data[:nbytes], dtype=">i2").reshape(1024, 1024)
    radiance = calibrated_msb(h, stored)
    return h, radiance


def calibrated_msb(h, stored):
    """Decode quantized NRL radiance with padding, BLANK and DSATVAL masks."""
    good = np.isfinite(stored)
    if "BLANK" in h:
        good &= stored != int(h["BLANK"])
    # In this quantized packet zeros encode masked detector pixels. Require
    # agreement with the original zeroed-pixel count before interpreting
    # zeros as padding. The BZERO offset is applied only after this mask.
    if np.count_nonzero(stored == 0) != int(h["DATAZER"]):
        raise ValueError("C3 zero-pixel count disagrees with the DATAZER header")
    good &= stored != 0
    scale, zero, saturated = map(float, (h["BSCALE"], h["BZERO"], h["DSATVAL"]))
    if not all(map(math.isfinite, (scale, zero, saturated))) or scale <= 0 or saturated <= 0:
        raise ValueError("invalid native C3 radiance scale or saturation marker")
    values = stored.astype(np.float64)*scale + zero
    # Use the prior reduction's guard at the quantized saturation marker.
    good &= (values > 0) & (values < saturated*(1.0 - 1.0e-7))
    return np.where(good, values, np.nan)


def detector_coordinates(h, west_arcsec, north_arcsec):
    """Project HPL tangent-plane offsets to zero-based detector coordinates."""
    if tuple(h[k] for k in WCS[6:12]) != (
            "HPLN-TAN", "HPLT-TAN", "arcsec", "arcsec", "0", "0"):
        raise ValueError("expected Sun-centred helioprojective axes in arcsec")
    if h["CDELT1"] != h["CDELT2"] or h["CROTA1"] != h["CROTA2"]:
        raise ValueError("expected square pixels and a single detector roll")
    scale, roll, crpix1, crpix2 = map(float, (h["CDELT1"], h["CROTA2"], h["CRPIX1"], h["CRPIX2"]))
    if not all(map(math.isfinite, (scale, roll, crpix1, crpix2))) or scale <= 0:
        raise ValueError("invalid C3 scale, roll or detector origin")
    angle = math.radians(roll)
    c, s = math.cos(angle), math.sin(angle)
    # Invert the native roll. CRPIX is one-based. PA increases from north
    # through solar east, opposite the positive HPL longitude direction.
    row = (-s*west_arcsec + c*north_arcsec)/scale + crpix2 - 1.0
    col = (c*west_arcsec + s*north_arcsec)/scale + crpix1 - 1.0
    return np.asarray((row, col))


def difference_profile(old_h, old, new_h, new, radii, pa):
    """Compute MSB differences after registering each ray in both images."""
    if old_h["RSUN"] != new_h["RSUN"]:
        raise ValueError("incompatible apparent solar radii in C3 pair")
    rays = pa + OFFSETS_DEG
    if rays.min() <= SUPPORT_PA_DEG[1] and rays.max() >= SUPPORT_PA_DEG[0]:
        return np.full_like(radii, np.nan), np.zeros_like(radii), np.full_like(radii, np.nan)
    theta = np.deg2rad(rays[:, None])
    angular_radius = radii*float(new_h["RSUN"])
    if not np.all(np.isfinite(angular_radius)) or np.any(angular_radius <= 0):
        raise ValueError("invalid apparent solar radius or profile grid")
    west = -np.sin(theta)*angular_radius
    north = np.cos(theta)*angular_radius
    # Bilinear reprojection uses both native geometries. Any masked pixel in
    # the interpolation stencil propagates NaN. The coverage applies jointly
    # to both images. Ray MAD measures spatial variation, not sampling error.
    delta = (map_coordinates(new, detector_coordinates(new_h, west, north), order=1, cval=np.nan)
             - map_coordinates(old, detector_coordinates(old_h, west, north), order=1, cval=np.nan))
    coverage = np.isfinite(delta).mean(axis=0)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "All-NaN slice encountered")
        med = np.nanmedian(delta, axis=0)
        spread = 1.4826*np.nanmedian(np.abs(delta-med), axis=0)
    admitted = coverage >= MIN_FINITE_FRACTION
    return np.where(admitted, med, np.nan), coverage, np.where(admitted, spread, np.nan)


def prepare(packet_dir, out_dir):
    """Reproduce running and fixed-reference profiles without SEP data."""
    pin = json.loads(MANIFEST.read_text())
    if pin["schema"] != "bastille-lasco-continuation-packet-v1":
        raise ValueError("unexpected continuation packet version")
    for name, spec in pin["files"].items():
        verify_asset(packet_dir / name, spec)
    catalog = catalog_times(packet_dir / CATALOG)
    packet, missing = check_sequence(catalog, pin["anchor"], pin["continuation"])
    reference = pin["fixed_reference"]
    if not utc(catalog[reference]) < utc("2000-07-14T10:03:00Z"):
        raise ValueError("fixed-reference image must precede the event")
    ref_h, ref = read_image(packet_dir / reference, catalog[reference])
    headers, images = zip(*(read_image(packet_dir / f, catalog[f]) for f in packet))
    # The sample spacing is the first image's native pixel scale [arcsec]
    # divided by the apparent solar radius [arcsec], matching the prior grid.
    radii = np.arange(*ANNULUS_RSUN, float(headers[0]["CDELT1"])/float(headers[0]["RSUN"]))
    # Compare all profiles to the same quiet reference as a complement to
    # the running differences. A fading feature may appear negative when
    # the previous frame already contains that feature.
    data = {}
    for method, pairs in (
        ("running", zip(headers, images, headers[1:], images[1:])),
        ("fixed", ((ref_h, ref, h, image) for h, image in zip(headers, images))),
    ):
        values = [[difference_profile(*pair, radii, pa) for pa in SECTORS_DEG] for pair in pairs]
        medians, coverage, spreads = np.moveaxis(values, 2, 0)
        data.update({f"{method}_median_delta_msb":medians, f"{method}_finite_ray_fraction":coverage,
                     f"{method}_angular_mad_msb":spreads})
    later_epochs = [h["DATE-OBS"] + "Z" for h in headers[1:]]
    pairs = [
        dict(before=packet[i], after=packet[i+1], later_utc_reception=later_epochs[i],
             reception_interval_s=(utc(later_epochs[i])-utc(headers[i]["DATE-OBS"]+"Z")).total_seconds(),
             intervening_sequence_ids=missing[i],
             admitted_cells=int(np.count_nonzero(np.isfinite(data["running_median_delta_msb"][i]))))
        for i in range(len(later_epochs))
    ]
    if any(p["admitted_cells"] <= 0 for p in pairs):
        raise ValueError("a calibrated C3 pair has no common profile coverage")
    out_dir.mkdir(parents=True, exist_ok=False)
    product = out_dir / "c3-continuation-profiles.npz"
    np.savez_compressed(product, radius_rsun=radii, position_angle_deg=SECTORS_DEG,
                        running_utc_reception=later_epochs,
                        fixed_utc_reception=[h["DATE-OBS"]+"Z" for h in headers], **data)
    report = dict(schema="bastille-lasco-continuation-receipt-v1",
                  calibrated_difference_profiles="PASS", feature_association="SKIP",
                  continuation_admission="SKIP", early_onset_admission="SKIP",
                  unresolved=["Find the same front in the image pairs independently.",
                              "Extend geometric SOHO ephemeris before source-clock conversion.",
                              "The quantitative pre-LASCO EIT and metric source constraints remain open."],
                  clock="SOHO reception UTC, no light-time subtraction",
                  fixed_reference=dict(name=reference, utc_reception=ref_h["DATE-OBS"]+"Z",
                                       wcs={key:ref_h[key] for key in WCS}),
                  observations=[dict(name=f, utc_reception=h["DATE-OBS"]+"Z",
                                     wcs={key:h[key] for key in WCS})
                                for f,h in zip(packet, headers)],
                  pairs=pairs,
                  same_mode_catalog_rows_through_1800_utc=[
                      dict(name=f, utc_reception=t)
                      for f,t in catalog.items()
                      if catalog[pin["anchor"]] < t <= f"{EVENT_DAY}T18:00:00Z"],
                  inputs=pin["files"], manifest_sha256=digest(MANIFEST), script_sha256=digest(Path(__file__)),
                  calibration=pin["calibration"], product_sha256=digest(product))
    (out_dir / "lasco-continuation-receipt.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true", help="retrieve only the pinned packet files")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.fetch:
        acquire(args.packet, json.loads(MANIFEST.read_text())["files"])
    print(json.dumps(prepare(args.packet, args.output), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
