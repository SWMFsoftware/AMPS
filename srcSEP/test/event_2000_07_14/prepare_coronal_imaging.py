"""Audit the bounded NRL LASCO Level 1 and polarizer sequence inputs."""

from datetime import datetime
import gzip
import json
import math
from pathlib import Path
import struct

from prepare_coronal_inputs import acquire, verify_asset
from prepare_event import digest


IMAGING_MANIFEST = Path(__file__).with_name("coronal_imaging_v2.json")
FITS_BLOCK = 2880
# The selected files have one primary HDU with at most a 1024-square
# floating-point image plus FITS block padding. Reject product changes with
# extra HDUs or decompressed sizes outside this bounded event packet.
MAX_FITS_BYTES = 5 * 1024 * 1024
POLARIZERS = ("Clear", "+60 Deg", "0 Deg", "-60 Deg")
MISSING_LEVEL1 = {"25072504.fts"}  # The 10:06:04 Level 0.5 exposure.


def fits_cards(stream):
    """Read the chosen FITS primary header and leave the stream at its pixels."""
    cards = {}
    for _ in range(8):
        block = stream.read(FITS_BLOCK).decode("ascii")
        if len(block) != FITS_BLOCK:
            raise ValueError("truncated LASCO FITS primary header")
        for start in range(0, FITS_BLOCK, 80):
            card = block[start:start+80]
            tag = card[:8].strip()
            if tag == "END":
                if cards.get("SIMPLE") != "T":
                    raise ValueError("expected a simple LASCO FITS primary HDU")
                return cards
            if card[8:10] == "= ":
                raw = card[10:].lstrip()
                cards[tag] = (raw.split("'", 2)[1].strip() if raw.startswith("'")
                              else raw.split("/", 1)[0].strip())
    raise ValueError("missing END in bounded LASCO FITS primary header")


def brightness_summary(cards, pixels):
    """Apply native Level 1 FITS scaling and count the decoded detector pixels."""
    if (cards["LEVEL"], cards["BUNIT"], cards["NAXIS"]) != ("1.0", "MSB", "2"):
        raise ValueError("expected total radiance in mean solar brightness")
    bitpix = int(cards["BITPIX"])
    if bitpix not in (-32, 16):
        raise ValueError("unsupported LASCO Level 1 pixel encoding")
    nx, ny = int(cards["NAXIS1"]), int(cards["NAXIS2"])
    if not (0 < nx <= 1024 and 0 < ny <= 1024):
        raise ValueError("unsupported LASCO Level 1 detector shape")
    data_bytes = nx*ny*(abs(bitpix)//8)
    if len(pixels) != ((data_bytes+FITS_BLOCK-1)//FITS_BLOCK)*FITS_BLOCK:
        raise ValueError("truncated LASCO pixels or unsupported trailing FITS HDUs")
    blank = int(cards["BLANK"]) if bitpix == 16 else None
    scale, zero = float(cards.get("BSCALE", 1.)), float(cards.get("BZERO", 0.))
    if not math.isfinite(scale) or scale <= 0 or not math.isfinite(zero):
        raise ValueError("invalid LASCO pixel scale")
    valid, positive = 0, 0
    minimum, maximum = math.inf, -math.inf
    for (stored,) in struct.iter_unpack(">f" if bitpix == -32 else ">h",
                                        memoryview(pixels)[:data_bytes]):
        # A FITS integer blank must be masked before BSCALE and BZERO. Pixels
        # from the floating-point packet can be non-finite before scaling.
        if stored == blank or not math.isfinite(stored):
            continue
        radiance = stored*scale+zero
        if not math.isfinite(radiance):
            raise ValueError("non-finite calibrated LASCO radiance")
        valid += 1
        positive += radiance > 0
        minimum = min(minimum, radiance)
        maximum = max(maximum, radiance)
    if not positive:
        raise ValueError("LASCO detector contains no positive finite radiance")
    # These extrema test decoding and can include instrumental structure or
    # particle contamination. They carry no projected coronal or density mask.
    return dict(shape=[ny, nx], finite_pixels=valid, positive_pixels=positive,
                minimum_msb=minimum, maximum_msb=maximum,
                bscale=scale, bzero=zero, blank=blank)


def polarizer_context(images):
    """Check the adjacent-day observational sequence without manufacturing pB."""
    if not all(row["detector"] == "C2" and row["filter"] == "Orange"
               and row["shape"] == [512, 512] for row in images):
        raise ValueError("inconsistent adjacent-day LASCO C2 sequence")
    if tuple(row["polarizer"] for row in images) != POLARIZERS:
        raise ValueError("incomplete or misordered LASCO C2 polarizer sequence")
    stamps = [datetime.strptime(row["reception_utc"], "%Y-%m-%dT%H:%M:%S.%fZ")
              for row in images]
    if not all(left < right for left, right in zip(stamps, stamps[1:])):
        raise ValueError("inconsistent LASCO polarizer reception clock")
    return dict(sequence_span_s=(stamps[-1]-stamps[0]).total_seconds(),
                exposures=images, calibrated_polarized_brightness="SKIP",
                density_inversion="SKIP",
                reason="Polarizer transmission, stray light and individual-sequence calibration are needed.")


def imaging_context(root, download):
    """Verify source versions, clocks, native brightness units and coverage."""
    manifest = json.loads(IMAGING_MANIFEST.read_text())
    if manifest["schema"] != "bastille-day-coronal-imaging-v2":
        raise ValueError("unrecognized LASCO imaging manifest")
    files = manifest["files"]
    if download:
        acquire(root, files)
    for name, spec in files.items():
        verify_asset(root/name, spec)
    catalogs = {name: {line.split()[0]: line for line in (root/name).read_text().splitlines()
                       if line.strip()} for name in files if name.endswith(".txt")}
    level1, polarizers = [], []
    for name, spec in files.items():
        if "product" not in spec:
            continue
        calibrated = spec["product"] == "level1-total-brightness"
        path = root/name
        with (gzip.open(path, "rb") if calibrated else path.open("rb")) as stream:
            cards = fits_cards(stream)
            if calibrated:
                stamp = cards["DATE-OBS"]+"Z"
                values = brightness_summary(cards, stream.read(MAX_FITS_BYTES+1))
                # This is the image's native helioprojective geometry. Retain
                # its nonzero roll instead of treating pixel axes as solar axes.
                wcs = {key: cards[key] for key in ("CTYPE1", "CTYPE2", "CUNIT1", "CUNIT2",
                                                   "CRVAL1", "CRVAL2", "CRPIX1", "CRPIX2",
                                                   "CROTA2", "CDELT1", "CDELT2")}
                if (wcs["CTYPE1"], wcs["CTYPE2"], wcs["CUNIT1"], wcs["CUNIT2"]) != (
                        "HPLN-TAN", "HPLT-TAN", "arcsec", "arcsec"):
                    raise ValueError("unexpected LASCO Level 1 WCS axes or units")
                values.update(wcs=wcs, brightness_scope="whole-detector total brightness")
                level1.append(values)
            else:
                stamp = cards["DATE-OBS"].replace("/", "-")+"T"+cards["TIME-OBS"]+"Z"
                values = dict(shape=[int(cards["NAXIS2"]), int(cards["NAXIS1"])],
                              polarizer=cards["POLAR"], compression=cards["COMPRSSN"])
                if values["polarizer"] != spec["polarizer"]:
                    raise ValueError("unexpected LASCO polarizer orientation")
                polarizers.append(values)
        row = catalogs[spec["index"]][name].split()
        expected = row[1].replace("/", "-")+"T"+row[2]
        if (cards["FILENAME"] != name or cards["DETECTOR"] != row[3]
                or cards["DETECTOR"] != spec["detector"] or cards["TELESCOP"] != "SOHO"
                or stamp.split(".")[0] != expected or values["shape"] != [int(row[6]), int(row[5])]
                or (calibrated and cards["POLAR"] != "Clear")):
            raise ValueError("LASCO catalog and primary FITS metadata disagree")
        values.update(filename=name, detector=cards["DETECTOR"], reception_utc=stamp,
                      exposure_s=float(cards["EXPTIME"]), filter=cards["FILTER"])
    if MISSING_LEVEL1 & catalogs["c2-level1-20000714.txt"].keys():
        raise ValueError("unexpected presence of a reviewed missing Level 1 exposure")
    # LASCO Level 1 total brightness is suitable for future projected-image
    # work. It gives a line-of-sight integral with F-corona, stray-light and
    # geometric dependencies. The raw polarized sequence is earlier in time
    # and remains uncalibrated. Neither input resolves the metric source.
    return dict(manifest_sha256=digest(IMAGING_MANIFEST), calibration=manifest["calibration"],
                polarimetry=manifest["polarimetry"], files=files, level1_total_brightness=level1,
                calibrated_total_brightness_status="PASS",
                missing_level1=sorted(MISSING_LEVEL1), shape_reconstruction="SKIP",
                pre_event_polarization=polarizer_context(polarizers),
                local_density_at_metric_source="SKIP")
