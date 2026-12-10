#!/usr/bin/python3
"""Nightly regression of the Track A / Track B turbulence-model comparison.

Legacy Table case ``SEP--turbulence-model-comparison`` (MakefileTest/Table).
The run stage executes ``srcSEP/test/run_b12_slab_demo.py``: the compiled
Track A four-spectrum model (resonant collision generator and elastic
bin payment) and Track B's legacy pitch mesh and rate table evolve the same
stationary proton slab, with live and frozen wave arms, at three numerical
levels. This script checks that run directory.

Subcommands
-----------
check RUN_DIR      Score a run against the invariants below and against the
                   frozen reference. Exit 0 is PASS, 1 a failed criterion and
                   2 an unusable run (missing or malformed products). The
                   first line on stderr is the one-line reason the nightly
                   report shows; stdout carries the detailed log.
generate RUN_DIR   Write the reference from a run that passes every
                   reference-independent check. An existing reference is
                   replaced only with --replace, and the old and new physical
                   summaries are then printed side by side for review.
selftest RUN_DIR   Plant faults in copies of a passing run and require each
                   one to be rejected by its named check.

Independent checks (no reference values involved)
-------------------------------------------------
* complete:   exactly 3 levels x 3 models x 2 arms x 5 cuts, native widths,
              finite values, receipt hashes equal to the files on disk.
* ledger:     represented count within 2e-12 relative of n V; the energy
              ledger W + 2 dE_B - Q_hold within 2e-10 J, recomputed from
              the printed columns; dE_B recomputed exactly from the printed
              bin energies against the t = 0 spectrum; frozen spectra equal
              to the initial spectrum; zero live holding work.
* physics:    branch growth dE_B > 0 and stronger live scattering
              D = W_live - W_frozen < 0 in every model; A's left helicity
              damps and its right helicity grows; delta_AB = D_A - D_B < 0
              and |delta_AB| > 10 x its change between the two finest
              levels; signed first-interval rates in two frozen A bins.
* mapping:    conservative A -> common-grid remap and B storage preserve
              each owner's raw total; integrated B keeps the seed fractions;
              P_B = 2 mu0 E/(V dk) integrates back to 2 mu0 E/V with the
              linear bin widths.
* artifacts:  CSV, PNG (chunk CRCs and decompressed size) and PDF
              (header and end marker) products are complete.

Regression check
----------------
* reference:  every printed scalar of every level, and every native bin of
              the finest level's live spectra at all five cuts, equals the
              frozen reference within 1e-10 relative. Last-level refinement
              shifts are 3e-4 to 4e-3 of these quantities, so a physics or
              code change is detected by a margin of about 1e6, while the
              tolerance still admits last-bit differences of a rebuilt
              toolchain. Byte identity of the raw outputs and CSVs is reported
              but does not gate the verdict.

The reference is a reviewed regression baseline produced by the production
kernels; it is not an independent physical solution. The independent
evidence is the invariant set above and the B12 coefficient/history
regression ``b12-paired-models``.
"""

import argparse
import csv
import datetime as dt
from decimal import Decimal, getcontext
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import zlib

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SEP = ROOT / "srcSEP"
PHYSICS = SEP / "validation" / "physics"
DEFAULT_REFERENCE = HERE / "reference.json"
TEST_NAME = "SEP--turbulence-model-comparison"

# Exact Decimal sums of the 18-significant-digit printed energies.
getcontext().prec = 60

LEVELS = ((120, 12, 20), (240, 24, 10), (480, 32, 5))   # pitch cells, speed nodes, host step [s]
CUTS = (0, 100, 400, 1200, 2400)                          # plasma-frame seconds
MODELS = ("A four-spectrum", "B resolved", "B integrated")
ARMS = ("live", "frozen")
SCALARS = ("work_j", "magnetic_change_j", "streaming_per_m2_s", "represented_count", "holding_j")
B_BINS = 128                                              # Rates::SpectralBins of the legacy store
CSVS = ("history.csv", "spectrum.csv", "spectral_rates.csv", "wave_power_density.csv")
PLOTS = ("comparison", "spectrum_and_rates", "wave_power_density")
CHANNELS = ("A left", "A right", "A total", "B resolved", "B integrated")

# Inputs read by read_contract() and the compiled/scripted sources that
# produce the comparison. Their digests are provenance: a change is reported
# and named in a failure reason, and only the products decide the verdict.
# This checker is not listed: it computes none of the compared values.
INPUTS = tuple(PHYSICS / name for name in ("b11_legacy_benchmark_fixture.json", "b6_legacy_fixture.json",
                                           "b6_legacy_slab_fixture.json"))
SOURCES = tuple(ROOT / name for name in (
    "srcSEP/test/b9/b12_slab_demo.cpp", "srcSEP/util/sep_resonant_collision.cpp",
    "srcSEP/util/sep_resonant_collision.h", "srcSEP/util/sep_b9_legacy_exchange.cpp",
    "srcSEP/util/sep_b9_legacy_exchange.h", "srcSEP/util/sep_b8_legacy_rates.cpp",
    "srcSEP/util/sep_b8_legacy_rates.h", "srcSEP/util/sep_common_header_path.h",
    "src/models/sep_common/sep_transport_common.cpp", "src/models/sep_common/sep_transport_common.h",
    "srcSEP/test/run_b12_slab_demo.py", "srcSEP/test/b12_paired_comparison.py",
    "srcSEP/test/b12_paired_contract.py", "srcSEP/test/run_b12_paired_models.py",
    "srcSEP/validation/physics/b11_legacy_benchmark_reference.py",
    "srcSEP/validation/physics/b12_paired_reference.py"))

# Tolerances. The count and ledger limits are those of run_b12_slab_demo.py.
COUNT_RELATIVE = 2e-12
LEDGER_J = 2e-10
# Recomputing dE_B from bins printed with 18 significant digits differs from
# the driver's long-double sum by at most ~1e-17 J (9.3e-18 J in the reference
# run). 1e-14 J keeps a margin of 1e3 and is 1e11 below the smallest nonzero
# magnetic change (1.3e-3 J).
SPECTRUM_SUM_J = 1e-14
# Owner totals after the conservative remap and the P_B integral agree to a
# few binary64 rounding errors; 1e-12 relative bounds sums of 35-128 terms.
MAPPING_RELATIVE = 1e-12
CONTRAST_TO_SHIFT = 10.0
RATE_FLOOR_PER_S = 1e-6
REFERENCE_RELATIVE = 1e-10
# Absolute floors for reference values that are exactly zero (t = 0 work,
# frozen magnetic change, unseeded legacy bins).
REFERENCE_ABSOLUTE = {"work_j": 1e-15, "magnetic_change_j": 1e-15, "holding_j": 1e-15,
                      "streaming_per_m2_s": 0.0, "represented_count": 0.0, "spectrum_j": 1e-16}


class Unusable(Exception):
    """The run cannot be scored (missing or malformed products): an ERROR."""


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def rel(path):
    try:
        return str(Path(path).resolve().relative_to(ROOT))
    except ValueError:
        return str(path)


def level_name(level):
    return "{}/{}/{}s".format(*level)


def raw_path(run_dir, level):
    return Path(run_dir) / "slab-{}-{}-{}-2400.txt".format(*level)


def deck_path(run_dir, level):
    return Path(run_dir) / "slab-{}-{}-{}-2400.dat".format(*level)


# ----------------------------------------------------------------------------- reading a run
class Record:
    """One printed model/arm/cut row of the slab driver.

    The driver prints, per row: model, frozen flag, time, kinetic work W [J],
    magnetic change dE_B [J], field-aligned streaming [m^-2 s^-1], represented
    proton count, holding-reservoir work Q [J], its ledger residual
    W + 2 dE_B - Q [J], then the native magnetic store in J (A: left then
    right helicity bins; B resolved: 128 legacy bins; B integrated: branch
    total). The decimal strings are kept for exact sums and identity tests.
    """

    def __init__(self, tokens):
        self.tokens = tokens
        values = [Decimal(token) for token in tokens]
        (self.work, self.change, self.streaming, self.count, self.holding,
         self.residual) = values[:6]
        self.spectrum = values[6:]

    def scalar(self, name):
        return float({"work_j": self.work, "magnetic_change_j": self.change,
                      "streaming_per_m2_s": self.streaming, "represented_count": self.count,
                      "holding_j": self.holding}[name])


class Run:
    """The products of one run_b12_slab_demo.py output directory."""

    def __init__(self, run_dir):
        self.dir = Path(run_dir)
        if not self.dir.is_dir():
            raise Unusable("run directory {} does not exist".format(run_dir))
        receipt = self.dir / "results.json"
        if not receipt.is_file():
            raise Unusable("run_b12_slab_demo.py wrote no results.json in {}".format(rel(self.dir)))
        try:
            self.receipt = json.loads(receipt.read_text())
        except ValueError as error:
            raise Unusable("results.json is not JSON: {}".format(error))
        self.levels = {}
        self.duplicates = []
        for level in LEVELS:
            path = raw_path(self.dir, level)
            if not path.is_file():
                raise Unusable("raw output {} is missing".format(path.name))
            records = {}
            for number, line in enumerate(path.read_text().splitlines(), start=1):
                parts = line.split()
                if len(parts) < 10:
                    raise Unusable("{} line {}: {} fields".format(path.name, number, len(parts)))
                try:
                    key = (int(parts[0]), int(parts[1]), int(parts[2]))
                    record = Record(parts[3:])
                except (ValueError, ArithmeticError):
                    raise Unusable("{} line {}: unreadable number".format(path.name, number))
                if key in records:
                    self.duplicates.append((level, key))
                records[key] = record
            self.levels[level] = records
        self.case = self.receipt.get("case", {})

    def csv_rows(self, name):
        path = self.dir / name
        with path.open(newline="") as stream:
            return list(csv.DictReader(stream))


def physical_constants():
    """mu0 [H/m] of the slab, from the pinned B6 fixture read by read_contract()."""
    base = json.loads((PHYSICS / "b6_legacy_fixture.json").read_text())
    return float(base["constants_si"]["mu0_h_per_m"])


# ----------------------------------------------------------------------------- independent checks
def expected_widths(run, reference):
    """Native store widths: A has 2 x its band count, B 128 bins or one total."""
    if reference is not None:
        return tuple(reference["structure"]["native_widths"])
    first = run.levels[LEVELS[0]].get((0, 0, 0))
    a_width = len(first.spectrum) if first is not None else 0
    return a_width, B_BINS, 1


def check_complete(run, reference):
    problems = []
    widths = expected_widths(run, reference)
    if widths[0] < 2 or widths[0] % 2:
        problems.append("A store width {} is not two helicities".format(widths[0]))
    expected = {(m, f, t) for m in range(3) for f in range(2) for t in CUTS}
    for level, key in run.duplicates:
        problems.append("{} has a duplicate row for {} {} t={}".format(
            level_name(level), MODELS[key[0]], ARMS[key[1]], key[2]))
    for level, records in run.levels.items():
        missing, extra = expected - set(records), set(records) - expected
        for m, f, t in sorted(missing):
            problems.append("{} lacks the {} {} row at t={} s".format(level_name(level), MODELS[m], ARMS[f], t))
        for m, f, t in sorted(extra):
            problems.append("{} has an unexpected row {} {} {}".format(level_name(level), m, f, t))
        for (m, f, t), record in sorted(records.items()):
            if m in range(3) and len(record.spectrum) != widths[m]:
                problems.append("{} {} {} t={}: store width {} instead of {}".format(
                    level_name(level), MODELS[m], ARMS[f], t, len(record.spectrum), widths[m]))
            if not all(value.is_finite() for value in record.spectrum + [record.work, record.change,
                       record.streaming, record.count, record.holding, record.residual]):
                problems.append("{} {} {} t={}: non-finite value".format(level_name(level), MODELS[m], ARMS[f], t))
    receipt = run.receipt
    if receipt.get("schema") != 1 or receipt.get("results") != [{"check": "B12:compiled-slab-demo",
                                                                  "status": "PASS"}]:
        problems.append("results.json is not a schema-1 B12:compiled-slab-demo PASS receipt")
    levels = receipt.get("levels", [])
    if [(l.get("pitch_cells"), l.get("speed_nodes"), l.get("host_step_s")) for l in levels] != list(LEVELS):
        problems.append("results.json levels differ from {}".format(", ".join(map(level_name, LEVELS))))
    else:
        for level, entry in zip(LEVELS, levels):
            for key, path in (("raw_sha256", raw_path(run.dir, level)), ("input_sha256", deck_path(run.dir, level))):
                if not path.is_file() or entry.get(key) != sha256(path):
                    problems.append("results.json {} of {} does not match {}".format(key, level_name(level), path.name))
    return problems


def check_ledger(run):
    problems = []
    density = float(run.case.get("energetic_proton_density_per_m3", float("nan")))
    volume = float(run.case.get("cell_volume_m3", float("nan")))
    represented = density * volume
    if not (represented > 0):
        return ["results.json case lacks the energetic density and cell volume"]
    for level, records in run.levels.items():
        for (m, f, t), record in sorted(records.items()):
            where = "{} {} {} t={}".format(level_name(level), MODELS[m] if m < 3 else m, ARMS[f] if f < 2 else f, t)
            if abs(float(record.count) - represented) > COUNT_RELATIVE * represented:
                problems.append("{}: represented count {} differs from n V = {}".format(where, record.count, represented))
            balance = record.work + 2 * record.change - record.holding
            if abs(balance) > LEDGER_J or abs(record.residual) > LEDGER_J:
                problems.append("{}: ledger W + 2 dE_B - Q = {:.3e} J (driver {:.3e} J)".format(
                    where, float(balance), float(record.residual)))
            if any(value < 0 for value in record.spectrum):
                problems.append("{}: negative magnetic energy".format(where))
            initial = records.get((m, f, 0))
            if initial is None or len(initial.spectrum) != len(record.spectrum):
                continue
            recomputed = sum(record.spectrum, Decimal(0)) - sum(initial.spectrum, Decimal(0))
            if abs(recomputed - record.change) > Decimal(SPECTRUM_SUM_J):
                problems.append("{}: dE_B from the bins {:.6e} J differs from the printed {:.6e} J".format(
                    where, float(recomputed), float(record.change)))
            if f == 0 and record.holding != 0:
                problems.append("{}: live arm has holding work {:.3e} J".format(where, float(record.holding)))
            if f == 1 and (record.change != 0 or record.tokens[6:] != initial.tokens[6:]):
                problems.append("{}: frozen spectrum changed".format(where))
            if t == 0 and (record.work != 0 or record.change != 0 or record.holding != 0):
                problems.append("{}: nonzero work or wave change at t=0".format(where))
        for m in range(3):
            live, frozen = records.get((m, 0, 0)), records.get((m, 1, 0))
            if live is not None and frozen is not None and (
                    live.tokens[6:] != frozen.tokens[6:] or live.streaming != frozen.streaming):
                problems.append("{} {}: live and frozen arms start from different states".format(
                    level_name(level), MODELS[m]))
    return problems


def contrasts(records):
    """Final magnetic gain and live-minus-frozen work D of each model [J]."""
    gain = [float(records[m, 0, 2400].change) for m in range(3)]
    work = [float(records[m, 0, 2400].work - records[m, 1, 2400].work) for m in range(3)]
    return gain, work


def first_interval_rate(rows, channel, edges):
    """Logged fractional rate [1/s] of one common-grid bin over 0-100 s."""
    for row in rows:
        if (row["channel"] == channel and row["start_s"] == "0" and row["end_s"] == "100"
                and math.isclose(float(row["k_low_rad_per_m"]), edges[0], rel_tol=1e-12)
                and math.isclose(float(row["k_high_rad_per_m"]), edges[1], rel_tol=1e-12)):
            return float(row["energy_log_rate_s_inv"])
    return None


def check_physics(run, reference):
    problems = []
    fine, previous = run.levels[LEVELS[-1]], run.levels[LEVELS[-2]]
    gain, work = contrasts(fine)
    _, work_previous = contrasts(previous)
    for m, name in enumerate(MODELS):
        if not gain[m] > 0:
            problems.append("{}: no SEP-driven branch growth (dE_B = {:.4e} J)".format(name, gain[m]))
        if not work[m] < 0:
            problems.append("{}: live minus frozen work {:.4e} J is not negative".format(name, work[m]))
    half = len(fine[0, 0, 0].spectrum) // 2
    left = float(sum(fine[0, 0, 2400].spectrum[:half], Decimal(0)) - sum(fine[0, 0, 0].spectrum[:half], Decimal(0)))
    right = float(sum(fine[0, 0, 2400].spectrum[half:], Decimal(0)) - sum(fine[0, 0, 0].spectrum[half:], Decimal(0)))
    if not (left < 0 and right > 0):
        problems.append("A helicities: left change {:.4e} J must be negative and right {:.4e} J positive".format(left, right))
    for b in (1, 2):
        delta = work[0] - work[b]
        shift = abs(delta - (work_previous[0] - work_previous[b]))
        if not (delta < 0 and abs(delta) > CONTRAST_TO_SHIFT * shift):
            problems.append("A minus {} contrast {:.4e} J is not negative and above {:g} x its last-level "
                            "shift {:.3e} J".format(MODELS[b], delta, CONTRAST_TO_SHIFT, shift))
    bins = (reference or {}).get("rate_sign_bins") or DEFAULT_RATE_BINS
    rows = run.csv_rows("spectral_rates.csv") if (run.dir / "spectral_rates.csv").is_file() else []
    for gate in bins:
        rate = first_interval_rate(rows, gate["channel"], gate["edges_rad_per_m"])
        if rate is None:
            problems.append("spectral_rates.csv lacks the {} bin {}".format(gate["channel"], gate["edges_rad_per_m"]))
        elif not rate * gate["sign"] > RATE_FLOOR_PER_S:
            problems.append("{} 0-100 s rate {:.4e} /s in [{:.6e}, {:.6e}] rad/m is not {} {:g} /s".format(
                gate["channel"], rate, *gate["edges_rad_per_m"], "below -" if gate["sign"] < 0 else "above",
                RATE_FLOOR_PER_S))
    return problems


# Damping in the left-handed and growth in the right-handed A spectrum where
# the outward population resonates (first interval, 0-based legacy bins 31
# and 33). A reference stores these edges; these are the same values.
DEFAULT_RATE_BINS = (
    {"channel": "A left", "edges_rad_per_m": [2.760227522090273e-07, 3.077435620898063e-07], "sign": -1},
    {"channel": "A right", "edges_rad_per_m": [3.4310975906798803e-07, 3.825402746632876e-07], "sign": 1},
)


def mapped_energies(rows):
    """{channel: {cut: [E_j]}} on the common grid, from spectral_rates.csv."""
    energies = {channel: {} for channel in CHANNELS}
    for row in rows:
        channel, start, end = row["channel"], int(row["start_s"]), int(row["end_s"])
        if channel not in energies:
            continue
        energies[channel].setdefault(start, []).append(float(row["magnetic_energy_start_j"]))
        if end == CUTS[-1]:
            energies[channel].setdefault(end, []).append(float(row["magnetic_energy_end_j"]))
    return energies


def close(value, target, relative=MAPPING_RELATIVE):
    return abs(value - target) <= relative * abs(target)


def check_mapping(run):
    problems = []
    for name in CSVS:
        if not (run.dir / name).is_file():
            return ["{} is missing".format(name)]
    fine = run.levels[LEVELS[-1]]
    half = len(fine[0, 0, 0].spectrum) // 2
    spectrum = run.csv_rows("spectrum.csv")
    seed = [float(row["seed_B_J"]) for row in spectrum]
    seed_total = math.fsum(seed)
    energies = mapped_energies(run.csv_rows("spectral_rates.csv"))
    for cut in CUTS:
        a = fine[0, 0, cut].spectrum
        raw = {"A left": float(sum(a[:half], Decimal(0))), "A right": float(sum(a[half:], Decimal(0))),
               "A total": float(sum(a, Decimal(0))), "B resolved": float(sum(fine[1, 0, cut].spectrum, Decimal(0))),
               "B integrated": float(fine[2, 0, cut].spectrum[0])}
        for channel in CHANNELS:
            values = energies[channel].get(cut)
            if values is None or len(values) != len(seed):
                problems.append("spectral_rates.csv lacks {} energies on {} common bins at t={} s".format(
                    channel, len(seed), cut))
                continue
            if not close(math.fsum(values), raw[channel]):
                problems.append("{} at t={} s: common-grid total {:.15e} J differs from the native {:.15e} J".format(
                    channel, cut, math.fsum(values), raw[channel]))
            if channel == "B integrated" and not all(close(v / raw[channel], s / seed_total)
                                                     for v, s in zip(values, seed)):
                problems.append("integrated B at t={} s does not keep the seed fractions".format(cut))
    # P_B = 2 mu0 E_j/(V dk_j) [T^2 m/rad], reported in nT^2 m/rad. Its
    # integral over the linear bin widths must return 2 mu0 E/V.
    to_variance = 2 * physical_constants() / float(run.case["cell_volume_m3"]) * 1e18
    integrals = {}
    for row in run.csv_rows("wave_power_density.csv"):
        width = float(row["k_high_rad_per_m"]) - float(row["k_low_rad_per_m"])
        key = (row["channel"], int(row["time_s"]))
        integrals[key] = integrals.get(key, 0.0) + float(row["magnetic_variance_density_nT2_m_per_rad"]) * width
    expected = {("Common seed", 0): seed_total}
    for channel in CHANNELS:
        for cut, values in energies[channel].items():
            expected[channel, cut] = math.fsum(values)
    if set(integrals) != set(expected):
        problems.append("wave_power_density.csv channels/cuts differ from the spectral history")
    for key, energy in sorted(expected.items()):
        if key in integrals and not close(integrals[key], to_variance * energy):
            problems.append("{} t={} s: integral of P_B dk = {:.12e} nT^2, 2 mu0 E/V = {:.12e} nT^2".format(
                key[0], key[1], integrals[key], to_variance * energy))
    return problems


def png_problem(path):
    """Structural PNG check: signature, chunk CRCs, IHDR..IEND, inflated size."""
    data = path.read_bytes()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return "not a PNG"
    position, chunks, idat = 8, [], b""
    while position + 12 <= len(data):
        length = int.from_bytes(data[position:position + 4], "big")
        kind = data[position + 4:position + 8]
        body = data[position + 8:position + 8 + length]
        crc = data[position + 8 + length:position + 12 + length]
        if len(body) != length or len(crc) != 4 or zlib.crc32(kind + body) != int.from_bytes(crc, "big"):
            return "truncated or corrupt {} chunk".format(kind.decode("latin-1"))
        chunks.append(kind)
        if kind == b"IHDR":
            header = body
        elif kind == b"IDAT":
            idat += body
        position += 12 + length
    if not chunks or chunks[0] != b"IHDR" or chunks[-1] != b"IEND":
        return "missing IHDR or IEND"
    width, height = int.from_bytes(header[0:4], "big"), int.from_bytes(header[4:8], "big")
    depth, colour, interlace = header[8], header[9], header[12]
    channels = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}.get(colour)
    if channels is None or interlace:
        return "unsupported PNG layout"
    try:
        raw = zlib.decompress(idat)
    except zlib.error as error:
        return "image data does not inflate: {}".format(error)
    if len(raw) != height * (1 + (width * channels * depth + 7) // 8):
        return "image data has {} bytes for {}x{}".format(len(raw), width, height)
    return ""


def check_artifacts(run):
    problems = []
    for name in CSVS + tuple(plot + suffix for plot in PLOTS for suffix in (".png", ".pdf")):
        path = run.dir / name
        if not path.is_file() or path.stat().st_size == 0:
            problems.append("{} is missing or empty".format(name))
        elif name.endswith(".png"):
            why = png_problem(path)
            if why:
                problems.append("{}: {}".format(name, why))
        elif name.endswith(".pdf"):
            data = path.read_bytes()
            if not data.startswith(b"%PDF-") or b"%%EOF" not in data[-1024:]:
                problems.append("{}: no PDF header or end marker".format(name))
    spectrum = run.dir / "spectrum.csv"
    if spectrum.is_file() and not problems:
        bins = len(run.csv_rows("spectrum.csv"))
        if bins != OCCUPIED_COMMON_BINS:
            problems.append("spectrum.csv has {} occupied common bins instead of {}".format(bins, OCCUPIED_COMMON_BINS))
    return problems


# The seeded support [2e-8, 8e-7] rad/m covers legacy bins 6-40.
OCCUPIED_COMMON_BINS = 35


def independent_problems(run, reference):
    """[(check, message)] of every reference-independent criterion."""
    problems = [("complete", p) for p in check_complete(run, reference)]
    if problems:
        return problems       # the remaining checks index the complete matrix
    problems += [("ledger", p) for p in check_ledger(run)]
    problems += [("artifacts", p) for p in check_artifacts(run)]
    problems += [("physics", p) for p in check_physics(run, reference)]
    problems += [("mapping", p) for p in check_mapping(run)]
    return problems


# ----------------------------------------------------------------------------- reference
def finest_spectra(run):
    fine = run.levels[LEVELS[-1]]
    return {MODELS[m]: {str(t): [float(v) for v in fine[m, 0, t].spectrum] for t in CUTS} for m in range(3)}


def reference_values(run):
    """Flat {location: (field, value)} of every value the regression compares."""
    values = {}
    for level in LEVELS:
        for (m, f, t), record in run.levels[level].items():
            for field in SCALARS:
                values["{} {} {} t={} {}".format(level_name(level), MODELS[m], ARMS[f], t, field)] = (
                    field, record.scalar(field))
    for model, cuts in finest_spectra(run).items():
        for t, spectrum in cuts.items():
            for j, value in enumerate(spectrum):
                values["{} {} live t={} bin {}".format(level_name(LEVELS[-1]), model, t, j)] = ("spectrum_j", value)
    return values


def stored_values(reference):
    values = {}
    for entry in reference["levels"]:
        level = (entry["pitch_cells"], entry["speed_nodes"], entry["host_step_s"])
        for row in entry["records"]:
            for field in SCALARS:
                values["{} {} {} t={} {}".format(level_name(level), row["model"], row["arm"], row["time_s"],
                                                 field)] = (field, row[field])
    for model, cuts in reference["finest_live_spectra_j"].items():
        for t, spectrum in cuts.items():
            for j, value in enumerate(spectrum):
                values["{} {} live t={} bin {}".format(level_name(LEVELS[-1]), model, t, j)] = ("spectrum_j", value)
    return values


def provenance_changes(reference):
    changed = []
    for group in ("inputs_sha256", "sources_sha256"):
        for name, digest in reference.get(group, {}).items():
            path = ROOT / name
            if not path.is_file():
                changed.append(name + " (missing)")
            elif sha256(path) != digest:
                changed.append(name)
    return changed


def check_reference(run, reference):
    """Problems, and the largest deviation in units of its allowance."""
    current, stored = reference_values(run), stored_values(reference)
    problems, worst = [], (0.0, "", 0.0, 0.0)
    if set(current) != set(stored):
        missing = sorted(set(stored) - set(current))[:3]
        return ["run and reference compare different values (e.g. {})".format(", ".join(missing) or
                                                                               sorted(set(current) - set(stored))[0])], worst
    outside = []
    for location, (field, target) in stored.items():
        value = current[location][1]
        allowance = REFERENCE_RELATIVE * abs(target) + REFERENCE_ABSOLUTE[field]
        deviation = abs(value - target)
        ratio = deviation / allowance if allowance > 0 else (math.inf if deviation else 0.0)
        if ratio > worst[0]:
            worst = (ratio, location, value, target)
        if ratio > 1:
            outside.append(location)
    if outside:
        # The nightly report keeps the first 160 characters of this line
        # (utility/nightly/amps_nightly/legacy.py): count, worst relative
        # change and its location first, then the changed inputs/sources.
        # The exact value pair is in the check log.
        ratio, location, value, target = worst
        changed = provenance_changes(reference)
        problems.append("{}/{} values beyond {:g} rel; worst {:.2g} rel at {}{}".format(
            len(outside), len(stored), REFERENCE_RELATIVE, abs(value - target) / abs(target) if target else math.inf,
            location, "; changed: " + ", ".join(Path(c).name for c in changed) if changed else ""))
    return problems, worst


def byte_identity(run, reference):
    """{product: True/False} for the raw outputs, decks and CSVs (informational)."""
    stored = reference.get("products_sha256", {})
    return {name: (run.dir / name).is_file() and sha256(run.dir / name) == digest for name, digest in stored.items()}


def toolchain():
    """Compiler, interpreter, scientific libraries and C library of this host."""
    compiler = os.environ.get("CXX", "c++")
    try:
        version = subprocess.run([compiler, "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 universal_newlines=True, check=False).stdout.splitlines()[0]
    except (OSError, IndexError):
        version = "unavailable"
    packages = {}
    for name in ("numpy", "scipy", "matplotlib"):
        try:
            packages[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            packages[name] = "missing"
    return {"cxx": compiler, "cxx_version": version, "python": platform.python_version(),
            "python_executable": sys.executable, "packages": packages,
            "libc": " ".join(platform.libc_ver()), "machine": platform.machine()}


# ----------------------------------------------------------------------------- commands
def run_failure(log, exit_file):
    """A one-line reason when the run stage itself did not succeed, else ''."""
    if exit_file is None:
        return ""
    try:
        code = int(Path(exit_file).read_text().split()[0])
    except (OSError, ValueError, IndexError):
        return "ERROR: the run stage recorded no exit status ({})".format(exit_file)
    if code == 0:
        return ""
    lines = [line.strip() for line in Path(log).read_text(errors="replace").splitlines() if line.strip()] \
        if log and Path(log).is_file() else []
    assertion = next((l for l in reversed(lines) if l.startswith("AssertionError")), "")
    if assertion:
        return "FAIL run: run_b12_slab_demo.py {}".format(assertion)
    return "ERROR run: run_b12_slab_demo.py exited with {}: {}".format(code, lines[-1] if lines else "no output")


def report(lines, stream=sys.stdout):
    for line in lines:
        print(line, file=stream, flush=True)


def summary_lines(run):
    gain, work = contrasts(run.levels[LEVELS[-1]])
    lines = ["  2,400 s finest level ({}):".format(level_name(LEVELS[-1]))]
    for m, name in enumerate(MODELS):
        lines.append("    {:<16} magnetic gain {:+.6f} mJ  live-frozen work {:+.6f} mJ".format(
            name, gain[m] * 1e3, work[m] * 1e3))
    for b in (1, 2):
        lines.append("    A minus {:<10} work contrast {:+.6f} mJ".format(MODELS[b], (work[0] - work[b]) * 1e3))
    return lines


def command_check(args):
    reason = run_failure(args.run_log, args.run_exit)
    if reason:
        report([reason], sys.stderr)
        return 1 if reason.startswith("FAIL") else 2
    try:
        run = Run(args.run_dir)
        reference = json.loads(Path(args.reference).read_text())
    except Unusable as error:
        report(["ERROR: {}".format(error)], sys.stderr)
        return 2
    except (OSError, ValueError) as error:
        report(["ERROR: cannot read the reference {}: {}".format(rel(args.reference), error)], sys.stderr)
        return 2
    if reference.get("schema") != 1 or reference.get("test") != TEST_NAME:
        report(["ERROR: {} is not a schema-1 {} reference".format(rel(args.reference), TEST_NAME)], sys.stderr)
        return 2
    problems = independent_problems(run, reference)
    worst = (0.0, "", 0.0, 0.0)
    if not any(check == "complete" for check, _ in problems):
        found, worst = check_reference(run, reference)
        problems += [("reference", p) for p in found]
        report(["{} reference comparison: largest deviation {:.3g} of its allowance{}".format(
            TEST_NAME, worst[0], " at {}: {:.15e} (reference {:.15e})".format(*worst[1:]) if worst[1] else "")])
        report(summary_lines(run))
        identity = byte_identity(run, reference)
        report(["  byte-identical to the reference: {} of {} products{}".format(
            sum(identity.values()), len(identity),
            "" if all(identity.values()) else " (differ: {})".format(
                ", ".join(name for name, same in identity.items() if not same)))])
        changed = provenance_changes(reference)
        report(["  inputs and sources changed since the reference: {}".format(", ".join(changed) or "none")])
        here, then = toolchain(), reference.get("toolchain", {})
        report(["  toolchain: {} | Python {} | {} | {}".format(here["cxx_version"], here["python"],
               ", ".join("{} {}".format(k, v) for k, v in here["packages"].items()), here["libc"])]
               + (["  toolchain differs from the reference: {}".format(", ".join(
                   key for key in ("cxx_version", "python", "packages", "libc", "machine")
                   if here.get(key) != then.get(key)))]
                  if any(here.get(k) != then.get(k) for k in ("cxx_version", "python", "packages", "libc", "machine"))
                  else []))
        timing = [entry.get("wall_s") for entry in run.receipt.get("levels", [])]
        if all(isinstance(t, (int, float)) for t in timing):
            report(["  solver wall time per level: " + ", ".join("{:.1f} s".format(t) for t in timing)])
    if args.report:
        payload = {"schema": 1, "test": TEST_NAME, "status": "FAIL" if problems else "PASS",
                   "problems": [{"check": c, "message": m} for c, m in problems],
                   "largest_deviation_over_allowance": worst[0], "at": worst[1],
                   "reference": rel(args.reference), "run_dir": str(run.dir), "toolchain": toolchain()}
        write_json(Path(args.report), payload)
    if problems:
        first_check, first = problems[0]
        report(["FAIL {}: {}{}".format(first_check, first, " (+{} more)".format(len(problems) - 1)
                                       if len(problems) > 1 else "")]
               + ["  {}: {}".format(c, m) for c, m in problems[1:20]], sys.stderr)
        return 1
    report(["PASS {}".format(TEST_NAME)])
    return 0


def format_json(value, indent=0):
    """JSON with nested objects indented and numeric lists on one line."""
    pad, inner = " " * indent, " " * (indent + 1)
    if isinstance(value, dict):
        if not value:
            return "{}"
        items = ["{}{}: {}".format(inner, json.dumps(key), format_json(item, indent + 1))
                 for key, item in value.items()]
        return "{\n" + ",\n".join(items) + "\n" + pad + "}"
    if isinstance(value, list) and value and all(isinstance(v, (int, float)) for v in value):
        return "[" + ", ".join(json.dumps(v) for v in value) + "]"
    if isinstance(value, list):
        if not value:
            return "[]"
        return "[\n" + ",\n".join(inner + format_json(item, indent + 1) for item in value) + "\n" + pad + "]"
    return json.dumps(value)


def write_json(path, payload):
    """Write atomically: a partial file never replaces a reference or receipt."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=str(path.parent), delete=False) as stream:
        temporary = Path(stream.name)
        stream.write(format_json(payload) + "\n")
        stream.flush()
        os.fsync(stream.fileno())
    os.chmod(str(temporary), 0o644)
    os.replace(str(temporary), str(path))


def git_revision():
    try:
        head = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], stdout=subprocess.PIPE,
                              universal_newlines=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(ROOT), "status", "--porcelain", "--", *map(rel, SOURCES + INPUTS)],
                               stdout=subprocess.PIPE, universal_newlines=True, check=True).stdout.strip()
        return head + ("+modified" if dirty else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def command_generate(args):
    try:
        run = Run(args.run_dir)
    except Unusable as error:
        report(["ERROR: {}".format(error)], sys.stderr)
        return 2
    problems = independent_problems(run, None)
    if problems:
        report(["refusing to freeze a run that fails its own checks:"]
               + ["  {}: {}".format(c, m) for c, m in problems], sys.stderr)
        return 1
    target = Path(args.reference)
    old = json.loads(target.read_text()) if target.is_file() else None
    if old is not None and not args.replace:
        report(["{} exists; pass --replace to regenerate it after review".format(rel(target))], sys.stderr)
        return 1
    fine, previous = run.levels[LEVELS[-1]], run.levels[LEVELS[-2]]
    gain, work = contrasts(fine)
    gain_previous, work_previous = contrasts(previous)
    rates = run.csv_rows("spectral_rates.csv")
    payload = {
        "schema": 1,
        "test": TEST_NAME,
        "description": ("Frozen regression reference of the stationary-slab Track A four-spectrum versus Track B "
                        "resolved and integrated turbulence comparison (run_b12_slab_demo.py). A reviewed baseline "
                        "of the production kernels, not an independent physical solution."),
        "units": {"energy": "J", "work": "J", "streaming": "m^-2 s^-1", "time": "s (plasma frame)",
                  "wavenumber": "rad/m"},
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "generator": "srcSEP/test/turbulence_model_comparison/regression.py generate",
        "source_revision": git_revision(),
        "toolchain": toolchain(),
        "tolerance": {"relative": REFERENCE_RELATIVE, "absolute": REFERENCE_ABSOLUTE},
        "case": run.case,
        "structure": {"levels": [list(level) for level in LEVELS], "cuts_s": list(CUTS), "models": list(MODELS),
                      "native_widths": list(expected_widths(run, None)),
                      "occupied_common_bins": OCCUPIED_COMMON_BINS},
        "summary_2400_s_j": {
            name: {"magnetic_gain": gain[m], "live_minus_frozen_work": work[m],
                   "last_level_shift_gain": gain[m] - gain_previous[m],
                   "last_level_shift_work": work[m] - work_previous[m]} for m, name in enumerate(MODELS)},
        "contrasts_2400_s_j": {
            "A minus " + MODELS[b]: {"work": work[0] - work[b],
                                     "last_level_shift": (work[0] - work[b]) - (work_previous[0] - work_previous[b])}
            for b in (1, 2)},
        "rate_sign_bins": [dict(gate, archived_rate_per_s=first_interval_rate(rates, gate["channel"],
                                                                                 gate["edges_rad_per_m"]))
                           for gate in DEFAULT_RATE_BINS],
        "inputs_sha256": {rel(path): sha256(path) for path in INPUTS},
        "sources_sha256": {rel(path): sha256(path) for path in SOURCES},
        "products_sha256": {name: sha256(run.dir / name) for name in
                            [raw_path(run.dir, l).name for l in LEVELS] + [deck_path(run.dir, l).name for l in LEVELS]
                            + list(CSVS)},
        "levels": [{"pitch_cells": level[0], "speed_nodes": level[1], "host_step_s": level[2],
                    "records": [dict({"model": MODELS[m], "arm": ARMS[f], "time_s": t},
                                     **{field: run.levels[level][m, f, t].scalar(field) for field in SCALARS})
                                for m in range(3) for f in range(2) for t in CUTS]} for level in LEVELS],
        "finest_live_spectra_j": finest_spectra(run),
    }
    if old is not None:
        report(["Replacing {} (generated {}, revision {}). 2,400 s summary, old -> new [mJ]:".format(
            rel(target), old.get("generated_utc"), old.get("source_revision"))])
        for name in MODELS:
            for key in ("magnetic_gain", "live_minus_frozen_work"):
                before = old.get("summary_2400_s_j", {}).get(name, {}).get(key)
                after = payload["summary_2400_s_j"][name][key]
                report(["  {:<16} {:<23} {} -> {:+.9f}  ({})".format(
                    name, key, "{:+.9f}".format(before * 1e3) if before is not None else "absent", after * 1e3,
                    "{:+.3e} relative".format((after - before) / abs(before)) if before else "new")])
    write_json(target, payload)
    report(["wrote {} from {}".format(rel(target), run.dir)] + summary_lines(run))
    return 0


# ----------------------------------------------------------------------------- self-test
def copy_run(run_dir, target):
    """A copy of the products (not the executables) for file-level faults."""
    target.mkdir()
    for path in Path(run_dir).iterdir():
        if path.is_file() and path.name not in ("demo", "demo-sanitized"):
            shutil.copy2(str(path), str(target / path.name))
    return target


def rewrite_csv(path, change):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
        fields = list(rows[0].keys())
    for row in rows:
        change(row)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def command_selftest(args):
    """Each planted fault must be caught by the check that is designed for it."""
    reference = json.loads(Path(args.reference).read_text())
    try:
        baseline = Run(args.run_dir)
    except Unusable as error:
        report(["ERROR selftest: {}".format(error)], sys.stderr)
        return 2
    fine = LEVELS[-1]

    def checks_of(run):
        found = independent_problems(run, reference)
        if not any(check == "complete" for check, _ in found):
            found += [("reference", p) for p in check_reference(run, reference)[0]]
        return {check for check, _ in found}

    def mutate_tokens(run, key, change):
        record = run.levels[fine][key]
        tokens = change(list(record.tokens))
        run.levels[fine][key] = Record(tokens)

    faults = []

    def perturbed_work(run):
        # A 1e-8 relative change, far inside the 0.3-8% review envelope, with
        # a consistent ledger: W + 2 dE_B and the bin sum both still close.
        # The invariants cannot see it; the reference must.
        def change(tokens):
            delta = Decimal(tokens[0]) * Decimal("1e-8")
            tokens[0] = str(Decimal(tokens[0]) + delta)
            tokens[1] = str(Decimal(tokens[1]) - delta / 2)
            largest = max(range(6, len(tokens)), key=lambda j: Decimal(tokens[j]))
            tokens[largest] = str(Decimal(tokens[largest]) - delta / 2)
            return tokens
        mutate_tokens(run, (1, 0, 2400), change)
    faults.append(("small consistent change of B resolved work", perturbed_work, "reference", "ledger"))

    def displaced_debit(run):
        # Move 1e-9 of one A bin's energy to its neighbour: totals, ledger and
        # signs are unchanged, only the spectral reference can see it.
        def change(tokens):
            shift = Decimal(tokens[6 + 40]) * Decimal("1e-9")
            tokens[6 + 40] = str(Decimal(tokens[6 + 40]) - shift)
            tokens[6 + 41] = str(Decimal(tokens[6 + 41]) + shift)
            return tokens
        mutate_tokens(run, (0, 0, 2400), change)
    faults.append(("displaced A bin debit", displaced_debit, "reference", "ledger"))

    def swapped_helicity(run):
        for t in CUTS:
            def change(tokens):
                half = (len(tokens) - 6) // 2
                return tokens[:6] + tokens[6 + half:] + tokens[6:6 + half]
            mutate_tokens(run, (0, 0, t), change)
    faults.append(("swapped A helicities", swapped_helicity, "physics", None))

    def wrong_factor_of_two(run):
        def change(tokens):
            tokens[1] = str(Decimal(tokens[1]) * 2)
            return tokens
        mutate_tokens(run, (2, 0, 1200), change)
    faults.append(("magnetic change doubled", wrong_factor_of_two, "ledger", None))

    def missing_row(run):
        del run.levels[fine][(1, 1, 400)]
    faults.append(("missing row", missing_row, "complete", None))

    def stale_live_rates(run):
        # A live arm that never reads its updated spectrum scatters like the
        # frozen arm: D = 0 and the A-B contrast collapses.
        for m in range(3):
            for t in CUTS:
                live, frozen = run.levels[fine][m, 0, t], run.levels[fine][m, 1, t]
                tokens = list(live.tokens)
                tokens[0] = frozen.tokens[0]
                tokens[1] = str(-Decimal(frozen.tokens[0]) / 2)
                run.levels[fine][m, 0, t] = Record(tokens)
    faults.append(("stale live rates", stale_live_rates, "physics", None))

    def file_faults():
        yield "truncated PNG", lambda d: (d / "comparison.png").write_bytes(
            (d / "comparison.png").read_bytes()[:-5000]), "artifacts"
        yield "absent plot", lambda d: (d / "spectrum_and_rates.pdf").unlink(), "artifacts"

        def log_width(d):
            # P_B divided by the logarithmic width ln(k_high/k_low) instead of
            # the linear width k_high - k_low of each clipped bin.
            def change(row):
                if row["channel"] == "A total":
                    low, high = float(row["k_low_rad_per_m"]), float(row["k_high_rad_per_m"])
                    row["magnetic_variance_density_nT2_m_per_rad"] = repr(
                        float(row["magnetic_variance_density_nT2_m_per_rad"]) * (high - low) / math.log(high / low))
            rewrite_csv(d / "wave_power_density.csv", change)
        yield "log-width spectral conversion", log_width, "mapping"

        def flipped_rate(d):
            def change(row):
                if (row["channel"] == "A right" and row["start_s"] == "0"
                        and math.isclose(float(row["k_low_rad_per_m"]), DEFAULT_RATE_BINS[1]["edges_rad_per_m"][0],
                                         rel_tol=1e-12)):
                    row["energy_log_rate_s_inv"] = repr(-float(row["energy_log_rate_s_inv"]))
            rewrite_csv(d / "spectral_rates.csv", change)
        yield "flipped first-interval A right rate", flipped_rate, "physics"

    lines, missed = [], []
    clean = checks_of(baseline)
    if clean:
        report(["FAIL selftest: the unmodified run already fails {}".format(", ".join(sorted(clean)))], sys.stderr)
        return 1
    for name, plant, expected, absent in faults:
        run = Run(args.run_dir)
        plant(run)
        found = checks_of(run)
        ok = expected in found and (absent is None or absent not in found)
        lines.append("  {:<45} {:<10} {}".format(name, expected, "detected" if ok else "MISSED ({})".format(
            ", ".join(sorted(found)) or "nothing")))
        if not ok:
            missed.append(name)
    with tempfile.TemporaryDirectory() as scratch:
        for index, (name, plant, expected) in enumerate(file_faults()):
            directory = copy_run(args.run_dir, Path(scratch) / str(index))
            plant(directory)
            found = checks_of(Run(directory))
            ok = expected in found
            lines.append("  {:<45} {:<10} {}".format(name, expected, "detected" if ok else "MISSED ({})".format(
                ", ".join(sorted(found)) or "nothing")))
            if not ok:
                missed.append(name)
    total = len(faults) + 4
    report(["{} checker self-test: {} of {} planted faults detected by their named checks".format(
        TEST_NAME, total - len(missed), total)] + lines)
    if missed:
        report(["FAIL selftest: planted fault(s) not detected: {}".format(", ".join(missed))], sys.stderr)
        return 1
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    for name, text in (("check", "score a run against the invariants and the frozen reference"),
                       ("generate", "write the reference from a run that passes the independent checks"),
                       ("selftest", "require planted faults to be rejected by their named checks")):
        command = sub.add_parser(name, help=text)
        command.add_argument("run_dir", type=Path, help="output directory of run_b12_slab_demo.py")
        command.add_argument("--reference", type=Path, default=DEFAULT_REFERENCE,
                             help="reference JSON (default: %(default)s)")
        if name == "check":
            command.add_argument("--run-log", type=Path, help="combined output of the run stage")
            command.add_argument("--run-exit", type=Path, help="file holding the run stage's exit status")
            command.add_argument("--report", type=Path, help="also write a JSON receipt here")
        if name == "generate":
            command.add_argument("--replace", action="store_true", help="replace an existing reference")
    args = parser.parse_args()
    return {"check": command_check, "generate": command_generate, "selftest": command_selftest}[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
