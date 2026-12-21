#!/usr/bin/env python3
"""Read oxygen-beam figures and build a documented ballistic TOF control."""

import argparse
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import matplotlib
import numpy as np
from PIL import Image
from scipy.ndimage import label, maximum_filter
from scipy.signal import fftconvolve

matplotlib.use("Agg")
import matplotlib.pyplot as plt


# PDF edition, identifier and exact dimensions of each source raster. The
# calibration below applies to these files, with pixel coordinates measured
# from the top left of each embedded bitmap.
SOURCES = {
    "goto-paper": (
        "goto/ap5c02500.pdf", "10.1021/acsapm.5c02500",
        "8ea9a65a4b925e0a1a8956a00b5d05a4b7af9d8ac9550d15ec7bddee2471a1b2",
    ),
    "goto-si": (
        "goto/ap5c02500_si_001.pdf", "10.1021/acsapm.5c02500.s001",
        "a986cd82e71f4dfed9ecc6d8370ae49f62ce2dcdea9b98b47115793c145be758",
    ),
    "minton-si": (
        "minton/am1c14196_si_001.pdf", "10.1021/acsami.1c14196.s001",
        "c32417f4930c3e36cb1344e4c886da6dfdfa51d710105ddc5faf517c6bb544b1",
    ),
}
GOTO_FLIGHT_PATH_M = 0.344   # Section 2.4, surface to detector ionizer.
MINTON_FLIGHT_PATH_M = 0.344  # Section 2.3 of the Minton preprint.
MINTON_WALL_TEMPERATURE_K = 677.0  # Section 2.4 sapphire case.
MOLAR_GAS_CONSTANT_KJ_MOL_K = 0.00831446261815324
OXYGEN_MOLAR_MASS_KG = 0.0159994  # O atom on the chemical molar mass scale.
GOTO_MEAN_ENERGY_KJ_MOL = 482.3
GOTO_FWHM_KJ_MOL = 70.74
GOTO_ANGLE_RANGES = {30: (25, 85), 45: (10, 85), 60: (0, 85), 70: (0, 85)}


@dataclass(frozen=True)
class Axis:
    """Affine raster calibration with a one-pixel tick readback allowance."""

    slope: float
    intercept: float
    bound: float

    def __call__(self, pixel):
        return self.slope * pixel + self.intercept


def axis(pixels, values):
    slope, intercept = np.polyfit(pixels, values, 1)
    residual = max(abs(slope * np.asarray(pixels) + intercept - values))
    if residual > abs(slope):
        raise ValueError("The plot ticks do not agree within one source pixel")
    return Axis(slope, intercept, residual + abs(slope))


@dataclass(frozen=True)
class Panel:
    """Source panel, documented angles and rectangle of the plotted data."""

    figure: str
    name: str
    incident: int
    detector: int
    left: int
    right: int
    top: int
    bottom: int
    x_axis: Axis
    y_axis: Axis


def get_bitmap(pdf, page, index, size):
    with TemporaryDirectory() as temporary:
        prefix = Path(temporary) / "source"
        subprocess.run(
            ["pdfimages", "-f", str(page), "-l", str(page), "-png", str(pdf), str(prefix)],
            check=True,
        )
        with Image.open(prefix.parent / f"source-{index:03}.png") as image:
            if image.size != size:
                raise ValueError(f"Unexpected image size on page {page} of {pdf}")
            return np.asarray(image.convert("RGB"))


def spectrum(bitmap):
    """Recover the atomic O curve of Goto Figure 2b, preserving arbitrary scale."""
    energy = axis([118, 197, 276, 354, 433, 511, 590],
                  [200, 400, 600, 800, 1000, 1200, 1400])
    ordinate = axis([697, 391], [0, 1])
    red, green, blue = np.moveaxis(bitmap, -1, 0)
    blue_trace = (red < 110) & (green < 110) & (blue > 150)
    # Keep the connected line inside the plotting panel. The nearby blue
    # energy annotation starts within the selected x range.
    trace, count = label(blue_trace[380:699, 181:275], structure=np.ones((3, 3)))
    if not count:
        raise ValueError("Figure 2b blue spectrum was not found")
    sizes = np.bincount(trace.ravel())
    spectrum_id = np.argmax(sizes[1:]) + 1
    points = []
    for offset in range(trace.shape[1]):
        pixels = np.flatnonzero(trace[:, offset] == spectrum_id) + 380
        if pixels.size:
            x = 181 + offset
            midpoint = float(np.median(pixels))
            points.append({
                "figure": "2b", "source_x_px": x, "source_y_px": midpoint,
                "incident_energy_kJ_mol": energy(x),
                "energy_readback_bound_kJ_mol": energy.bound,
                "plotted_energy_density_arb": ordinate(midpoint),
                "density_low_arb": ordinate(pixels[-1]) - ordinate.bound,
                "density_high_arb": ordinate(pixels[0]) + ordinate.bound,
            })
    return points


def goto_panels():
    # Four columns span 0–1000 microseconds and share the ordinate per row.
    columns = [(98, 388), (431, 720), (763, 1053), (1095, 1385)]
    rows = [(100, 333, 309, 123), (333, 566, 542, 355), (566, 799, 775, 588)]
    for column, ((left, right), incident) in enumerate(zip(columns, (70, 60, 45, 30))):
        x_axis = axis([left, right - 1], [0, 1000])
        for row, ((top, bottom, zero, eighty), detector) in enumerate(zip(rows, (75, 55, 30))):
            y_axis = axis([zero, eighty], [0, 80])
            yield Panel("S7", chr(ord("a") + 3 * column + row), incident, detector,
                        left, right, top, bottom, x_axis, y_axis)


def minton_panels():
    # Figure S6 has three panels in one image. The upper panel also has an
    # independent 2.0 tick to check the shared spacing.
    x_axis = axis([114, 228, 342, 455, 569], [0, 100, 200, 300, 400])
    rows = [
        (73, 367, [340, 206, 73], [0, 1, 2]),
        (367, 659, [633, 499], [0, 1]),
        (659, 953, [928, 793], [0, 1]),
    ]
    for (top, bottom, pixels, values), detector in zip(rows, (75, 55, 30)):
        yield Panel("S6", str(detector), 70, detector, 114, 570, top, bottom,
                    x_axis, axis(pixels, values))


def visible_tof(bitmap, panels):
    """Read yellow measurement glyph pixels, leaving obscured columns blank.

    Each column describes the span of visible glyphs within source pixel
    resolution. A marker covers several columns, especially in a steep peak.
    The result is an image envelope, with no inferred marker centers, sample
    count, uncertainty bars or fitted component coefficients.
    """
    red, green, blue = np.moveaxis(bitmap, -1, 0)
    yellow = (np.minimum(red, green) > 125) & (
        np.minimum(red, green).astype(int) - blue > 48
    ) & (abs(red.astype(int) - green.astype(int)) < 55)
    points = []
    for panel in panels:
        left, right, top, bottom = panel.left, panel.right, panel.top, panel.bottom
        interior = yellow[top + 1:bottom - 1, left + 1:right - 1].copy()
        if panel.figure == "S7":
            # Each orange BSF-30 label lies between offsets 123 and 204 in
            # this rectangle. Exclude the full inset, above the TOF tails
            # and away from the measured leading peaks in every panel.
            interior[:170, 88:260] = False
        else:
            # The gray sapphire diagrams contain anti-aliased strokes with
            # yellow compression artifacts. They lie above the signal tail.
            interior[:230, 242:] = False
            if panel.detector == 75:
                # The fit legend likewise produces yellow JPEG halos. The
                # rectangle is above the measured curve at these times.
                interior[45:108, 88:158] = False
        for offset in range(interior.shape[1]):
            pixels = np.flatnonzero(interior[:, offset]) + top + 1
            if pixels.size:
                x = left + offset + 1
                points.append({
                    "figure": panel.figure, "panel": panel.name,
                    "incidence_deg": panel.incident, "detector_deg": panel.detector,
                    "source_x_px": x, "source_y_top_px": int(pixels[0]),
                    "source_y_bottom_px": int(pixels[-1]), "tof_us": panel.x_axis(x),
                    "tof_readback_bound_us": panel.x_axis.bound,
                    "visible_signal_low_arb": panel.y_axis(pixels[-1]) - panel.y_axis.bound,
                    "visible_signal_high_arb": panel.y_axis(pixels[0]) + panel.y_axis.bound,
                    "top_edge_visible": bool(pixels[0] <= top + 2),
                })
    return points


def angular_flux(bitmap):
    """Recover isolated Figure S9 total atomic-O flux markers.

    Colored disk interiors identify incidence. Marker centers must agree
    with a nominal detector setting from Section 2.4 before being assigned
    an exact angle. Unseparated markers remain gaps in the output.
    """
    red, green, blue = np.moveaxis(bitmap, -1, 0)
    masks = {
        70: (red > 220) & (green > 220) & (blue < 50),
        60: (red > 220) & (green < 45) & (blue < 45),
        45: (red < 50) & (green < 50) & (blue > 215),
        30: (red < 40) & (green > 100) & (green < 165) & (blue < 60),
    }
    yy, xx = np.mgrid[-13:14, -13:14]
    radius_squared = xx**2 + yy**2
    interior = radius_squared <= 8**2
    ring = (radius_squared >= 11**2) & (radius_squared <= 13**2)
    template = interior / interior.sum() - 0.4 * ring / ring.sum()
    origin_x, origin_y = 478, 551
    radial = axis([551, 468, 383, 300], [0, 10, 20, 30])
    points = []
    for incident, mask in masks.items():
        score = fftconvolve(mask, template, mode="same")
        maxima = (score >= 0.62) & np.isclose(score, maximum_filter(score, size=7), atol=1e-10)
        # Ignore legend glyphs, the annotation arrow and the orange specimen.
        roi = np.zeros_like(maxima)
        roi[373:549, 465:736] = True
        regions, count = label(maxima & roi)
        candidates = {}
        first, last = GOTO_ANGLE_RANGES[incident]
        for region in range(1, count + 1):
            pixels_y, pixels_x = np.nonzero(regions == region)
            x, y = pixels_x.mean(), pixels_y.mean()
            raw_angle = np.degrees(np.arctan2(x - origin_x, origin_y - y))
            angle = 5 * round(raw_angle / 5)
            if first <= angle <= last and abs(raw_angle - angle) <= 1.4:
                candidates.setdefault(angle, []).append((x, y, raw_angle))
        for angle, group in sorted(candidates.items()):
            if len(group) != 1:
                continue
            x, y, raw_angle = group[0]
            # Propagate two pixels of center uncertainty in each direction
            # in addition to the fitted tick-origin calibration bound.
            radius = np.hypot(x - origin_x, origin_y - y)
            points.append({
                "figure": "S9", "incidence_deg": incident, "detector_deg": angle,
                "readback_detector_deg": raw_angle, "source_x_px": x, "source_y_px": y,
                "relative_total_flux_arb": radial(origin_y - radius),
                "flux_readback_bound_arb": radial.bound + np.sqrt(8) * abs(radial.slope),
            })
    return points


def ballistic_signal(energy_kj_mol, energy_flux_pdf, path, molar_mass):
    """Map a positive outgoing flux spectrum to an ideal density TOF signal.

    All particles leave the point surface simultaneously and are accepted
    along one ray. Start with number flux per energy in kJ/mol. For
    v = L/t, dE/dt = -2E/t and the ionizer counts number density,
    so N(t) = P(E) |dE/dt| / v. This reproduces Goto Section 2.4,
    P(E) proportional to t² N(t), with flight time in seconds here.
    """
    energy = np.asarray(energy_kj_mol, dtype=float)
    pdf = np.asarray(energy_flux_pdf, dtype=float)
    if (energy.ndim != 1 or energy.shape != pdf.shape or not np.isfinite(energy).all()
            or not np.isfinite(pdf).all() or np.any(energy <= 0) or np.any(pdf < 0)
            or not np.isfinite(path) or not np.isfinite(molar_mass)
            or path <= 0 or molar_mass <= 0):
        raise ValueError("Expected finite positive energies, path and mass, and nonnegative flux")
    speed = np.sqrt(2 * 1000 * energy / molar_mass)
    time = path / speed
    signal = pdf * (2 * energy / time) / speed
    return time, signal


def spectrum_metrics(points):
    """Integrate the readback curve for calibration QA, over its visible support."""
    energy = np.array([row["incident_energy_kJ_mol"] for row in points])
    density = np.maximum([row["plotted_energy_density_arb"] for row in points], 0)
    if len(points) < 20 or np.max(np.diff(energy)) > 4:
        raise ValueError("The digitized incident spectrum is incomplete")
    area = np.trapz(density, energy)
    mean = np.trapz(energy * density, energy) / area
    maximum = np.argmax(density)
    half = density[maximum] / 2
    rising = slice(0, maximum + 1)
    falling = slice(None, maximum - 1, -1)
    def crossing(trace, level, side):
        # Scan from the low-signal exterior. The cumulative maximum takes
        # the first crossing even if the raster stroke flickers by a pixel.
        ascending = np.maximum.accumulate(trace[side])
        index = np.searchsorted(ascending, level, side="left")
        if index == 0 or index == ascending.size:
            raise ValueError("A spectrum half-maximum crossing is absent")
        return np.interp(level, ascending[index - 1:index + 1],
                         energy[side][index - 1:index + 1])

    left = crossing(density, half, rising)
    right = crossing(density, half, falling)
    fwhm = right - left
    low = np.maximum([row["density_low_arb"] for row in points], 0)
    high = np.array([row["density_high_arb"] for row in points])
    x_error = max(row["energy_readback_bound_kJ_mol"] for row in points)
    # Opposite stroke envelopes and opposite half-peak bounds supply the
    # earliest and latest crossings. These bounds concern the printed curve.
    # They do not express uncertainty in the beam measurement.
    early_left = crossing(high, low.max() / 2, rising) - x_error
    late_left = crossing(low, high.max() / 2, rising) + x_error
    early_right = crossing(low, high.max() / 2, falling) - x_error
    late_right = crossing(high, low.max() / 2, falling) + x_error
    return energy, density / area, mean, fwhm, (early_right - late_left, late_right - early_left)


def save_csv(path, points):
    if not points:
        raise ValueError(f"No figure points extracted for {path.name}")
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=tuple(points[0]))
        writer.writeheader()
        writer.writerows(points)


def plot_tof(path, rows, panels, title, controls):
    incidence = sorted({panel.incident for panel in panels}, reverse=True)
    detector = sorted({panel.detector for panel in panels}, reverse=True)
    fig, axes = plt.subplots(len(detector), len(incidence), squeeze=False,
                             sharex=True, sharey=True,
                             figsize=(max(5, 3.1 * len(incidence)), 7.7))
    for index_y, final in enumerate(detector):
        for index_x, initial in enumerate(incidence):
            plot = axes[index_y, index_x]
            subset = [row for row in rows if row["incidence_deg"] == initial
                      and row["detector_deg"] == final]
            plot.vlines([row["tof_us"] for row in subset],
                        [row["visible_signal_low_arb"] for row in subset],
                        [row["visible_signal_high_arb"] for row in subset],
                        color="#255c78", linewidth=0.65)
            if (initial, final) in controls:
                # One fixed normalized control is shared by all its eligible
                # directions. The measured ordinates remain unscaled.
                tof, normalized, control_label = controls[initial, final]
                reference = plot.twinx()
                reference.plot(tof, normalized, color="#b34821", lw=1.2)
                reference.set_xlim(0, max(panel.x_axis(panel.right - 1) for panel in panels))
                reference.set_ylim(-0.08, 1.12)
                reference.set_ylabel(control_label, color="#b34821", fontsize=8)
            plot.set_title(f"{initial}° incidence, {final}° detector", fontsize=9)
            plot.grid(alpha=0.2)
    fig.suptitle(title)
    fig.text(0.5, 0.015, "Published flight time (µs)", ha="center")
    fig.text(0.015, 0.5, "Visible detector signal (published arbitrary units)",
             va="center", rotation="vertical")
    fig.tight_layout(rect=[0.035, 0.04, 1, 0.97])
    fig.savefig(path, metadata={"CreationDate": None})
    plt.close(fig)


def plot_spectrum_flux(path, spectrum_rows, flux_rows):
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.0, 4.0))
    left.plot([r["incident_energy_kJ_mol"] for r in spectrum_rows],
              [r["plotted_energy_density_arb"] for r in spectrum_rows], color="#255c78")
    left.set(xlabel="Incident energy (kJ/mol)", ylabel="Plotted density (arbitrary units)",
             title="Atomic-oxygen beam")
    for incidence in (30, 45, 60, 70):
        rows = [r for r in flux_rows if r["incidence_deg"] == incidence]
        right.errorbar([r["detector_deg"] for r in rows],
                       [r["relative_total_flux_arb"] for r in rows],
                       yerr=[r["flux_readback_bound_arb"] for r in rows],
                       fmt="o", markersize=3.5, label=f"{incidence}° incidence")
    right.set(xlabel="Detector angle from normal (°)", ylabel="Relative flux (arbitrary units)",
              title="Scattered atomic-oxygen flux")
    right.legend(fontsize=8)
    left.grid(alpha=0.2)
    right.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(path, metadata={"CreationDate": None})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-root", type=Path, required=True, help="gas-surface-interaction raw directory")
    parser.add_argument("--output", type=Path, required=True, help="new directory for derived products")
    args = parser.parse_args()
    paths = {}
    for key, (relative, _, expected) in SOURCES.items():
        path = args.raw_root / relative
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"PDF differs from the edition calibrated in this script: {path}")
        paths[key] = path

    incident = spectrum(get_bitmap(paths["goto-paper"], 3, 0, (625, 805)))
    goto = list(goto_panels())
    minton = list(minton_panels())
    goto_tof = visible_tof(get_bitmap(paths["goto-si"], 7, 0, (1429, 904)), goto)
    minton_tof = visible_tof(get_bitmap(paths["minton-si"], 4, 2, (607, 1061)), minton)
    flux = angular_flux(get_bitmap(paths["goto-si"], 9, 0, (957, 644)))
    energy, pdf, mean, fwhm, fwhm_bounds = spectrum_metrics(incident)
    times, signal = ballistic_signal(energy, pdf, GOTO_FLIGHT_PATH_M, OXYGEN_MOLAR_MASS_KG)
    # Specular reflection preserves speed. Rescale the ideal arrival pulse to
    # unit maximum solely for display; this does not rescale the observations.
    normalized = signal / signal.max()
    control = [
        {"incident_energy_kJ_mol": e, "ideal_tof_us": t * 1e6, "ideal_max_scaled_signal": s}
        for e, t, s in zip(energy[::-1], times[::-1], normalized[::-1])
    ]
    # An equilibrium fully diffuse wall emits flux with energy PDF
    # E exp(-E/RT)/(RT)^2 at every outward direction. The Lambert factor
    # cancels in conditional, direction-specific shape. No detector gain
    # or relative angle-dependent flux is inferred from this control.
    thermal_energy = MOLAR_GAS_CONSTANT_KJ_MOL_K * MINTON_WALL_TEMPERATURE_K
    diffuse_energy = thermal_energy * np.geomspace(100, 1e-5, 1001)
    diffuse_pdf = diffuse_energy * np.exp(-diffuse_energy / thermal_energy) / thermal_energy**2
    diffuse_times, diffuse_signal = ballistic_signal(
        diffuse_energy, diffuse_pdf, MINTON_FLIGHT_PATH_M, OXYGEN_MOLAR_MASS_KG)
    diffuse_normalized = diffuse_signal / diffuse_signal.max()
    diffuse_control = [
        {"outgoing_energy_kJ_mol": e, "ideal_tof_us": t * 1e6, "ideal_max_scaled_signal": s}
        for e, t, s in zip(diffuse_energy, diffuse_times, diffuse_normalized)
    ]

    summary_rows = []
    for source, rows, panels in (("Goto", goto_tof, goto), ("Minton", minton_tof, minton)):
        for panel in panels:
            subset = [row for row in rows if row["panel"] == panel.name]
            if len(subset) < 25:
                raise ValueError(f"Insufficient visible markers in {source} panel {panel.name}")
            summary_rows.append({
                "source": source, "figure": panel.figure, "panel": panel.name,
                "incidence_deg": panel.incident, "detector_deg": panel.detector,
                "visible_pixel_columns": len(subset),
                "earliest_visible_tof_us": subset[0]["tof_us"],
                "latest_visible_tof_us": subset[-1]["tof_us"],
                "has_visible_yellow_at_top_edge": any(row["top_edge_visible"] for row in subset),
                "absolute_comparison": "SKIPPED",
            })
    if any(sum(row["incidence_deg"] == incidence for row in flux) < 5 for incidence in GOTO_ANGLE_RANGES):
        raise ValueError("Insufficient independently identified angular flux markers")
    args.output.mkdir(parents=True, exist_ok=False)
    files = {
        "goto-incident-spectrum.csv": incident,
        "goto-atomic-o-tof.csv": goto_tof,
        "goto-angular-flux.csv": flux,
        "minton-sapphire-tof.csv": minton_tof,
        "ideal-specular-impulse.csv": control,
        "ideal-diffuse-impulse.csv": diffuse_control,
        "tof-panel-summary.csv": summary_rows,
    }
    for name, rows in files.items():
        save_csv(args.output / name, rows)
    plot_tof(args.output / "goto-atomic-o-tof.pdf", goto_tof, goto,
             "Goto B-3 oxygen-beam data and ideal specular timing control",
             {(30, 30): (times * 1e6, normalized, "Ideal specular impulse")})
    plot_tof(args.output / "minton-sapphire-tof.pdf", minton_tof, minton,
             "Minton R-plane sapphire and ideal diffuse timing control",
             {(70, final): (diffuse_times * 1e6, diffuse_normalized, "Ideal diffuse impulse")
              for final in (75, 55, 30)})
    plot_spectrum_flux(args.output / "goto-spectrum-and-flux.pdf", incident, flux)
    metadata = {
        "sources": {key: {"path": relative, "doi": doi, "sha256": checksum}
                    for key, (relative, doi, checksum) in SOURCES.items()},
        "data_status": "Published plot readback. No complete counts, calibration fit or validation score.",
        "sampling": "One row per visible source pixel column or accepted angular marker. TOF markers may overlap.",
        "units": {"tof": "microseconds from published time origin",
                  "angles": "degrees from surface normal in the plane of incidence",
                  "density": "published arbitrary units"},
        "limits": [
            "Goto used a mixed O/O2 beam. Only S7 atomic-O measurements are read back.",
            "The angular insets are explicitly masked. Missing or overplotted glyphs remain gaps.",
            "TOF ordinate span and angular mark uncertainty describe image readback only.",
            "An ideal point-detector specular pulse is shown for the nominal 30° to 30° ray only.",
            "An ideal point-detector diffuse pulse at 677 K is shown for all three sapphire angles.",
            "Goto does not specify a joint incident timing and velocity distribution, detector acceptance or exact sample temperature.",
            "An absolute simulated and measured TOF mismatch cannot be scored.",
            "Minton held the sapphire sample at 677 K after oxygen pre-exposure, while the Hocker R-plane calculations equilibrated the slabs at 300 K.",
            "Minton sapphire and Hocker R-plane calculations have comparable incidence and mean beam energy; velocity triples and measurement response are needed for a TOF prediction.",
        ],
        "goto_spectrum_mean_kJ_mol": mean,
        "goto_spectrum_fwhm_kJ_mol": fwhm,
        "goto_spectrum_fwhm_readback_bounds_kJ_mol": fwhm_bounds,
        "goto_paper_reported_mean_kJ_mol": GOTO_MEAN_ENERGY_KJ_MOL,
        "goto_paper_reported_fwhm_kJ_mol": GOTO_FWHM_KJ_MOL,
        "goto_specular_ideal_peak_us": float(times[np.argmax(normalized)] * 1e6),
        "minton_diffuse_ideal_peak_us": float(diffuse_times[np.argmax(diffuse_normalized)] * 1e6),
        "minton_tof_geometry_reference": "10.26434/chemrxiv-2021-x41bm-v2, Sections 2.3 and 2.4",
        "counts": {name: len(rows) for name, rows in files.items()},
    }
    (args.output / "manifest.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    main()
