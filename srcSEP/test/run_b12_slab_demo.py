#!/usr/bin/env python3
"""Build and run the same-condition Track A/Track B kinetic slab demonstration."""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

from b12_paired_comparison import remap
from b12_paired_contract import PHYSICS, ROOT, digest
from run_b12_paired_models import write_report

sys.path.insert(0, str(PHYSICS))
from b11_legacy_benchmark_reference import grid, read_contract
from b12_paired_reference import projected_bands, shell_ordinates

SEP = ROOT/"srcSEP"
MODELS = ("A four-spectrum", "B resolved", "B integrated")
CUTS = (0, 100, 400, 1200, 2400)
SOURCES = tuple(SEP/path for path in ("test/b9/b12_slab_demo.cpp", "util/sep_resonant_collision.cpp",
                                      "util/sep_b9_legacy_exchange.cpp", "util/sep_b8_legacy_rates.cpp"))
COMMON = ROOT/"src/models/sep_common/sep_transport_common.cpp"
LEVELS = ((120, 12, 20), (240, 24, 10), (480, 32, 5))
SPECTRAL_COLORS = {"A left": "#655390", "A right": "#145b83", "A total": "#145b83",
                   "B resolved": "#c3632f", "B integrated": "#54834b"}


def build(output, sanitized=False):
    exe = output/("demo-sanitized" if sanitized else "demo")
    flags = ["-std=c++11", "-O1" if sanitized else "-O2", "-g",
             "-Wall", "-Wextra", "-Werror", "-Wpedantic"]
    if sanitized:
        flags += ["-fsanitize=address,undefined", "-fno-omit-frame-pointer", "-no-pie"]
    command = [os.environ.get("CXX", "c++"), *flags, "-I"+str(ROOT), "-I"+str(SEP/"util"),
               *map(str, SOURCES), str(COMMON), "-o", str(exe)]
    with (output/(exe.name+"-build.log")).open("w") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    return exe, command


def run_level(exe, output, level, deck, shell, a_edges, a_seed, b_seed, duration=2400):
    pitch, speed, step = level
    momentum, density = shell_ordinates(deck, shell, {"speed_nodes": speed, "density_per_m3": 250})
    config = output/f"slab-{pitch}-{speed}-{step}-{duration}.dat"
    # Same smooth asymmetric distribution, wave seed and density for both
    # models. An even term differentiates the two resonant hemispheres.
    mu0 = deck.field**2/(deck.rho*deck.alfven**2)
    rows = [(pitch, step, duration, len(a_seed), speed, deck.field, deck.rho, deck.mass,
             deck.charge, deck.c, mu0, deck.volume, .2, .2), a_edges, a_seed, b_seed, *zip(momentum, density)]
    config.write_text("".join(" ".join(map(str, row))+"\n" for row in rows))
    log_path = config.with_suffix(".log")
    began = time.monotonic()
    with log_path.open("w") as log:
        # Match the existing compiled B12 probes. Keep ASan and UBSan
        # enabled in sandboxes whose process tracing blocks LeakSanitizer.
        env = {**os.environ, "ASAN_OPTIONS": "detect_leaks=0", "UBSAN_OPTIONS": "halt_on_error=1"}
        result = subprocess.run([str(exe), str(config)], stdout=subprocess.PIPE, stderr=log, text=True, env=env)
    if result.returncode:
        raise RuntimeError(log_path.read_text())
    stdout = config.with_suffix(".txt")
    stdout.write_text(result.stdout)
    cuts = (0, duration) if duration < 100 else CUTS
    expected = {(m, f, t) for m in range(3) for f in range(2) for t in cuts}
    data = {}
    for line in result.stdout.splitlines():
        m, f, t, *fields = line.split()
        key = int(m), int(f), int(t)
        if key in data or key not in expected:
            raise ValueError("unrecognized or duplicate model/arm/cut")
        work, dw, stream, count, holding, balance, *spectrum = map(float, fields)
        expected_bins = (2*len(a_seed), len(b_seed), 1)[key[0]]
        if (len(spectrum) != expected_bins or not np.isfinite([work, dw, stream, count, holding,
                                                               balance, *spectrum]).all()):
            raise ValueError("malformed slab result")
        if not math.isclose(count, 250*deck.volume, rel_tol=2e-12) or abs(balance) > 2e-10:
            raise AssertionError(f"particle number or energy ledger at {key}: {count=} {balance=}")
        if min(spectrum) < 0 or (key[1] and dw != 0) or (not key[1] and holding != 0):
            raise AssertionError(f"invalid live or held reservoir at {key}")
        data[key] = {"work_j": work, "magnetic_change_j": dw, "streaming_per_m2_s": stream,
                     "represented_count": count, "holding_j": holding, "residual_j": balance,
                     "magnetic_j": spectrum}
    if set(data) != expected:
        raise ValueError("missing model/arm/cut")
    return data, {"host_step_s": step, "pitch_cells": pitch, "speed_nodes": speed,
                  "input_sha256": digest(config), "raw_sha256": digest(stdout),
                  "wall_s": time.monotonic()-began}


def physical_checks(coarse, fine):
    # Sizing a demonstrator needs a resolved *difference*, not just a
    # convergence result on the much larger conserved energy or work.
    def outcomes(rows, model):
        live = rows[model, 0, 2400]
        held = rows[model, 1, 2400]
        return live["magnetic_change_j"], live["work_j"]-held["work_j"]
    final = {}
    for m, name in enumerate(MODELS):
        live, contrast = outcomes(fine, m)
        prior, prior_contrast = outcomes(coarse, m)
        if live <= 0 or contrast >= 0:
            raise AssertionError(f"expected SEP-driven growth and stronger live scattering for {name}")
        final[name] = {"magnetic_growth_J": live, "live_minus_frozen_work_J": contrast,
                       "last_mesh_shift_growth_J": live-prior,
                       "last_mesh_shift_feedback_J": contrast-prior_contrast}
    for b in MODELS[1:]:
        a, other = final[MODELS[0]], final[b]
        delta = a["live_minus_frozen_work_J"]-other["live_minus_frozen_work_J"]
        mesh = abs(a["last_mesh_shift_feedback_J"]-other["last_mesh_shift_feedback_J"])
        final[b]["a_minus_b_feedback_J"] = delta
        final[b]["a_minus_b_last_mesh_shift_J"] = mesh
        final[b]["a_minus_b_resolved_by_last_mesh_change"] = abs(delta) > mesh
    return final


def spectral_history(rows, a_edges, b_edges, b_seed, seed_j):
    """Compare energies on the same clipped legacy bins before taking ratios."""
    bins = np.flatnonzero(b_seed > 0)
    n = len(a_edges)-1
    history = {name: [] for name in ("A left", "A right", "A total", "B resolved", "B integrated")}
    for cut in CUTS:
        magnetic = rows[0, 0, cut]["magnetic_j"]
        remapped = []
        for values in (magnetic[:n], magnetic[n:]):
            projected, exterior = remap(a_edges, values, b_edges)
            if exterior != 0.:
                raise ArithmeticError("spectral output escaped the common physical band")
            remapped.append(np.asarray(projected)[bins])
        left, right = remapped
        history["A left"].append(left)
        history["A right"].append(right)
        history["A total"].append(left+right)
        history["B resolved"].append(np.asarray(rows[1, 0, cut]["magnetic_j"])[bins])
        integrated = rows[2, 0, cut]["magnetic_j"][0]
        # Integrated B stores a total only. Its bin energy follows the
        # fixed seed shape, so every seeded bin has the same log rate.
        history["B integrated"].append(b_seed[bins]*integrated/seed_j)
    return bins, {name: np.asarray(energy) for name, energy in history.items()}


def caption(fig, slot, lines):
    axis = fig.add_subplot(slot)
    axis.set_axis_off()
    axis.text(0, .95, "\n".join(lines), va="top", fontsize=9, linespacing=1.4)


def spectral_steps(axis, edges, values, label, color, style="-"):
    axis.step(edges, np.r_[values, values[-1]], where="post", label=label,
              color=color, linestyle=style)


def wave_power_products(out, edges, spectra, seed, deck, plt):
    """Publish bin-mean magnetic variance per unit positive wavenumber."""
    widths = np.diff(edges)
    mu0 = deck.field**2/(deck.rho*deck.alfven**2)
    # E_B/V = delta B²/(2 mu0) in SI. Convert T² to nT² and divide
    # by each clipped bin's actual linear width, not its log width.
    joules_to_variance = 2*mu0/deck.volume*1e18
    seed_power = seed*joules_to_variance/widths
    powers = {channel: energy*joules_to_variance/widths for channel, energy in spectra.items()}
    # Integrating P_B(k) dk must recover the magnetic variance of each
    # channel. Track A's left and right are real variances and add directly.
    for channel, values in powers.items():
        expected = np.sum(spectra[channel], axis=1)*joules_to_variance
        if not np.allclose(values @ widths, expected, atol=0, rtol=32*np.finfo(float).eps):
            raise ArithmeticError(f"{channel} wave power did not recover the magnetic variance")

    with (out/"wave_power_density.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("channel", "time_s", "k_low_rad_per_m", "k_high_rad_per_m",
                         "magnetic_variance_density_nT2_m_per_rad"))
        for j, power in enumerate(seed_power):
            writer.writerow(("Common seed", 0, edges[j], edges[j+1], power))
        for channel, cuts in powers.items():
            for time, values in zip(CUTS, cuts):
                for j, power in enumerate(values):
                    writer.writerow((channel, time, edges[j], edges[j+1], power))

    fig = plt.figure(figsize=(11.0, 5.8), constrained_layout=True)
    layout = fig.add_gridspec(2, 2, height_ratios=(1, .29))
    left = fig.add_subplot(layout[0, 0])
    right = fig.add_subplot(layout[0, 1], sharex=left, sharey=left)
    spectral_steps(left, edges, seed_power, "Common seed", "#444444", "--")
    for channel in ("A total", "B resolved", "B integrated"):
        spectral_steps(left, edges, powers[channel][-1], channel, SPECTRAL_COLORS[channel])
    spectral_steps(right, edges, seed_power/2, "Seed per helicity", "#444444", "--")
    for channel in ("A left", "A right"):
        spectral_steps(right, edges, powers[channel][-1], channel, SPECTRAL_COLORS[channel])
    left.set(title="Propagating branch total", ylabel="Magnetic wave power density [nT² m/rad]",
             xscale="log", yscale="log", xlim=(edges[0], edges[-1]))
    right.set_title("Track A helicities")
    for axis in (left, right):
        axis.set_xlabel("Parallel wavenumber, k [rad/m]")
        axis.legend(fontsize=9)
        axis.grid(alpha=.2)
    fig.suptitle("Magnetic wave power density at 2,400 s")
    caption(fig, layout[1, :], (
        "Stationary slab with a 5 nT mean field and one populated branch along the field. The runs use stand-alone collision kernels.",
        "The steps give magnetic variance per unit linear wavenumber. Integrating over k gives the branch or helicity variance in nT².",
        "Track A sums the left- and right-handed spectra in the branch total. Resolved B evolves bin powers, while integrated B",
        f"keeps the seed shape and scales it by its branch energy. The initial branch variance is {seed_power @ widths:.5f} nT².",
    ))
    fig.savefig(out/"wave_power_density.png", dpi=180)
    fig.savefig(out/"wave_power_density.pdf")
    plt.close(fig)


def spectral_products(out, rows, a_edges, b_edges, b_seed, seed_j, deck, plt):
    bins, spectra = spectral_history(rows, a_edges, b_edges, b_seed, seed_j)
    edges = b_edges[np.r_[bins, bins[-1]+1]]
    rates = {}
    durations = np.diff(CUTS)[:, None]
    for model, energy in spectra.items():
        if np.any(energy <= 0) or not np.isfinite(energy).all():
            raise ArithmeticError("fractional spectral rate requires positive finite magnetic energy")
        # Report the mean fractional *energy* rate in s^-1. log1p
        # resolves small changes in bins that retain almost all their seed.
        rates[model] = np.log1p(np.diff(energy, axis=0)/energy[:-1])/durations
        if not np.allclose(energy[:-1]*np.exp(rates[model]*durations),
                           energy[1:], rtol=8*np.finfo(float).eps, atol=0):
            raise ArithmeticError("spectral rates did not reconstruct the next magnetic cut")
    if not np.allclose(rates["B integrated"], rates["B integrated"][:, :1], rtol=1e-12, atol=1e-16):
        raise ArithmeticError("integrated spectrum acquired a k-dependent fractional growth rate")

    with (out/"spectral_rates.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("channel", "start_s", "end_s", "k_low_rad_per_m", "k_high_rad_per_m",
                         "magnetic_energy_start_j", "magnetic_energy_end_j", "energy_log_rate_s_inv"))
        for model, rate in rates.items():
            for i, (start, end) in enumerate(zip(CUTS, CUTS[1:])):
                for j, (lo, hi) in enumerate(zip(edges, edges[1:])):
                    writer.writerow((model, start, end, lo, hi, spectra[model][i, j],
                                     spectra[model][i+1, j], rate[i, j]))

    def steps(axis, values, label, color, style="-"):
        spectral_steps(axis, edges, values, label, color, style)

    fig = plt.figure(figsize=(9.4, 10.6), constrained_layout=True)
    layout = fig.add_gridspec(4, 1, height_ratios=(1, 1, 1, .32))
    first = fig.add_subplot(layout[0])
    axes = [first, fig.add_subplot(layout[1], sharex=first), fig.add_subplot(layout[2], sharex=first)]
    steps(axes[0], b_seed[bins]/np.diff(edges), "Common seed", "#444444", "--")
    for model in ("A total", "B resolved", "B integrated"):
        steps(axes[0], spectra[model][-1]/np.diff(edges), model, SPECTRAL_COLORS[model])
    axes[0].set(yscale="log", ylabel="Magnetic energy per unit k\n[J/(rad/m)]",
                title="Magnetic spectrum at 2,400 s on the common grid")
    axes[0].legend(ncol=2)
    for axis, i in zip(axes[1:], (0, len(CUTS)-2)):
        axis.axhline(0, color="#888888", linewidth=.8)
        for model, rate in rates.items():
            steps(axis, rate[i]*1e6, model, SPECTRAL_COLORS[model], "--" if model == "A total" else "-")
        axis.set(ylabel="Log energy rate\n[10⁻⁶ s⁻¹]",
                 title=f"{CUTS[i]:,}–{CUTS[i+1]:,} s · positive growth, negative damping")
    axes[1].legend(ncol=3, fontsize=9)
    for axis in axes:
        axis.set_xscale("log")
        axis.set_xlim(edges[0], edges[-1])
        axis.grid(alpha=.2)
    for axis in axes[:-1]:
        axis.tick_params(labelbottom=False)
    axes[-1].set_xlabel("Wavenumber [rad/m]")
    caption(fig, layout[3], (
        "The top panel shows cell magnetic energy per unit wavenumber at the seed and final cuts of the stationary slab.",
        "The middle and bottom panels show average fractional energy rates for the first and last intervals. Zero separates",
        "growth from damping. A total sums the two helicities before taking the log rate. Resolved B has one rate per bin.",
        "Integrated B scales the fixed seed shape, so all of its occupied bins share the same fractional rate.",
    ))
    fig.savefig(out/"spectrum_and_rates.png", dpi=180)
    fig.savefig(out/"spectrum_and_rates.pdf")
    plt.close(fig)
    wave_power_products(out, edges, spectra, b_seed[bins], deck, plt)
    return bins, spectra


def products(out, rows, a_edges, b_edges, b_seed, seed_j, deck):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    n = len(a_edges)-1
    time = np.array(CUTS)
    colors = ("#145b83", "#c3632f", "#54834b")
    fig = plt.figure(figsize=(10.8, 8.5), constrained_layout=True)
    layout = fig.add_gridspec(3, 2, height_ratios=(1, 1, .26))
    ax = np.array([[fig.add_subplot(layout[row, col]) for col in range(2)] for row in range(2)])
    for m, (name, color) in enumerate(zip(MODELS, colors)):
        live = [rows[m, 0, t] for t in CUTS]
        frozen = [rows[m, 1, t] for t in CUTS]
        ax[0, 0].plot(time, [r["magnetic_change_j"]*1e3 for r in live], "o-", color=color, label=name)
        ax[0, 1].plot(time, [(a["work_j"]-b["work_j"])*1e3 for a,b in zip(live,frozen)],
                      "o-", color=color)
        stream0 = live[0]["streaming_per_m2_s"]
        ax[1, 0].plot(time, [r["streaming_per_m2_s"]/stream0 for r in live], "o-", color=color)
    a0, a1 = (np.array(rows[0, 0, t]["magnetic_j"]) for t in (0, 2400))
    k = np.sqrt(a_edges[1:]*a_edges[:-1])
    for label, component, color in (("A left", slice(0,n), "#655390"), ("A right", slice(n,2*n), "#145b83")):
        ax[1,1].plot(k, 100*(a1[component]/a0[component]-1), label=label, color=color)
    selected = b_seed>0
    k_b = np.sqrt(b_edges[:-1][selected]*b_edges[1:][selected])
    b = np.array(rows[1,0,2400]["magnetic_j"])[selected]
    b_values = 100*(b/b_seed[selected]-1)
    b_support = b_edges[np.r_[np.flatnonzero(selected), np.flatnonzero(selected)[-1]+1]]
    ax[1,1].step(b_support, np.r_[b_values, b_values[-1]], where="post",
                 label="B resolved", color=colors[1])
    ax[1,1].axhline(100*rows[2,0,2400]["magnetic_change_j"]/seed_j, label="B integrated", color=colors[2])
    ax[1,1].set_xscale("log")
    ax[1,1].set_xlim(k_b[0]*.9, a_edges[-1]*1.02)
    ax[1,1].set(xlabel="Wavenumber (rad/m)", ylabel="Seed-relative power change (%)",
                title="Spectrum at 2,400 s")
    ax[0,0].legend()
    ax[1,1].legend()
    for panel, label in zip((ax[0,0], ax[0,1], ax[1,0]),
                            ("Magnetic energy gained (mJ)", "Live − frozen particle work (mJ)",
                             "Field-aligned streaming / initial")):
        panel.set(xlabel="Plasma-frame time (s)", ylabel=label)
        panel.grid(alpha=.2)
    fig.suptitle("One-branch proton slab · 5 nT · 250 energetic protons/m³")
    caption(fig, layout[2, :], (
        "The stationary slab uses standalone collision kernels. The upper panels show branch magnetic energy gained and particle work.",
        "The work subtracts the frozen-wave control from the live run. Negative values indicate additional particle energy loss.",
        "The lower left shows field-aligned streaming divided by its initial value. The lower right shows spectral change at 2,400 s",
        "relative to the seed, with Track A's two helicities separated. See the companion figure for absolute magnetic power density.",
    ))
    fig.savefig(out/"comparison.png", dpi=180)
    fig.savefig(out/"comparison.pdf")
    plt.close(fig)

    with (out/"history.csv").open("w", newline="") as stream:
        columns = ["model", "arm", "time_s", "work_j", "magnetic_change_j", "streaming_per_m2_s",
                   "represented_count", "holding_j", "residual_j"]
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for (m, f, t), data in sorted(rows.items()):
            writer.writerow({"model":MODELS[m], "arm":"frozen" if f else "live", "time_s":t, **data})
    bins, spectra = spectral_products(out, rows, a_edges, b_edges, b_seed, seed_j, deck, plt)
    with (out/"spectrum.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("k_low_rad_per_m", "k_high_rad_per_m", "seed_B_J", "A_left_J", "A_right_J", "A_total_J",
                         "B_resolved_J", "B_integrated_shape_J"))
        for i, j in enumerate(bins):
            writer.writerow((b_edges[j], b_edges[j+1], b_seed[j],
                             *(energy[-1, i] for energy in spectra.values())))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--smoke", action="store_true", help="run a short strict and sanitized kernel check")
    args = parser.parse_args()
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    # The slab reads only the B11 benchmark fixture and the two B6 fixtures
    # (read_contract). It does not validate B12's native-comparison deck:
    # that deck evolves with the linked comparison and none of its values
    # enter this case. The nightly regression SEP--turbulence-model-comparison
    # pins the digests of the three consumed inputs
    # (srcSEP/test/turbulence_model_comparison/reference.json).
    shell, deck = read_contract()
    a_edges, norm = projected_bands(deck, 128, True)
    b_edges, weights = grid(deck, 128, 32)
    seed_j = shell["initial_magnetic_j"]
    a_seed, b_seed = norm/norm.sum()*seed_j, weights/weights.sum()*seed_j
    exe, command = build(out)
    receipts = []
    if args.smoke:
        safe, sanitized = build(out, True)
        level = (40, 4, 1)
        nominal, trace = run_level(exe, out, level, deck, shell, a_edges, a_seed, b_seed, 10)
        # Different output names preserve both compiler layouts.
        secondary = out/"sanitized"
        secondary.mkdir()
        checked, other = run_level(safe, secondary, level, deck, shell, a_edges, a_seed, b_seed, 10)
        if not all(nominal[m, 0, 10]["magnetic_change_j"] > 0
                   and nominal[m, 1, 10]["holding_j"] < 0 for m in range(3)):
            raise AssertionError("short slab did not exercise growth and its holding reservoir")
        if not all(math.isclose(nominal[k]["work_j"], value["work_j"], abs_tol=1e-12)
                   for k, value in checked.items()):
            raise AssertionError("strict and ASan/UBSan demo work differ")
        receipts = [trace, other]
        final = {}
        commands = [command, sanitized]
    else:
        results = []
        for level in LEVELS:
            data, trace = run_level(exe, out, level, deck, shell, a_edges, a_seed, b_seed)
            results.append(data)
            receipts.append(trace)
            print(f"B12 demonstrator completed pitch={level[0]} speed={level[1]} dt={level[2]}", flush=True)
        final = physical_checks(*results[-2:])
        products(out, results[-1], a_edges, np.clip(b_edges, *deck.band), b_seed, seed_j, deck)
        commands = [command]
    payload = {"schema": 1, "results": [{"check": "B12:compiled-slab-demo", "status": "PASS"}],
               "commands": commands, "source_sha256": {str(p.relative_to(ROOT)): digest(p)
               for p in (*SOURCES, COMMON, Path(__file__).resolve())},
               "case": {"field_T": deck.field, "mass_density_kg_per_m3": deck.rho, "cell_volume_m3": deck.volume,
                        "background_T_K": [120000, 120000], "initial_magnetic_J": seed_j,
                        "k_band_rad_per_m": list(deck.band), "pitch_dipole": .2, "pitch_quadrupole": .2,
                        "energetic_proton_density_per_m3": 250},
               "levels": receipts, "summary": final}
    write_report(out, payload)
    print("PASS B12 compiled-slab-demo", flush=True)


if __name__ == "__main__":
    main()
