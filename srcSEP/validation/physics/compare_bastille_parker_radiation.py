"""Extend the Bastille Day Parker pilot and compare GOES-8 and ACE protons."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from datetime import datetime, timedelta
import json
import math
from pathlib import Path
import subprocess
import time

import numpy as np

from run_bastille_line import AU, C, EPOCH, MP, Q, ROOT, digest
from run_bastille_parker import DURATION, kinematics, phase_shape, reference, solve
from run_bastille_parker_hourly import elapsed, intensity, utc

GOES_ARCHIVE = ("https://www.ncei.noaa.gov/data/goes-space-environment-monitor/"
                "access/avg/2000/07/goes08/csv/")
ACE_FILE = "ace_sis_omni_hourly.html"
EPS_FILE = "g08_eps_5m_20000701_20000731.csv"
HEPAD_FILE = "g08_hepad_5m_20000701_20000731.csv"
INPUTS = {
    EPS_FILE: (GOES_ARCHIVE + EPS_FILE, "05d095692f3118c40398211e10d8f78c0109fa4d60eaba3fd8f4d9471cfd5fb9"),
    HEPAD_FILE: (GOES_ARCHIVE + HEPAD_FILE, "e4b86e226ea4793f639b6fe63d87f24de1d5ae2c81e9bcd3cc00ed80c86059b5"),
    ACE_FILE: ("https://omniweb.gsfc.nasa.gov/cgi/nx1.cgi?spacecraft=omni_goes_sis&res=hourly"
               "&start_date=20000714&end_date=20000715&activity=retrieve&vars=12&vars=13",
               "8de3755d88e40085c0b12ce42cdb9e09404e4b896d888c859589247703127285"),
}
PLOT_START = elapsed(datetime(2000, 7, 14, 8))
SHOCKS = {"ACE": datetime(2000, 7, 15, 14, 16, 27),   # center of the ACE MAG ramp bracket
          "GOES-8": datetime(2000, 7, 15, 14, 37)}      # terrestrial sudden commencement proxy
MODEL_MIN = 2.6
MODEL_MAX = 3000.0
PFU = "p cm^-2 s^-1 sr^-1"
DIFFERENTIAL = PFU + " MeV^-1"


@dataclass(frozen=True)
class Channel:
    key: str
    lower: float
    upper: float | None = None

    @property
    def label(self):
        if self.upper is None:
            return f">{self.lower:g} MeV"
        return f"{self.lower:g}–{self.upper:g} MeV"


@dataclass(frozen=True)
class Exposure:
    platform: str
    instrument: str
    start: int
    duration: int
    channel: Channel
    observed: float | None

    def steps(self):
        # Use only entire record windows inside the upstream calculation.
        # One-minute midpoint quadrature resolves the model change within
        # both the GOES five-minute and the ACE one-hour averages.
        stop = self.start + self.duration
        if self.start < 0 or stop > elapsed(SHOCKS[self.platform]):
            return ()
        return tuple((second, self.platform) for second in range(self.start + 30, stop, 60))


def read_goes(path, instrument, channels):
    metadata, data = path.read_text().split("\ndata: \n", maxsplit=1)
    for tag in (':satellite_id = "GOES-08"', ':sample-time = "5"'):
        if tag not in metadata:
            raise ValueError(f"unexpected GOES product metadata in {path}")
    for channel in channels:
        unit = "p/(cm^2 s sr)" if channel.upper is None else "p/(cm^2 s sr MeV)"
        if (f'{channel.key}:units = "{unit}"' not in metadata
                or f'{channel.key}:missing_value = "-99999"' not in metadata):
            raise ValueError(f"unexpected metadata for {channel.key} in {path}")
    exposures = []
    # NOAA time tags label the beginning of the five-minute UTC average.
    for row in csv.DictReader(data.splitlines()):
        start = int(elapsed(datetime.fromisoformat(row["time_tag"])))
        if PLOT_START <= start < DURATION:
            for channel in channels:
                value = float(row[channel.key])
                if value != -99999 and (not math.isfinite(value) or value < 0):
                    raise ValueError(f"invalid GOES {channel.key} at {row['time_tag']}")
                exposures.append(Exposure("GOES-8", instrument, start, 300, channel,
                                          None if value == -99999 else value))
    expected_starts = list(range(int(PLOT_START), DURATION, 300))
    if [row.start for row in exposures[::len(channels)]] != expected_starts:
        raise ValueError(f"incomplete GOES time grid in {path}")
    return exposures


def read_ace(path):
    raw = path.read_text()
    if any(f"ACE_SIS Prot flux (>{lo} Mev)" not in raw for lo in (10, 30)):
        raise ValueError("expected OMNI/SPDF hourly ACE/SIS integral proton listing")
    exposures = []
    channels = (Channel("SIS>10", 10), Channel("SIS>30", 30))
    records = raw.split("YYYY DAY HR", maxsplit=1)[1].split("</pre>", maxsplit=1)[0].splitlines()[1:]
    for row in records:
        year, day, hour, *fluxes = row.split()
        date = datetime.strptime(f"{year} {day} {hour}", "%Y %j %H")
        start = int(elapsed(date))  # AC_K0_SIS Epoch marks the start of each hour.
        if PLOT_START <= start < DURATION:
            if len(fluxes) != len(channels):
                raise ValueError(f"unexpected ACE channel count at {date}")
            for channel, cell in zip(channels, fluxes):
                value = float(cell)
                if value != 99999.99 and (not math.isfinite(value) or value < 0):
                    raise ValueError(f"invalid ACE {channel.key} at {date}")
                exposures.append(Exposure("ACE", "SIS", start, 3600, channel,
                                          None if value == 99999.99 else value))
    if len(exposures) != 31 * len(channels):
        raise ValueError("incomplete ACE time grid")
    return exposures


def read_observations(directory):
    for name, (_, expected) in INPUTS.items():
        if digest(directory / name) != expected:
            raise ValueError(f"observation SHA-256 mismatch for {name}")
    eps = tuple(Channel(f"p{column}_flux_ic", lower)
                for column, lower in enumerate((10, 30, 50, 60, 100), 3))
    hepad = tuple(Channel(f"p{column}_flux", lo, hi)
                  for column, (lo, hi) in enumerate(((350, 420), (420, 510), (510, 700)), 8))
    return (read_goes(directory / EPS_FILE, "EPS", eps)
            + read_goes(directory / HEPAD_FILE, "HEPAD", hepad) + read_ace(directory / ACE_FILE))


def channel_flux(energy, flux, lo, hi=None):
    """Fold differential intensity through a nominal threshold or finite band."""
    upper = energy[-1] if hi is None else hi
    if not energy[0] <= lo < upper <= energy[-1]:
        raise ValueError("instrument band lies outside the modeled energies")
    edges = np.r_[lo, energy[(lo < energy) & (energy < upper)], upper]
    log_energy = np.log(energy)
    log_edges = np.log(edges)
    # Interpolate each spectrum as a local power law. Because dE = E dln E,
    # each segment's integral of J(E)dE is the logarithmic mean of E*J
    # times Δln E, including the J ∝ 1/E limit. Return pfu for the
    # threshold operator and a band mean in differential units for HEPAD.
    log_flux = np.array([np.interp(log_edges, log_energy, np.log(row)) for row in flux])
    y = log_flux + log_edges
    change = np.diff(y, axis=1)
    factor = np.divide(np.expm1(change), change, out=np.ones_like(change), where=change != 0)
    integral = np.sum(np.exp(y[:, :-1]) * factor * np.diff(log_edges), axis=1)
    return integral if hi is None else integral / (hi - lo)


def check_channel_flux():
    # Independent exact integrals verify channel endpoint interpolation,
    # width normalization and the treatment of a locally flat E*J.
    energy = np.array([5., 20., 100., 800., 3000.])
    flux = np.stack((energy**-1, energy**-2))
    np.testing.assert_allclose(channel_flux(energy, flux, 10),
                               (math.log(300), 1/10 - 1/3000), rtol=2e-14, atol=0)
    np.testing.assert_allclose(channel_flux(energy, flux, 350, 420),
                               (math.log(420/350)/70, (1/350 - 1/420)/70), rtol=2e-14, atol=0)


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def point_spectra(energy, density, source):
    # solve() advances f/f_sh. Restore the original HSTOF-fitted
    # invariant momentum law, convert through the relativistic
    # velocity-space Jacobian, and report the isotropic plasma-frame J(E).
    spectrum = intensity(density * source[0] * phase_shape(energy, source[1]), energy)
    if np.any(~np.isfinite(spectrum)) or np.any(spectrum <= 0):
        raise ValueError("non-positive or non-finite extended Parker spectrum")
    return spectrum


def evaluate(exposures, sample_index, energy, spectra):
    responses = {(channel.lower, channel.upper): channel_flux(energy, spectra, channel.lower, channel.upper)
                 for channel in {record.channel for record in exposures}}
    means = []
    for record in exposures:
        indices = [sample_index[step] for step in record.steps()]
        band = responses[record.channel.lower, record.channel.upper]
        means.append(float(np.mean(band[indices])) if indices else None)
    return responses, means


def summarize(exposures, prediction):
    results = []
    for platform, instrument, channel in sorted({(row.platform, row.instrument, row.channel)
                                                 for row in exposures}, key=lambda x: (x[0], x[1], x[2].lower)):
        valid = [(row, value) for row, value in zip(exposures, prediction)
                 if (row.platform, row.instrument, row.channel) == (platform, instrument, channel)
                 and row.observed is not None and value is not None]
        if not valid:
            raise ValueError(f"no overlap for {platform} {channel.label}")
        observations = np.array([row.observed for row, _ in valid])
        model = np.array([value for _, value in valid])
        exposure_s = valid[0][0].duration
        results.append(dict(platform=platform, instrument=instrument, channel=channel.label,
                            units=PFU if channel.upper is None else DIFFERENTIAL,
                            matched_records=len(valid), first_UTC=utc(valid[0][0].start),
                            last_interval_end_UTC=utc(valid[-1][0].start + exposure_s),
                            observation_peak=float(observations.max()), model_peak=float(model.max()),
                            matched_observation_fluence=float(observations.sum() * exposure_s),
                            matched_model_fluence=float(model.sum() * exposure_s),
                            matched_model_to_observed_fluence=float(model.sum() / observations.sum())))
    return results


def make_plots(out, exposures, prediction):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    for instrument, filename in (("EPS", "goes8-ace-integral-proton-comparison.png"),
                                 ("HEPAD", "goes8-hepad-high-energy-context.png")):
        lowers = sorted({row.channel.lower for row in exposures if row.instrument == instrument})
        fig, axes = plt.subplots(len(lowers), 1, sharex=True, figsize=(11, 1.65 * len(lowers) + 1),
                                 constrained_layout=True)
        fig.suptitle("Bastille Day · Integral proton flux at GOES-8 and ACE" if instrument == "EPS"
                     else "GOES-8 HEPAD · Reported flux and nominal-band model excess")
        for lower, axis in zip(lowers, axes):
            for platform, sensor, color, marker in (("GOES-8", instrument, "#23558a", "."),
                                                     ("ACE", "SIS", "#166c4c", "o")):
                group = [(row, value) for row, value in zip(exposures, prediction)
                         if (row.platform, row.instrument, row.channel.lower) == (platform, sensor, lower)]
                if not group:
                    continue
                epoch = [EPOCH + timedelta(seconds=row.start + row.duration / 2) for row, _ in group]
                observed = [row.observed or np.nan for row, _ in group]
                model = [value or np.nan for _, value in group]
                channel = group[0][0].channel
                axis.semilogy(epoch, observed, marker, markersize=4, color=color,
                              label=f"{platform} {sensor}", zorder=3)
                axis.semilogy(epoch, model, "-", lw=1.3, color="#ac5438" if platform == "GOES-8" else "#86672f",
                              label=f"Parker at {platform}", zorder=2)
                axis.axvline(SHOCKS[platform], color=color, ls=":", lw=0.8, alpha=0.7)
            axis.set_ylabel(channel.label + ("\nPFU" if instrument == "EPS" else "\nDiff. intensity"))
            axis.grid(alpha=0.18)
        axes[0].legend(loc="lower right", ncol=2, fontsize=8)
        axes[-1].xaxis.set_major_locator(mdates.HourLocator(byhour=(0, 4, 8, 12, 16, 20)))
        axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d Jul %H:%M"))
        axes[-1].set_xlabel("UTC on 14–15 July 2000 · dotted lines mark shock arrival proxies")
        fig.savefig(out / filename, dpi=165)
        plt.close(fig)


def main():
    from mpi4py import MPI

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--observations", type=Path, required=True, help="pinned NOAA and NASA products")
    parser.add_argument("--baseline", type=Path, required=True, help="rerun HSTOF Parker results.json")
    parser.add_argument("--output", type=Path, required=True, help="new directory for comparison outputs")
    args = parser.parse_args()
    comm = MPI.COMM_WORLD
    if comm.Get_size() != 4:
        raise RuntimeError("use four contiguous spatial MPI ranks for this pilot")
    root = comm.Get_rank() == 0
    started = time.monotonic()
    if root:
        check_channel_flux()
        exposures = read_observations(args.observations)
        baseline = json.loads(args.baseline.read_text())
        geometry = baseline["geometry"]
        if (geometry["source_start_utc"] != utc(0) or baseline["physical_duration_s"] != DURATION
                or baseline["energy_grid_MeV"][-1] != MODEL_MIN):
            raise ValueError("incompatible HSTOF baseline clock or energy grid")
        source = tuple(baseline["source"][key] for key in ("f_reference", "momentum_slope"))
        steps = sorted({step for row in exposures for step in row.steps()})
        sample_index = {step: index for index, step in enumerate(steps)}
        seconds = np.array([second for second, _ in steps])
        # Sample the same planar shock and tube at separate observer positions.
        # An observer's nominal ramp time fixes z=0; the Earth SSC is a
        # timing proxy for GOES, which is inside the magnetosphere.
        sweep = geometry["shock_speed_m_s"] / math.cos(math.radians(geometry["theta_Bn_deg"]))
        separation = np.array([(elapsed(SHOCKS[platform]) - second) * sweep for second, platform in steps])
        problem = seconds, separation, geometry["shock_frame_drift_m_s"]
    else:
        problem = None
    seconds, separation, drift = comm.bcast(problem, root=0)

    # The 3 AU low-energy box truncates the high-rigidity diffusion profile.
    # Use a larger numerical buffer, compare two mesh/time/energy levels,
    # and check against the analytic half-line at the same positions.
    checks = []
    for cap, cells, dt, nodes in ((30, 4800, 60, 96), (40, 9600, 30, 191)):
        energy = np.geomspace(MODEL_MIN, MODEL_MAX, nodes)
        level_start = time.monotonic()
        values, _, ledger = solve(comm, cells, cap * AU, dt, seconds, separation, energy, drift)
        if root:
            numerical = point_spectra(energy, values, source)
            half_line, _ = reference(seconds[:, None], separation[:, None], energy[None, :], drift)
            exact = point_spectra(energy, half_line, source)
            discrepancy = np.abs(numerical - exact) / exact.max(axis=0)
            responses, modeled = evaluate(exposures, sample_index, energy, numerical)
            checks.append(dict(cap_AU=cap, cells=cells, step_s=dt, energy_points=nodes,
                               flux_balance_relative=ledger,
                               max_spectral_error_fraction_of_half_line_peak=float(discrepancy.max()),
                               wall_s=time.monotonic() - level_start))
            if nodes == 96:
                coarse = responses
            print(f"{cap} AU, {cells} cells, {nodes} proton energies completed", flush=True)

    if not root:
        return
    changes = {f"{lo:g}-{hi if hi is not None else 'threshold'}":
               float(np.max(np.abs(value - coarse[lo, hi])) / np.max(value))
               for (lo, hi), value in responses.items()}
    if max(changes.values()) > 0.01 or checks[-1]["max_spectral_error_fraction_of_half_line_peak"] > 0.01:
        raise RuntimeError(f"extended numerical check exceeded 1% of peak: {checks}, {changes}")

    # At the boundary J ∝ p^(2-q) and the local relativistic energy slope
    # steepens monotonically above Emax for q>2. The tangent power law
    # therefore bounds the integral omitted above Emax when f/f_sh ≤ 1.
    rest_MeV = MP * C**2 / (1e6 * Q)
    alpha = (source[1] - 2) * (MODEL_MAX + rest_MeV) / (MODEL_MAX + 2 * rest_MeV)
    if alpha <= 1:
        raise ValueError("the extrapolated source cannot bound the threshold tail")
    tail_bound = float(point_spectra(energy[-1:], np.ones((1, 1)), source)[0, 0] * MODEL_MAX / (alpha - 1))
    tail_fractions = {str(lo): tail_bound / float(np.max(series)) for (lo, hi), series in responses.items()
                      if hi is None}
    rows = [dict(platform=row.platform, instrument=row.instrument, channel=row.channel.label,
                 start_UTC=utc(row.start), stop_UTC=utc(row.start + row.duration),
                 observation=row.observed, model=value,
                 comparison_units=PFU if row.channel.upper is None else DIFFERENTIAL,
                 model_integral_upper_MeV=MODEL_MAX if row.channel.upper is None else None)
            for row, value in zip(exposures, modeled)]
    summary = summarize(exposures, modeled)
    # Keep each fixed UTC hour's upstream part as model output, explicitly
    # recording its support. The observational rows retain native cadence.
    hours = {}
    for index, (second, platform) in enumerate(steps):
        hour = (EPOCH + timedelta(seconds=int(second))).replace(minute=0, second=0)
        hours.setdefault((hour, platform), []).append(index)
    spectra_rows = []
    for (hour, platform), indices in sorted(hours.items()):
        means = numerical[indices].mean(axis=0)
        spectra_rows.extend(dict(UTC_hour=hour.isoformat() + "Z", platform=platform,
                                 upstream_minutes=len(indices), energy_MeV=float(kinetic),
                                 differential_intensity=float(value), units=DIFFERENTIAL)
                            for kinetic, value in zip(energy, means))

    args.output.mkdir(parents=True, exist_ok=False)
    write_csv(args.output / "native-cadence-comparisons.csv", rows)
    write_csv(args.output / "matched-channel-summary.csv", summary)
    write_csv(args.output / "extended-hourly-proton-spectra.csv", spectra_rows)
    make_plots(args.output, exposures, modeled)
    receipt = dict(scope="Descriptive high-energy extension of the standalone upstream Parker pilot",
                   physical_duration_s=DURATION, start_UTC=utc(0), mpi_spatial_ranks=comm.Get_size(),
                   energies_MeV=[baseline["energy_grid_MeV"][0], MODEL_MAX],
                   extended_energy_grid_MeV=energy.tolist(), source=baseline["source"],
                   lambda_reference_AU=baseline["lambda_reference_AU"],
                   lambda_rigidity_exponent=baseline["lambda_rigidity_exponent"],
                   shock_UTC={platform: epoch.isoformat() + "Z" for platform, epoch in SHOCKS.items()},
                   assumptions=["Same planar shock normal and uniform line as HSTOF",
                                "No GOES or ACE parameter fit or source rescaling",
                                "Isotropic proton intensity with nominal thresholds and bands",
                                "No modeled magnetospheric, detector response or background correction",
                                "Only whole upstream instrument averaging intervals are compared"],
                   numeric_checks=checks, channel_mesh_shift_fraction_of_peak=changes,
                   omitted_tail_upper_bound_pfu=tail_bound, omitted_tail_fraction_of_peak=tail_fractions,
                   files={name: dict(url=url, sha256=sha) for name, (url, sha) in INPUTS.items()},
                   hstof_baseline_sha256=digest(args.baseline), script_sha256=digest(Path(__file__)),
                   transport_sha256=digest(Path(__file__).with_name("run_bastille_parker.py")),
                   revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
                   wall_s=time.monotonic() - started)
    (args.output / "results.json").write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    print(f"Completed high-energy comparison in {args.output}", flush=True)


if __name__ == "__main__":
    main()
