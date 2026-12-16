"""Read the additional Bastille Day spectra at their native exposure times."""

from collections import defaultdict
import csv
from datetime import timedelta
import math
import re
from statistics import median


HOUR = timedelta(hours=1)
SOHO_RAMP = "2000-07-15T14:17:36Z"
WIND_RAMP = "2000-07-15T14:34:50Z"


def finite_value(value):
    """Differential intensities and uncertainties admit real zeros and exclude fills."""
    number = float(value) if value not in (None, "") else math.nan
    return number if math.isfinite(number) and number >= 0 else None


def exposure_means(samples, hours, ramp=None):
    """Reduce disjoint native exposures fully contained in a UTC hour.

    Each sample has (start, stop, intensity, statistical error, systematic
    error). The estimator is sum(J_i dt_i)/sum(dt_i), in the original flux
    units. Keep zero counts and preserve gaps. Treat independent statistical
    errors in quadrature and systematic errors as fully correlated. A
    missing uncertainty prevents reporting that uncertainty for the mean.
    """
    wanted = set(hours)
    groups = defaultdict(list)
    for start, stop, value, stat, systematic in sorted(samples, key=lambda r: r[0]):
        hour = start.replace(minute=0, second=0, microsecond=0)
        if stop <= start:
            raise ValueError("nonpositive exposure duration")
        if hour not in wanted or stop > hour + HOUR or (ramp is not None and stop > ramp) or value is None:
            continue
        group = groups[hour]
        if group and start < group[-1][0]:
            raise ValueError("overlapping archive exposures within a channel")
        group.append((stop, (stop - start).total_seconds(), value, stat, systematic))

    for hour, group in sorted(groups.items()):
        duration = math.fsum(r[1] for r in group)
        value = math.fsum(r[1] * r[2] for r in group) / duration
        stat = math.hypot(*(r[1] * r[3] for r in group)) / duration if all(
            r[3] is not None for r in group) else None
        systematic = math.fsum(r[1] * r[4] for r in group) / duration if all(
            r[4] is not None for r in group) else None
        yield hour, value, stat, systematic, len(group), duration


def archive_csv_samples(path, utc, kind):
    # ERNE Epoch is the measurement start for a 59.953 s accumulation.
    # EPHIN gives live accumulation time and a UTC minute start. A minute
    # tag that straddles an hour or the ramp is excluded in exposure_means.
    # The APE-B product gives the beginning of the archived one-hour bin.
    samples = defaultdict(list)
    with path.open(newline="") as stream:
        for r in csv.DictReader(stream):
            if r["instrument_or_fill_screen"] != "1":
                continue
            channel = (r["channel"], float(r["energy_low_mev"]), float(r["energy_high_mev"]))
            if kind == "EPHIN":
                seconds = float(r["accumulation_seconds"])
                # Some native one-minute tags carry a 119.906 s
                # integration alongside other one-minute records. Their
                # timing would overlap another measurement, so leave those
                # records out of the average and retain them in the archive.
                if not 0 < seconds <= 60:
                    continue
            else:
                seconds = 3600 if kind == "APE-B" else 59.953
            t = utc(r["epoch_start_utc"])
            samples[channel].append((t, t + timedelta(seconds=seconds),
                                     finite_value(r["intensity_cm2_s_sr_mev_inverse"]),
                                     finite_value(r["statistical_uncertainty"]),
                                     finite_value(r["systematic_uncertainty"])))
    if kind.startswith("ERNE"):
        # ERNE encodes starts to a millisecond. If a clock adjustment
        # overlaps the next minute substantially, discard the ambiguous
        # earlier record. Resolve one tick of timestamp rounding at the
        # later start so it cannot count twice as coverage.
        for channel, records in samples.items():
            clean = []
            for (start, stop, *values), following in zip(records, records[1:]):
                next_start = following[0]
                if stop - next_start <= timedelta(milliseconds=1):
                    clean.append((start, min(stop, next_start), *values))
            samples[channel] = clean + records[-1:]
    return samples


def observation_row(hour, platform, instrument, channel, lo, hi, value, count, scope,
                    *, duration=None, stat=None, systematic=None, center=None):
    return dict(start_utc=hour.isoformat() + "Z", stop_utc=(hour + HOUR).isoformat() + "Z",
                platform=platform, instrument=instrument, channel=channel,
                lower_MeV=lo, upper_MeV=hi, observed=value, model=None,
                valid_native_records=count, units="p cm^-2 s^-1 sr^-1 MeV^-1", scope=scope,
                observed_seconds=duration, observed_stat=stat, observed_systematic=systematic,
                archive_center_MeV=center)


def exposure_rows(samples, hours, ramp, platform, instrument, scope):
    for (channel, lo, hi), data in sorted(samples.items()):
        for hour, intensity, stat, systematic, count, seconds in exposure_means(data, hours, ramp):
            yield observation_row(hour, platform, instrument, channel, lo, hi, intensity,
                                  count, scope, duration=seconds, stat=stat, systematic=systematic)


def soho_and_ape(paths, hours, utc, *, include_downstream=False):
    for kind, name in (("EPHIN", "soho-ephin"), ("ERNE LED", "soho-erne-led"),
                       ("ERNE HED", "soho-erne-hed"), ("APE-B", "wind-ape-b")):
        path = paths[f"derived/{name}-protons.csv"]
        platform, ramp_label = ("Wind", WIND_RAMP) if kind == "APE-B" else ("SOHO", SOHO_RAMP)
        ramp = utc(ramp_label)
        # The extended comparison samples both sides of the passage. Drop
        # the one UTC hour that straddles the instrument's measured ramp so
        # a post-passage context point cannot contain upstream exposure.
        selected = [h for h in hours if not h < ramp < h + HOUR] if include_downstream else hours
        cap = None if include_downstream else ramp
        yield from exposure_rows(archive_csv_samples(path, utc, kind), selected, cap,
                                 platform, kind, "native exposure mean; context")


def wind_3dp(paths, hours, utc, *, include_downstream=False):
    import cdflib
    import numpy as np

    # The SOSP files contain omnidirectional differential flux per eV
    # and time-dependent channel centers in eV. Multiplication by 10^6
    # converts density per eV to density per MeV. Exact energy widths and
    # exposure durations are absent from this product. Report sample
    # medians and native centers as context, with no band fold or time shift.
    data = []
    for path in paths:
        cdf = cdflib.CDF(path, validate=True)
        time = cdflib.cdfepoch.to_datetime(cdf.varget("Epoch"))
        energy = cdf.varget("ENERGY")
        flux = cdf.varget("FLUX")
        if flux.shape != energy.shape or flux.shape != (len(time), 9):
            raise ValueError(f"unexpected Wind SOSP dimensions in {path}")
        # The event CDF repeats some timestamps for blank archive rows.
        # Discard rows without a finite nonnegative flux before checking
        # uniqueness, so a blank record cannot add weight to a median.
        observed = (np.isfinite(flux) & (flux >= 0)).any(axis=1)
        data.append((time[observed], energy[observed], flux[observed]))
    times, energies, fluxes = map(np.concatenate, zip(*data))
    if not np.all(np.diff(times) > np.timedelta64(0, "ms")):
        raise ValueError("non-increasing Wind SOSP time axis")
    ramp = utc(WIND_RAMP)
    for hour in hours:
        stop = hour + HOUR
        if hour < ramp < stop or (not include_downstream and stop > ramp):
            continue
        use = (times >= np.datetime64(hour)) & (times < np.datetime64(stop))
        for j in range(9):
            energy, flux = energies[use, j], fluxes[use, j]
            good = np.isfinite(energy) & (energy > 0) & np.isfinite(flux) & (flux >= 0)
            if good.any():
                yield observation_row(hour, "Wind", "3DP SST", str(j+1), None, None,
                                      median(flux[good]) * 1e6, int(good.sum()),
                                      "native sample median; center only; context",
                                      center=median(energy[good]) / 1e6)


def polar_passes(path, utc):
    # Only use the archive's entry/exit geometry. The old merged ASCII
    # product's PLO flags can mark its P1HI counts out of calibration.
    # Fluxes and saturation flags below instead come from the separate
    # six-second proton product with its per-group livetime correction.
    with path.open(newline="") as stream:
        header = next(line for line in stream if line.lstrip().startswith("polar_start,"))
        names = [field.strip() for field in header.split(",")]
        return [(utc(r["start iso_time"].strip() + "Z"), utc(r["end iso_time"].strip() + "Z"))
                for r in csv.DictReader(stream, fieldnames=names)]


def sampex_pet(paths, polar_path, hours, utc):
    import cdflib
    import numpy as np

    passes = polar_passes(polar_path, utc)
    step = np.timedelta64(6, "s")
    samples = defaultdict(list)
    for path in paths:
        cdf = cdflib.CDF(path, validate=True)
        time = cdflib.cdfepoch.to_datetime(cdf.varget("Epoch"))
        polar = np.zeros(len(time), dtype=bool)
        for start, stop in passes:
            polar |= (time >= np.datetime64(start)) & (time + step <= np.datetime64(stop))
        # Some time tags advance by five seconds even though PET integrates
        # for six. Exclude the earlier overlapping record as a whole, since
        # dividing a published six-second mean across bins would assume a
        # within-record time profile that the archive does not measure.
        polar[:-1] &= time[:-1] + step <= time[1:]
        for group in range(1, 5):
            base = f"proton{group}"
            attrs = cdf.varattsget(base + "_flux")
            if attrs["UNITS"] != "1/(cm^2 s sr MeV)":
                raise ValueError(f"unexpected proton flux units in {path}")
            edges = re.findall(r"([0-9.]+)-([0-9.]+)", attrs["VAR_NOTES"])
            flux, sigma = cdf.varget(base + "_flux"), cdf.varget(base + "_sigma")
            if len(edges) != flux.shape[1] or sigma.shape != flux.shape:
                raise ValueError(f"unexpected proton channel definitions in {path}")
            # Code zero means no instrument issue in this proton group.
            # Reject saturation, coincidence problems and fills rather than
            # averaging affected observations into the 1 AU proton spectrum.
            use = polar & (cdf.varget(base + "_flag") == 0)
            starts = time[use].astype("datetime64[us]").tolist()
            for j, (lo, hi) in enumerate(edges):
                band = (f"{group}.{j+1}", float(lo), float(hi))
                samples[band].extend((t, t + timedelta(seconds=6), finite_value(v), finite_value(s), None)
                                     for t, v, s in zip(starts, flux[use, j], sigma[use, j]))
    yield from exposure_rows(samples, hours, max(hours) + HOUR, "SAMPEX", "PET",
                             "quality-zero polar-cap exposures; context")
