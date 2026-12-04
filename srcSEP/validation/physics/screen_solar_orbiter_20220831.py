#!/usr/bin/env python3
"""Replay the exploratory 31 August 2022 spacecraft geometry and coverage screens.

Use published CDF variables and quality masks. The screen measures field
direction and coverage before any fit to magnetic spectra or proton flux. It
identifies the PAS frame and sizes candidate sidebands without reading a PSD.
"""

import argparse
import hashlib
import json
import os
import platform
from tempfile import NamedTemporaryFile

import cdflib
from pathlib import Path

from cdflib import CDF, cdfepoch
import numpy as np
import spiceypy as spice


DAY = np.datetime64("2022-08-31T00:00:00")
SHOCK_S = 21 * 3600 + 44 * 60 + 20  # Initial SERPENTINE UTC anchor.
AU_KM = 149_597_870.7
OMEGA_PER_S = 2.86533e-6  # Carrington sidereal rate in the AMPS Stage 12 contract.
MU0 = 1.256637062e-6  # H/m, AMPS vacuum permeability.
PROTON_KG = 1.67262192369e-27
ELEMENTARY_CHARGE_C = 1.602176634e-19
LIGHT_M_S = 299792458.0
PATHS = {
    "field": "raw/MAG/solo_L2_mag-rtn-normal-1-minute_20220831_V02.cdf",
    "wave_field": "raw/MAG/solo_L2_mag-rtn-normal_20220831_V02.cdf",
    "burst": "raw/MAG/solo_L2_mag-rtn-burst_20220831_V02.cdf",
    "plasma": "raw/SWA/solo_L2_swa-pas-grnd-mom_20220831_V02.cdf",
    "previous_plasma": "raw/SWA/solo_L2_swa-pas-grnd-mom_20220830_V02.cdf",
    "next_plasma": "raw/SWA/solo_L2_swa-pas-grnd-mom_20220901_V02.cdf",
    "rpw_density": "raw/RPW/solo_l3_rpw-bia-density-10-seconds_20220831_v03.cdf",
    "ephemeris": "raw/EPD/solo_L2_epd-sis-a-rates-medium_20220831_V02.cdf",
    "ion_energy_flux": "raw/SWA/solo_L2_swa-pas-eflux_20220831_V02.cdf",
    "step": "raw/EPD/solo_L2_epd-step-main_20220831_V01.cdf",
    "sis_b": "raw/EPD/solo_L2_epd-sis-b-rates-medium_20220831_V02.cdf",
    "ept_sun": "raw/EPD/solo_L2_epd-ept-sun-rates_20220831_V03.cdf",
    "ept_anti_sun": "raw/EPD/solo_L2_epd-ept-asun-rates_20220831_V03.cdf",
    "ept_north": "raw/EPD/solo_L2_epd-ept-north-rates_20220831_V02.cdf",
    "ept_south": "raw/EPD/solo_L2_epd-ept-south-rates_20220831_V02.cdf",
    "dpdd": "metadata/SO-EPD-PO-TN-0038_iss1_rev2_DPDD.pdf",
    "catalog": "metadata/SHK-2022083121.html",
}
EAS_PATHS = [f"raw/SWA/solo_l2_swa-eas{head}-nm3d-psd_{interval}_v03.cdf"
             for head in (1, 2) for interval in ("20220831t120016-20220831t181006", "20220831t181016-20220831t235956")]
PLASMA_WINDOWS = [(-6, -4), (-4, -2), (-2, 0), (-9/60, -1/60), (1/60, 9/60), (2/60, 12/60)]
EPD_VIEWS = [("SIS-A", -144112, "ephemeris"), ("SIS-B", -144111, "sis_b"),
             ("EPT-Sun", -144123, "ept_sun"), ("EPT-anti-Sun", -144124, "ept_anti_sun"),
             ("EPT-North", -144125, "ept_north"), ("EPT-South", -144126, "ept_south")]


def seconds(cdf, name):
    """Use the CDF time type and its TT–UTC conversion for the UTC event clock."""
    return (cdfepoch.to_datetime(cdf.varget(name)) - DAY) / np.timedelta64(1, "s")


def block(time, start, stop):
    return (time >= SHOCK_S + start * 3600) & (time < SHOCK_S + stop * 3600)


def nominal_angle(field, radius, latitude, speed):
    # Compare the measured field to the Parker tangent in the dominant polarity.
    # A fixed sign per block keeps radial reversals visible in the residual.
    polarity = np.sign(np.median(field[:, 0]))
    winding = -OMEGA_PER_S * radius * np.cos(latitude) / speed
    projection = polarity * (field[:, 0] + winding * field[:, 1])
    dot = projection / (np.linalg.norm(field, axis=1) * np.hypot(1, winding))
    return np.percentile(np.rad2deg(np.arccos(np.clip(dot, -1.0, 1.0))), [10, 50, 90]).tolist()


def quality_counts(cdf, start, stop):
    # This is the archive flag count, prior to live-time, synchronization,
    # contamination or spectral-window checks.
    flags = cdf.varget("QUALITY_FLAG")[block(seconds(cdf, "EPOCH"), start, stop)]
    return {"records": int(flags.size), "good_or_excellent": int(np.isin(flags, [3, 4]).sum())}


def unit(vector):
    return vector / np.linalg.norm(vector)


def acute_angle_degrees(a, b):
    return float(np.rad2deg(np.arccos(np.clip(abs(unit(a) @ unit(b)), 0.0, 1.0))))


def high_rate_screen(time, field, flags):
    # Split on both bad quality and missing time. The threshold is 1.5 native
    # sample intervals. These candidates precede the DPDD bit mask and window QA.
    valid = np.isin(flags, [3, 4]) & np.isfinite(field).all(axis=1)
    gap_s = 1.5 * np.median(np.diff(time))
    coverage = []
    for start, stop in [(-360, -240), (-240, -120), (-120, 0), (-30, 0)]:
        members = np.flatnonzero(valid & block(time, start / 60, stop / 60))
        contiguous = np.split(members, np.flatnonzero(np.diff(time[members]) > gap_s) + 1)
        longest = max(contiguous, key=len)
        coverage.append({
            "offset_minutes": [start, stop], "valid_records": int(members.size),
            "segments_at_least_one_minute_offsets_s": [
                [float(time[part[0]] - SHOCK_S), float(time[part[-1]] - SHOCK_S)]
                for part in contiguous if part.size and time[part[-1]] - time[part[0]] >= 60
            ],
            "longest_segment_s": float(time[longest[-1]] - time[longest[0]]) if longest.size else 0.0,
        })
    rotations = []
    for start, stop in [(-90, -60), (-60, -30), (-120, 0)]:
        samples = field[valid & block(time, start / 60, stop / 60)]
        variances, axes = np.linalg.eigh(np.cov(samples, rowvar=False))
        normal = axes[:, 0]
        normal *= np.sign(normal[0])
        # An eigenvector of single-point covariance is not by itself a
        # discontinuity normal or a spatial focusing measurement.
        rotations.append({
            "offset_minutes": [start, stop], "mean_field_nt": samples.mean(axis=0).tolist(),
            "minimum_variance_axis_rtn": normal.tolist(),
            "intermediate_over_minimum_variance": float(variances[1] / variances[0]),
        })
    return {"maximum_sample_spacing_s": float(gap_s), "coverage": coverage, "rotation": rotations,
            "first_two_minimum_axes_angle_deg": acute_angle_degrees(
                np.array(rotations[0]["minimum_variance_axis_rtn"]),
                np.array(rotations[1]["minimum_variance_axis_rtn"]))}


def shock_window_screen(mag_time, field, flags, pas_time, velocity, density, valid_pas):
    # Survey-quality MAG 2 is used only for this explicitly preliminary jump
    # calculation around the ramp. The wave score requires its own data QA.
    normals = []
    for minutes in (2, 4, 8):
        bounds = [(-minutes - 1, -1), (1, minutes + 1)]
        b, u, n = [], [], []
        for start, stop in bounds:
            usable = block(mag_time, start / 60, stop / 60) & np.isin(flags, [2, 3, 4])
            usable &= np.isfinite(field).all(axis=1)
            plasma = block(pas_time, start / 60, stop / 60) & valid_pas
            b.append(field[usable].mean(axis=0))
            u.append(velocity[plasma].mean(axis=0))
            n.append(density[plasma].mean())
        delta_b, delta_u = b[1] - b[0], u[1] - u[0]
        vectors = {
            "mixed_mode_3": np.cross(np.cross(delta_b, delta_u), delta_b),
            "magnetic_coplanarity": np.cross(np.cross(b[1], b[0]), delta_b),
        }
        for method, vector in vectors.items():
            normal = np.sign(vector[0]) * unit(vector)
            # Solve n_u(u_u,n-V_sh,n)=n_d(u_d,n-V_sh,n) in the native
            # PAS velocity frame. The relative upstream speed is invariant
            # under a common nonrelativistic velocity-origin shift.
            speed = float((n[1] * u[1] - n[0] * u[0]) @ normal / (n[1] - n[0]))
            normals.append({
                "windows_minutes": bounds, "method": method, "normal_rtn": normal.tolist(),
                "theta_bn_deg": acute_angle_degrees(normal, b[0]),
                "normal_speed_heliocentric_km_s": speed,
                "normal_speed_relative_upstream_km_s": float(speed - u[0] @ normal),
            })
    return normals


def resonance_sizing(row, spacecraft_radius_au):
    # This block's medians give a proton-only sizing calculation. Composition,
    # uncertainty and pitch response must be resolved independently before scoring.
    b = unit(row["mag_rtn_median_nt"])
    field_t = row["mag_magnitude_median_nt"] * 1e-9
    n = row["pas_density_median_cm3"] * 1e6
    alfven = field_t / np.sqrt(MU0 * PROTON_KG * n)
    cyclotron = ELEMENTARY_CHARGE_C * field_t / PROTON_KG
    ion_length = alfven / cyclotron
    native = np.array(row["pas_native_velocity_rtn_km_s"])
    spacecraft = np.array(row["spacecraft_velocity_rtn_km_s"])
    flow_parallel = float((native - spacecraft) @ b) * 1000.0
    frequencies = []
    for energy_mev in (0.267, 1.03, 4.325):
        gamma = 1.0 + energy_mev * 1e6 * ELEMENTARY_CHARGE_C / (PROTON_KG * LIGHT_M_S**2)
        speed = LIGHT_M_S * np.sqrt(1.0 - gamma**-2)
        # Outward pitch is mu_B=-1 for this inward sector. Retain the signed
        # phase-speed term in resonance and the separate observer Doppler shift.
        wave_numbers = [cyclotron / (gamma * abs(-speed - sigma * alfven)) for sigma in (-1, 1)]
        # At fixed plasma speed, the exact parallel boost gives
        # p'_parallel = gamma_A gamma m (v mu_B - sigma v_A).
        # With k as plasma-frame wavenumber the gamma_A cancels in k_res.
        # The two zero-rate intervals overlap for |mu_B| < halfwidth - v_A/v.
        halfwidth = cyclotron * ion_length / (0.1 * gamma * speed)
        frequencies.append({
            "energy_mev": energy_mev, "branch_order": [-1, 1], "k_rad_per_m": wave_numbers,
            "f_sc_hz": [k * abs(flow_parallel + sigma * alfven) / (2 * np.pi)
                        for k, sigma in zip(wave_numbers, (-1, 1))],
            "nominal_gap_halfwidth_plasma_pitch": float(halfwidth),
            "common_gap_abs_plasma_pitch_at_kdi_0p1": float(max(halfwidth - alfven / speed, 0.0)),
        })
    return {
        "alfven_km_s": float(alfven / 1000), "gyrofrequency_rad_s": cyclotron,
        "proton_inertial_length_km": float(ion_length / 1000),
        "field_projection_km_s_native_minus_sc": flow_parallel / 1000,
        "high_frequency_edge_hz_at_kdi_0p1": (0.1 / ion_length)
            * max(abs(flow_parallel - alfven), abs(flow_parallel + alfven)) / (2 * np.pi),
        "six_hour_corotation_azimuthal_scale_au": OMEGA_PER_S * spacecraft_radius_au * 6 * 3600,
        "outward_pitch_frequencies": frequencies,
    }


def catalog_geometry(row, crossing):
    # Rounded numbers from the pinned SERPENTINE SHK-2022083121 snapshot.
    # Trotta et al. give the catalog speed in the spacecraft frame. Compute
    # the intersection relative to the wind using both velocities in the Sun frame.
    normal = unit([0.80, -0.52, -0.29])
    outward_measured = -unit([-11.11, 6.37, 7.54])
    native = np.array(row["pas_native_velocity_rtn_km_s"])
    spacecraft = np.array(row["spacecraft_velocity_rtn_km_s"])
    x, y, _ = crossing["hci_position_km"]
    winding = -OMEGA_PER_S * np.hypot(x, y) / native[0]
    outward_parker = unit([1.0, winding, 0.0])
    return {
        "block_vector_theta_bn_deg": acute_angle_degrees(normal, row["mag_rtn_median_nt"]),
        "normal_dot_outward_block_tangent": float(normal @ -unit(row["mag_rtn_median_nt"])),
        "relative_block_shock_intersection_km_s":
            float((1100.0 - (native - spacecraft) @ normal) / (normal @ -unit(row["mag_rtn_median_nt"]))),
        "catalog_vector_theta_bn_deg": acute_angle_degrees(normal, outward_measured),
        "parker_vector_theta_bn_deg": acute_angle_degrees(normal, outward_parker),
        "catalog_sun_frame_normal_speed_km_s": float(1100.0 + spacecraft @ normal),
        "relative_parker_shock_intersection_km_s":
            float((1100.0 - (native - spacecraft) @ normal) / (normal @ outward_parker)),
        "relative_measured_shock_intersection_km_s":
            float((1100.0 - (native - spacecraft) @ normal) / (normal @ outward_measured)),
    }


def pas_frame_screen(pas):
    """Compare two independent representations of the same three-velocity, in km/s."""
    times = cdfepoch.to_datetime(pas.varget("Epoch"))
    sun, sensor, orbital = [pas.varget(key).astype(float)
                            for key in ("V_RTN", "V_SRF", "V_SOLO_RTN")]
    # Retain only vectors inside each CDF's documented valid range, including
    # for the full-day rotation-invariant norm check. Subtraction is in RTN.
    good = np.ones(times.size, dtype=bool)
    for vector, key in zip((sun, sensor, orbital), ("V_RTN", "V_SRF", "V_SOLO_RTN")):
        attrs = pas.varattsget(key)
        good &= ((vector >= attrs["VALIDMIN"]) & (vector <= attrs["VALIDMAX"])).all(axis=1)
    indices = np.flatnonzero(good)
    if indices.size < 6:
        raise ValueError("insufficient PAS vector coverage to establish the frame")
    relative = sun - orbital
    norm_error = np.abs(np.linalg.norm(relative[good], axis=1) - np.linalg.norm(sensor[good], axis=1))
    probes = []
    # Sample six separated *actual* PAS epochs, never interpolate across a gap.
    for target in ("13:44:20", "15:44:20", "17:44:20", "19:38:20", "20:44:20", "21:44:20"):
        i = indices[abs(times[good] - np.datetime64("2022-08-31T" + target)).argmin()]
        et = spice.str2et(str(times[i]))
        rotated = spice.pxform("SOLO_SRF", "SOLO_SUN_RTN", et) @ sensor[i]
        state, _ = spice.spkezr("-144", et, "SOLO_HCI", "NONE", "SUN")
        # Rotate the physical inertial velocity as a vector. A derivative
        # taken in rotating RTN would introduce the derivative of its basis.
        sc = spice.pxform("SOLO_HCI", "SOLO_SUN_RTN", et) @ state[3:]
        probes.append({"utc": str(times[i]) + "Z",
                       "relative_velocity_error_km_s": float(np.linalg.norm(relative[i] - rotated)),
                       "orbital_velocity_error_km_s": float(np.linalg.norm(orbital[i] - sc))})
    # 0.1 km/s is the frame-identification allowance. Omitting the orbital
    # translation changes the vector by ~32 km/s, well above this allowance.
    if max(norm_error.max(), *(row[key] for row in probes for key in
             ("relative_velocity_error_km_s", "orbital_velocity_error_km_s"))) >= 0.1:
        raise ValueError("PAS velocity-frame evidence is inconsistent")
    return {"full_day_valid_triplets": int(indices.size), "max_speed_error_km_s": float(norm_error.max()),
            "vector_probes": probes, "frame_identification_tolerance_km_s": 0.1}


def mag_mode_screen(cdf):
    """Count raw quality classes, unremoved interference and unbroken time support only."""
    # TT2000 is continuous over this UTC date. Subtract the integer anchor
    # before converting differences to seconds to preserve the 64 Hz spacing.
    epoch = cdf.varget("EPOCH")
    anchor = int(cdfepoch.compute_tt2000([2022, 8, 31, 21, 44, 20, 0, 0, 0]))
    if np.any(np.diff(epoch) <= 0):
        raise ValueError("MAG epochs out of order")
    rows = []
    for a, b in [(-1, 1), (-9, -1), (1, 9), (2, 12), (-120, -90), (-85.8, -30), (-30, 0), (0, 30),
                 (-124 - 1/3, 15 + 2/3)]:  # 19:40–22:00 UTC.
        i, j = np.searchsorted(epoch, [anchor + round(60e9 * t) for t in (a, b)])
        if j <= i + 1:
            rows.append({"offset_min": [a, b], "records": int(j-i)})
            continue
        vector, flags, bits, ranges = [cdf.varget(key, startrec=i, endrec=j-1) for key in
                                       ("B_RTN", "QUALITY_FLAG", "QUALITY_BITMASK", "VECTOR_RANGE")]
        delta = np.diff(epoch[i:j]) * 1e-9
        def counts(array):
            return {str(int(key)): int(count) for key, count in zip(*np.unique(array, return_counts=True))}
        rows.append({"offset_min": [a, b], "records": int(j-i),
                     "utc_first": str(cdfepoch.to_datetime(epoch[i])[0]) + "Z",
                     "utc_last": str(cdfepoch.to_datetime(epoch[j-1])[0]) + "Z",
                     "finite_vectors": int(np.isfinite(vector).all(axis=1).sum()),
                     "median_spacing_s": float(np.median(delta)), "max_spacing_s": float(delta.max()),
                     "gaps_over_1p5_cadences": int(np.count_nonzero(delta > 1.5 * np.median(delta))),
                     "quality_flags": counts(flags), "quality_bitmasks": counts(bits), "ranges": counts(ranges),
                     "tone_removed_fraction": float(np.mean((bits & 0x08) != 0)),
                     "instrument_removed_fraction": float(np.mean((bits & 0x80) != 0)),
                     "unremoved_sc_interference_records": int(np.count_nonzero(bits & 0x20))})
    # Record each contiguous 0x20 run from 19:00 UTC until end of file.
    # The timing of a mask alone cannot identify what triggered it.
    first = int(np.searchsorted(epoch, anchor - (2 * 3600 + 44 * 60 + 20) * 10**9))
    interference = (cdf.varget("QUALITY_BITMASK", startrec=first) & 0x20) != 0
    transitions = np.flatnonzero(np.diff(np.r_[False, interference, False]))
    runs = []
    for start, stop in zip(transitions[::2], transitions[1::2]):
        times = epoch[first + np.array([start, stop - 1])]
        runs.append({"first_last_utc": [str(t) + "Z" for t in cdfepoch.to_datetime(times)],
                     "first_last_shock_offset_s": ((times - anchor) * 1e-9).tolist()})
    return {"unremoved_interference_runs_since_1900": runs, "archive_flag_note": str(cdf.varattsget("QUALITY_FLAG")["VAR_NOTES"]),
            "archive_bit_note": str(cdf.varattsget("QUALITY_BITMASK")["VAR_NOTES"]),
            "windows": rows}


def sideband_screen(resonance, windows):
    """A necessary frequency placement check using timing and geometry only."""
    # The two lowest-energy channels define the scored union. The 4.325 MeV
    # channel and unobserved populations are potential sideband contaminants.
    low = min(min(x["f_sc_hz"]) for x in resonance["outward_pitch_frequencies"][:2])
    high = resonance["high_frequency_edge_hz_at_kdi_0p1"]
    rows = []
    channel_cuts = []
    for label, duration in windows:
        # Apply the cycles criterion separately to the two Doppler images.
        # An unresolved component still contributes to the summed spectrum.
        for channel in resonance["outward_pitch_frequencies"]:
            cycles = [duration * f for f in channel["f_sc_hz"]]
            channel_cuts.append({"window": label, "energy_mev": channel["energy_mev"],
                                 "cycles_at_outward_pitch_by_branch_minus_plus": cycles,
                                 "meets_ten_cycles": [bool(value >= 10) for value in cycles]})
        for name, (left, right) in [("low", (0.0015, 0.003)), ("upper", (0.16, 0.30))]:
            # A Hann taper has equivalent noise bandwidth 1.5/T. Count
            # bandwidths and cycles as geometric prerequisites, not a count
            # of independent spectral estimates or an instrument QA verdict.
            cycles, widths = duration * left, duration * (right - left) / 1.5
            outside = right < low or left > high
            rows.append({"window": label, "side": name, "band_hz": [left, right], "duration_s": duration,
                         "low_edge_cycles": cycles, "hann_bandwidths": widths,
                         "outside_scored_envelope": bool(outside),
                         "timing_and_placement_admitted": bool(outside and cycles >= 10 and widths >= 4)})
    # Outside the illustrative weakly dispersive domain, inversion with the
    # nondispersive phase speed is only a contamination *sizing* calculation.
    # Show both harmonic signs. For a nonrelativistic proton the formal roots
    # are v_parallel = sigma v_A +/- Omega/k, v = |v_parallel| / |mu|.
    # Bound each root over the entire band, including any interior zero.
    inversions = []
    va = resonance["alfven_km_s"] * 1000
    di = resonance["proton_inertial_length_km"] * 1000
    flow = resonance["field_projection_km_s_native_minus_sc"] * 1000
    for sigma in (-1, 1):
        k = 2 * np.pi * np.array([0.16, 0.30]) / abs(flow + sigma * va)
        for harmonic in (-1, 1):
            parallel = sigma * va + harmonic * resonance["gyrofrequency_rad_s"] / k
            vmin = 0 if parallel[0] * parallel[1] <= 0 else min(abs(parallel))
            e_parallel = PROTON_KG * np.square([vmin, max(abs(parallel))]) / (2000 * ELEMENTARY_CHARGE_C)
            inversions.append({"sigma": sigma, "root_sign": harmonic, "k_per_m": k.tolist(),
                               "k_di": (k * di).tolist(), "plasma_proton_kev_at_abs_mu_1": e_parallel.tolist(),
                               "plasma_proton_kev_at_abs_mu_0p3": (e_parallel / 0.3**2).tolist()})
    return {"nominal_scored_envelope_hz": [low, high], "min_cycles": 10, "min_hann_bandwidths": 4,
            "illustrative_k_ceiling_per_m": 0.1 / di, "branch_line_timing": channel_cuts,
            "upper_sideband_formal_resonances": inversions,
            "rows": rows, "scope": "Geometry and timing only. No PSD or instrument qualification."}


def code_counts(values):
    codes, counts = np.unique(values, return_counts=True)
    return {str(int(code)): int(count) for code, count in zip(codes, counts)}


def pas_mode_transitions(root, moments):
    """Compare the two archived mode classes without using SEP flux or wave power.

    Join both neighbouring UTC days so each midnight run has a full Normal
    group and two Ground flanks. Keep the actual time gaps at each switch.
    This is a comparison of distributions at different epochs. It estimates
    neither a calibration offset nor the uncertainty of a Ground record.
    """
    days = [CDF(root / PATHS["previous_plasma"]), moments, CDF(root / PATHS["next_plasma"])]
    flux = CDF(root / PATHS["ion_energy_flux"])
    mode_summary = {}
    products = list(zip(("2022-08-30", "2022-08-31", "2022-09-01"), days))
    for product, cdf in products + [("event_energy_flux", flux)]:
        mode = cdf.varget("Info")
        dt = np.diff(cdf.varget("Epoch")) * 1e-9  # TT2000 increments in ns
        if cdf.varinq("Epoch").Data_Type_Description != "CDF_TIME_TT2000" or np.any(dt <= 0):
            raise ValueError("PAS mode screen requires strictly increasing TT2000 epochs")
        if "0:Ground 1:Normal" not in cdf.varattsget("Info")["CATDESC"] or cdf.varattsget("Half_interval")["UNITS"] != "s":
            raise ValueError("PAS mode meanings or sampling-duration units changed")
        half = cdf.varget("Half_interval")
        mode_summary[product] = {"info_counts": code_counts(mode), "sampling": {}}
        for code in (0, 1):
            # Intersect adjacent pairs in storage order. A pooled difference
            # of all like-labelled timestamps would cross intervening modes.
            pairs = (mode[1:] == code) & (mode[:-1] == code)
            if pairs.any():
                mode_summary[product]["sampling"][str(code)] = {
                    "within_mode_median_spacing_s": float(np.median(dt[pairs])),
                    "half_intervals_s": np.unique(half[mode == code]).tolist()}

    epoch = np.concatenate([day.varget("Epoch") for day in days])
    mode = np.concatenate([day.varget("Info") for day in days])
    if np.any(np.diff(epoch) <= 0):
        raise ValueError("overlapping or unordered PAS moment files at UTC day boundary")
    utc = cdfepoch.to_datetime(epoch)
    in_event_day = utc.astype("datetime64[D]") == DAY.astype("datetime64[D]")
    quantities = {}
    for key, label, unit_name in [("V_RTN", "sun_frame_speed_km_s", "km/s"),
                                  ("N", "density_cm3", "particles cm^-3"), ("T", "temperature_eV", "eV")]:
        data = []
        for day in days:
            att = day.varattsget(key)
            if att["UNITS"] != unit_name:
                raise ValueError(f"unexpected PAS {key} units")
            values = day.varget(key).astype(float)
            invalid = (~np.isfinite(values) | (values == att["FILLVAL"])
                       | (values < att["VALIDMIN"]) | (values > att["VALIDMAX"]))
            values[invalid] = np.nan
            data.append(np.linalg.norm(values, axis=1) if key == "V_RTN" else values)
        quantities[label] = np.concatenate(data)

    rows = []
    normal = np.flatnonzero(mode == 1)
    # Break both on a different label and a missing nominal 4-s sample.
    cuts = (np.diff(normal) != 1) | (np.diff(epoch[normal]) > 6_000_000_000)
    for group in np.split(normal, 1 + np.flatnonzero(cuts)):
        if not in_event_day[group].any():
            continue
        first, last = group[0], group[-1]
        left = np.arange(max(0, first - 15), first)
        right = np.arange(last + 1, min(epoch.size, last + 16))
        if len(left) != 15 or len(right) != 15 or np.any(mode[np.r_[left, right]] != 0):
            raise ValueError("two adjacent 15-record Ground flanks unavailable for an event-day group")
        row = {"first_normal_utc": str(utc[first]), "last_normal_utc": str(utc[last]),
               "normal_records": int(len(group)), "normal_records_on_event_day": int(in_event_day[group].sum()),
               "ground_records_each_side": 15,
               "left_gap_s": float(epoch[first] - epoch[left[-1]]) * 1e-9,
               "right_gap_s": float(epoch[right[0]] - epoch[last]) * 1e-9, "quantities": {}}
        for label, values in quantities.items():
            # Percent contrast = 100*(median Normal / pooled median Ground - 1).
            # Preserve both flank levels to expose natural trends and sampling gaps.
            if not np.all(np.isfinite(values[np.r_[left, group, right]])):
                raise ValueError(f"missing or out-of-range {label} in a PAS transition window")
            base = float(np.median(values[np.r_[left, right]]))
            if base <= 0:
                raise ValueError(f"undefined PAS fractional contrast for {label}")
            middle = float(np.median(values[group]))
            row["quantities"][label] = {"normal_median": middle, "left_ground_median": float(np.median(values[left])),
                                        "right_ground_median": float(np.median(values[right])), "pooled_ground_median": base,
                                        "normal_minus_ground_percent": 100 * (middle / base - 1)}
        rows.append(row)
    return {"products": mode_summary, "normal_groups_intersecting_20220831": rows,
            "scope": "Mode and coverage diagnostic only. Contrasts include solar-wind variability and sampling gaps."}


def electron_product_coverage(root):
    """Inventory time/quality support without deriving or admitting an ion quantity."""
    result = {}
    metadata = {}
    for name in [PATHS["rpw_density"], *EAS_PATHS]:
        cdf = CDF(root / name)
        time = seconds(cdf, "Epoch" if name == PATHS["rpw_density"] else "EPOCH")
        flags = cdf.varget("QUALITY_FLAG")
        masks = cdf.varget("QUALITY_BITMASK")
        is_rpw = name == PATHS["rpw_density"]
        quality_keys = ["QUALITY_FLAG", "QUALITY_BITMASK"]
        if is_rpw:
            quality_keys += ["L2_QUALITY_BITMASK", "L3_QUALITY_BITMASK"]
            l2 = cdf.varget("L2_QUALITY_BITMASK")
            l3 = cdf.varget("L3_QUALITY_BITMASK")
            l2_fill = cdf.varattsget("L2_QUALITY_BITMASK")["FILLVAL"]
            l3_fill = cdf.varattsget("L3_QUALITY_BITMASK")["FILLVAL"]
        metadata[name] = {}
        for key in quality_keys:
            attrs = cdf.varattsget(key)
            metadata[name][key] = {"cdf_note": attrs["VAR_NOTES"], "fill_value": int(attrs["FILLVAL"])}
        rows = []
        for begin, end in PLASMA_WINDOWS:
            take = block(time, begin, end)
            row = {"offset_hours": [begin, end], "records": int(take.sum()),
                   "flag_counts": code_counts(flags[take]), "bitmask_counts": code_counts(masks[take])}
            if is_rpw:
                # Preserve the three native histograms, including fill. Only
                # decode defined L2/L3 bits. An unsigned fill (65535) would
                # otherwise register as every saturation and a bad estimate.
                l2_valid = take & (l2 != l2_fill)
                l3_valid = take & (l3 != l3_fill)
                row.update({"l2_quality_bitmask_counts": code_counts(l2[take]),
                            "l3_quality_bitmask_counts": code_counts(l3[take]),
                            "l2_fill": int((take & ~l2_valid).sum()),
                            "l3_fill": int((take & ~l3_valid).sum()),
                            "l2_V2_V3_V12_V13_all_saturated": int(np.count_nonzero((l2[l2_valid] & 30) == 30)),
                            "l3_bad_density_bit_set": int(np.count_nonzero(l3[l3_valid] & 1))})
            rows.append(row)
        result[name] = rows
    return result, metadata


def ion_energy_coverage(root, moments):
    """Preflight only the energy axes and PAS sweep metadata, keeping measured flux sealed."""
    pas, step = CDF(root / PATHS["ion_energy_flux"]), CDF(root / PATHS["step"])
    if (pas.varattsget("Energy")["UNITS"] != "eV" or
            any(step.varattsget(key)["UNITS"] != "MeV" for key in ("Bins_Low_Energy", "Bins_Width"))):
        raise ValueError("unexpected native units for PAS/STEP energy coverage")
    energy = pas.varget("Energy")
    low, width = step.varget("Bins_Low_Energy"), step.varget("Bins_Width")
    sweeps = np.column_stack((pas.varget("start_energy"), pas.varget("nb_energy")))
    science = np.isin(pas.varget("Info"), [1, 2, 3])  # PAS online product guide, Table 5.2 and preceding text.
    t = seconds(pas, "Epoch")
    moment_modes = moments.varget("Info")
    moment_time = seconds(moments, "Epoch")
    blocks = []
    # The PAS guide separately specifies Info 1/2/3 for energy flux and
    # ground moments. A finite ground-labelled (0) record suffices for the
    # exploratory kinematic replay only. Count the two products independently.
    for begin, end in PLASMA_WINDOWS:
        selected = block(moment_time, begin, end)
        info, frequencies = np.unique(moment_modes[selected], return_counts=True)
        settings, counts = np.unique(sweeps[science & block(t, begin, end)], axis=0, return_counts=True)
        blocks.append({"offset_hours": [begin, end], "start_index_and_number_of_bins": settings.tolist(),
                       "records_per_setting": counts.tolist(),
                       "energy_flux_all_records": int(block(t, begin, end).sum()),
                       "energy_flux_guide_modes": int(counts.sum()),
                       "ground_moment_info_counts": {str(int(i)): int(c) for i, c in zip(info, frequencies)},
                       "ground_moment_guide_modes": int(np.isin(moment_modes[selected], [1, 2, 3]).sum())})
    return {"pas_nominal_center_extrema_eV": [float(min(energy)), float(max(energy))],
            "pas_science_mode_sweeps": blocks,
            "step_nominal_ion_edge_extrema_keV": [float(min(low) * 1000), float(max(low + width) * 1000)],
            "scope": "Native axes and modes only. Neither ion contrast nor wave contamination is qualified."}


def epd_product_vectors(cdf, mag_epoch):
    """Return the SRF aperture and RTN particle travel at each requested MAG epoch.

    XYZ and RTN are *flow* vectors. Only the SRF comparison to the optical
    boresight needs a sign reversal. The one-minute MAG averages are tagged
    near :30 and the EPD attitude ancillary is sampled at :00. Interpolate
    only that geometry between consecutive minute ticks, then normalize.
    Preserve missing samples as a coverage error. Keep MAG at native epochs.
    """
    xyz = cdf.varget("XYZ").astype(float)
    if (cdf.varattsget("XYZ")["CATDESC"] != "Particle flow direction (unit vector) in spacecraft XYZ coordinates"
            or cdf.varget("XYZ_Labels").ravel().tolist() != ["X", "Y", "Z"] or xyz.shape != (3,)
            or not np.isclose(np.linalg.norm(xyz), 1., rtol=0., atol=1e-6)):
        raise ValueError("invalid EPD product XYZ flow vector or axis definition")
    attrs = cdf.varattsget("RTN")
    time_key = attrs["DEPEND_0"]  # SIS and EPT use different auxiliary time axes.
    if (attrs["CATDESC"] != "Particle flow direction (unit vector) in RTN coordinates"
            or cdf.varget(attrs["LABL_PTR_1"]).ravel().tolist() != ["R", "T", "N"]
            or cdf.varinq(time_key).Data_Type_Description != "CDF_TIME_TT2000"
            or cdf.varattsget(time_key)["CADENCE"] != "60 seconds"):
        raise ValueError("unexpected EPD RTN ancillary, axes or time convention")
    epoch = cdf.varget(time_key)
    flow = cdf.varget("RTN").astype(float)
    if (flow.shape != (epoch.size, 3) or epoch.size == 0 or np.any(np.diff(epoch) <= 0)
            or np.any(mag_epoch < epoch[0]) or np.any(mag_epoch > epoch[-1])):
        raise ValueError("EPD RTN ancillary does not bracket the MAG epochs")
    hi = np.searchsorted(epoch, mag_epoch)
    lo = hi - (epoch[hi] != mag_epoch)
    span = epoch[hi] - epoch[lo]
    if np.any((span != 0) & (span != 60_000_000_000)):
        raise ValueError("missing EPD minute in a MAG pointing bracket")
    pair = flow[np.column_stack((lo, hi))]
    lengths = np.linalg.norm(pair, axis=2)
    if not np.allclose(lengths, 1.0, atol=1e-6, rtol=0.0):
        raise ValueError("missing or non-unit EPD RTN vector in pointing bracket")
    pair /= lengths[:, :, None]
    first, last = pair[:, 0], pair[:, 1]
    fraction = (mag_epoch - epoch[lo]) / np.maximum(span, 1)
    interpolated = first + fraction[:, None] * (last - first)
    if np.any(np.sum(first * last, axis=1) <= -1 + 1e-12):
        raise ValueError("antipodal EPD ancillary vectors do not define a pointing arc")
    turn = np.rad2deg(np.arctan2(np.linalg.norm(np.cross(first, last), axis=1), np.sum(first * last, axis=1)))
    return -unit(xyz), interpolated / np.linalg.norm(interpolated, axis=1)[:, None], turn


def pointing_screen(mag, products):
    """Compare nominal aperture directions with published mount geometry and local MAG."""
    if mag.varinq("EPOCH").Data_Type_Description != "CDF_TIME_TT2000":
        raise ValueError("MAG/EPD geometry matching requires paired TT2000 clocks")
    mag_epoch = mag.varget("EPOCH")
    time = cdfepoch.to_datetime(mag_epoch)
    field = mag.varget("B_RTN").astype(float)
    valid = (np.isin(mag.varget("QUALITY_FLAG"), [3, 4])
             & np.isfinite(field).all(axis=1) & (np.linalg.norm(field, axis=1) > 0))
    utc_s = (time - DAY) / np.timedelta64(1, "s")
    selected = valid & block(utc_s, -4, 0)
    if np.any(field[selected, 0] == 0):
        raise ValueError("radial polarity undefined for a selected MAG minute")
    epochs = [spice.str2et(str(t)) for t in time[selected]]
    # -look is particle travel in spacecraft axes. Outward pitch is measured
    # about the locally outward tangent in this geometry-only approximation.
    # Scored energies/pitches also require the full transform to plasma frame.
    tangent = field[selected] / np.linalg.norm(field[selected], axis=1)[:, None]
    tangent *= np.sign(tangent[:, :1])
    probe = spice.str2et("2022-08-31T20:50:00")
    views = {}
    for label, instrument, key in EPD_VIEWS:
        _, frame, axis, _, _ = spice.getfov(instrument, 4)
        aperture = spice.pxform(frame, "SOLO_SUN_RTN", probe) @ axis
        mounted = spice.pxform(frame, "SOLO_SRF", probe) @ axis
        # All six product XYZ vectors test the mount. RTN provides a second
        # calculation using an archived attitude product and no SPICE calls.
        limit = 1.0
        expected, product_flow, turn = epd_product_vectors(products[key], mag_epoch[selected])
        error = float(np.rad2deg(np.arctan2(np.linalg.norm(np.cross(mounted, expected)), mounted @ expected)))
        look = np.array([spice.pxform(frame, "SOLO_SUN_RTN", et) @ axis for et in epochs])
        mu = -np.sum(look * tangent, axis=1)
        # mu_out = flow · [sgn(B_R) B/|B|] in spacecraft-frame RTN axes.
        product_mu = np.sum(product_flow * tangent, axis=1)
        separation = np.rad2deg(np.arctan2(np.linalg.norm(np.cross(-look, product_flow), axis=1),
                                           np.sum(-look * product_flow, axis=1)))
        blocks = {}
        for name, begin, end in [("outer", -4, -2), ("inner", -2, 0)]:
            take = block(utc_s[selected], begin, end)
            samples = mu[take]
            blocks[name] = {"good_MAG_minutes": int(samples.size),
                            "mu_out_p10_median_p90": np.percentile(samples, [10, 50, 90]).tolist(),
                            "product_RTN_mu_out_p10_median_p90": np.percentile(product_mu[take], [10, 50, 90]).tolist(),
                            "max_abs_mu_difference": float(np.max(np.abs(product_mu[take] - samples))),
                            "max_flow_separation_deg": float(np.max(separation[take])),
                            "max_product_bracket_turn_deg": float(np.max(turn[take]))}
        views[label] = {"naif_id": instrument, "instrument_frame": frame,
                        "product_path": PATHS[key], "reference_aperture_srf": expected.tolist(),
                        "sun_separation_deg_2050": float(np.rad2deg(np.arccos(-aperture[0]))),
                        "mount_error_deg": error, "identity_allowance_deg": limit,
                        "nominal_direction_matches": error <= limit,
                        "time_resolved_flow_matches": bool(np.all(separation <= limit)), "blocks": blocks}
        if label in ("SIS-A", "SIS-B", "EPT-Sun", "EPT-anti-Sun"):
            # Preserve the nominal design check (west from +X_SRF) alongside
            # the signed CDF checks, which may share mission geometry inputs.
            angle = np.deg2rad({"SIS-A": 30, "SIS-B": 160, "EPT-Sun": 35, "EPT-anti-Sun": -145}[label])
            design = [np.cos(angle), -np.sin(angle), 0]
            views[label]["design_mount_error_deg"] = float(np.rad2deg(
                np.arctan2(np.linalg.norm(np.cross(mounted, design)), mounted @ design)))
    return views


def check_spice(root, pas, mag):
    """Exercise the event-era subset as loaded, including flown attitude."""
    paths = []
    for category in ["lsk", "pck", "spk", "sclk", "fk", "ik", "ck"]:
        paths.extend(sorted((root / "spice/kernels" / category).glob("*")))
    results = []
    try:
        for path in paths:
            spice.furnsh(str(path))
        for utc in ["2022-08-31T13:44:20", "2022-08-31T15:44:20", "2022-08-31T17:44:20",
                    "2022-08-31T19:44:20", "2022-08-31T21:44:20", "2022-09-01T04:44:20"]:
            et = spice.str2et(utc)
            state, _ = spice.spkezr("-144", et, "SOLO_HCI", "NONE", "SUN")
            rotation = spice.pxform("SOLO_SRF", "SOLO_SUN_RTN", et)
            results.append({
                "utc": utc + "Z", "hci_position_km": state[:3].tolist(),
                "hci_velocity_km_s": state[3:].tolist(),
                "heliocentric_radius_au": float(np.linalg.norm(state[:3]) / AU_KM),
                "srf_to_rtn_rotation_det": float(np.linalg.det(rotation)),
            })
        frame = pas_frame_screen(pas)
        # Audit the event-era definitions before loading the two later static
        # instrument corrections. The flown attitude and orbit kernels stay in use.
        products = {key: CDF(root / PATHS[key]) for _, _, key in EPD_VIEWS}
        as_flown = pointing_screen(mag, products)
        for name in ("solo_ANC_soc-sc-fk_V09.tf", "solo_ANC_soc-epd-ik_V03.ti"):
            path = root / "spice/pointing-corrections" / name
            spice.furnsh(str(path))
            paths.append(path)
        corrected = pointing_screen(mag, products)
        for label, view in corrected.items():
            if (not view["nominal_direction_matches"] or not view["time_resolved_flow_matches"]
                    or view.get("design_mount_error_deg", 0.) > view["identity_allowance_deg"]):
                raise ValueError(f"corrected {label} disagrees with the product or nominal pointing")
    finally:
        spice.kclear()
    return results, frame, paths, {"event_era": as_flown, "corrected": corrected}


def screen(root):
    mag = CDF(root / PATHS["field"])
    pas = CDF(root / PATHS["plasma"])
    sis = CDF(root / PATHS["ephemeris"])
    sis_b = CDF(root / PATHS["sis_b"])
    wave_field = CDF(root / PATHS["wave_field"])
    for cdf, name, unit in [(mag, "B_RTN", "nT"), (pas, "N", "particles cm^-3"),
                            (pas, "V_RTN", "km/s"), (pas, "V_SRF", "km/s"), (pas, "V_SOLO_RTN", "km/s"),
                            (pas, "T", "eV"), (sis, "HCI_R", "au"), (sis, "HCI_Lat", "degrees")]:
        if cdf.varattsget(name)["UNITS"] != unit:
            raise ValueError(f"unexpected native units for {name}")
    mag_time, pas_time, orbit_time = seconds(mag, "EPOCH"), seconds(pas, "Epoch"), seconds(sis, "EPOCH_2")
    field = mag.varget("B_RTN")
    quality = mag.varget("QUALITY_FLAG")
    n, temperature = pas.varget("N"), pas.varget("T")
    velocity = pas.varget("V_RTN")
    spacecraft_velocity = pas.varget("V_SOLO_RTN")
    plasma_quality = pas.varget("quality_factor")
    valid_pas = (n > 0) & (temperature > 0) & (velocity[:, 0] > 0) & (plasma_quality >= 0)
    rows = []
    for start, stop in [(-8, -6), (-6, -4), (-4, -2), (-2, 0)]:
        mag_window = block(mag_time, start, stop)
        # MAG QA 3/4 means good/excellent. Do not turn survey flags into
        # valid spectral samples or omit them from the coverage denominator.
        m = mag_window & np.isin(quality, [3, 4]) & np.isfinite(field).all(axis=1)
        p = block(pas_time, start, stop) & valid_pas
        if not m.any() or not p.any() or mag_time[m].min() < orbit_time[0] or mag_time[m].max() > orbit_time[-1]:
            raise ValueError(f"missing measured or ephemeris coverage for offsets {(start, stop)}")
        # Interpolate the slowly varying ancillary spacecraft position only.
        # MAG and PAS stay on their own native epochs. No science sample is filled.
        radius = np.interp(mag_time[m], orbit_time, sis.varget("HCI_R")) * AU_KM
        latitude = np.deg2rad(np.interp(mag_time[m], orbit_time, sis.varget("HCI_Lat")))
        velocity_median = np.median(velocity[p], axis=0)
        spacecraft_median = np.median(spacecraft_velocity[p], axis=0)
        rows.append({
            "offset_hours": [start, stop], "mag_good_count": int(m.sum()),
            "mag_total_count": int(mag_window.sum()), "pas_nonfill_count": int(p.sum()),
            "mag_normal_flag_counts": quality_counts(wave_field, start, stop),
            "sis_a_medium_flag_counts": quality_counts(sis, start, stop),
            "sis_b_medium_flag_counts": quality_counts(sis_b, start, stop),
            "mag_rtn_median_nt": np.median(field[m], axis=0).tolist(),
            "mag_magnitude_median_nt": float(np.median(np.linalg.norm(field[m], axis=1))),
            "positive_br_fraction": float(np.mean(field[m, 0] > 0)),
            "pas_native_velocity_rtn_km_s": velocity_median.tolist(),
            "spacecraft_velocity_rtn_km_s": spacecraft_median.tolist(),
            "pas_density_median_cm3": float(np.median(n[p])),
            "pas_temperature_median_ev": float(np.median(temperature[p])),
            "proton_beta_from_medians": float(
                2 * MU0 * np.median(n[p]) * 1e6 * ELEMENTARY_CHARGE_C * np.median(temperature[p])
                / (np.median(np.linalg.norm(field[m], axis=1)) * 1e-9) ** 2),
            "parker_angle_p10_p50_p90_deg_using_sun_frame_pas": nominal_angle(
                field[m], radius, latitude, velocity_median[0]),
        })
    high_rate_time = seconds(wave_field, "EPOCH")
    high_rate_field = wave_field.varget("B_RTN").astype(float)
    high_rate_flags = wave_field.varget("QUALITY_FLAG")
    spice_probe, frame, kernels, views = check_spice(root, pas, mag)
    coverage = high_rate_screen(high_rate_time, high_rate_field, high_rate_flags)
    block_results = {}
    for index, name in enumerate(["ambient", "outer", "inner"]):
        row = rows[index + 1]
        resonance = resonance_sizing(row, spice_probe[-2]["heliocentric_radius_au"])
        windows = [("longest_good_normal_segment", coverage["coverage"][index]["longest_segment_s"])]
        if name == "inner":
            windows.append(("catalog_foreshock_before_guard_upper_bound", 1800.0))
        block_results[name] = {"offset_hours": row["offset_hours"], "resonance": resonance,
                               "placement": sideband_screen(resonance, windows),
                               "shock_geometry": catalog_geometry(row, spice_probe[-2])}
    source_start, source_stop = 2 / 60, 12 / 60
    sis_source_flags = {}
    for head, cdf in [("a", sis), ("b", sis_b)]:
        source = block(seconds(cdf, "EPOCH"), source_start, source_stop)
        sis_source_flags[head] = quality_counts(cdf, source_start, source_stop)
        # Preserve the native bitmask to identify the iris state for response folding.
        sis_source_flags[head]["bitmasks"] = np.unique(cdf.varget("QUALITY_BITMASK")[source]).tolist()
    electron_windows, electron_metadata = electron_product_coverage(root)
    return {
        "status": "exploratory_geometry_screen_no_scored_gate",
        "anchor_utc": "2022-08-31T21:44:20Z",
        "omega_rad_s": OMEGA_PER_S,
        "provenance": {"script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                       "python": platform.python_version(), "numpy": np.__version__,
                       "cdflib": cdflib.__version__, "spiceypy": spice.__version__,
                       "cspice": spice.tkvrsn("TOOLKIT")},
        "inputs": {name: hashlib.sha256((root / name).read_bytes()).hexdigest()
                   for name in [*PATHS.values(), *EAS_PATHS, *(str(p.relative_to(root)) for p in kernels)]},
        "pas_frame_check": frame,
        "pas_mode_transitions": pas_mode_transitions(root, pas),
        "electron_product_coverage": electron_windows,
        "electron_product_quality_metadata": electron_metadata,
        "mag_normal_and_burst_quality": {"normal": mag_mode_screen(wave_field),
                                         "burst": mag_mode_screen(CDF(root / PATHS["burst"]))},
        "block_sizing": block_results,
        "particle_aperture_geometry": views,
        "ion_sideband_coverage": ion_energy_coverage(root, pas),
        "rows": rows,
        "spice_probe": spice_probe,
        "wave_coverage_and_rotation_screen": coverage,
        "shock_window_survey_only": shock_window_screen(
            high_rate_time, high_rate_field, high_rate_flags, pas_time, velocity, n, valid_pas),
        "catalog_geometry_sizing": catalog_geometry(rows[2], spice_probe[-2]),
        "source_window_sis_archive_flags": sis_source_flags,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_root", type=Path)
    parser.add_argument("--output", type=Path, help="Atomically publish the complete JSON receipt here")
    args = parser.parse_args()
    if args.output is not None:
        # Protect immutable mission records even if an output includes a
        # symlink or a '..' component. Derived JSON and stdout are supported.
        target = args.output.resolve()
        protected = [args.data_root.resolve() / d for d in ("raw", "calibration", "spice", "metadata")]
        if target.suffix != ".json" or any(folder in target.parents for folder in protected):
            parser.error("screen output must be a JSON file outside the archive input directories")
    payload = json.dumps(screen(args.data_root), indent=2, allow_nan=False) + "\n"
    if args.output is None:
        print(payload, end="")
        return
    # Only publish after successful input decoding and all numeric checks.
    # A temporary sibling keeps the rename on the same filesystem.
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", dir=args.output.parent, delete=False) as temporary:
        name = Path(temporary.name)
        try:
            temporary.write(payload)
            temporary.flush()
            os.fsync(temporary.fileno())
            temporary.close()
            # A rerun of the published screen must retain the receipt cited by
            # an earlier proposal. Renaming the new file leaves the old inode
            # intact in the content-addressed history. Also preserve the root alias.
            if target == args.data_root.resolve() / "derived/GEOMETRY_SCREEN.json" and target.exists():
                prior_digest = hashlib.sha256(target.read_bytes()).hexdigest()
                if prior_digest != hashlib.sha256(payload.encode("utf-8")).hexdigest():
                    history = target.parent / "history"
                    history.mkdir(exist_ok=True)
                    prior = history / ("GEOMETRY_SCREEN." + prior_digest + ".json")
                    try:
                        os.link(target, prior)
                    except FileExistsError:
                        if hashlib.sha256(prior.read_bytes()).hexdigest() != prior_digest:
                            raise ValueError("archived geometry receipt is inconsistent")
            name.replace(target)
        finally:
            if name.exists():
                name.unlink()


if __name__ == "__main__":
    main()
