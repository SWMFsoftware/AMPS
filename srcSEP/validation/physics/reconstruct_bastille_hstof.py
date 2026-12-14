"""Reconstruct a detector-space HSTOF proton-candidate spectrum from July 2000 PHA."""

import argparse
import csv
import hashlib
import json
from datetime import datetime, timedelta
from pathlib import Path
from urllib.parse import urljoin

import cdflib
import numpy as np

LAUNCH = datetime(2000, 7, 14, 10, 54)
SHOCK = datetime(2000, 7, 15, 14, 17, 51)
# IERS Bulletin C 20: UTC-TAI = -32 s for the event. Both CDF products
# identify Epoch as Time TAI. PHA records can share a telemetry time tag.
TAI_MINUS_UTC_S = 32
HOUR_S = 3600
DAYS = (14, 15)
PRODUCTS = {"matrix": ("HSTOF_ME", "hme"), "matrix_rates": ("HSTOF_MR", "hmr"),
            "priority_rates": ("STOF_SBH", "sbh"), "pulse_height": ("STOF_PHA", "sph")}
BASE_URL = "https://seal.nascom.nasa.gov//archive/soho/private/data/processed/celias/la/"
SOURCES = {
    "instrument_team": "https://www.ieap.uni-kiel.de/et/soho/celias/data.html",
    "variable_definitions": "https://www.ieap.uni-kiel.de/et/soho/celias/downloads/combined_skeletons.pdf",
    "nominal_conversion": "https://macau.uni-kiel.de/servlets/MCRFileNodeServlet/dissertation_derivate_00007708/jia_thesis.pdf#page=35",
    "july_2000_sampling": "https://doi.org/10.1063/1.1618683",
    "TAI_offset": "https://datacenter.iers.org/data/html/bulletinc-020.html",
    "flux_calibration": "https://soho.nascom.nasa.gov/solarsoft/soho/celias/cal/h_s_diff_flux/STOF_flux_calculation_www.doc",
    "legacy_efficiency": "https://soho.nascom.nasa.gov/solarsoft/soho/celias/cal/h_s_diff_flux/Rel_effic_intime_H_He.xlc",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def utc(seconds):
    return (LAUNCH+timedelta(seconds=float(seconds))).isoformat()+"Z"


def elapsed_seconds(cdf):
    attrs = cdf.varattsget("Epoch")
    if attrs["FIELDNAM"] != "Time TAI" or attrs["UNITS"] != "ms":
        raise ValueError("archive timing metadata changed")
    tags = cdf.varget("Epoch")
    if np.any(~np.isfinite(tags)) or np.any(tags == attrs["FILLVAL"]):
        raise ValueError("invalid observation time tag")
    tai = LAUNCH+timedelta(seconds=TAI_MINUS_UTC_S)
    launch = cdflib.cdfepoch.compute_epoch(
        [tai.year, tai.month, tai.day, tai.hour, tai.minute, tai.second, 0])
    return (tags-launch)*.001


def read_product(root, product, day):
    name, folder = PRODUCTS[product]
    file = f"SO_CEL_{name}_LA_V02-200007{day}_v01.cdf"
    path = root/file
    cdf = cdflib.CDF(path)
    # CDF rVariable metadata includes written-record indices even for files
    # whose Epoch variable has only a skeleton. Keep that status visible.
    info = {
        "filename": file,
        "source_url": urljoin(BASE_URL, folder+"/"+file),
        "sha256": digest(path),
        "bytes": path.stat().st_size,
        "epoch_records": int(cdf.varinq("Epoch").Last_Rec)+1,
    }
    return cdf, info


def candidate_events(cdf):
    columns = ("ID", "Prior", "PChan", "PPos", "Gain", "Range", "Energy", "TOF")
    fields = {var: cdf.varget(var).astype(np.int64) for var in columns}
    clock = elapsed_seconds(cdf)
    # The instrument documents ID=1 as HSTOF and Prior=1 as proton
    # priority. The latter is an onboard selection, so also require a
    # pilot window about 1 amu in the independent coincidence mass.
    valid = (fields["ID"] == 1) & (fields["Prior"] == 1)
    valid &= np.isin(fields["PChan"], (0, 1)) & np.isin(fields["Gain"], (0, 3))
    valid &= (fields["PPos"] >= 0) & (fields["PPos"] < 32)
    valid &= (fields["TOF"] > 21) & (fields["TOF"] < 1023)
    valid &= (fields["Energy"] > 0) & (fields["Energy"] < 1023)
    valid &= (clock >= 0) & (clock < (SHOCK-LAUNCH).total_seconds())
    fields = {key: value[valid] for key, value in fields.items()}
    # Jia §3.2, equations (3.2), (3.6), and (3.9)–(3.10).
    # TOF gives E_after/A in keV/amu. Assign A=1 for the reported
    # proton-equivalent energy. E_SSD plus the dead-layer correction
    # supplies a mass estimate to reject events outside the pilot cut.
    # Neither calculation removes losses in the entrance foil.
    tof_ns = .72*(fields["TOF"]-18)
    after = 207285/tof_ns**2
    deposited = np.where(fields["Gain"] == 3, 120*(fields["Energy"]-30),
                         7*(fields["Energy"]-36))
    mass = deposited/after/(1-2.2*after**(-.45))
    nominal_range = (after >= 150) & (after < 2000)
    narrow = nominal_range & (abs(mass-1) < .25)
    wide = nominal_range & (abs(mass-1) < .35)
    return (clock[valid], after, mass, deposited, fields, narrow, wide,
            int(np.count_nonzero(cdf.varget("ID") == 1)))


def write_csv(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    support = (SHOCK-LAUNCH).total_seconds()
    hours = np.arange(0, 29)*HOUR_S
    edges = np.geomspace(150, 2000, 14)
    products, selected, matrix_clocks, priority_clocks, stats = [], [], [], [], []
    hourly = np.zeros((28, 13), dtype=np.int64)
    loose_hourly = np.zeros_like(hourly)
    for day in DAYS:
        for product in PRODUCTS:
            cdf, info = read_product(args.archive, product, day)
            products.append(info)
            if product == "matrix":
                clocks = elapsed_seconds(cdf)
                assert cdf.varget("ME").shape == (len(clocks), 480)
                matrix_clocks.extend(clocks)
            elif product == "priority_rates":
                priority_clocks.extend(elapsed_seconds(cdf))
            elif product == "pulse_height":
                clock, after, mass, dep, fields, narrow, wide, hstof_count = candidate_events(cdf)
                for mask, dest in ((narrow, hourly), (wide, loose_hourly)):
                    counts, _, _ = np.histogram2d(clock[mask], after[mask], bins=(hours, edges))
                    dest += counts.astype(np.int64)
                chosen_fields = [fields[name][narrow] for name in ("Gain", "PChan", "PPos", "TOF", "Energy")]
                selected.extend(zip(clock[narrow], after[narrow], mass[narrow], dep[narrow], *chosen_fields))
                stats.append({"day": day, "HSTOF_words": hstof_count, "selected": int(np.sum(narrow)),
                              "wider_cut": int(np.sum(wide))})
    if len(selected) != hourly.sum() or np.any(hourly > loose_hourly):
        raise RuntimeError("candidate event tally disagrees with hourly histograms")
    selected.sort(key=lambda row: row[0])
    write_csv(args.output/"pha-proton-candidates.csv",
              ["tag_UTC_from_declared_TAI", "post_foil_proton_equivalent_keV", "nominal_mass_amu",
               "ssd_deposited_keV", "gain_code", "ssd_channel", "ssd_pixel", "tof_adc", "energy_adc"],
              ((utc(t), *row) for t, *row in selected))
    write_csv(args.output/"hourly-pha-count-spectra.csv",
              ["model_hour", "start_UTC", "upstream_end_UTC", "post_foil_keV_low", "post_foil_keV_high",
               "transmitted_proton_candidates", "wider_mass_cut_candidates"],
              ((i, utc(hours[i]), utc(min(hours[i+1], support)), edges[j], edges[j+1],
                hourly[i,j], loose_hourly[i,j]) for i in range(28) for j in range(13)))
    matrix_clocks, priority_clocks = np.asarray(matrix_clocks), np.asarray(priority_clocks)
    write_csv(args.output/"native-coverage.csv",
              ["model_hour", "start_UTC", "upstream_end_UTC", "matrix_records", "priority_rate_records",
               "transmitted_proton_candidates"],
              ((i, utc(lo), utc(hi), np.count_nonzero((matrix_clocks >= lo) & (matrix_clocks < hi)),
                np.count_nonzero((priority_clocks >= lo) & (priority_clocks < hi)), int(hourly[i].sum()))
               for i, (lo, hi) in enumerate(zip(hours, np.minimum(hours[1:], support)))))
    receipt = dict(products=products, source_references=SOURCES, timing="CDF TAI tags converted with UTC=TAI-32 s",
                   statistics=stats, post_foil_candidates=int(hourly.sum()), upstream_hours=28,
                   physics_status="Detector-space count reconstruction. Incident differential flux calibration pending.",
                   open_inputs=["July 2000 matrix index-to-energy/species and gain map",
                                "PHA sampling fractions by time, gain and priority",
                                "July 2000 instrument response, live time, dead time and foil loss",
                                "independent check against the published 90-minute flux spectra"],
                   script_sha256=digest(Path(__file__)))
    (args.output/"results.json").write_text(json.dumps(receipt, indent=2)+"\n")
    print(f"Exported {len(selected)} transmitted proton candidates across 28 upstream hour bins")


if __name__ == "__main__":
    main()
