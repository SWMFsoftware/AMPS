# GOCE October 30 flight readiness

**24 December 2026, source `34139f5`. Metadata audit PASS. Independent
flight comparison SKIPPED, with zero qualified epochs.** The candidate
remains 2013-10-30 00:00:00 UTC through the next midnight, exclusive.
The audit read archive names, metadata, clocks and quality words. It
kept the candidate acceleration values and model residuals sealed.
[Candidate protocol](GOCE_OBSERVATIONS.md#candidate-protocol-prepared-before-scoring)

## Local and catalogue coverage

The metadata audit verified 50 nominal EGG, 50 STR VC2 and four
SST PSO archives and recorded 113 input hashes including auxiliary
reference files. Its metadata JSON is byte-identical to the
23 December replay. On the candidate day there are 86,400 CCD epochs
with same-epoch GIM, IAQ, TCT, CTR and GGT and the needed PSO time
support. Five CCD epochs lack adjacent VC2 clock support and one
has a supporting VC2 validity word other than 1. These are timing
and raw flag results. Establishing a calibrated quality mask still
requires the processor's per-axis detector and clipping semantics.
[Coverage report](../test_output/srcOrbiter/goce-publication-r4-observations-20261224/metadata/metadata.json)
· [Input manifest](../test_output/srcOrbiter/goce-publication-r4-observations-20261224/metadata/manifest.json)

| Search | Verified availability for October 30 |
| --- | --- |
| Nominal EGG CCD | The live ESA catalogue returned 17 EGG files starting on October 30 and the October 29 boundary file starting at 22:36:18. All 18 are baseline `0001`, match the local inventory and overlap the candidate day. The collection's general `0202` baseline notice does not identify a reprocessed file for this date. [ESA GOCE Level 1](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Level_1/) |
| DFACS acceleration | ESA lists one multi-day `ACC_DF[1-6]_1B` baseline 0001 file for each instrument, covering October 20 00:00:00 to November 10 14:38:55 UTC. The basename is `GO_CONS_ACC_DF{1..6}_1B_20131020T000000_20131110T143855_0001.TGZ`. Searching only for October 30 in the filename misses these products. Their coverage is catalogue-level. The raw binaries remain outside this audit. [DF1 product metadata](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Level_1/productinfo/GO_CONS_ACC_DF1_1B_20131020T000000_20131110T143855_0001.TGZ) · [ESA re-entry data](https://earth.esa.int/eogateway/missions/goce/goce-re-entry-dataset) |
| EGG operational status | The ESA telemetry dictionary identifies `CAT20119` / `EGG1_OP_STA` and `CAT20121` / `EGG2_OP_STA`. Both published metadata XMLs span March 17 2009 07:27:25 to November 10 2013 22:46:09 UTC. The OADS product downloads redirect to sign-in. Request the corresponding packet values and their status enumerations to verify actual epoch coverage and state. [EGG1 catalogue XML](https://goce-ds.eo.esa.int/oads/meta/GOCE_Telemetry/metadata/GO_CONS_T_CAT20119_20090317T072725_20131110T224609_0001.TGZ_MD.XML) · [EGG2 catalogue XML](https://goce-ds.eo.esa.int/oads/meta/GOCE_Telemetry/metadata/GO_CONS_T_CAT20121_20090317T072725_20131110T224609_0001.TGZ_MD.XML) |
| Ion propulsion | All four measured-thrust packets matching `IHT??135` and all four demand packets matching `IHT??011` end before the candidate date. The latest endpoint is October 21 03:19:23 UTC. Missing packet values after that endpoint cannot serve as measured zero thrust. [ESA telemetry search](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Telemetry/searchbyfilename) |
| Processor and descent auxiliary files | Public Level 1 filename searches for `AUX_NOM_1b`, `AUX_ICM_1b`, `AUX_EGG_DB` and `PCONF_IPF1` returned no results. ESA identifies the descent `AUX_NOM_1b` archive for October 21 to November 10 17:29 as outside baseline public data. Its absence from the public listing does not establish that the archive is lost. Neither the canonical local raw tree nor the download directory contains the named processor/telemetry payloads. [ESA re-entry data](https://earth.esa.int/eogateway/missions/goce/goce-re-entry-dataset) |

## What the mission records settle

ESA's end-of-mission report identifies Fine Pointing Mode during the
post-depletion descent and the gradiometer in Acquisition mode outside
the DFACS loop. The ion propulsion ended on October 21. The last
listed cold-gas ICM shaking calibration was October 1–2. The
October 30 daily activity entry lists coarse Earth and Sun sensor
diagnostics. This supports unpowered descent and acquisition
operation at the mission-history level. The `EGG Science` field in the
baseline 0001 header still requires a processor explanation and a
mapping to each recorded pair and quality word. [ESA operations
report, issue 1 revision 0, pp. 53, 84–86, 94 and 192](https://earth.esa.int/eogateway/documents/20142/0/GOCE-End-of-Mission-Operations-Report.pdf)

The operations report dates the first documented acquisition-channel
hardware saturation to November 7. ESA's release table describes
usable unsaturated EGG data through October 30. PREGO reports
acceleration degradation beginning October 31, while the re-entry
article's published science-channel scale and bias fit ends on
October 29. These statements concern different stages of operation and
processing. None provides pair- and epoch-specific correction
coefficients at the candidate date. A newer GPS/SLR calibration study
publishes calibration time series for science operations through
October 20 and cannot fill the ten-day gap. [ESA operations report,
§4.3](https://earth.esa.int/eogateway/documents/20142/0/GOCE-End-of-Mission-Operations-Report.pdf#page=94)
· [ESA re-entry data](https://earth.esa.int/eogateway/missions/goce/goce-re-entry-dataset)
· [PREGO §2.1](https://nebula.esa.int/sites/default/files/neb_study/1279/C4000115173ExS.pdf#page=10)
· [Re-entry calibration article](https://doi.org/10.1016/j.asr.2016.07.013)
· [GPS/SLR calibration study and supplement](https://doi.org/10.1007/s00190-026-02046-9)

## Specific records to obtain

1. **ESA GOCE processing and operations.** Obtain the special-access
   `AUX_NOM_1b` descent package, the `CAT20119` and `CAT20121`
   status packet series and value definitions, and available DFM or
   propulsion event records. Request implementation documentation
   for `GO-ID-ACS-GS-0109`, baseline 0001, EGG_NOM/06.00. Ask ESA
   for exact per-epoch source selection, detector flag polarity,
   affected axes and saturation thresholds. The four processing
   source identifiers read from the native header are below.
   [ESA GOCE re-entry access](https://earth.esa.int/eogateway/missions/goce/goce-re-entry-dataset)
   · [ESA request form](https://esatellus.service-now.com/csp/csp?id=esa_simple_request)

```text
GO_OPER_PCONF_IPF1_20100318_000000_99999999_000000_0004
GO_OPER_AUX_EGG_DB_20131021T040409_20230202T020000_0005
GO_OPER_AUX_ICM_1b_20131002T000000_20131201T000000_0001
GO_OPER_AUX_ICM_1b_20131201T000000_20231201T000000_0002
```

2. **PREGO and the re-entry calibration authors.** Request the
   corrected native-epoch GRF acceleration for October 30 or the
   residual pair-specific bias, scale, alignment and pair-midpoint
   transfer needed to reconstruct it from CCD. Include response
   convention, correction order, calibration time span and
   covariance across pairs and time. The separate signed GPS-only
   GHOST acceleration series could serve as a secondary comparator
   with its response kernel, force treatment and uncertainties.
   DFACS data are another candidate with their own calibration and
   mapping to the scored observable. [Published reduction](https://doi.org/10.1016/j.asr.2016.07.013)
3. **Force correction sources.** Obtain direct solar pressure, Earth
   albedo, terrestrial infrared and thermal recoil as signed GRF
   corrections, or the versioned forcing and geometry for a reviewed
   reduction. Include per-epoch applicability, uncertainty, and
   shared terms across the model and observation. Preserve dated
   mass and center-of-mass evidence and the remaining rotation and
   lever-arm terms. [Radiation force model](https://doi.org/10.1016/j.asr.2025.09.043)
   · [Original covariance and correction contract](GOCE_OBSERVATIONS.md#covariance-contract)

## Reproduce the metadata audit

Run the existing metadata-only reader from the AMPS root. It omits
the acceleration and model value parsers. The catalogue evidence
comes from the read-only OADS filename-search form and the public
XML metadata listed above. Replace the output path with a fresh
directory on replay. Saved catalogue responses and result hashes are
listed in the [audit summary](../test_output/srcOrbiter/goce-publication-r4-observations-20261224/readiness.json).

```bash
out=test_output/srcOrbiter/goce-publication-r4-observations-replay
mkdir "$out"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  studies/spacecraft_drag/.venv/bin/python -B srcOrbiter/tool/goce_observations.py metadata "$out/metadata"

curl -L --fail --silent --show-error \
  --data-urlencode 'r=showAsProductList' --data-urlencode 's=*ACC_DF1*' \
  'https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Level_1/searchbyfilename' \
  -o "$out/esa-dfacs1-catalogue.html"
```

## Model comparison on the inspected two-orbit grid

The development comparison uses all 50 fixed timestamps and six wall
laws. The observer replays the native EGG and PSO records, checks
the signed along-track projection and verifies adjacent VC2 support
and the expected status for each CCD contributor. Its 50-row
observation CSV matches the previous readback byte for byte.

The [comparison script](tool/goce_round4_comparison.py) requires a
complete, audited case-and-wall grid and exact UTC matches. The new
model table includes `case`, `wall`, `utc`, `force_frame`,
`force_x_N`, `force_y_N`, `force_z_N`, `sample_first_move`,
`sample_last_move` and `total_model_hits`. It uses the archived
GRF flight direction and epoch mass to project each gas-on-body
force onto the inertial along-track axis and convert to positive
deceleration. The table digest identifies the native audit input.
The script rejects mismatched sample windows, duplicate or incomplete
model selections, missing observation support and nonfinite values.

Report both CCD pairs separately. The time-weighted mean difference,
MAE, RMSE and velocity difference use trapezoid weights on the fixed
grid. Relative differences divide by the respective positive raw CCD
deceleration. The October 30 audit contributes its metadata disposition
only. The comparison provides a descriptive development result.

An end-to-end check with the six archived legacy wall responses
reproduced all twelve earlier development summaries. These are
historical model values used to exercise the analysis pipeline.
The new model mode uses the same exact epoch keys and the native
audited force vectors drawn from the corrected-inflow campaign.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=test_output/srcOrbiter/goce-publication-r4c-development-20261224
status=test_output/srcOrbiter/goce-publication-r4-observations-20261224/readiness.json
legacy=test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/comparison/wall-comparison.csv
flight=studies/spacecraft_drag/.venv/bin/python
"$flight" -B srcOrbiter/tool/goce_observations.py two-orbits "$out/reduction-recheck"
/usr/bin/python3 -B srcOrbiter/tool/goce_round4_comparison.py "$out/reduction-recheck" "$status" \
  "$legacy" "$out/legacy-recheck" --model-sha256 \
  21f6d20286603482ec55b8f056a9736ade76790b480baf165605e169c129cfd8 --legacy-replay
```

For the corrected-inflow comparison, omit `--legacy-replay` and
supply the complete case table and its recorded digest. Use a fresh
destination.

[Development observation readback](../test_output/srcOrbiter/goce-publication-r4c-development-20261224/reduction/manifest.json)
· [Historical pipeline check](../test_output/srcOrbiter/goce-publication-r4c-development-20261224/legacy-check/development-summary.csv)
· [Comparison and relative differences](../test_output/srcOrbiter/goce-publication-r4c-development-20261224/legacy-labeled/development-comparison.pdf).
