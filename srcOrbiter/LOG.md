# GOCE run log

====================================================================================================
Recorded `2026-12-16T21:26:27-06:00` (Central Standard Time) from AMPS checkout `4238650283882c961e3404f7bd83584f87d96ed7`.

## Set up the run

Use [flight-two-orbits-50.in](../input/goce-flight/flight-two-orbits-50.in) for the two-revolution arc from 28 October 2013 21:02:20.193 UTC to 29 October 00:00 UTC. Its cases are `two-orbits-001` through `two-orbits-050`. For the full two-day window, use [flight-50.in](../input/goce-flight/flight-50.in) and [epochs-50.csv](../input/goce-flight/epochs-50.csv).

From the configured AMPS root on `passion`, prepare a fresh campaign directory with the local study scripts. The preparation command writes the shared `flight.in`, the UTC and EGG comparison table `epochs.csv`, and the per-case conditions. The validated build receipt identifies the executable and its SHA-256. [Original build receipt](../test_output/srcOrbiter/goce-two-orbits-50-20261216/build.json)

Preparation hashes the archived pilot mesh. Its contents match the checked-in `goce.bdf` that the run uses. [Pilot mesh](../test_output/srcOrbiter/goce-20131028t1300z-20261214/model-data/goce.bdf) · [Run mesh](../input/goce-flight/goce.bdf)

```bash
campaign=$(mktemp -d "$PWD/test_output/srcOrbiter/goce-two-orbit-replay-XXXXXXXX")
study=studies/spacecraft_drag/flight
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 studies/spacecraft_drag/.venv/bin/python -B \
  "$study/goce_two_orbits.py" "$campaign"
cmp "$campaign/flight.in" input/goce-flight/flight-two-orbits-50.in
cp test_output/srcOrbiter/goce-two-orbits-50-20261216/build.json "$campaign/"
```

For the two-day grid, run `"$study/goce_interval.py" "$campaign" --points 50 --combined` with the same study Python environment and compare the prepared deck against `input/goce-flight/flight-50.in`.

To build AMPS locally, use the `goce-flight` application with the case directory as its model-data path. Record the new executable's absolute path, SHA-256, source commit, compiler and MPI version in `build.json` before launching a fresh campaign. [GOCE build input](../input/goce-flight.conf)

```bash
./Config.pl -application=goce-flight -spice-path=nospice -spice-kernels=nospice \
  -model-data-path=. -amps-test=on -openmp=off
make share_lib
make -j8 amps LINK_SWMF_SHARED_LIB=on
```

## Run and compare

The launcher copies `goce.bdf` into each case directory, selects the case with `-case`, and uses six MPI ranks per case. The command below runs up to three cases at once. Rerun the same command to resume from completed, audited cases. The final force sample covers 1,000 iterations.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/python3 -B \
  "$study/run_goce_interval.py" "$campaign" --build "$campaign/build.json" --jobs 3 --dynamic
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  "$study/plot_goce_interval.py" "$campaign"
```

The comparison reads the EGG along-track acceleration in `epochs.csv` and the audited AMPS results in each case's `metrics.json`, derived from `PT/plots/force.json`. It writes `comparison.csv`, `summary.csv`, and the time-series, agreement, and relative-error figures. [Completed two-orbit comparison](../test_output/srcOrbiter/goce-two-orbits-50-20261216/README.md)

## Comparison data

Read the native ESA products from `/data/vtenishe/goce/raw/esa-flight-20131028-30/`. Use `EGG_CCD_1i` common-mode acceleration from `EGG_NOM_1B` and its `EGG_GIM_1i` and `EGG_IAQ_1i` attitude records. Use `SST_PRD_2` positions and velocities and `SST_PRM_2` Earth rotation from the `SST_PSO_2_` archives. Preparation checks archive hashes and brackets each UTC epoch with native records. It projects the EGG estimates from X pairs 1–4 and 3–6 along the same inertial flight direction as AMPS. EGG Level 1b retains instrument bias and non-drag acceleration. [Archive manifest](../test_output/srcOrbiter/goce-interval-acquisition-20261215/goce-flight-archive-list.csv)

The inflow uses NRLMSIS 2.1 from `/data/vtenishe/nrlmsis/build/` with GFZ solar and geomagnetic indices in `/data/vtenishe/goce/raw/gfz-indices/`. Preparation cross-checks the native Earth rotation with `/data/vtenishe/groops/raw/data/earthRotation/EOP_20C04_IAU2000.txt`. [Development and verification details](STATUS.md)
==========================================================================================
