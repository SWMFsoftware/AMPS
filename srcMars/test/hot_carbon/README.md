# Mars Hot C regression

These cases capture the stand-alone Hot C handoff for comparison with the
merged `srcMars` application. Each build tracks neutral C and selects one
handoff source reaction. The case manifest pins the atmosphere and frequency
tables by SHA-256. The same production volume injection, mover, collision
callbacks and particle statistics run for all cases.

| Case | Hot C source | Production and collision atmosphere | Frequency input |
| --- | --- | --- | --- |
| `pdco` | CO photodissociation | AEQMIN | `PDCO_freq.h` |
| `pdco2` | CO₂ photodissociation | AEQMAX | `PDCO2_freq.h` |
| `pico` | CO dissociative photoionization | AEQMIN | `CO_PI_freq.h` |
| `copdr` | CO⁺ dissociative recombination | PERMIN | In-source Rosen coefficient and recoil branches |
| `eidco2-permax-1561a` | CO₂ electron-impact dissociation | PERMAX | Named 1561 Å header and implementation |
| `eidco2-permax-1657a` | CO₂ electron-impact dissociation | PERMAX | Named 1657 Å header and implementation |

In the merged `srcMars` these inputs are runtime tables of the Hot C model
library (`srcMars/README.md`, §6), selected by `mars-hot-carbon.in`: the
spectra `PDCO-EQUMIN`, `PDCO2-EQUMAX`, `CO_PI-EQUMIN`,
`EIDCO2-PERMAX-1561A` and `EIDCO2-PERMAX-1657A`, and the collision tables
`C-O-BopGacesa` and `C-CO2-Gacesa`. The original headers are read only by
the stand-alone handoff runner below and by gate T1.

PDCO₂ also reads the legacy Hot O PERMAX2 atmosphere for its startup
diagnostic. The regression preserves that input separately and reads its
declared SZA/altitude and CO₂ columns. The two EID builds explicitly map
different named files to `freq_data.h` and `freq_data.cpp`. The handoff also
contains other seasonal and wavelength tables. Its active EID application
loads the PERMAX atmosphere, and these two PERMAX channels were selected
for the pre-merge regression.

The handoff implements PDCO, PDCO₂, PICO and EID in separate source
directories that reuse the compile-time constant
`_HotCarbon_Source_Reaction__Photodissociation_CO_`. The application
directory and its active table together identify the reaction. COpDR uses
the dissociative-recombination constant.

## Test contract

The setup follows the Hot O 100-step nightly test with repeatable execution,
pure MPI, and separate references for each rank count. Species-local time
steps and C statistical weights come from the production setup. Ambient O,
CO₂, N₂ and CO exercise the handoff collision dispatch and tabulated C–O and
C–CO₂ scattering. The carbon regression sets a Mars radius of **3,388.25 km**
for the surface and atmosphere in each isolated build, including PDCO₂'s
separate diagnostic. The deck configures the radius in metres and the compiled
reader check verifies it. The existing oxygen regression uses 3,396 km.
A simultaneous O+C run needs an explicit mapping from each atmospheric
altitude datum to its common physical surface. The runs use the handoff's
source formulas, spectral values and native gridded model inputs. The file
headers declare number density in m⁻³, temperature in K and wind in m/s.
Inside the tabulated atmosphere the handoff sets all three interpolation
fractions to zero and selects the lower grid point. Above the grid it uses
the configured vertical extrapolation for each field. The COpDR and PERMAX
EID logs contain the handoff's negative scale-height warning. In its
positive-scale-height mode the reader searches lower layers for a density
that is constant or decreases with height before extrapolating. These choices
are part of the baseline and need physical review for the merged model.

The end-of-run diagnostic is
`PIC::RunTimeSystemState::GetMeanParticleMicroscopicParameters`. It reports statistical-weighted mean
speed and three Cartesian velocity components in m/s. The check requires
100 completed steps, the expected MPI rank files, a positive finite
theoretical C injection rate in s⁻¹, and one finite C statistics row with
positive speed. The comparison covers the absolute C injection rate and the
four velocity statistics at their native printed precision. It also compares
the photon spectra or the EID frequency profile from 0 to 1,000 km across
18 solar zenith angles, as applicable. Three fixed locations in PDCO₂'s
135 km startup map independently exercise its PERMAX2 input. All comparisons
use the shared `DiffNum.pl` defaults (absolute tolerance
`1e-30`, relative tolerance `1e-12`, text comparison enabled). A reference
comparison passes when the diff is empty. A mismatch fails and leaves the
diff. Build, launch, missing-input and invalid-output errors exit nonzero.

AMPS uses a seed of `1 + MPI rank`. For EID, the staged regression build
also draws spectral samples from that seeded AMPS stream. Separate fresh runs
are required to confirm a reference at each MPI rank count. Agreement tests
compatibility with the pre-merge implementation. Physical validation needs
independent source, transport and observation comparisons.

The handoff allows source-integration orders 1, 2, 4, 8, 16, 32 and 64.
Hot O uses orders through 8. This integration runs before the first particle
step. With the shipped limit, COpDR spent over 110 minutes in initialization
on passion under concurrent load. Those four runs were cancelled before a
reference was produced.

## Running

Use a checkout with the AMPS `share` and `util` repositories, GNU compilers,
Open MPI and the extracted `HotC_handoff`. The six `Mars-HotC-<case>`
entries in `MakefileTest/Table` use the Hot O host and compiler selection
(passion/GNU) and the standard run-directory stage. They build the merged
`srcMars` from `input/test/mars-hot-carbon.conf` and run with
`mars-hot-carbon.in -case NAME`; nothing is staged before the build. The
Hot C tables must be present under `data/input/Mars/MGITM_HotC/tables`,
written once from the authorized extraction with
`python3 -B srcMars/C/tools/import_hotc_handoff.py HotC_handoff data/input/Mars/MGITM_HotC/tables`. Tables stored as `*.tbl.gz` are unpacked in place by the nightly entries; elsewhere run `gunzip -k data/input/Mars/MGITM_HotC/tables/*.tbl.gz` first. Provide the
frozen reference products under `output/test_Mars-HotC/<case>/` (the
data checkout's `output` directory, beside `test_Mars-HotO`) for the
numerical comparisons.

```sh
make test_Mars-HotC-pdco TESTCOMPILEJOBS=8
```

PDCO, PDCO₂, PICO and EIDCO₂ 1657 Å use four ranks. Set `TESTMPIRUN4`
to supply a site-specific four-rank launcher. EIDCO₂ 1561 Å uses `MPIRUN`
and has four- and eight-rank references. COpDR uses one rank through
`TESTMPIRUN1` and exits after verifying the selected input and atmosphere.
It has no frozen particle reference. The PDCO₂ entry enables the PERMAX2
map in its run-local deck copy so the checker can read the frozen probes.

The Table check stage uses `DiffNum.pl` directly, like its neighboring
entries, and appends three comparisons to `test_Mars-HotC-<case>.diff`:

| Run output | Frozen reference |
|---|---|
| `PT/plots/test_Mars.dat` | `output/test_Mars-HotC/<case>/test_Mars.ref_np<N>` |
| `production.dat`, the `Total theoretical injection rate of hot C:` value from `run.log` | `output/test_Mars-HotC/<case>/production.ref_np<N>` |
| `PDfrequency.profile.dat` (PDCO, PICO) or `total_freq_0_1000km_all_sza.dat` (EID) | `output/test_Mars-HotC/<case>/source-profile.ref` |

`N` is the number of `PT/thread*` rank logs. For PDCO₂ the check first
writes `source-profile.dat`: its photon profile followed by lines 1, 3,
45153 and 90002 of `interpolation.dat`. Those are the map header and the
first-layer grid points (0,0), (150,150) and (299,299). The run uses
`startup_maps = first-layer`, which writes only that layer (90,002 lines
instead of 45 million). Each
`production.ref_np<N>` holds the `theoretical_injection_s_1` value recorded
for that rank count in the case's `reference.json`. They were written on
2026-12-11 and match the `run.log` text of every passing merged replay.
The Table uses no Python; the runner below keeps its own Python check.

## Library checks

Two stand-alone gates cover the runtime tables and their selection:

```sh
# T1: each of the 36 tables equals, bit for bit, the array compiled from the
# original handoff header (SKIPPED without the handoff).
python3 -B srcMars/test/hot_carbon/check_tables.py HotC_handoff \
    data/input/Mars/MGITM_HotC/tables test_output/srcMars/<campaign>/t1
# T3: --check-input accepts library selections without references (another
# season or channel, an inline spectrum, an absent unused table) and rejects
# 16 malformed inputs with a located message.
python3 -B srcMars/test/hot_carbon/check_library_inputs.py ./amps test_output/srcMars/<campaign>/t3
```

To run the original stand-alone case in a fresh directory, use the
isolated target:

```sh
make test_Mars-Hot-Carbon-pdco HOTC_RANKS=4
```

To retain a named build and reuse its executable across MPI layouts:

```sh
runner=srcMars/test/hot_carbon/run_regression.py
out=test_output/srcMars/hot-carbon-replay
python3 "$runner" build pdco "$out/pdco/build" --jobs 8
python3 "$runner" run "$out/pdco/build" "$out/pdco/np4" --ranks 4
python3 "$runner" check pdco "$out/pdco/np4" --ranks 4
```

Use the case names in the table to select the other cases. Use a new output
directory for each independent run. The PDCO₂ build accepts
`--permax2-gzip /path/to/MGITM_PERMAX2.dat.gz` when the standard AMPS model
data path is unavailable. `--handoff /path/to/HotC_handoff` selects an
alternate extraction of the same inputs.

The build stages an isolated checkout, applies the adapter before invoking
`Config.pl`, and preserves the deck, source and input hashes, build logs and
executable identity. A linked reader check compares the longitude, latitude,
altitude and CO₂ density for every row of each case's native atmosphere.
The adapter updates the handoff's mesh and cell-offset
APIs, removes the invalid tracked-species write for temporary background
particles, and fixes the M-GITM longitude-header position. The raw handoff
files can be used to reproduce the starting point.

For a prebuilt merged executable, use the direct regression runner to
compare a case against its stand-alone reference:

```sh
python3 -B srcMars/test/run_merged_regression.py pdco /path/to/amps \
    test_output/srcMars/merged-pdco --ranks 4
```

The `check` subcommand also accepts an existing production run directory with
`run.log`, `PT/thread=<rank>.log`, `PT/plots/test_Mars.dat` and the case's source
diagnostics (`PDfrequency.profile.dat`, `total_freq_0_1000km_all_sza.dat`
or, for the additional PDCO₂ diagnostic, `interpolation.dat`).
