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
(passion/GNU), the standard run-directory stage and the configured MPI launcher.
The build stage preserves the private case sources and forcing under
`test_output/srcMars`. Set `HOTC_HANDOFF` if the extraction is outside the
checkout. From a dedicated, normally configured AMPS checkout:

```sh
make test_Mars-HotC-pdco TESTCOMPILEJOBS=8 'MPIRUN=mpirun -np 4'
```

For an isolated replay in a fresh run directory:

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

After the merge, build each C-only case using `srcMars` with the same inputs,
numerical settings and rank layout. Supply that executable to the Table
entry, or use the isolated target for a fresh run under `test_output/srcMars`.
For example, either command compares a merged PDCO candidate against the
stand-alone PDCO reference.

```sh
make test_Mars-HotC-pdco HOTC_EXE=/path/to/pdco/amps 'MPIRUN=mpirun -np 4'
make test_Mars-Hot-Carbon-pdco HOTC_EXE=/path/to/pdco/amps HOTC_RANKS=4
```

Substitute any case name from the table in the target suffix. The
`check` subcommand also accepts an existing production run directory with
`run.log`, `PT/thread=<rank>.log`, `PT/plots/test_Mars.dat` and the case's source
diagnostics (`PDfrequency.profile.dat`, `total_freq_0_1000km_all_sza.dat`
or, for the additional PDCO₂ diagnostic, `interpolation.dat`).
