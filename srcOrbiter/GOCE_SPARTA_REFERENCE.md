# TU Delft GOCE spacecraft benchmark

On 22 December 2026 the TU Delft archive was reachable through the directory links under `http://thermosphere.tudelft.nl/data/`. The repository reorganized the files under `version_01` and `version_02`. The older HTTPS acquisition URL in the study plan did not serve the ZIP. The three original ZIPs and both repository readmes are now under `/data/vtenishe/goce/raw/aerodynamics-tudelft/`. The archives include the original CC BY-NC-SA 4.0 license and attribution to Günther March and TU Delft.

| Archive | Published path below `/data/` | SHA-256 |
|---|---|---|
| `GOCE_energy_accommodation_082_2019.zip` | [version_01/Satellite_Aerodynamic_Models](http://thermosphere.tudelft.nl/data/version_01/Satellite_Aerodynamic_Models/) | `ae6599143b59f1fab80868cefc8286b3727b57c60b59c36445fd02f9e0f390e2` |
| `GOCE_geometry_version_01.zip` | [version_01/Satellite_Geometry_Models/GOCE_2019.zip](http://thermosphere.tudelft.nl/data/version_01/Satellite_Geometry_Models/GOCE_2019.zip) | `64464de6cfda7537f7f3d4b3cca547aea663dbfc6cfbef6c9c578f356a5c8b1e` |
| `GOCE_geometry_version_02.zip` | [version_02/Satellite_Geometry_Models/GOCE_2019.zip](http://thermosphere.tudelft.nl/data/version_02/Satellite_Geometry_Models/GOCE_2019.zip) | `47a6a03e0a2ab23f472f606b77b12a651f6134969ec3caaaf86e304135f21b27` |

Both geometry ZIPs contain the same `GOCE_sag50.stl` bytes. Their member SHA-256 is `8c0982b50c694913ef66ae596665ea1e3a15f5eec8e96510679d7530f723c68f`. The ASCII CATIA mesh has 2,480 facets, 1,242 distinct vertices and 3,720 edges with two incident faces each. Its bounding box spans 5,312.5 × 2,100 × 2,436 in native coordinate values.

## Exact mesh audit

Round 1 checked vertex links and winding, intersected the released facets
and wrote a native-coordinate BDF diagnostic. The archive is one connected
oriented shell combinatorially, with Euler characteristic 2, no
winding conflicts and signed volume of positive sign. Its triangles do
not form an embedded surface. The exact intersection test identified
**26 nonconforming triangle pairs** among 26,238 overlapping bounding
boxes. A second check solved for possible shared points using both
triangles' barycentric coordinates and found a witness beyond the
indexed common boundary in every flagged pair. It included coplanar
area overlaps and noncoplanar crossings. The affected 1-based facet
records are listed in the audit.
[Mesh audit](../test_output/srcOrbiter/goce-sparta-mesh-20261222-yMNvVIhr/geometry/mesh-audit.json)
· [Independent witnesses](../test_output/srcOrbiter/goce-sparta-mesh-20261222-yMNvVIhr/intersection-readback.log).

The converter reuses the release STL parser with exact decimal
coordinates. It welds only exact duplicate vertices, preserves the
original winding and ordering, and writes the supported AMPS free-field
`GRID*`/`CTRIA3` format. A reader/writer linked against the AMPS mesh
library recovered all coordinates at binary64 precision and all
face records. The native BDF retains the intersections. Its single
PID is a placeholder and the file is for geometry diagnosis. The
converter declines SI output for a geometrically invalid shell. For
valid input it requires a scale, signed body axes, origin and a
reference for the transform. No repair, retessellation or rerun of the
SPARTA aerodynamics was applied.
[Converter](tool/convert_goce_sparta_mesh.py)
· [AMPS native readback](../test_output/srcOrbiter/goce-sparta-mesh-20261222-yMNvVIhr/native-roundtrip.log).

### Scale and axes evidence

The spacecraft CDR drawing specifies a transverse span of 2,436 mm and
longitudinal extent close to 5.31 m, consistent with millimetres in the STL.
The published projection table provides a second scale and axis check.
Using $10^{-3}$ m per STL unit for this dimensional comparison gives the
following silhouettes. The GEOS polygon union counts overlaps once. The
axis projections support the unsigned X/Y/Z correspondence, and the
silhouette areas cannot distinguish the positive and negative axis ends.
The AMPS production raster at 4,000 and 8,000 pixels reproduced the
native GEOS areas along these axes and the native diagonal with maximum
relative differences of 0.01084% and 0.01580%, respectively. These
numerical differences are smaller than the differences between the
released mesh and the tabulated projected areas.
[GOCE System CDR, Fig. 3.3-3](https://ukseds.org/wp-content/uploads/2017/02/GOCE_System_Critical_Design_Review.pdf#page=14)
· [March 2020 dissertation, Table 2.3, GOCE model 11](https://doi.org/10.4233/uuid:862e11b6-4018-4f63-8332-8f88066b0c5c)
· [Raster verification](../test_output/srcOrbiter/goce-sparta-mesh-20261222-yMNvVIhr/production-projection.log).

| Axis | Released STL silhouette, m² | Published SPARTA geometry, m² | STL relative difference |
|---|---:|---:|---:|
| X | 1.028183 | 1.038 | −0.946% |
| Y | 10.780905 | 10.738 | +0.400% |
| Z | 5.772994 | 5.759 | +0.243% |

The dissertation defines the nominal X, Y and Z directions as along
track, cross track and nadir. The GOCE Theme 3 ATBD gives an
inverse-wind convention and a separate ANGARA geometry mapping.
The ANGARA mapping has no established connection to this STL or the
2019 SPARTA table. The signed STL-to-force mapping is still open.
[GOCE Theme 3 ATBD, §4.1.3](/data/vtenishe/goce/raw/documentation/GOCE-theme-3-atbd.pdf).

## Force table and planned sample

The table `GOCE_082_March_Et_Al_2019.txt` contains 19,404 rows. The speed ratio S runs from 0.5 to 14 in steps of 0.5. The angle of attack α runs from −10° to 10° and sideslip β from −16° to 16°, both in one-degree steps. Each row supplies signed body-axis coefficients Cₓ, Cᵧ and C𝓏. The archive contains no per-row uncertainty, numerical setup or seed records. The papers define S as the relative speed divided by the most probable thermal speed and use a fixed 1 m² reference area. To compare coefficients, divide the AMPS body force components by half the gas density times the squared relative speed times this reference area. Map the resulting components into the published body frame. [March et al. 2019, geometry and aerodynamic modeling](https://doi.org/10.1016/j.asr.2018.07.009) · [March et al. 2019, GOCE GSI](https://doi.org/10.1016/j.asr.2019.06.023) · [March et al. 2021, Eqs. 1–6](https://doi.org/10.1051/swsc/2021035).

The audit extracts 45 existing nodes with speed ratios 2, 7 and 12, angles of attack −10°, −5°, 0°, 5° and 10°, and sideslips −16°, 0° and 16°. These coordinates cover center and edge angles at each speed ratio and were selected before any comparison with AMPS.

## Inputs still required for a matched AMPS comparison

March et al. give nominal conditions of atomic O, a gas temperature of 1,000 K and a wall temperature of 400 K. The methods also describe changing gas conditions to span the speed ratios, applying diffuse reflection at an effective temperature derived from the incident speed, and deriving some accommodation settings from a fit to simulations. The dimensionless speed ratio and the energy accommodation coefficient of 0.82 leave the wall-to-gas temperature ratio underdetermined. AMPS DRIA sets the reflected temperature from each incident particle’s speed. A table generated at one effective temperature per input condition requires the corresponding AMPS diffuse setting. [March et al. 2021, §2.1](https://doi.org/10.1051/swsc/2021035).

Mehta et al. describe the TU Delft lookup grid as a spline interpolation of SPARTA output to one-degree spacing. Use the archived rows as lookup values and recover the simulation grid before treating a residual as a difference between two direct solver runs. The nominal conditions documented for the plate and box controls in the dissertation are given for a speed ratio of 7. The descriptions of the GOCE coefficient generation in chapters 2 and 4 do not provide per-row input decks. [Mehta et al. 2023, §2.2.2](https://doi.org/10.1016/j.asr.2022.05.064) · [March 2020 dissertation, §§2.4.1 and 4.3](https://doi.org/10.4233/uuid:862e11b6-4018-4f63-8332-8f88066b0c5c).

The 2019 GOCE-accommodation study fixes the physical wall temperature at
400 K and uses NRLMSISE-00 to compute incoming gas temperature and
molecular mass for the speed ratio used in flight processing. These
statements give no row-level simulation conditions. Its 2021 follow-up
uses $T_{k,i}=mU^2/(3k_B)$ and
$T_{k,r}=(1-\alpha_E)T_{k,i}+\alpha_E T_w$ as the input temperature
for the diffuse SPARTA model. It documents direct training
accommodations of 0.60, 0.80, 0.93 and 1.00 plus fitting for other
values. Those training settings are specific to the 2021 study and
their relevance to the 0.82 archive is unconfirmed.
[March et al. 2019, §3](https://doi.org/10.1016/j.asr.2019.06.023)
· [March et al. 2021, §2.1, Eqs. 2–4](https://pure.tudelft.nl/ws/files/101926392/swsc210025.pdf#page=4).

### Inputs to request for the archived 0.82 file

Identify the reference as `GOCE_082_March_Et_Al_2019.txt` from
`GOCE_energy_accommodation_082_2019.zip`, SHA-256
`ae6599143b59f1fab80868cefc8286b3727b57c60b59c36445fd02f9e0f390e2`.
Request the following author inputs for that exact table.

- The SPARTA surface file used, its checksum and the CATIA-to-SPARTA
  export and repair commands. Ask whether the 26 facet intersections in
  `GOCE_sag50.stl` appear in the simulation input, and obtain the
  solver's unit scale, origin and signed body-axis transform.
- The signed bulk gas vector in the simulation coordinates for nominal
  incidence and at least one nonzero pure attack and pure sideslip
  case, plus the transformation and rotation order for combined
  angles. Request the signed force output components and their mapping
  to `CX CY CZ` in the archive.
- Native simulation nodes and raw component results. Ask which speed,
  angle and accommodation coordinates were simulated directly, which
  were interpolated or fitted, and for the interpolation/fitting
  program and boundary conditions convention.
- The SPARTA input decks, version, species and masses, number densities
  and inflow speed and kinetic temperature for selected direct nodes.
  Request the exact diffuse collision command and temperature for each
  case and confirmation of whether the 0.82 law was directly imposed.
- The particle and grid settings, gas collision mode, time step,
  startup and averaging intervals, seeds and run-to-run uncertainty
  or raw time series. These inputs define the uncertainty of a solver
  comparison.

The archived coefficients remain usable as documented lookup values.
The matched spacecraft force comparison is **SKIPPED** pending the
original surface and setup.
The Round 3 [controlled slab benchmark](GOCE_SPARTA_CONTROL.md) compares
linked AMPS and SPARTA on the same known collisionless verification
case without using the GOCE geometry or lookup values.

## Matched direct-node input generator

`prepare_goce_sparta_benchmark.py` checks the original table digest,
the supplied metre BDF and its geometry, and the referenced direct
conditions before writing any decks. It runs the closed-shell,
orientation and exact triangle intersection gates again on the
supplied BDF. It neither substitutes a proxy mesh nor fits an input to a
published force coefficient. The released self-intersecting mesh
remains outside this workflow.

Supply a JSON contract with the following fields.

| Scope | Required fields |
|---|---|
| Document | `table_sha256` for the TXT member, `reference_area_m2` fixed at 1, `coordinate_source`, and a proper orthogonal `table_to_mesh_rotation` matrix. Its rows express the mesh components of the known table-frame basis. |
| `geometry` | `coordinate_unit` set to `m`, `bdf_sha256`, `table_origin_in_mesh_m`, `source`, and `matching_evidence` connecting the supplied mesh to the SPARTA simulation surface. A geometrically valid proxy contributes no matching evidence. |
| `numerics` | `mpi_ranks`, `iterations`, `initial_sample_length`, `reference_injection_count`, `particle_buffer_length`, `low_domain_extent_fractions`, `high_domain_extent_fractions`, and `source`. The domain fractions multiply the body bounding-box span separately along each axis in the AMPS runtime. |
| Each entry in `nodes` | `table_node` as `[S, alpha_deg, beta_deg]`, `reference_kind` equal to `direct_simulation`, `direct_node_evidence`, `inflow_evidence` and `wall_evidence`. Supply the gas-minus-spacecraft bulk velocity as `gas_minus_spacecraft_table_m_s` in the same table frame. |
| Node gas and wall | `gas_temperature_k`, `speed_ratio_mass_kg`, `speed_ratio_abs_tolerance` with `speed_ratio_tolerance_evidence`, a `species` object keyed by AMPS name with `mass_kg` and `number_density_m-3` values, `gas_gas_collisions` set to false, `wall_model` equal to `diffuse`, `physical_wall_temperature_k`, and `diffuse_emission_temperature_k` from the verified SPARTA input. The compiled names and masses are common to all nodes. |
| Node sampling | `characteristic_speed_m_s`, a base `seed` with disjoint MPI rank intervals, and `coefficient_uncertainty`. Set the uncertainty object's `kind` to `standard_error` with `body_standard_errors` or to `unavailable`. Supply the `source` in both cases. |

The generator resolves each known gas velocity into mesh coordinates and
checks that its magnitude, gas temperature and reference mass reproduce
the declared speed ratio within the documented tolerance. The signed
rotation for the computed force is the transpose of the table-to-mesh
mapping. Divide those rotated force components by the stated dynamic
pressure times 1 m². The independently calculated AMPS silhouette
serves geometry diagnostics and does not replace the table's fixed area.

The output contains an individual fixed-flow schema-2 `.in` file per
condition, the matching source configuration, the compiled species
definitions, the supplied metre BDF and hashes in `manifest.json`.
Each deck has one wall named `benchmark`. This keeps each sourced
inflow tied to its corresponding effective diffuse temperature.

To build after receiving those inputs, use an isolated checkout with
normal AMPS dependencies and place the two generated compile inputs
under its `input/` directory. `Config.pl -application` copies both
files to the checkout root, where `ampsConfig.pl` resolves
`#include species.input` from the working directory.

```bash
python3 -B srcOrbiter/tool/prepare_goce_sparta_benchmark.py \
  "$original_table_zip" "$validated_sparta_mesh_bdf" "$direct_node_contract" "$prepared"

cd "$isolated_checkout"
cp "$prepared/goce-sparta-benchmark.conf" input/goce-sparta-benchmark.conf
cp "$prepared/species.input" input/species.input
./Config.pl -application=goce-sparta-benchmark -spice-path=nospice -spice-kernels=nospice \
  -amps-test=on -model-data-path=. -openmp=off
make share_lib
make -j8 amps LINK_SWMF_SHARED_LIB=on
amps="$(pwd)/amps"
cd "$fresh_case_directory"
cp "$prepared/goce-sparta-metres.bdf" .
cp "$prepared/direct-001.in" .
mpiexec -n "$contract_ranks" "$amps" -i direct-001.in --check-all
mpiexec -n "$contract_ranks" "$amps" -i direct-001.in -wall benchmark --check-input
```

Round 2 passed six synthetic generator tests covering the signed
transform, effective emission temperature, domain fractions, seed
collisions, invalid geometry and lookup rejection. A generated synthetic
seven-species deck passed linked `--check-all` and `--check-input` with
one MPI rank using the projection-aware Phase 2 binary. An older
convergence binary rejected its projection block. A separate isolated
`Config.pl` and `ampsConfig.pl -no-compile` test verified the emitted
configuration and include file with a synthetic one-species input.
The generated source contains the intended species mass, geometry
basename and dimensionless domain fractions. The preprocessor and
runtime tests produce no spacecraft force. A new qualified build
depends on an authoritative direct-node contract and geometry.
[Fixture test log](../test_output/srcOrbiter/goce-phase3b-round2-AnNbrYcU/generator-tests.log)
· [Linked runtime preflight](../test_output/srcOrbiter/goce-phase3b-round2-AnNbrYcU/linked-parser-fixture/check-input-projection-build.log)
· [Isolated preprocessing log](../test_output/srcOrbiter/goce-phase3b-round2-AnNbrYcU/preprocessor-configured.log)
· [Generator](tool/prepare_goce_sparta_benchmark.py).

## Reproduction

Run from the AMPS root. This checks each ZIP CRC, hashes the archived sources, verifies the complete coefficient grid, checks STL topology and extracts the same 45 table rows without interpolation or transformation.

```bash
audit_dir=$(mktemp -d test_output/srcOrbiter/goce-sparta-reference-XXXXXXXX)
python3 -B srcOrbiter/tool/audit_goce_sparta_reference.py \
  /data/vtenishe/goce/raw/aerodynamics-tudelft > "$audit_dir/reference-audit.json"
```

Run the exact mesh audit with Python, NumPy and the GEOS C library.
The current release gives exit code 1 after writing the diagnostic BDF
and the audit. The test uses exact predicates for geometric
intersection and takes polygon unions for the four projections.

```bash
archive=/data/vtenishe/goce/raw/aerodynamics-tudelft/GOCE_geometry_version_02.zip
python3 -B srcOrbiter/tool/convert_goce_sparta_mesh.py "$archive" "$audit_dir/geometry"
python3 -B -m unittest discover -s srcOrbiter/test -p test_convert_goce_sparta_mesh.py -v
```
