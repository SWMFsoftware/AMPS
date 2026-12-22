# TU Delft GOCE spacecraft benchmark

On 22 December 2026 the TU Delft archive was reachable through the directory links under `http://thermosphere.tudelft.nl/data/`. The repository reorganized the files under `version_01` and `version_02`. The older HTTPS acquisition URL in the study plan did not serve the ZIP. The three original ZIPs and both repository readmes are now under `/data/vtenishe/goce/raw/aerodynamics-tudelft/`. The archives include the original CC BY-NC-SA 4.0 license and attribution to Günther March and TU Delft.

| Archive | Published path below `/data/` | SHA-256 |
|---|---|---|
| `GOCE_energy_accommodation_082_2019.zip` | [version_01/Satellite_Aerodynamic_Models](http://thermosphere.tudelft.nl/data/version_01/Satellite_Aerodynamic_Models/) | `ae6599143b59f1fab80868cefc8286b3727b57c60b59c36445fd02f9e0f390e2` |
| `GOCE_geometry_version_01.zip` | [version_01/Satellite_Geometry_Models/GOCE_2019.zip](http://thermosphere.tudelft.nl/data/version_01/Satellite_Geometry_Models/GOCE_2019.zip) | `64464de6cfda7537f7f3d4b3cca547aea663dbfc6cfbef6c9c578f356a5c8b1e` |
| `GOCE_geometry_version_02.zip` | [version_02/Satellite_Geometry_Models/GOCE_2019.zip](http://thermosphere.tudelft.nl/data/version_02/Satellite_Geometry_Models/GOCE_2019.zip) | `47a6a03e0a2ab23f472f606b77b12a651f6134969ec3caaaf86e304135f21b27` |

Both geometry ZIPs contain the same `GOCE_sag50.stl` bytes. The ASCII CATIA mesh has 2,480 facets, 1,242 distinct vertices and 3,720 edges with two incident faces each. The winding on each shared edge is consistent. Its bounding box spans 5,312.5 × 2,100 × 2,436 in the native coordinate values. This audit identifies the downloadable geometry and checks its local topology. It does not test self-intersections, resolve the mesh-to-table transform, or establish what discretization was loaded by SPARTA.

## Force table and planned sample

The table `GOCE_082_March_Et_Al_2019.txt` contains 19,404 rows. The speed ratio S runs from 0.5 to 14 in steps of 0.5. The angle of attack α runs from −10° to 10° and sideslip β from −16° to 16°, both in one-degree steps. Each row supplies signed body-axis coefficients Cₓ, Cᵧ and C𝓏. The archive contains no per-row uncertainty, numerical setup or seed records. The papers define S as the relative speed divided by the most probable thermal speed and use a fixed 1 m² reference area. To compare coefficients, divide the AMPS body force components by half the gas density times the squared relative speed times this reference area. Map the resulting components into the published body frame. [March et al. 2019, geometry and aerodynamic modeling](https://doi.org/10.1016/j.asr.2018.07.009) · [March et al. 2019, GOCE GSI](https://doi.org/10.1016/j.asr.2019.06.023) · [March et al. 2021, Eqs. 1–6](https://doi.org/10.1051/swsc/2021035).

The audit extracts 45 existing nodes with speed ratios 2, 7 and 12, angles of attack −10°, −5°, 0°, 5° and 10°, and sideslips −16°, 0° and 16°. These coordinates cover center and edge angles at each speed ratio and were selected before any comparison with AMPS.

## Inputs still required for a matched AMPS comparison

March et al. give nominal conditions of atomic O, a gas temperature of 1,000 K and a wall temperature of 400 K. The methods also describe changing gas conditions to span the speed ratios, applying diffuse reflection at an effective temperature derived from the incident speed, and deriving some accommodation settings from a fit to simulations. The dimensionless speed ratio and the energy accommodation coefficient of 0.82 leave the wall-to-gas temperature ratio underdetermined. AMPS DRIA sets the reflected temperature from each incident particle’s speed. A table generated at one effective temperature per input condition requires the corresponding AMPS diffuse setting. [March et al. 2021, §2.1](https://doi.org/10.1051/swsc/2021035).

Mehta et al. describe the TU Delft lookup grid as a spline interpolation of SPARTA output to one-degree spacing. Use the archived rows as lookup values and recover the simulation grid before treating a residual as a difference between two direct solver runs. The nominal conditions documented for the plate and box controls in the dissertation are given for a speed ratio of 7. The descriptions of the GOCE coefficient generation in chapters 2 and 4 do not provide per-row input decks. [Mehta et al. 2023, §2.2.2](https://doi.org/10.1016/j.asr.2022.05.064) · [March 2020 dissertation, §§2.4.1 and 4.3](https://doi.org/10.4233/uuid:862e11b6-4018-4f63-8332-8f88066b0c5c).

Confirm the exact archived table generation method, including which nodes were computed directly, the species and gas temperature and speed at each selected speed ratio, the effective diffuse temperature, angle-to-inflow signs, and the simulation mesh scale and axes. Recover the published uncertainty or report its absence when interpreting differences. Until these inputs are established, the matched spacecraft force comparison is **SKIPPED**.

## Reproduction

Run from the AMPS root. This checks each ZIP CRC, hashes the archived sources, verifies the complete coefficient grid, checks STL topology and extracts the same 45 table rows without interpolation or transformation.

```bash
audit_dir=$(mktemp -d test_output/srcOrbiter/goce-sparta-reference-XXXXXXXX)
python3 -B srcOrbiter/tool/audit_goce_sparta_reference.py \
  /data/vtenishe/goce/raw/aerodynamics-tudelft > "$audit_dir/reference-audit.json"
```
