# AMPS Orbiter manual

`srcOrbiter` computes gas forces on a stationary triangulated spacecraft in a prescribed flow. The gas velocity is relative to the spacecraft and expressed in the mesh axes. Each runtime selection represents one fixed set of conditions. An orbital study prepares a series of such selections from external orbit, attitude and atmosphere data, then rotates and projects the calculated forces for comparison with measurements.

- [Build and run a GOCE example](#build-and-run-a-goce-example)
- [Geometry and computational mesh](#geometry-and-computational-mesh)
- [Specify inflow and runtime cases](#specify-inflow-and-runtime-cases)
- [Set wall laws and material properties](#set-wall-laws-and-material-properties)
- [Projected area, force and drag coefficient](#projected-area-force-and-drag-coefficient)
- [Read and visualize outputs](#read-and-visualize-outputs)
- [Run an orbital comparison](#run-an-orbital-comparison)
- [Verification and troubleshooting](#verification-and-troubleshooting)

## Build and run a GOCE example

The commands below use Bash from the AMPS repository root. Use a configured AMPS installation with the SWMF `share` and `util` components, a C++17-capable AMPS toolchain, Fortran and a matching MPI compiler and launcher. Use a separate checkout or build directory for simultaneous builds because `Config.pl` and `make` change generated configuration and sources. Use one working directory per solver invocation, including repeats. The paths below assume that the build configuration uses `PT/plots` for output.

| Input or setting | When it is read | What to put there |
| --- | --- | --- |
| `input/goce-flight.conf` or a derived application file | Configuration and build | Species list, geometry name and format, metre scale, cut-cell mover, domain offsets, reference injection count, sampling, output options and collision settings |
| `input/species.input` | Configuration and build | Shared species names and molecular properties, including masses in kg |
| `flight.in` or another runtime `.in` | Solver startup via `-i` | Relative flow vector, gas temperature, all compiled species densities, characteristic speed, requested iterations, wall parameters and case selection |
| BDF or CEA file | Solver startup | Triangulated exterior geometry in the stated units and axes |
| Material map CSV | Offline preparation | Assignment of engineering element IDs to AMPS attributes for a derived BDF |
| Orbit, attitude, atmosphere and acceleration records | External preparation and analysis | Time, frames, flow conditions, spacecraft mass and observations |

### Build the snapshot solver

Use [the GOCE build configuration](../input/goce-flight.conf) as the template. A custom build can use a separately named `.conf` under `input/` and the matching `-application` name. An `.input` with the same application name takes precedence. Keep the configuration blocks and generated sources consistent by rebuilding after compile-time changes.

```bash
repo=$PWD
./Config.pl -application=goce-flight -spice-path=nospice -spice-kernels=nospice \
  -model-data-path=. -amps-test=on -openmp=off
make share_lib
make -j8 amps LINK_SWMF_SHARED_LIB=on
```

The `-amps-test=on` flag together with `_ORBITER_EXECUTE_NEW_TEST_` in the GOCE configuration enables the snapshot driver that accepts `-i` and `-case`. Keep `MoverIntegratorMode=ForceFreeCutSurface` and the drag sampling callback from the template. The mover follows particles to cut-surface contacts, reflects incoming crossings and can follow later contacts. `-model-data-path=.` resolves `goce.bdf` relative to the directory where `amps` runs. The example uses a preprocessed flow vector and can run with SPICE disabled. The default GOCE template leaves intermolecular collisions off.

### Run the archived configuration for epoch 042

The shipped `flight.in` contains the single-epoch inputs for the original 100-point grid. Epoch 042 is a fixed condition at 19:55:12 UTC on 28 October 2013 and is also a nightly regression. Use eight ranks to match the commands below and the corresponding archived reference. Use the documented corrected setup in [Face-normal injection](#face-normal-injection) for new physical studies.

```bash
mkdir -p "$repo/test_output/srcOrbiter"
run=$(mktemp -d "$repo/test_output/srcOrbiter/manual-goce-XXXXXXXX")
cp "$repo/input/goce-flight/goce.bdf" "$run/"
cp "$repo/input/goce-flight/flight.in" "$run/"
(
  cd "$run" || exit
  export OMP_NUM_THREADS=1
  mpiexec -n 8 "$repo/amps" -i flight.in -case epoch-042 --check-input > resolved.in &&
  mpiexec -n 8 "$repo/amps" -i flight.in -case epoch-042 > amps.log 2>&1
)
```

Check the solver's exit status, the end of `amps.log` and the last `force-history.jsonl` record before using outputs. The input check resolves parameters before opening the mesh. The actual run also verifies geometry loading, particle motion and force sampling. The shipped BDF and frozen deck contain the inputs needed for this snapshot.

## Geometry and computational mesh

### Surface geometry and units

`SurfaceModelFormat` selects a reader. The filename extension does not select a reader. Use the supported subset shown in the examples.

| Format | Representation used by Orbiter | Reference example |
| --- | --- | --- |
| `NASTRAN` | Text with Cartesian nodes in two-line `GRID*` records followed by triangular `CTRIA3` elements. Element connectivity uses node IDs. The default native triangle attribute comes from the `CTRIA3` property ID. | [GOCE BDF](../input/goce-flight/goce.bdf) |
| `CEA` | Counts for nodes and triangles, then one Cartesian triple per node and one triple of **one-based** node indices per triangle. Use the same layout as the checked-in plate. Each file has one reader-assigned attribute. | [CEA plate](test/flat-plate/plate.mail) |

Convert STL, generic CAD exports and unsupported bulk-data variants to a reader-compatible triangle file before use. For example, start from the AMPS BDF layout, with a leading comment, the contiguous `GRID*` records, a contiguous `CTRIA3` block and a final `ENDDATA`. Convert each point to the required Cartesian body frame before writing. The reader consumes coordinates and connectivity and has limited support for other NASTRAN records. Use a separate derived file for the conversion and retain the exact source mesh and transform. [Production mesh readers](../src/meshAMR/meshAMRcutcell.cpp)

Inside the `#block ../input/orbiter.input.pl` section of a custom configuration, the corresponding settings for a mesh already in metres are

```text
SurfaceModel meshfile=goce.bdf
SurfaceModelFormat=NASTRAN
SurfaceMeshScalingFactor=1.0
```

The scaling factor multiplies all coordinates. For millimetre coordinates use `1.0e-3`. A scale error changes projected area by the square of the length factor. Audit triangle count, coordinate bounds and lengths **after** scaling. Preserve consistent winding and outward normals. For a solid spacecraft, check for open edges, nonmanifold junctions, self-intersections, duplicated or degenerate faces and unphysical internal surfaces. The mover and projection calculation use triangles for different purposes. A plausible silhouette can hide holes or an incorrect backface orientation.

Check the axes against a body-axis definition and the rotation used for attitude. Translate or rotate meshes offline as needed, recording the transform. For `velocity_m_s = -3000, 0, 0` the mean gas enters from the positive X side. A front facet facing the stream has an outward normal near +X. There is no spacecraft mass or attitude assignment in a BDF surface.

### Gas domain, time step and sampling resolution

- `DomainLimits` sets `xMinOffset` and `xMaxOffset` for all three axes. They are fractions of the corresponding body extent. A value of 0.5 extends that face half a body extent beyond the surface bounding box. A flat or nearly flat surface requires particular care that the gas domain has nonzero depth.
- Volume and cut-cell resolution depend on the callbacks in `main.cpp`, AMR configuration, cells per block, and the nightly resolution floor where enabled. Change the input triangulation for a surface resolution study. Inspect `VolumeMesh.dat` and the actual cell widths for volume resolution.
- `time_step.characteristic_speed_m_s` is a numerical setting. The local candidate step is `0.3 × characteristic cell size / characteristic speed`. The build's time-step mode determines the step used for each species and block. Read the actual steps from the run. Changing the speed parameter can also alter the statistical weights established from the injection normalization. Match physical exposure and weights when isolating time-step effects.
- `ReferenceInjectionParticleNumber` controls the weight normalization and sampling effort. Increasing it typically gives more model particles with lower statistical weights for the same physical density. Choose `RequestedParticleBufferLength` using measured occupancy and provide headroom. Check injection counts, contacts and exits independently.
- Use a fresh run directory and a mesh cache consistent with geometry, bounds and refinement. Orbiter looks for `amr.sig=<signature>.mesh.bin` in the model-data directory and checks the cut faces before loading it. A cold build writes `mesh.msh` in the working directory. Generate a fresh volume mesh when changing the domain or resolution for a sensitivity run.

The baseline flight deck represents a collisionless test-particle calculation. For a collisional DSMC study, assess mean free paths and collision time scales across the relevant species and region. Use a configured collision model and documented cross sections for the active pairs. Verify cells, time steps, sampling and boundary placement for that regime. The example's collision block is off, even though it contains an example cross section.

## Specify inflow and runtime cases

### Flow in mesh axes

Each `upstream` block gives one drifting Maxwellian reservoir with a common bulk velocity and temperature. Supply these quantities in SI units.

| Key | Meaning |
| --- | --- |
| `velocity_m_s` | Nonzero Cartesian vector of **gas minus spacecraft** velocity in mesh axes, m/s |
| `temperature_k` | Positive neutral kinetic temperature, K |
| `species: NAME` → `number_density_m-3` | Positive number density for the exact compiled species name, molecules/m³ |

Every compiled species requires an upstream entry. For a species to be omitted, match the selected species list at build time. The GOCE build uses `N2_NRLMSIS`, `O2_NRLMSIS`, `O_NRLMSIS`, `HE_NRLMSIS`, `H_NRLMSIS`, `AR_NRLMSIS` and `N_NRLMSIS`. Verify \( \rho=\sum_s m_sn_s \) against the density represented by these species. For a model that also supplies a total including unmodeled species, document the difference.

For flight, put atmospheric and spacecraft velocities in the same frame before subtraction. In an inertial frame, a co-rotating atmosphere has \(\boldsymbol\omega_{\oplus}\times\mathbf r\) as its rigid rotation velocity. Add winds only after transforming them consistently. Apply the attitude and any fixed body-to-mesh rotation to the relative velocity. An Earth-fixed computation must account for how the orbit velocity was produced. Include corotation exactly once. Verify an example ram direction and retain the full vector, since cross-flow and transverse forces can matter.

### Face-normal injection

For new production studies in a checkout with [the normal-flux implementation](NormalFlux.h), put these settings in the application configuration's `#General` block, then rebuild using the same build steps as above.

```text
Rnd=MersenneTwister
define AMPS_ORBITER_NORMAL_FLUX _PIC_MODE_ON_
```

Verify the generator in the generated configuration and the message `GOCE normal-flux injection enabled` in the run log. The normal-flux option is a compile-time change. The historical GOCE configuration and nightly references use the legacy rate. The legacy rate can suppress transverse thermal injection at high total speed. Select it for exact regression replays and label archived results using it.

On an external boundary face with outward normal \(\mathbf n\), Orbiter injects from the incoming part of the drifting distribution, weighted by \(-\mathbf v\cdot\mathbf n\). The corrected rate uses the normal component of the drift and the same normal thermal support as the velocity sampler. For species flux \(J_s\) in molecules m⁻² s⁻¹, face area \(A\) and particle weight \(W_s\), the model-particle arrival rate is \(J_s A/W_s\). Arrival times are sampled as Poisson events. The prescribed gas flows through the computational boundary and ordinary outgoing particles leave the baseline domain. The spacecraft itself reflects at the local face under the configured wall law. Secondary surface sources or adsorption require a separate, explicitly configured model and accounting.

The expression for \(J_s\), sampler support and verification commands are in [GOCE_INFLOW.md](GOCE_INFLOW.md). The default generator of historical runs has a documented stream overlap risk. Use the explicit Mersenne Twister configuration and disjoint seed blocks for comparative sampling studies. [Numerical study](GOCE_CONVERGENCE.md)

### Optional sources

The Orbiter build parser supports `PointSource` and `FaceEjection` for applications with emitted gas. Set them in the Orbiter configuration block and rebuild. A point source uses a species, location in mesh coordinates, temperature in K and rate in molecules/s. A face source uses a species, face attribute, temperature in K and rate per unit physical area in molecules m⁻² s⁻¹. Its total rate is the prescribed rate multiplied by the sum of the tagged face areas in m². Review source locations, assigned attributes, velocity law and total production before interpreting a spacecraft force. The native drag force covers momentum transferred at gas–surface contacts. Direct recoil from a prescribed source requires its own force accounting. [Configuration keys](../input/orbiter.input.pl) · [Source implementation](ParticleInjection.cpp)

### Use one deck for many selections

Runtime decks start with `#begin application: orbiter` and use nested blocks. See the [AMPS input grammar](../src/INPUT_FILE.md), [schema 1 flight deck](../input/goce-flight/flight-two-orbits-50.in) and [complete schema 2 wall example](../input/test/goce-wall-selection.in).

| Layout | Input arrangement | Selection |
| --- | --- | --- |
| Schema 1 | Common `upstream`, `time_step`, `run` and `physics: gas_surface_interaction` with named `case` overrides as needed. A case can represent a flight epoch or a wall test. | `-case NAME` when cases are present |
| Schema 2, fixed flow | One common `upstream` and `time_step`, common `run` with `iterations`, `required_mpi_ranks` and a base `seed`. Each `wall` contains `seed_offset` and one complete physics block. | `-wall NAME` |
| Schema 2, multiple flow states | Common `run` for iterations and rank count. Put the inflow, step settings and base seed in each `case`. Put coefficients and temperatures in the `wall` blocks. A common `projection` block is optional. | `-case NAME -wall NAME` |

The name aliases include `--input`, `--case` and `--surface-model`. With schema 2 the first rank uses the base seed plus the wall offset and the remaining ranks use consecutive integers. The rank count must match the common setting. Select offsets and base seeds so the rank seed intervals for all case–wall combinations are disjoint. `--check-all` checks the entire grid and seed allocation. A selected run checks the resolved case and wall. A hybrid MPI+OpenMP build does not accept the runtime `run.seed` key. Use MPI-only mode for the current seeded schema 2 workflow.

An example using the four-rank wall regression deck follows. The listing commands only enumerate names and can run with a single rank. Use the full rank count for validation and execution.

```bash
deck="$repo/input/test/goce-wall-selection.in"
mpiexec -n 1 "$repo/amps" -i "$deck" --list-cases
mpiexec -n 1 "$repo/amps" -i "$deck" --list-walls
mpiexec -n 4 "$repo/amps" -i "$deck" --check-all
mpiexec -n 4 "$repo/amps" -i "$deck" -case two-orbits-001 -wall dria --check-input

wallrun=$(mktemp -d "$repo/test_output/srcOrbiter/manual-wall-XXXXXXXX")
cp "$repo/input/goce-flight/goce.bdf" "$wallrun/"
(
  cd "$wallrun" || exit
  OMP_NUM_THREADS=1 mpiexec -n 4 "$repo/amps" -i "$deck" \
    -case two-orbits-001 -wall dria > amps.log 2>&1
)
```

The wall selection deck requests a short startup sample for regression. Use the longer flight deck or a qualified sampling design for quantitative comparisons. The phase-space distribution starts filling from the boundaries. With the example's `InitialSampleLength=25` the output windows have lengths 25, 50, 100, 200, 400, 800 and then 1,000 slots. The driver stops at the first output event beyond its requested iteration threshold. Check the exact window and distinguish its sampling slots from moves completed, since the driver samples before motion. For example, the initial 25-slot window contains 24 actual moves. Inspect early and late force windows and test a longer burn-in rather than pooling startup and established-flow samples. [Exposure and convergence](GOCE_CONVERGENCE.md)

## Set wall laws and material properties

### Uniform wall

A uniform `physics: gas_surface_interaction` block applies one law to the entire mesh. Where the law takes coefficients, give a complete coefficient set for **every** compiled gas species. `wall_temperature_k` sets a prescribed isothermal wall temperature and is required by the runtime parser for the laws that use it. A `specular` block has no thermal parameter requirement. The direct Nocilla re-emission temperature is a separate input from wall temperature.

For example, the block below is complete for the H₂O-only sphere solver. For a multispecies Maxwell case, repeat its species sub-block with the coefficient for each species. The values here illustrate input syntax.

```text
#begin physics: gas_surface_interaction
  model = maxwell
  wall_temperature_k = 300
  #begin species: H2O
    accommodation = 0.7
  #end species
#end physics
```

The current uniform-wall parser accepts the following names. The per-species key spellings come from [Surface_runtime_input.cpp](../src/models/surface/Surface_runtime_input.cpp). The kernels and parameter checks are in [Surface.cpp](../src/models/surface/Surface.cpp) and [Surface_particle_interaction.cpp](../src/models/surface/Surface_particle_interaction.cpp).

| `model` | Per-species keys and interpretation |
| --- | --- |
| `specular` | No coefficients. Reflect the normal velocity in the wall frame, preserving tangential velocity and speed. |
| `diffuse` | No coefficients. Sample an outgoing flux-weighted thermal distribution at the wall temperature. |
| `maxwell` | `accommodation` in [0, 1] is the probability of diffuse reflection. The remaining probability is specular. |
| `dria` | `energy_accommodation` in [0, 1]. Diffuse angular distribution with re-emission temperature \(T_r=(1-\alpha_E)m|\mathbf v_{\rm in}|^2/(3k_B)+\alpha_E T_w\) in the implemented convention. The value 1 gives complete diffuse reflection. |
| `cll` | `normal_energy_accommodation` in [0, 1] and `tangential_momentum_accommodation` in [0, 2]. The code uses the tangential **momentum** convention. |
| `quasi_specular_cll` | Same two key names as CLL, both in [0, 1] for this separate kernel. |
| `nocilla` | Supply either `drift_speed_m_s`, `drift_angle_deg` and `temperature_k` for the outgoing drifted distribution, or `normal_momentum_accommodation`, `tangential_momentum_accommodation` and `energy_accommodation` in [0, 1] plus wall temperature. The direct drift angle is measured from the outward normal and allowed from 0° through 90°. The accommodation solve can reject a combination that is unrealizable for an incident velocity. |
| `schamberg` | `energy_accommodation` in [0, 1], positive `nu` (including `inf`), and `beam_half_angle_deg` in [0, 90]. Controls the reflected speed, central direction and angular spread. |
| `cll_partial_sparta` and `cll_partial_folded` | `translational_energy_accommodation` in [0, 1], and `eccentricity` in [0, 1). These variants implement different treatments of Lord's angular law. Select and report the exact variant. |
| `vget` | `thermal_fraction_intercept`, `thermal_fraction_slope_per_deg`, `mass_ratio`, `internal_energy_fraction`, `incidence_min_deg` and `incidence_max_deg`. The implemented check uses the published Ar/Astro Quartz parameterization over its stated incidence range. Use material-specific evidence for a new gas–surface combination. [VGET implementation](../src/models/surface/SurfaceVGET.h) · [Laboratory development](STATUS.md) |
| `adsorption` | No reflection coefficients. Deletion at the wall needs adsorption enabled in the build. It is exercised by the plate tests and should be chosen only for a model with the intended mass and momentum balance. |

Accommodation parameters have law-specific definitions. Translate measurements into the parameter convention of the chosen kernel before entering coefficients. For example, DRIA at 400 K with input 0.82 is an empirical GOCE development configuration. Its implemented convention violates equilibrium energy balance at that setting. Use an independently justified law and parameters for a material validation. The diffuse–CLL and finite-well 3D-RAW research documents track verification and outstanding physics for those separate formulations. [Scientific review](GOCE_SCIENTIFIC_REVIEW.md) · [Scattering research](GOCE_PHASE3_SCATTERING.md)

### Attribute-based material walls

Use schema 2 and a `physics: gas_surface_materials` block in the selected named wall. The requirements are one NASTRAN file, an exact `mesh_sha256` of that file and `faceat=-1` or no override in the build configuration. The property ID (PID) of a `CTRIA3` element becomes the triangle's existing `attribute`. The element ID (EID) and the temporary output identifier `Temp_ID` serve other purposes.

1. Map the physical surfaces to the mesh. In a derived BDF, assign the same positive PID to triangles that share a gas–surface treatment. The shipped 300-triangle GOCE BDF uses PID 1 throughout. Its single PID cannot distinguish coatings.
2. Add `#begin material: NAME` per treatment and assign `attribute_ids` with comma- or space-separated PIDs. Every loaded PID must occur once across the selected wall, including areas away from the nominal ram direction. A material can cover several PIDs.
3. Add one complete nested `physics: gas_surface_interaction` per material, with an explicit `wall_temperature_k`. Material dispatch supports `specular`, `diffuse`, `maxwell`, `cll` and `dria`. Supply species parameters for the selected law as in the uniform case.
4. Check the mesh digest and bound material counts in the running solver, where binding follows input preflight and mesh loading. A later impact by the same particle uses the material of the new triangle.

The following numerical control uses the real GOCE geometry with an illustrative 150/150 split between DRIA and CLL. Run it from the AMPS root with the `goce-flight` executable and the setup variables from the first example.

```bash
(
  set -e
  material_run=$(mktemp -d "$repo/test_output/srcOrbiter/manual-material-XXXXXXXX")
  /usr/bin/python3 -B srcOrbiter/tool/tag_nastran_materials.py \
    input/goce-flight/goce.bdf input/test/goce-material-control.csv "$material_run/goce.bdf" \
    --source-sha256 9642fca85aee39f7c5b10aed8c24892b26950e1999a3d5a6bbb2713129bdf277 \
    > "$material_run/material-groups.json"
  cp input/test/goce-material-control.in "$material_run/material.in"
  cd "$material_run" || exit
  OMP_NUM_THREADS=1 mpiexec -n 3 "$repo/amps" -i material.in \
    -case two-orbits-001 -wall control > amps.log 2>&1
)
```

The tagging CSV lists `element_id,attribute_id` for every EID. The tool preserves the GOCE node coordinates, ordering, connectivity and winding, validates the source digest and checks the derived file. Use `--protect-attribute` for each protected surface source group when retagging a mesh used for ejection. This tool expects the BDF subset documented in [MATERIAL_BOUNDARIES.md](MATERIAL_BOUNDARIES.md). Its map and the [three-rank control input](../input/test/goce-material-control.in) exercise numerical dispatch. Flight material properties require surface documentation and coefficients for the relevant gas, incident energy, angle, temperature and surface condition.

## Projected area, force and drag coefficient

### Projected silhouette

\(A_{\rm proj}\) is the area of the union of all triangles projected onto a plane perpendicular to \(\mathbf U\), the mesh-frame bulk relative velocity. Overlapping projections cover the same patch once. The silhouette is generally smaller than the sum of projected areas of individual triangles for a concave or overlapping geometry. A projected triangle with zero area adds nothing. The reference area also differs from the total wetted area and can change with flow direction at fixed mesh attitude.

The default is the legacy `2000 × 2000` point-marking raster. To use the center-sampled silhouette and suppress the map, add this block at the application level of a schema 2 deck.

```text
#begin projection
  method = pixel_center
  pixels = 4000
  write_map = false
#end projection
```

The pixel-center method fills a pixel when its center lies within a projected triangle. MPI combines occupancy by bitwise union and sums the area of occupied pixels. `4000` is the default for `pixel_center`, with supported sizes from 16 through 8192. `legacy` keeps 2000 pixels per axis. The map defaults to enabled. The legacy map is about 116 MB for the plate regression, and a 4000-square text map has 16 million rows. Enable it when inspecting the silhouette. For a chosen resolution check the area across grid sizes and orientations against an analytic area or independent polygon union. Thin features may need finer resolution. [Algorithm and GOCE area verification](GOCE_PROJECTED_AREA.md)

### Momentum and energy at the surface

For a particle of species mass \(m_s\), statistical weight \(w\) including any individual correction, and local step \(\Delta t\), the wall callback contributes

\[
\mathbf g = \frac{m_s w}{\Delta t}
  (\mathbf v_{\rm in}-\mathbf v_{\rm out}),
\qquad
P_{\rm gas}=\frac{m_s w}{2\Delta t}
  (|\mathbf v_{\rm out}|^2-|\mathbf v_{\rm in}|^2).
\]

The velocities are expressed in mesh axes. \(\mathbf g\) is a momentum rate with units N and is the force of the gas **on the body** for this contribution. \(P_{\rm gas}\) is the rate of gas translational energy gain in W. The corresponding wall gain has the opposite sign. The callback accounts for each contact, including repeat hits. Over a completed window of \(L\) sampling slots AMPS sums the contributions over contacts and divides by \(L\). The local step is already in each contribution, and `force_N` stores the resulting window average. [Production callback](main.cpp) · [MPI reductions](Orbiter.cpp)

For the local outward normal \(\mathbf n_f\), the normal contribution is \((\mathbf g\cdot\mathbf n_f)\mathbf n_f\), with the tangent contribution given by the difference. Project before summing across differently oriented facets. Both components may contribute to drag. The force projected along a tangent or normal is a signed vector component. Divide an integrated facet force by that facet's true area to obtain traction in Pa. [Facet sampling](FACET_FORCES.md)

### Native and derived drag quantities

Let \(U=|\mathbf U|\), \(\hat{\mathbf U}=\mathbf U/U\), and let \(\mathbf F\) be the window-mean gas-on-body force in N. Orbiter uses

\[
\rho=\sum_s n_sm_s,\qquad q_\infty=\tfrac12\rho U^2,\qquad
F_D=\mathbf F\cdot\hat{\mathbf U},\qquad C_D=\frac{F_D}{q_\infty A_{\rm proj}}.
\]

| Quantity | Meaning | Units |
| --- | --- | --- |
| \(\mathbf F\) | Full force in Cartesian mesh axes. With flow along −X, ordinary drag gives negative \(F_x\). | N |
| \(F_D\) | Signed force along the gas flow direction. Positive for ordinary drag. | N |
| \(C_D\) | Drag force divided by dynamic pressure and the native projected area. | dimensionless |
| \(C_D A_{\rm proj}=F_D/q_\infty\) | Effective drag area. Use this to compare forces when solvers report \(C_D\) with different reference areas. | m² |
| \(a_{\parallel}\) | Signed force projected along inertial orbital velocity, divided by dated spacecraft mass. Usually negative. | m/s² |

Changing only the raster modifies \(A_{\rm proj}\), \(C_D\) and the area-normalized diagnostic quantities. The particle forces and \(F_D/q_\infty\) are independent of this normalization at fixed physical inputs. Over an orbit \(F_D/q_\infty\) can vary because of flow direction, thermal speed ratio, composition and wall interactions. \(A_{\rm proj}\) can vary because of the silhouette viewed from the relative wind direction. Identify the plotted quantity explicitly.

For an independent check of a record from the GOCE example, run this from the AMPS root after the simulation.

```bash
/usr/bin/python3 -B - "$run/PT/plots/force.json" <<'PY'
import json
import math
from pathlib import Path
import sys

record = json.loads(Path(sys.argv[1]).read_text())
gas = record["inflow"]
total = record["total"]
velocity = gas["velocity_m_s"]
speed = math.sqrt(sum(u * u for u in velocity))
density = sum(s["number_density_m-3"] * s["mass_kg"] for s in gas["species"])
pressure = 0.5 * density * speed**2
drag = sum(f * u for f, u in zip(total["force_N"], velocity)) / speed
area = record["projected_area_m2"]
assert math.isclose(drag, total["drag_N"], rel_tol=1e-12)
assert math.isclose(drag / (pressure * area), total["Cd"], rel_tol=1e-12)
print("Gas-on-body force [N]", total["force_N"])
print("Projected area [m^2]", area)
print("Drag force [N]", drag)
print("Drag coefficient", total["Cd"])
print("Effective drag area [m^2]", drag / pressure)
PY
```

For species diagnostics, sum the species force vectors to recover the total within rounding. To report a per-species drag-area contribution to the mixture, divide that species' projected force by the **mixture** dynamic pressure so the contributions sum to the mixture drag area. If a reference coefficient uses the species' own dynamic pressure, combine coefficients using the corresponding pressure weights under matched conditions.

The native covariance and `sigma_Cd` use squared contributions from independent hits. The assumption is suitable for the corresponding Poisson independent-impact model and can miss correlations from repeated contacts and time-dependent transport. In a concave geometry or a collisional run, use independent repeat simulations to measure force scatter. Report single-run SD, the SE of an averaged result and the interval as separate quantities. Report changes under domain, time step, particle weight, burn-in and surface or volume mesh refinement separately from stochastic uncertainty. The corrected GOCE examples document both converged checks and unresolved screens. [Convergence methods](GOCE_CONVERGENCE.md) · [Study dispositions](STATUS.md#goce-phase-3-results-after-scientific-review-22-december-2026)

## Read and visualize outputs

The output path below is `PT/plots` for the example build. Where a numerical reference is needed, use the native record and its corresponding sample window.

| Output | Use |
| --- | --- |
| `force.json` | Latest completed window. Inflow, reference area, total and per-species force, drag, hit counts, covariance and \(C_D\). `total.force_N` is the window-mean vector. |
| `force-history.jsonl` | One JSON record per completed window. Compare by `output_number` and `sample_length_iterations`. Reusing a run directory can replace the earlier history. |
| `force-components.jsonl` | Per-species and total normal and tangential force vectors and gas and wall translational power. |
| `drag-coefficient-test.dat` | Final run input echo, ranks, sample size, hits, projected area, coefficient and native uncertainty from the snapshot driver. |
| `test_Orbiter_Drag_Coefficient.dat` | Nightly-compatible drag summary. Its `dp/dt` vector is the window **sum** of momentum rates. Use `total.force_N` for mean force. |
| `test_Orbiter.dat` | Nightly-compatible particle microscopic statistics. |
| `SurfaceTriangulation.dat`, `SurfaceTriangulation-shadow.dat` and `VolumeMesh.dat` | Tecplot geometry, shadow and volume mesh diagnostics where generated. Inspect bounds, axis orientation, body placement and resolution. |
| `amps.cut-cell.surface-data.out=<N>.dat` | Face-sampled surface data for output \(N\). Use the file's header to identify stress or rate-per-area fields and species. |
| `OrbiterProjectionArea.dat` | Two-dimensional raster coordinates and occupancy when map output is enabled. Plot in the projection plane and align pixels by their centers. |
| `facet-geometry.csv` and `facet-forces.csv` | Optional native face geometry, attributes, areas, force components, powers and hits per output and species. |

### Facet maps and force budgets

Set `facet_forces = true` inside the runtime `run` block. Use it in the common `run` block for schema 2. This requires the normal transport run and `CalculateDragCoefficient=on`. The geometry CSV identifies faces by the zero-based native index and geometry digest. Use that digest or explicit geometric matching before comparing face rows across runs. Vector sums should close to the corresponding total force and component records.

```bash
MPLBACKEND=Agg /usr/bin/python3 -B srcOrbiter/tool/plot_facet_forces.py \
  "$run/PT/plots" "$run/facet-figures"
```

Run the command on a case with facet output enabled and use a fresh output directory. Add `--output-number N` to select an earlier populated window. The tool generates PNG and EPS maps and incidence plots, CSV tables and a summary. The plotted nominal angle uses the direction **toward** the upstream flow, \(-\hat{\mathbf U}\), against the outward triangle normal. Actual molecular incidence depends on thermal velocity and prior scattering. [Facet tool inputs and checks](FACET_FORCES.md)

### Mesh, volume and scattering views

- Open the native `.dat` geometry and meshes with a Tecplot-compatible viewer. Verify extents and orientation with known directions before viewing fields. In VisIt, choose the Tecplot reader. With sampled volume files, use X/Y/Z cuts or a slice through the wake, draw the solid mesh in the same axes and set color ranges from the prescribed far-field density where useful. The flight configuration sets `_PIC_OUTPUT_MODE_` off. For sampled **gas volume fields**, use a separate build with volume output enabled and confirm the files were written. [Local VisIt workflow](../studies/spacecraft_drag/visit/README.md)
- The plate benchmark samples outgoing velocities for a beam with controlled incidence. Its run writes `wall-events.f64` and `wall-summary.json`. Run `make test_flat-plate-scattering` in a compatible test configuration. The check calls `plot_plate_scattering.py` and writes the figures, acceptance checks and force comparisons. To reproduce just the analysis of that completed four-rank run from the AMPS root, use the command below. [Nightly Table](../MakefileTest/Table) · [Scattering verification](GOCE_LABORATORY.md)

```bash
MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /usr/bin/python3 -B srcOrbiter/tool/plot_plate_scattering.py \
  run_test_flat-plate-scattering --ranks 4 \
  --reference srcOrbiter/test/flat-plate/reference.csv
```

Install or select a Python environment with NumPy, SciPy and Matplotlib for the relevant plotting checks. `FLATPLATEPYTHON` selects the interpreter for the plate check. The scripts document each figure's normalization. Save the tables with the PNG and vector versions so the plotted values can be recovered from files.

## Run an orbital comparison

1. **Prepare the physical states.** Start with orbit position and inertial velocity, attitude, the mesh-frame convention, spacecraft mass for the comparison date and the time-dependent neutral atmosphere. Record epoch time scale, rotations, units and observation quality. For a fixed-condition case, pass each epoch's velocity, temperature and densities in the deck and keep its UTC and transforms in an accompanying table.
2. **Choose a comparison grid.** The shipped [two-day 50-point deck](../input/goce-flight/flight-50.in) has its matching [UTC table](../input/goce-flight/epochs-50.csv). The [two-orbit deck](../input/goce-flight/flight-two-orbits-50.in) uses `two-orbits-001` through `two-orbits-050`, ending at 00:00 UTC on 29 October 2013. [LOG.md](LOG.md) gives the campaign preparation, six-rank launcher and plotting commands for the local study scripts. The frozen tables use archived inflow. For a new interval prepare and audit the atmosphere and transformations for that interval.
3. **Run one case per directory.** Copy the mesh into each directory if using `-model-data-path=.`. Share the read-only deck and executable if desired. Preserve each case's input, force history, resolved settings, logs and sample exposure. Use consistent ranks, seeds, tolerances and wall parameters across a study. Follow the rank count stated in schema 2.
4. **Compare the right acceleration.** Rotate the body force \(\mathbf F\) to inertial axes or express the inertial along-track unit vector in mesh axes. The signed model acceleration is \(a_{\parallel}=(\mathbf F_{\rm inertial}\cdot\hat{\mathbf v}_{\rm sc,inertial})/M_{\rm sc}\). Report \(-a_\parallel\) if using positive deceleration. The orbital direction and gas-relative direction differ in general. Apply the same time, projection and sign conventions to the observations.
5. **Use the observation's native semantics.** GOCE work here reads ESA EGG common-mode acceleration, attitude products and SST precise orbit and Earth rotation products. Use the archived input manifest and preserve both X pairs, 1–4 and 3–6. Native pair outputs can include bias, calibration and non-drag contributions. Screen flags and propulsion periods, apply documented instrument and physical corrections, propagate the joint uncertainty and preserve data gaps before independent scoring. If only raw observations are available, label the comparison accordingly. The 30 October candidate was screened for metadata only. [Observation data and requirements](GOCE_OBSERVATIONS.md)
6. **Plot measurements and uncertainty.** Use the local workflow in [LOG.md](LOG.md) for the older arc outputs and [GOCE_PHASE3_REPORT.md](GOCE_PHASE3_REPORT.md) for the corrected five-state development report and relative-error plot. For signed comparison define percent error as \(100(a_{\rm model}-a_{\rm obs})/a_{\rm obs}\) where \(a_{\rm obs}\) is adequately separated from zero. Retain the signed residual in m/s² and mask undefined or unstable ratios. Plot simulation uncertainty and observation uncertainty according to their separate meanings. The archived 50- and 100-point campaigns use the legacy boundary rate and random-number configuration. The corrected study covers five states and should be identified as such in figures.

For the local GOCE study the ESA archives are under `/data/vtenishe/goce/raw/esa-flight-20131028-30/`, and GFZ indices under `/data/vtenishe/goce/raw/gfz-indices/`. The local setup uses NRLMSIS 2.1 output for neutral densities and temperature. The solver accepts the resulting snapshot values directly. Preserve native archives, derived tables, version information and hashes as separate provenance. [Atmosphere and flight preparation](LOG.md)

## Verification and troubleshooting

### Regression and numerical checks

| Check | Purpose and how to invoke |
| --- | --- |
| `test_unit_test_gas_surface_interaction` | Scattering kernel checks and parameter test cases. |
| `test_flat-plate-scattering` | Four ranks, beam moments and wall forces across the Table's wall and angle cases. The Python check uses independent theory and frozen references. |
| `test_Sphere-drag-coefficient` | Single-species sphere check against independent free-molecular theory and regressions. Use the rank layout and geometry paths in the [Table](../MakefileTest/Table). |
| `test_Sphere-drag-two-species` | Two-species force closure, seeded behavior and repeatability at the configured rank count. |
| `test_GOCE-flight-epoch-042` | Seven-species legacy flight regression. `DiffNum.pl` checks the input echo, drag, particle statistics and final surface data against `output/test_GOCE/*.ref_np<N>`. There are four- and eight-rank references. |
| `test_GOCE-wall-selection` | Four ranks and two walls at two epochs. `--check-all` checks seed allocation and `DiffNum.pl` compares drag output against the matching references. |

For example, run `make test_GOCE-flight-epoch-042 MPIRUN="mpiexec -n 8" TESTCOMPILEJOBS=8` from an installed checkout with the target enabled. Check the difference file as well as the exit code. Some legacy Table recipes continue after an execution failure so that `Check` can report missing outputs. An empty matching difference file, with current solver output and normal termination, is the expected result. The Table test may replace its own `run_test_*` directory on rerun, so preserve any results needed for analysis elsewhere.

If `make` reports “No rule to make target,” confirm the case is listed by `make -s test_manifest`. `Makefile.test` is generated from `MakefileTest/Table`. The install step `./Config.pl -install` regenerates the test makefiles. Check the host selectors in the Table as well. Some checkout configurations omit site-filtered tests. The direct snapshot commands above can be used independently of a generated test target. `SC-Cont` is a separate spacecraft contamination configuration with its own data paths and references in the Table.

### Common setup problems

| Symptom | What to inspect |
| --- | --- |
| Solver rejects `-i` | Verify the application, `-amps-test=on` and `_ORBITER_EXECUTE_NEW_TEST_` in the generated build. |
| Missing or unknown species or coefficients | Compare the resolved deck with `SpeciesList` and `input/species.input`. Check the exact law and key spellings. |
| Unexpected `required_mpi_ranks` failure | Use the actual communicator size from the deck and matching launcher. A one-rank listing can succeed for a deck that requires more ranks to validate and run. |
| CEA read failure or missing triangles | Convert to the supported count/coordinate/triangles layout or to the verified BDF subset. Audit the first count record, 1-based connectivity, loaded facet count and bounds. A `.mail` suffix alone does not establish compatibility. |
| “Undefined GRID,” invalid surface or abnormal projected area | Audit node IDs, triangle connectivity, file record order, units, winding, topology and nominal flow axis. Check the raster at a higher resolution as needed. |
| Material input passes preflight and then fails startup | Check the exact loaded BDF's digest, disable the build's file-wide `faceat` override and compare positive PIDs with the deck's assigned groups. |
| Tiny or drifting force, asymmetric result, unexpected particle loss | Inspect the boundary choice and face flux, early and late windows, projected area, mesh orientation, particle counts and mover counters. For a changed domain, compare actual cell widths and physical exposure before attributing a force shift to domain size. |
| Missing force file | Check that drag sampling is enabled and a complete sampling output was written. Confirm normal exit and the output path. |
| Missing volume or facet visualization data | Build with sampled volume output for gas field views. Enable runtime `facet_forces` for the face CSV tool. |
| Differences after a rerun | Compare build hash, compiled generator, ranks, thread layout, seed, wall law, physical inputs, mesh hash, projection method and sample output number. Use the corresponding rank-specific reference for a regression. |

For each production run archive the AMPS revision and local changes, build and executable identity, configuration and deck, geometry and material digests, atmosphere and observation provenance, UTC and frames, full resolved input, MPI layout and seeds, time steps and window duration, statuses and reproducible comparison scripts. This information is needed to distinguish small physical changes from numerical or setup differences.
