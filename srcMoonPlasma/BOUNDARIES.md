# Lunar plasma boundary conditions

The application supports steady ambient fields and drifting Maxwellian reservoirs in a fixed Cartesian box. Choose the field and particle conditions independently in the `lunar_wind: setup` runtime block.

| Key | Default | Other settings |
|---|---|---|
| `field_boundary` | `pinned` fixes all electric components to the background on the six outer faces. | `characteristic` advances the electric wall degrees of freedom and applies vacuum impedance to tangential perturbations. |
| `characteristic_faces` | `all`: with `field_boundary = characteristic` the six faces use that closure. | A space-separated list from `x-min x-max y-min y-max z-min z-max`: only these faces use the characteristic closure and the electric field is fixed to the background on the others. Requires `field_boundary = characteristic`. Experimental (added 2026-12-27). |
| `reservoir_faces` | `x-max` injects at the sunward boundary for the example wind along negative x. | Set `all`, `none` or a space-separated list from `x-min x-max y-min y-max z-min z-max`. The Lapenta mover removes particles crossing out of any face. |

## Electromagnetic closure

Let $e=E-E_0$ and $b=B-B_0$ be departures from the constant ambient solution. The solver uses Gaussian normalized units with light speed one. For an outward unit normal $n$, set the incoming perturbation characteristic $e_t+n\times b$ to zero. This gives $n\times b=-e_t$ at the exterior trace, with $e_t$ the tangential electric field. The steady ambient fields supply the incident boundary data. The vacuum impedance matches a normally incident Maxwell wave. Oblique incidence and plasma effects can still produce reflection.

Integrating the Ampère curl by parts gives the boundary term $\int_{\partial\Omega}v\cdot(n\times b)\,dA$ for electric test function $v$. Moving it to the left gives the positive trace mass $\Gamma$. Each physical leaf face supplies a quarter of its area to each corner. The transpose of the hanging-node trace distributes this area to the independent degrees of freedom. This row sum of the trace matrix produces a diagonal that integrates constant tangential traces exactly. The two or three incident faces each contribute independently at an outer edge or corner. The volume curl, particle response and Faraday update continue to use the same constrained AMR operator.

With $s=\Delta t/2$, electric volume mass $D$, curl $L$, magnetic cell mass $V_B$ and particle response $K$, the eliminated midpoint matrix is

$$
D+s^2 L^T V_B L + 4\pi s K + s\Gamma.
$$

The prescribed incoming perturbation is zero. Native constrained ECSIM assembles the trace term in the fixed part of the matrix with electric volume scaling. The composite reference applies it directly to the midpoint field. The energy ledger adds the outgoing perturbation work $\Delta t\,e_m^T\Gamma e_m/(4\pi)$ to the changes in field energy and midpoint particle work, then accounts for the solve residual. This work describes the modeled impedance with the incident background excluded.

With `characteristic_faces` the trace mass $\Gamma$ is built from the listed faces only. Every node on a face that is not listed keeps $e=0$ and its rows leave the solve, including the nodes on an edge or corner shared with a listed face. The work table then has zero for the fixed faces. A typical use is a super-fast flow along negative x: `characteristic_faces = x-min` opens the exit face and fixes the inflow and side faces, where the solution is the undisturbed wind if the box is wide enough for the wake disturbance not to reach them. The route `field_partition = owned` refuses a face subset. The log prints `ECSIM_BOUNDED_RADIATION_FACES_V1 open_mask= fixed_wall_nodes=` for a subset.

The separate `bounded_magnetic: ecsim` block controls the particle-facing sample of old B. A prescribed magnetic sample at a face can be combined with either Maxwell closure.

`ghost = all` (or a list of faces) in that block selects a third wall sample: one mirror layer of ghost cells behind the face holds $B_0$, and a wall node averages over its interior cells and their ghost images, i.e. the interior average of the perturbation times 1/2 per selected face the node lies on. With `field_boundary = pinned` the electric field on the wall nodes is fixed, so Faraday's law leaves such ghost cells at $B_0$ and the divergence of the cell field at the wall nodes, counted with the ghost cells, stays zero; the field interpolated to the particles in the cells touching the wall is then free of divergence. Neither `prescribed` nor `interior-average` has this property (the measured values are in `test_output/srcMoonPlasma/production_20261223/SIDE_FACE_ANALYSIS.md`, sections 4 and 7). With `field_boundary = characteristic` the wall electric field changes and a ghost layer at $B_0$ is an imposed sample. `field_partition = owned` refuses ghost faces. Experimental (added 2026-12-27); a fixed electric field reflects field perturbations, which matters at the exit face once the wake reaches it.

## Choosing the set-up

The electric closure, the wall sample of B seen by the particles and the reservoirs are chosen per face and have to fit each other. The complete description, the API fields and the start-up receipts are in the [ECSIM settings guide](../src/pic/ecsim/SETTINGS.md#boundary-conditions-of-a-bounded-wind-field-solver-and-particles). For a wind along negative x past the absorbing sphere:

- use the characteristic closure on the exit face only (`characteristic_faces = x-min`) and fix E on the inflow and side faces;
- select background ghost cells on the five fixed faces and keep the interior average on the exit face;
- choose the reservoirs separately.

```text
#begin lunar_wind: setup
  ...
  field_boundary = characteristic
  characteristic_faces = x-min
  reservoir_faces = all
#end lunar_wind

#begin bounded_magnetic: ecsim
  boundary = interior-average
  ghost = x-max y-min y-max z-min z-max
  reconstruction = level-local
#end bounded_magnetic
```

Runs behind this choice: uniform mesh of 64³ cells of 212.25 km, sphere of radius 1,737.4 km, wind 470 km/s along negative x, 64 markers per species per cell, step 2.5 ms, `native-constrained-amr` with `field_partition = distributed`, `reservoir_faces = all`, the same seed. Values at step 20,000 (50 s) in nT: the rms of $|B-B_0|$ over the cells farther than 3,000 km from the axis through the sphere along the wind, and the rms per component of the field parallel to the exit face in the four cell layers next to it.

| Run | `field_boundary` | `characteristic_faces` | `boundary` | `ghost` | Box away from the wake | Exit face | Outcome |
|---|---|---|---|---|---:|---:|---|
| MU1 | `characteristic` | all | `x-max y-min y-max z-min z-max` | none | 2.858 | 0.482 | Not usable: growth at the side faces (5.5 nT at z-min) |
| MU3 | `characteristic` | all | `x-max` | none | 0.655 | 0.347 | Usable for 50 s. The cell layers touching two side faces grow (up to 2.85 times the interior level) |
| MU4 | `pinned` | — | `x-max y-min y-max z-min z-max` | none | 18.255 | 34.912 | Not usable: pile-up at the exit face |
| MU5 | `pinned` | — | `interior-average` | all | 15.023 | 26.545 | Not usable: pile-up at the exit face |
| MU6 | `characteristic` | `x-min` | `interior-average` | `x-max y-min y-max z-min z-max` | 0.574 | 0.363 | Quietest. The cell layer touching the side faces grows slowly (up to 1.51 times the interior level) |

MU3 is the set-up to use without the two experimental keys. In earlier 4,000-step runs without the sphere, a prescribed B on the exit face gave a two-cell pattern normal to that face (U1), which disappeared when the exit face was left out of `boundary` (X2).

Limits:

- `characteristic_faces` with a subset of the faces and `ghost` were run on the uniform mesh only, for 50 s. They have not been run with `refined_width_km > 0`.
- `field_partition = owned` admits only `field_boundary = characteristic` on the six faces with `boundary = prescribed` on the six faces. It refuses the set-ups of MU3 and MU6. The shipped production deck `input/moon-plasma-production.in` uses that route and is unchanged.
- The cause of the slow growth at the side faces in MU6 is not identified. It needs the flowing wind and does not need the sphere (runs WS1–WS6, `MOON_WALL_SOURCE_RESULTS.md`). Each of the three [wall treatments](#wall-treatment-library-experimental-added-2026-12-28) removed it in 100 s runs. Neither MU3 nor MU6 was followed to saturation.
- A fixed face reflects. The side faces must stay outside the disturbance of the sphere.

The records of these runs are in `test_output/srcMoonPlasma/production_20261223/` (`MOON_UNIFORM_MIXED_RESULTS.md`, `MOON_UNIFORM_PINNED_RESULTS.md`, `MOON_UNIFORM_SIDEFREE_RESULTS.md`, `EXIT_TESTS.md`). That folder is not tracked in git.

## Particle reservoirs and budgets

For species $s$, let $u=-U\cdot n$ be the inward component of the prescribed drift, $\sigma_s=\sqrt{k_B T_s/m_s}$ its thermal width and $a=-v\cdot n>0$ the incoming normal speed. The number entering per area and time is $n_s[u\Phi(u/\sigma_s)+\sigma_s\phi(u/\sigma_s)]$. Conditional on a crossing, sample $a$ from the normalized density proportional to $a\phi((a-u)/\sigma_s)/\sigma_s$. Sample the transverse velocities from their drifting Maxwellian. At zero temperature the flux speed is $\max(u,0)$ and each injected particle has the bulk velocity.

Poisson draws use the rate times face area and step duration divided by fine particle weight. Seeds depend on physical face and tile, species and step. Each arrival starts uniformly on the tile and within the step. Insert it at its free-flight endpoint for the remaining fraction of the step. The existing mover then advances it on the following step. An arrival that leaves via a second face within the substep books both crossings. A reservoir flight reaching the sphere requires a smaller step so that absorption goes through the production surface callback.

On deletion by the mover, use the first crossed Cartesian face and the launch-cell weight times the individual correction. Book the momentum and energy using the velocity after the full implicit kick, consistent with the mover's time discretization. Interior sphere absorption has a separate diagnostic.

`boundary-flux.tsv` gives the end time in seconds and per-step, face, species and direction macro-particle count, represented weight, signed charge, momentum and kinetic energy. Particle ledger values use normalized units. `field-boundary-work.tsv` records the step-integrated outward perturbation work by face in Gaussian normalized units. Pinned fields produce zero in this boundary-work table.

## Wall-treatment library (experimental, added 2026-12-28)

Optional treatments of the outer faces, selected in the `lunar_wind: setup` block. Every key defaults to "off",
and a deck without them runs as before (the receipt `LUNAR_WALL_TREATMENT_V1` is printed only when one is set).
They were added to remove the magnetic fluctuations that grow in the cell layers next to the fixed side faces in a
flowing wind (`test_output/srcMoonPlasma/production_20261223/MOON_WALL_FIX_TESTS.md`), and which of them is
recommended is decided there.

| Keys | What they do |
|---|---|
| `refill_faces`, `refill_layers` | Every step, after the reservoir injection and before the deposit: delete every marker in the `refill_layers` cell layers next to each listed face and re-create the upstream drifting Maxwellian exactly as the initial load does (octant-stratified sites, co-located species, fine weight). The fields are not changed. `WALL_REFILL_STEP` prints the removed and added count, weight, Σwv and Σw\|v\|² per species every step. |
| `relax_faces`, `relax_layers`, `relax_electric`, `relax_magnetic` | Sponge of N = `relax_layers` base cells. After each field update (after the energy audit), on free masters at distance d < N base cells from a listed face, with w = ((N−d)/N)²: e ← (1 − `relax_electric`·w) e, and one explicit magnetic-diffusion step b ← b − Δt L(ηJ), J = Lᵀ V_B b / D, η = `relax_magnetic`·w h²/Δt. B changes only through the curl L, so the discrete divergence of B is unchanged; a pointwise relaxation of B would need divergence cleaning, which is not available. A start-up power iteration prints the largest eigenvalue of the diffusion step (`ECSIM_WALL_RELAX_V1 ... diffusion_lambda_max=`) and refuses values above 1. The removed field energy is printed every step (`ECSIM_WALL_RELAX_STEP step removed cumulative remaining`, Gaussian NORM); an increase stops the run. |
| `periodic_axes` | `y`, `z` or `y z`. The electric masters of the two faces of a periodic axis are identified through the solver's per-axis periodic keys and stay free; the comoving drift filter wraps instead of mirroring; markers leaving through a periodic face re-enter at the opposite face: the mover deletes them as before, its exit observer in the driver records them with the end point moved by one box width, and they are re-inserted on the owner rank before the next deposit (all-gather as for reservoir arrivals; `WALL_PERIODIC_STEP step electrons protons`). Reservoir flights are wrapped the same way. A face of a periodic axis may not appear in `reservoir_faces`, `characteristic_faces`, `refill_faces`, `relax_faces` or in `ghost`/`prescribed` of `bounded_magnetic`. Receipt `ECSIM_WALL_PERIODIC_V1 axes= fixed_wall_nodes= electric_masters=`. |

Limits: `relax_*` and `periodic_axes` need `method = native-constrained-amr` with `field_partition = distributed`
or `replicated` (`owned` is refused), and `periodic_axes` the uniform chart (`refined_width_km = 0`). `x` cannot be
periodic. Ranges: layers 1–16 and under half of `base_cells`; `relax_electric` 0–1; `relax_magnetic` 0–0.1.
`refill_faces` and `periodic_axes` delete and re-create markers, so they are refused together with the population
observer (`population_observer_steps`) and `population_experiment`.

Status (2026-12-29, `test_output/srcMoonPlasma/production_20261223/MOON_WALL_FIX_RESULTS.md`): with the MU6 set-up,
64 markers, 100 s and one seed, `refill_faces` (3 layers), `relax_faces` (6 layers, electric 0.1, magnetic 0.05) and
`periodic_axes = y z` each removed the wall-layer growth (largest wall-layer rms / interior 1.07, 0.99 and 1.03 at
100 s, against 4.38 without a treatment). None made the interior noisier, and the wake readings matched the untreated run. All three are
**recommended**. Differences, report only:
- **Refill:** +18 % time per step; excess at start-up until about 35 s.
- **Relaxation:** +71 % time per step. The field inside its band is damped by design, so the band is not solution.
  It also lowers the E noise far from the walls about four-fold.
- **Periodic:** +3 % time per step. The Moon then has images every box width in y and z.

Tested settings, one treatment per run, each added to the MU6 deck of [Choosing the set-up](#choosing-the-set-up):

```text
! refill
refill_faces = y-min y-max z-min z-max
refill_layers = 3

! relaxation
relax_faces = y-min y-max z-min z-max
relax_layers = 6
relax_electric = 0.1
relax_magnetic = 0.05

! periodic y and z; also reservoir_faces = x-min x-max and, in bounded_magnetic: ecsim, ghost = x-max
periodic_axes = y z
```

`check_sizing.py` does not count refill markers. A refill run is checked with `tools/refill_ledger_check.py` of that
campaign. The runs used `bin_wallfix2/amps` (sha256 68eba589a229…), built from the scratch tree
`AMPS_wallfix_20261228`; the code files of this checkout are byte-identical to that tree (moved 2026-12-29).

## Local verification

From the AMPS root, build the independent boundary checks with

```sh
c++ -std=c++17 -O2 -Wall -Wextra -pedantic -Isrc/pic \
  srcMoonPlasma/tools/check_boundaries.cpp -o /tmp/lunar-boundary-check
/tmp/lunar-boundary-check
```

The checks compare exact face area and tangential trace work on uniform and mixed meshes, reservoir flux and velocity quantiles against independent formulas and quadrature, and first-face classification against known paths. A separate one-dimensional midpoint vacuum pulse screens normal-incidence reflection. Long-duration three-dimensional wave return and loaded-wake sensitivity still need qualification. Time-dependent incident fields also require their own discrete Faraday and magnetic divergence checks.
