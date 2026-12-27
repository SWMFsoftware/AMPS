# GOCE physical sensitivity at fixed states

Round 4B reevaluates density and composition using all 64 independently
seeded, six-rank trajectories from Round 2A. The reference cases
`two-orbits-013`, `025` and `038` use the archived seven-gas normal-flux,
Mersenne Twister N500 build and a uniform DRIA law at 400 K with
convention-A coefficient 0.82. The nominal mesh has 300 triangles.
The 50 counterfactual atmospheres come from the unchanged two-orbit
NRLMSIS 2.1 input deck. The response holds the gas temperature,
mesh-frame velocity, geometry, time step and wall settings fixed at
each reference state. The archive audit uses model conditions and
force outputs from the earlier arc. The October 30 candidate remains
outside the experiment. [Round 2A protocol](GOCE_PUBLICATION_ROUND2A.md)
· [Input deck](../input/goce-flight/flight-two-orbits-50.in)

## Physics and uncertainty

With collisionless transport, the expected contribution of each
species is proportional to its reservoir number density when the
wall kernel and every other input stay fixed. A species retains
this weighting through all repeat impacts. For each target mixture
convert number densities to mass fractions using the archived
masses. Apply three scenarios per reference state.

| Scenario | Multiplier on the force of species \(i\) |
| --- | --- |
| Composition at fixed mass density | Target-to-reference mass fraction ratio for species \(i\) |
| Mass density at fixed composition | Target-to-reference total mass density ratio for all species |
| Mass density and composition | Target-to-reference number density ratio for species \(i\) |

The tool audits the native windows and sums the three Cartesian
species components to the native total before projecting along the
relative gas velocity and the spacecraft's inertial flight tangent.
Positive drag is force along the gas velocity. Positive deceleration
is minus along-track acceleration, calculated using the archived
spacecraft mass. Use \(F_{\rm drag}/q\) for effective drag area, with
\(q=\rho |\mathbf U|^2/2\) recomputed at the target density when that
density changes. Pure density scaling changes force and deceleration
by the same factor and cancels in effective drag area.

Pool the three equal 1,000-move windows W1–W3 within each trajectory
before reweighting. Form counterfactual and native contrasts with
the same sampled species contributions. The Student intervals are
pointwise and use independent seed means. The species covariance
matrix gives the same paired variance as the seed-level contrasts.
This retains covariance across species, windows and mixtures.
The spread across the 50 selected atmosphere states describes the
modeled range. It supplies no calibrated atmosphere error budget.

## Corrected-inflow results

The re-audit accepted all 64 linked trajectories. The largest
absolute departure in reconstructing any native Cartesian force
component was 9.37 × 10⁻¹⁷ N. The nominal ensemble means agree with
the Round 2A report. Four focused tests check mass-fraction
normalization, exact drag-area cancellation under density scaling,
paired covariance, and the complete 50-case roster.

| Reference | Seeds | Nominal deceleration (µm/s²) | Composition-only span (%) | Density-only range of change (%) |
| --- | ---: | ---: | ---: | ---: |
| 013 | 28 | 11.373752 | 1.836 | −24.49 to +57.87 |
| 025 | 12 | 8.603192 | 2.053 | −0.88 to +107.23 |
| 038 | 24 | 11.213015 | 1.750 | −22.62 to +61.77 |

The sampled lowest and highest composition-only ensemble means
occur at mixtures 032 and 040 for all three reference states. The
span is descriptive because its endpoints were located from the
scenario values. The earlier documented mixture swap 022 to 028
gives the following corrected drag-area contrasts with paired
pointwise 95% intervals. Each contrast holds the reference state
fixed, including its density.

| Reference | Change in effective drag area (m²) | Pointwise 95% interval (m²) |
| --- | ---: | ---: |
| 013 | −0.002236 | −0.002326 to −0.002146 |
| 025 | −0.002575 | −0.002693 to −0.002458 |
| 038 | −0.002185 | −0.002282 to −0.002088 |

[Report](../test_output/srcOrbiter/goce-publication-r4b-20261224/report/report.json)
· [All counterfactuals](../test_output/srcOrbiter/goce-publication-r4b-20261224/report/counterfactuals.csv)
· [Species covariance](../test_output/srcOrbiter/goce-publication-r4b-20261224/report/species-covariance.csv)
· [Sensitivity figure](../test_output/srcOrbiter/goce-publication-r4b-20261224/report/fixed-state-sensitivity.pdf)

## Scope of the physical sensitivity evidence

| Effect | Existing evidence and applicability |
| --- | --- |
| Density and composition | The present corrected DRIA estimate adds independent-seed precision at three reference states. The earlier six-wall study retained 50 references and one trajectory per reference. Its particle-impact uncertainties and legacy inlet remain historical. A density-dependent wall kernel requires a new solution. [Earlier F1 study](STATUS.md#f1-atmospheric-composition-sensitivity) |
| Wind, speed, flow direction and neutral temperature | The older F2 gas-state substitutions and HWM14 vectors are controlled sensitivity studies. Their force estimates use the legacy inlet. A legacy correction can respond to speed or gas temperature as well as the physical driver. HWM14 altitude-convention uncertainty also remains. [Controlled F2 inputs](GOCE_CONTROLLED_INFLOW.md) · [HWM14 experiment](GOCE_HWM14_WINDS.md) · [Inlet review](GOCE_SCIENTIFIC_REVIEW.md) |
| Scattering, wall temperature and materials | The verified six-wall input provides prescribed control cases. The heterogeneous face assignments are implementation fixtures. A flight sensitivity result needs an epoch-dependent wall temperature or a documented perturbation, material mapping and compatible gas-specific parameters. [Wall controls and phase 2 design](GOCE_PHASE2.md) |
| Geometry | Exact planar projection and the native raster have been compared, and the 300-triangle geometry is shared with the cross-code benchmark. Geometry uncertainty and force sensitivity to tessellation or a separately verified vehicle shape remain open. [Projection study](GOCE_PROJECTED_AREA.md) · [Common geometry](GOCE_COMMON_GEOMETRY.md) |

## Reproduction

Run from the repository root using a fresh destination. The tool
reopens the frozen Round 2A inputs and force histories and exports
the tabular data, PDF, EPS and PNG. The analysis requires the
existing local Round 2A and two-orbit archives.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=test_output/srcOrbiter/goce-publication-r4b-replay
/usr/bin/python3 -B srcOrbiter/tool/goce_publication_round4b.py "$out"
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p test_goce_publication_round4b.py -v
```

## Direct F2 gas-temperature diagnostic

The freeze uses the first scheduled corrected `013-r01` trajectory
as the nominal member and its exact six rank seeds 2016000000–2016000005
in the additional run. The donor is the documented F2 selection
`two-orbits-025`, increasing the neutral gas temperature from
932.441081822355 to 1028.3333072214864 K. The solver deck differs in
exactly this one value. The sampled interval, cut-surface mover, N500
setting, initial empty domain, mesh, 400 K DRIA wall, species and
their densities, Cartesian gas velocity and characteristic speed
used for the time step each retain their fixed 013 value. The primary
comparison uses W1–W3, with all original output windows retained.
[Original F2 design](GOCE_CONTROLLED_INFLOW.md)
· [Frozen corrected plan](../test_output/srcOrbiter/goce-publication-r4b-f2-temperature-20261224/plan.json)

The unchanged N500 rule sets weights from the reservoir's inward
arrival rates. The new temperature therefore changes the species
weights even at identical number densities. At startup the native
time step reproduced 3.562786 × 10⁻⁶ s in all seven gases. Particle
weights increased by 0.792–2.910%, including 1.217% for O. The
largest relative difference from an independently integrated six-face
truncated Maxwellian rate was 1.16 × 10⁻⁷. The different weights also
affect finite-sample behavior at fixed N500. Individual arrivals and
wall draws can diverge after the temperature changes despite using the
same seed identifiers. One pair provides a mechanism check with
descriptive window differences. Population inference requires
additional independent trajectory pairs.
[Startup weights](../test_output/srcOrbiter/goce-publication-r4b-f2-temperature-20261224/startup-weights.json)

The worker began at 22:02 CST on December 24, using logical CPUs
20–25 and niceness 12. Their sibling CPUs are 2–7. Other work on
those siblings can affect elapsed time. The plan records physical
core identity and the worker checks all six MPI ranks before starting.
At this checkpoint the paired force report awaited native completion.
[Launch record](../test_output/srcOrbiter/goce-publication-r4b-f2-temperature-20261224/run-manifest.json)
· [Focused tests](../test_output/srcOrbiter/goce-publication-r4b-f2-temperature-20261224/focused-tests.log)

To reproduce with the same hardware allocation, reserve the recorded
logical CPUs and use a fresh archive. This is a replay of the one
prescribed pair. The worker writes the force report after the full
native window audit.

```bash
out=test_output/srcOrbiter/goce-publication-r4b-f2-temperature-replay
driver=srcOrbiter/tool/goce_publication_round4b_temperature.py
/usr/bin/python3 -B "$driver" prepare "$out"
/usr/bin/python3 -B "$driver" start "$out"
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p test_goce_publication_round4b_temperature.py -v
```

### Completed temperature result

The corrected-inflow temperature run finished at 22:28 CST on
24 December 2026 and passed its native audit in 1,547.2 s.
Raising the gas temperature from 932.4411 to 1,028.3333 K
at fixed density, composition, bulk flow and wall raised mean
W1–W3 along-track deceleration from 11.38806 to 11.54487 µm/s².
The change was +0.15681 µm/s² (+1.377%). Effective drag area
increased from 3.935845 to 3.990031 m². This is a single paired
mechanism test. An independent readback reproduced its result
JSON and paired-window CSV byte for byte.
[Native report](../test_output/srcOrbiter/goce-publication-r4b-f2-temperature-20261224/report/report.json).
