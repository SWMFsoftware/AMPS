# Bastille Day sensitivity to earlier swept plasma

The source data admit an earlier **conditional** piston start. At the last fitted LASCO position, the 1,280-cell calculation carries **7.368 g/Wb** between the trial contact and the detected compression centroid. Resetting the plasma to ambient at the same epoch leaves **2.384 g/Wb** in the same shell. Over the next 64 minutes the lower-contact case has two compression zones when it carries the earlier plasma, and its outer detected compression is over seven solar radii farther out than in the reset. The upper-contact cases have similar final centroid positions despite a 46% mass difference in the common shell. The resulting plasma histories remain **SKIP** for event admission.

## Comparison design

The [fitted LASCO prefix](BASTILLE_LASCO_RECONSTRUCTION_WORKING_PAPER.md) gives C35/45 apex radii of 6.843, 11.462 and 15.777 solar radii at approximately 10:44:52.545, 11:08:58.808 and 11:33:43.337 solar UTC on 14 July 2000. Here each apex is a trial *material contact*. Both post-join [optical alternatives](BASTILLE_CANDIDATE_PISTON.md) extend from 15.777 solar radii to the 12:38:04.302 solar UTC endpoint. The contact identity remains unresolved.

The simulation uses the production `PlanarPistonSolver` in radial spherical geometry and the shared cubic Hermite history evaluator. The nominal ambient density, pressure and radial field scale as $r^{-2}$, with a 600 km/s radial wind. The initial isothermal driving terms act as fixed functions of radius in both ambient and shocked cells. The piston starts at the ambient speed. Interior knot velocities are harmonic means of adjacent contact secants, including at the join. This means the prefix interpolation can differ near the join between the two optical alternatives. The reset arm changes the cell density, pressure, velocity and energy inventory to the original ambient profile at the join. Its inner boundary node starts with the prescribed, generally faster piston velocity. All other reset nodes begin at the ambient velocity, which supplies a controlled startup transient. The investigated intervention includes this reset of the interior velocity as well as the thermal and material histories.

| Arm | Start | Initial volume | Evolution through the join |
|---|---|---|---|
| Carried | 10:44:52.545 solar UTC | Prescribed radial ambient | Retain the same Lagrangian state, the cumulative signed work ledger and both moving material boundaries |
| Ambient reset | 11:33:43.337 solar UTC | Prescribed radial ambient at the common contact and outer face | Impose the carried arm's post-join contact and outer-boundary kinematics exactly |

The moving outer face is common to both histories from the join, at 60 solar radii on that cut. Both arms start with evenly spaced material faces over their own initial domains. Refinement reduces discretization effects, including differences in cell placement on the comparison cut. Each arm has impermeable material boundaries. The field is purely radial, with conserved magnetic flux $\Phi=\Delta\Omega\,r_{\rm ref}^2 B_{r,{\rm ref}}$, so the numerical column tracks one prescribed radial flux label. An observed field-line trace through the ejecta is still needed. The local work ledger includes kinetic, thermal and radial magnetic energy and carries the piston work, outer pressure work, body force work, volume heating and radial magnetic work as distinct operands.

Compare each pair at the same heliocentric epoch and over the same physical shell, bounded by the common contact and the *carried* compression centroid. Sum the retained material mass using the exact spherical fraction of any clipped cell. Diagnostic shell momentum and kinetic energy use cell-centred velocity. Global energy conservation uses the solver's native staggered ledger. For a single detected zone the receipt also compares the contact-to-own-centroid mass per flux with the integral of the nominal swept wind on that ray. In this ambient, $\rho/B_r$ is constant, so the expected swept load since the conditional start is $(\rho_{\rm ref}/B_{r,{\rm ref}})[r_s(t)-r_c(t_0)-U(t-t_0)]$. The zero initial load belongs to this model initialization. The observational load before 10:44:52 remains unknown. An early transient or unresolved detector feature can make the centroid a poor collecting boundary. Shock identification and fast-branch status require separate evidence.

## Results at 1,280 cells

Final denotes 12:38:04.302 solar UTC. The two mass and thermal columns in each pair use the same shell at their named epoch. Radii and counts are the shock detector's raw compression-zone diagnostics.

| Trial contact | Arm | Join shell mass, g/Wb | Join shell thermal energy, GJ/Wb | Final shell mass, g/Wb | Final outer compression, solar radii | Final detected zones | Final raw compression |
|---|---|---:|---:|---:|---:|---:|---:|
| Lower | Carried | 7.368 | 7.011 | 15.093 | 32.078 | 2 | 4.0003 |
| Lower | Ambient reset | 2.384 | 0.0181 | 10.110 | 24.862 | 1 | 3.9539 |
| Upper | Carried | 7.368 | 6.915 | 16.089 | 33.355 | 1 | 4.0874 |
| Upper | Ambient reset | 2.384 | 0.0181 | 11.044 | 33.388 | 1 | 4.1238 |

The lower-carried outer centroid stays at 32.05–32.08 solar radii across 320, 640 and 1,280 cells, while the lower-reset centroid stays at 24.86–24.91. The upper-carried final centroid stays at 33.35–33.36 solar radii. Its own-cut mass per flux differs from the integrated nominal sweep by 0.063% at 1,280 cells. The upper-carried final raw compression decreases from 4.4053 to 4.1770 to 4.0874 as resolution increases. At the join it decreases from 4.1946 to 4.0974 to 4.0414. These are finite-resolution diagnostics from the same detector. They quantify sensitivity to carrying a conditional prefix versus resetting its plasma. A physical trajectory and the amount of plasma already swept by the first epoch remain unresolved.

The largest absolute energy residual divided by the sum of absolute ledger terms in the full six-pair matrix is **5.364 × 10⁻⁴**, falling to at most **8.936 × 10⁻⁵** across the finest pair cases. The exact shell-mean initialization gives an analytic column mass preserved to relative tolerance $10^{-12}$ in each history. The registered verification tests both 320-cell pairs, including analytic ambient mass at the reset cut with an explicit partial-cell bound, positive inherited work and excess mass at the common join, matched boundaries, finite support, and refusal to advance beyond the last knot. The relative energy tolerance for the conditional fixture is $10^{-3}$ of the absolute ledger operands. Before admitting the pilot, the contact and the compression must refer to the same independently supported shock history. The time-dependent field and pressure and the mass at the earliest cutoff still matter.

## Replay and evidence

From the AMPS root, use a fresh directory. The campaign verifies the archived inputs against hashes in the [design](bastille_moving_shock/piston_prehistory_v1.json) and its separately pinned [extension manifest](bastille_moving_shock/candidate_piston_v1.json). The registered test uses the same small frozen numerical fixture without requiring external archive storage.

~~~sh
bday_prehistory=$(mktemp -d test_output/srcSEP/bastille-piston-prehistory.XXXXXXXX)
bday_dir=srcSEP/validation/physics/bastille_moving_shock
/usr/bin/python3 -B "$bday_dir/run_piston_prehistory.py" "$bday_prehistory/final"
/usr/bin/python3 -B "$bday_dir/plot_piston_prehistory.py" "$bday_prehistory/final" \
  "$bday_prehistory/final/prehistory.png"
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --only bastille-piston-prehistory --output-dir "$bday_prehistory/registered"
~~~

[Campaign receipt](../../../test_output/srcSEP/bastille-piston-prehistory.izlrBG36/final/receipt.json) · [Trajectory and inventory figure](../../../test_output/srcSEP/bastille-piston-prehistory.izlrBG36/final/prehistory.png) · [Registered verification, one PASS](../../../test_output/srcSEP/bastille-piston-prehistory-checks.BOq6IMw1/registered/run_all_test.json)

## Refinement and contact acceleration sensitivity

Repeat the paired histories at 1,280 and 2,560 radial cells. Change only
the contact speed at the first optical knot after the join, at
12:09:21.759 solar UTC. Use the nominal harmonic-mean derivative and
multipliers of 0.75 and 1.25. In the lower path these give 1,034.0,
1,378.7 and 1,723.4 km/s. In the upper path they give 1,992.5,
2,656.7 and 3,320.9 km/s. All positions, times, earlier derivatives,
outer-boundary motion, initial wind and thermal model remain fixed
within each comparison. The analytic minimum of the velocity polynomial
must be positive on every segment. These multipliers probe sensitivity
of the forcing between observations and carry no observational
probability weights.

The optional diagnostics publish `cells.csv` and `zones.csv` at every
stored epoch for both arms, using SI quantities on the trial's Sun-centred
radial ray. Each cell row gives its inclusive zero-based index
`cell`, radial faces, centre, density, radial velocity, thermal
pressure, radial magnetic field, artificial pressure and total physical
pressure. A zone is a contiguous run with artificial pressure divided
by total pressure strictly greater than 0.02. Zone rows contain the
zero-based radial order `zone`, inclusive index interval, pressure-weighted
centroid `radius_m` and the maximum pressure ratio. Epochs use the
elapsed-second clock in the candidate-piston deck. Epoch group identity
is the pair `(arm, epoch_s)`. A timeline cut with zero detections has no
zone rows. Index intervals describe one snapshot and carry no tracking
identity between snapshots. The zone count and outermost centroid agree
with the existing solver detector, and the runner independently checks
the contiguous runs against the serialized cells. The historical
timeline and knot profiles retain their format.

~~~sh
bday_dir=srcSEP/validation/physics/bastille_moving_shock
bday_followup=$(mktemp -d test_output/srcSEP/bastille-piston-followup.XXXXXXXX)
/usr/bin/python3 -B "$bday_dir/test_piston_acceleration_sensitivity.py" -v
/usr/bin/python3 -B "$bday_dir/run_piston_prehistory.py" "$bday_followup/diagnostics" \
  --verify --diagnostics --cells 320 640
/usr/bin/python3 -B "$bday_dir/run_piston_prehistory.py" "$bday_followup/nominal" \
  --diagnostics --cells 1280 2560
/usr/bin/python3 -B "$bday_dir/run_piston_prehistory.py" "$bday_followup/lower-knot-speed" \
  --diagnostics --cells 1280 2560 --late-speed-scale .75
/usr/bin/python3 -B "$bday_dir/run_piston_prehistory.py" "$bday_followup/higher-knot-speed" \
  --diagnostics --cells 1280 2560 --late-speed-scale 1.25
~~~

At 12:38:04 solar UTC, the 2,560-cell runs give the following radial
compression centroids in solar radii. Where an arm has two centroids,
both are listed in radial order.

| Contact path | Post-join knot speed multiplier | Carried plasma | Ambient reset |
|---|---:|---:|---:|
| Lower | 0.75 | 24.706, 32.081 | 24.826 |
| Lower | 1.00 | 24.724, 32.081 | 24.854 |
| Lower | 1.25 | 24.863, 32.081 | 24.907 |
| Upper | 0.75 | 31.854, 34.027 | 32.205, 33.757 |
| Upper | 1.00 | 33.355 | 33.386 |
| Upper | 1.25 | 34.041 | 34.385 |

At the final cut the lower carried path retains two regions under all
three forcing histories. Its outer radius differs by less than
0.000001 solar radii among the three fine controls, while the inner
radius spans 0.156 solar radii. The onset time of multiple detections
also changes. The upper carried path with reduced knot speed retains
two regions to the end. In the upper nominal and increased-speed runs
the detector returns to a single region before the endpoint. Both
resolutions give the same final counts and ordered terminal radii
that differ by at most 0.009 solar radii in each matched comparison.
The retained-to-reset mass ratio at the join is 3.096 on the fine grid.
The largest fine-grid relative energy residual is $4.7122\times10^{-5}$.

Terminal position agreement across resolutions supports the comparison
of these prescribed histories. The terminal zone structure of the upper
case depends on unconstrained acceleration between observations, and
the detector alone leaves the individual fast-shock jumps unresolved.
The 2,560-cell study leaves physical event admission **SKIP**.

The expanded verification with full diagnostics preserved all eight
320- and 640-cell timeline and knot-profile CSVs byte for byte against
the archived study. The two added acceleration tests check fixed
positions, fixed pre-join derivatives, the analytically expected
midpoint displacement and rejection of invalid or reversing forcing.
Both 320-cell pairs exported profiles under ASan and UBSan. The leak
detector was disabled after it reported an incompatibility with the
traced sandbox.

[Nominal refinement receipt](../../../test_output/srcSEP/bastille-piston-stream-b-refined-20261217/receipt.json) · [Reduced knot speed receipt](../../../test_output/srcSEP/bastille-piston-stream-b-slow-20261217/receipt.json) · [Increased knot speed receipt](../../../test_output/srcSEP/bastille-piston-stream-b-fast-20261217/receipt.json) · [Full diagnostic export verification](../../../test_output/srcSEP/bastille-piston-stream-b-diagnostics-20261217/receipt.json) · [Registered regression, five PASS](../../../test_output/srcSEP/bastille-piston-stream-b-registry-20261217/run_all_test.json) · [ASan and UBSan receipt](../../../test_output/srcSEP/bastille-piston-stream-b-asan-ubsan-20261217/receipt.json)
