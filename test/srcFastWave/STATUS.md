# Fast-wave optimization implementation and evidence

## Standalone solar wind–Moon pilot, 2026-12-17

L1–L4 provide a standalone AMPS application, SI runtime normalization
and a selectable fixed 2:1 patch, per-face plasma reservoirs and
characteristic field boundaries, and scientific sampling. The pilot
uses the bounded native or composite nodal field solve, conservative
AMR particle weights and trajectory absorption. Surface charge is
recorded diagnostically. The existing comoving source is retained and
Gauss relocation stays off.

The compact sphere suite records seven PASS results, including both
solvers with each field closure. The maximum scaled residual was
`4.50e-11` and the maximum work defect was `1.14e-17`. The
characteristic runs closed their particle ledgers and had equal
species contact counts across solvers. Both solvers also passed a
two-rank, two-worker MPI/OpenMP smoke. A rebuilt legacy wind run
matched the archived iteration counts, tuple hashes and impact counts.
Its final field snapshot differed by at most `3.94e-16` in NORM.

The open-field sphere tests at 120 pushes passed the numerical checks
in both the 13,584 and 27,168 km boxes at fixed physical grid spacing.
At 12 s the wake RMS magnetic perturbation was 1.12 and 1.20 nT,
respectively. The same wake mask held five and one ion markers. The
density difference remains unresolved at this population. The two
launches use different marker draws, and neither run spans a wind
transit. They serve as a box-size sensitivity screen.

The pilot is ready for reduced development runs. Physical-scale and
duration convergence, observational comparisons, production restart
and self-consistent surface charging remain open.

[Application and setup](../../srcMoonPlasma/README.md) ·
[Verification report](../../test_output/gc_pic/moon-plasma-pilot.fqJ0A75S/REPORT.md)

## Bounded lunar wind comparison, 2026-12-17

All 14 linked cases passed, covering 12,040 steps. The largest
relative field residual was 4.50e-11 against the 1e-10 limit. The
largest absolute work defect was 1.14e-16 against the 2e-11 limit.
The cases use comoving current, Gauss relocation off, a fixed 2:1
patch, and reduced light speed and mass ratio.

| Check | Result |
|---|---|
| 100 s endpoint sphere | Outlet ion speeds were 266.88 km/s with constrained native and 266.56 km/s with composite nodal. The archived external solver gave 266.04 km/s. |
| 100 s composite empty control | Outlet ions retained 299.24 km/s. Subtracting the empty-domain vector field from the sphere field cell by cell gave 4.00 nT RMS in the wake region. |
| 100 s trajectory absorption | The native and nodal outlet ion speeds were 272.55 and 272.65 km/s. Both runs closed the signed collection ledger and had zero interior markers at the scored endpoints. Relative to endpoint absorption, they collected about 6.6% fewer markers and wake magnetic RMS fell by 24–26%. |
| Boundary sensitivity | Outlet-only prescription gave 265.49 km/s at 100 s against 266.88 km/s for all faces. At 2 s, doubling the body-free domain at fixed patch size changed wake magnetic RMS by 0.0020 nT. |
| Particle population | Four paired seeds at 8 and 16 markers per fine cell per species gave mean wake ion densities of 4.66% and 3.22% of upstream. The paired change was −1.43 ± 2.82 percentage points at 95%, with an exploratory paired t interval. The respective density ranges were 3.0–6.8% and 2.3–4.2%. |

The pinned-wall surrogate measured about 100% reflection in its small
box and 0.034% or less in the doubled box during the declared window.
The delayed return and the 2 s linked comparison leave long-duration
boundary sensitivity open. The 16-marker smoke verified twice the
launch count, the same represented mass and identical initial fields.
Both solvers agree closely on outlet speed. The wake density varies
across seeds, and the trajectory arm has no matched external
first-contact reference. Retained charge is diagnostic. These
numerical checks use no observations.

[Campaign and replay commands](P3_LUNAR_DEVELOPMENT.md#bounded-magnetic-wake-comparison) ·
[Contract and evidence](../../test_output/gc_pic/lunar-qualification.RhVbtPxz/CONTRACT.md) ·
[Final scores](../../test_output/gc_pic/lunar-qualification.RhVbtPxz/results.json)

## Bounded magnetic sampling on fixed AMR, 2026-12-17

The isolated outlet test identified the wall magnetic sample as the
main contributor to the late slowdown in this reduced wind case.
Prescribing the outlet alone recovered 272.9 km/s downstream ion speed
at 100 s. Changing only the coarse–fine reconstruction gave 36.7 km/s.
Both settings are independently selectable. The defaults remain
`interior-average` and `constrained`.

With the integrated options on all six faces and both levels, the
constrained native solver reached 266.88 km/s at 100 s against 40.84 km/s
with the same executable and default settings. Mean GMRES columns fell
from 70.45 to 53.19 per push. The two plasma histories differ, so these
counts do not establish a solver speedup. The combined case had only
52 ion markers in the wake measurement region.

Both bounded solvers completed the paired 10 s tests. With both options
enabled they agreed on every cell's particle counts and differed by at
most 3.96e-14 in normalized field components. The two-rank regression
passed all 20 checks and the four-rank campaign passed 32 cases. In
that campaign constrained native ran the integrated options to 100 s.
The follow-up above extends the 100 s check to composite nodal.
[Settings](../../src/pic/ecsim/SETTINGS.md#bounded-magnetic-sampling) ·
[Isolated comparisons](../../test_output/gc_pic/lunar-wake-attribution.HfdSRLa6/REPORT.md) ·
[Integrated tests](../../test_output/gc_pic/bounded-magnetic.YapvSGaq/REPORT.md)

## Matched 100 s lunar absorber comparison, 2026-12-17

Both AMPS endpoint cases and both external sphere and wind controls
completed 1,000 steps and passed their numerical checks. The AMPS
native and composite endpoint cases collected 65,379 and 65,413
markers, within 0.3% of the external count of 65,236. Wake magnetic
perturbation RMS reached 11.54 and 11.99 nT in AMPS against 3.84 nT
in the external reference. Subtracting the paired empty-box fields
gave 11.49, 11.92 and 4.09 nT, respectively.

At the outlet, the AMPS sphere arms had 1.85–1.88 times the incoming
density and 38–42 km/s flow along the wind. The external sphere case
had 0.85–0.90 times the incoming density and 266–270 km/s flow.
The two AMPS first-contact arms also showed a strong late wake.
The matched controls use reduced physical parameters, a fixed 2:1
patch and diagnostic-only charge collection. The magnetic sampling
tests above follow up on the late downstream discrepancy.
[Comparison report](../../test_output/gc_pic/lunar-fleks-100s.tVsjaRXe/REPORT.md)

## Lunar wind development, 2026-12-17

The translating-mesh electrostatic experiment advances live electrons
and ions and checks the endpoint charge against the integrated current.
There were 13 PASS and 5 FAIL results in the expanded sweep. The mixed
mesh passed at `ωₚΔt = 0.35`, including 80 face crossings and the omitted
current detector. At `ωₚΔt = 1` the paired frame difference narrowly missed
its limit. At `2, 3.75, 7.5` the mixed mesh did not converge to the orbit
equations. The uniform oscillator passed through `7.5`.

The electrostatic particle feedback experiment passed six healthy runs
and detected both stale deposition faults on the exported AMPS charts.
The narrower exterior fit reduced the dipole force error on common
probes from 8.35% to 4.60% on the centred chart and 12.98% to 5.65% on
the shifted chart. The wider fit raised the centred error to 14.82%.
These are local force measurements with an imposed shell and a live
witness, including the electric response to its own deposited charge.

The one-dimensional wave screen resolved the reflection from fixed
electric walls. Doubling the box delayed the reflected packet past the
65-unit test window. In the linked wind, the original two-chart velocity
filter rejected the enlarged box with a fixed-size central patch. The
updated geometry detector passes the local controls for both boxes and
still refuses shifted and incomplete patches. All four patched 20-step
body-free runs passed the linked checks. Both solvers matched all 7,680
common startup cell records exactly when doubling the box. After 2 s,
the largest change in magnetic perturbation RMS across the common
regions was 0.00206 nT. This covers the short box-size comparison.

Both bounded solvers passed the 100 s absorber and empty-box numerical
checks with trajectory absorption, independent fine-weight loading and
the original comoving source. The retained charge is diagnostic. The
native and composite sphere runs collected 61,000 and 61,006 markers.
They reached 10.03 and 11.16 nT magnetic perturbation RMS in the common
wake region, compared with 2.05 nT in both empty boxes. The larger
late wake signal and solver spread warrant checks of timestep, particle
loading and boundary sensitivity over the full duration.
[Test cards](P3_LUNAR_DEVELOPMENT.md) ·
[Four-stream campaign](../../test_output/gc_pic/lunar-next-four.qyKvyQ3r/REPORT.md)

## P3 scalar preservation, restart, and current prototypes, 2026-12-17

The opt-in scalar constraint experiment passed the two short linked
controls. The largest weak-charge error was `7.89e-15` of gross
incident charge. The native 4,096-step centred and 8,192-step shifted
holds both passed, with peak weak-charge errors of `9.44e-15` and
`7.77e-15`. Both composite holds also passed, with peak errors of
`9.21e-15` and `7.99e-15`. The prescribed
restart stores the constrained field coefficients and contact epoch.
All 16 prescribed resumes passed across the two field routes and one-
and four-rank layouts, including eight trajectories with a retained hit.
Six checkpoint rejection controls passed. This verifies the prescribed
fixture checkpoint. Production plasma restart remains open.

The reciprocal surface fit passed its four offline charge and work
checks. The narrower support reduced dipole RMS from 19.70% to 2.73%
on the centred patch and from 24.18% to 6.97% on the shifted patch
on common probes. Its shifted probe coverage was 99.80%. The wider
support covered all sampled points. The moving-coordinate periodic
prototype passed prescribed continuity, Gauss, wave phase and energy
checks. The self-consistent particle coupling and AMR transport for
these prototypes remain open. Gauss particle relocation stays OFF and
the production comoving selection is unchanged.
[Four-workstream report](../../test_output/gc_pic/p3-sphere-four-streams.cIoA5gCg/REPORT.md)

## P3 sphere follow-up, 2026-12-17

The S-D driver now supports 512 normalized time units of quiet evolution
after a prescribed impact. The independent scorer passed two archived
controls and both checks on the rebuilt executable. Four long histories
started for the constrained native and composite nodal routes on centred
and shifted patches. The enriched field and retained-source checkpoint
round trips remain open.

The centred native run completed the 4,096-step hold and failed the
weak-charge limit. The error reached `2.17e-11` of gross incident
charge against `2e-12`. The transient energy bound held and the
absorbed charge tally stayed fixed. An independent endpoint comparison
traced the drift to the scalar part of the field state. The other three
holds were still running when this entry was recorded.

Exterior-side quadratic recovery reduced the parent centred-patch
dipole RMS error from 19.18% to 2.56% in the fixed exterior band.
On the refined shifted patch it reduced the error from 16.69% to 2.30%.
The offline fit uses the existing Poisson potential and changes only
its sampled gradient. A fit on the final impact interval cannot recover
drift transport omitted on earlier steps. A paired reference-path source
closed the field change due to absorption but inherited the absolute
charge error of the comoving control. The constant-velocity coordinate
identities passed the continuum Fourier checks. Discrete implementation
and bounded wind stability remain open. Gauss relocation stays OFF and
the production comoving selection is unchanged.
[Campaign evidence](../../test_output/gc_pic/p3-sphere-followup.zWPv15el/REPORT.md)

## P3 prescribed insulating sphere, 2026-12-17

S-A passed 60 compact shell comparisons and detected all three planted
charge faults. The largest step-zero field error against the independent
Poisson reference was `1.88e-12` in the electric energy norm. The separate
far-region factor-of-two refinement gate passed 5 of 20 checks. The
centred chart missed it on both sides. The shifted chart passed on the
coarse side and missed it on the fine side. The smooth-region factor-of-1.5
screen passed on both meshes.

S-B passed 217 prescribed laboratory or split histories and six planted
faults. Laboratory and split delivery retained charge on the compatible
field rows to within `4.56e-13` of gross test charge. All 25 all-relative
controls produced the predicted signed loss with the correct contact tally.
The uniform-fine comparison shows that exact charge delivery still allows
substantial local field error when a contact is near a coarse–fine face.
Four existing B1 pulse controls also passed. These results verify the
prescribed fixture. Live feedback, production surface storage and restart,
and physical lunar field accuracy remain open.
[Test card](P3_SPHERE_PRESCRIBED.md) ·
[Campaign evidence](../../test_output/gc_pic/p3-sphere-ab.hao4XZHA/REPORT.md)

## P3 S0a split-source decision, 2026-12-16

Both constrained native and composite nodal reject the global split
source in the original-population staggered wind. All four 200-push
trajectories passed the independent field, source, work, supply and
owner certificates. Over pushes 151–200 the box ion mean fell from
about 299 km/s to 103–105 km/s and the electron temperature rose from
about 56,000 K to 1.60 MK. Both seeds on each solver exceed the
predeclared joint drag and heating thresholds. The actual split
scalar-gradient omission is zero. The two source faults triggered
the independent consumed-current detector.

Fine-population split cases, S0b, and the dependent wind contact and
sphere tests remain SKIPPED for this source. The comparison used the
body-free wind fixture with relocation OFF.
[Decision and reproducible evidence](../../test_output/gc_pic/p3-s0a-split.KvAhU7SJ/REPORT.md)

## P3 longer wind and boundary follow-up, 2026-12-16

The shared W5 and S0a controls run with correction OFF and the two
mapped labels 4101 and 4103. Both field paths begin with the original
mixed population. All four sealed 128-push W3a histories passed their
independent field and source audits and reached STOP. The full-domain
and inlet-collar conflict counts are 121/128 and 93/128 on label 4101,
and 122/128 and 92/128 on label 4103, for both field routes. The mixed
original-population shadow and live relocation arms remain skipped.

The original native solve reached its 300-column cap before push five
on label 4101. The revised native path applies exact constraint
elimination to the assembled electric rows and checks the original
saddle equations after recovering the multiplier. It passed the
previously blocked push within 156 columns. Both native labels use
the new binary for the paired long histories.

The independent S0a reducer passed the linked two-push OFF, launch
and continuing-inlet controls. Both seed-4101 and both seed-4103 OFF
trajectories completed 200 pushes and passed their independent
certification. The native 4101 retry reproduced the original W3a
classifications at every push in both regions. The calibration labels
203 and 307 passed on both solvers. Each solver froze all four OFF
histories before starting its full-length nulls. Both solvers passed
the paired S0a preflight with all four 200-push nulls per route. The
largest null change was 23.73% of its engineering size on both routes.
The controls cover the original population on the staggered clock.
Split-source trajectories and fine-population controls are separate.
The WK loaded-cavity matrix passed all eight signed amplitude
comparisons across both solvers, both mesh layouts and both MPI
layouts. Both planted faults were detected. The standalone periodic
preflight verified the odd and even curl nullities and the scalar
gauge on a seam-touching mixed chart. The linked uniform periodic
pilot passed four signed amplitude comparisons and preserved the three
constant electric harmonics. The mixed pilot passed eight launches
and detected an unrefined periodic image. The return detector passed
its manufactured controls. Resolved packet scattering, plasma wall
return and enlarged-box wind controls remain open.
The native, uniform composite and AMR composite analytic fast-wave
Table targets passed on the updated tree.

[Follow-up evidence](../../test_output/gc_pic/p3-wind-next.4DskBWTc/REPORT.md)

## P3 body-free AMR wind, Phases 0–3

The compact loaded field implementation runs through constrained native
ECSIM and composite nodal with the ordinary Lapenta mover. Its independent
checker passed 102 healthy nine-push runs and four planted field faults.
The source and charge-clock extension passed 32 linked compact cases with
known inflow, rim loss, escape and unchanged inventory. The existing
relocation transaction passed 192 routes per layout on one and four ranks.

The native, composite nodal and AMR composite nodal analytic fast-wave
Table targets passed before and after the development. Single-rank stock
wind runs with omitted or explicitly OFF correction gave bitwise-equal
outputs. Four-rank runs had
identical draw inventories and missed the strict bitwise check by at most
`1.26e-14` in solver units. A same-binary repeat confirms last-bit variation
under MPI.

The independent W3a audit passed all 50 pushes for both AMPS field
paths on the four-rank, original-population, seed-8054 wind.
For each path, the ideal move increased the forecast raw residual
on 45 of 50 full-domain requests and 46 of 50 inlet-collar requests.
Both decisions are STOP. Wind-scale shadow and correction ON are
SKIPPED for this comparison. Other seeds, populations and pilot
windows retain separate W3a decisions. The two-push S0a null replays
and local WK wall checks passed. S0a needs the 200-push statistical
controls before a split-source decision, and WK needs the linked
propagation and domain-size controls before physical wind admission.

[Proposal](../../src/pic/ecsim/P3_BODY_FREE_AMR_WIND_PROPOSAL.md) ·
[Execution evidence](../../test_output/gc_pic/p3-phase0-3.rbyTyQyz/REPORT.md)

## P3 fixed-AMR relocation development, 2026-12-15

Direct comparison of audited reference snapshots with the AMPS
scratch replay passed 30 level solves across the inflow and
dipolar-body controls. The largest relative arithmetic discrepancy
was below 7e-14 at the 1e-11 gate. Each pair's particle and field
checkpoint was bitwise identical between clean and audited builds.
Deletion and re-injection coverage remain open.

The AMPS compatible-charge fit passed 12 manufactured snapshot
combinations. The linked relocation transaction preserved signed
charge, velocity and destination ownership for 192 crossings on one
and four ranks. The four-rank case included 22 remote crossings.
Both layouts passed the sphere chord veto and rollback. The B1
bounded vacuum histories reproduced byte for byte through both
dispatches. The uniform four-rank relocation regression passed.

The bounded Maxwell paths still require live compatible field gathers,
consumed current and charge-history publication before the fit can run
against evolving plasma. The restart and charged-sphere response
cards remain SKIPPED.
[Test contract](p3_amr_reference/README.md) ·
[Results and reproduction](../../test_output/gc_pic/p3-amr-port.qeO8Uetp/REPORT.md)

## P3 fixed-AMR relocation port proposal, 2026-12-15

Revision 2 separates the AMPS scratch arithmetic card (R2a) from
direct FLEKS AMR parity (R2b). The development entry above gives
the current audit coverage. The proposed
fine-to-coarse preconditioner uses the uniform pilot's shift and
first-feasible stopping rule. Minimum movement stays an offline
reference diagnostic. Revision 2 also specifies level-crossing
rollback, restart fingerprinting and a common paired sampling phase.
The fresh external inflow and line-tied dipolar-sphere replays passed
both reference validators and all 260 masked solves. The two fresh
AMPS centred-patch prescribed-current baseline cases passed with
relocation OFF. Live particle relocation on AMR still needs the
mixed-mesh commit implementation and live compatible field coupling.
[Port proposal](../../src/pic/ecsim/P3_AMR_RELOCATION_PORT_PROPOSAL.md) ·
[Preflight results](../../test_output/gc_pic/p3-amr-port-preflight.pTlnqevJ/REPORT.md) ·
[Independent review](../../test_output/gc_pic/p3-amr-relocation-port-proposal-review.20261215T2038Z/REPORT.md) ·
[Review response checks](../../test_output/gc_pic/p3-amr-port-response.rgHDveqd/REPORT.md)

## P3 linked prescribed-current pulse, 2026-12-15

The opt-in B1 divergence-constrained field advance passed 96/96
healthy linked histories and 8/8 fault controls through the two bounded
AMPS dispatches. The sweep used a uniform and centred 2:1 chart at
coarse width 4, one and four ranks, both signs, both timesteps, and
face, edge and wall-entry paths. There were 864 scored healthy steps.
The worst physical field error, held-charge error and work defect were
`2.18e-12`, `1.43e-12` and `2.42e-13` at the `1e-11` gate.

The first projected CG build failed eight centred edge cases. The
rebuild used the positive-definite extension on excluded directions
and refreshed the true residual without changing the field space
or acceptance limits. All eight reruns passed in the full sweep.
The paired sparse timing trials passed their numerical checks.
Every timing group missed the five quiet-pair requirement, so compact
speed measurements are descriptive. Production timing, live particle
coupling and charged-sphere qualification remain open.
[Test contract](P3_B1_LINKED_PULSE.md) ·
[Campaign evidence](../../test_output/gc_pic/p3-b1-next.ZBiY8hrO/REPORT.md)

## P3 local bounded field-space comparison, 2026-12-15

The revision 2 local B1 campaign uses AMPS production geometry exports
and independently integrated field equations. All three historical B1
controls reproduced byte for byte. All 440 new prescribed point-source
scans passed the discrete force and work checks. The largest relative
errors were `3.55e-13` for force and `1.95e-14` for work.

The original curl-range space retains 74, 46 and 55 slow modes on the
refined centred, shifted and wall-touching patches. The divergence
constraint removes the slow band in each. On the shifted patch its
worst driven electric refinement factor is 3.87, compared with 1.00
for the original space. These results apply to the body-free B1 fixtures.

All 51 static accuracy and fault checks passed, as did all 288 prescribed
current histories. The smallest static refinement factor was 1.617
against 1.5. Thirty driven comparisons failed for the original space on
mixed meshes. The divergence-constrained space passed all 72 driven
comparisons across the four geometries and cleared the local admission
screen. The multiplier and fixed-projector realizations passed all 16
sparse equivalence combinations. Their largest midpoint difference
was `3.84e-13` in the physical energy norm. Projected CG used at most
67 iterations. Linked production qualification and comparative timing
remain pending. [Local test contracts and reproduction](P3_B1_LOCAL_TESTS.md) ·
[Measured results](../../test_output/gc_pic/p3-b1-local.ABFjlqoj/REPORT.md)


## Fixed-AMR retained-charge development, 2026-12-11

The composite-nodal F2 development campaign uses the linked bounded
cavity and production particle mover. The manufactured stationary
field is preserved exactly for eight PEC steps on uniform coarse
and centred mixed meshes. Source-omission and sign-reversal controls
give the predicted discrepancies. Unequal-collection and miss cases
exercise the actual sphere callback on uniform coarse, centred mixed
and uniform fine. The contact ledger records signed charge, body-frame
dipole moments, and the prescribed-path difference between the full-step
nodal current and the travelled path. These controls run on one and
four MPI ranks. All 24 linked cases passed after rebuilding the full
AMPS library and application from the current source in a private tree.
The fresh and archived-library builds give the same fixture results.

The offline Q3 implementation compares the same sampled static field
and physical probes with a time-matched uniform-fine control. It checks
the exported geometry independently and records absolute errors and
signed AMR excess. Six paired holds completed, including the parent
monopole and dipole through `t=64` at both timesteps. The centred
parent dipole gives 1.191% and 1.188% mixed and uniform global peaks
at the base timestep. Its largest same-point vector discrepancy in
the interface band is 1.35% and 1.37% of the source electric field
scale at the base and half timesteps, respectively. The coarser centred
dipole at `t=512` reaches 8.71% global field-norm error in the all-free
vacuum hold.

F2 physical field accuracy, self-consistent cellwise continuity,
the dynamic surface-to-field update and charged nodal restart remain
SKIPPED. The centred patch can support further wiring checks. The
shifted exact-curl construction remains parked. [Numerical design](../../src/pic/ecsim/README.md#fixed-amr-charge-diagnostics-and-the-static-field-hold) ·
[Campaign commands and results](../../test_output/gc_pic/f2-mixed-charge.Kj4Ja8le/REPORT.md)

## Compatible charged-cavity controls

The independent compact edge/face rank checks passed on uniform, centre-
refined and wall-refined meshes, including the planted defect in a
prescribed wall gradient column. Linked uniform and mixed AMPS meshes
at one and four ranks passed manufactured step-zero initialization,
the eight-step hold, prescribed signed contact-current work, held charge
and the omitted-source/impulse faults. The A0 and B0 composite-nodal
exports reproduce the geometric held-charge loss and sign reversal. These
are supporting CS-1, CS-3 and CS-4 controls. The target composite-nodal
interface, dynamic body-source coupling, charged restart and application
duration remain open. [Commands and evidence](../../test_output/gc_pic/charged-sphere-implementation.i2T8s5jk/REPORT.md)

## Full fast-wave Table rerun, 2026-12-11

On the updated three-level AMR working tree, all **19 fast-wave Table
targets passed** on four MPI ranks. The 11 legacy variants, four uniform
analytic solvers, three compact AMR solvers and the composite-nodal
preconditioner target produced 41 empty comparison files. All five
preconditioner settings passed their individual checks. The run used
the existing Table gates and pinned reference data, which matched the
pre-run hashes. [Verified results](../../test_output/gc_pic/fast-wave-updated.VtTWIoin/campaign/verified-results.tsv) · [Build and verification report](../../test_output/gc_pic/fast-wave-updated.VtTWIoin/campaign/REPORT.md)

## Three-level composite-nodal AMR, 2026-12-11

The nodal operator now resolves hanging corners recursively and refuses
invalid leaf hierarchies before assembly. The three-level periodic and
bounded AMPS geometry runs each report 11,264 physical leaves on one and
four ranks. The same-width and two-level operator exports match the
reviewed baseline byte for byte. All five compact preconditioner arms,
the signed interface pair, the mixed cavity, and both absorbing-sphere
regressions passed. The eight-step loaded quarter-slab and uniform-fine
reference screens passed with peak probe-history errors of
`1.867e-6` and `1.825e-6` of incident amplitude. Elapsed times were
196.53 s and 561.74 s on four ranks. The full particle-loaded reflection
gate remains open. A geometric cell divergence is available for
diagnostics. The static Gauss compatibility test shows that the current
mixed-mesh charge representation needs further work for an insulating surface.
[AMR development results](../../test_output/gc_pic/amr-closure.hxqz0RbB/REPORT.md)

## Composite-nodal preconditioners, 2026-12-10

The 512-step periodic Fourier control and 18 four-rank compact launches
passed their existing scientific scorers. The dump-enabled mixed-mesh
baseline reproduced the archived step records byte for byte on all three
launches. On six frozen states, both Galerkin cycles reduced GMRES columns.
On the interface the volume inverse used 40, point multigrid 32 and patch
multigrid 29–30. The patch replay still cost more per solve.

On reduced bounded meshes, 1,058 of 1,080 manufactured solves passed.
All 22 misses were identity runs that reached the 1,200-column cap.
The loaded cavity and small absorbing-sphere comparisons passed, including
four-rank charge and kinetic-energy accounting. PC-3 target-size wake
qualification and PC-4 distributed timing remain **SKIPPED**. The current
evidence supports retaining the volume inverse for mixed meshes.
[Run guide](NODAL_PRECONDITIONERS.md) · [Results and failures](../../test_output/gc_pic/nodal-preconditioners.6gVkkIhd/REPORT.md)

The Composite nodal Table family also includes a compact-slab target
that checks the physics and the applied inverse for all five explicit
preconditioner settings. It builds the executable once and retains
separate receipts and scores for each setting. [Table command](README.md#run-the-table-preconditioner-comparison)

## Native fast-wave optimization, 2026-11-10

Updated 2026-11-10 on passion. P0–P4 production changes are implemented and
the final native fast-wave regression passes. Complete core revalidation and
documented owner retries are finished; all previous passing identities remain
passing and all eighteen added cases pass. Initial registration/preflight
failures and their actual retries are retained below.
No Git state has been changed by this work.

## Scientific and numerical boundary

The driver still evolves 60 iterations with the existing four-rank deck,
species, particle counts, seed, sampling, deterministic ordering, validation
checks, output and solver controls. The existing proton/electron
`DiffNum.pl -a=2.0E-14` comparisons remain. Every successful candidate also
reproduces **all six full sampled species files byte-for-byte**, including
the column excluded by the historical reference comparison. References were
copied privately for measurement, their original hashes are unchanged, and
the original output symlink was restored. Timing is not a scientific gate.

## Production changes and contracts

| Change | Implementation and numerical reasoning | Documentation |
| --- | --- | --- |
| Periodic exchange | Aggregate exact full associated-data bytes by peer, post receives/sends, wait and unpack in original pair order. Eligibility requires default pure-copy callbacks and distinct physical/ghost leaves. Custom or uncertain sources use streaming reference semantics. Only buffer capacities persist; owners, offsets and payload sizes are rebuilt every call. | [`src/pic/parallel/README.md`](../../src/pic/parallel/README.md) |
| Interpolation | Complete eight-node uniform pointer stencils use the existing coefficient expressions, node order and normalization. Missing nodes, adaptive layouts and row stencils retain the general path. Rejected fast paths leave the destination unchanged. | [`src/pic/interpolation/README.md`](../../src/pic/interpolation/README.md) |
| Deposition | Per-call block metadata hoists ownership/periodic-face checks and cell geometry. Uniform-only magnetic-node pointers dereference live values; no field or particle-position weight survives as a cached state. Existing flat cell/particle order and synchronization remain. Other backends retain the original geometry fallback. | [`src/pic/README.md`](../../src/pic/README.md) |
| Signatures | Immutable host tables and four-byte slicing reproduce the historical unsigned-long CRC recurrence, including LP64 upper bits. Whole-record copy then zeroed list fields equals the prior canonical CloneParticle record. Sorting retains one signature per particle, comparator/tie behavior and list validation; descriptors retain capacity only. Device CRC retains the bytewise algorithm. | [`src/general/README.md`](../../src/general/README.md) |
| Sparse multiply | Compact scalar host row offsets, coefficients and live RHS pointers exist only within the linear-solver callback scope. Matrix/vector-generation or coefficient changes refresh the view. Scalar summation order, input copy for alias protection, MPI, tolerances and iteration ceilings remain. CUDA, AVX and std::thread branches keep their existing kernels. | [`srcInterface/README.md`](../../srcInterface/README.md) |

All new implementation paths have comments describing dependencies, arithmetic
order, lifetime, failure conditions and fallback boundaries. This bounded
optimization does not establish new CME, GPU, AVX or adaptive-model physical
qualification.

## Native measurements

Every candidate used the exact command `make test_fast-wave -j` from the
idle AMPS root. The maintained recipe verifies root/idle state, removes only
generated `build/`, configures the application through the normal workflow,
regenerates hooks and compiles through the top-level workflow with `-j16`.
Site configuration and libraries are preserved. The compiler policy remains
the previously measured GNU-only `-O1` fallback when no level is configured.

| Archive under `test_output/fast-wave-optimization-20261110/` | Complete command (s) | Simulation (s) | Native result |
| --- | ---: | ---: | --- |
| Prior optimized baseline, archived separately | 87.082 | 35.043 | PASS |
| `P1-batched` | 83.654 | 32.099 | PASS |
| `P2-geometry-stencils` (stencils/descriptor precursor only) | 82.827 | 30.524 | PASS |
| `P2b-block-geometry` (full geometry implementation) | 82.224 | 30.021 | PASS |
| `P3-signatures` | 80.589 | 28.040 | PASS |
| `P4-compact-spmv` | 80.263 | 26.573 | PASS |
| `final-fast-wave` (final guarded source) | 79.387 | 26.326 | PASS |

Each PASS includes completed iterations/rank logs, empty proton/electron/
combined diffs and six exact full-file hashes. Per-stage `result.json`,
`run.log`, `lines.jsonl`, `time.txt`, executable and output files retain the
measurements. The stencil precursor is not evidence for full block geometry.
Elapsed phase markers include scheduling and other system load. Small stage
differences should not be projected to other machines or workloads.

Relative to the already optimized baseline, final simulation time falls
24.9% and complete command time falls 8.8%. Against the original unoptimized
119.036 s command, the total reduction is 33.3%, combining the earlier compiler
policy with the current algorithm changes.

## Profile confirmation

The final frozen executable has SHA-256
`1bf560dd94a1b25de81c2ac98cf9aedfb81b08455410e85e592f35a4f39b4015`.
`final-profile/run-summary.json` records a second uninstrumented control
(26.410 s) and instrumented execution (27.626 s, 4.60% overhead). Both PASS
unchanged numerical comparisons and six exact file hashes. The profiler is
compiled separately; this confirmation does not rebuild AMPS.

The sampler collects 10,791 main-thread PCs at 100 Hz, 9,204 outside wrapped
MPI. Self-CPU shares in that category are deposition 17.29%, memory copy
14.69%, corner stencils 8.85%, mover 7.79%, center stencils 4.40%, signatures
3.76% and sparse multiply 3.73%. Changed percentages have changed denominators;
they do not measure individual elapsed-time savings or identify memory-copy
callers. MPI elapsed includes library CPU, polling and descheduling. See the
[`profiling/README.md`](profiling/README.md) for signal safety, interval,
symbols, call coverage and measurement limitations.

The original periodic send/receive call sites take 5.325 s mean elapsed per
rank in the earlier profile; the final periodic batch wait site takes 1.117 s.
The implementations and instrumented runs differ, so this is supporting
call-site evidence rather than a critical-path speedup. Final profile PNG/PDF
outputs are under `final-profile/`; `performance-comparison.png` and `.pdf`
and `performance-summary.json` summarize unchanged-workload stage timings
and independently rechecked full-file hashes in the parent evidence directory.

## Permanent independent tests

Eighteen new case identities are registered, bringing the complete registry
to 56 suites / 1,192 cases (core: 51 suites / 1,085 cases):

- Seven periodic transport cases, each at 1/2/4 MPI ranks: local, remote,
  changed layout/owners, fragmented messages, alias fallback, empty traffic
  and non-world communicator. Independent record bytes and ordered reference
  results check every participating rank.
- Three complete-stencil cases: exact pointer/ID/weight order, atomic fallback
  rejection and refreshed nodes/weights.
- Three sparse-view cases: cancellation-sensitive ordered arithmetic,
  coefficient/storage/topology refresh and empty/invalid inputs.
- Four CRC cases: independent bitwise stream oracle, split updates, copied
  state and multithreaded construction/use.
- Native `PIC-PBUFFER-SIGNATURE-001`: compiled record layout, independent CRC,
  historical canonical CloneParticle reference, link inclusion/exclusion,
  incremental state and source immutability.

The focused performance suite passes 13/13; the general numerics suite passes
14/14, including its ten previous cases. The complete native PIC owner passes
95/95 in the current core campaign, including the new signature case.
Commands, independent oracles and individual IDs are in
[`src/test/tests/pic/performance/README.md`](../../src/test/tests/pic/performance/README.md),
[`src/test/tests/general/numerics/README.md`](../../src/test/tests/general/numerics/README.md)
and [`test/srcCoreUnitTests/README.md`](../srcCoreUnitTests/README.md).

## Complete core campaign and registration repair

```sh
python3 -B src/test/run_tests.py \
  --config test/qualification-machine/passion.json \
  --config test_output/fast-wave-optimization-20261110/machine-overlay.json \
  --match 'CORE-*' --jobs 8 --build-jobs 16 \
  --output-dir test_output/fast-wave-optimization-20261110/core-validation
```

Final reconciled outcome: **1,085 individual results = 843 PASS / 1 FAIL /
240 SKIP / 1 ERROR**; **51 suites = 44 PASS / 1 FAIL / 5 SKIP / 1 ERROR**.
All **825 previous PASS identities** remain PASS, no prior identity is missing,
and all **18 new cases** PASS. Exact remaining nonpasses are unchanged:

| Identity | State | Retained limitation |
| --- | --- | --- |
| `CSWC-FULL-CSWC0628-MASS-TIME` | ERROR | Routine refinement executable exceeds its unchanged 180 s ceiling; partial levels do not qualify BG3D-4/G1 |
| `T12-COVERAGE-STRICT-001` | FAIL | Components remain partial/planned; strict completeness remains open |

The first campaign takes 1,666.301 s and reports 797 PASS / 4 FAIL / 240 SKIP /
8 ERROR across 1,049 rows. Its harness catches three registration checks:
selection, traceability and coverage governance. New compiled case sources
were missing from the traceability ledger, interpolation lacked its ledger
entry, a suite reference belonged to the wrong component, and the selection
test still pinned the previous totals/campaign sets. These are corrected
explicitly; the expected sets still check every previous owner plus the new
one. Standalone traceability passes 29 areas, 218 translation units, 213 public
contracts, 25 configuration contracts, 56 suites and 1,192 cases.

`implementation-source-freeze.json` records the pre-campaign kernel and
registry hashes. Only registration/traceability metadata changed during this
run; do not interpret the old inventory hash as the corrected registry hash.
`source-freeze-audit.json` identifies the changed registration metadata and
records the separate selection-test correction. Physical kernels and the
native signature fixture retain their pre-campaign hashes. Scientific gates,
tolerances and solver controls are unchanged.

During the first campaign, a documentation-only `make PDF` was incorrectly
scheduled beside native testing. The conservative native process guard counts
every make invocation, so seven profile adapters (VSS, rotational Z=2/Z=10,
packed individual split/merge, aligned fixed/individual layout and local
weight/time) refused preflight before any compilation or physics execution.
These are execution errors, not passes or algorithm failures. All seven
subsequently pass real clean native reruns from an idle root. Do not run even
documentation make targets beside a native validation campaign.

The eight-owner retry takes 328.049 s: 55 PASS / 1 FAIL across 56 cases.
Its only failure is the still-stale selection expectation. After pinning the
new explicit totals/campaign sets, the final complete harness retry takes
11.513 s and passes **13/13**. The sum of execution intervals is 2,005.863 s;
the gap between campaigns is excluded. Every earlier attempt is preserved.

Exact retry command (same two `--config` options as above):

```sh
python3 -B src/test/run_tests.py \
  --config test/qualification-machine/passion.json \
  --config test_output/fast-wave-optimization-20261110/machine-overlay.json \
  --test CORE-HARNESS-001 --test CORE-PIC-COLLISION-VSS-001 \
  --test CORE-PIC-IDF-ROTZ-Z2-001 --test CORE-PIC-IDF-ROTZ-Z10-001 \
  --test CORE-PIC-SPLIT-MERGE-001 \
  --test CORE-PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-001 \
  --test CORE-PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-001 \
  --test CORE-PIC-WEIGHT-TIME-LOCAL-001 --jobs 8 --build-jobs 16 \
  --output-dir test_output/fast-wave-optimization-20261110/core-validation-retry

python3 -B src/test/run_tests.py \
  --config test/qualification-machine/passion.json \
  --config test_output/fast-wave-optimization-20261110/machine-overlay.json \
  --test CORE-HARNESS-001 --jobs 1 --build-jobs 16 \
  --output-dir test_output/fast-wave-optimization-20261110/core-harness-final
```

Evidence root: `/home/vtenishe/Mars2/AMPS/test_output/fast-wave-optimization-20261110/`.
`core-validation-reconciled.json` and `.xml` publish the final dispositions
with attempt history, exact original/retry report paths, real owner logs,
source identities and a combined stream receipt. They do not overwrite the
raw reports in `core-validation/`, `core-validation-retry/` or
`core-harness-final/`. `core-validation-comparison.json` lists the eighteen
new cases and unchanged nonpasses. `reconcile_validation.py` checks all prior
identities, all prior PASS states, all new PASS states, the exact existing
FAIL/ERROR identities and physical source hashes before writing the report.

## Cold analytic fast-wave implementation — 2026-12-09

The dedicated `fast-wave-analytic` deck and application selector load the
cold perpendicular X mode through native ECSIM, edge/face ECSIM and
composite nodal. The fixture derives its guide field and statistical
weight from the actual NORM charge and mass, preserves marker labels across
MPI exchange, and records the first Fourier harmonics of the field DOFs and
particle-site velocities. The optional edge/face basis uses physical tick
lengths for both Gram matrices and gathers. The native row audit reads the
returned unknown and assembles its residual with extended-precision products
against the actual rows. The optional methods record a fresh Schur residual.

The final coarse eight-step matrix passes **18/18** on one and four ranks
using both signs and a zero launch. All three omitted-longitudinal-E controls
stop at the startup Gauss check. All fifteen offline observer and transfer controls pass.
The work fault is applied to a copy of each method's actual magnetic DOFs.
The native and composite-nodal historical warm runs each reproduced all
six of their archived files byte for byte. See the [campaign evidence](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/)
and [running instructions](README.md#cold-analytic-perpendicular-fast-wave).

All six four-period, four-rank coarse runs pass the discrete-history and
energy checks. The full-window electric phase-speed errors at
(h=1), 128 steps per period, are +0.13050% for native and composite
nodal and −0.01987% for edge/face. The native and nodal electric carrier
excursions are about 0.609%, consistent with reversible beating in the
coarse discrete prediction. The proposal applies the 0.5% continuum
excursion limit at the finest point. The edge/face excursion is about
0.000522% on the coarse run.

These development checks use the smoke ceilings. Formal cold-wave
qualification also needs the fine-grid smoke results, the linked amplitude
calibration and the independently propagated solver and measurement budgets.
The primary and sensitivity matrices are defined in the campaign driver.
See the [handoff](handoff.md) for the execution order.

The four-rank native sizing run at $h=1/4$, $T/512$ passes eight
steps, with a maximum independently contracted residual of
$4.14\times10^{-13}$ and a peak wave-energy defect of
$1.39\times10^{-12}$ of the initial wave field energy. It took 59 s
including setup under concurrent local load and reported a maximum
resident size of approximately 3.4 GiB in GNU time. After the first
solve, the logged steps took roughly 4–5 s each. That timing implies
about 2.3–2.8 hours per 2,048-step native trajectory at the measured
load, before the optional-method and 64-site sizing results.
[Native sizing output](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/finest-sizing/native-r4-b8-p512-a+2-s8-g2-t0-f0/score.json)

All six native fine smoke arms at $T/128$ pass. The independent
four-rank composite-nodal fine smoke also passes, with a maximum
complex-history discrepancy of $7.83\times10^{-10}$ of the carrier.
The rest of the fine layout/sign matrix and the optional-method runs at
$T/512$ have separate logs.
[Native fine smoke](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/final-smoke-fine/) · [Nodal fine smoke](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/fine-nodal-priority/score.json)

The three four-rank eight-step sizing runs pass at the exact finest
calibration point, $h=1/4$ and $T/512$. The edge/face maximum raw
history discrepancy is $3.10\times10^{-7}$ of its carrier and its
fresh Schur residual is below $9.90\times10^{-15}$. Under the measured
local load, later edge/face steps took approximately 20–22 s each, or
roughly 11–12.5 hours for one 2,048-step trajectory. The twelve finest
amplitude-calibration trajectories and the independent accuracy budgets
remain open. The 30 primary trajectories include six of the twelve
finest calibration trajectories.
[Finest sizing verdicts](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/finest-sizing/summary.json)

All nine coarse support controls pass. They exercise the half-amplitude
launch, 64-site quadrature and tenfold tighter solve separately for each
method. The historical edge/face run completed 60 steps. Four of six
output files match byte for byte. The final two files differ in 44
printed rows in total by at most $1.0\times10^{-9}$ in any printed
entry. The 60-step complex magnetic-mode history differs by at most
$4.57\times10^{-16}$ in code units.
[Support controls](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/support-smoke/summary.json) · [Warm edge/face comparison](../../test_output/gc_pic/analytic-fast-wave.tvIRzRNe/warm-edge-face-differences.json)

## Solver-specific analytic Table runs, 2026-12-09

A clean build of the analytic application from solver revision `6f1d311`
was used for all three four-rank Table run/check pairs. Each backend received
its own method file. The executable SHA-256 was
`7bdb38deb95a941b1211d4f7833a8c0f22e97036219a844f32f66035ce9c0f8d`.
Each positive-amplitude trajectory covered four periods at unit cell width
and 128 steps per period.

| Method | Table result | Maximum normalized complex-history error | Maximum relative solve residual |
|---|---|---:|---:|
| Native | PASS | 1.0692e-7 | 4.4996e-13 |
| Edge/face | PASS | 2.2283e-7 | 2.2399e-13 |
| Composite nodal | PASS | 1.0612e-7 | 2.2473e-13 |

All three primary result files were empty after successful scoring. The local
nightly importer and page generator placed each verdict in its own solver
family. Feeding a native log to the composite-nodal check produced a method
receipt error. Ten planted period-fit errors were detected in their respective
channels. The nightly configuration check and 118 reporting tests passed.
[Local summary](../../test_output/gc_pic/analytic-nightly.MdD8uDAY/summary/index.html)

## Fixed periodic AMR fast-wave development

The analytic application now runs the central-box plane wave and the
plasma and vacuum quarter-period slab fixtures. The alternatives use
their existing constrained field operators, one global midpoint
timestep, and the production Lapenta2017 push and MPI exchange. Native
ECSIM is available for the uniform companions. [Run instructions](README.md#fixed-periodic-refinement-wave)

Four-rank central-box construction produced 15,360 physical cells,
8,192 of them refined, and 840 image blocks. The incongruent-image
control stopped with the expected error. The equilibrium current
and density checks covered the independent rows for each species.
Nodal density and response integral errors were at most
`5.93e-15` and `8.27e-16`. Edge/face errors were
`1.84e-15` and `2.70e-15`. The normalized complex nodal reference
agreed with the independent uniform Bloch calculation to `1.77e-15`.

The eight-step signed nodal control measured a quadratic contribution
of `4.33e-5` of the incident carrier in the raw probe histories. The
half-amplitude comparison explained that contribution within
`1.33e-9` of the carrier. The odd part agreed with the linearized mixed
prediction to `1.74e-9`. The raw positive path exceeded the uniform
`1e-5` development ceiling. Keep that result distinct from the signed
test and freeze an AMR finite-amplitude budget before using the raw
history for qualification.

Mixed edge/face exceeded the 240-application sizing cap on the first
solve at `4.92e-12`. With a 480-application sizing budget and the same
`4.5e-13` target, two steps completed, using at most 300 applications.
The history comparison and the mixed-vacuum certificate remain open.

The 360,448-cell slab completed two steps in both plasma and vacuum.
The plasma ran at `dt=0.8100003228` and the vacuum at `dt=0.125`.
These steps exercised startup and the solve and did not reach the
scored arrivals. The reduced transverse nodal reference agreed with
its larger transverse control to `8.61e-17` in plasma and
`5.30e-16` in vacuum, relative to the incident magnetic amplitude.
The reference and the linked pilots show a basis for sizing the long
run. Full reflection and transmission histories require a calibrated
numerical-impedance observer and the preregistered error budgets.
[Campaign artifacts](../../test_output/gc_pic/amr-analytic.RQHtuMUc/)

The edge/face startup check exposed a discrete divergence of
`9.60e-9` in the directly sampled field. Initializing the wave flux as
the curl of the analytic vector potential reduced it to `4.09e-17`.
After two linked updates it remained below `1.37e-16` in code units.
The separate guide stays harmonic. The 122,880-cell nodal refinement
pilot completed both steps, with a maximum of 86 GMRES applications
per solve. All three four-period uniform analytic regressions passed.

The independent result on the full node-based plasma packet predicted
`0.06429%` reflected amplitude at each interface and a continuum
transmission phase error of `-0.12585 rad`. The vacuum reference
predicted `0.18256%` reflection and `+0.14803 rad`. A reduced
one-coarse-cell transverse tile and a two-cell tile agreed on the
plasma probe histories to `2.30e-14` of the incident magnetic
perturbation after duplicate hanging-trace weights were summed before
folding. These reference results support the observer design. The
complete linked packet is still open. A four-rank elapsed time of
about 45 seconds for a plasma step indicates roughly 116 hours for
9,297 steps at that measured rate. The solve cost during reflection
is still unmeasured.

The 512-step mixed central-box nodal run completed. Its maximum relative
solve residual was `2.25e-13` and its maximum work defect was
`4.25e-13` of the initial wave field energy per step. The full-record
corridor fits give maximum phase-speed error `0.0934%`,
electric polarization error `0.5521%` and magnetic polarization error
`0.9778%`. The raw complex history differs from the linear prediction
by `4.91e-4` of the carrier at the worst probe and time. The
one-period signed control measured a quadratic part of `1.32e-4`
and the odd history matched the linear reference to `3.66e-8`.
An independent moving-particle reference matches the first eight
steps of the raw history to `2.78e-11` and the complete 512-step
history to `3.71e-10` of the carrier. Its largest independently
recomputed solve residual was `4.97e-16`. This quantifies the
finite-amplitude contribution to the raw history. Formal AMR
qualification still needs the preregistered uncertainty budget and
convergence series.

One long stdout record was split by another MPI rank's memory report.
The raw log is preserved. The archived scoring copy rejoins the two
numeric fragments at step 155 without changing any values. Rank zero
now writes the probe history to its own file. The rebuilt four-rank
launcher produced and scored all nine endpoint records in its
eight-step replay.
[Full box comparison](../../test_output/gc_pic/amr-analytic.RQHtuMUc/nodal-full/full-comparison.json) ·
[Packet preflight](../../test_output/gc_pic/amr-analytic.RQHtuMUc/slab-plasma/reference-packet-fixed.json) ·
[Rank-zero stream replay](../../test_output/gc_pic/amr-analytic.RQHtuMUc/runner-stream/summary.json)

### First-step GMRES investigation on the mixed box

The two methods use the same GMRES(60) routine and the same RHS-relative
residual target of `4.5e-13`. On this mesh the fast-wave driver uses the
electric-mass diagonal as its right preconditioner. For composite nodal that
diagonal is the whole electric mass matrix. For edge/face it omits both
the off-diagonal electric basis overlaps and the curl-curl coupling.
The mixed mesh has 358,744 independent electric edge integrals and 42,468
nodal electric components.

| First-step operator on 15,360 cells | Edge/face iterations | Composite-nodal iterations |
|---|---:|---:|
| Electric mass | 28 | 1 |
| Electric mass and implicit particle response | 102 | 36 |
| Electric mass and Maxwell curl-curl term | 263 | 36 |
| Full coupled solve | 300 | 47 |

Each isolated solve uses its method's original first-step residual and
absolute stopping threshold. Its result is discarded before the usual
particle push. A second control using the same driver on uniform coarse
cells took 32 and 7 iterations. Halving the timestep on the mixed mesh
gave 131 and 21. The largest iteration cost in the edge/face case is
already present in the vacuum Maxwell operator. The particle response adds
further work. Both methods take fewer iterations in the uniform nightly
driver, which constructs a periodic block Fourier inverse.

On the full mixed edge/face matrix, substituting the exact vacuum Maxwell
diagonal took 353 iterations. Adding a correction in the discrete-gradient
space reduced this to 238. These measurements cover one right-hand side.
Doubling the GMRES restart length from 60 to 120 with the original
preconditioner reduced 300 iterations to 288. The six one-step linked
controls passed the existing development scorer. The two instrumented
baseline runs reproduced every archived initial and first-step field and
particle diagnostic exactly. The alternative preconditioners were
applied only in the diagnostic. Full AMR wave qualification remains open.
[Reproduction and results](../../test_output/gc_pic/amr-gmres.oWPbMMaR/README.md)

### Fewer electric unknowns in the edge/face solve

Two isolated linked builds exercised the same 15,360-cell periodic AMR box.
Static condensation removed six interior electric unknowns per leaf from
GMRES, reducing its dimension from 358,744 to 266,584. After recovering the
interior field, the six measured components at all 384 probes agreed with
the original two-step history to within `6.94e-12` of their carriers.
The condensed system took 350 and 349 iterations with the restricted
electric-mass diagonal. The original took 300 on both steps.

Using one integral per physical edge instead gives 43,628 electric
unknowns. All discrete curl/divergence and coarse–fine commutation checks
held exactly. The eight-step run took 92–96 iterations and its largest
net periodic-cut flux change was `5.93e-18` of guide field times cut
area. The twice-finer mixed mesh also passed the two-step flux and work
checks. The independent uniform calculation gives second-order spatial
frequency convergence for the whole-edge representation and approximately
fourth order for the existing representation on this wave. Three linked
uniform amplitude/sign controls covered one period each.

Four-rank, two-step elapsed times including setup were 132.58 s for the
original, 201.15 s for condensation and 10.15 s for whole edges. The three
timing repeats reproduced their primary runs' recorded endpoint fields
and diagnostics identically. Eight development controls passed. Both prototypes are confined to the
investigation. Long AMR transmission/reflection and application accuracy
at matched cost remain open.
[Investigation, costs and physical trade-offs](EDGE_FACE_REDUCTION_STUDY.md) ·
[Archived runs and reproduction](../../test_output/gc_pic/edge-space.PgtaydQr/README.md)

### Compact AMR wave-packet decision campaign

The new compact deck and launcher compare all three selectable field
methods and the whole-edge prototype at equal physical loading,
timestep and coordinates. The independent model also covers the
higher-order static-condensation result through its unchanged numerical
space. Native mixed admission is explicitly refused by the driver.
Static condensation remains an isolated experimental build.

The first eight linked uniform steps took 1.23 s per step for native
ECSIM, 1.11 s for composite nodal, 11.48 s for higher-order edge/face and
0.97 s for whole-edge. The median GMRES counts were 14, 11, 50 and 11.
The compact comparison uses the same fixed-mesh AMR solver path on
uniform and mixed meshes. The optional methods do not use the uniform
nightly fixture's Fourier inverse in this campaign.

In the independent full **plasma** calculation, the maximum pointwise
history error relative to the analytic continuum on the base mixed mesh
was 4.92% for composite nodal, 1.07% for higher-order edge/face and 8.15%
for whole-edge. It includes the method's actual point reconstruction.
The whole-edge model remains above the higher-order base error at every
finer spacing evaluated, down to 1/16. Refining composite nodal once
reduces its predicted error to 0.53%. These are model comparisons at a
fixed timestep.

The [campaign archive](../../test_output/gc_pic/amr-decision.e3chKxBh/README.md)
records linked timing and accuracy, the full reference predictions,
observer checks, and the extent of the long packet runs.

The whole-edge vacuum flight completed all 576 steps. It took 9–16
GMRES iterations per step and 1,193.46 s including setup. The entrance
and exit echo amplitudes were 0.09028% and 0.05785%. The complex echo
coefficients matched the independent discrete values to `2.18e-12`
and `1.83e-12` of the incident amplitude. The largest periodic cut-flux
change was `3.14e-17` of guide flux. The full **plasma** reflection and
equal-accuracy timing still require a cluster-size run.

The matching composite-nodal vacuum run completed in 1,550.78 s with
8–9 iterations per solve. Its two echoes were 0.18931% and 0.18940%.
Both vacuum methods matched their own discrete point histories within
`1.38e-10` of incident amplitude. The ordering by continuum pointwise
error differs between vacuum and plasma.

The higher-order mixed-plasma sizing run completed all four steps in
1,703.90 s including setup, using 114–126 GMRES iterations. The
same-core short runs of composite nodal and whole-edge took 37.78 s and
37.54 s. The one-step condensed repeat used 266 iterations, recovered
the original field to within `1.32e-12` of incident amplitude and took
437.82 s including setup.

### Whole-edge reconstruction accuracy

A four-rank mixed AMPS plasma run repeated four steps with 134,784 electric
unknowns and an additional read-only probe. The original science records
matched the archived run byte for byte. The early maximum magnetic probe
error fell from 1.704% to 0.0184% of incident amplitude. Over an entire
linearized plasma packet, point recovery alone reduced the worst field
error from 8.153% to 4.092% on the base mesh at T/128. Using the recovered
fields consistently in the Maxwell matrices and the particle coupling
reduced it to 1.051%, compared with 1.068% for higher-order edge/face.

Forty independent wave cases, nine spatial frequency pairs and a planar
2:1 coarse–fine trace control completed. The new trace preserved each child's
Stokes relation to 4.45e-16. A deliberately mismatched trace produced a
0.2823 defect. The base reduced plasma matrix has the same 640 electric
unknowns and three times as many stored entries. The linked 3-D time advance
with the reconstructed operators, octant edge/corner constraints, and
cost at matched accuracy remain open. [Results and source](WHOLE_EDGE_ACCURACY.md)

## 10 December 2026 — reconstructed whole-edge linked comparison

The compact packet now supports a full 3-D reconstructed whole-edge advance on the actual periodic AMPS mesh and particle lists. The mixed mesh has 134,784 independent electric circulations and 134,976 magnetic fluxes. The four-step mixed plasma run and eight-step uniform run passed the compact loading, residual and work checks. The mixed run started each solve at the previous electric state, took 44–50 GMRES iterations, and reached a maximum true relative residual of 2.13e-13. Its largest six-component probe error against the continuum was 0.02593% of the incident carrier and its largest periodic cut-flux drift was 6.61e-18 in guide-flux units. The implementation is experimental. The current geometry is a planar refinement slab; general octant intersections have no implementation in this backend.

The full mixed solve detected a first-step relative residual of 1.21e-6 when offered an axial-predictor starting field. This is direct evidence that a plane-only calculation misses part of the discrete 3-D particle response. An independent arbitrary-field test on a mixed slab also checked the shared trace, curl, transpose and flux identities. The bounded and native ECSIM paths retain their existing selectors. [Reproduction instructions](README.md#reconstructed-whole-edges-on-the-compact-periodic-slab) · [Mixed plasma score](../../test_output/gc_pic/whole-edge-linked.pxtmSyUi/mixed-full-previous/score.json) · [Operator controls](../../test_output/gc_pic/whole-edge-linked.pxtmSyUi/operators.log)

The reconstructed 3-D vacuum flight completed all 576 steps. Its maximum history discrepancy from the discrete reference was 1.28e-10 of the incident carrier, and the peak error from the continuum was 3.9422%. Every lifted vacuum guess met the full residual check (11–16 axial GMRES iterations, zero additional full-space iterations). Starting eight vacuum steps at the previous full field instead required 12–13 full-space iterations and gave a maximum probe difference of 5.64e-14 of the carrier. The transmitted phase differed from the continuum by +0.02591 rad. The exit echo, 7.14e-8 of the forward amplitude, was smaller than the 5.33e-7 worst amplitude discrepancy in the planted-reflection control. [Vacuum score](../../test_output/gc_pic/whole-edge-linked.pxtmSyUi/flight-vacuum-whole-edge-reconstructed/score.json) · [Initial-guess comparison](../../test_output/gc_pic/whole-edge-linked.pxtmSyUi/vacuum-initial-guess.json)

The two baseline vacuum repeats also completed 576 steps and passed. Every numerical endpoint record matched the corresponding prior flight exactly. Peak vacuum probe error against the continuum was 10.0024% for composite nodal, 8.5256% for original whole edges and 3.9422% for reconstructed whole edges. The reconstructed method's absolute transmission phase error was 0.02591 rad, versus 0.01134 rad for original whole edges. On the four-step mixed plasma timing case the new method took 80.78 s/step, original whole edges 13.75, composite nodal 12.27 and higher-order edge/face 130.02. The short plasma case measures loading and early evolution. Reflection with mobile plasma over a full flight remains unqualified. [Complete comparison, controls and build provenance](../../test_output/gc_pic/whole-edge-linked.pxtmSyUi/REPORT.md)

## 10 December 2026 — four-solver uniform analytic nightly

All four generated Table run and check targets passed on four MPI ranks for 512 steps (four periods). Each case used the same linked executable, the same cold launch and the same acceptance limits. The separate summary family for the new target is **PIC field solver (Reconstructed whole edge)**. The driver selected the full three-dimensional solve with the previous full electric field as its starting iterate.

| Method | Maximum raw complex-history error in carrier units | GMRES iterations per step, median / maximum | Signed electric-carrier frequency error versus continuum |
|---|---:|---:|---:|
| Native ECSIM | 1.07e-7 | 17 / 17 | +0.1305% |
| Edge/face | 2.23e-7 | 14 / 15 | −0.0199% |
| Composite nodal | 1.06e-7 | 12 / 12 | +0.1305% |
| Reconstructed whole edge | 1.06e-7 | 13 / 14 | −0.0201% |

The first column compares raw fields and marker velocities against each method's discrete wave history, with a 1e-5 ceiling. The last column compares the measured frequency with the continuum cold-plasma root. The reconstructed method and higher-order edge/face give nearly the same phase speed on this mesh using 3 and 24 independent electric unknowns per physical cell, respectively. This measurement covers one wavelength, loading and timestep. The runs overlapped in wall time, so they do not establish a speed ranking.

The reconstructed quiet case, opposite-sign 64-site launch and missing-longitudinal-field fault control passed. A mismatched method receipt was rejected. A separate warm-selector smoke advanced 783,360 particles for one step with a kinetic-work defect of 4.90e-15 in solver energy units. The application and updated numerical headers were rebuilt and linked against the configured Table libraries. [Run report, scores, build and source hashes](../../test_output/gc_pic/four-solvers.m0R0d4O5/REPORT.md) · [Algorithms and implementation](../../src/pic/ecsim/README.md#full-orbit-electromagnetic-field-solvers)

## 10 December 2026 — analytic AMR nightly registration

The three AMR-capable verification methods now have individual Table
entries. They use the same four-step cold-plasma launch on the compact
2:1 slab, with 45,056 physical leaf cells and four MPI ranks.
All three generated run and check targets passed with the same freshly
built executable.

| Method | Maximum discrete probe error in carrier units | Maximum true relative residual |
|---|---:|---:|
| Edge/face | 4.2372e-5 | 3.532e-13 |
| Composite nodal | 1.0551e-5 | 2.161e-13 |
| Reconstructed whole edge | 1.0578e-5 | 2.127e-13 |

The short-window history gate is 1e-4 in carrier units. The checker
also verifies the actual solver and mesh, loading, work and residuals,
with magnetic divergence and cut-flux checks for the applicable
methods. The complete plasma flight remains a separate verification
case. [Commands and gates](README.md#run-the-nightly-amr-wave) ·
[Clean-build runs and scores](../../test_output/gc_pic/analytic-amr-table.8a1cf9mc/REPORT.md)
