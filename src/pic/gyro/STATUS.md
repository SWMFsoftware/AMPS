# Phase 2 implementation status

Phase 2 started from `6f3fb72` using [the reviewed design](PHASE2_DESIGN.md) and [roadmap](PHASES_2_5_ROADMAP.md). Phase 1c has a [recorded linked baseline](GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md#184-verification-on-the-phase-1c-source). Test results below are associated with the implementation revision or working-tree snapshot that produced them.

| Work | Status | Verification and dependencies |
|---|---|---|
| Step 0, P2-F9 | D28 implemented, GCV-24 PASS on the reviewed snapshot | Bounded and periodic runs passed at 1, 2, 4 and 8 ranks. Restoring the old `SyncMassMatrix` in the four-rank candidate restored all six old solar-wind plots. The stored four-rank reference fails with D28. The one-rank versus four-rank solar-wind confirmation and the full-orbit E exchange check remain open. |
| Step 0, P-15 | Nightly Table 22 PASS, 2 FAIL | GCV-05 NORM C1 reproduced the one-ULP charge difference and bit-identical masses. `magnetic-reconnection_avx256` fails with P-15 and `const-field-bc` fails with D28. Both failures are against frozen references. |
| WI-1, electric field snapshot | GCV-19 L1 164/164 PASS on an earlier snapshot | The frozen SI/NORM matrix scored 3,120 step transitions and eight typed controls. The separate S₂ supporting matrix passed 8/8. Qualification on the reviewed source is open. |
| WI-2, units | Implemented, GCV-13 A formal result ERROR (not decidable) | Core unit and harness tests passed 19/19. The 9-run GCV-13 A checker reported PASS with a maximum difference of 4.131e-12 against 1e-11. The subsequent two-run residual budget exceeds the design support limit of 1e-12. Exact-SI regressions passed in their declared scope. |
| WI-3, S₂ magnetic interpolation and magnetization | Opt-in implementation, unlagged linked checks PASS | Centre halo 8/8, NORM and SI GCV-02, physical SI/NORM comparisons and both AMR guard routes passed. GCV-01 v2, GCV-04 and the 24-case GCV-03/05 Phase-1 scope passed with S₂. The LAGGED channels follow WI-5. |
| WI-4, performance and thread safety | S₂ cache and GCV-22(a) repeatability PASS | C2 and thermal U completed 64 linked 50-step runs covering SI and NORM and the eight declared layouts. All 32 pairs matched physical record bits. The formal cross-layout deposition and push bounds in GCV-22(b) remain open. |
| WI-5, time-varying field direction | Revised planar GCV-17 LAGGED and OFF PASS on the linked snapshot | The approved tangent lag passed all four levels in both unit systems. The fine trajectory error was 1.50e-5 and the minimum observed order was 1.878. The planar fixture cannot measure general first-order lag. The linked split-step check round-tripped particle state in-process. General lag coverage and the formal coupled W-db gate remain open. |
| WI-6, energy and slab | Energy controls pass. Periodic RHS defect corrected. The slab load needs stability qualification. | The geometric fix reduced the seeded step-two rank discrepancy from 1.08e-12 to 2.66e-17 of the reference scale. Ten SI/NORM linked slab runs completed. A continuum derivation and a linked control exposed the instability of the two-stream test load. Formal SLAB-EQ, U/W/G and the long GCV-12 reference remain open. |
| WI-7, injection | Standalone sampler, routing matrix and static linked pilot PASS | GCV-18 routing and D36 passed 19/19 with a D37 restart. Sixteen linked NORM runs tested the sampled static reservoir. The (a)/(a′) statistical power, integration enclosure and confirmation remain open. [The derivation](PHASE2_DERIVATIONS.md#g-2c-discrete-polarization-displacement-and-inlet-limits) shows the missing polarization flux in a driven counterexample. |
| WI-8, surface and field boundary diagnostics | Prescribed loss and callback checks PASS | The push ledger passed 20 SI and NORM hit/miss controls. The inlet pre-step ledger passed a separate local hit and miss with distinct B time levels. The callback report matched 64 production records. GCV-23 still needs its coupled fixtures. |

## Priority 3 charge-correction closure experiments · 14 December 2026

The P3 study separates uniform relocation from the field's ability to
retain charge on the mixed mesh. The run reports in this section are
local campaign evidence. The archived OFF/ON pair had six accepted moves and
insufficient exposure for a physical efficacy verdict.

**Uniform relocation.** Both named A3 seeds completed all three
one-pass mover sets. Electron-only and joint fits accepted six of
128 opportunities per seed. Ion-only fits accepted five. The sixth
ion event on each trajectory passed the original tangent budget and
missed the post-displacement budget. The scratch rescue admitted the
first seed in three passes with the original cumulative cap. The
second seed's endpoint fit passed while its original tangent still
exceeded 5%. Direct old-plasma and retained-charge checks passed the
stride-two pilot. Omitted rotation and stale pre-commit charge
controls each failed at the first wrong read.
[Relocation evidence](../../../test_output/gc_pic/p3-relocation.Dg0tXDVR/)

The fresh matched ion rescue accepted 6 of 128 opportunities on seed
4101 and 5 of 128 on seed 4103. Reducing the requested strength to
1/8 increased the joint count to 7 of 128 on each seed. The frequent
decay-matched arms at the original displacement cap accepted 12 and
13 of 256, compared with 6 of 128 on both every-second-push arms.
The reviewed matched input now passes the decay-factor check despite
the rounding difference between the entered and computed strengths.
The equal-travel half-cap frequent arms also accept 12 and 13 of 256.
All eight A3 and ten A4 intervention runs pass their numerical checks
and have insufficient exposure for efficacy.
[Integrated campaign report](../../../test_output/gc_pic/p3-implementation.AfOR5uEq/REPORT.md)

**Persistence of accepted moves.** The offline replay separates loss of
earlier gains from refusal of a new move. On seed 101 the paired request
retained 90.10% of the accumulated correction along its original direction
at push 7, 28.08% at push 32 and 25.37% at push 128. The paired continuity
defect accounts for the return after including charge timing and wall
terms. Newly supported cells alone exceeded the 5% limit at pushes 7
and 8 even when the request used the OFF drive on the same ON positions.
Across the 18 later A3/A4 pairs, 16.7–24.7% of the projected effect
persisted by the common supply cutoff at time 11. Retained charge and
plasma continuity contributions partially cancel on the 172 protected
cells in both pilot arms. These diagnostics leave the exposure verdict
and Track B prerequisites unchanged.
[Revision 4 replay and evidence](../../../test_output/gc_pic/p3-closure-review-r4.SB2czuRH/REPORT.md)

**Review 4 follow-up.** The cumulative projections above describe the
combined corrections. Later moves also change the drive, so subtraction
of their direct shifts cannot isolate one event. In the archived ion
comparison the rescue run committed one extra move at push 6 on seed
4101. Its projected difference fell to 0.760, 0.501 and 0.112 after
8, 16 and 32 more pushes. The two builds differ. The subsequent uniform
comparison uses adjacent correction cutoffs in a single executable.
The forecast audit covers all 18 interventions through each first predicted
exclusion. The 22 run inventories are retrospective. The contact-row
mean square changed by only 0.7–1.3% when a scratch fault booked charge
at the unimpeded endpoint through time 6. Keep the direct position and
deposit checks. No new linked run or change to the exposure verdict.
[Revision 5 evidence](../../../test_output/gc_pic/p3-closure-review-r5.WOGAPmqs/REPORT.md)

**Controlled single-event persistence.** The calibrated uniform pilot
accepts an inclusive cutoff in scheduled opportunities and checks actual
settings and budget contents across ranks. Four paired cards on two
timesteps passed across 18 linked histories. A refused event supplied
zero displacement and no normalized fraction. At four normalized time
units the portion along the deposited correction direction was
28.2–31.8% for the first move and 20.8–22.3% for the last. All 3,328
Maxwell solves met the original $5\times10^{-13}$ relative target.
This establishes the loss of persistence in controlled uniform
trajectories. Physical efficacy and bounded AMR charge coupling remain
open. [Run evidence and equations](../../../test_output/gc_pic/p3-persistence.4vpzM35S/REPORT.md)

**Bounded AMR charge.** On a compact centred grounded cavity, the
enriched nodal gradient rank and free curl nullity are both 53. The
offline work and prescribed-charge checks close to roundoff. The same
gradient space fails the pinned wind wall because of its normal trace.
Enforcing zero normal trace removes 26 of 53 scalar directions on that
mesh and leaves a 37% relative error in the original weak near-sphere
charge. The independent cold-plasma control
resolves the critical iteration factor $-1$ at $\omega_p\Delta t=2$
and the diverging factor $-14.0625$ at $\omega_p\Delta t=7.5$.
[Cold-mode prerequisite](../../../test_output/gc_pic/p3-implementation.AfOR5uEq/b4-arithmetic/README.md)

**B1 local wind-wall follow-up.** The dense candidate preserves the pinned
transverse wall trace and allows a normal response through the
electrostatic gradient. On four body-free meshes, all 48 signed
prescribed-current cases retain the weak charge to a relative error of
`1.66e-14` or less. The equivalent all-component constraint misses the
full charge rows in all 48 controls. A static refinement series confirms
the weak wall reaction and measures the raw wall flux separately. In
the centred patch the latter reaches 1.005 for unit inflow at coarse
spacing two. There is still a 28.6% difference from the spacing-one
reference at offset witnesses. This gives B1 a local compatible
operator candidate. A physically admitted wind boundary, linked wave
and noise checks, and application force accuracy remain open.
[Test results and reproduction](../../../test_output/gc_pic/p3-b1-wind-wall.aAfTPIFL/REPORT.md)

**A5 source attribution.** Eight particle histories passed the
direct-centre and averaged nodal charge balance checks, with maximum
relative discrepancy $1.28\times10^{-14}$ across the charge, current and
inventory comparisons. The deliberate omission and repeated-deposit
controls failed the signed charge witness at the first hit. In the
body-free twin the protected-region sampling volume still accumulated
a native continuity defect. Halving the timestep reduced the hypothetical
untravelled impact transport by 34%, while the cumulative native RMS over
that region stayed nearly constant. A separate boundary event trace is
needed for a cloud with inflow or escape.
[A5 results and commands](../../../test_output/gc_pic/p3-implementation.AfOR5uEq/a5/REPORT.md)

**External reference.** The six 100-step four-rank empty and body arms
each satisfy the independently reapplied Maxwell residual target of
$10^{-10}$, including both correction-OFF cases. The four legacy
correction-enabled arms miss their own separately configured charge
solve target of 0.01 on the fine level. All complete execution. In
the sphere comparison the OFF, one-pass and three-pass cases collect
6,544, 3,676 and 3,470 hits, respectively. Treat the ON results as
diagnostic outcomes from uncertified charge solves.
[Pinned external reference evidence](../../../test_output/gc_pic/p3-external-reference.n3UjNiRs/REPORT.md)

### Shipped AMR inflow correction regressions · 14 December 2026

Both shipped FLEKS `amr_dive_inflow` variants passed their original log
and plot validators. Their masked AMReX/Jacobi charge correction met the
0.01 true-residual target in 260 of 260 level solves. The paired
body-free run on the same physical mesh and launch conditions as AMPS
met that target in 100 of 100 solves. Changing just the charge backend
to legacy caused 16 misses on the fine level. On this body-free
companion, enabling the converged correction reduced the inflow-collar
magnetic RMS from 1.138 to 0.738 nT and raised the electron and ion
densities from 1.97/1.98 to 3.13/3.70 cm⁻³. Both AMPS bounded solvers
passed the field gates with correction off and measured 1.155 nT and
2.00/1.97 cm⁻³. An attempted AMPS runtime Gauss selection was refused
before the first AMR solve. That ON arm remains SKIPPED.
[Matched inputs, commands and results](../../../test_output/gc_pic/p3-shipped-amr.MqH6K6j8/REPORT.md)

## Bounded three-dimensional wind comparison · 12 December 2026

The exploratory comparison completed 21 four-rank runs, including five
native full-orbit AMPS runs and an external fixed-AMR sphere run. In the
32³ body-free AMPS case the imposed 300 km/s wind slowed to about 141 km/s
in 5 s. Halving the step left that result essentially unchanged. All 300
AMPS field solves met the `1e-10` relative residual limit. The external
laboratory-frame case also slowed and heated, while its comoving-only
control kept both species within 0.5 km/s of 300 km/s on the fine grid.
AMPS bounded comoving operation, production particle inflow qualification,
and the matched fixed-AMR sphere remain open. The comparison used numerical
inputs and did not score lunar observations.
[Configuration, runs and results](../../../test_output/gc_pic/lunar-solver-comparison.WRPZ6JaT/REPORT.md)

### Composite-nodal follow-up · 12 December 2026

The bounded comparison now exercises the linked composite-nodal advance
through `PIC::TimeStep`, with the same production mover and particle
callbacks. Cold uniform and fixed-AMR controls kept the motional fields
and drift to round-off. In the 32³ warm body-free case at 5 s, composite
nodal kept electron and ion wind speeds at 234.5 and 235.3 km/s, compared
with 141.5 and 140.7 km/s for native ECSIM from the same launch. At half
the timestep the composite-nodal speeds were 234.2 and 234.9 km/s. Species
heating persists. The 2:1 central patch completed the warm wind and
absorbing-sphere runs. The largest magnetic perturbation was in the same
fine cell next to the refinement interface in both cases. All 402 nodal
advances passed the residual, field-work and mover-sample checks. This
numerical fixture uses a test inlet and has no retained-charge field response.
[Composite-nodal campaign](../../../test_output/gc_pic/lunar-nodal-comparison.m8e2tqhU/REPORT.md)

### Composite-nodal comoving comparison · 12 December 2026

In the bounded body-free 32³ wind, the experimental relative-current
source retained 299.62 and 299.97 km/s for electrons and ions at 5 s.
The matched external comoving run gave 299.56 and 299.81 km/s. At half
step the largest code-to-code speed difference was 1.16 km/s. Electron
and ion temperatures decreased by 7.43% and 1.68% from the measured
AMPS launch, within 0.54 percentage points of the external result.
All 153 linked AMPS comoving updates passed the residual, work and
mover-sample checks. The signed cold controls measured the advected
charge current omitted by this source law. This test concerns the
uniform upstream wind. Charge transport in a depleted wake, the
fixed-AMR and sphere configurations remain open.
[Comoving comparison](../../../test_output/gc_pic/lunar-nodal-comoving.1G443kym/REPORT.md)

### Native bounded relative-current comparison · 12 December 2026

Native ECSIM now has an opt-in relative-current startup API for a uniform
bounded full-orbit box. The four cold and signed-charge checks passed on
one and four ranks. The internal-surface guard refused the sphere control.
Both 32³ warm runs finished at 5 s, with all 150 field solves below the
`1e-10` relative residual gate. At 0.10 s, the electron and ion speeds were
299.04 and 299.49 km/s. The matched composite-nodal and external runs
kept similar speeds. Native electron and ion temperatures rose by 3.16%
and 0.63%, falling to 1.56% and 0.49% at half step. Both comparison codes
cooled slightly from their measured launches. The native laboratory and
composite-nodal replays matched their earlier snapshots byte for byte.
The periodic comoving pair used identical GMRES iteration counts and
matched E and B to 6.18e-18 and 6.08e-18 in code units, respectively.
The periodic field and particle hashes differed. The signed checks verify
that the relative source omits advected charge. This body-free experiment
leaves wake and surface charge transport, sphere support, and AMR open.
[Native and three-solver comparison](../../../test_output/gc_pic/native-bounded-comoving.fZC2ilSn/REPORT.md)

### Comoving wind with a fixed refinement patch · 12 December 2026

The body-free 32³ wind was rerun with a central 2:1 patch containing
32,768 fine cells. The patch is centred on the intended body location.
At 5 s and both timesteps, AMPS composite nodal kept both species near
300 km/s, with electron cooling of 10.2–10.6% in the interior and
20.1–21.4% just inside the patch. The external composite solve gave
similar electron cooling. Its per-level solve gave 1.9% interior
electron heating at 0.10 s and 20.2% at 0.05 s. In AMPS the 3-D
inner-collar magnetic RMS was 0.96–0.97 nT, about 2.5 times the uniform
value. Peak perturbations reached 3.95–4.05 nT inside the patch, with
a 1.5 nT guide field. The cold and signed-charge controls passed, as
did the solve, source-work and field-work checks on all 150 warm AMPS
advances. The two-level drift estimator is a verification adapter.
This result covers fixed refinement without a body.
[Matched results, commands and temperature maps](../../../test_output/gc_pic/lunar-nodal-comoving-amr.CxprBKjr/REPORT.md)

### Refined wind interface attribution · 12 December 2026

On the same 3-D cell centres, the two composite solvers agree within
2% in fine-side magnetic RMS. The external per-level algorithm gives
2.13 times its composite RMS at half step. Matching the particle
slab observer reduces the fine-side ion cooling gap from 8.51 to
2.48 percentage points at half step. An AMPS test-only level-local
magnetic gather changes the 1 s RMS by less than 1%. The external
curl-interface treatment with a limited jump reduces its 5 s RMS
by 12.6%. It also damps the patch core by 14.3% and the far coarse
region by 16.9%, while electron cooling increases. The archived
particle census in both composite runs shows about one coarse-weight
marker per fine inflow cell and 7.1 markers per patch-core cell.
The inflow RMS is about 2.2 times the core RMS and rises as the
coarse-weight front arrives. The 5 s records cover only 0.44 code
lengths of advection into the two-code-length patch.

The revised wind proposal starts with the unsplit baseline and a
matched mixed/64³ uniform pair using identical independent fine-weight
draws. The +x face is primary. Scoring follows replacement by
injected plasma, nominally 33.96 s to the far patch face. Only a
resolved excess in that pair can open field work. The existing
front/wave gates apply before a wind trial with diffusion.

The second review's ballistic replay gives 13.3–14.5 pre-split
markers per inflow cell from only 1.56–1.66 parent draws. Splitting
copies velocity and keeps the children in the same fine subcell at
creation. Its short library check follows the randomized coarse-weight
launch control. The archived driver needs mesh, duration, partition,
buffer and sampling changes before the matched runs. The linked
population comparison and conditional field tests remain planned.
[Attribution evidence](../../../test_output/gc_pic/lunar-amr-interface-attribution.ZXYSi5xW/REPORT.md) ·
[Independent review](../../../test_output/gc_pic/composite-interface-proposal-review.20261212T1928Z/REPORT.md) ·
[Split geometry and solver review](../../../test_output/gc_pic/composite-interface-proposal-review2.20261212T2139Z/REPORT.md) ·
[AMR interface improvement proposal](../ecsim/COMPOSITE_NODAL_AMR_INTERFACE_IMPROVEMENT_PROPOSAL.md)

### Uniform lunar-radius absorber · 12 December 2026

Both bounded AMPS comoving solvers passed the 100-step, four-rank
comparison on a uniform 32³ mesh with a 1,737.4 km absorbing sphere.
The body-free controls passed at the same resolution. The two AMPS
body runs collected the same 6,062 markers and their final magnetic
vectors differed by at most `3.27e-13 nT`. The external composite run
also passed its linked checks. At 10 s the three runs had zero markers
in the same wake-core sample. The wake magnetic RMS was 0.575 nT
for both AMPS runs and 0.552 nT for the external run, which collected
7.4% more markers with its cell-tagged absorber. AMPS retained the
signed impact charge in its local store. The self-consistent field
response to that charge and physical lunar validation remain SKIPPED.
[Runs, tests and scope](../../../test_output/gc_pic/lunar-uniform-sphere.PhLPFKqQ/REPORT.md)

### Selectable endpoint absorption in both bounded solvers · 12 December 2026

Both bounded comoving solvers passed with first-contact and cell-mask
endpoint absorption. The two empty-box controls, both external replays
and five input and smoke controls also passed. Both AMPS solvers
collected 6,062 markers with first contact and 6,434 with the endpoint
mask. The external run collected 6,511 using the same 304 tagged cells.
The count gap fell from 6.9% to 1.2% of the external count. The AMPS
wake magnetic RMS increased from 0.575 to 0.606 nT against 0.552 nT
in the external run. The endpoint mode tallies signed collected
charge. The local contact store is available in trajectory mode.
[Runtime selection](../ecsim/SETTINGS.md#uniform-bounded-wind-with-an-absorbing-sphere) ·
[Full comparison](../../../test_output/gc_pic/lunar-absorption-modes.SWfTMRjy/REPORT.md)

### Lunar absorber inside a fixed 2:1 refinement patch

The four sphere runs and two empty-box controls passed for native
constrained ECSIM and composite nodal. The fine patch used the
prior uniform spacing of 424.5 km, with 849 km cells outside it.
The two external reference runs and five AMPS smoke cases passed.
Both AMPS solvers absorbed 6,078 markers with trajectory contact
and 6,480 with endpoint absorption. The external endpoint run
absorbed 6,544. The AMPS wake magnetic RMS was 0.661 nT for contact
and 0.566 nT for endpoint absorption, against 0.618 nT in the
external endpoint run. The fine-region trajectory charge ledger
closed to `3.17e-15` in solver charge units.
[Fixed-patch setup](../ecsim/SETTINGS.md#bounded-wind-with-a-refined-patch-around-the-sphere) ·
[Verification and uniform comparison](../../../test_output/gc_pic/lunar-amr-absorption.DfnSszR3/REPORT.md)

## Selectable sphere geometry · 11 December 2026

The host Lapenta2017 sphere library supports the default analytic
trajectory intersection and the opt-in endpoint geometry. Absorption
in the endpoint model uses the endpoint cell centre. Standalone
reflection is available with either geometry. The input reader and
checkpoint identity carry the geometry selection. The linked test
matrix scored 25 PASS on one and four ranks, including the refusal of
endpoint ambipolar admission. The largest error in the independent
survivor-state comparison was `1.78e-15` in code units. The existing
loaded-sphere field history matched the prior build byte for byte.
All 25 bounded material and restart controls passed, including the
named endpoint setting on four ranks and the legacy trajectory
checkpoint with its original GMRES cap.
The staged charge budget, body field constraints, surface moment
scaling, trajectory-current coupling and AMR Gauss variants have
separate designs. [Policy design](../ecsim/BOUNDARY_AND_AMR_POLICY_DESIGN.md) ·
[Build and test results](../../../test_output/gc_pic/sphere-geometry.5NfcqJkM/REPORT.md)

## Runtime fixed-hierarchy AMR policies · 11 December 2026

The `amr: ecsim` input library selects legacy or conservative marker weights,
collective or cached neighbor publication, and opt-in coarse-side spatial
pre-splitting. Omission retains the compiled AMPS behavior. The mixed-mesh
population fixture selected three coarse cells and added `3, 6, 12, 0`
markers with either one or four MPI ranks. Weight, momentum, kinetic energy
and the tested local CIC weights closed exactly in this dyadic fixture.
The four-rank crossing exercised 14 interrank transfers with zero marker
charge change. Collective and neighbor delivery matched byte for byte there
and in the loaded composite-nodal run. The omitted-policy mover regression
and the explicit legacy SW-1 comparison also matched byte for byte. All 25
SW-1 sphere/restart regression controls passed. Pre-splitting with a body
is refused. Linked mixed-mesh application accuracy with pre-splitting,
phase-space merging, level-local Gauss correction, field-vector distribution
and live regrid transfer still have separate work and gates.
[Input settings](../ecsim/SETTINGS.md#fixed-hierarchy-amr-policies) ·
[Verification report](../../../test_output/gc_pic/amr-runtime-policies.VUcdMiv8/REPORT.md)

## Charged-sphere compatible controls · 11 December 2026

The fixed-AMR edge/face control now solves the Dirichlet electrostatic
initialization from charge and scalar wall data and advances prescribed
signed contact impulses using the conservative Maxwell midpoint update.
The tests verify free-space exactness on three compact meshes, distinguish
a wall-only gradient fault and measure held charge and residual wave energy.
On the actual mixed AMPS mesh the imposed path crosses from fine to coarse.
The separate A0/B0 composite-nodal export replay reproduces the old
geometric charge-loss and sign-reversal controls. The edge/face results
support CS-1, CS-3 and CS-4. They leave the compatible composite-nodal
interface, self-consistent contact time and feedback, the mixed-mesh
reservoir/restart and the 512-unit coupled campaign open.
[Implementation and test record](../../../test_output/gc_pic/charged-sphere-implementation.i2T8s5jk/REPORT.md)

## Full-orbit ECSIM Priority 1 cluster return · 7 December 2026

The local re-score of the returned cold-edge full boxes gives **1 PASS, 3
FAIL, 2 SKIPPED** across the six grid/frame gates. G=8 moving passed. G=8
rest and G=16 rest failed at the first occupied layer. G=16 moving failed
the independent quadrature control in the second time window. Both G=32
cases exceeded cluster resources. The 32 completed signed trajectories
supplied 320 certified solves, with a largest relative residual of
4.991e-13 (rounded upward). One- and four-rank results agreed within budget.
The initial integration applied the shorter GMRES call and longer wall-time
allowance to fine, full-box refinement tests. Eight matched one/four-rank cold
runs gave byte-identical current records. The G=16 compiler stack estimate
for `MoveParticles()` fell from 8,388,720 to 96 bytes. The small periodic
restart suite and four old/new checkpoint cross-reads passed. OpenMP tracker,
dust and stopping-power paths compiled at G=16 block dimensions. The
original ECSIM work packages precede either planetary experiment.
[Verification and open gates](../../../test_output/gc_pic/p1-return-verify.9pC9h7vB/README.md)

### Configurable GMRES iteration budget · 7 December 2026

The production ECSIM electric-field solve now defaults to 30 iterations per
GMRES call. The SW-1 and cold-refinement drivers accept a runtime
`linear_solver: ecsim` block. Traditional build decks can set the shared
fallback through `ECSIMMaxIterPerCall`. Explicit budgets in dedicated
verification drivers still apply. New checkpoints identify the effective cap.

The eight-step cold-edge test passed on one and four ranks with the default
and with a cap of 2. On four ranks the smaller cap took 16 GMRES calls,
used at most two matrix-vector products per call, and gave a largest
independent relative residual of 3.20e-15 against the 1e-12 limit.
The default and an explicit 30 produced byte-identical current files on
one rank. Restart with the same cap passed, changing 41 to 42 was refused,
and the new executable resumed the earlier 200-iteration checkpoint with
an explicit 200. These are local solver checks. The cluster verdicts above
stand on the budgets used in that campaign.
[Settings and example](../ecsim/SETTINGS.md#setting-the-gmres-iteration-budget) ·
[Linked verification](../../../test_output/gc_pic/fo-gmres-cap.qRCz6Uz4/README.md)

### Local P1 quadrature and P2 front comparison · 7 December 2026

Eight new four-rank G=16 cold-edge tile trajectories held the grid and
timestep fixed and doubled axial particle quadrature from 32 to 64. All 64
linear solves met the independent residual limit. The moving-frame
second-window edge sensitivity fell from 0.2098% on the earlier Q16→32 pair
to 0.03173% on Q32→64. At rest the Q32→64 sensitivity also passed (maximum
0.14634%), but the Q=64 edge errors still reached 1.2123% against 1%.
The archived G=32 tile at the same Q and timestep reached 0.3356% or less.
All 16 available G=8/G=16 full-box/tile comparisons met the 0.2% bound.
The original full-box scores stand. New G=32 full-box evidence is pending.

The P2 analysis located the three measurable selective-midpoint front
peaks 2.25–2.50 NORM length units behind the front. All three failed the
overshoot gate while meeting the width gate. At the native coarse/base
peak, the exact-in-time staggered-grid evolution added 7.018 percentage
points relative to continuum translation, and the time integrator added
1.522 points. Continuum translation at that cell lay 2.219 points below
the plateau, giving the measured 6.322% overshoot. The selective model
remains offline. [Report, data, and reproduction](../../../test_output/gc_pic/p1-quadrature-p2-front.nQcXo9ZJ/README.md)

### Magnetic-diffusion input and local full-orbit follow-up · 7 December 2026

The linked default-off front fixture now leaves startup magnetic settings to
ECSIM. On one and four ranks, the no-file and explicit-off field histories
matched byte for byte. Explicit lagged-minmod and constant-midpoint `.in`
files reproduced their respective API runs byte for byte. All 12 linked
cases and three invalid-input controls passed. The 12 field histories also
matched byte for byte after the periodic image ownership fix. These were
configuration checks on the supported uniform periodic deck. [Settings and verification](../../../test_output/gc_pic/fo-magnetic-periodic-recheck.mADu61EN/README.md)

The G=32 sizing model uses the returned G=16 memory and wall-time data.
Its first pilot is conditional on realizing the proposed smaller-block
layout. The three allocated matrix rows per physical corner alone require
about 2,241 GiB across the ranks. The allocation-free rehearsal of the
48-rank mesh found up to 128 physical leaves on one rank under the old
partition cost. The new test-only 128:1 physical-to-image cost gives 7–12
physical leaves on every rank. The real G=32 binary and one-case pilot
plan were prepared locally. [Sizing and cluster pilot plan](../../../test_output/gc_pic/p4-g32-sizing.an0q0iNX/README.md)

The eight-block-per-axis layout exposed extra implicit rows on image
leaves internal to the padded octree. Using the image flag in matrix
assembly, particle-moment deposition, and field updates restored one
set of rows per physical corner. In the matched G=4 four-rank moving
control the row count fell from 2,107,392 to 393,216 and the highest
rank RSS from 27.63 GiB to 7.92 GiB. The corrected current differed
from the ordinary layout by at most 9.54e-18 in NORM. All 12 signed
layout comparisons passed the 0.2% limit. The largest edge difference
was 7.64e-13 of the reference scale. Including the balanced partition
controls, all 22 trajectories and 176 independent solves completed.
The largest relative solve residual was 4.73e-13. The coarse G=4 edge
accuracy and the full-box G=32 qualification remain separate gates.
[Layout and ownership regression](../../../test_output/gc_pic/p1-block-layout.20261207/README.md)

The complete four-rank shared Table replay on the image-ownership
snapshot produced 15 PASS, 11 numerical FAIL and zero infrastructure
ERROR. All failures were fast-wave variants with the 30-iteration
default. Each hit the cap above the requested 1e-8 tolerance on 59 of
60 calls. The standard case produced the same three nonempty diffs
byte for byte with the pre-image-fix code and the same cap. All 11
fast-wave targets passed on the image-ownership snapshot with a cap
of 200 and needed at most 33 iterations. The other 15 targets passed
on their unchanged decks, including all seven comparisons for
`const-field-bc`. [Table replay and isolation](../../../test_output/gc_pic/table-after-image-fix.PkVtYttb/README.md) · [26-target result matrix](../../../test_output/gc_pic/table-after-image-fix.PkVtYttb/edited-deck-matrix.json)

The seven fast-wave decks specify `ECSIMMaxIterPerCall=200` and
`ECSIMMaxRestarts=0`. The standalone `.in` block accepts the same
limits as `max_iter_per_call` and `max_restarts`. The latter counts
additional Krylov calls within a field solve. Each new cycle solves
for a correction to the accumulated estimate using the recomputed
residual `b − Ax`. [GMRES settings](../ecsim/SETTINGS.md#setting-the-gmres-iteration-budget)

All 11 fast-wave targets passed the four-rank Table replay with the
final decks and used at most 33 iterations per solve. The standard
30-iteration/one-restart control met the true `1e-8` solver tolerance
on all 60 solves and reproduced the expected numerical difference
against the Table trajectory. With two iterations per call and one
restart, the separate cold-edge control passed all eight independent
residual checks on one and four ranks. Its largest certified relative
residual was `3.20e-15` against the `1e-12` limit. Disabling restarts
with that cap failed the first certificate as expected. The four-rank
named SW-1 case verified the two runtime keys and the inherited cap
with a restart-only override. [Final deck and runtime results](../../../test_output/gc_pic/gmres-deck-restarts.FIYw0fqy/README.md)

The four-rank, 16³ periodic taper used disjoint correction-off runs to
freeze the absolute admission budgets. The calibrated pilot resolved
128 requests and committed 15, short of the required 64. The central-gap
rows exceeded the 5% relative allowance in 110 of 128 requests. All
113 refusals occurred in linear admission. The final Gauss norm was
0.0553279 with correction off and 0.00633044 with correction on. Efficacy
remains SKIPPED for insufficient exposure. The strict control reproduced
all 129 archived moment records byte for byte. [Pilot and event audit](../../../test_output/gc_pic/fo-gauss-exposure.c0uSsgEa/README.md)

### Local full-orbit follow-up · 7 December 2026

The calibrated 16³ Gauss replay recorded nine pre-admission states and
reproduced all 128 previous decisions, all regional decisions, and the
moment timeline byte for byte. The independent centre-CIC range projection
matched the production image to `2.92e-13` of the active request norm.
The unresolved component matched the connected-support conservation mode
to `1.27e-14` of the active request norm. All sampled gap states had 256
active rows out of 512. The full periodic signed request was at most
`3.98e-16` in NORM charge, while the signed request on the active subset
reached `1.08e-3`. Removing uncovered rows leaves an active request whose
net charge cannot be produced by relocating existing particles. In the
gap, the capped hypothetical endpoint deposit agreed with its tangent
image within `1.53e-17` in the volume-weighted density norm. The pilot
still has 15 commits and 113 refusals. Its efficacy remains SKIPPED.
[Reproduction and format](../../../test/srcGCUniformOscillation/FO_GAUSS_PILOT.md#read-only-audit-of-the-refused-tangent-requests) · [Range audit](../../../test_output/gc_pic/fo-local-closeout.trEm8O5A/p3/range-audit-final.json)

The one- and four-rank AMPS mesh receipts for the bounded 2:1 topology
matched byte for byte. On the periodized geometry, the offline candidate
curl and its weighted adjoint passed independent action and work checks.
Both divergence identities were exact on the uniform control. The refined
candidate had maximum magnetic and electric operator-entry defects of
`0.08333` and `0.94896` in inverse squared normalized length. The three
planted topology/interpolation faults were detected. Existing AMPS
nonuniform solver refusal was reproduced on both MPI layouts. Production
AMR and the wave/crossing gates remain SKIPPED. [Fixed 2:1 operator witness](../../../test/srcGCUniformOscillation/FO_AMR_MAXWELL_OPERATORS.md) · [Matrix results](../../../test_output/gc_pic/fo-local-closeout.trEm8O5A/amr/operators-final.json)

The fresh G=32 transverse tile ran all eight signed Q=64/128 cases on
four ranks at fixed timestep `1/16`. All 64 solves met `1e-12`, with a
maximum certified relative residual of `4.91e-13`. All 16 physical point
and mode checks passed the frozen 1% gate. The worst Q=64/128 sensitivity
was `0.03659%` versus `0.2%`; the largest rest edge error fell from
`0.33553%` to `0.29912%`. The four Q=64 current records matched the earlier
tile byte for byte on the new build. The original full-box verdict remains
SKIPPED at G=32. The 48-rank sizing deck compiled from `2a8e7ec` and its
plan selected the positive moving Q=64 case before launch. [Tile scores](../../../test_output/gc_pic/fo-local-closeout.trEm8O5A/p1/tile-score.json) · [Cluster handoff](../../../test_output/gc_pic/fo-local-closeout.trEm8O5A/handoff/README.md)

The P4 local PMPI replay matched all 70 calls and 14,100,936 inter-rank
bytes between the per-call and cached packing paths. The four owner
current records matched byte for byte. The opt-in maximum-rank timestep
timer completed two profiled and two unprofiled four-rank runs. Initial
states and particle records were exact. The largest evolved-field
difference was `2.17e-19` with profiling and in the unprofiled repeat,
within the existing `2e-11` replay tolerance. The first bytewise
evolved-field check detected those last-bit differences. Local timings
support the recorder check. Cluster whole-step performance remains open.
[Wire comparison](../../../test_output/gc_pic/fo-local-closeout.trEm8O5A/p4/local/wire.json) · [Timing and passivity check](../../../test_output/gc_pic/fo-local-closeout.trEm8O5A/p4/timing/smoke-final.json)

### Charge-compatibility, AMR and timing controls · 7 December 2026

The offline Gauss control used all nine frozen active-support snapshots.
Subtracting each active component's mean from a diagnostic copy of the
request gave 54/54 linear and 54/54 endpoint regional admissions under
the existing relative and absolute limits. The largest relative unresolved
norm was `1.34e-13`. Re-deposition preserved total represented charge to
`6.89e-16` NORM. Restoring the removed mean reproduced 54/54 original
regional linear decisions, including the seven sampled gap refusals.
The original 128-event exposure verdict stays SKIPPED. [Charge-compatibility results](../../../test_output/gc_pic/fo-compatibility-followup.tgIsHrun/p3/result.json)

The offline two-sided AMR projection passed both fixed-interface divergence
identities to `3.18e-15` and `1.68e-15` and the weighted work check to
`1.34e-14`. The uniform curl changed by at most `2.78e-16` per entry.
Baseline divergence defects occurred at interface faces, edges and corners.
The dense projected matrix changed 5.69 million entries beyond two coarse
cell widths, and truncating those changes brought back the divergence
defects. The projection is a compatibility reference. Linked AMR wave and
particle solves remain SKIPPED. [Fixed-interface results](../../../test_output/gc_pic/fo-compatibility-followup.tgIsHrun/amr/result.json)

The P4 paired timing scorer passed nine software controls. Incomplete or
overlapping receipts and changes in the field residual, drift or signed
work prevent a speedup result. The real archived numerical receipt also
passed schema and residual checks with manufactured profile records used
only for parsing. No cluster timing verdict was evaluated. [Timing contract](../../../test/srcGCUniformOscillation/FO_P4_TIMING.md) · [Scorer tests](../../../test_output/gc_pic/fo-compatibility-followup.tgIsHrun/p4/unit-final.log)

### Local compact-interface, Gauss and timing trials · 7 December 2026

The offline AMR fit varied curl coefficients within two and three fine
tiles of the fixed 2:1 interface. Both fits preserved the weighted
field-work identity and reproduced the uniform mesh operator. Both
failed the `2e-13` divergence and affine-action limits. The three-tile
fit reduced the maximum magnetic and electric divergence defects to
`1.128e-3` and `3.265e-3`, while worsening both smooth-field curl
comparisons. The least-squares solves reached their iteration cap. The
results reject the fitted stencils, and linked AMR remains SKIPPED.
[Compact AMR test and reproduction](../../../test/srcGCUniformOscillation/FO_AMR_MAXWELL_OPERATORS.md)

The P4 local timing workflow passed with genuine 32-step profile
records from each of two matched four-rank builds. Across 64 solves the
largest independently bounded relative residual was `9.867e-13`
against `1e-12`. The maximum paired temperature and drift differences
were `4.45e-14` and `3.17e-15` percentage points. Signed work differed
by at most `8.14e-20` in normalized units. A missing step from a copy of
the real receipt scored ERROR, and all nine existing scorer controls
passed. Cluster performance remains SKIPPED. [Local timing result](../../../test_output/gc_pic/fo-p4-local-receipts.xF8cBvuY/local-result-verified.json) · [Timing workflow](../../../test/srcGCUniformOscillation/FO_P4_TIMING.md)

The four-rank periodic Gauss trial ran all eight 128-step trajectories
at fixed timestep and physical taper with the original regional
allowances. The largest reported electric solve residual across 1,024
solves was `9.984e-7`, within the fixture's `1e-6` tolerance. The
single/split axial rules gave 15/20 commits on `16³` and 2/10 on `32³`,
each out of 128 resolved requests. All four efficacy verdicts remain
SKIPPED because 64 commits are required. Splitting axial quadrature
left the gap support counts at `256/512` and `1024/4096` on the two
meshes, respectively. On the fine mesh, 43 single-rule events and 10
split-rule events passed linear admission and then failed endpoint
admission. The independent step-64 re-deposit reproduced the capped
endpoint gap remainder of `1.213e-4` in the volume-weighted density
norm. It was 33.2% of the gap request, up from 1.04% before applying
the displacement cap. The linked fixture build used an enumerated,
hashed overlay of existing diagnostic headers absent from `2102cd7`.
[Gauss grid and quadrature results](../../../test_output/gc_pic/fo-gauss-support.zIWiLFAo/results.json) · [Pilot settings](../../../test/srcGCUniformOscillation/FO_GAUSS_PILOT.md#independent-grid-and-particle-quadrature-comparisons)

### Constrained Gauss replay and compatible AMR transfer · 7 December 2026

The regional Gauss fit imposed the existing per-coordinate `h/64`
displacement cap directly and retained every regional allowance. It
replayed 36 archived pre-admission states. The earlier direction passed
the production admission and endpoint policy on eight states. The new
direction passed on 25, including 17 earlier linear refusals, with
independent endpoint re-deposition. A support-function bound certified
that the other 11 states cannot meet the same limits within the same
displacement box, even allowing the CIC knot crossings. Two coarse
states also failed the active-charge compatibility condition without
the cap. These are fixed-state results. The linked 128-event efficacy
gate remains SKIPPED. [Bounded Gauss replay and reproduction](../../../test_output/gc_pic/fo-gauss-bounded.iYYgKhl3/README.md)

The fixed 2:1 AMR prototype uses edge-integral electric and face-flux
magnetic unknowns with compatible hanging transfers. All 10 offline
checks passed on the uniform and mixed face, edge and corner cases.
The transfer commutators and magnetic divergence of curl were exactly
zero. The largest electric divergence defect and relative work defect
were `1.39e-15` and `3.03e-15`. Halving the spacing reduced the smooth
Faraday error from 2.660% to 0.804% and the projected Ampère error from
1.619% to 0.403%. Equivalent rational integration resolved an initial
roundoff miss in the finer constant-field control. The prototype's
field storage differs from native ECSIM. Linked wave and particle
crossing checks remain SKIPPED. [AMR prototype and verified receipt](../../../test_output/gc_pic/fo-amr-transfer.mAJKd6CQ/README.md)

The refreshed P4 handoff includes pinned source exports, a tested private
build script, the frozen input, the site MPI recorder and the formal
scorer. Both arms rebuilt cleanly and the extracted recorder passed a
genuine four-rank, 32-step-per-arm smoke pair. All 64 independent solve
residuals met `1e-12`, with a maximum of `9.867e-13`. The recorder's
affinity check rejected an altered rank receipt, and all 14 software
controls passed. Cluster performance remains SKIPPED. [P4 transfer archive](../../../test_output/gc_pic/fo-p4-cluster-refresh.A9OyG2uP/ecs-p4-cluster-handoff.2102cd7.tar.gz) · [Local verification](../../../test_output/gc_pic/fo-p4-cluster-refresh.A9OyG2uP/README.md)

### Linked regional Gauss correction and standalone AMR vacuum propagation · 7 December 2026

Three four-rank, 128-step trajectories used the same linked full-orbit
executable, $16^3$ periodic taper, electron load, and field timestep.
With correction off, the final volume norm of the Gauss residual
$R_\gamma$ was 0.0553279. The existing least-squares direction accepted
15 of 128 resolved requests and gave 0.00633044. The opt-in regional
direction accepted 47 and gave 0.00160702. Both enabled arms used the
same six absolute allowances, 5% relative ceilings, $h/64$ displacement
cap and true endpoint tests. Both missed the 64-commit exposure gate.
**P3 efficacy remains SKIPPED.** All 384 field solves met the $10^{-6}$
relative tolerance. Independent scoring recovered both species' moments
from the original logs and checked every regional decision. An older
summary reader had retained only the second species' velocity fields
under the repeated column names. [Pilot and commands](../../../test/srcGCUniformOscillation/FO_GAUSS_PILOT.md) · [Three-arm scores](../../../test_output/gc_pic/fo-gauss-linked-box.SpDSxuvt/linked-scores-final.json)

For 80 of the 81 regional refusals the signed charge requested on the
active cells exceeded what could remain within the regional error
allowances. A tangent displacement conserves signed charge across these
cells. This rules out linear admission for any direction on those
recorded states, even without the cap. Step 99 remains undecided by
this bound. All nine sampled directions per arm reproduced their
independent centre-CIC derivatives and regional trial re-deposits.
[Compatibility bound and MPI controls](../../../test_output/gc_pic/fo-gauss-linked-box.SpDSxuvt/INDEPENDENT_DIRECTION.md)

The standalone AMR test sent normally and obliquely incident vacuum
packets with both transverse polarizations across a fixed planar 2:1
interface. The 20 trajectories span mixed and uniform meshes and an
independent timestep halving. Ten numerical checks passed. The
reflection uncertainty check failed. The largest matched reflected
amplitude was 0.524% of the incident amplitude (upper-rounded), below
the 1% screen. The normal-incidence estimate changed by over 0.40
percentage points under grid refinement and the oblique uniform-grid
return window already contained 1.69–1.81% of the incident signal.
Both exceed the 0.2% allowance for establishing reflection accuracy.
The fine-grid transmitted packet passed the phase and amplitude
limits. Across all trajectories the largest relative energy drift was
$1.19\times10^{-13}$ and the normalized electric and magnetic divergence
residuals stayed below $2.5\times10^{-14}$ and $3.5\times10^{-15}$.
Linked ECSIM AMR propagation and particle crossing remain SKIPPED.
[Vacuum-wave contract](../../../test_output/gc_pic/fo-amr-vacuum-wave.yEBAeJHH/card.md) · [Results and individual controls](../../../test_output/gc_pic/fo-amr-vacuum-wave.yEBAeJHH/result.json)

### Per-cell source of the Gauss refusals on the periodic taper · 7 December 2026

On the four-rank $16^3$ taper, the read-only field and particle histories
account for all 81 refusals of the regional direction. At every one of the
128 steps the 256 centres in the plane $x=4.25$ lacked a movable-electron
charge derivative. Both stored net-charge densities were zero in every cell
of this plane. Its signed Gauss request came from electric flux through the
faces at $x=4$ and $x=4.5$. An independent sum of corner $E_x$ reproduced
the plane's integrated request to $2.2\times10^{-19}$ NORM charge. The
support stayed fixed through the physical pushes and numerical relocations.
The correction-off control already had a plane imbalance on the first push.

For 80 refused events the compensating signed request over the active
cells exceeded the charge that could remain under the frozen regional
limits. At the remaining refusal, step 99, the returned direction exceeded
the left-bulk allowance by 1.88%. An independent displacement on the same
captured particles used 88.003% of each of the six allowances at the
re-deposited endpoint. Its largest component was $0.0013182h$ against
the $h/64$ cap. The full-domain residual decreased at full length, and
reversing the displacement failed all six linear checks. Five linked runs,
including two same-binary observer-disabled controls, completed 640 field
solves. The observer preserved every regional and legacy step decision.
The regional trajectory still committed
47/128 events against the required 64. **P3 efficacy remains SKIPPED.**
[Source attribution and controls](../../../test_output/gc_pic/fo-gauss-attribution.3oxg5UUh/ATTRIBUTION_RESULTS.md) · [Step-99 witness and replay](../../../test_output/gc_pic/fo-gauss-attribution.3oxg5UUh/STEP99_RESULTS.md) · [Pilot configuration](../../../test/srcGCUniformOscillation/FO_GAUSS_PILOT.md)

### Reflection and transmitted-wave accuracy on the finer planar 2:1 mesh · 7 December 2026

All 16 reflected-amplitude comparisons passed the 1% limit and the
0.2-percentage-point allowance for estimating reflection. The test used
normal and oblique incidence, two polarizations, two grid pairs and
two timesteps. The largest reflected amplitude was 0.09515% of incident
amplitude and the largest uncertainty estimate was 0.10179 percentage points.
The oblique incident and return windows were selected from the analytic
packet and uniform-grid controls before the mixed-grid runs. Extending
the periodic box and shifting the downstream interface were scored
independently. The campaign scored 30 new trajectories and six
hash-verified trajectories from the preceding normal-incidence campaign.

The absolute transmitted-phase and amplitude checks passed, along with
the energy and divergence checks. At fixed $\Delta t=1/80$, halving the
coarse spacing from $1/8$ to $1/16$ increased the normal TE waveform
error against continuous-time Maxwell propagation from 1.611% to 2.939%.
The physical waveform refinement check failed for both polarizations at
both angles. Comparing the same traces against the independently computed
dispersion of the midpoint time integrator isolated a decreasing spatial
error in each channel. For normal TE that error fell from 1.503% to
0.0972%. The opposing spatial and temporal errors matter when interpreting
the physical convergence result. **20 checks passed and two failed;
linked ECSIM AMR wave propagation and particle crossing remain SKIPPED.**
[Pre-run contract](../../../test_output/gc_pic/fo-amr-separated-wave.JQgvmp4O/card.md) · [Wave results](../../../test_output/gc_pic/fo-amr-separated-wave.JQgvmp4O/result.json) · [Midpoint analysis and reproduction](../../../test_output/gc_pic/fo-amr-separated-wave.JQgvmp4O/README.md)

### Ampère current through the unsupported taper plane · 7 December 2026

The read-only Ampère ledger replayed 128 pushes each with correction off
and with the linked regional direction. All 256 field solves met the
original $10^{-6}$ residual tolerance. The ledger used the assembled
Maxwell source and the returned solve increment, checked the actual
magnetic curl against the canonical periodic field, and tracked field
storage separately. The largest error in the difference of face fluxes
was $2.29\times10^{-20}$ in NORM units.

On both trajectories the explicit and implicit normal-current terms
vanished at $x=4$ throughout. At $x=4.5$ the first explicit deposit
changed the electric flux by $-4.51042\times10^{-4}$, 99.92% of the
observed increment. An independent calculation from the original
marker loading recovered that deposit. The nearest electrons were
at $x=4.875$. Their corner-CIC current reached $x=4.5$, while their
centre-CIC charge could reach only $x=4.75$ and $5.25$. The implicit
mass response contributed $-3.59565\times10^{-7}$ on that push.
Over 128 pushes its RMS flux contribution was about 3.1% of the
explicit current contribution. The transverse plane sum of the
magnetic curl was at roundoff and the largest signed solve
contribution was $2.04\times10^{-9}$. This identifies the current
term producing the imbalance on the fixed taper. The regional arm
reproduced 47/128 commits and **P3 efficacy remains SKIPPED**.
[Linked report and reproduction](../../../test_output/gc_pic/fo-gauss-ampere.mAkNSSdd/README.md) · [Independent first deposit and integrated histories](../../../test_output/gc_pic/fo-gauss-ampere.mAkNSSdd/FIRST_DEPOSIT.md)

### Independent timestep refinement at the fixed planar 2:1 interface · 7 December 2026

The standalone vacuum rerun kept the original packets, meshes, probes
and physical waveform reference and added $\Delta t=1/160$ and $1/320$.
The physical waveform error decreased on halving the grid spacing in
both normal channels at both new timesteps. At $1/320$ the normal TE
error fell from 1.319% to 0.098%, and the TM error fell from 1.475% to
0.374%. All 11 normal-incidence checks passed. The largest reflected
amplitude was 0.10570% of incidence against a 1% limit, and the largest
support estimate was 0.13536 percentage points against 0.2. The prior
$1/80$ physical-refinement failure is retained.

The two coarse oblique TM uniform backgrounds, 0.100968% and 0.100183%,
exceeded the frozen 0.1% pre-mixed prerequisite. The formal oblique
result is **SKIPPED**. A separately preregistered transmission-only
diagnostic measured the same physical window at both new timesteps.
At $1/160$ the oblique physical waveform error increased on grid
refinement for both polarizations. At $1/320$ it decreased from 0.323%
to 0.181% for TE and from 0.542% to 0.294% for TM. Independent nested
time differences gave observed temporal orders of 1.851 to 2.0003
across the eight primary mesh and polarization channels. The tested
period and far-interface sensitivities were smaller than the observed
oblique grid improvements at $1/320$. The full campaign completed
36 trajectories and 129,600 midpoint steps. Production
AMPS AMR wave and particle crossing remain **SKIPPED**.
[Run report](../../../test_output/gc_pic/fo-amr-timestep.6mPbxf84/README.md) · [Independent common-time comparisons](../../../test_output/gc_pic/fo-amr-timestep.6mPbxf84/COMMON_TIMES.md)

### Native versus trajectory charge transport on the periodic taper · 7 December 2026

The correction-off full-orbit replay followed all 7,168 particles
on four ranks through 128 pushes and reproduced the prior physical
moments exactly. The direct-centre path integral balanced independently
deposited charge on every cell. The largest one-push and staggered
two-push residuals were $5.21\times10^{-18}$ and $2.61\times10^{-18}$
NORM charge. The actual solver current agreed with an independent
corner-CIC deposit of the mover midpoint on the two faces.

The direct-centre trajectory transfers were zero at both $x=4$
and $x=4.5$, separately for each species. The native current at
$x=4.5$ gave up to $6.87143\times10^{-5}$ NORM charge per matched
step and $1.08897\times10^{-3}$ peak absolute cumulative transfer.
Integrating the native corner shape along the paths changed the
right-face transfer from the native midpoint value by at most
$1.68209\times10^{-9}$ NORM charge. The disparity at this plane comes
from the difference between the charge and current shapes. Its
periodic divergence is field-visible, with the exact Fourier-null
part at roundoff. The replay is a diagnostic on the recorded taper.
**P3 efficacy remains SKIPPED.**
[Linked trajectory and solver-current report](../../../test_output/gc_pic/fo-gauss-taper-path.X0gqfyAG/README.md) · [Independent plane integral](../../../test_output/gc_pic/fo-gauss-taper-path.X0gqfyAG/INDEPENDENT_PLANES.md)

### Compatible Maxwell operator on the linked fixed 2:1 AMPS mesh · 7 December 2026

A test-only linked branch assembled the compatible order-two edge and
face operator over the real 512-cell uniform and 960-cell mixed AMPS
meshes on one and four ranks. The mixed mesh had 448 coarse cells and
512 fine cells. Across its three coarse–fine interface planes, 160 of
192 fine face tiles connected different MPI owners in the four-rank
layout. The initial hierarchy check rejected the card's refined
extent. The erratum records the actual $[0,4)^3$ octant and the
corrected check was used in all four final runs.

The affine native-corner to cochain to cell-centre curl comparison
closed exactly. The three transfer commutators and both incidence
compositions were zero. The largest normalized weak electric
divergence was $1.22\times10^{-14}$, and the largest independent
operator-action difference was $5.06\times10^{-14}$ against
$2\times10^{-13}$. The operator detected the planted edge
weight, transpose scatter and duplicate ownership faults. The
diagnostic uses its own cochain storage on the linked production
mesh. The existing nonuniform-resolution guard was exercised on one
and four ranks. Later sections record linked vacuum advancement and
prescribed particle crossings. Production adaptive Maxwell remains
**SKIPPED**.
[Linked operator report](../../../test_output/gc_pic/fo-amr-linked.8PTb0FjL/README.md) · [Separate MPI face count](../../../test_output/gc_pic/fo-amr-linked.8PTb0FjL/cross-rank-faces.json) · [Fixture erratum](../../../test_output/gc_pic/fo-amr-linked.8PTb0FjL/ERRATUM.md)

The separate oblique background screen replayed the prior candidate A
rejection and evaluated the already declared backups B and C in order.
B's worst uniform return was 0.105969% of incidence. C passed all 12
uniform grid, timestep and polarization combinations at $1/160$ and
$1/320$, with a worst return of 0.0833061% against the 0.1% prerequisite.
Independent extraction reproduced all 24 B/C ratios exactly. These
uniform and analytical controls select C for a subsequent mixed-mesh
reflection test. That reflection result remains **SKIPPED**.
[Oblique screen and reproduction](../../../test_output/gc_pic/fo-amr-oblique-rescreen.OwFXqne7/README.md)

### Field-only Gauss projection on the periodic taper · 8 December 2026

The two matched four-rank runs completed 128 field solves each with
particle relocation disabled. The native arm reproduced all archived
moment records. After each ordinary push and charge deposit, the
projected arm removed the part of the symmetric half-charge Gauss
residual in the range of the native electric divergence. The applied
increment agreed with an independent Fourier reconstruction within
$2.30\times10^{-16}$ over the run, and the next solve read the
published electric field exactly on both measured faces.

The final RMS symmetric Gauss residual fell from $2.444\times10^{-3}$
in the native arm to $4.39\times10^{-16}$ after projection. Even with
this intervention, the next native field advance regenerated a residual
before every nontrivial projection. The maximum pre-projection RMS was
$2.083\times10^{-4}$. The native peak electric-flux difference between
$x=4$ and $4.5$ was 0.0141358, while the largest post-projection difference
was $5.74\times10^{-16}$. The projection initially removed
$2.772\times10^{-6}$ NORM energy. Across all 128 events its net added
energy was $3.411\times10^{-4}$, and the terminal electron velocity
variance increased from $1.179\times10^{-6}$ to $4.627\times10^{-6}$.
The matched runs establish sensitivity to the applied field impulse on
this cold taper. **Particle-correction efficacy remains SKIPPED.**
[Linked projection report](../../../test_output/gc_pic/fo-gauss-field-projection.DUvXy90Y/README.md) · [Independent field and energy balance](../../../test_output/gc_pic/fo-gauss-field-projection.DUvXy90Y/independent-projection-flux.json)

### Linked fixed-interface vacuum advancement · 8 December 2026

The compatible edge/face operator advanced a source-free Maxwell
initial-value problem on the actual uniform and mixed 2:1 AMPS meshes
on one and four ranks. All 224 implicit-midpoint advances passed the
equation, energy and divergence checks. The largest differences from
the independent sparse midpoint histories and between rank layouts were
$1.58\times10^{-13}$ and $6.88\times10^{-16}$, respectively. The largest
relative independently computed energy drift was $2.89\times10^{-15}$.

At fixed mixed topology, halving the timestep from $1/32$ to $1/64$
to $1/128$ reduced the final error against the continuous-in-time
semidiscrete solution from $1.156\times10^{-3}$ to $2.948\times10^{-4}$
to $7.406\times10^{-5}$. Independent quadrature of the actual
linked leaf fields reproduced their total endpoint energy within
$4.21\times10^{-16}$ relative. On the four-rank mixed mesh the fine
region lost 0.15166% of the total initial energy at the finest timestep,
balanced by the gain on coarse leaves. This is a linked evolution of
the diagnostic cochain state. Production adaptive ECSIM remains
**SKIPPED**.
[Linked vacuum report](../../../test_output/gc_pic/fo-amr-linked-vacuum.rKljD2Th/README.md) · [Independent leaf energy](../../../test_output/gc_pic/fo-amr-linked-vacuum.rKljD2Th/independent-leaf-energy.json)

### Candidate C mixed-mesh oblique vacuum scattering · 8 December 2026

The screened oblique packet completed all 12 new mixed-mesh
trajectories and passed all 11 frozen standalone checks. The maximum
matched reflected amplitude was 0.180723% of incidence against a 1%
limit. The maximum support estimate was 0.178899 percentage points
against 0.2. The grid-pair change dominated that estimate. The longer
period and shifted far-interface cases use the same physical windows
and are included in the support score.

At $\Delta t=1/320$ coarse-to-fine physical waveform error fell from
0.519% to 0.267% for TE and from 0.678% to 0.355% for TM. The fine-grid
phase errors were at most 0.002791 radians and amplitude deviations
at most 0.212%. At $1/160$ refinement increased the error for both
polarizations because of the cancellation between temporal and
spatial errors. The frozen physical refinement gate uses the smaller
timestep. Independent scalar Fourier and probe calculations reproduced
40 scattering and transmission metrics to $4.45\times10^{-16}$.
The linked diagnostic time advance has its own evidence above.
Production AMR plasma waves remain **SKIPPED**.
[Standalone oblique report](../../../test_output/gc_pic/fo-amr-c-scattering.GQi9KEMy/README.md) · [Independent raw-probe calculation](../../../test_output/gc_pic/fo-amr-c-scattering.GQi9KEMy/independent-c-scatter.json)

### Prescribed particle crossings on the fixed 2:1 AMPS mesh · 8 December 2026

The production Lapenta2017 full-orbit push, particle lists and MPI
exchange passed all 12 cases on uniform and mixed meshes with
one and four ranks. All 14 force-free paths on the four-rank mixed
mesh switched rank across the 2:1 interface, covering both
directions through every face and edge orientation and the corner.
All four uniform-B paths also changed rank at both timesteps. The
scorers checked 1,752 marker records including launch,
with unique ownership, the correct cell list, and exact represented
weight and charge throughout. Deleting or duplicating a marker record
was detected.

The force-free trajectories were exact. The largest position and
velocity differences from the discrete uniform-B orbit were
$1.78\times10^{-15}$ and $3.33\times10^{-16}$ NORM. When the timestep
was halved, the endpoint errors against the staggered continuum orbit
fell by factors 4.02091 in position and 4.05516 in velocity. The
fixture uses prescribed fields, a common base weight and a common
global timestep. Self-consistent AMR coupling, level-dependent
weights, local timesteps and dynamic regridding remain **SKIPPED**.
[Linked crossing report](../../../test_output/gc_pic/fo-amr-particle-crossing.VqCpUjhU/README.md) · [Independent orbit and ownership check](../../../test_output/gc_pic/fo-amr-particle-crossing.VqCpUjhU/independent-crossings.json)

### Gather, transpose scatter and mass response on the linked AMR mesh · 8 December 2026

All four mesh and rank combinations passed the candidate cochain
particle-work test. The independent sparse construction reproduced
the field gathers and the two-sided response
$M=\sum_p q_p w_p a_p G_p^T\alpha_p G_p$, with
$a_p=\Delta t q_p/(2m_p)$ and $G_p$ the constrained electric gather.
The worst normalized reference difference was $5.33\times10^{-15}$,
including the inverse electric metric, against $2\times10^{-13}$.
On four ranks, five of the 16 mixed-mesh markers contributed
to remote masters through hanging entities, with 60 distinct
marker–master pairs. Particle kinetic work and field work agreed
within $1.77\times10^{-17}$ NORM and one- versus four-rank results
within $2.22\times10^{-16}$. All five planted faults were detected
on the mixed mesh.

The array reductions in the witness establish the algebra and
ownership accounting. Production sparse scatter communication,
trajectory continuity at coarse–fine interfaces and a coupled
AMR plasma advance remain **SKIPPED**.
[Linked work report](../../../test_output/gc_pic/fo-amr-particle-work.k3hAuN6l/README.md) · [Independent sparse score](../../../test_output/gc_pic/fo-amr-particle-work.k3hAuN6l/score.json)

The two particle modes also passed all 16 cases after both were wired
into the same private build of GCCenterHalo. Their raw results were
byte-identical to the separate first runs. The mixed four-rank
cochain and vacuum branches passed in that build, with a byte-identical
vacuum field history.
[Combined fixture replay](../../../test_output/gc_pic/fo-amr-integrated.5rU2O5D1/README.md)

### P3 periodic taper with matched projection cadence · 8 December 2026

All four new linked runs completed through $t=16$ on four ranks and
passed the projection, Ampère, energy and particle-moment checks. The
projected arms applied the field impulse every $1/8$ time unit, for
128 events at both timesteps. The physical comparison uses the same
faces at $x=4$ and $4.5$, with equal $1/8$-unit windows and the first
incomplete staggered window omitted. The direct-centre trajectory
transfer at these faces vanished by species in all six histories
including the archived base pair. The largest corresponding
plane-balance error with the AMPS deposited charge was
$4.85\times10^{-16}$ NORM charge.

| $h$ | $\Delta t$ | Peak native current mismatch rate | Peak native Gauss RMS | Net electric work added by projection | Final projected minus native electron velocity variance |
|---|---|---|---|---|---|
| $1/2$ | $1/8$ | $5.49714\times10^{-4}$ | $2.54122\times10^{-3}$ | $3.41143\times10^{-4}$ | $3.4483\times10^{-6}$ |
| $1/2$ | $1/16$ | $5.49694\times10^{-4}$ | $2.56054\times10^{-3}$ | $3.47124\times10^{-4}$ | $3.4129\times10^{-6}$ |
| $1/4$ | $1/8$ | $3.56408\times10^{-4}$ | $4.08265\times10^{-3}$ | $5.15484\times10^{-5}$ | $3.1241\times10^{-7}$ |

Halving the timestep left the native current mismatch essentially
unchanged. Halving the grid spacing reduced its peak rate by 35.2%
and its peak accumulated signed charge magnitude by 7.8%, while
increasing the peak native Gauss RMS by 60.7%. The fine-grid
projected arm reduced the post-event Gauss RMS to
$1.34\times10^{-14}$ or less. It still had a
$1.101\times10^{-3}$ peak accumulated current discrepancy, compared
with $1.004\times10^{-3}$ in the fine native arm.

The fine mesh has eight times the markers at the same markers per
cell. The comparison therefore includes both discretization and
sampling changes. The velocity variance includes coherent motion.
The field impulse added net energy on every tested resolution and
provides a controlled sensitivity experiment. Particle-correction
efficacy and bounded application impacts remain **SKIPPED**.
[Paired taper report](../../../test_output/gc_pic/fo-gauss-refinement.INAVyFlD/README.md) · [Independent flux comparison](../../../test_output/gc_pic/fo-gauss-refinement.INAVyFlD/INDEPENDENT_FLUX.md)

### P4 cluster handoff pinned to 36e9331 · 8 December 2026

The new transfer archive contains the AMPS, SHARE and util sources,
the frozen SW-1 input, the baseline allocation patch, and instructions
to install, probe rank affinity, run both timing layouts and return
complete or partial receipts. Both variants rebuilt locally from the
packet. The serialized four-rank pair passed the numerical and
launcher checks for all 32 steps per arm. The largest independent
solver residual was $9.867\times10^{-13}$ against $10^{-12}$.
All 14 timing scorer controls passed. The cluster performance decision
requires the two reserved layouts and their five alternating matched
pairs per layout.
[Transfer archive](../../../test_output/gc_pic/fo-p4-cluster-handoff.LA4nl4F3/ecs-p4-cluster-handoff.36e9331.tar.gz) · [Agent instructions](../../../test_output/gc_pic/fo-p4-cluster-handoff.LA4nl4F3/p4-cluster/AGENT_INSTRUCTIONS.md) · [Local smoke score](../../../test_output/gc_pic/fo-p4-cluster-handoff.LA4nl4F3/local-smoke-result.json)

### P4 local ownership change and packing measurements · 8 December 2026

The forced uniform-mesh repartition moved six of eight physical blocks
and 23,040 of 30,720 markers between four ranks. Each rank rebuilt the
halo once after the ownership change. Marker state and weight were
preserved exactly. Cached and per-call builds agreed bit for bit before
and after redistribution. The largest cross-partition scaled RHS
difference was $3.19\times10^{-19}$. The 104-collective PMPI comparison
matched all 24,799,320 inter-rank bytes. The no-move run matched the
initial source, and the retired halo triggered its generation guard.

Direct allocator instrumentation measured 62 packing allocations per
rank per steady preparation with fresh buffers and zero with cached
buffers in both dense and sparse fixtures. The cached dense workspace
retained 194,304 bytes per rank. The sparse maximum was 518,528 bytes.
The dense 32-step pair passed independent residual, moment and
signed-work checks. In that local pair, the time inside packing
allocator calls was about 0.0024% of the whole step and time inside the
halo collective, including wait, was about 5.3% for the per-call arm.
These are local attribution measurements. The pinned handoff still
replayed its smoke score exactly. The cluster performance result is
recorded below.
[Local test report and replay](../../../test_output/gc_pic/fo-p4-local-closeout.BsT8yTHP/README.md) · [Scores](../../../test_output/gc_pic/fo-p4-local-closeout.BsT8yTHP/score.json)

### P4 cluster timing result · 8 December 2026

The returned Voyager report records five complete matched pairs on each
layout. All ten passed the numerical checks. The target layout, four
ranks across two nodes, saved 0.225% on average and had a one-sided 95%
upper bound of 0.533%. The 5% target therefore **FAILS**. The small
layout, four ranks on one node, saved 0.106% on average and had a
one-sided 95% lower bound of −0.059%. It **PASSES** the 2%
non-regression gate. The P4 workspace experiment is complete for this
fixture. The result supports buffer reuse and establishes the measured
scope of the performance benefit.

The local handoff archive hash matches the report. Independent scoring
of the report's rounded pair times reproduces the stated confidence
bounds. The raw cluster receipts are pending transfer for a full
independent replay.
[Cluster report](../../../REPORT.md#timing-steps-932-paired-maximum-rank-whole-step-times)

### Unequal AMR weights, bounded sphere admission and magnetic diffusion · 8 December 2026

The six prescribed AMR crossings at base weights 2 on coarse blocks
and 8 on fine blocks passed trajectory and ownership checks on one and
four ranks. They failed represented-charge conservation. The ordinary
Lapenta migration kept the individual correction factor while the
destination block changed the base weight. Represented charge changed
by factors of 4 and 1/4 in opposite directions. A virtual fine-grid
centre-CIC oracle closed the same one- and two-push trajectories to
`5.15e-16` with fixed marker charge (two-push maximum `2.58e-16`). Including the measured weight change as
a destination source closed the one-push balance to `1.78e-15`.
The twelve archived equal-weight geometry cases still passed the scorer.
The mixed live Maxwell path remains outside this test.
[Crossing contract](../../../test_output/gc_pic/fo-three-local.4amDN8Vl/amr/card.md) · [Charge ledger](../../../test_output/gc_pic/fo-three-local.4amDN8Vl/amr/result.json)

The bounded correction-off sphere runs reached `t=16`. Seed 101 had
no outer-wall loss, net retained charge `−0.103759765625` in normalized
charge units, and inlet-disc depletion starting in the `[11,12)` bin for
both species. The independent OFF seeds 203 and 307 set the volume-weighted
absolute admission bound to `0.0037633234089945178` before the ON run.
The ON run returned **ERROR** during push 7, after six genuine requests and
six endpoint line-search refusals. An independent sparse replay of the
step-7 request reproduced the 1,024-iteration normal-residual failure.
Its normalized normal residual was `8.59e-7` versus the existing
`1e-14` tolerance. The offline extended iteration converged in 2,428
steps and left 0.870% of the active request unsupported. The linked run
kept the original settings. The 128-event efficacy gate remains **SKIPPED**.
[OFF metrics](../../../test_output/gc_pic/fo-three-local.4amDN8Vl/p3/off-metrics.json) · [Six periodic spectra](../../../test_output/gc_pic/fo-three-local.4amDN8Vl/p3/homogeneous.json) · [ON log](../../../test_output/gc_pic/fo-three-local.4amDN8Vl/p3/on-101/run.log) · [Tangent replay](../../../test_output/gc_pic/fo-three-local.4amDN8Vl/p3/tangent-step7.json)

Both offline midpoint diffusion arms with the saturating sensor
`8χ/(1+7χ)` **FAILED** the paired front/wave rule. Caps of `a/c=1/8` and
`1/4` passed zero and one of the three resolvable front points, respectively.
On the fine grid at the base timestep, the normalized rotation discrepancies
were `1.44e-3` and `3.52e-2` against the `1e-10` gate. The larger cap also
failed wave purity in that case. The previous evaluator results replayed
exactly. [Diffusion screen](../../../test_output/gc_pic/fo-three-local.4amDN8Vl/p2/result.json)

An external offline replay reproduced all 42 trial refusals on the six
completed sphere events. Geometry-safe bounded directions on the saved
states left 1.135%, 1.963%, 1.521% and 4.266% unsupported on events
1–4 under the same 5% ceiling. The linear box lower bounds on events
5–7 were 11.62%, 24.51% and 36.89%. A fresh linked run is required
to evaluate the trajectory after the first accepted correction. In
the periodic magnetic model the old-time sensor's one-step relative
gains were 1.72–2.87 in all four failing wave rows and close to unity
in the eight passing rows. The revised proposal specifies a bounded
Gauss direction and an absolute perturbation-growth screen before the
existing coupled tests. [External review results](../../../test_output/gc_pic/ecs-local-external-review.36e9331-v2/review/checks/ecs_local_checks.out) · [Revised local work packages](../ecsim/FULL_ORBIT_IMPROVEMENT_PROPOSAL.md#appendix-b-local-work-packages-after-the-8-december-ecsim-tests)

The P1-only Voyager packet passed checksum verification, fresh unpack and
selection of `[32,4,64,48,"taper","moving","laboratory",1]` from the frozen
plan. The sizing case awaits transfer and execution on Voyager.
[Agent instructions](../../../test_output/gc_pic/fo-three-local.4amDN8Vl/p1/amps-p1-voyager/AGENT_INSTRUCTIONS.md) · [Transfer archive](../../../test_output/gc_pic/fo-three-local.4amDN8Vl/p1/amps-p1-voyager.tar.gz)

### Owner-based weight transport, bounded Gauss direction and magnetic sensor tests · 8 December 2026

The opt-in host Lapenta2017 policy preserved represented charge on all six fixed 2:1 straight and gyromotion crossing cases. All 63 final linked cases met their criteria, including seven typed refusal controls. Poisoned nonowner weights, reversed weight contrast and a neutral pair scored by species also passed. A newborn deposited charge 4 at its first owner and again after its next crossing. The 54 sphere regression cases and eight new three-block reflection cases passed. In the latter, a four-rank marker launched on rank 1, struck the sphere on rank 0 and arrived on rank 2, with represented weight 1.21875. All 24 markers reached their expected physical owners after a periodic wrap; on four ranks 16 crossed a rank boundary. The equal-weight controls matched all 30 archived rank output files byte for byte. These prescribed-field tests measure marker conservation and trajectories. A self-consistent adaptive Maxwell calculation and fine-level particle statistics have separate acceptance requirements. [AMR scores](../../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/amr/final/README.md)

On seven archived sphere states the new constrained Gauss direction and its independent deposit check agreed on one and four ranks. Events 1–4 left 2.082%, 2.862%, 3.010% and 4.483% of the requested density change unsupported at the endpoint. Events 5–7 had linear refusal certificates on the full displacement box. An independent knot-split nonlinear bound also excluded admissible endpoints for these three archived states. This result only applies to the saved trajectories. The original 42 rejected trial lengths reproduced byte for byte. On the fresh seed-101 matched trajectory the linked solver accepted events 1–6 and returned full-cap linear refusals for the other 122 genuine requests. It accepted 6/128 overall and 6/88 in the common pre-depletion interval through $t=11$. The pilot thus falls below the 50% admission gate. Physical efficacy remains **SKIPPED**. Both arms completed 128 Maxwell solves with a peak relative residual of 1.683e-13 against 5e-13 and no wall losses. On the new trajectory independent exact-deposit bounds also excluded events 7 and 8. [Paired metrics](../../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/p3/paired-metrics.json) · [Pilot evidence and provenance](../../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/p3/README.md) [Kernel decisions](../../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/p3/kernel-score.jsonl) · [Independent bounds](../../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/p3/reference.jsonl)

The revised magnetic sensor at $a/c=1/4$ passed the feedback check, all four wave cases and all 32 signed perturbation probes. All three fronts with measurable native ringing still **FAILED** the half-overshoot requirement. Their excesses fell to 56.33%, 52.27% and 79.84% of native. The fourth native front was below the scoring floor. The combined physical gate failed, so the linked candidate test is **SKIPPED** and this experimental sensor has no production selector. Magnetic diffusion defaults off. [Frozen card](../../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/p2/card.md) · [Physical and numerical scores](../../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/p2/final/feedback.json)

All **26/26** existing four-rank field-solver Table targets passed on the final frozen production-source snapshot. The 81 comparison files were empty, including magnetic reconnection (scalar, OpenMP and AVX256), fast waves and all seven constant-field-boundary comparisons. The reference manifests matched before and after the run. [Field-solver results](../../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/regression/verified-results.tsv) · [Combined numerical report](../../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/RESULTS.md)

### Bounded self-consistent AMR crossing · 8 December 2026

The coupled edge/face fixture uses the live AMPS mesh and invokes the
scalar Lapenta2017 rotation, drift, weight conversion and exchange.
On base `40b400e` with the fixture changes, **224/224 linked cases**
passed across the three meshes, both timesteps and one/four ranks
(1,344 pushes). All 80 weight-contrast
comparisons matched bitwise on their own layout. There were
72 and 72
remote coarse–fine transfers in the two launch directions. The
maximum true relative field residual was
`2.498e-13` against `5e-13` with at most
42 Arnoldi iterations. The maximum relative
work error was `7.209e-16`. All 11 planted
faults were detected. The independently replayed per-species leaf
transport closed exactly, and all 20 exact same-trajectory cochain
checks agreed. Five native prescribed-crossing records and two
final-build nominal coupled records matched their archived data
byte for byte.

Both complete nightly field-solver families still need their paired
pre/post regression. The periodic nodal comparison and resolved waves
remain **SKIPPED**. The external reference build lacks an available
pinned AMReX installation and executable in the inspected checkout.
AMPS's linked verification build has no AMReX dependency.
[Campaign, build, and replay evidence](../../../test_output/gc_pic/fo-amr-coupled.dn5k8hzl/README.md) ·
[Test documentation](../../../test/srcGCCenterHalo/COUPLED_AMR_CROSSING.md)

### Runtime ECSIM method selection and bounded nodal smoke · 8 December 2026

The dedicated bounded full-orbit driver accepts `native`, `edge-face`
and `composite-nodal` in its own `.in` method block. All 19 positive
MPI runs and three input refusals passed. The native omission/explicit
controls and the archived edge/face controls matched byte for byte.
Both nodal weight contrasts reproduced the equal-base run bitwise.
Nine nodal histories passed the independent sparse reference with
maximum field discrepancy 3.330e-14. The four-rank mixed driven arm
included six remote refinement crossings. The first linked vacuum
history failed its field comparison. Tightening the bounded prototype's
internal solve target restored agreement under the original gate.
AMPS was built without AMReX. Periodic comparison A, native-periodic
comparison N, resolved waves and application exposure are pending.
The independent score reproduced byte for byte with single-threaded
BLAS. Offline full-history sizing on the coarse, mixed and fine bounded
meshes supports the proposed $10^{-14}$ volume-weighted vacuum
certificate with a direct reference. The weighted nodal GMRES stop
at $9\times10^{-15}$ passed 12 linked vacuum runs covering all three
meshes, both timesteps and one/four ranks. The largest independently
certified residual was $3.74\times10^{-15}$, rounded upward. The largest
field discrepancy used less than 1% of its gate. The linked zero-RHS and
one-iteration controls and the scorer's threshold and corruption controls
passed. Four edge/face runs and six loaded nodal runs reproduced archived
receipts byte for byte. The edge/face history budget at its current
tolerance is open. The linked particle-crossing evidence covers positive
x at $\Delta t=1/8$. Its other directions, half-step launches and
particle-coupling fault controls remain open. The nodal missing-transpose
fault also remains open.
[Integrated test proposal](../../../test/srcGCCenterHalo/COUPLED_AMR_CROSSING.md#composite-nodal-verification-proposal) ·
[Weighted vacuum campaign](../../../test_output/gc_pic/nodal-vacuum-linked.cZHh1tNJ/README.md) ·
[Original method selection campaign](../../../test_output/gc_pic/fo-amr-three-methods.xB33LWeT/README.md)

## Independent verification of the Phase 2 snapshot

The snapshot taken at `2026-12-01T01:07:37Z` on `6f3fb72` recorded **22 PASS and 2 FAIL** for the 24 four-rank nightly Table targets in `pic-field-solver`. The committed base passed 24/24. Re-scoring the retained diffs with the repository's nightly parser reproduced both counts. All 27 `src/pic` core suites were selected and recorded 25 PASS and 2 SKIP for the optional `native-field-line` capability. Fresh linked runs on the candidate passed GCV-24 (8/8 layouts) and GCV-04 NORM with the legacy pair (13 base and 9 sphere gates). The run report, source manifest, raw diffs and per-target scores are under `test_output/gc_pic/phase2-verification.20261201T0107Z/`.

- The earlier stream report missed `test_magnetic-reconnection_avx256[6].diff`. The isolation build restored the Phase 1c AVX charge and mass expressions, with the mass values unchanged. It passed and matched all 20 products from the committed base bytewise. The archived conversion log shows a one-ULP change for each species' charge. On the full matched mesh, the relative RMS differences at output 200 are 89.3% for vector E and 3.27% for vector B. The weaker B components differ by 59.1% for B_y and 65.8% for B_z. A physics-based comparison for this sensitive run requires review before any reference change.
- Four constant-field subchecks of `const-field-bc` passed. Both solar-wind species differ from the frozen four-rank reference with D28. The 12 varying columns are the six field components printed in code units and SI. Relative vector RMS differences are 8.89% for E and 8.50% for B. The peak E_x discrepancy is 0.949 mV/m, 62.1% of the reference E_x peak. The bounded full-orbit path still calls the closed-range `SyncE()`. The shared-corner stale-E mechanism was demonstrated for GC before its repair. Its impact on full-orbit outputs needs a linked one-rank versus four-rank witness before reviewing the solar-wind reference.
- The revised GCV-17 fixture and tangent projection were explicitly approved after the original fixture's instability and missed replay bound were established. The planar fixture detects OFF, reversed sign, the raw chord and a missing predictor. Its leading lag error cancels and the uniform field cannot distinguish magnetic-rate sampling at the original and predicted positions. Qualification of general lag calls for a stable fixture with a nonzero first-order coefficient and a test that distinguishes the samples at those two positions.
- At the independent review snapshot the full B refresh covered bounded GC. The periodic field-level repair and verification are recorded below. A periodic marker trajectory crossing an MPI boundary remains open. The S₂ high-face fold uses exact coordinate equality. The reviewer withdrew the decimal-box crash claim after identifying inactive code in the derivation of the mismatch. The active split inherits the boundary coordinate exactly. The remaining B-3 work is linked coverage of that invariant. The D33 production services have test callers. Sampled inlet driving exists in a one-rank test, and prescribed routing has multi-rank coverage. Application inlet driving, layout-independent sampled births, and production assignment of D37 IDs to initial markers and clones remain open.
- The GCV-19 “same-source” label applies within that campaign. The review identified 33 differences from the reviewed snapshot, including 16 production files and a checker change. Among previously cited Phase 2 campaigns, GCV-22(a) and the static sampled inlet pilot were verified to match the reviewed production source. The independent review's fresh GCV-24 and legacy NORM GCV-04 results are separate. Requalification needs a common frozen production and checker snapshot.

### Follow-up starting source

The follow-up proposal pins production to b54dd9a5834c9e0805001b18f6f294ec2b1e982f. The committed production blobs differ from the independent snapshot in four paths: pic.h, pic_bc_periodic.cpp, pic_field_solver_ecsim.cpp and LinearSystemCornerNode.h. The generic periodic exchange refactor and the solver exchange option also compile in full-orbit runs. The 24-target four-rank Table rerun on b54dd9a reproduced **22 PASS and 2 FAIL** with the stored references and gates. Ordinary `magnetic-reconnection` passed. The AVX256 reference suffix `[6]` failed and `const-field-bc` failed only its two solar-wind comparisons.

### Gap-closure implementation and evidence

The revised work follows [the closure proposal](PHASE2_GAP_CLOSURE.md) with the existing gates and stored references. The clean four-rank Table campaign compiled b54dd9a in four private build trees and retained every emitted `.diff`. MPI could consume the target-list input in the original launcher. The continuation separated the target list from MPI input, preserved the completed runs and finished all remaining targets. [Table scores](../../../test_output/gc_pic/phase2-gap-baseline.1f6djz/table-gate-results.tsv)

The full byte comparison covered 947 products against each archive. Of those, 748 matched the reviewed snapshot byte for byte. The 199 differences were periodic tracker files, with 99 in `Periodic-BC` and 100 in `Periodic-BC-NonUniform`. Against 6f3fb72 there were also the same six scientific differences for AVX256 magnetic reconnection and ten for `const-field-bc`. [Byte comparison](../../../test_output/gc_pic/phase2-gap-baseline.1f6djz/product-comparison.tsv) · [File-level differences](../../../test_output/gc_pic/phase2-gap-baseline.1f6djz/product-differences.tsv)

| Work | Implementation and current evidence |
|---|---|
| B-1 | A linked periodic marker witness passed all eight NORM S₂ cases at one and four ranks, covering face and two-axis crossings with polarization enabled and disabled. A real four-rank predictor read a depth-three periodic magnetic copy, then the marker reached the canonical receiver and its next deposit. Independent R1 errors were at most `1.31e-15 h` in the predictor and `3.24e-17 c` in velocity. The largest cross-layout endpoint difference was `2.003e-11 h`, reported without a frozen propagation budget. The amended production build repeated all eight passes. The first scoring attempt on the amended run used an interpreter without NumPy. The retained runtime records scored successfully with the configured interpreter. The formal SI/L1 matrix and linked suppress-exchange controls remain open. [Baseline witness](../../../test_output/gc_pic/B-1-20261201T072422Z-marker-linked.urWNYS/summary.json) · [Amended witness](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/periodic-marker-final/rescored-summary.json) |
| B-2, B-11 | The standalone bounded GC field exchange publishes two E buffers with the high face included only on the physical wall. The ownership and callback ordering follow the data consumed by assembly, Faraday, the electric advance, the push and the deposit snapshot. The one- and four-rank driven FN/B1 runs each passed all 20 GCV-19 steps. All 8,000 and 32,000 upper-wall field views matched their authoritative copies bitwise, respectively, and the compact report scored the corner-B slots as unavailable in centre-B mode. [One rank](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/boundary-FN-B1-owner-np1/result.json) · [Four ranks](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/boundary-FN-B1-owner-np4/result.json) |
| B-3, B-4 | All eight bounded decimal probes passed in NORM and SI at one and four ranks. Production mesh save/load preserved the exact endpoints and the maximum normalized affine gather and derivative errors were `3.89e-16` and `3.11e-15`, respectively. The S₂ guard checks the geometric owner of each active exterior centre before reading that centre. Both existing matrix entries passed their collective guard controls at one and four ranks. [Geometry campaign](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/) |
| B-7, B-8 | The LAGGED history guard distinguishes native particle-only reload from a prescribed-field continuation with verified ordered B buffers. Antiparallel samples, missing/inconsistent history, and invalid fields produce typed errors. All 26 planned linked outcomes passed, including 16 negative controls. Both prescribed restart runs reproduced the uninterrupted results bytewise, and all eight regular SI and NORM GCV-17 traces matched their archive. [Linked history controls](../../../test_output/gc_pic/GCV-17/history-guards.9X3vk2/current/history-controls.json) |
| B-9, B-10 | The inlet classifies wall ties using the half-open particle domain and recovers a last index only within the derived rounding bound on the mesh lookup. The static scope checks the ordered coefficients and fixed field reference. The coupled FD/B0 scope checks all six Dirichlet masks and requires the configured homogeneous boundary B and zero boundary E. All 23 new linked controls and all 19 existing routing and restart cases passed. Maximum `M1_inj` was `3.364e-16`. The 16 static pilot runs matched their old event ledgers and plane times exactly. The existing surface hit and miss accounting also matched the retained outputs. [Inlet campaign](../../../test_output/gc_pic/GCV-18/gap-guards.LOVXWR/verification-summary.json) |
| G-1 | The complementary GCV-17 candidate meets the reviewed nominal trajectory and order limits in the independent replay. The O1 reference changes by at most `1.91e-13` of the direction-drift signal on refinement. The refined full-orbit O2 discrepancy, `8.86e-4` in normalized position, is approximately 194 times the signal in that fixture. The field gives distinct slow radial dynamics in the full-orbit and reduced systems. The linked numerical budget and freeze remain open. [Complementary preflight](../../../test/srcGCOrbits/README.md#nonuniform-complementary-preflight) |
| B-13 | The optional P-15 audit records operands at the production deposit, mass-matrix and net-charge setup, and GC moment scatter. The two NORM bases passed with maximum relative error `2.75e-16`. Four SI scalar and AVX256 runs passed, with 50 matched observations and maximum relative error `1.41e-16`. The full-orbit fixture loads ions, with both species in the setup tables. Four SI S₂ moments and five legacy SI moments converted exactly as `μ_G = 1000 μ_SI`. With active GC species, AVX256 produced the intended rejection before the first deposit on one and four ranks. [Unit audit](../../../test_output/gc_pic/B-13-20261201T073845Z-si-avx-unit-use.e4IRhV/consolidated-results.json) · [AVX256 guard](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/gc-avx-guard/) |
| B-14 | The GCV-17 archived SI and NORM trajectories and the four-rank bounded FN/B1 GCV-19 archive still pass. A missing GCV-17 trace produces ERROR and a perturbed completed trajectory produces FAIL at the existing bound. Missing GCV-19 and GCV-24 executables produce ERROR and a retained run manifest. [Runner controls](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/runner-controls/) |
| GCV-02 L | All eight SI and NORM runs passed at one and two ranks, with base and doubled weights. This case measures the separate intrinsic and moving moments and curls, total stored `CornerJ`, and the current contribution read by the Ampère RHS. The largest cross-layout current error was `3.75e-15` of the moving-current scale. The preflight support bound was `6.50e-14` against the existing `1e-13` ceiling. Every reported component doubled bitwise in each of the four comparisons. A trace with the moving contribution removed only from the total failed with a normalized residual of 1. The preceding NORM legacy halo trace still matched bytewise. [Case L evidence](../../../test_output/gc_pic/GCV-02/case-l.RjgS4Q/campaign-summary.json) |

Four dependency-light suites passed all 35 core cases on the amended source. The initial attempt with the new reversal status found a missing fixture switch case under `-Werror`. The exhaustive switch now reports the new status and the original cases pass. [Core run](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/dependency-light-core-final/amps-core-tests.json)

The existing matrix and registered-rebuild AMR cases passed at one and four ranks, as did the new direct-gather AMR control after fixing its test setup. The initial direct-gather runs hit the expected typed guard during the fixture's marker loading, before the two valid controls were recorded. The final control prescribes the known uniform-field marker moment, scores the supported interior and folded gathers, and calls the production gather at the coarse-to-fine stencil. [One rank](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/amr-direct-final-np1/result.json) · [Four ranks](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/amr-direct-final-np4/result.json)

The four-rank homogeneous FD/B0 NORM regression passed all 20 steps at the existing GCV-19 limits. In the driven FN/B1 test, restoring the prior bounded exchange in a separate executable exposed a stale upper-wall E on rank zero at the first solved half-step callback. The paired two-step runs with D23-c console printing enabled and disabled produced four byte-identical rank traces. [FD/B0 result](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/boundary-FD-B0-ordinary-np4/result.json) · [Planted exchange fault](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/bounded-e-publication-negative/np4-control/result.json) · [Printing comparison](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/boundary-print-byte-comparison.txt)

The four-rank NORM B2 regression also passed all 20 steps. Its deliberately changed magnetic boundary makes the reported M1 approximately `1.95e-3`, within the previously documented B2 exception. M2, M3 and the S1-prediction closure were below `1e-15`. The final collective publication participates on ranks without a local boundary callback. A separate four-rank fixture omitted the current E callback on rank zero and passed both electric advances with maximum scaled error `1.09e-16`. The last four-rank owner-callback build passed its two-step repeat. [B2 run](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/boundary-FD-B2-ordinary-np4/result.json) · [Rank-local callback](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/rank-local-callback/run/electric-advance-result.json) · [Final bounded repeat](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/boundary-collective-final/owner-np4/result.json)

The final SI collective build passed both 20-step FN/B1 owner-callback runs. It matched all 8,000 views on one rank and all 32,000 on four ranks. The 20-step four-rank homogeneous FD/B0 case passed with M1, M2 and M3 below `5.02e-16`. The legacy SI moment audit runs also passed the existing GCV-19 numerical score at one and four ranks. [SI one rank](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/boundary-si-FN-B1-c3-np1/result.json) · [SI four ranks](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/boundary-si-FN-B1-c3-np4/result.json) · [SI FD/B0](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/boundary-si-FD-B0-c2-np4/result.json) · [Legacy moment audit](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/unit-audit-l1-si/result.json)

GCV-24 corner assembly passed all eight bounded and periodic layouts at one, two, four and eight ranks. All 30 rank traces in the last replay were byte-identical to the independent verification archive. [GCV-24 comparison](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/gcv24-byte-comparison.json)

The full-orbit direct `UpdateE` witness established V-3 with a prescribed dyadic field and `theta=0.5`. All 1,000 one-rank views matched the exact advance. Four ranks produced 288 stale records in 4,000 views. The stale value was exactly the initial field in every mismatch. There were 120 mismatches at owning-cell views, 15 at local positive-face views and 153 at remote replicas. The largest component difference was `0.65625` in NORM. This witness exercises the advance and exchange with prescribed input fields. [One-rank result](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/fo-electric-advance-np1/result.json) · [Four-rank result](../../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/fo-electric-advance-np4/result.json)

`UpdateE` also accumulates wave energy before its exchange. That timing allows the reported energy to include the newly computed value even when the legacy exchange later overwrites the field read by a particle. The reported field comparison measures the stored values after the exchange.

Within the 24-target Table campaign, `const-field-bc` is the bounded ECSIM target. Its four constant-field cases and both solar-wind species use the runtime coverage and rank-specific `data/output/test_const-field-bc/*.ref_np4.gz` and `*.ref_np8.gz` references. The two linear-system-solver targets are scalar solver fixtures, and the other field-solver inputs in the archived matrix select periodic boundaries. The demonstrated V-3 effect on bounded full-orbit runs requires a separate default-behaviour decision and application inventory before reference changes. [Table definitions](../../../MakefileTest/Table)

### Retained preliminary campaigns

| Campaign under `test_output/gc_pic/` | Recorded outcome | Disposition |
|---|---|---|
| `GCV-18/20261130T222453Z-routing.mtAqic/` | 4 PASS, 4 FAIL, 11 ERROR | Early routing fixture with mesh and timestep problems. |
| `GCV-18/20261130T223152Z-routing-gridfix.mJgDm0/` | 3 PASS, 2 FAIL, 5 ERROR out of 10 scored | Partial rerun after the grid adjustment. |
| `GCV-18/20261130T223323Z-routing-fixed.SXJJYT/` | 8 PASS, 11 ERROR | The diagnostic storage registration issue remained. The completed `20261130T223835Z-routing-complete.t8zm0h/` scored 19 PASS. |
| `GCV-22/20261130T225508Z-current-repeat.9y68pk/` | 8 PASS, 8 ERROR in the incomplete NORM campaign | The four-rank trace could not resolve a solver corner. The owner-corner trace correction was followed by `20261130T225852Z-owner-corner-repeat.ZrPNzt/`, which passed 32 same-layout repeat comparisons in 64 linked runs. |

### Periodic ghost-field refresh witness

The periodic NORM S₂ build ran three production ECSIM field steps with nonuniform fields in an eight-cell cube. Initialization agreed on all owner and replica values, then only ECSIM advanced the fields. The one-rank witness passed. On four ranks, all 3,584 periodic-image records on the image owners and all 1,338 MPI replica records in the first layer of the expanded mesh matched the corresponding physical owners after each step. Deeper allocated copies were stale. By step 3, both B buffers differed on 1,209 of 1,225 deep copies of real blocks and on 3,677 of 3,709 deep copies of periodic image blocks. The production S₂ gather and gradient differed at all 192 sampled points in deep real-block copies. The current E buffer also differed on 1,016 deep copies of real blocks and 3,084 deep copies of periodic images. The stock four-rank witness is FAIL for full-depth refresh. Artifacts are in `test_output/gc_pic/ghost-field-refresh.8Sxg7o/`.

The four-rank controls use one executable with optional test-only refreshes after each `ECSIM::TimeStep()`. The stock control reproduced every original trace bytewise. Reusing the bounded full-centre B exchange corrected both magnetic buffers and the gathered values and gradients, with electric mismatches still present. Adding the production E packer with the complete half-open lower-corner range corrected both electric time levels as well. All checked replicas and gathers passed, and the physical owners' field and gather records were identical to the stock four-rank run.

The production GC transport refresh now uses a dedicated field codec. Each exchange carries exactly six doubles per selected node, with both B vectors on real centres or both E vectors on cell-owned lower corners. Periodic image owners receive the selected fields before the MPI subdomain layer refresh. The startup and topology-change refresh completes before the old-E snapshot. The staggered E is exchanged before Faraday, the two B buffers after rotation, and the two E buffers after E advance. The bounded full-centre B refresh uses the same field codec after its magnetic callback. The codec excludes centre measure and unrelated associated-data variables.

The linked periodic NORM S₂ witness passed on one and four ranks, and the four-rank ordered periodic path also passed. After each of three field steps the checked B and E levels, deposit-time E and production B and gradient gathers matched their physical owners exactly. The 9,856 four-rank ghost field records per step include 4,934 deep allocated replicas. The vacuum owners' fields matched the stock witness exactly. All unrelated centre and corner sentinels, including centre measure, retained their local values. A deliberately forced full-vector exchange triggered the expected sentinel failure on all four ranks. The four-rank GCV‑02 Faraday regression also passed. The periodic witness exercises the field exchange and gathers with a prescribed field fixture and no moving markers. The cross-rank particle trajectory remains a separate integration check. See `test_output/gc_pic/gc-field-only.DBZdO7/` for sources, builds, MPI logs and results.

The bounded NORM L1 GCV‑19 FN/B1 regression passed 20 steps at four ranks with polarization enabled. M1, M2 and M3 were `5.84e-16`, `4.75e-16` and `5.39e-16`, respectively. The retained linked result was scored with the interpreter that supplies NumPy. See `test_output/gc_pic/gc-field-only.DBZdO7/bounded-fn-b1-np4/result.json`.

The [closure proposal](PHASE2_GAP_CLOSURE.md) begins with the b54dd9a default-path rerun and separates corrections and evidence from new capability. Its consolidated freeze list records proposed acceptance numbers, independently derived values still needed, and the separate decisions for changing the full-orbit default, disposition of both nightly references, and deferral of the inlet driver, full identifier lifecycle and field-history restart.

## Resume checkpoint

The prior pause snapshot and WI-2 merge base are preserved under `test_output/gc_pic/phase2-resume.Wl0dt0/`. The verification log below records work since that checkpoint.

1. Qualify the owner-copy correction against the GCV-19 MPI controls and complete the frozen NORM and SI matrix. Both stencil paths now classify boundary columns in mesh units and use solver units for derivative coefficients.
2. Qualify the bounded full-orbit E exchange and run the one-rank versus four-rank solar-wind comparison before reviewing the `const-field-bc` reference. The independent verification archive holds the Table comparisons and the comparison of numerical products against Phase 1c.
3. Verify the production S₂ pair end to end. The legacy magnetic path remains the compile-time default. The centre halo has its own linked witness and the linked GCV-02, GCV-01 v2 and S₂ GCV-04 regressions determine qualification of the pair.

### Post-reboot development and verification

- The same-snapshot NORM and SI GCV-19 L1 campaign passed 164/164 including the original C3 failure configurations. Maximum M1, M2, M3 and S1 were 9.95e-16, 1.09e-15, 1.01e-15 and 2.13e-15. The archived source, binaries, commands and scores are under `test_output/gc_pic/GCV-19/20261130T214352Z-same-source.CxeoAW/`.
- The Phase 1c and Phase 2 solar-wind builds use identical input and 200 markers per cell. All six one-rank plots match bytewise. At four ranks, changing only `SyncMassMatrix` back to the Phase 1c dispatch restores all six Phase 1c plots bytewise and both stored Table comparisons. See `test_output/gc_pic/GCV-24/20261130T214412Z-solarwind-d28-resume.zIXmm6/isolation-summary.json`. The stored references cover four and eight ranks.
- The final full-orbit-only four-rank build reproduced the isolated D28 candidate input and all six numerical plots bytewise. Its expected Table difference against the older four-rank reference is retained. See `test_output/gc_pic/GCV-24/20261130T214412Z-solarwind-d28-resume.zIXmm6/final-source-bitwise.txt`.
- The S₂ cache is worker-local and holds node addresses. Each marker recomputes its weights and gradients. The production predictor builds its own stencil at the predictor position. The 18 C2 runs and matched pre-cache references are under `test_output/gc_pic/GCV-22/20261130T214507Z-stencil-cache.hYpuyx/`. Pure MPI matched a rebuilt uncached baseline. Native and hybrid matched their archived uncached scheduler outputs.
- The final GCV-22(a) campaign passed 32/32 repeat comparisons over 3,200 linked transitions. Matching physical records by stable keys gives bitwise equality of all field, deposit and push states. Thread scheduling changed record write order in 40 rank streams. The maximum true relative residuals were 4.02e-14 for C2 and 1.25e-14 for U, within the declared per-case tolerances. The first-step assembled cross-residual arithmetic check also passed. GCV-22(b) still needs its independent deposition, cancellation and push error bounds. See `test_output/gc_pic/GCV-22/20261130T225852Z-owner-corner-repeat.ZrPNzt/summary.json`.
- With `AMPS_ECSIM_BOUNDARY_REPORT=1`, the linked four-rank FD/B1 control printed 64 per-rank callback records. All values match the existing structured report, and all four science traces match the run with the report disabled bitwise. See `test_output/gc_pic/GCV-19/20261130T215523Z-callback-report.LrMNIX/report-check.json`.
- The GCV-10 C2 adapter ran 20 steps in SI and NORM with both polarization modes. The largest exact-channel residual was 2.54e-20 of initial energy, the total closure residual was 2.68e-20, and the curl composition agreed within 3.44e-16. All 16 legacy C2 data streams are byte-identical to their prior S₂ prefixes. The inexact-solve control closed with its residual work and missed the stronger sensitivity margin. Its separate ERROR remains. See `test_output/gc_pic/GCV-10/coupled-c2.EQpnnO/summary.json`.
- Five linked thermal U supporting runs with the same seed gave maximum closure 9.72e-18 of initial energy. The retained witness measured nonzero betatron work. The thermal qualification matrix still needs its frozen multi-seed controls. See `test_output/gc_pic/GCV-10/thermal-U.EueV19/summary.json`.
- The D33 sampler's oblique SI rate agreed with the independent truncated Gaussian expression to relative 4e-16. The coupled parallel-speed and moment-dependent rate agreed with quadrature to 1e-15 relative, and 32,768 joint draws passed their fixed moment bounds. The strict compiler and sanitizer runs are under `test_output/gc_pic/GCV-18-inlet-kernel-final.tg54i1/`.
- The independent SLAB-EQ planner at perpendicular beta 0.01 and 0.05 found positive-ball contraction bounds of 0.177 and 0.893. Its maximum relative discrete Ampère residual was 3.92e-12. The maximum field and current errors versus the continuous profiles were 5.98e-4 and 1.60e-3. The results are candidate initial states for later linked null evolution. See `test_output/gc_pic/SLAB-EQ/20261130T215918Z-planner.dTcYYN/final/`.
- The linked SLAB-EQ load uses the planner profile in a 64×4×4 torus and the production deposit, solve and movers. All four initial states have maximum Ampère mismatch below 1.95e-16 of the reference field in the integrated curl row. The first run hit the relative solver limit on a nearly zero right-hand side. Three restart cycles at the same tolerance permitted evolution. At beta 0.05, the four-rank run reached `max|E|/B_ref = 5.68` at step 51 and exited on the subsequent mover step. The one-rank transient is much smaller. See `test_output/gc_pic/SLAB-EQ/linked.p4zRkn/`.
- The replicated corner `(8,1,2)` reached rank 1 with the correct CurrentE from rank 2. The row at `(8,2,1)` used another corner object with the same coordinates and zero E. The RHS now resolves the actual half-open block corner for both `M E^n` and the curl-curl terms in active periodic S₂ GC. The seeded follow-up matched the first two steps within 2.67e-17 of `B_ref`. The entire 48-step seeded comparison stayed within 1.01e-13. All four unseeded runs reached 128 steps. The beta 0.05 four-rank case reached maximum `|E|/B_ref = 1.11e-8`, and its maximum change in `B/B_ref` was 6.39e-12. That measured transient still needs the SLAB-EQ null-evolution bound. See `test_output/gc_pic/SLAB-EQ/linked.p4zRkn/canonical-support/summary.json` and `edge-mask-audit.ZaB3MQ/` under the same parent directory.
- The full-orbit launch planner applies a four-phase ring with a randomized rotation per group. The initial instantaneous diamagnetic profile is within 7.02e-4 of the analytic peak. At `|Omega_e| dt=0.2` the independent midpoint-J_hat comparison has a 1.06% error and a radial transient to check. At 0.05 the tangential error is 1.33e-3, but the radial term still needs a time-evolution bound. The eight-seed long full-orbit reference remains open. See `test_output/gc_pic/GCV-12-fo-load.gf4IL6/result-final.json`.
- All four SI slab controls also completed. The seeded step-two rank difference was 2.84e-17 of `c_sim B_ref`. The maximum normalized SI/NORM difference over the 48 seeded steps was 1.83e-13 in E and 2.75e-15 in B. Unseeded beta 0.05 runs had initial Ampère mismatch below 1.81e-16 `B_ref` and completed 128 steps. See `test_output/gc_pic/SLAB-EQ/linked-si.vPnCCO/summary.json`.
- The beta 0.05 quiet two-stream load has a growing longitudinal branch in the independent cold-beam dispersion relation. The linked axial electric seed grew by factors 2.23 and 4.52 at one and four ranks. With zero parallel velocity and the original density and perpendicular moments, the same mode stayed at or below the seed at both rank counts. The measured discrete rates are smaller than the continuum growth rate. This control establishes a fixture risk before formal qualification. See `test_output/gc_pic/SLAB-EQ/linked.p4zRkn/parallel-beam-control/summary.json`.
- The linked full-orbit startup control completed 128 steps for all eight declared seeds at `|Omega_ref| dt = 0.05`. Its first deposited `J_hat,y` was within 1.322e-3 of the analytic current peak and `J_hat,x` reached 2.497e-2 of that scale. This verifies the planned start to the measured scope and establishes a transient to budget before a long reference run. The initial test adapter erroneously applied the SI pressure conversion in NORM. The linked comparison detected the resulting density error, the adapter was corrected, and both campaigns are retained. See `test_output/gc_pic/SLAB-EQ/linked.p4zRkn/fo-startup-final/summary.json`.
- GCV-17 linked evidence is under `test_output/gc_pic/GCV-17/linked.5C8JHo/`. The maximum parallel error was 2.33e-14. Split magnetic-work comparison reached 6.95e-17. The archived unstable oblique fixture remains part of the design history.
- The coupled W-db direction witness ran two fixed-time levels. The opposite-lag and missing-moving-current controls edit retained traces and check scorer sensitivity. The direct stage-rate and moving-current comparisons passed. Maximum energy-closure residual was 1.73e-21 of initial energy, but the net direction work sits below the closure gate. The one-rank traces remained byte-identical after the periodic fix. The formal thermal-wave setup remains open. See `test_output/gc_pic/GCV-10/w-db-post-periodic.hkcBi7/`.
- The independent GCV-18 statistical pilot tested an ordered static reservoir. The calibrated ensemble count needs to increase from the 2,048-per-set development run, and six of seven planted faults failed the required power. A candidate 70° field increased the downstream `(a′)` count from about 1e-9 to 4.41 per configured ensemble while keeping the declared ordering. See `test_output/gc_pic/GCV-18-statistics.xH1emv/`.
- The linked sampled NORM pilot passed all 16 development runs. It observed 195 crossings, 188 accepted markers with one first deposit each, seven immediate exits, 80 later deletions and 41 midplane crossings. The largest characteristic position error was 7.41e-15 cells. The class-C confirmation upper bound was 0.001462 against 0.000452. The strongest planted fault gave a power lower bound of 0.98243 against 0.99. The formal gate remains open. See `test_output/gc_pic/GCV-18/static-sampled.Moecbf/mpi-pilot/linked-summary.json`.
- The linked GCV-18 D36 campaign passed all 19 cases, with 11 accepted first deposits and pushes. Maximum M1_inj was 3.364e-16. The owner used its local weight, sent each final verdict once and kept the D37 identifier across restart. See `test_output/gc_pic/GCV-18/20261130T223835Z-routing-complete.t8zm0h/summary.json`.
- Native count and restore rejected incompatible 240-byte particle layouts at one and four ranks. Matched layouts restored the identifiers and particle states bitwise. Evidence is under `test_output/gc_pic/GCV-18-enabled-build.CqIO15/restart-probe-typed/`.
- The local inlet pre-step sphere hit recorded one crossing, one contact and zero deposited energy. Its matched miss deposited `3.4286244312499996e-05` in NORM energy units. The contact ledger used the current magnetic buffer. See `test_output/gc_pic/GCV-23-inlet-surface.zAs2xS/`.
- The S₂ GCV-01 regression passed SI and NORM at one and four ranks after adding the typed late-creation guard. All four rank runs and both rank comparisons passed. See `test_output/gc_pic/GCV-01/phase2-legacy-inlet-guard.XqYDHu/`.
- The focused core selection had 35 PASS across units, deposition, the implicit GC response and sphere contact. Evidence is in `test_output/gc_pic/20261130T220032Z-core-phase2.WESrNz/verified-config/`. The initial invocation omitted the machine configuration and exited during argument validation.
- The same four core suites passed again on the current source. See `test_output/gc_pic/phase2-core-final.b3Ap9z/run/amps-core-tests.json`.

## Verification log

- Open MPI 4.0.3 is available. A two-rank launcher preflight passed with an approved MPI invocation. The default sandbox rejects Open MPI's socket setup.
- K1 v2 passed 10/10 in `test_output/wi1-k1-v2.3gfZPB/amps-core-tests.json`. Test catalog and traceability checks passed.
- GCV-04 NORM and SI each passed 13 base and 9 sphere gates. Reference comparisons matched all 56 base and 86 sphere trajectory and metadata files per build. Campaigns `test_output/gc_pic/GCV-04/wi1.Gx2boz/` and `test_output/gc_pic/GCV-04/wi1-si-final.7N4bEi/`.
- GCV-24 baseline campaign `test_output/gc_pic/GCV-24/20261130T092407Z-pre-d28-confirmed/`. Periodic passed at all four rank counts. Bounded passed on one rank and failed on 2, 4 and 8. At shared row `(4,4,4,x)`, the current changed from 0.8989538084 on one rank to 0.1706296298 on eight. The integrated D28 campaign `test_output/gc_pic/GCV-24/20261130T092621Z-d28-production/` passed all eight layouts. Maximum absolute errors were 5.096e-16 in current and 6.282e-18 in the mass coefficients.
- Pre-fix GCV-19 SI stopped before the first push in 39 cases. FD/B0 C1 at θ=0.5 reached true relative residual 0.8615822 after 800 iterations. The source mixed metre mesh coordinates with centimetre derivative spacings when dropping boundary columns. The two typed SI θ-range controls passed. See `test_output/gc_pic/GCV-19/wi1.moyX8C/`.
- The corrected SI GCV-19 FD/B0 C1 smoke passed every one-step check at θ=0.5 with polarization ON. Its M1/M2/M3 were 5.07e-16, 2.29e-16 and 5.13e-16. See `test_output/gc_pic/GCV-19/si-geometry-first-smoke/result.json`. The four-rank smoke in `test_output/gc_pic/GCV-19/20261130T094031Z-d28-smokes.RKSzeL/` found that `SyncE` overwrote the half-open CurrentE owner's advanced value with its peer's stale value on shared corners.
- The resumed GCV-03/05 campaign in `test_output/gc_pic/GCV-05/wi1.lSiziJ/runs/` completed 24/24 Phase-1 scope passes. Standalone GCV-05 scored 18 PASS and six C4 precision-limit ERROR. The separate A7 scores were 20 PASS and four ERROR.
- The core suite subset had 46 case passes and one suite-level ERROR from the native operator runner's exclusive-workspace check. The two native guiding-centre drift and validity controls passed in an isolated rerun under `test_output/wi1-operators-rerun/`.
- The independent native ECSIM operator suite rerun passed all five manufactured cases, including the curl, gradient/divergence, Laplacian, curl-curl and moments identities. Results are in `test_output/wi1-operators-phase2-resume/amps-core-tests.json`.
- WI-2 CORE-UNITS plus registry controls passed 19/19 in `test_output/gc_pic/wi2-core.cRhfOU/`. The exact-SI light-speed GCV-05 np1 campaign passed the complete v3 and A7 checks in C1–C3 and the frozen Phase-1 scope in C4 for both polarization modes. In C4, A1/A2/A4/A5 remain undecidable at the declared precision and the polarization-ON A7 bound 1.439e-11 exceeds its 1e-11 threshold.
- Exact-SI regressions in `test_output/gc_pic/wi2-exact-c.C9I2Sb/` include GCV-01 option E and rank comparison, GCV-03a at 1 and 4 ranks, GCV-04 with 13 base and 9 sphere gates, and GCV-11 configuration D for a/b/c at 1 and 4 ranks. All those checks passed.
- The GCV-13 A comparison in `test_output/gc_pic/gcv13-development.xMet7W/runs/result.json` passed the fixed 1e-11 numerical criterion. The largest difference was 4.1302e-12 for the C2 ion trajectory in the two NORM bases. Independent midpoint residual propagation attributes 4.0602e-12 in peak-scale difference to the field equation rows and 1.4669e-13 to the particle equations. True relative solver residuals were at most 4.437e-14 under the declared 4.5e-14 tolerance. The roundoff-only expectation omitted the solver residual. The two-run residual budget (`c2-pair-error-budget.json`) gives 1.33e-11 for the electric field, above the design's threshold/10 limit of 1e-12. Under §1.4 this makes formal qualification ERROR (not decidable). The a3 and b2 orbit differences were at most 3.056e-15 and 5.517e-13, respectively.
- GCV-13 A predecessors on the same WI-2 production source passed. GCV-04 SI and NORM each passed 13 base and 9 sphere gates. GCV-05 SI and NORM v3 each passed 12/12 Phase-1 scope runs at 1 and 4 ranks. The six C4 full-scope v3 outputs and four C4 A7 outputs retain their precision-limit ERROR classification. GCV-13 checker controls detected a reduced normalization speed as ERROR and an injected ion trajectory discrepancy as FAIL. All artifacts are under `test_output/gc_pic/gcv13-development.xMet7W/` except the GCV-04 SI predecessor in `test_output/gc_pic/wi2-exact-c.C9I2Sb/gcv04/si/`.
- P-15 nightly tests use the normal Table targets at four ranks with private copies of the reference data. The 24-target comparison against the recorded Phase 1c run is in `test_output/ecsim_regression/phase2-wi2.8SGwJR/`. The focused AVX256 and divE checks are in `test_output/gc_pic/wi2-nightly-spot.jDfUu9/`.
- The focused four-rank `fast-wave_AVX256`, `fast-wave__correction` and `fast-wave--legacy-ecsim` Table runs passed their frozen numerical gates. All reported one-ULP charge differences and bit-identical masses. The eight shared product files per run were byte-identical to Phase 1c. These spot configurations had nightly stencil dumping disabled. The 24-case campaign compiles with `TESTMODE=on` and includes the stencil files.
- The nightly `magnetic-reconnection-openmp` and `Periodic-BC-NonUniform` passed their Table reference checks. All 20 products matched Phase 1c bytewise for the first case. In the second case, 98 of 198 products matched bytewise. The 100 differing products were tracker binary records whose active fields, record headers and species strings matched exactly. The differences were confined to unused fields, record padding and bytes after the species-string terminator. The raw comparison and separate byte-layout probe are in `test_output/ecsim_regression/phase2-wi2.8SGwJR/`.
- The original stream scorer counted 23 passes because its filename patterns omitted bracketed reference suffixes. The archived AVX `make.log` shows the missed DiffNum failure and the independent four-rank rerun preserved the nonempty `[6].diff`. The corrected Table count is 22 PASS and 2 FAIL. See `test_output/ecsim_regression/phase2-wi2.8SGwJR/` and `test_output/gc_pic/phase2-verification.20261201T0107Z/nightly/table-gate-results.tsv`.
- GCV-01, GCV-03a and GCV-05 exact-speed checkers each rejected the archived rounded-speed SI run on input integrity. The particle-unit helper compiled in a CUDA 12.4 device probe in `test_output/gc_pic/wi2-cuda-compile.9MtZ3q/`. Linked GPU execution is unavailable because the driver is inaccessible.
- The S₂ stencil and real-centre curl transpose checks passed in `test_output/gc_pic/S2-stencil.vErIiH/`. They cover a non-dyadic high face, the D25 fold, anisotropic cell spacing and exact work cancellation for an affine electric field.
- NORM linked GCV-02 results in `test_output/gc_pic/GCV-02/20261130T095644Z-s2-faraday-and-quiet-fold/` passed 10/10 periodic and bounded checks. The 4096-marker Faraday case used production `UpdateB` and agreed exactly with its independent field-increment oracle. Maximum normalized I₂ and I₄ work errors were 4.72e-16 and 7.33e-17. Doubling the weights doubled all 8,184 compared moment/current values bitwise at both rank counts.
- GCV-02 SI/NORM smoke comparisons and AMR controls passed in `test_output/gc_pic/GCV-02/20261130T100446Z-s2-unit-equivalence-and-amr-guard/`. The maximum normalized SI/NORM difference in stored and RHS current was 1.72e-16. The explicit ECSIM matrix build and registered block-table rebuild both produced `NonUniformResolution` at one and four ranks. The legacy direct AMR deposit passed at both ranks.
- Full SI GCV-02 Faraday and quiet-lattice runs passed 6/6, including doubled weights and one-/four-rank comparisons. Maximum normalized Faraday-increment error was 3.79e-15, with I₂ and I₄ residuals 5.59e-16 and 1.18e-16. Results are in `test_output/gc_pic/GCV-02/si-faraday-and-quiet.GjRhX1/`.
- GCV-01 v2 passed eight linked runs and four rank comparisons across SI, NORM and both corner-moment configurations, including the magnetic-ramp null and experimental guard controls. Maximum relative error of the composed periodic S₂ current against the rational oracle was 7.42e-14. The full evidence is in `test_output/gc_pic/GCV-01/s2.WI3.BDFwqo/`.
- The opt-in S₂ GCV-04 results passed 13 base gates in SI and NORM in `test_output/gc_pic/GCV-04/s2-current.W5E61y/`. The first sphere scorer invoked Python 3.8 with an unsupported `zip` keyword. The corrected scorer replayed the saved production records and passed all nine sphere gates and the dispatch control in each unit system. The surface ledger independently passed all 20 controls. See `test_output/gc_pic/GCV-04/surface-s2-replay.hD3cTL/surface-summary.json`.
- The S₂ GCV-03/05 replay in `test_output/gc_pic/GCV-05/s2.WI3.AuWZEr/` passed all 24 frozen Phase-1 scope runs. The standalone GCV-05 results were 18 PASS and six predetermined C4 precision-limit ERROR.
- In C2 native-thread repeat runs, all solver and midpoint witness files matched bitwise before the WI-4 correction. The only numeric differences were in `TotalParticleEnergy`, which used worker-local subtotals scheduled in nondeterministic order. The hybrid run stopped before the first step. GDB localized the fault to temporary moving-list initialization inside block allocation, before the required block storage was registered with global weights and time steps. See `test_output/gc_pic/GCV-22/c2-preflight.B5DZnF/`.
- After the fixes, the 50-step NORM C2 preflight passed all six repeated layout comparisons across the four science files. Native MPI threads passed at one and four ranks. Hybrid MPI passed at one and four ranks with `OMP_NUM_THREADS=1` and `4`. The two OpenMP thread counts also gave identical science files at each fixed rank count. Logs, configuration hashes and `reproducibility.json` are in `test_output/gc_pic/GCV-22/c2-preflight.B5DZnF/`.
- The native scheduler now dimensions its eight cell parity classes independently of the worker count. The one-worker executable passed two repeats at each of one and four ranks. All four science files also matched the four-worker runs bytewise at each rank count. See `native-worker-comparison.json` in the same campaign.
- P-15 results in `test_output/gc_pic/P-15.sc94Aq/result.json`. In the linked solar-wind input, the current mover conversion gives a charge-to-mass ratio 1.0072485308644472 times the legacy ratio for both species. The individual charge and mass values differ much more because the application initializes its own normalization.
- The mathematical probe in `test_output/gc_pic/phase2-derivations.n98Sbh/` evaluates a sample polarization sum exactly and checks the fixed-position lag bound for a rotating field. Those results support the derivation review.
- The rotating-field chord control in `test_output/gc_pic/g2b-rotating-chord.3hSCJx/` verified a parallel component in the unprojected backward difference. In the isolated zero-parallel-electric-impulse control, it reduced parallel speed by 86.2% at 128 steps and 21.9% at 1024 steps over four rotations. The GCV-17 fixture includes inductive electric work and needs its own replay before the gate is frozen.
- Exact arithmetic independently verified the affine mirror energy defect and the harmonic leapfrog invariant in `test_output/gc_pic/gcv10-mirror-identity.Gd2277/`. The prescribed mirror planner in `test_output/gc_pic/GCV-10/mirror.WI6.Axgdor/plan-frozen.json` checked five fixed-time levels per case.
- Both linked prescribed mirror result sets in `test_output/gc_pic/GCV-10/mirror.WI6.Axgdor/` passed. The largest G residual was 1.93e-16 of the initial particle energy. The linear-case signed-energy error was at most 2.71e-15. Transport order was 1 for the linear mirror and 1.009–1.078 for the bottle. These are the prescribed components of GCV-10.

### GCV-19 linked boundary verification

- The bounded GC CurrentE exchange now sends the half-open corner set advanced by each owning block. Earlier four-rank traces fail the independent field-advance equation at corner (1, 4, 1), where the closed-range exchange sent a stale duplicate. The owner-copy candidate passed all 24 one- and two-step smokes in SI and NORM at one and four ranks on the WI-1/D28 source with the L1 magnetic gather. The same runs checked the compact per-callback maxima against the full field snapshots. See `test_output/gc_pic/GCV-19/20261130T094804Z-compact-owner-smokes.m6Hus6/`.
- The four-rank SI FD/B0 two-step smoke gave M1/M2/M3 of \(5.34\times10^{-16}\), \(5.85\times10^{-16}\), and \(5.13\times10^{-16}\), with exact M4. The driven four-rank SI FN/B1 smoke measured \(S_1=8.18\times10^{-4}\) and closed its prediction to \(5.13\times10^{-16}\).
- Both binary64 out-of-range \(\theta\) controls returned the typed production error in both unit systems and MPI layouts. The stale-generation mutation was detected. See `test_output/gc_pic/GCV-19/20261130T095047Z-wi1-controls.bM9v4W/`.
- All 14 short C2 and C3 tests passed across the tested SI and NORM layouts, including the C2 N1 and B2 controls and the C3 driven FN/FM cases. See `test_output/gc_pic/GCV-19/20261130T100725Z-c2c3-early-smokes.GhqZnZ/`.
- The full 164-case campaign records the 20-step results, typed controls and fixture inputs in `test_output/gc_pic/GCV-19/20261130T094931Z-wi1-linked-matrix.4alyBo/`. Its live `summary.json` records separately each completed case. It uses the pre-WI-3 L1 verification build with the owner-copy repair and retains all trace data.
- An independent survivor replay resolves the fixed-count ERROR in all four original C1 N1 run results. The 20 transitions pass in NORM and SI on one and four ranks. The final electron populations of 3,052 and 2,901 respectively agree with the recorded deposits, as do the unchanged proton populations of 4,096. The smallest resolved crossing margin is \(5.95\times10^{-6}\) cells against the declared \(4.88\times10^{-8}\)-cell band. The original ERROR files and the separate `population-recheck.json` results are both retained.
- The same survivor replay resolves the eight early C2 count-related ERROR results. A separate clean replay scores the completed C2 trace whose first checker invocation loaded between two edit steps. At 10:22 UTC, 98 of the 164 planned cases had completed and all 98 passed. The campaign's `aggregate.json` preserves the original grading counts, recovered results and pending launches.
- The aggregate for the original matrix records 143 PASS, 13 ERROR and 8 FAIL. Twelve corresponding original ERROR result files remain in the archive. The original result file for the one-rank NORM C2 FD/B0 case at θ = 0.99 is missing. All 13 later population re-scores are present and report PASS. The exact checker revision that produced the 13 original ERRORs was not archived. The retained checker and population-replay helper can score the archived traces as separately identified runs. Reproduction of the original grading is unavailable. See the [aggregate and case list](../../../test_output/gc_pic/GCV-19/20261130T094931Z-wi1-linked-matrix.4alyBo/aggregate.json).
- The completed original matrix had 156 PASS and eight FAIL after those check replays. Each failure was a C3 four-rank FN/FM B0/B1 case. For selected escaped or surviving markers, the old-point response agreed with the oracle, but a remote predictor could read centres more than one cell beyond the rank seam. The usual same-level exchange refreshes one centre plane. Substituting the previous uniform field in the unsent planes reproduced all 77 selected pre-fix endpoint discrepancies to 2.1e-15 cells. The C3 FN fixture also exceeds the model's nonrelativistic speed range on some trajectories, so its checks are arithmetic and routing verification.
- The bounded GC full-block B refresh packs both magnetic buffers at the existing post-`UpdateB` exchange. All eight previously failing L1 cases passed the same independent 20-step scorer. The most discrepant SI FN/B1 transition originally had endpoint errors up to 0.0708 cells. After the repair all 3,652 surviving endpoints in that transition agree within 2.36e-15 cells. See `test_output/gc_pic/GCV-19/20261130T103756Z-transport-halo-recheck.NTSrfS/`.
- The no-GC comparison ran the prior D28 and owner-copy binaries with identical solar-wind arguments and 50 markers per cell. Initial output and all six science plots matched bytewise at both one and four ranks. The earlier comparison with archived 200-marker plots used different initial populations. See `test_output/gc_pic/GCV-19/20261130T095815Z-no-gc-regression.gkHbDq/matched-summary.json`.
- The completed owner-copy matrix has 156 PASS and eight C3 four-rank FN/FM failures. The old-point parallel update agrees with the oracle. The R1 predictor enters a remote block and samples stale \(B\) past the one-centre-plane send mask. In the SI FN/B1 witness, old endpoint discrepancies reach 0.0708 cells. Replaying the stale mask reproduces the 77 selected divergent endpoints within \(2.1\times10^{-15}\) cells. The bounded GC exchange now packs all real centres of each routed block at the existing exchange point, with both \(B\) time levels. These large-response C3 boundary controls test discrete arithmetic and include SI parallel velocities above the nonrelativistic regime.
- The repaired source passed all eight exact C3 replays and both four-rank C1 FD/B0 controls. The post-repair SI witness matched every one of 3,652 endpoints to \(2.36\times10^{-15}\) cells. The eight replay maxima for M1, M2, M3 and S1 prediction closure were \(8.35\times10^{-16}\), \(1.02\times10^{-15}\), \(9.74\times10^{-16}\), and \(2.25\times10^{-15}\). Together the two staged L1 sources provide passing evidence for all 164 planned cases. See `test_output/gc_pic/GCV-19/20261130T103756Z-transport-halo-recheck.NTSrfS/`.
- The bounded SI S₂ four-rank exchange witness passed ten steps. All 20,480 rank-local views matched both owner magnetic time levels bitwise, all in-domain centre alias checks passed, and 2,160 deep-centre records changed. This qualifies the field exchange in the uniform fixture. See `test_output/gc_pic/GCV-19/20261130T104421Z-s2-bounded-witness.6pl7Dg/result.json`.

## Phase 2 roadmap gate closeout

The closeout campaign pins AMPS production to
`d9f55e43db106166f71576b8a07c9f3420538634`. The archive includes the
source and checker hashes, the shared library and reference revisions,
the local linker settings, generated configurations and executable
identities. Case S and the dilute slab pilot use tracked test-fixture
changes over that production source and record their additional hashes.
The first scripted attempt put several opt-in macros in the application
block. Its LAGGED compilation errors and mismatched S₂ configurations
are retained. The successful rebuilds put these switches in
`#General` and record the resulting global macros.
[Campaign artifacts](../../../test_output/gc_pic/phase2-roadmap-closeout.htgL06SB/) ·
[Scores and coverage](../../../test_output/gc_pic/phase2-roadmap-closeout.htgL06SB/roadmap-summary.json)

| Roadmap §1.4 gate | Evidence and qualification status |
|---|---|
| GCV-02 | P passed 10 runs, B passed six quiet and six folded-work runs, L passed eight, and S passed six at the existing limits. Folded-work error was at most `1.11e-16`, including all six faces, twelve edges and eight vertices. The worst case-S current and layout differences were `1.30e-15` and `6.19e-16`, with support `7.36e-14` and `2.99e-14`. Both planted faults were rejected. All twelve N-AMR matrix, rebuild and gather guard runs returned the expected typed result. |
| GCV-10 | Both prescribed mirrors passed all five levels in each unit system. All 24 linked thermal U runs passed the development channel checks across three seeds and four levels, with closure at most `1.05e-17 W0`. The measured betatron order is 0.51–0.59 on the coarsest pair and 0.96–0.97 on the finest pair. The diagnostic with the polarization model terms subtracted has orders 0.99–1.11. The two coupled W-db development runs passed their direct channel checks. Formal U, W, W-db and G require fixture-specific independent remainder predictions. Case G requires SLAB-EQ. |
| SLAB-EQ and GCV-12 | The original two-stream load is unstable and the warm Gaussian-bin replacement at that sizing also grows in the reduced screen. The candidate `beta=1e-5`, `rho_e/h=0.06` preserves `T_parallel = p_mean/n`. Its four-rank 1,024-step null pilot stayed below `2.51e-14` in `max|E|/(c B_ref)`. The linked GC profiles have `e_J=0.161%` and `e_B=0.0602%` in both units. At a fixed short duration, halvings of `abs(Omega_e) dt` from 0.05 to 0.025 to 0.0125 change the averaged full-orbit current by 0.375% and 0.185% of the analytic peak. The alternate gyrophase changed it by `3.27e-11` of the peak at the coarsest step. Formal qualification needs a null-evolution bound and the five-ion-period, eight-seed reference with at most 0.2% support error. |
| GCV-17 | The approved quarter-turn card passed all 16 unit, mode and level runs. LAGGED endpoint order is at least 1.878, the OFF controls expose the missing drift, and all 18 history and restart controls passed. The complementary nonuniform replay has a first-order signal and distinguishes a predictor-point rate. Its full-orbit discrepancy is `8.86e-4` for a GC direction signal of `4.56e-6`. General-lag coverage still needs supported fixture inputs and linked stage probes. |
| GCV-19 | All 164 cases of the frozen L1 matrix passed. An additional 164 runs on the same inputs with the S₂ pair passed the existing scorer. The two matrices retain separate scores and build receipts. |
| GCV-22 | All 64 linked runs completed, and all 32 fixed-layout comparisons matched physical bits. The separately checked cross-residual arithmetic passed in both units. Measured first-step differences include `1.26e-14` at the midpoint velocity scale and `4.71e-16 h` in marker position. Formal part (b) requires independent deposition and cancellation bounds, a propagated solve and push budget, and a per-metric freeze. |
| GCV-24 | All eight bounded and periodic linked layouts at one, two, four and eight ranks pass the existing comparisons. |

Phase 2 gate completion remains open. D1 still requires the full
same-revision release gate set and the guard-removal decision.

The [release closure plan](PHASE2_GATE_COMPLETION_PROPOSAL.md#8-release-closure-after-development)
starts with the 24-target baseline and the matched-time slab mode study.
GCV-10 U/W/W-db, GCV-22(b) and the GCV-13 A support budget can proceed
in parallel. A whole-horizon SLAB-EQ PASS unblocks GCV-10 G and the formal
GCV-12 work. The long full-orbit campaign also requires the reference
budget, comparator decision and compute allocation.

The completion proposal gives the implementation order, independent
reference work, error budgets and freeze packets for the open gates.
The W/W-db proposal specifies the discrete circular R seed and a bound on
L-branch leakage. SLAB-EQ needs a drift budget through the longest
consumer run. The archived GCV-12 first-order signal closely follows the
full-orbit launch-offset prediction, reproduced by the proposal's check
script from the archived scores. The corrected-launch refinement will
set the timestep and cost. The proposed comparator uses the continuous
slab profiles and includes both S₂ scatter and the discrete curl in
the GC current's spatial bias.
[Phase 2 gate completion proposal](PHASE2_GATE_COMPLETION_PROPOSAL.md)

With the new solved-current profile diagnostics enabled, all 257
field and solver log records per 128-step GC run are identical to
the corresponding run without those diagnostics in each of the four
unit and layout combinations. The new observer uses the mass response
and the canonical half-step corner field at each solve. It records
the spatial and temporal average required by GCV-12.
[Linked profile records](../../../test_output/gc_pic/phase2-roadmap-closeout.htgL06SB/runs/slab-solved-profile/)

### Completion proposal implementation and development evidence

The closeout work added opt-in diagnostics and test-side fixtures on
AMPS `d9f55e4`. The following results qualify specific development
checks. Formal GCV-10, SLAB-EQ, GCV-12 and GCV-22(b) still use their
card and freeze requirements.

| Work | Implemented and checked | Support still open |
|---|---|---|
| Shared solve capture and GCV-22(b) | The sidecar records the exact returned increment, assembled row taps, RHS and production residual under the physical corner and deposit keys. With capture on and off, eight NORM/SI C2/U pairs at one and four MPI ranks produced byte-identical existing traces and diagnostics. The exact dyadic checker certified all 35 captured solves, including first steps from all eight MPI, native-thread and OpenMP layouts in each unit and case. The largest first-step relative residual was `4.0124e-14` against its `4.2e-14` limit. The largest relative raw-unknown layout change was `3.98e-14`. The independent contribution planner obtains 128 CIC and 216 S₂ contributors per physical site and quiet mass conditions 2.060 and 2.226. | The conservative summation term assumes formed contributions. Actual stage formation, local and MPI reduction trees, field and push arithmetic, and all layout-specific bounds belong in the freeze packet. The layout propagation tool accepts independently supported bounds. [Capture summary](../../../test_output/gc_pic/phase2-completion.NKMKxAab/capture-summary.json) |
| GCV-10 U | The independent fixed-time replay completed 24 polarization-ON starts and two OFF controls. For the ON starts, the largest relative discrepancy against archived linked magnitudes was `2.66e-13` for betatron, `2.47e-7` for transport and `3.69e-12` for polarization. Omitting mirror work or polarization spatial transport separated the corresponding point orders by at least `0.915` and `0.973`. | The order-support tool records 54 undecidable order entries while the coefficient, trajectory and remainder enclosures are open. [Replay and order records](../../../test_output/gc_pic/phase2-gcv10-u-order.b6lqi7fy/) |
| GCV-10 W/W-db | The diagonal circular R fixture, independent discrete eigensystem, modal projection and lagged trajectory replay are implemented. The cold linked W runs in NORM and SI complete with closure at most `5.24e-17 W0`. The NORM 224-step W and W-db pilots each cover about 1.005 measured warm R periods. Peak projected L leakage is below 1.24%. The one-rank and four-rank W-db projectors agree within about `1e-15` on the short paired pilot. The one-rank energy checker streams transition records. Its legacy U and direction-witness scores reproduce their earlier metrics. | The companion fixture, interval bounds on how L leakage affects scored channels, and all planted-fault sensitivities need support before freeze. [Wave development](../../../test_output/gc_pic/gcv10-diagonal-wave-development/) |
| SLAB-EQ and GCV-12 | The test fixture supports the staggered launch, 4/8/16 phase loads, signed first-solve current audit and named diagnostic windows. In both units, linked reconstructed midpoint current matches the first solve within `1.70e-13` of the tangential peak. In the NORM `TΩ=26` pilot at `abs(Ω) dt=0.05`, the old radial peak `0.016913` decreases to `1.57e-5` with the corrected launch. Removing the exact left-endpoint averaging difference in a separate diagnostic changes the short magnetic refinement discrepancy from `3.05e-7` to `2.44e-9` of ripple. The proposed comparator implements separate deterministic GC and FO bounds and a simultaneous seed term. | All four whole-horizon null development runs show growth after the initial 1,024-step window. In the one-rank NORM run, `max|E|/(c B_ref)` reached `1.54e-7` by step 8,585. The full coupled amplification and nonlinear budget, seeded-gain controls and O-6 support remain open. GCV-10 G and the long GCV-12 reference need a qualified SLAB-EQ state. [Slab development, builds and timing](../../../test_output/gc_pic/phase2-slab-closeout.NRJIBfWH/) |

The generated-tree check caught an initial incremental MPI build
that reused the earlier main sources. Those runs are retained under
`initial-stale-generated`. The reported capture trials used regenerated
trees with the new trace symbols verified in both linked executables.
The checksum receipts, compiler settings and exact MPI commands are
in the campaign. The standard sandbox disallows the sockets needed by
local Open MPI, so the linked runs used approved local execution.
The separate storage check matched the captured RHS and residual and
both stored electric levels in all 32 first-step runs. The refreshed
linked U polarization-OFF controls passed their energy checks in
both unit systems.
[First-step storage checks](../../../test_output/gc_pic/phase2-completion.NKMKxAab/field-storage-check.log) · [NORM U OFF](../../../test_output/gc_pic/phase2-completion.NKMKxAab/thermal-off-norm/result.json) · [SI U OFF](../../../test_output/gc_pic/phase2-completion.NKMKxAab/thermal-off-si/result.json)

The slab mode study finds growth in oblique sectors of the NORM
fixture. Early unseeded and localized-seed windows both emphasize
\((|k_x|,|k_y|,|k_z|)=(23,1,1)\). Toward step 5,632 the largest
unseeded bins have \((|k_x|,|k_y|,|k_z|)=(32,0,1)\) and
\((31,1,1)\). These are Fourier lattice indices. The largest late
log growth rates in those sectors are about 0.0027 and 0.0023 per
step. The reduced axial screen only covers \(k_x=k_y=0\).
At the observed x-Nyquist bin the staggered Maxwell derivative
has \(d_zh=0\) by the transverse average, even though \(k_zh=\pi/2\).
The follow-up must retain both the actual Maxwell symbol and the
particle shape response at those bins.
In a localized-seed control over the common physical window
\(4096\le t|\Omega_e|\le8192\), halving the step from 4 to 2
reduced the \((k_y,k_z)=(1,\pm1)\) net gains from 1.82 and
2.12 to 1.14 in each sector. The \((0,1)\) gain increased from
1.11 to 1.28. The half-step run establishes timestep sensitivity
over that window. SLAB-EQ still needs the full-duration bound.
[Matched half-step spectrum](../../../test_output/gc_pic/phase2-completion.NKMKxAab/mode-dt2-late-matched-time.json)

The uniform-volume ideal operator is coercive in the declared
periodic S₂ fixture. This bounds the amplification of a single
solve residual. The coupled trajectory propagation still needs
the measured oblique sectors and piecewise interpolation terms.
[Unseeded mode fit](../../../test_output/gc_pic/phase2-slab-closeout.NRJIBfWH/unseeded-mode-final.json) · [Seeded mode fit](../../../test_output/gc_pic/phase2-slab-closeout.NRJIBfWH/seeded-mode-final.json) · [Null growth](../../../test_output/gc_pic/phase2-slab-closeout.NRJIBfWH/null-growth.png) · [Coercivity derivation](../../../test_output/gc_pic/phase2-slab-closeout.NRJIBfWH/null-solve-bound.md)

All four null runs completed 14,320 steps, in NORM and SI at one
and four ranks. Relative to the independent discrete launch, the
final-tenth current drift was **3.40–4.11%** of the analytic peak
and the magnetic drift was **0.401–0.777%** of the peak-to-peak
ripple. The proposal allocates **0.020%** per profile. In the
one-rank NORM control the first-half drift fractions were
\(1.13\times10^{-10}\) and \(2.22\times10^{-10}\).
The final-tenth analytic current error was **3.55–3.99%** in
the four runs against the card's **2%** O1 limit. The full window
rules out this candidate for SLAB-EQ.
[Profile drift](../../../test_output/gc_pic/phase2-slab-closeout.NRJIBfWH/null-profile-drift.json)

The linked W-db commit-stage check measures the recorded unpolarized
transport against the independently evaluated predictor response.
The NORM baseline error is at most `1.30e-17 c`. The isolated linked
retained-polarization control produces `6.67e-4 c` at that stage.
Its existing energy-only comparison still passes. The isolated
lag-sign reversal gives `3.26e-10 W0` closure error and the isolated
moving-current omission gives `5.73e-10 W0` at amplitude 0.005.
Both fail the existing energy check. At amplitude 0.02 the
moving-current omission gives `1.92e-9 W0` deposit-work error.
The stage result and per-step work results supply distinct
sensitivity evidence for the formal warm-wave packet.
[Wave checks](../../../test_output/gc_pic/gcv10-diagonal-wave-development/summary.json)

The initial campaign also retains the uniform-mesh N-AMR attempts,
which stop at mesh construction, and the unscaled SI N-AMR attempts,
which stop at fixture setup. The scored guard runs use an actual
nonuniform mesh and physically scaled SI fields.

### SLAB-EQ timestep and fixed-box grid study

The NORM study uses paired signed Fourier seeds and an unseeded control
on the 64×4×4 and 128×8×8 grids. The refined setup holds the original
physical box, block boundaries, field, density, parallel speed and
gyroradius. It doubles the cells per block in each axis so the periodic
mesh builder realizes the requested half-cell width. An initial
refined attempt with the coarse block shape produced \(h=1/3\) and
failed before the first deposit. Its logs are retained alongside the
rebuilt runs.

For the completed coarse \(|\Omega_e|\Delta t=4\) comparison, the
\((23,\pm1,1)\) sectors grew by 5.83× and 6.54× over
\(4096\le t|\Omega_e|\le8192\). The directly seeded \((32,0,1)\)
amplitude fell by about 1.3%. The relative even-in-seed residual is
below \(3.7\times10^{-4}\) of the signed response across the reported
sectors and windows. The coarse independent planner reproduces the
archived plan byte for byte. Its refined counterpart reduces the
initial spatial current error from 0.1605% to 0.04015%.

All six grid/timestep groups completed both signed runs and the unseeded
control through \(t|\Omega_e|=8192\). The two refined Nyquist runs also
completed. On the coarse grid, the late-window gains for
\((23,\pm1,1)\) were 1.004 and 0.783 at step 2 and 0.986 and 0.777 at
step 1. In the coarse step-1 run the directly seeded \((32,0,1)\)
amplitude grew 1.54× over that window. [Campaign receipts](../../../test_output/gc_pic/phase2-grid-study.wQCM0wl9/progress.json) ·
[Coarse step 2](../../../test_output/gc_pic/phase2-grid-study.wQCM0wl9/grid1-dt2.json) ·
[Coarse step 1](../../../test_output/gc_pic/phase2-grid-study.wQCM0wl9/grid1-dt1.json)

The refined step-4 \((64,0,1)\) Nyquist seed gained only 1.0013×
directly over the late window. The largest bins of the refined oblique
signed differences were at \(|k_x|=46\)–63 across timesteps. The
even-in-seed residual in the refined oblique cases can exceed the
signed difference itself, so those large ratios cannot certify a
linear response at the original wavelengths. The unseeded refined
step-2 run also drifted by 0.632% in current and 0.139% in magnetic
ripple, above the proposed 0.020% null budget. Refined step 1 and 4
drifts are below that allocation during this shorter diagnostic.
The unseeded refined spectra at \(t|\Omega_e|=8192\) are strongest
at \((|k_x|,|k_y|,|k_z|)=(58,3,3),(63,3,3),(64,3,3)\) for
steps 4, 2 and 1, respectively. The \((64,0,1)\) control probes a
different transverse sector. The next diagnostic is to seed the
observed oblique modes individually and compare the field and particle
responses, including a moment-preserving parallel-loading control,
before deciding on a stencil change. The whole-consumer SLAB-EQ
qualification remains open.
[Refined Nyquist](../../../test_output/gc_pic/phase2-grid-study.wQCM0wl9/grid2-nyquist-dt4.json) ·
[Refined step 4](../../../test_output/gc_pic/phase2-grid-study.wQCM0wl9/grid2-dt4.json) ·
[Refined step 2](../../../test_output/gc_pic/phase2-grid-study.wQCM0wl9/grid2-dt2.json) ·
[Refined step 1](../../../test_output/gc_pic/phase2-grid-study.wQCM0wl9/grid2-dt1.json) ·
[Unseeded spectra](../../../test_output/gc_pic/phase2-grid-study.wQCM0wl9/unseeded-late-spectra.json)

The linked isolated-mode campaign compares \((63,-3,3)\) and
\((64,-3,3)\) at \(|\Omega_e|\Delta t=2\) on the same refined grid.
Both velocity loads use the same 65,536 electron markers, equal
weights, sites and perpendicular moments. The linked zero mean and
parallel second moments agree to round-off. The new trace records
the solved current and the old GC scalar streaming moment. Its
first-solve Ampère identity closes within \(3.80\times10^{-15}\)
of the sum-of-term norms for both smoke runs. The primary signed,
half-amplitude and unseeded comparisons and the matching oblique
Nyquist control make up the remaining diagnostic matrix.
[Diagnostic campaign](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/README.md) ·
[Linked smoke check](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/modal-ampere-smoke.json)

The provisional \((63,-3,3)\) signed response through
\(t|\Omega_e|=320\) gives field-sector gains of 1.0033 for paired
beams and 0.9999 for four streams. The four-stream load lowers the
peak solved-current response about 15.2-fold and the peak GC
streaming response about 15.4-fold over that prefix. The half-amplitude
and later-window results are needed to assess the growth mechanism.
[Matched current prefix](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/modal-prefix-320.json)

At the next matched checkpoint, \(t|\Omega_e|=704\), the same
field-sector gains are 1.4830 and 0.9997. The paired-beam peak
solved current and GC streaming responses are both about 25 times
the four-stream peaks over this prefix. The zero-run even-in-seed
check on the field is below \(1.3\times10^{-7}\) for both loads.
The half-amplitude comparison remains pending.
[Current prefix through 704](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/modal-prefix-704.json)

Through \(t|\Omega_e|=1216\), the provisional gains are 10.629 for
paired beams and 0.9957 for four streams. The paired-beam growth
is concentrated at the seeded x bin 63. The peak solved-current
and GC streaming responses are both about 76 times the four-stream
peaks over this interval. The field even-in-seed discrepancy
is below \(1.7\times10^{-7}\) for both loads. The full-amplitude
prefix provides evidence of load dependence while the half-amplitude
and exact oblique Nyquist comparisons run.
[Current prefix through 1216](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/modal-prefix-1216.json)

The independent-review packet retains the common prefix through
\(t|\Omega_e|=1472\), selected completed grid controls, source copies,
linked configuration, and a standalone NumPy recomputation. It
reproduces field gains of 33.9553 and 0.9926 for the two loads over
that prefix. The positive half-amplitude consistency check is included.
[Independent review packet](../../../test_output/gc_pic/phase2-slab-independent-review.QM0Ed40F/REVIEW.md)

Both full-amplitude signed pairs and their zero runs finished at
\(t|\Omega_e|=3072\). The field-sector gain at \((63,-3,3)\) is
\(3.9624\times10^4\) for paired beams and 1.03235 for four streams.
The paired-beam result stays concentrated at bin 63. Through the
last modal sample at 3040 the paired-beam peak solved and
pre-push streaming currents are both about 2,587 times the
four-stream peaks. The two-sided half-amplitude modal comparison
through 1728 agrees within \(3.8\times10^{-7}\) of the peak
full-amplitude response.
[Paired-beam field score](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/full-amplitude-3072-paired-beams.json) ·
[Four-stream field score](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/full-amplitude-3072-four-stream.json) ·
[Two-sided half-amplitude prefix](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/modal-signed-half-prefix-1728.json)

All ten \((63,-3,3)\) runs completed. Over the later window
\([1024,3072]\), the paired-beam half-amplitude difference reaches
0.621 of the peak full-amplitude solved-current response. The
four-stream value is \(1.68\times10^{-8}\). For the paired beams,
the corresponding maximum field difference is 0.166 of the peak
full-amplitude sector response. The completed responses clearly
distinguish the two loads. Linear interpretation of the paired
late response requires a further amplitude or time-window check.
The exact oblique Nyquist \((64,-3,3)\) matrix is advancing.
[Completed mode score](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/mode-63-m3-3.json) ·
[Live run receipts](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/progress.json)

At the common exact oblique Nyquist checkpoint \(t|\Omega_e|=1792\),
the field-sector gains for \((64,-3,3)\) are 226.216 for paired
beams and 0.9808 for four streams. The paired-beam peak solved
and GC streaming current responses are about 215 times the
four-stream peaks. The full signed half-amplitude comparison is
still pending for this mode.
[Paired-beam Nyquist prefix](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/nyquist-prefix-1792-paired-beams.json) ·
[Four-stream Nyquist prefix](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/nyquist-prefix-1792-four-stream.json) ·
[Nyquist current scores](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/nyquist-modal-prefix-1792.json)

The full-amplitude \((64,-3,3)\) signed pairs, zero runs and
positive half-amplitude runs completed. The full-amplitude sector
gains at \(t|\Omega_e|=3072\) are 48,725.68 for paired beams and
1.20912 for four streams. The paired-beam growth stays in the
seeded Nyquist bin. Through 1792, the paired-beam two-sided
half-amplitude discrepancies are \(5.03\times10^{-7}\) in
the modal half-step field and \(1.36\times10^{-6}\) in the solved
current, relative to the corresponding peak. The two negative
half-amplitude runs were the remaining executions at that checkpoint.
[Paired-beam Nyquist score](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/full-amplitude-3072-nyquist-paired-beams.json) ·
[Four-stream Nyquist score](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/full-amplitude-3072-nyquist-four-stream.json) ·
[Half-amplitude prefix](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/nyquist-modal-full-and-half-prefix-1792.json)

All 20 isolated-mode runs have now completed with zero exit codes.
With the same stencil, grid, timestep, density and parallel
pressure, changing the parallel velocity distribution suppresses
the large response at both \((63,-3,3)\) and \((64,-3,3)\) in
the tested window. At \(t|\Omega_e|=1024\), the paired-beam field
gains are 5.03 and 7.14, and the four-stream gains are 0.999 and
0.994. The two-sided half-amplitude comparisons support the early
response. Later, the paired-beam normalized solved-current
discrepancies reach 62% and 92% of the respective peak responses,
so linear interpretation of the late amplification is unresolved.
Growth in the \(k_x=63\) bin establishes that the exact Nyquist
zero is unnecessary for this observed growth. The data leave open
the contribution of weak transverse coupling at near-grid-scale
wavelengths. Advance the four-stream candidate to the full-duration
SLAB-EQ stability comparison on the required mesh and layouts.
[Completed near-Nyquist score](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/mode-63-m3-3.json) ·
[Completed exact-Nyquist score](../../../test_output/gc_pic/phase2-oblique-study.jub6YhqJ/mode-64-m3-3.json)

### Unseeded four-stream SLAB-EQ endurance tests

The endurance campaign uses the required 64×4×4 mesh, the existing
ECSIM stencil, \(\beta=10^{-5}\), \(\rho_e/h=0.06\), and
\(|\Omega_{e,\mathrm{ref}}|\Delta t=4\). The four NORM/SI and np 1/4
pilots completed at 1,024 steps. The actual marker moments, zero
startup E and the matched physical parameters passed the pilot
checks. The largest peak \(E/(c B_{\rm ref})\) was
\(2.58\times10^{-14}\). Final-tenth profile drifts were at most
\(1.46\times10^{-10}\) of the current peak and
\(1.87\times10^{-10}\) of the magnetic ripple. Independent
profile scores use the same discrete initial balance as the
original two-beam control. All four 14,320-step runs have started
through the same consumer horizon of 5.001 reference ion periods.
[Campaign and numerical scope](../../../test_output/gc_pic/phase2-slab-four-stream.7wkbMYfT/README.md) ·
[Pilot scores](../../../test_output/gc_pic/phase2-slab-four-stream.7wkbMYfT/pilot-score.json) ·
[Live progress](../../../test_output/gc_pic/phase2-slab-four-stream.7wkbMYfT/progress.json)

The endurance runs reproduce all 2,052 setup, physical and solver
records of their matching pilots through step 1,024. The four-rank
prefix from step 2,048 to 3,200 already shows renewed oblique
growth. The strongest mode has \((|k_x|,|k_y|,|k_z|)=(31,1,1)\)
in both unit systems. Its amplitude grows from \(1.95\times10^{-14}\)
to \(6.72\times10^{-12}\) in NORM and from \(2.38\times10^{-14}\)
to \(7.22\times10^{-12}\) in SI. The fitted log gains are
approximately \(0.0051\) and \(0.0050\) per step. These are
measured prefix gains. The full-run profile comparison is pending.
[Pilot replay](../../../test_output/gc_pic/phase2-slab-four-stream.7wkbMYfT/pilot-prefix-parity.json) ·
[Four-rank prefix spectra](../../../test_output/gc_pic/phase2-slab-four-stream.7wkbMYfT/spectra-np4-2048-3200.json)

The same \((31,1,1)\) absolute-index family leads on one rank in
both units. Over steps 2,048–2,816 its fitted log gains are
0.00499 per step in NORM and 0.00503 in SI. On four ranks,
the longer 2,048–5,632 fit gives 0.00504 and 0.00503 per step.
This reproduces the oblique instability across the declared
unit systems and MPI layouts at the original timestep.
[One-rank spectra](../../../test_output/gc_pic/phase2-slab-four-stream.7wkbMYfT/spectra-np1-2048-2816.json) ·
[Four-rank spectra](../../../test_output/gc_pic/phase2-slab-four-stream.7wkbMYfT/spectra-np4-2048-5632.json)

Both four-rank runs reached step 14,320 with exit code zero. In
the final tenth, the NORM and SI current drifts from the discrete
start were 9.073% and 7.034% of the analytic peak. The magnetic
drifts were 0.279% and 0.216% of the analytic peak-to-peak ripple.
All four values exceed the proposed 0.020% profile allowance.
The analytic current errors were 9.120% and 7.187%, above the
existing 2% limit.
[Completed four-rank scores](../../../test_output/gc_pic/phase2-slab-four-stream.7wkbMYfT/completed-four-rank-score.json)

All four endurance runs completed 14,320 steps with exit code
zero. The final-tenth scores are percentages of the analytic
current peak and magnetic peak-to-peak ripple, respectively.

| Case | Current drift from discrete start | Magnetic drift from discrete start | Analytic current error |
|---|---:|---:|---:|
| NORM np 1 | 10.432% | 0.264% | 10.592% |
| NORM np 4 | 9.073% | 0.279% | 9.120% |
| SI np 1 | 11.368% | 0.358% | 11.470% |
| SI np 4 | 7.034% | 0.216% | 7.187% |

The peak \(E/(cB_{\rm ref})\) ranges from \(2.77\times10^{-4}\) to
\(2.99\times10^{-4}\). The reported relative solve residuals stay
below \(10^{-12}\). The four-stream candidate fails the full-duration
profile comparison at \(|\Omega_e|\Delta t=4\) in both unit
systems and both MPI layouts. SLAB-EQ remains open.
[Complete endurance score](../../../test_output/gc_pic/phase2-slab-four-stream.7wkbMYfT/full-score.json)

## Phase 3 development

Development campaign `phase3-dev.ClA3tIAE` used AMPS `d9f55e4`, the
installed SWMF share library and normal NORM/SI ECSIM configs in private
source copies. The changes affect only the development driver, independent
oracles and documentation. The Phase 2 qualification requirements in
[Phase 3 §1.1](PHASE3_DESIGN.md#11-entry-conditions) are still open. All formal
Phase 3 cards remain pending. [Build and replay instructions](../../../test/srcECSIMSolverControl/README.md#20-phase-3-development-matrix-replay)

- **P3-WI-4 periodic matrix replay.** All 16 linked jobs completed at one or
  four MPI ranks with one OpenMP thread. The existing GCV-11 check passed
  12/12 case a–c runs, 20 steps each. Four separate two-step jobs used the
  archived GCV-06 r10 k0.1 w10 initial geometry and load, with a development
  Krylov budget of 200 iterations per call and two refinement restarts.
  The adapter verified all owned and halo column IDs in 32 dumped systems.
  The initial MPI probe hit the sandbox's socket restriction. The first
  four-rank implementation also failed its column check because the
  diagnostic used local-owner indices for compact receive slots. The
  corrected test-only adapter verifies the sender's slot map.
- **Residual oracle.** Exact rational re-evaluation of the stored binary64
  matrix, RHS and returned solution found six strict tolerance misses among
  the 32 solves. The original solver report already shows the misses under
  its report-only policy. Five are in case b at τ = 1e−14, with the worst
  relative residual 6.66e−14. One is in SI case c at τ = 1e−13, with residual
  1.107e−13. The values quantify the difference between the existing GCV-11
  checker and the proposed v3 certification. The linked solver and its
  stopping policy were unchanged.
- **Preconditioner replay.** The averaged assembled periodic stencil
  inverse reached the requested tolerance in all 32 NumPy replays with
  2–4 total operator applications per solve. It used 4 for each of the
  eight whistler startup matrices. Unpreconditioned replay on those eight
  needed 18–32 and the mass-block baseline needed 20–33. Counts include
  original-system residual verification. This supports evaluating C3
  first on the declared periodic class. Later whistler states, the density
  hole and bounded wake/body systems remain open. G-3c still selects the
  production method.
- **GCV-07.** The cold perpendicular oracle passed the independent
  continuum determinant, energy, midpoint phase and spatial-order checks
  for both S_e values with polarization ON and OFF. For the illustrative
  offsets, 16 cells per wavelength exceeds the 0.2% frequency support
  budget. At 64 cells the deterministic combined shifts are −0.0767% and
  −0.0714%. The linked GCV-07 fixture and solver pilot remain open.
  [GCV-07 oracle](proposal_checks/phase3_checks/gcv07_cold_oracle.py)

Campaign artifacts are under `test_output/gc_pic/phase3-dev.ClA3tIAE/`.
Build logs and executable hashes are at the campaign root. The `v2/`
directory holds per-run inputs and manifests, the exact residual reports,
`summary.json`, and the launch and replay scripts. No external data were used.

### Compensated residuals and evolved whistler matrices

Development campaign `test_output/gc_pic/phase3-residual-dev.3CwjDn2E/` used
the archived AMPS `d9f55e4` NORM and SI matrix-dump executables. It ran three
historical whistler loads through the production timestep with 200 GMRES
applications per call, two permitted refinements and report-only residual
policy. A local sandbox launcher failed to open MPI sockets. The subsequent
MPI campaign completed all **12 jobs**, 40 steps per job, at one and four
ranks. It retained the start and steps 20 and 40 for the r10 k0.1 w10,
r10 k0.1 w100, and polarization-OFF E-only cases. Their original case
tolerances were used. These are development systems for G-3c.

- The native Dot2 certifier enclosed the independent dyadic interval and
  matched its verdict on all **68** linked solution dumps. The archived
  sample contained 26 certified and six definite misses. The evolved
  campaign contained 24 certified and 12 definite misses. Four misses
  were in w10 and eight in w100. The linked driver recorded its original
  report-only behavior. Compensated verification ran offline.
- Under compensated stopping, C3 certified every replay in **2–4
  original-row passes** including one compensated verification per call.
  It used four for every w10 and w100 sample. The unpreconditioned replay
  exhausted its 603-pass budget on 12 of the 36 new systems and the
  mass-block replay did so on 14. The vacuum inverse exhausted it on all
  12 w100 samples. This supports taking C3 into the next periodic
  development evaluation. The limited 40-step window, bounded matrices,
  density-hole case and linked setup/communication cost remain open.
- The periodic signed field-update witness evaluated the rounding term
  from the original solver unknown and the stored field endpoints. Its
  divergence norm was **20.95** and **19.52** times the solver term in the
  two step-20 case-a witnesses. In the case-c witness the ratio was
  1.60×10⁻⁶. A manufactured test checked the sign, spatial operator and
  Gaussian conversion for both terms. The complete GCV-14 ledger
  remains open.
- Six native certificate and two existing matrix replay controls passed.
  The build rejected the fast-math negative control. The campaign directory
  contains the commands, solver settings, executable and test-source
  hashes, reports and verification script. [Build and replay instructions](../../../test/srcECSIMSolverControl/README.md#201-compensated-stopping-and-the-periodic-field-update-witness)

Formal GCV-11 v3 requires the opt-in production E and Poisson
certification, MPI enclosure reductions and the higher-precision path.
Formal Phase 3 qualification follows same-source Phase 2 closure.

## Periodic application screen, Stage 0

The SW-1 Stage 0 adapter, local reference, scorer and frozen case
generator are implemented. The private NORM, periodic S₂ build used
AMPS revision `d9f55e4` with the saved source overlay, four MPI ranks
and one thread per rank. The app build and case schemas are documented
in the linked README. Seven stand-alone tests passed, and the archived
slab scorer reproduced all ten original H1–H6, N1 and M1 verdicts.
[Build and test instructions](../../../test/srcGCUniformOscillation/README.md#periodic-application-screen-stage-0) ·
[Campaign evidence](../../../test_output/gc_pic/application-screen-stage0.jCv1uu0J/README.md)

- At 45°, the rest run passed the startup and solve checks through all
  32 steps. Its initial load defect was at most \(6.67\times10^{-16}\)
  and its largest independently bounded residual was \(9.89\times10^{-13}\).
  The moving run completed 12 steps and stopped on a typed GC predictor
  NonPositiveBstarPar error in step 13. That step's solve had a residual
  upper bound of \(9.72\times10^{-13}\). Both unseeded starts had zero
  measured discrete Gauss and magnetic-divergence defects at startup.
  [Failed moving trace](../../../test_output/gc_pic/application-screen-stage0.jCv1uu0J/native/smoke-moving/stdout.log) ·
  [Rest score](../../../test_output/gc_pic/application-screen-stage0.jCv1uu0J/native/smoke-rest/result.json)
- In a 12-base/24-half-step same-box comparison the moving magnetic
  high-pass RMS was \(0.592/0.626\,B_0\) at
  \(|\Omega_i|t=0.18288\). The GC parallel temperature rose by
  62.6%/65.8%. The rest magnetic values were \(0.140/0.148\,B_0\).
  Shorter timesteps did not reduce the moving-run signal over this
  interval. A fixed-box mesh comparison and loading sensitivity remain
  needed for attribution.
  [Timestep diagnostic](../../../test_output/gc_pic/application-screen-stage0.jCv1uu0J/timestep-diagnostic.json)
- The five eight-step rest-frame wave cases passed startup and solve
  checks. The even/odd and half-amplitude ratios were below
  \(6\times10^{-5}\). The mode fit is INCONCLUSIVE over that short
  window, with a zero-seed signal 9.24 times the seeded response.
  Full wave and moving-wind qualification, loading sensitivity, and
  cluster preflight remain open.
  [Signed-wave score](../../../test_output/gc_pic/application-screen-stage0.jCv1uu0J/native/wave-result.json)

### Nightly registration

The `gc-ecsim-stage0` runner is registered under **PIC Field Solver
(GC + ECSIM)**. It builds one private NORM/S₂ executable and uses
four ranks with one OpenMP thread per rank. It reports the two
32-step smokes, five 8-step wave cases, signed-wave linearity, and
seven reference and scorer controls. The existing Table and core
acceptance criteria are unchanged. Full physical wave calibration
and the mesh and loading attribution studies remain separate.
[Nightly instructions](../../../test/srcGCUniformOscillation/README.md#stage-0-nightly-regression)

A local run of the new nightly command on `d9f55e4` plus the recorded
source changes returned **8 PASS and 1 ERROR**. The reader reports
the moving-smoke ERROR as FAILED with `NonPositiveBstarPar` in the
transport predictor at step 13. The rest run completed all 32 steps.
All five wave launches and the linearity check passed. The even/odd
and full/half response differences were \(5.91\times10^{-5}\) and
\(5.86\times10^{-5}\), below \(10^{-3}\). The physical wave fit
remains INCONCLUSIVE. The nightly configuration check and dry run
passed. The installed scheduler will use the new runner when the
changes reach the nightly branch.
[Nightly rows](../../../test_output/gc_pic/application-screen-nightly.08Nthnsj/stage0/results.jsonl) ·
[Wave score](../../../test_output/gc_pic/application-screen-nightly.08Nthnsj/stage0/wave-linearity.json)

### SW-1 failure investigation

The step-13 failure replays from the canonical integer-time \(B\)
field with an independent S₂ gather and analytic derivatives. In
code units \(B^*_\parallel=0.00474306-0.00505103=-0.00030797\).
The second term is the magnetic-direction torsion times \(m_ev_\parallel/q_e\).
The one-rank replay stops at the same marker and step. A different
seed and antithetic electron parallel load also stop, during deposition.

At fixed box and \(c\Delta t/h=5\), halving both cell width and step
increases the moving magnetic high-pass RMS from \(0.159 B_0\) to
\(0.295 B_0\) at \(|\Omega_i|t=0.06096\). The peak moves from
\(k d_i=6.49\) to \(15.17\). On the fine mesh, 97.8% of the
moving-minus-rest magnetic power lies outside the strict common
Fourier box. The excess spans a broad range of compact-curl
responses. The origin of the growth and the role of the curl
stencil remain open.

A purely perpendicular flow at the original speed reaches the
deposition guard after 10 complete steps. The speed-matched
parallel-only flow completes its short run and heats the parallel
electrons by 66.4% at step 8. Similar production settings require
qualification of both flow orientations, including magnetic
fluctuation growth and parallel electron heating. The 15 runs gave
eight diagnostic completions and seven typed runtime errors. The
campaign did not alter production solver code or the nightly gate.
[Reproduction, metrics and raw evidence](../../../test_output/gc_pic/smoke-moving-investigation.1rYPbr3V/README.md)

The external review packet contains the failure replay, source and
case receipts, selected canonical snapshots, and the proposed matched
spatial filter with its work and Gauss ledgers. The portable replay
verifies all 15 run receipts, selected spectra, and three predictor
failures. The independent lattice check verifies the proposed operator
identities. AMPS linked tests of the filtered operator remain proposed.
[Review document](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4/REVIEW.md) ·
[Portable evidence archive](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4.tar.gz)

The external review revision adds short-window secular fits, grid-frame
phase and the measured ion flow-energy loss of 1.37–1.49% by
\(\lvert\Omega_i\rvert t=0.183\). The proposed Stage 0 controls vary
marker count and field angle with a grid-aligned wind. The filter phase
scores both species’ energy exchange, science-passband fidelity and a
population-scaled GC margin. The four
deposit aborts need newly captured terminal fields for replay. Linked
filter and Stage 0 runs remain proposed.
[Review response](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4.v2/RESPONSE.md) ·
[Revised proposal](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4.v2/REVIEW.md)

The second-round review puts the combined electric and magnetic filter
first for both species. The species-selective controls now measure
the artificial co-drift current throughout the run. The complete
logged species and field energies leave a residual of 0.27–3.01%
of the ion energy loss in the three reviewed cases. The updated
packet includes a gathered four-rank FFT reference design and
offline checks for the proposed identities. Linked filter tests
remain proposed.
[Updated review response](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4.v3/RESPONSE.md) ·
[Revised proposal and evidence](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4.v3.tar.gz)

The third-round revision adds an unfiltered Stage 0 baseline
for the actual ion CIC and GC S₂ magnetic gathers, the motional
force residual, and the production Faraday phase advance at
long, transition and near-grid-scale wavelengths. The combined
filter repeats these measurements in Stage 3. Offline checks
reproduced the 4.1–10.0% axial mean transfer gap and both
prescribed induction models. The observed phase spread leaves
the mechanism open. Linked gather, induction and filter tests
remain planned.
[Third-round response](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4.v4/RESPONSE.md) ·
[Revised proposal and evidence](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4.v4.tar.gz)

The fourth-round revision adds a linked Stage 0 plan to measure
the solved motional electric field from signed moving and rest
comparisons. The compact-curl factor \(T_1\), measured complex
closure and nonmotional remainder will inform the Stage 3
follow-up choice. The \(g=1\) predictions and actual time-step
phase are distinguished. Offline stencil and measurement-algebra
checks passed. The production closure measurement and filtered
repeat remain planned.
[Fourth-round response](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4.v5/RESPONSE.md) ·
[Revised proposal and evidence](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4.v5.tar.gz)

The fifth-round revision defines the motional closure against the
rest response translated at the actual solve time, with a separate
translated magnetic endpoint defect. The comparison includes the
reference-translation term in Faraday’s ledger, matched electric
seeds, both axial polarizations and a half-step repeat. Offline
checks passed for the translated gain, ledger and time-centre
normalization. The linked measurements remain planned.
[Fifth-round response](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4.v6/RESPONSE.md) ·
[Revised proposal and evidence](../../../test_output/gc_pic/sw1-stabilization-external-review.d9f55e4.v6.tar.gz)

### SW-1 v6 implementation and local verification

The workstation prototype adds the combined compact filter to the
periodic CPU GC+ECSIM path. It uses filtered E and B for both movers and
the matching transpose scatter in the Maxwell solve. The assembled
vacuum rows, matrix-free \(F^T M F\), exact wrapped mass diagonal,
and separate old, midpoint, new and deposit-snapshot fields preserve
the ECSIM time levels. The MPI reference path replicates canonically
owned numerical vectors. Large-grid communication and bounded
geometry remain separate qualification work.
[Filter equations and limits](../ecsim/README.md#experimental-combined-compact-filter)

The working-tree builds used base revision `d9f55e4`, GCC 9.4, Open MPI
4.0.3, one OpenMP thread per rank, and the SW-1 NORM/S₂ configuration.
The evidence folder holds the separate source and executable hashes,
build commands, raw logs and result receipts. The larger particle
buffer was used only in private test decks.
[Local evidence](../../../test_output/gc_pic/sw1-v6-implementation.iuZzitDF/README.md)

| Local check | Outcome |
|---|---|
| Unfiltered marker-count scan | 12 launches. Eleven reached step 12 and seed 102 with 16 markers stopped after step 10 at a typed GC guard. At the common step 8, moving ion speed loss across the two seeds was 0.291–0.293%, 0.0684–0.0692%, and 0.0170–0.0171% at 16, 64 and 256 markers per species per cell. |
| Unfiltered direction and saturation | Moving 0°, 45°, and 90° cases reached 17, 12, and 13 steps before a GC guard. The aligned rest run also hit a guard after 62 steps. Other rest runs reached their 16-step horizons. The planned 200-step saturation estimate remains unavailable. |
| Prescribed gather and induction | Both one and four ranks passed the full-grid Faraday check for five modes and three imposed closure models. The largest normalized pointwise update defect was below \(3\times10^{-13}\). For \((15,1,1)\), the prescribed \(g=1\) midpoint phase was \(-0.47646\) rad per step, with rigid phase \(-0.73631\). The oblique gather residual is measured over diagonal subcell samples. |
| End-of-step deposition replay | Four cases and six printed marker errors reproduced the negative Jacobian using the canonical terminal fields, independent S₂ derivatives, and the corresponding full-precision production geometry. The ratio \(B^*_\parallel/|B|\) ranged from \(-0.3402\) to \(-0.03490\). |
| Unfiltered signed closure quick | All 12 launches passed the numerical checks. The translated Faraday identity closed within \(4.1\times10^{-21}\) in code field units. For axial mode 8, polarization 1, the full-step complex gain was \(0.98017+0.20949i\). |
| Combined periodic operator | Four-rank moving/rest probes passed independent residual and wrapped diagonal checks. The largest seam-diagonal error of the two probes was \(1.89\times10^{-15}\), with all nine entries inside the arithmetic enclosure. |
| Whole-grid RHS and transpose work | Four solves in the final 45° moving/rest audit passed both checks. The maximum RHS difference was \(1.37\times10^{-17}\). The unfiltered particle-source control misses by at least \(1.39\times10^{-2}\). The work identity defect was at most \(8.49\times10^{-23}\), while omitting the current transpose introduces at least \(1.76\times10^{-5}\) in code work-rate units. The vacuum RHS supports are shared with production. |
| Unchanged nightly with filter off | Eight PASS and the previously recorded moving-smoke ERROR. The five signed/zero wave launches and their linearity row pass. Against the prior nightly the compared particle-moment values differ by at most \(7.55\times10^{-15}\) in absolute logged units. The full legacy field-solver nightly is a separate campaign. |
| Legacy full-orbit AVX regression | `magnetic-reconnection_avx256` passed its original Table acceptance on four ranks through step 200. The suffixed reference \([6]\) produced an empty diff. |
| Combined base-grid 45° pair, original solver target | Both completed 16 steps. At step 12 the moving ion speed loss was 0.050% versus 0.691% in the matched unfiltered run. The minimum sampled GC ratio was 0.932 versus 0.187. The filtered rest case's independent residual upper bound exceeded \(10^{-12}\) at steps 6 and 13. The moving case certified every step. |
| Combined fine-grid 45° pair, original solver target | Both completed two steps. The first step took 526 GMRES iterations in both arms and exceeded the independent \(10^{-12}\) residual bound. The nominal-target receipts remain part of the evidence. |
| Axial signed closure, one and four ranks | Unfiltered 30 PASS. Combined at the original GMRES target 20 PASS and 10 FAIL. Every full-step launch passed. Each half-step launch missed only the independent residual enclosure, by 0.09–0.28%. |
| Internal GMRES headroom | A separate target of \(9\times10^{-13}\) certified all ten failed half-step witnesses, all 32 solves in the repeated 16-step base pair, and both fine-grid first solves. The original \(10^{-12}\) independent acceptance bound and nominal-target failures are retained. The largest tighter-target bounds were \(9.06\times10^{-13}\) in the base pair and \(8.87\times10^{-13}\) in the fine pair. |
| Oblique signed closure | Six launches per arm passed the linked arithmetic checks for \((15,1,1)\). The raw moving seed has \(h\|\operatorname{div}_h E\|_\infty/B_0=2.12\times10^{-6}\) with neutral charge. The translated Faraday ledger closes within \(5.27\times10^{-21}\) in code field units. Physical attribution remains SKIPPED. |

The combined filter changes the solve cost materially. At the unseeded
base moving first step, the number of GMRES iterations was 73 with
filter off and 440 with the combined filter and the same mass-block
preconditioner. Separate one-step trials gave 410 with full-block
Jacobi and 477 with no preconditioner. Use the observed solve counts
and site timings for cluster budgeting.

At axial mode 8 the combined full-step translated magnetic endpoint
defect fell by 10.3% and 7.7% for the two polarizations, respectively.
At the oblique stopband mode its norm rose from
\(8.07\times10^{-7}\) to \(2.07\times10^{-6}\) in code field units.
There \(F(k)=0.01822\). The resting magnetic amplitude projected onto
its initial direction changed sign with a ratio of \(-0.917\), close
to the vacuum midpoint prediction \(-0.919\). For a transverse
Fourier mode with initial \(E=0\) that vacuum ratio is
\((1-\xi^2)/(1+\xi^2)\), with \(\xi=c\Delta t|D_h(k)|/2\).
The combined oblique magnetic midpoint produces a motional
normalizer of \(6.53\times10^{-9}\), down from \(1.20\times10^{-7}\).
The large measured complex gain \(34.62+2.01i\) divides by that
small midpoint. This result calls for interpreting the gain together
with the unnormalized electric difference and endpoint defect.
[Matched axial panels](../../../test_output/gc_pic/sw1-v6-implementation.iuZzitDF/closure-comparison.json) ·
[Oblique diagnostics](../../../test_output/gc_pic/sw1-v6-implementation.iuZzitDF/oblique-diagnostic.json)

Stage 0 local evidence supports a strong early sampling contribution
to drag and measures spatial transport loss separately from the particle
response. The shorter combined runs support a reduction in early drag
and improve the sampled GC margin. The production population margin,
long-time behaviour, and physical wave accuracy remain unqualified.
The next qualification requires a finite-light-speed and oblique-launch
reference, independent energy/charge ledgers, passband and physical-mode
verification, and an application error and population-risk budget.
Species-selective diagnostics, a physically matched fine cutoff, the
scalable field halo, and nonperiodic boundary support remain open.

### SW-1 modal current review and final-source closure sweep

The version-2 closure scorer requires both species' midpoint push
currents and the raw magnetization-current record at each mode and
step. Their sum is checked against the solver's current before the
transpose. The pre-existing transfer check verifies
\(J_{\rm field}(k)=F(k)J_{\rm raw}(k)\) for the combined arm. A private
negative build fed raw midpoint E to the production full-orbit push.
It failed the modal current check by \(2.99\times10^7\) times its
allowance while the current-transfer and independent residual checks
passed.

The combined filter now sets a production cap of \(9\times10^{-13}\)
on the effective GMRES target and honors stricter requests. The
independent acceptance bound remains \(10^{-12}\). The fixture records
the actual target each step and the scorer requires that receipt. The
prior nominal-target failures remain archived.

On the final binary, the normal combined and unfiltered configurations
each passed all 106 launches, 25 linked panels and seven common-endpoint
checks. The sweep covers axial indices 1, 5, 8 and 13 in both transverse
polarizations at the full step, the oblique \((15,1,1)\) mode, and the
declared half-step subset. The largest independently enclosed residual
was \(9.057\times10^{-13}\) with the filter and \(9.899\times10^{-13}\)
without it. The unfiltered nightly retained eight passes and the
known moving-smoke guard error. Independent physical attribution
and application qualification remain SKIPPED.
[Final-source campaign](../../../test_output/gc_pic/sw1-code-review.a8Y9QVfF/README.md)
### SW-1 interior-only matched filter prototype

The opt-in filter uses separate electric-corner and magnetic-centre
masks, with identity in a three-cell outer band and an optional static
exclusion box. The solve retains the native ECSIM Maxwell and boundary
rows, and adds the masked particle-response correction. Deposition
places the magnetic adjoint on the centre moment before its transpose
curl. This ordering is necessary at the mask transition.

The four-rank, 45° moving SW-1 case used the same base mesh, timestep,
seed and 16-step horizon for all arms. The result is a development
comparison, with the existing \(10^{-12}\) independent solve limit.

| Arm | Moving steps completed | Ion speed loss at step 12 | Sampled minimum \(B^*_\parallel / \lvert B\rvert\) at step 12 |
|---|---:|---:|---:|
| Filter off | 12/16 | 0.691% | 0.187 |
| Periodic combined | 16/16 | 0.050% | 0.932 |
| Interior with outer band | 13/16 | 0.539% | 0.051 |
| Interior with outer band and exclusion box | 13/16 | 0.573% | 0.053 |

The unfiltered case stops in the transport predictor on step 13.
Both interior arms solve step 14 and then stop with
\(\mathrm{NonPositiveBstarPar}\) during deposition in the outer band.
All four rest cases complete 16 steps. Both interior arms reduce
bulk ion deceleration modestly, with a smaller minimum GC validity
margin at the shared step. These results leave the moving-flow failure
open for a bounded application.

On a real static-Dirichlet outer boundary, the two-step reduced-timestep
probe completes with the mask and exclusion box on one and four MPI
ranks. The four-rank filter-off pair completes as well. The masked runs
exercise independent solve and RHS replay, the electric gather, the
midpoint current including prescribed high-face columns, and the change
in field-to-particle work. The reference detects the
incorrect periodic magnetization ordering when applied to a mask.
The exclusion box contains plasma. Actual absorbing surfaces and
driven boundary fluxes remain outside the implemented scope.

The existing filter-off GC+ECSIM nightly reports eight PASS entries and
one ERROR, the same moving-smoke predictor stop. The acceptance limits
are unchanged.

[Builds, paired results and replay logs](../../../test_output/gc_pic/sw1-interior.0pz6VTyw/README.md)

### SW-1 flat-seam experiment

**PASS on the 16-step development screen.** Four-rank moving and rest runs with the flat partial-cube filter completed 16/16 steps on the original 45° SW-1 decks. At step 12 the moving streamwise ion speed loss was **0.050225%** (limit 0.20%) and the minimum sampled GC validity ratio was **0.920482** (floor 0.5). Across the run, the lowest production predictor ratio was 0.929014 at 0.0403 cell from the cut. All 32 seam solves passed independent residual, RHS and work checks. The largest relative residual upper bound was 9.087e-13 and the moving run required 458–485 GMRES iterations per step.

All three comparison arms were rebuilt into and rerun with the same executable. The full periodic filter completed with 0.049785% moving speed loss. Filter off reproduced its step-13 predictor ERROR and the three-cell guard reproduced its step-14 deposit ERROR. All rest controls completed. The filter cut is normal to y and both adjacent plasma rows are active. Particle transport and Maxwell fields remain periodic. Physical boundaries, absorbing surfaces and long-duration stability remain open. [Run report, exact gates and spatial diagnostics](../../../test_output/gc_pic/sw1-plane-seam.AmlZA9KI/README.md)

### ECSIM spatial-filter library

The opt-in library exposes `full-periodic` and `flat-seam` through a typed C++ API and the generic AMPS `field_solver: ecsim` runtime block. The configured normal can be x, y or z. The default remains off. Four-rank, 16-step SW-1 moving/rest tables selected both filters from files on the source based on `d9f55e4`. All 64 returned solves passed the independent residual, RHS and work checks. The largest residual upper bound was 9.087e-13. At step 12, moving speed loss and minimum GC margin were 0.049785% and 0.931867 for full periodic, and 0.050225% and 0.920482 for the y seam. Both moving mean-speed histories reproduced the earlier screen exactly in the reported values.

Single-rank file and direct selections gave bit-identical terminal fields and science records. Explicit off agreed with the no-selection control. Four-rank one-step x- and z-normal cuts passed the independent partial-cube checks. Six invalid-input or MPI disagreement launches stopped before the first field solve. The two runtime filter cases now have their own GC+ECSIM nightly entries. These results cover the fixed uniform periodic pilot. [Library and usage](../ecsim/README.md#spatial-filter-library) · [Run packet](../../../test_output/gc_pic/filter-library.PVAsOqlI/README.md)

The full GC+ECSIM nightly family on this build recorded **10 PASS and 1 ERROR**. Both new filter rows passed. The existing filter-off moving smoke reproduced the step-13 `NonPositiveBstarPar` predictor error. [Nightly receipts](../../../test_output/gc_pic/filter-library.PVAsOqlI/nightly/results.jsonl)

### Non-periodic filter with an absorbing sphere

`bounded-body` is implemented in the runtime and C++ filter catalogue.
Its supported configuration is a stationary spherical particle boundary,
a filled uniform Maxwell grid and six static Dirichlet outer faces. Both
staggered filter graphs clip the complete segment against the sphere.
The existing GC and full-orbit movers handle contact. This remains an
experimental application capability. [Operator, boundary treatment and API](../ecsim/README.md#bounded-box-with-a-spherical-particle-boundary)

The standalone geometry and library tests passed. In the two-step, moving
45° SW-1 case, the one-rank and four-rank runs each loaded 261,502 electron–ion
pairs outside the sphere. Cumulative collections were 11 electrons and 8 ions
at step 1, then 21 and 15 at step 2. The per-species count balances closed
exactly. Both layouts met the original RHS/work gates and the independent
linear residual bound. The worst upper bound was $9.245\times10^{-13}$.
The four-rank empty box passed both steps as well. The new
`gc-ecsim-bounded-body` nightly entry was built from its own input deck and
rerun locally. All three cases passed again with the same certified residuals
and contact counts. [Nightly test receipt](../../../test_output/gc_pic/bounded-body.bsmaETm6/nightly/results.jsonl)

The first fixture attempt
stopped before solving because it registered the sphere after mesh initialization.
The final fixture registers before `mesh->init()`, as the production registry requires.
These short runs cover contact and particle-field coupling. Longer wake runs,
conducting-body physics, and driven or open boundaries remain unqualified.
[Linked measurements](../../../test_output/gc_pic/bounded-body.bsmaETm6/verification/result.json) · [First fixture error](../../../test_output/gc_pic/bounded-body.bsmaETm6/coupled/result.json) · [Reproduction and nightly runner](../../../test/srcGCUniformOscillation/README.md#non-periodic-bounded-body-filter-check)

### GC+ECSIM Table filter cases

`gc-filter-periodic` and `gc-filter-bounded` are registered in
`MakefileTest/Table` under `pic-field-solver-gc-ecsim`. On the working
tree based on `d9f55e4`, both targets completed the compile, rundir, MPI
run and check stages in isolated configured checkouts. Both produced empty
diff files. All eight two-step launches met the original residual and
applicable RHS/work gates; the largest certified residual was
$9.488\times10^{-13}$. On the bounded sphere, native and filtered four-rank
runs each collected 21 GC electrons and 15 ions, and the filtered one-
and four-rank contact counts agreed at every step. Missing and unknown
case selection and both incompatible filter/topology combinations stopped
before the first solve. The checker rejected four deliberate corruptions
of copies of a successful log. These short tests cover named case selection
and numerical coupling. The original Stage 0 moving smoke remains open.
[Usage](../../../test/srcGCUniformOscillation/README.md#table-tests-for-the-gcecsim-filter-library) · [Run evidence](../../../test_output/gc_pic/filter-table.rWlHMj3c/README.md)

### Stage 0 full-periodic 32-step handoff check

**The filtered companion passed both 32-step runtime checks. The registered
native moving smoke remains ERROR at step 13.** All linked cases used a
fresh NORM/S₂ build of `bd9b47a86311f22f356671de7a3f068b165dce39`,
four MPI ranks, one thread per rank, and seed 101. The moving and rest
decks for each frame have identical hashes across the native and filtered
runs. The fixed box is 32 × 32 × 16 cells with \(h=0.5\,d_i\) and
\(|\Omega_i|\Delta t=0.01523990\). The change for the companion is the
runtime selection of `full-periodic` and its diagnostic audits.

| Four-rank unseeded case | Completed steps | Largest independent residual upper bound on completed run | GC margin \(B^*_\parallel/\lvert B\rvert\) |
|---|---:|---:|---:|
| Native moving | 12/32 | incomplete run | predictor replay at step 13 gives −0.06493 |
| Native rest | 32/32 | 9.887e−13 | population diagnostic disabled |
| Full-periodic moving | 32/32 | 9.056e−13 | 0.76854 |
| Full-periodic rest | 32/32 | 9.056e−13 | 0.95886 |

Each filtered step passed its RHS and work audits. The peak GMRES count was
442 for each filtered smoke. The filtered moving ion streamwise speed fell
0.0498% by step 12 and 0.6630% by step 32. At steps 12, 16, 24 and 32 the
moving electron parallel temperature diagnostic rose 4.50%, 11.98%,
43.78% and 105.46% above its initial value. The filtered rest change at
step 32 was −4.33%. This diagnostic takes the weighted velocity variance
along the initial field axis. For GC electrons the sampled velocity is
\(v_\parallel\hat b+\mathbf E\times\mathbf B/|B|^2\) in these units.
Distinguishing intrinsic local-field heating from direction and drift
fluctuations requires a separate moment measurement. The short smoke uses
startup, solver and trace-completeness gates. It provides no duration or
temperature qualification for a production solar wind.

The existing nightly produced **10 PASS and 1 ERROR**. The failed native
moving marker was independently recovered from the old integer-time
magnetic buffer at its predictor location. The reconstructed
\(B^*_\parallel=-3.07970\times10^{-4}\) stays negative across the
precision of the printed parallel velocity. The five additional filtered
eight-step wave cases passed their startup, residual and coupling checks.
Their signed even/odd and half-amplitude discrepancies were 4.25e−5 and
1.80e−5 (limit 1e−3). The zero-seed signal was 6.24 times the signed
response. The physical wave calibration remains inconclusive.

[Comparison and local evidence](../../../test_output/gc_pic/stage0-handoff.5T2rmmpe/README.md) ·
[Cluster replay packet](../../../test_output/gc_pic/stage0-handoff.5T2rmmpe/handoff/README.md) ·
[Run instructions](../../../test/srcGCUniformOscillation/README.md#full-periodic-companion-for-the-stage-0-handoff)

### Stage 0 intrinsic parallel temperature and native GC guard

**Local Stage 0 remains open.** The four-rank workstation rerun of the
registered suite produced **10 PASS and 1 ERROR** on one NORM/S₂ executable.
The native moving wind again completed step 12 and failed at the step-13
electron transport predictor. The nine reference/scorer controls passed.
The two full-periodic 32-step smokes, run separately on that executable,
certified every solve. The largest filtered residual bound was
$9.056\times10^{-13}$ against the existing $10^{-12}$ limit. The filtered
moving smoke took 189 seconds on four ranks during concurrent local runs.
The workstation supports the short development gate and its diagnostics.
The cluster preflight and application runs follow the agreed site split.

An optional observer now measures $T_\parallel=m_e\,\mathrm{Var}(v_\parallel)$
from the stored GC coordinate, using both individual markers and the means
and variances of all physical cells. The last two columns below sum to
the total change. All three columns use the initial total as denominator.

| Linked state | Step | Total change | Within-cell change | Change from different cell means |
|---|---:|---:|---:|---:|
| Native moving | 12 | +67.16% | +54.60% | +12.56% |
| Native rest | 12 | −6.29% | −11.21% | +4.92% |
| Full-periodic moving | 12 | +4.54% | −1.60% | +6.14% |
| Full-periodic moving | 32 | +106.31% | +88.41% | +17.90% |
| Full-periodic rest | 32 | −4.27% | −9.47% | +5.20% |

Each completed push passed an independent population check of the summed
parallel impulse and its contribution to the variance. In the native
moving run through step 12, $q b\cdot(E^{n+\theta}-E_0)$ contributed
+70.26% of the launch temperature. The uniform-field contribution was
−0.75%, the electric $B^*/B^*_\parallel-b$ term −0.67% and the mirror
force −1.67%. In the filtered moving run through step 32 the same
fluctuating parallel electric term contributed +106.48%. Both controls
at rest lost parallel variance. The filter delayed its growth in moving
plasma. The hard guard saw $v_\parallel=0.2128595$, $|B|=0.00474306$
and $b\cdot\nabla\times b=2.37294$ at the native failure. An independent
periodic S₂ replay recovered the negative ratio $B^*_\parallel/|B|=-0.06493$.

A separate unfiltered build enabled the existing LAGGED direction rate
and moving magnetization. Its first two runs stopped at startup because the
fixture had omitted registration of the prescribed magnetic history. After
registering the interval between the two field levels and initializing the
required committed GC velocity, the moving case stopped at the step-12
deposit (ratio −0.11126), and the rest case stopped at the step-27 deposit.
Independent field replays reproduced both stops. This option fails the
candidate test for closing the native gate.

The identified transfer term narrows the remaining question to the origin
of the parallel electric fluctuations. For native mode $(15,1,1)$ over
steps 1–12, the longitudinal and transverse parts of the grid field along
the launch axis had RMS amplitudes $1.26\times10^{-4}$ and
$6.86\times10^{-5}$ in units of $|B_0|$ with $c=1$. These four recorded
modes sample only part of the field. Attribution of particle work to the
longitudinal and transverse fields requires their correlations with the
particle response over the full grid. A solver correction still needs
that evidence and a passing 32-step native run with the original deck.

[Local campaign and reproduction](../../../test_output/gc_pic/stage0-intrinsic.msycUzpj/README.md) ·
[Machine-readable comparison](../../../test_output/gc_pic/stage0-intrinsic.msycUzpj/comparison.json) ·
[Diagnostic equations and commands](../../../test/srcGCUniformOscillation/README.md#diagnosing-electron-parallel-heating-and-the-gc-validity-guard)

The [proposed repair and test sequence](SW1_HEATING_REPAIR_PROPOSAL.md)
starts with matched native full-orbit and GC electron runs and a full-grid
electric-work measurement. The Jacobian stop is specific to GC. Whether
the current AMPS all-full-orbit path exhibits the wind heating remains open.

### SW-1 upstream heating repair experiment

The 45° uniform moving plasma heats in both the GC-electron solver and an AMPS build with the GC model compiled out. At 16 markers/species/cell, seed 101 and the original timestep, the GC scalar parallel temperature rose 67.16% by step 12 and the native predictor stopped on step 13. Full-orbit electrons rose 122.35% by step 12 and 539.99% by step 32. The full-orbit calculation measures the variance of v·b at each particle's current local B. A different perpendicular draw gave 122.36% and 540.11% in the GC-capable full-orbit dispatch. Through 32 steps the moving full-orbit temperature histories on the two separately compiled paths agreed within 4.3×10⁻¹⁰ of launch temperature. Their strict per-rank bitwise comparison failed. Both produced identical initial fingerprints, then at least one traversal fingerprint differed at step 1. These measurements apply to the local AMPS revision and overlay. [Compile-disabled comparison](../../../test_output/gc_pic/sw1-heating-repair.ybjxN4CG/equivalence-moving.json)

At the common physical time of 12 original steps the full-orbit moving results were +92.08% at Δt/8 and +92.48% at Δt/16. The paired rest runs were −4.77% and −4.75%. The original grid has λ_De/h = 0.00847. These measurements establish persistent moving-frame excess on this grid. They leave electron-time and spatial convergence for the cluster study.

**Local candidate rejected.** At the original 16 markers the opt-in CIC-balanced load suppressed each species' launch thermal current on all eight cell corners. For seed 101 it reduced the step-12 rise to 55.64%, followed by the same step-13 predictor stop. For seed 203, at step 8 the moving increase fell from 25.67% to 21.17%; the quiet arm stopped on step 14. More independent markers had a much larger effect on the short horizon. With a common counter stride, 16 / 64 / 256 markers gave +25.35% / +6.00% / +1.48% at step 8 for seed 101, and +24.81% / +6.15% / +1.50% for seed 203. A 256-marker arm needs 8,388,608 particles in the physical domain. The first four attempts exhausted the 600,000-slot per-rank buffer. The reruns used 2,700,000 slots per rank and the same physical inputs. Eight steps do not qualify a 32-step or application horizon. [Measured histories and receipts](../../../test_output/gc_pic/sw1-heating-repair.ybjxN4CG/README.md)

**Charge diagnostic fails at periodic boundaries.** The complete spectral particle-work witness gives +62.51 percentage points of longitudinal electric work, +6.47 transverse, +0.88 nonuniform curl-null and +0.41 uniform through native step 12. Independent species deposition reproduced their total velocity current plus magnetization in the solver. At step 1 the production centre charge differed from the independent species sum on all 3,784 physical cells adjacent to the periodic wrap. The maximum difference was 0.00878045 in NORM charge-density units on both one and four ranks. The interior maximum was below 1.7×10⁻¹⁶. The two-push Gauss ledger using the independently deposited charge closed within 7.6×10⁻¹⁶ on the four-rank moving run. Using this physical charge gave +303.84 percentage points of charge-supported longitudinal work through step 12. The corresponding defect and midpoint-storage contribution together was approximately −241.33 points. Earlier numbers derived from the production charge inherit its boundary error. Gauss relocation was disabled throughout this experiment. This diagnostic defect and the heating require separate tests. [Species ledger](../../../test_output/gc_pic/sw1-heating-repair.ybjxN4CG/ledger-native-moving/continuity-audit.json) · [Production charge exchange](../pic_field_solver_ecsim.cpp)

The full-orbit study by Chen, Zhou and Tóth measured momentum loss in an initially uniform solar wind. A comoving current with one smoothing pass suppressed it. An AMPS test should measure the charge carried by flow on the actual current corners and its signed field work before adopting that approximation. Qualification of the native moving case, cluster grid and timestep pairs, long upstream accuracy and the driven bounded wake remains open. [Published comparison](https://doi.org/10.1016/j.cpc.2026.110408) · [AMPS comparison design](SW1_HEATING_REPAIR_PROPOSAL.md#published-fast-flow-control-and-the-amps-experiment)

On the final fixture the registered periodic suite recorded **10 PASS and 1 ERROR**. The sole ERROR was the native 32-step moving smoke at the GC predictor. The signed-wave even/odd ratio was 5.91×10⁻⁵ and the half-amplitude discrepancy was 5.86×10⁻⁵, both within the original 10⁻³ limit. The bounded suite passed with an absorbing sphere on one and four ranks and the empty-box control on four ranks. All 23 reference, closure and grid-analysis unit checks passed. The 24-case shared-solver regression was outside this fixture-only change. [Periodic nightly receipt](../../../test_output/gc_pic/sw1-heating-repair.ybjxN4CG/nightly-final/results.jsonl) · [Bounded receipt](../../../test_output/gc_pic/sw1-heating-repair.ybjxN4CG/bounded-final/result.json) · [Unit controls](../../../test_output/gc_pic/sw1-heating-repair.ybjxN4CG/final-unit-tests.log)

### Periodic centre charge and the SW-1 moving-frame retest

ECSIM now folds both exterior centre planes onto their opposite physical planes, independently in all three coordinates. Its halo first sums distinct charge deposits and then publishes the sum to the replicas. The periodic charge operation exchanges one double per participating centre. The one- and four-rank registered two-push checks both pass. On four ranks the first-step maximum over the complete box changed from 0.00878045 to 1.63×10⁻¹⁶ in NORM density units. The production-charge Gauss ledger closed within 1.81×10⁻¹⁵ over the 12 completed moving steps. The native GC moving run still heated by 67.16% at step 12 and stopped at the step-13 predictor. These runs used the original 45° moving deck with particle relocation disabled. [Four-rank charge and current ledger](../../../test_output/gc_pic/sw1-periodic-charge.MpwNsWLg/native-moving-4r/continuity.json) · [Temperature and guard](../../../test_output/gc_pic/sw1-periodic-charge.MpwNsWLg/native-moving-4r/intrinsic.json)

At step 32 of the unfiltered, full-orbit moving control the parallel temperatures of the electrons and ions rose by 540% and 624%, and the mean wind speed fell by 7.49%. In the periodic full-orbit pilot with local comoving current and one explicit-current smoothing pass, two moving seeds retained the mean wind speed to within 0.00042% and the ions heated by 2.76–2.88%. The electrons cooled by 12.73–12.81% in motion and by 12.60–12.74% at rest, exceeding the proposed 5% temperature allowance. The seed-101 stationary control lost 5.789×10⁻⁴ in total NORM energy through the difference between the Maxwell current and the particle current. Independent particle and integer-field records reproduce that work. The pilot uses the AMPS production full-orbit field and mover kernels in an isolated fixture. Scientific qualification for the hybrid solver and for bounded flows remains open. [Run comparison, budgets and reproduction](../../../test_output/gc_pic/sw1-periodic-charge.MpwNsWLg/README.md)

The shared uniform-oscillation benchmark passed in SI and NORM on both one and four ranks. All four 200-step analytical electric-field errors were below 3.08×10⁻¹³ relative. The SW-1 application driver currently requires NORM. Using physical light speed at the same solar-wind inputs would change cΔt/h from 5 to about 187. An SI similarity run at matched dimensionless coefficients would be required to measure sensitivity to the unit path in SW-1 itself. [Uniform-oscillation results](../../../test_output/gc_pic/sw1-periodic-charge.MpwNsWLg/field-solver/lane-6/ecsim-uniform-oscillation/summary.json)

In the moving full-orbit comoving-current pilot, increasing the loading from 16 to 64 markers per species per cell with the same counter stride reduced the step-32 electron cooling from 12.76% to 3.49% and ion heating from 2.66% to 0.63%. With the original 16-marker stream, a tenfold tighter GMRES target changed both full-orbit temperature histories by less than 9×10⁻¹³ percentage points. The native GC tolerance control still heated by 67.16% before the same step-13 guard, with B*∥/|B| = −0.06493. The passive charge, particle work, current change and loading checks distinguish finite-marker excitation and numerical energy transfer from Krylov stopping error at this operating point. [Matched count and tolerance controls](../../../test_output/gc_pic/sw1-periodic-charge.MpwNsWLg/attribution/progress.json)

The periodic nightly cases completed with **12 PASS, 1 ERROR**. The single error is the native moving GC guard. Both new charge cases, both short filter cases and the signed-wave linearity check passed. The periodic runner was called directly and its case times totaled 68.3 minutes while the other suites were active. This campaign does not establish a pass of the registered 40-minute outer timeout. The bounded runner passed its sphere and empty-domain controls, and all 23 reference, closure and grid unit checks passed. [Periodic results](../../../test_output/gc_pic/sw1-periodic-charge.MpwNsWLg/nightly/results.jsonl) · [Bounded results](../../../test_output/gc_pic/sw1-periodic-charge.MpwNsWLg/bounded/result.json) · [Unit checks](../../../test_output/gc_pic/sw1-periodic-charge.MpwNsWLg/unit.log)

The separate 32-step hybrid run with the existing matched field filter passed its completed-step charge, current and work checks. Electron parallel temperature rose 106.31% in the moving frame and fell 4.27% at rest. Thus the passing work and charge checks coexist with excessive moving-frame heating. The 64-marker full-orbit local-current experiment at rest cooled the electrons by 3.45% and the ions by 0.017%. It remains a single-seed short-window result for the candidate scheme. [Filtered GC temperatures](../../../test_output/gc_pic/sw1-periodic-charge.MpwNsWLg/filtered-moving-4r/intrinsic.json) · [Moving and rest particle-count comparisons](../../../test_output/gc_pic/sw1-periodic-charge.MpwNsWLg/attribution/results.json)

### Full-orbit Maxwell current integration, December 4, 2026

All 26 shared field-solver Table targets passed on the preceding periodic-charge repair,
including the three reconnection variants, fast-wave and const-field-bc. This count
comes from all reference diff files, including bracketed suffixes. The separately
registered moving GC screen still reached the predictor validity error at step 13.
[Shared regression results](../../../test_output/gc_pic/sw1-periodic-charge.MpwNsWLg/field-solver/results.tsv)

The production full-orbit source now supports an opt-in smoothed comoving current.
The earlier 32-step temperature results are from an independent replicated-grid pilot.
The first linked production attempt stopped before the first solve because a CPU build
defines the CUDA mode macro to OFF. The guard now checks its value. Compiling with GC
disabled also exposed two misplaced header includes. All three corrected builds linked. Two-step current regressions passed on one and four
ranks, with signed-work discrepancies below 3.8e-19. The one-rank instrumented and
four-rank GC-disabled 32-step moving controls reproduced the pilot at 16 particles per
species per cell. Electron parallel temperature changed by −12.81%, outside the 5%
short-run screen, and ion parallel temperature by +2.76%. The one-rank integer-energy
change agreed with the signed integrated current work to 5.9e-17 in normalized units.
The final wind and regression counts follow below.
[Production contract](../../../test_output/gc_pic/production-comoving.uWccq95w/contract.md)

The 64-marker four-rank moving run on the production current passed the 32-step
temperature screen. Electron parallel temperature changed by −3.494%, ion parallel
temperature by +0.626%, and mean ion wind speed by −0.0000821%. The independent
linear residual was at most 9.867e-13. The final particle-plus-field energy change
agreed with the signed current work to 1.61e-16 in normalized energy. Two 16-marker
moving seeds cooled the electrons by 12.73% and 12.81%. All four active-source,
200-step homogeneous analytical oscillators passed in NORM/SI on one/four ranks.
The bounded baseline with sphere contacts on one and four ranks and an empty
four-rank box also passed. The production comoving option itself refuses a bounded
mesh or active GC electrons.
[Wind comparisons](../../../test_output/gc_pic/production-comoving.uWccq95w/interim-0323.json) ·
[Analytical controls](../../../test_output/gc_pic/production-comoving.uWccq95w/README.md)

At 03:34 CST the 13 moving/rest comparisons had finished. All met the numerical
agreement limits against the independent current pilot. In the matched 64-marker
moving run, the production laboratory current produced +322.21% electron and
+361.00% ion parallel temperature change, and −3.8810% mean ion wind speed. With
the comoving current at rest, the 64-marker changes were −3.45% and −0.017%.
The modern and legacy current-source regressions each passed on one and four ranks.
The periodic GC suite recorded 12 PASS and the reproduced moving predictor ERROR.
The 26-target shared Table repeat was interrupted by SIGTERM after the homogeneous
oscillator passed. Six in-progress and 19 unstarted targets had no verdict.
[Complete wind results](../../../test_output/gc_pic/production-comoving.uWccq95w/wind-results.json) ·
[Regression record](../../../test_output/gc_pic/production-comoving.uWccq95w/regression-status.json)

## Full-orbit sparse-current development, 4 December 2026

The new zero-filled and support-normalized estimators use one joint four-value
halo record per direction and an eight-value record for each stride-two relay.
The cold test has identical ion/electron drift at a taper with one dry corner
plane. It reads the first production current and full consistent mass action at
a prescribed electric field. The independent reference integrates the carried
charge along the known orbit. This experiment does not advance GC particles.

All four clean 64-marker, 32-step laboratory/comoving moving/rest histories
reproduced the archived wind comparisons. The corresponding four candidate
histories and both existing candidate comoving nightly layouts passed their
unchanged regression limits. The laboratory moving run reproduced the large
temperature increases of the reference. The pinned 26-target field-solver
Table campaign has a separate live receipt. Its final status is recorded by
its launcher when all targets finish.
[Wind comparisons](../../../test_output/gc_pic/fo-sparse-current.nYEXqOwt/thermal-pairs/verified-equivalence.json) · [Pinned Table results](../../../test_output/gc_pic/fo-current-baseline.jo5tqs68/table/results.tsv)

At the first occupied layer the laboratory current recovered the signed
reference −1.7254636135944547e−5 in NORM units on one and four ranks.
Support normalization recovered Ux = 1/16 exactly but gave −2.03e−20.
Both the local and complex-mode flux errors were 100% against the approved
1% limits. Zero-fill underestimated the layer speed by 15.13671875%;
its edge and mode current errors were 85.23% and 97.49%. Twenty-four
independent reconstructions of the implemented current closed to 8.68e−19.
The charge defect persists on full support. These outcomes identify the
loss of advective current in the comoving source as the next development
problem. Sparse charged wakes remain unqualified.
[Experiment and raw records](../../../test_output/gc_pic/fo-sparse-current.nYEXqOwt/README.md) · [Replacement-source analysis and required tests](../ecsim/FULL_ORBIT_CHARGE_TRANSPORT.md)

The prescribed sweep finished 150 launches with 152 PASS, 26 measured FAIL
and 0 ERROR across its 178 checks. On each layout ten signed transport checks
and three neutral zero-fill controls failed. The final strict-refusal scorer
also required a nonzero process exit and passed separate one- and four-rank
repeats. The detailed source and evidence packet preserves the initial
partition and wrong-deck pilot errors.

An offline replay added the independently reconstructed drift current and
motional-field mass response to the archived comoving current. Eight signed
pairs covered both charge amplitudes, full and tapered support, and one and
four ranks. The largest relative edge and complex-mode errors were 2.75e−15
and 7.48e−14. Reversing the sign of the restored drift current gave about
200% edge error in every pair. This checks the proposed source in the cold
common-drift limit. Linked production assembly, coupled charge and work, and
warm-flow heating remain open for the replacement.
[Offline replay](../../../test_output/gc_pic/fo-cold-source-replay.FIPfl8yP/replay.py) · [Eight pair results](../../../test_output/gc_pic/fo-cold-source-replay.FIPfl8yP/result.json)

## Full-orbit configuration guards and cold transported-current verification

The experimental `Advective` mode adds `(S−I)(Jhat_lab−Jshift)` to the
explicit laboratory source. It preserves the deposited implicit mass
response and the Lapenta2017 push. A four-rank NORM taper gives the
independent first-occupied-layer current −1.7254636135944547e−5. At the
1/64 modulation the relative edge and complex-mode errors were 1.40e−15
and 5.93e−14 on NEW assembly and 2.36e−14 and 6.01e−14 on LEGACY,
against the approved 1% limits. Reversing the restored drift sign in the
source gave 43.36% edge error and 1.92% mode error. Both linked shear runs
distinguished the candidate from the laboratory current by 3.8056e−6
and checked the rows actually passed to GMRES. All four ranks rebuilt
their current halo when one rank marked the mesh changed. The source
before and after the valid rebuild was bit-identical.
[NEW measurements](../../../test_output/gc_pic/fo-advective-current.i14QkTHv/final-closure-NEW) · [LEGACY measurements](../../../test_output/gc_pic/fo-advective-current.i14QkTHv/final-closure-LEGACY) · [Scope and equations](../ecsim/FULL_ORBIT_CHARGE_TRANSPORT.md)

Configuration controls now check the assembled grad-div coefficient,
actual mover, deck declarations and runtime solver settings. The
fast-wave initializer writes all six electric-field slots. The original
triple-Ex assignment left midpoint Ey and Ez unwritten at 4,096 owned
corners. The four-rank corrected witness matched all 25,088 distinct remote
buffers. The independent one- and four-rank bounded mesh constructions
had identical level maps, 448 unit cells and 512 half-width cells,
with total volume 512. This is a mesh-construction check. Coupled charge
and work, thermal performance of the advective arm, a physical body with
this source and transport across resolution changes still require tests.
[Guard and baseline records](../../../test_output/gc_pic/fo-guards-fastwave-mesh.aLOsACiV/README.md)

The C1/C2 campaign passed 38 controls. C3 passed nine configure cases,
five linked cases, and eleven faults applied to real solver receipts. All
three fast-wave Table tests passed after the initializer fix. All 18 plot
files matched the corresponding clean pinned run byte for byte. The clean
baseline passed SI and NORM 200-step active-current oscillators on one and
four ranks. On the integrated hybrid build, the existing comoving and periodic
charge tests passed on both layouts. The 32-step laboratory/comoving,
moving/rest wind histories reproduced the clean pin in all four cases.
The moving laboratory control also reproduced its previously observed
heating. These are compatibility checks on the older current choices.
[Configuration guards](../../../test_output/gc_pic/fo-matrix-mover.xhSLA2VV/REPORT.md) · [Selection controls](../../../test_output/gc_pic/fo-c3.SCp42UYY/README.md) · [18 output comparisons](../../../test_output/gc_pic/fo-guards-fastwave-mesh.aLOsACiV/c4-output-comparison.json) · [Wind replay](../../../test_output/gc_pic/fo-guards-fastwave-mesh.aLOsACiV/thermal-pairs/verified-equivalence.json)

The new `ecsim-full-orbit-advective` nightly passed all four taper/shear
checks on one and four ranks. An initial four-rank trial timed out after
the halo check had succeeded. Timing the rebuild between explicit driver
markers retained its 90-second limit and allowed the subsequent GMRES check
to finish. A deliberately rank-local cache decision still timed out within
the bracket. Its MPI trace shows rank zero entering `MPI_Alltoall` while
its three peers entered `MPI_Alltoallv` on the same communicator.
[Nightly results](../../../test_output/gc_pic/fo-guards-fastwave-mesh.aLOsACiV/advective-nightly-bracketed/results.jsonl) · [Original timeout](../../../test_output/gc_pic/fo-guards-fastwave-mesh.aLOsACiV/advective-nightly/results.jsonl) · [MPI fault trace](../../../test_output/gc_pic/fo-advective-current.i14QkTHv/cache-fault-mpi-trace-corrected/trace.log)

The full cold sweep passed **208/208 checks**. NEW and LEGACY on one and
four ranks contributed 176 first-solve checks and 32 signed flux checks.
For the advective arm the maximum relative edge error was 5.56e−14 and
the maximum relative mode error was 7.48e−14. The estimated bulk speed
and smoothed support agreed with their references on the fixture. These
results qualify the prescribed cold first deposit. The next physical tests
are the coupled two-push charge and work ledgers and the thermal wind pairs
using the advective source.
[Full sweep and negative controls](../../../test_output/gc_pic/fo-advective-current.i14QkTHv/README.md) · [Numerical results and binary identities](../../../test_output/gc_pic/fo-advective-current.i14QkTHv/summary.json)

The documentation pass added the equations and units at the Maxwell and
particle operations, the smoothing and halo algorithms, and the independent
test derivations. The comment-only snapshot passed the code-equivalence
checks across 34 inputs, 20 oracle unit tests and all four registered cold
tests in a fresh strict build. Reviewing the driver also exposed an MPI
selection defect. A rank using the legacy zero spelling preserved its deck
choice by returning before its peers compared the effective modes. The
fixed driver keeps that choice and enters the collective. On four ranks,
two equivalent spellings completed the actual laboratory solve. Requesting
different effective currents produced the required refusal before the
first solve. The post-fix campaign passed all seven linked configuration
cases and rejected all eleven altered receipts. A fresh strict build with
the final selector passed the four registered taper and shear checks on one
and four ranks.
[Commented build and comparisons](../../../test_output/gc_pic/fo-guards-fastwave-mesh.aLOsACiV/comment-verification/README.md) · [Original rank trace](../../../test_output/gc_pic/fo-c3.SCp42UYY/mixed-selectors/pre-fix/trace.json) · [Mixed-selector controls](../../../test_output/gc_pic/fo-c3.SCp42UYY/mixed-selectors/summary.json) · [Final cold nightly](../../../test_output/gc_pic/fo-guards-fastwave-mesh.aLOsACiV/mixed-selector-final/README.md)

On the clean AMPS baseline `4979d02`, **all 26 distinct field-solver Table
targets passed** on four ranks. These include AVX256 and OpenMP magnetic
reconnection, constant-field boundaries and the nonuniform periodic mesh.
The SHA-256 inventories of SWMF_data `25a52f2` agreed before the wind replay,
before Table and after Table. The aggregate records each target's private
build and native comparison files. The integrated candidate regressions
above have their own source and executable identities.
[26 baseline verdicts and reference hashes](../../../test_output/gc_pic/fo-guards-fastwave-mesh.aLOsACiV/pinned-table-summary.json)

## Full-orbit coupled current at a sparse edge, 4 December 2026

**Accounting PASS. Physical transport remains experimental.** On the NORM
81-point NEW build, all 52 cold two-push cases passed the charge, current,
energy and linear-solve checks. This covers full and tapered density, both
charge signs and neutral launches, moving and rest frames, laboratory and
advective currents, and one and four MPI ranks. The largest certified
relative solve residual was 3.17×10⁻¹³. The maximum two-push Gauss-identity
closure error was 1.52×10⁻¹⁶. The source-omission and reversed-work faults
were resolved on both layouts. All four existing registered cold taper and
shear tests also passed on this executable.

Against an independently refined full-orbit reference that preserves the
physical CIC width and charge of each marker sheet, **36 of 64 individual
transport scores passed and 28 failed**. With a moving taper, the second-step
first-layer error was 6.37% in the laboratory arm and 36.28% in the advective
arm, above the approved 1%. The corresponding complex-mode errors were
0.483% and 1.109%. The numerical reference uncertainty on this fixture
was at most 0.000092% of its scored scale. The laboratory edge failure
calls for spatial and timestep refinement on the declared physical
loading before application qualification. The warm-wind comparison of
the advective source remains pending.
[Campaign and original verdicts](../../../test_output/gc_pic/fo-coupled-ledger.6MJg2nUb/README.md) · [Physical interpretation and follow-up](../ecsim/FULL_ORBIT_CHARGE_TRANSPORT.md)

## Full-orbit current refinement at fixed physical loading, 4 December 2026

**Full support passed on the finest grid. Both current laws failed the sparse-edge qualification.** The qualification card fixes each species' continuous density at integer time zero, and observes the same physical planes and intervals at every resolution. All 104 linked runs completed on the declared meshes, with 608 independently certified field solves. The largest relative residual was 4.96×10⁻¹³ against 10⁻¹². Across levels, windows and controls, 101 physical measurements passed and 107 failed. All designated quadrature and MPI sensitivity checks passed. The first fine pilot stopped at its mesh-width guard. Separate grid-specific builds realized the required periodic geometry before collecting the formal results.

At Δt=1/16, the moving taper's laboratory second-interval edge error fell from 42.74% to 11.16% to 2.71% as h went from 1 to 1/2 to 1/4. The corresponding advective errors were 129.97%, 31.52% and 7.80%. At h=1/4 the second-interval fundamental errors were 0.100% and 0.135%. Halving Δt on that same fine mesh changed the edge errors from 2.66% and 7.30% to 2.71% and 7.80%. Doubling the axial particle quadrature changed any scored observable by at most 0.151% of its scale. Switching from four ranks to one changed it by at most 1.66×10⁻¹¹%. The continuum reference's maximum estimated numerical uncertainty was 0.000630%. The laboratory and advective second-interval edge errors on the stationary fine taper were 19.41% and 53.59% on its smaller nonzero current scale. All fine full-support observables in both frames were within 0.161%.

The four existing registered cold regressions and three earlier ledger smoke cases passed on a separately rebuilt standard deck. The frozen physical limits and production solver are unchanged. The earlier rigid-sheet results above retain their own physical model. [Refinement contract](../../../test/srcGCUniformOscillation/FO_LOADING_REFINEMENT.md) · [Results, controls and plot](../../../test_output/gc_pic/fo-loading-refinement.fW9ohcFK/README.md)

## Full-orbit sparse-edge current attribution, 4 December 2026

**Both attribution checks passed. The sparse-edge physical qualification remains open.** Eight four-rank runs on c9d114a with the read-only diagnostic completed 64 independently certified solves. All 17 local numerical tests passed. Over 25,165,824 physical scalar row evaluations, the maximum discrepancy between the actual Maxwell current and the measured native particle current plus the applied explicit correction was 1.98×10⁻¹⁷ in NORM current-density units. Omitting or reversing that correction failed the signed control in both frames. All eight interval-profile pairs reproduced the earlier arrays at every sample plane.

At h=1/4 and Δt=1/16, in the second moving interval at x=15, the native CIC observation accounts for +1.902 percentage points of the laboratory longitudinal point error. A further +0.810 points remain after applying the same shape to the continuum target. The advective explicit correction adds +5.103 points and the changed particle history contributes −0.013. The same ordering holds at the other edge and at rest. The original 1% point-vector gate gives one PASS and seven FAIL across the two laws, two frames and two intervals. Both second-interval moving errors remain above it (2.712% laboratory, 7.803% advective). These runs qualify the diagnostic on a short periodic cold-plasma fixture. [Test contract](../../../test/srcGCUniformOscillation/FO_EDGE_ATTRIBUTION.md) · [Reproducible results](../../../test_output/gc_pic/fo-edge-attribution.4TSDXnKx/README.md)

## Full-orbit warm wind and refined cold laboratory edge, 4 December 2026

All 24 periodic SW-1 launches completed 32 steps on four ranks with both species in full orbit. The startup and independent field-solve checks passed in every case. Eight runs met the physical limits and 16 failed. At 64 markers per species per cell both moving seeds passed with the local-smoothed current. In the advective arm the moving electron local parallel temperatures increased by 470–475% and the ions by about 199%. All three currents passed at rest at 64 markers; all 16-marker cases missed the temperature screen. The largest independent solve residual was 9.99812e-13 and the maximum discrepancy between the change in integer-time total energy and the signed work was 3.82e-15 in NORM energy units. These data reject the advective estimator as a moving warm-wind remedy and support a short periodic operating point for the original local-smoothed estimator.

The cold laboratory-current test compares a transverse-periodic tile with the original 3-D domain separately. The h=1/4 tile reproduced the original-box edge in both frames within 1.93e-11% of the point-reference scale. The second-interval moving edge error was 0.582% at h=1/8. The rest edge was 5.432% at h=1/8, 1.545% at h=1/16 and 0.381% at h=1/32 on four ranks. The h=1/16 moving quadrature sensitivity reached 0.210% against 0.2%. Formal original-box qualification remains open. [Test contract](../../../test/srcGCUniformOscillation/FO_WIND_AND_FINE_EDGE.md) · [Results and configuration](../../../test_output/gc_pic/fo-priority1.u6V0r3z8/README.md)

All 52 cold tile trajectories completed, with 512 independently certified field solves (maximum relative residual 5.00e-13). At h=1/32 both frames passed both windows, the complex fundamental, doubled quadrature and the one/four-rank check. The largest quadrature sensitivity there was 0.049% and the largest layout sensitivity was 1.79e-10%. Halving only the timestep changed any of those observables by at most 0.046%. Four default small-block regression cases reproduced all stored interval currents bit for bit after the cache/packing changes. The wide-block cache-on/off pair also reproduced all 12,288 scalar observations bit for bit. [Signed-pair results and sensitivity checks](../../../test_output/gc_pic/fo-priority1.u6V0r3z8/tile-result.json)

A complete replay of all 24 wind cases on the final source reproduced every starting state and physical verdict. The largest difference in terminal temperature change was 4.47e-8 percentage points. The time-evolved rank-level fingerprints differed between runs. [Final-source scores](../../../test_output/gc_pic/fo-priority1.u6V0r3z8/final-warm-result.json)

Both signs on the original h=1/8 physical box also completed in the moving frame on one rank. The edge errors were 0.262472% and 0.581735%; fundamental errors were 0.073868% and 0.064096%. All four point/mode scores passed. The largest difference from the matching tile was 3.81e-11% of the reference scale. Original-box timestep, quadrature and layout qualification is pending on the cluster. All three original-box binaries built locally from the supplied source exports. [Full-box result](../../../test_output/gc_pic/fo-priority1.u6V0r3z8/cold-result.json) · [Cluster transfer packet](../../../test_output/gc_pic/fo-priority1.u6V0r3z8/cluster-handoff.tar.gz)

## Local full-orbit solver development following the cluster handoff

The warm-wind attribution reprocessed all 24 archived cases and one repeat,
then ran four four-rank, four-step replays on the original executable.
All 16 new field solves met the residual gate. The moving advective and
local-smoothed energy histories first separated at step 2. At 64 markers
per species per cell, both advective seeds crossed the 5% temperature limit
by step 4 and the ions lost 8.66–8.73% of their bulk energy by step 32.
The electron velocity spread accounted for the largest gain. Across the stored
steps, the maximum discrepancy between total energy change since launch and
cumulative source work was 4.02e-15 NORM energy units. The spatial term responsible
for the second-step response remains unresolved. [Contract](../../../test/srcGCUniformOscillation/FO_WIND_HEATING_ATTRIBUTION.md) · [Measurements](../../../test_output/gc_pic/fo-wind-heating.9Q5qBv5P/README.md)

The read-only Gauss charge-differential diagnostic passed 16 linked cases
and eight one/four-rank comparisons on separate NORM periodic and bounded
builds. The exact sheet transferred 1/64 between adjacent centres for each
corrected species. The oblique response covered 27 centres on four MPI
owners. The face and sphere fixtures checked nine and thirteen first-layer
centres respectively; the sphere fixture's support lay on one owner.
The cubic term accounted for the finite-displacement error at all three
amplitudes, and restoring the markers reproduced the initial charge. The
initial fixture loaded 1/16 of the requested represented charge. The frozen
shape and magnitude checks detected it, and the corrected loader verified
the requested weight. A constrained Gauss solve and plasma evolution with
correction enabled remain open. [Test card](../../../test/srcGCUniformOscillation/FO_GAUSS_DEPOSIT.md) · [First attempts and corrected runs](../../../test_output/gc_pic/fo-gauss-operator.QtaiPgpd/README.md)

The full-orbit comoving mesh plan now retains its two MPI packing arrays
across smoothing passes. The one- and four-rank workspace controls agreed
bit for bit with fresh storage and the independent integer sums for all
four record widths. The two warm regressions, four cold taper/shear
regressions and two GC component tests passed on both the baseline and
workspace builds. All 32 cold owner files matched byte for byte. In twelve
paired traces, every MPI sender/receiver byte count matched. On the
four-rank cold grid the strict arm sent 5,693,424 inter-rank bytes per
preparation and the support-normalized arm sent 6,989,488. Both issued
33 Alltoallv calls. Cluster whole-step timing and alternative neighbour
transport remain open. [Frozen control](../../../test/srcGCCenterHalo/HALO_WORKSPACE.md) · [Local evidence](../../../test_output/gc_pic/fo-halo-workspace.wWLLp1WF/README.md)

The opt-in lagged magnetic EMF was exercised in 28 one-step vacuum cases
on the final module, covering SI and NORM, one and four ranks, the two
reconstructions and the disabled control. All 28 passed the independent
discrete Maxwell comparison. The largest field component discrepancy was
1.08e-14 in the card's scaled units and the largest relative solve residual
was 1.74e-13. The axial controls measured +1/4 and −3/20 in units of
8π times magnetic-EMF work per unit volume. The positive work **rules out
unconditional dissipation**. A deliberate omission of the Ampère RHS term
produced a certified solve residual of 2.22e-16 but a B error of 0.4; the
physical scorer detected it. The fully coupled midpoint alternative and
plasma front, resolved-wave and wind qualification remain open. The new
mode is host-only; an attempted CUDA compile of the common AMPS header
failed before the new algorithm. [Equations and settings](../ecsim/MAGNETIC_DIFFUSION.md) · [Test card](../../../test/srcGCUniformOscillation/FO_MAGNETIC_DIFFUSION.md) · [Campaign](../../../test_output/gc_pic/fo-magnetic-diffusion.GMjBotLT/)

Fresh combined periodic and bounded builds exercised the charge diagnostic
alongside the magnetic module and the revised current halo. All 16 Gauss
cases and eight layout comparisons passed again; all 13,332 saved centre
measurements reproduced the isolated results exactly. The combined
periodic executable passed the magnetic gain and four-rank limited
reconstruction controls, as well as the four existing cold taper and
shear tests. All 20 owner records from those four cold tests reproduced the
workspace build byte for byte. In a separate nine-rank halo test, two
ranks owned no physical block; both completed the sixteen workspace checks
with zero packing capacity. All 60 local oracle tests passed on the final
test source. [Combined build and Gauss results](../../../test_output/gc_pic/fo-gauss-integrated.2LiakWAq/README.md) · [Cold regressions](../../../test_output/gc_pic/fo-halo-workspace.wWLLp1WF/combined-verification.json) · [Empty-rank control](../../../test_output/gc_pic/fo-halo-workspace.wWLLp1WF/empty-rank-verified/result.json) · [Oracle tests](../../../test_output/gc_pic/fo-halo-workspace.wWLLp1WF/final-all-oracle-tests.log)

All three native fast-wave Table cases passed on four ranks with the new
EMF disabled, using the final combined production sources. The nine native
comparison files were empty and all 18 plot files matched the earlier
verified runs byte for byte. The pinned SWMF_data reference inventory
matched before and after the runs. [Fast-wave report and hashes](../../../test_output/gc_pic/fo-fastwave-local.45tnjfm8/README.md)

A separate host build with the ECSIM field solver disabled also compiled
and linked. [Build and CUDA control records](../../../test_output/gc_pic/fo-magnetic-diffusion.GMjBotLT/README.md)

## Full-orbit warm wind, source of the second-step current difference

The common-state diagnostic passed eight two-step, four-rank cases using
both current estimators, moving/rest and seeds 101/203 at 64 markers per
species per cell. Both source laws were reconstructed on each incoming
state. The selected explicit current matched the prepared source to
5.43e-18, the actual GMRES RHS to 8.68e-17 and the signed work to 1.32e-20
in the corresponding NORM units. All 16 independent solve residuals were
within the original 1e-12 limit. All four omission/sign controls on each
moving case were detected. The optional observer also passed an on/off
comparison of stepwise energy and local parallel temperature on the same
binary. All 64 local oracle tests passed.

In the moving frame, corner CIC charge times the smoothed wind velocity
reproduces the step-2 source difference with 2.83–2.85% relative RMS error.
About 99.93% of its power is in the flow component, and 98.64–98.71% has
a wavelength no longer than four cells on at least one axis. The difference
is about 11,000 times smaller in RMS at rest. The two solved midpoint
electric fields give substantially different signed work on that current.
The full 32-step advective wind failure and original-box cluster gate remain
open for physical qualification. [Diagnostic card and reproduction](../../../test/srcGCUniformOscillation/FO_WIND_HEATING_ATTRIBUTION.md#step-2-source-on-common-particles-and-fields) · [Campaign results](../../../test_output/gc_pic/fo-wind-source.4BWGREoy/README.md)

## Full-orbit warm wind, fixed-density particle-count comparison

The 16/64/256-marker comparison uses a four-rank 32×32×16 periodic mesh,
seeds 101 and 203 and the same counter stride of 8192 at every count.
Each of the 24 moving/rest and advective/local-smoothed trajectories records
its actual second-solve current inputs and continues to the 32-step thermal
gate. The private test deck sizes each process's particle buffer at
2.5 million records. All four independent registered cold taper/shear
controls passed on one and four ranks. [Test contract and commands](../../../test/srcGCUniformOscillation/FO_WIND_HEATING_ATTRIBUTION.md#particle-count-comparison-at-fixed-physical-loading) · [Cold controls](../../../test_output/gc_pic/fo-wind-count.3cSZpG44/cold/results.jsonl)

All 24 wind runs completed. The second-step source reconstructions passed
24/24, and all 768 independent field-solve residuals met 10⁻¹². The thermal
and drift screen gave **12 PASS, 12 FAIL, 0 ERROR**. All eight 16-marker
cases failed. At 64 and 256 markers only the moving advective cases failed.
Increasing the count from 16 to 256 reduced the short-wave current RMS by
factors 4.001 and 3.981 on the moving advective seeds. The first 5% electron
temperature crossings shifted from step 3 to 4 to 5 as count increased.
At 256 markers, terminal local parallel temperatures rose 459.8–462.6%
for electrons and 180.7–182.5% for ions. With local-smoothed current the
same moving launches gave −0.90 to −0.89% for electrons and +0.18 to +0.19%
for ions. These are global velocity spreads projected on each particle's
local field. Two seeds and 32 steps constrain the measured count dependence.
The mechanism of the late-time response and the original-box cluster gate
remain open. [Report, data and figure](../../../test_output/gc_pic/fo-wind-count.3cSZpG44/README.md)

Four moving 256-marker pilot cases exposed roundoff in the diagnostic sum
of marker weights. Cell subtotals reduced the startup moment discrepancy
from 1.394×10⁻¹² to 1.91×10⁻¹⁴ on the same launch. The repeated matrix used
the same production solver library and the original thresholds. All 66
local oracle tests passed. [Pilot dispositions](../../../test_output/gc_pic/fo-wind-count.3cSZpG44/pilot-disposition.json) · [Startup replay](../../../test_output/gc_pic/fo-wind-count.3cSZpG44/startup-256.json)

An independent full-orbit solver ran six cases at the same dimensionless
45° wind, grid, timestep and 64 markers per species per cell, with its own
native particle loading. With field diffusion off, the moving comoving
case passed the fixed-axis 5% temperature and 1% drift screens. Its electron
temperatures changed −4.18% parallel and −4.14% perpendicular, close to the
−4.09% and −4.11% measured at rest. The moving laboratory-current control
gave +143.86% perpendicular electron heating. Both rest controls passed.
The two limited-field-diffusion cases exceeded the required native relative
solve residual on all 32 steps. The independent campaign gave **3 PASS,
1 FAIL, 2 ERROR**. The two one-step recovery attempts also missed the
original residual limit. The physical comparison covers neutral periodic
wind over 32 steps. [Independent results, decks and build provenance](../../../test_output/gc_pic/comoving-code-comparison.wDUAVdBi/README.md)

## Signed full-orbit wind response, 5 December 2026

The four-rank 45° SW-1 matrix completed all 20 launches on the 32×32×16 periodic NORM mesh. The two full-orbit species used seed 101, 64 markers per species per cell, the 4×4×4 position quadrature and the established timestep. Each estimator and frame ran unseeded and at both signs of two charge amplitudes. All 640 independent relative field residuals met 10⁻¹² (maximum 9.99890×10⁻¹³). All 20 launch, modal current and energy checks passed. The maximum whole-box energy-work discrepancy was 2.71×10⁻¹⁶ NORM. The existing 5% terminal temperature and 1% drift screen gave **15 PASS, 5 FAIL, 0 ERROR**. The failures were all five moving advective cases. All four independent cold-transport controls and all 70 local Python tests passed.

The imposed 4-cell longitudinal mode accounts for little of the difference in terminal temperature on this fixture. Even with zero imposed modulation, the moving advective electrons heated by 479.83% parallel to the fixed guide field. The matched moving local-smoothed control changed by −3.44%. Adding the full-amplitude signed perturbation changed the advective sign-averaged parallel temperature by −0.553 percentage points. Only 0.990% of the first explicit transported-current contrast survived in the solved longitudinal Maxwell current. Late in the moving advective runs, the half-amplitude charge histories did not scale linearly to the full-amplitude histories. A general late-time heating mechanism remains open. The ordinary random-position moving local-smoothed regression also passed on the new binary and reproduced its archived terminal temperatures. [Test contract](../../../test/srcGCUniformOscillation/FO_SIGNED_WIND_RESPONSE.md) · [Detailed report, inputs, numerical controls and figure](../../../test_output/gc_pic/fo-wind-response.ZTTuefaB/README.md)

Five repeat runs reproduced every moving advective failure. The signed centre-charge history differed between executions by 1.93×10⁻¹¹ in relative norm. Changing the seed amplitude by a factor of two gave a 69.1% discrepancy after rescaling over the same 32 steps. At step 32, the imposed Fourier pair held 0.875% of the power in the sign-odd electric field in the moving advective runs and 99.61% in the moving local-smoothed runs. This fraction measures the spatial distribution of the response to the seed. The total energy transferred to the electrons requires the current-work ledger. [Repeat measurements](../../../test_output/gc_pic/fo-wind-response.ZTTuefaB/repeat.json) · [Full-grid endpoint spectra](../../../test_output/gc_pic/fo-wind-response.ZTTuefaB/endpoint-spectrum.json)

## Unseeded full-orbit wind, work by wavelength, 5 December 2026

The local six-case diagnostic completed all 192 production field solves. Four cases passed the existing temperature/drift screen, the two moving advective runs failed, and there were zero diagnostic errors. All relative solver residuals met 10⁻¹² (maximum 9.9832×10⁻¹³). The 101/203 moving advective electron parallel temperatures increased 479.83%/480.15% against the initial guide field. Both moving local-smoothed temperatures stayed within 3.7% of launch. The four seed-101 trajectories reproduced the archived zero-charge launch and terminal verdicts. All 73 local Python tests passed, five altered linked records failed their intended checks, and the separate four-rank legacy CIC observer replay reproduced charge and current within 5.14×10⁻¹⁴ of each column's peak. [Report, raw records and plot](../../../test_output/gc_pic/fo-wind-spectral-work.C1WMkPfi/README.md) · [Frozen card](../../../test/srcGCUniformOscillation/FO_WIND_SPECTRAL_WORK.md)

On both moving seeds the first resolved excess species work was on step 2. By step 32 the uniform electric mode accounted for 72.8%/73.1% of the signed advective-minus-local-smoothed electron work, with nearly equal opposing ion work in that mode. The shorter wavelengths also supplied a positive electron contribution. At rest the integrated species differences were below 2×10⁻¹⁰ NORM. The spectral work sums closed against the grid to 5.72×10⁻¹⁷ of initial energy, and both species' kinetic increments closed to 7.34×10⁻¹⁶. On the moving seeds the ion bulk energies differed by −0.01764/−0.01765 while the electron velocity-spread energies differed by +0.01935/+0.01929 NORM. The uniform term identifies net exchange between species; the measured spread includes spatial variation in bulk velocity. Its conversion mechanism and the original-box cluster qualification remain open. [Physical interpretation and mean-field check](../ecsim/FULL_ORBIT_CHARGE_TRANSPORT.md#work-by-wavelength-in-the-unseeded-full-orbit-wind)

## Full-orbit wind, within-cell and between-cell velocity spread, 5 December 2026

The opt-in cell-energy observer records both species' mass-weighted moments at launch and after each particle exchange. In an exact two-population test, the C++ accumulator and offline scorer placed 2.16 parallel and 9.84 perpendicular units of spread energy entirely between cold cells. Mixing the same velocities within each cell put the same energies entirely within cells, with identical whole-box energy and momentum. The six four-rank replays use the archived spectral fixture and the same production library. [Test contract](../../../test/srcGCUniformOscillation/FO_WIND_CELL_ENERGY.md) · [Analytical control](../../../test_output/gc_pic/fo-wind-cell-energy.UyV0jGAP/analytic.json)

All six runs reached step 32. The unchanged thermal and drift screen gave **4 PASS, 2 FAIL, 0 ERROR**. Both moving advective runs failed. All 192 independent field residuals met 10⁻¹² (maximum 9.9834×10⁻¹³). Every directional energy identity passed at all 33 states for both species. The largest mismatch between a species' stepwise kinetic-energy change from cell records and its measured midpoint electric work was 6.22×10⁻¹³ of initial system energy against 10⁻¹⁰. All 77 oracle tests passed, and the scorer rejected all five deliberately altered linked records. Rescoring the parent six trajectories reproduced its summary byte for byte. [Results and time histories](../../../test_output/gc_pic/fo-wind-cell-energy.UyV0jGAP/README.md) · [Inputs and build hashes](../../../test_output/gc_pic/fo-wind-cell-energy.UyV0jGAP/inputs.sha256)

The first resolved differences in the moving estimators' within-cell and between-cell energies occurred at step 2 for both species on both seeds. At step 32 the moving advective parallel electron temperature changes were +479.83% and +480.15%. The within-cell contributions were +466.89 and +467.58 percentage points, and the cell-mean variations contributed +12.94 and +12.57 points. Relative to the moving local-smoothed controls, 97.70% and 97.72% of the all-direction excess electron spread energy was within cells. The corresponding ion fractions were 79.74% and 79.82%. At this mesh scale the large electron signal persists after subtraction of each cell's own flow. The partition does not determine the force history, resolve subcell streams or establish irreversible heating. [Settings and interpretation](../ecsim/SETTINGS.md#separating-flow-variation-from-velocity-spread-inside-a-cell)

## Full-orbit source-cell force, sparse taper and MPI payload, 5 December 2026

The opt-in solenoidal current completed 12 signed four-rank cold launches on the `h=1/4`, `dt=1/16` periodic transverse tile together with the laboratory and advective controls. All 96 independent solve residuals met 10⁻¹² (maximum 1.04×10⁻¹³). Across the three estimators and two frames the complex fundamental passed all 12 window checks. Two of the 12 pointwise edge comparisons passed. In the second moving window the pointwise error was 7.803% for advective, 2.718% for solenoidal and 2.712% for laboratory. At rest the corresponding errors were 53.586%, 19.452% and 19.412%. The candidate recovers most of the laboratory edge response but exceeds the 1% qualification limit. The independent rectangular-grid Fourier control found a maximum stencil error of 1.06×10⁻¹⁵ and maximum compatible divergence of 4.91×10⁻¹⁷. [Test contract](../../../test/srcGCUniformOscillation/FO_PUSH_CURRENT.md) · [Case scores](../../../test_output/gc_pic/fo-push-current.UKtoiLGt/edge-runs/summary.json)

The four-value mass/momentum halo passed all four existing one-/four-rank taper and shear regressions. All 25 per-rank owner tables matched byte for byte against both the archived build and a same-object relink that restored only the six-value exchange. Per four-rank preparation the reverse and forward mass messages together fell from 555,456 to 370,304 inter-rank bytes. Subsequent peer payloads matched throughout, including the deliberate shear mesh-cache rebuild. [Same-build MPI comparison](../../../test_output/gc_pic/fo-push-current.UKtoiLGt/halo-same-build.json)

All nine matched warm-wind cases finished 32 pushes. All 288 field residuals met 10⁻¹² (maximum 9.9834×10⁻¹³). The within-cell force and regrouping ledger closed in both projections for each species, with maximum error 9.85×10⁻¹⁷ of initial system energy. All 80 local oracle tests passed. The physical wind screen gave **4 PASS, 5 FAIL, 0 ERROR**. The six original cases reproduced their terminal results. The new current failed in all three additional cases. On moving seeds 101/203 its parallel electron temperature rose 284.29%/291.23%, compared with 479.83%/480.15% for advective and −3.44% on both local-smoothed runs. At rest the solenoidal parallel electron temperature fell 6.68%, exceeding the 5% limit. This candidate remains experimental. On the two moving seeds, electric work relative to the incoming cell mean accounts for 89.01%/89.24% of the advective-minus-local-smoothed within-cell electron energy at step 32. The two independent force measurements identify a transfer channel for this fixture. The mechanism producing the fluctuating electric field remains open. [Detailed report](../../../test_output/gc_pic/fo-push-current.UKtoiLGt/README.md) · [All physical and numerical scores](../../../test_output/gc_pic/fo-push-current.UKtoiLGt/analysis/summary.json)

## Exact midpoint full-orbit magnetic diffusion, 5 December 2026

The opt-in constant-coefficient midpoint operator passed all 14 linked midpoint runs on the uniform periodic 32 × 32 × 16 NORM mesh. Six existing native/lagged controls on the same executable also passed, for **20 PASS, 0 FAIL, 0 ERROR**. Both layouts exercised a magnetized particle deposit and a two-step vacuum history. The latter brought the total to 16 midpoint steps. The independent block solve measured a maximum field error of 3.60e−14 against 2e−11; maximum original Ampère and Faraday residual components were 2.33e−14 and 1.31e−15. The maximum transformed relative residual was 1.53e−13 against 1e−12. Zero coefficient reproduced the native fields exactly. [Frozen card](../../../test/srcGCUniformOscillation/FO_MAGNETIC_DIFFUSION.md) · [Build, results and signed work](../../../test_output/gc_pic/fo-midpoint.wXyNTW1Y/README.md)

The axial fixture that gave the lagged term +0.25 now gives −0.03628118 in units of 8π times work per unit volume. The magnetized cold-pair fixture gave −2.21336e−4. Across the midpoint fixtures the largest discrepancy from the negative squared-curl work identity was 3.36e−16. Four refusal checks passed, all 80 local oracle tests passed, and the independent physical scorer rejected the isolated wrong-order binary on one and four ranks. The experimental operator is locally verified for this periodic host fixture. Transported-front overshoot, resolved-wave damping and phase, and wind-temperature qualification remain open. [Selection and discrete equations](../ecsim/MAGNETIC_DIFFUSION.md#exact-midpoint-emf-on-a-uniform-periodic-lattice) · [Per-case receipts](../../../test_output/gc_pic/fo-midpoint.wXyNTW1Y/summary.json)

## Priority 2 paired transported front and resolved wave, 5 December 2026

The new full-orbit test compares native laboratory-current ECSIM with the constant-coefficient midpoint magnetic EMF at a/c=1/8. A freely evolving Maxwell front moves one quarter of the periodic box. A cold circular Alfvén-branch wave with kinetic electrons and ions runs for three physical periods. Each case uses the same physical box at h=1 and h=1/2 and halves its timestep independently. Each layout completed all 16 linked runs. The eight off/on pair decisions were **2 PASS, 5 FAIL, 1 SKIPPED on one rank** and **1 PASS, 6 FAIL, 1 SKIPPED on four ranks**. The width, overshoot, phase-speed and damping criteria were fixed before the trials. [Test contract and run commands](../../../test/srcGCUniformOscillation/FO_FRONT_WAVE.md) · [One-rank results](../../../test_output/gc_pic/fo-transport.vD5tyxyb/density-checked/result.json) · [Four-rank results](../../../test_output/gc_pic/fo-transport.vD5tyxyb/mpi4/result.json)

On one rank the coarse/base-step front overshoot fell from 6.322% to 3.438%, short of the required twofold reduction. Halving only the timestep gave 5.314% to 1.863%. Halving only the spacing gave 2.089% to 0.654%. The doubly refined native front rang by 0.00115% of the jump, below the 0.1% selection floor. The largest midpoint width increase was 0.842 coarse cells against an allowance of one. The midpoint wave lost 4.71–4.73% amplitude per period at 32 cells per wavelength and 2.39–2.40% at 64 against the 2% limit. Maximum one-rank phase-speed error was 0.145% or less. The independent four-amplitude field/particle evolution reproduced all one-rank traces within 5.5e−10 relative to their respective initial amplitudes. The four-rank fine wave confirmed the same physical damping. This coefficient fails the paired physical selection.

The coarse four-rank baseline exposed a separate numerical issue. In the particle-free, diffusion-off, Δt=0.5 run the launch and first update agree with one rank to roundoff. At step 2 the plane-averaged native Ampère residual reaches 8.86e−4 of the unit jump, while Faraday closes to 2.78e−16. The maximum field discrepancy over the run is 4.43% of the jump. Four-rank h=1/2 front runs agree with the independent field evolution within 1.5e−13. The failing coarse layout uses 16×2×2 cells per block and the fine layout uses 32×4×4. The responsible field exchange or assembly operation remains unresolved. The coarse four-rank result cannot isolate a diffusion effect. The next discriminating measurement is the owner and periodic-image B and E actually read by the second Ampère assembly on the same geometry. The production defaults and nightly field-solver gates retain their prior configuration.

The early wave pilot used the shared initializer's smaller particle weight and was excluded from qualification. The final fixture checks the represented density that the deposit reads. The final scorer ran on the preserved binary fields after correcting aggregate JSON serialization. Nine focused reference and fault-control unit tests passed. [Build manifests, pilot disposition and logs](../../../test_output/gc_pic/fo-transport.vD5tyxyb/README.md)

## Periodic full-orbit Ampère correction and limited magnetic reconstruction, 5 December 2026

**Native transport correction verified on the two periodic meshes.** On four ranks with 16×2×2 cells per block, the second vacuum step sampled E from a different corner object than the one the field exchange updated. After step one the maximum stale E was 0.178354 of the unit jump and the largest affected assembled RHS changed by 0.00531735. All magnetic samples matched their owner exactly. Publishing both electric levels more widely left the error unchanged. Using the adjacent block's lower corner for the cached periodic electric RHS restored exact owner agreement and reduced the step-two profile error from 8.6761×10⁻⁴ to 3.33×10⁻¹⁶. The correction reuses existing MPI data and applies to the curl-curl and mass-times-E RHS. [Pre-fix audit](../../../test_output/gc_pic/fo-reconstruction.KSicIlf1/before4/two-step.json) · [Publication-only control](../../../test_output/gc_pic/fo-reconstruction.KSicIlf1/fixed4/two-step.json) · [Corrected audit](../../../test_output/gc_pic/fo-reconstruction.KSicIlf1/alias4/two-step.json)

**Magnetic diffusion remains experimental.** All 48 front/wave runs exited normally. Lagged minmod at a/c=1/8 scored 7 FAIL and 1 SKIPPED among eight pairs on each of one and four ranks. All three resolvable fronts missed the twofold overshoot reduction. The doubly refined native front rang below the declared 0.1% floor. All four waves met the 2% fundamental damping bound but exceeded the 0.4% single-mode purity limit. At the coarse/base point, a signed harmonic m=−3 reached 1.28% of the launched electric amplitude. The linked wave profiles including harmonics matched the independent nonlinear oracle within 2.25×10⁻⁹. All sixteen minmod-pair swapped-history controls succeeded across the two layouts. The four-rank constant-midpoint replay scored 2 PASS, 5 FAIL and 1 SKIPPED, matching the prior one-rank decisions. All 86 local Python oracle tests passed. These campaigns exercise periodic NORM, full-orbit laboratory-current ECSIM. The full nightly suite and planetary-boundary qualification were outside this run. [Campaign evidence](../../../test_output/gc_pic/fo-reconstruction.KSicIlf1/README.md) · [Library proposal and MC forecast](../ecsim/MAGNETIC_RECONSTRUCTION_DESIGN.md)

## Reconstruction library adoption and selective midpoint trial, 5 December 2026

The scalar reconstruction library, typed and runtime-file selection, and per-step limiter diagnostics are implemented. The two-step native periodic MPI regression passed on the rebuilt one- and four-rank binaries. Every electric and magnetic sample agreed exactly with its canonical owner. The four-rank step-two profile error was 3.33×10⁻¹⁶. All 48 linked regression runs reproduced the previous plane histories byte for byte and the same signed work traces. Minmod retained 7 FAIL and 1 SKIPPED pairs per layout; four-rank constant midpoint retained 2 PASS, 5 FAIL and 1 SKIPPED. API and file selection produced identical fields on the coarse four-rank front. The unqualified MC deck was rejected before stepping. The standalone C++ kernel/parser checks and all 89 Python oracle tests passed. [Regression results](../../../test_output/gc_pic/fo-selective.ZcGJRsNw/regression-summary.json) · [Four-rank MPI audit](../../../test_output/gc_pic/fo-selective.ZcGJRsNw/mpi4/two-step.json)

The independent, jointly solved selective midpoint prototype passed all twelve numerical controls and all four wave criteria. The coarse/base wave lost 0.0464% of fundamental amplitude per period; the coarse/base compressive front rang by 5.229%, above its 3.161% bound. The other two resolvable fronts also failed. The remaining front lacked baseline signal; the four rotational-front runs were diagnostic. The candidate remains offline and application qualification remains open. [Frozen trial and interpretation](../ecsim/MAGNETIC_RECONSTRUCTION_DESIGN.md#frozen-first-selective-midpoint-trial) · [Full physical and numerical metrics](../../../test_output/gc_pic/fo-selective.ZcGJRsNw/selective-final.json)

## Priority 3 constrained full-orbit Gauss solve, 5 December 2026

The local periodic solve and displacement package passed **44 linked cases
and 22 one-rank/four-rank comparisons**, with zero failures, errors or skips
in the final sweep. Each of 11 cases used both electron and ion correction.
Two standalone MPI kernel runs passed and the scorer rejected all four planted
faults. The solver computes a minimum charge-weighted displacement from the
actual centre-CIC differential. On the 8³ mesh the maximum error against a
dense rank-revealing reference was 2.34e−15 cell; the largest discrepancy in
the independently re-deposited density was 6.67e−16 in NORM units.
[Test contract](../../../test/srcGCUniformOscillation/FO_GAUSS_PROJECTION.md) · [Run manifests, raw records, early scorer failures and final results](../../../test_output/gc_pic/fo-gauss-solve.zg2Gr1GC/README.md)

With a requested 50% reduction, the uncapped axial and three-direction
checkerboard cases retained 50.0000% and 49.9999% of their seeded residuals.
In the strong axial case the 1/64-cell cap allowed only a 2.64% reduction.
On disconnected support 65.66% of the requested density-change norm was
unreachable despite zero mean. The correction refused the move on every
rank. A separate case crossed 256 centre-shape knots inside the owning bins;
the actual fresh deposit supplied its nonlinear response. An attempted
change of particle bin was refused atomically. The bounded face/body solve,
particle transfer and paired corrected/uncorrected physical transport still
require implementation or qualification. The broader Priority 3 remains
open. [Settings and scope](../ecsim/SETTINGS.md#constrained-gauss-correction-on-a-small-periodic-full-orbit-mesh)

## Bounded full-orbit charge correction and sphere controls

Priority 3 now includes the nonlinear endpoint transaction, physical particle
routing, charge retention at an insulating sphere and the standalone
completed-step restart. These capabilities are experimental. The independent
periodic projection passed 44 original cases and 22 MPI comparisons. The
endpoint transaction passed 48 cases and 24 MPI comparisons. Eight injected
line-search controls and four independent scorer faults passed. The bounded
and periodic relocation campaign passed 24 controls; both charge signs,
different block weights and real transfers between owners were exercised.
The calibrated admission campaign passed 22 controls. One first-layer
perturbation had relative unsupported density below 0.2% and absolute
unsupported norm $8.76\times10^{-6}$; changing only the prescribed layer
budget from $10^{-3}$ to $10^{-6}$ changed acceptance to refusal. [Transaction and fault outputs](../../../test_output/gc_pic/fo-gauss-transaction.b3w9brXS/README.md) · [Relocation](../../../test_output/gc_pic/fo-gauss-relocation.fFCQGV7r/summary.json) · [Calibrated budgets](../../../test_output/gc_pic/fo-gauss-admission.o2SYqmva/final/results.json)

Standalone restart passed eight evolution comparisons, ten fault controls,
and two MPI layout checks. The bounded owner electric-field exchange
preserved five impacts on both layouts; the legacy four-rank path produced
four. Coupled codec controls passed. A linked coupled-driver test is SKIPPED
pending an installed component and a matching checkpoint. [Restart evidence](../../../test_output/gc_pic/fo-gauss-restart.c0vq7G8j/README.md)

On the 128-event periodic pilot, the coarse uniform electron-corrected run
reduced the final $\|R_\gamma\|$ from 0.0128560 to 0.00051633. The coarser
taper also admitted all 128 attempts. On the fine 16³ taper, the strict
$10^{-10}$ compatibility gate refused all 128 attempts. The unreachable
fraction ranged from 0.000529 to 0.505. The final corrected and uncorrected
residuals were identical, 0.0504133. Efficacy for the refined taper is
**SKIPPED** for insufficient exposure. The separate calibrated-limit
manufactured controls exercise the approved 5% ceiling. An independently
budgeted held-out transport or collection comparison remains open. [Grid/time cases and preserved failures](../../../test_output/gc_pic/fo-gauss-transaction.b3w9brXS/README.md)

The retained-charge, correction and closed-volume suite passed 44 numerical
controls, including both signs, one/four ranks, and an odd-step restart.
The field/current ledger closed within $1.41\times10^{-7}$ of a marker
charge. The coarse final electric flux still differed from the measured
enclosed charge by 5.42–5.45%, and the fine test had up to 9.38% transient
discrepancy. The corner-current versus centre-charge shape calculation
reproduces the sign and magnitude of the coarse discrepancy. Near-wall
field, temperature, and collection accuracy remain unqualified. [Field and charge evidence](../../../test_output/gc_pic/fo-body-charge.eFZjEVhU/README.md)

The bounded full-orbit application now selects `absorb` or `ambipolar`
particle collection at the registered sphere through its runtime input. On
one and four ranks the same eight incident markers produced eight absorptions
in the first policy and four absorptions/four reflections in the second.
The test included simultaneous cross-rank arrivals and different block
weights. All twelve linked policy/restart launches and all 24 material,
input and dispatch checks passed on the final binary. The independently
tested mover preserved represented charge through two consecutive
unequal-weight block crossings. At four ranks 20 reflected endpoints and
five subsequent ordinary unequal-weight transitions crossed ranks. These
checks establish the implemented decisions and conserved quantities. The
physical collection law remains an application choice. [Settings](../ecsim/SETTINGS.md#spherical-particle-collection-in-full-orbit-ecsim) · [Policy campaign](../../../test_output/gc_pic/fo-sphere-policies.YbQ7i85T/README.md)

The boundary documentation replay compiled the first-contact kernel from
source and passed all nine geometry cases. The new README commands used
the archived bounded executable and explicit input files. Both MPI layouts
collected five positive and three negative markers under absorption. Under
ambipolar collection each collected three positive and one negative marker
and reflected four. All four runs reported zero maximum fixture error.
[Geometry results](../../../test_output/gc_pic/sphere-bc-documentation.iVjrjFm4/contact/amps-core-tests.json) · [MPI run logs](../../../test_output/gc_pic/sphere-bc-documentation.iVjrjFm4/tmp.1ktOIC0E8x) · [Reproduction commands](../../../test/srcGCUniformOscillation/README.md#bounded-sphere-and-charge-correction-runs)

## Fixed-trajectory charge crossing in full-orbit ECSIM

With prescribed zero fields and no sphere, 16 linked runs, eight comparisons
between one and four ranks and three scorer fault controls passed. All 2,096
sampled production records agreed with the analytic orbit, direct-centre
charge and corner current to the precision recorded. The integrated
two-push charge defect reached the following fractions of one marker charge
during an outward transit and returned to zero at completion.

| Cell width | Timestep | Peak cumulative defect | Peak contribution from time sampling alone |
|---:|---:|---:|---:|
| 1 | 1/8 | 11.71875% | 0.01526% |
| 1 | 1/16 | 12.109375% | 0.00305% |
| 1/2 | 1/8 | 10.9375% | 0.06104% |
| 1/2 | 1/16 | 11.71875% | 0.01221% |

At each step the flux obtained by clipping the trajectory to the support
of the direct-centre charge derivative cancelled the measured enclosed
charge change. The production current samples a triangular corner hat.
This difference in spatial profiles suffices to produce the transient in
the prescribed single-marker experiment. Coupling a revised current to the
implicit solve and preserving its particle-work relation would require a
separate design. Application tolerances for surface flux remain open.
[Test contract](../../../test/srcGCUniformOscillation/FO_FIXED_TRANSPORT.md) · [Linked results and per-step ledgers](../../../test_output/gc_pic/fo-fixed-transport.xR0jVSPs/final/summary.json)

### Full-orbit bounded per-cell continuity diagnostic

Development verification passed on the bounded NORM full-orbit build at source revision `6bb8f16` plus the working-tree diagnostic. The campaign had 62 linked launches on one and four MPI ranks, with 2,264 complete two-push windows in the 56 recording-on cases. The other six runs checked observer passivity. All 116 checks passed, including 28 layout comparisons, six byte comparisons, 12 replays against the earlier sphere cube, seven fault detections and the rational shape/divergence control. The earlier probe used the cut-cell particle volume in its observer. The final recorder uses the full Cartesian volume used by ECSIM, including at the sphere.

The maximum trajectory imbalance per cell was $6.25\times10^{-17}|q|$ over the two-push windows. The largest unexplained part of the bounded Ampère balance was $1.40\times10^{-14}|q|$. On the base positive-ion collection case the native current and centre charge differed by up to $0.02191|q|$ in one window, and the maximum time-integrated defect in a single cell was $0.19825|q|$. The maximum integrated discrepancy in the prescribed axial cube reproduced the prior $0.109375$ to $0.12109375$ range. These are single-marker charge units on deterministic numerical cases. The many-particle transport, correction efficacy and physical surface-flux qualification remain open. [Test specification](../../../test/srcGCUniformOscillation/FO_CELL_CONTINUITY.md) · [Campaign report](../../../test_output/gc_pic/fo-cell-continuity.oaScZ4T9/README.md) · [Scored results](../../../test_output/gc_pic/fo-cell-continuity.oaScZ4T9/final/summary.json)

### 6 December 2026 · Full-orbit compatible-current development

On base `6bb8f16`, the passive direct-centre face deposit passed its bounded one-/four-rank campaign (62 launches, 2,264 two-push windows). Maximum single-push imbalance was 1.74e−16 marker charges. Twelve linked prescribed periodic paths confirmed zero far-trail signal for the axial control, 0.0987254 marker charges on the oblique trail, and a repeated signed per-cell defect on three gyro-orbits. The bounded current-space evaluation passed 56 cases and 28 matched MPI comparisons. These are measurements of AMPS's native current and the available degrees of freedom. [Bounded face campaign](../../../test_output/gc_pic/fo-face-transport.xwcc_5hi/README.md) · [Orbit results](../../../test_output/gc_pic/fo-face-orbits.ryNLXaD7/orbit-score.json) · [Current-space results](../../../test_output/gc_pic/fo-current-space-final.20261206T0743Z/summary.json)

In four base-resolution calibration sphere pairs at t=6, the field-only projection made retained charge less negative by 0.00562–0.00757 in NORM charge units. The same-seed change was +0.00537 with the timestep halved. The read-only multi-marker replay passed 24 pilot/short MPI traces (760 complete windows). The standalone periodic S1 midpoint reference passed ten controls and failed the two sparsely loaded thermal-wave accuracy arms. At 32 spatial sites per cell the thermal field-history errors were 1.40% and 1.63% on the two timesteps, within the 2% bound. The 3D bounded current remains conditional on independent physical and numerical evidence. [Field intervention and refinement guide](../../../test/srcGCUniformOscillation/FO_FACE_ORBITS_AND_CLOUD.md) · [Many-marker replay](../../../test_output/gc_pic/fo-face-transport.xwcc_5hi/cloud-summary.json) · [Midpoint suite](../../../test_output/gc_pic/fo-s1-midpoint.iyog9nTm/README.md)

The seed-101 spatial pair at fixed timestep and particle loading gave a signed retained-charge change of +0.00488281 at h=1/4, compared with +0.00561523 at h=1/2. The native retained charge itself shifted by +0.01123047 on this grid refinement. On the final vector recorder, the actual assembled nodal current agreed with the midpoint particle reconstruction to 3.91e−18 over all 48 pushes, including one/four-rank repeats. The 832-step off-axis sparse companion shows cancellation between the two species in prescribed fields and a distinct self-consistent response. It uses one seed and one site per tile. The frozen matrix keeps the 12 physical decision seeds separate. [Run receipts and evidence](../../../test_output/gc_pic/fo-face-orbits.ryNLXaD7/README.md) · [Cluster matrix](../../../test/srcGCUniformOscillation/FO_CHARGE_CAMPAIGN.md)

### 6 December 2026 · Optional 3D full-orbit S1 solver

**Owner decision, 7 December 2026 · PAUSED.** Revisit the optional S1 solver after native full-orbit ECSIM improvements and application testing on both the Moon and Enceladus. S1 has standalone operators and references. The bounded runs below used native ECSIM with and without a diagnostic field projection. The fresh-seed screen was inconclusive, the formal gate is SKIPPED, and seeds 1001–1012 remain unopened. The archived proposal, subsequent independent review, sources, raw campaigns and restart instructions are collected in the [S1 handoff](../../../S1/handoff.md).

**Planned for review.** Native ECSIM remains the default. The proposal specifies a separate implicit midpoint advance, an exact three-component current fixture, periodic charge/work and wave tests, MPI and restart checks, and a bounded insulating-sphere comparison. The parent plan's held-out field-projection decision precedes linked 3D development. The current evidence is the standalone 1D3V prototype and the native bounded pilots above. The linked 3D S1 solver and sphere comparisons have yet to run. [Optional 3D solver test proposal](../ecsim/FULL_ORBIT_S1_3D_TEST_PROPOSAL.md)

**First review replay.** The standalone Picard reference now refuses an overlong trial before chord integration. The complete replay had 11 PASS, 2 FAIL and 0 ERROR. Each of the 12 previous cases reproduced its archived metrics and status, including the 2- and 16-site thermal accuracy misses. The new regression refused a 150.24-cell trial on iteration four with a 16-cell work budget and completed an allowed nine-cell winding. The revised 3D plan specifies Newton–Krylov qualification at $\omega_{pe}\Delta t=1,3,10$, discrete 1D trajectory comparisons, two oblique wave orientations, pre-change native replay and a radial sphere reference. Linked high-coupling and bounded accuracy remain open. [Evidence and reproduction](../../../test_output/gc_pic/fo-s1-3d-review-response.ZC12CmaR/README.md)

**6 December 2026, numerical decision in progress.** On the native full-orbit builds identified in the local receipts, 51 single-rank MPI launches completed. Sixteen bounded native/projected pairs and four periodic homogeneous pairs passed their numerical checks. Across independent calibration seeds 601, 607, 613 and 619, the field projection increased the signed charge retained by the sphere at both timesteps. The mean increase at time 6 was 0.006226 at Δt=1/8 and 0.005737 at Δt=1/16 in extensive NORM charge. The cellwise replay separated the shortened impact drift from the remaining deposition defect. On the eight native sphere traces, the ratio of the exterior RMS contact contribution to the total visible-defect RMS ranged from 0.088% to 0.259%. A separate high-precision 4³ coupled midpoint reference closed both Maxwell equations, continuity and work to 4.32e−77 or better. Analytic discrete cold references cover eight steps at ωpeΔt=1, 3 and 10. Twenty-five campaign controls passed. The paired mesh and particle-count uncertainty study precedes the 12 held-out votes. Their decision and the linked optional solver remain SKIPPED. [Results and transfer packet](../../../test_output/gc_pic/fo-s1-stage0.WmbqTmR1/README.md) · [Test cards and commands](../../../test/srcGCUniformOscillation/FO_S1_STAGE0.md)

**6 December 2026, independent mesh refinement for calibration seed 601.** At fixed Δt=1/8 and physical time 6, the field-projection change in retained sphere charge was +0.00927734 on 16³ and +0.00585938 on 32³. The direction persisted and the magnitude decreased by 36.84%. Refinement alone changed the native charge by +0.02319336. On identical exterior half-unit bins the cumulative field-visible native deposition defect fell by 23.91%, to 0.00127378 RMS in NORM charge density. The impact-truncation contribution in those fine-grid exterior bins was at round-off. Four full-trace single-rank jobs and eight numerical checks completed successfully. All twelve held-out seeds remain reserved pending the independent calibration envelope. [Run report and commands](../../../test_output/gc_pic/fo-s1-grid601.VKGs5iCG/README.md) · [Verified three-level comparison](../../../test_output/gc_pic/fo-s1-grid601.VKGs5iCG/result.json)

**6 December 2026, four-seed spatial calibration completed.** Twelve new local full-orbit runs for seeds 607, 613 and 619 reached t=6. All 24 numerical checks passed. Including the earlier seed 601, the signed change in retained sphere charge produced by the field projection was positive for all four loadings on 16³ at both timesteps. On 32³ at the original timestep, it was positive for seeds 601 and 613 and negative for 607 and 619. The mean fell from +0.00622559 to +0.00109863 in NORM charge. The cumulative field-visible deposition defect decreased by 23.9–28.9% in the same exterior bins across all four seeds. Truncating trajectories at impact contributed only round-off to that fine-grid exterior measurement. These loadings establish mesh sensitivity and leave the sign of the collection response unresolved across loadings. The fixed-density particle-count comparison at 4, 16 and 64 sites per half-unit tile is the next calibration step. All 12 held-out seeds remain reserved. [Run report](../../../test_output/gc_pic/fo-s1-grid-calibration.Xd00p1us/README.md) · [Four-seed results and provenance](../../../test_output/gc_pic/fo-s1-grid-calibration.Xd00p1us/result.json)

**6 December 2026, fixed-density particle-count calibration completed.** All 32 new single-rank runs and 64 numerical checks passed for the 4- and 64-site loadings. On the 16³ mesh, all four seeds gave positive projected-minus-native sphere charge at every tested loading. The four-seed mean was +0.006348, +0.006226 and +0.005768 for 4, 16 and 64 sites per half-unit tile. From 16 to 64 sites the sample standard deviation fell from 0.003130 to 0.000578, while the largest individual shift was 0.003418. Mean exterior field-visible deposition RMS decreased from 0.002837 to 0.001334 across the full count range. The 32³ mesh has been tested at 16 sites and yielded mixed signs. A matched four-seed 32³ run at 64 sites would test that remaining dependence. The held-out numerical decision and linked 3D S1 qualification remain pending. [Full report and commands](../../../test_output/gc_pic/fo-s1-particle-count.0P7viVNH/README.md) · [Results and input identities](../../../test_output/gc_pic/fo-s1-particle-count.0P7viVNH/result.json)

**6 December 2026, 32³/64-site joint calibration completed.** All 16 new local MPI runs and 32 numerical checks passed. At fixed timestep and density, raising the fine-grid loading from 16 to 64 sites per half-unit tile changed the two previously negative sphere-charge responses (607 and 619) to positive. At 64 sites all four fine-grid responses were positive, with mean +0.00312805 and sample SD 0.00114336 in extensive Gaussian NORM charge. The corresponding 16³ mean was +0.00576782. Every 64-site seed had a smaller response on the fine grid, giving a mean reduction of 45.8%. The mean fine-grid exterior deposition-defect RMS fell from 0.00126252 to 0.00079273 when the particle count increased. Each mesh pair used identical physical marker rows. These are calibration results for the native-field projection. The formal twelve-seed decision and linked 3D S1 qualification remain pending. [Run report](../../../test_output/gc_pic/fo-s1-fine64.1YoMqElZ/README.md) · [Measurements and run identities](../../../test_output/gc_pic/fo-s1-fine64.1YoMqElZ/result.json)

**6 December 2026, independent periodic S1-01 path verification.** The binary64 chord quadrature passed all 288 combinations of path, axis ordering, charge sign and mesh spacing, plus the hand-calculated example and three fault controls. The maximum error in an integrated current component was 2.96e−16 in unit-charge/cell-width normalization. Cellwise continuity closed to 1.53e−16 in unit charge and normalized electric work to 2.59e−16. Adding a uniform corner current left continuity at 1.39e−17 but produced a normalized work discrepancy of 0.344. The independent 4³ S1-02 reference replay reproduced all archived state and residual values, including the magnetic-knot fault. These checks cover standalone operators. Linked S1-01 and the coupled 3D step still await the parent numerical decision. [Test contract](../../../test/srcGCUniformOscillation/FO_S1_STAGE0.md#s1-01-independent-periodic-prescribed-path-check) · [All path measurements](../../../test_output/gc_pic/fo-s1-fine64-halftime.0T1BH1We/s1-paths-final.json)

**6 December 2026, fine-grid timestep calibration completed.** At 32³ and 64 sites per half-unit tile, all 16 single-rank runs reached t=6 with Δt=1/16. All 32 numerical checks passed. The projection left the insulating sphere less negative for all four calibration seeds at both timesteps. The mean projected-minus-native charge changed by +0.49%, from +0.00312805 to +0.00314331 in extensive Gaussian NORM. Signed paired shifts were +0.00054932, +0.00012207, −0.00018311 and −0.00042725 (seeds 601, 607, 613 and 619). The individual relative changes ranged from 3.8% to 20.9%. The mean native exterior charge-defect RMS increased from 0.000792728 to 0.000795396, about 0.34%. These timestep effects contribute to the single-realization uncertainty budget. The 12 reserved seeds and linked 3D S1 qualification remain pending. The initial sandbox MPI attempt stopped in startup and is archived separately. [Results and replay](../../../test_output/gc_pic/fo-s1-fine64-halftime.0T1BH1We/README.md) · [Run identities](../../../test_output/gc_pic/fo-s1-fine64-halftime.0T1BH1We/run_manifest.json)

**6 December 2026, standalone S1 magnetic path verification.** The centre-field gather integrates trilinear B on each smooth part of an unwrapped chord. All 156 combinations of path, axis ordering and mesh spacing, two analytic examples and four planted faults passed. The largest component discrepancy against the independent 75-decimal integrals was 2.22e−16 Gaussian NORM for the two varying fields. A transverse ridge has analytic path mean 7/8; omitting its interior centre knot changed the mean by 0.01934. All 292 existing electric, charge and work checks reproduced their archived numerical values. This completes a standalone interpolation check for the magnetic force in the proposed midpoint mover. The coupled 3D mover has separate prerequisites. [Magnetic test card](../../../test/srcGCUniformOscillation/FO_S1_STAGE0.md#s1-01-magnetic-gather-on-prescribed-periodic-chords) · [Per-component results](../../../test_output/gc_pic/fo-s1-grid16-halftime.l3x7Opic/magnetic-final.json)

**6 December 2026, fine-mesh/half-timestep comparison at the decision loading.** The last four calibration rows completed the two-mesh, two-timestep experiment at 16 sites per half-unit tile. All 16 single-rank native ECSIM runs reached t=6 and all 32 charge/current/work, contact and empty-spectrum checks passed. In net marker-charge units (1/4096 in Gaussian NORM), the projected-minus-native response on 32³ went from (+24, −2, +11, −15) at Δt=1/8 to (+20, +1, +10, −10) at Δt=1/16 for seeds 601, 607, 613 and 619. Both coarse-mesh timesteps gave four positive responses. The mean native fine-mesh exterior deposition-defect RMS changed from 0.00126252 to 0.00126882 (+0.50%). On the fine mesh the charge response still depends on the sampled particles, and the smallest positive result corresponds to one net marker. The per-seed comparisons enter the independent uncertainty budget. The twelve held-out runs remain reserved. [Run report and replay](../../../test_output/gc_pic/fo-s1-grid16-halftime.l3x7Opic/README.md) · [Run identities](../../../test_output/gc_pic/fo-s1-grid16-halftime.l3x7Opic/run_manifest.json)


**6 December 2026, linked periodic Maxwell prerequisites for S1.** All 26 checks passed on the 16³ uniform periodic NORM mesh. The experiment called the production Ampère RHS, Faraday update and electric divergence, and the application's centre-to-corner magnetic divergence observer. Owner arrays on one and four MPI ranks agreed exactly for five prescribed modes and for a field with power in every Fourier bin. The largest curl error was 7.05e−15. The largest divergence-of-curl residual was 4.45e−15, and the volume-normalized difference between the two curl work integrals was at most 1.67e−16. Withholding the magnetic or electric exchange produced errors of 0.850 and 0.680, respectively. This supports using these operators for a periodic S1 step. A bounded stencil, a material surface and a coupled S1 particle advance have separate gates. [Test specification](../../../test/srcGCUniformOscillation/FO_S1_MAXWELL.md) · [Run results and reproduction commands](../../../test_output/gc_pic/fo-s1-maxwell.4nSHm4xb/README.md)

**6 December 2026, bounded sphere GMRES tolerance study.** All 32 one-rank production full-orbit runs reached NORM time 6 on the 32³ mesh with 16 sites per half-unit tile. All 16 existing charge/current/work comparisons and all eight solver-sensitivity comparisons passed. Each default replay matched the archived physical data byte for byte. Tightening the requested native GMRES tolerance from 5e−13 to 5e−14 reduced the median achieved relative residual from 1.265e−13 to 1.152e−14 across 1,152 solves per setting. None of the four seeds at either timestep changed a collected ion or electron ID or its impact step. The largest fractional impact-time shift was 1.73e−12 in NORM time. Seed 607 retained its −2 to +1 marker-charge change on timestep halving. The sphere result constrains solver sensitivity for these specific calibration inputs. Variation across loadings and resolution still enters the uncertainty budget for the 12 reserved seeds. The first test driver rejected the two tighter projected-arm runs during configuration. The corrected driver passed 14 controls, and both treatments in the 32-run study used that binary. [Test and scorer](../../../test/srcGCUniformOscillation/fo_s1_solver_tolerance.md) · [Results, inputs and build history](../../../test_output/gc_pic/fo-s1-solve-tolerance.al1Ge97v/qualified/README.md)

**6 December 2026, sphere impact attribution and uncertainty audit.** Two local analyses checked the native-versus-projected collection response through time 6. Seven exact replays recovered the missing intermediate positions; all 4,780 historical binary files and 12,820 physical log records matched byte for byte. Across four seeds at both timesteps, refining 16³ to 32³ reduced the response by 11–31 decision-weight units (one unit = 1/4096 NORM charge). Each signed difference involved 196–214 distinct markers, predominantly electrons, and was already negative at times 5.5 and 5.875. On the fine mesh the change from 16 to 64 sites per tile ranged from −13.25 to +26.25 units at Δt=1/8. The sphere and bounded empty box had almost equal mean exterior Gauss RMS at that setting, 0.00125532 and 0.00125688 in charge-density units. These finite differences and control measurements do not establish an uncertainty bound for a new loading. The held-out decision remains SKIPPED. The recommended spatial check is a timed 64³ pair followed by a third-mesh comparison on the same four calibration loadings. [Joint evidence and reproduction](../../../test_output/gc_pic/fo-s1-calibration-audit.rAiUhpwX/README.md) · [Per-marker results](../../../test_output/gc_pic/fo-s1-impact-attribution.YkcZ1kE8/final/report.md) · [Uncertainty audit](../../../test/srcGCUniformOscillation/FO_S1_UNCERTAINTY_AUDIT.md)
**6 December 2026, third spatial mesh for bounded charge collection.** The three-push, 64³ local benchmark passed both paired charge/current/work tests and all four contact-accounting tests. Seed 601 uses the same 30,248 markers on all three grids. All 12 native field solves met their relative GMRES target of 5e−13. The separate bounded electric-field projection took 7,604–7,636 CGLS iterations per push. Peak memory was 16.74–16.98 GiB per rank. The four-run 32³ replay matched 120 binary fields and particle files and 326 physical log records byte for byte. All 16 full-length runs on the four seeds subsequently reached time 6. All 32 paired, contact and spectrum checks passed, and all 768 native Maxwell solves met the original 5e−13 residual target. The four 64³ projected-minus-native sphere charges were −16, −9, −21 and −20 in units of 1/4096 extensive NORM charge. The corresponding 32³ results were +24, −2, +11 and −15. The four-seed mean fell by 21 units on each mesh halving. The finer mesh change involved 319–337 distinct impact IDs per seed. Further assessment of mesh and particle-loading sensitivity is required before the held-out decision. The full-length campaign consumed 15.67 rank-hours and at most 17.82 GiB per rank. [Campaign, inputs and replay](../../../test_output/gc_pic/fo-s1-mesh64.iQRuiN8Q/README.md) · [Endpoint comparison and independent checks](../../../test_output/gc_pic/fo-s1-mesh64.iQRuiN8Q/endpoint.md)


**6 December 2026, dense 64³ calibration.** All 16 local runs reached time 6. All 32 field, contact and spectrum checks passed, and all 768 Maxwell solves met the relative residual target of 5×10⁻¹³. At 64³ the projected-minus-native charge retained by the sphere changed sign for all four calibration seeds when loading increased from 16 to 64 sites per physical half-unit tile. In common charge units of 1/4096, the mean changed from −16.5 to +9.8125. The mean 32³-to-64³ shift was −21 at 16 sites and −3 at 64 sites, with both signs present among the individual dense shifts. Mesh and particle-loading convergence and a single-realization uncertainty bound remain open. The 12 reserved seeds remain available. The runs used 21.21 rank-hours and peaked at 17.82 GiB per rank. [Four-seed comparison and numerical checks](../../../test_output/gc_pic/fo-s1-mesh64-sites64.d54eBLxq/endpoint.md)

**6 December 2026, independent S1 calibration.** The archive audit verified all three meshes at both physical particle counts and closed the paired mesh/loading contrasts for the four sizing seeds. The next batch uses 19 disjoint seeds at each of the three existing decision settings. It measures the spread of one paired realization through time 6 with the existing native/projected sphere and matched empty-box checks. The campaign card sizes the sample using a 95% marginal target for the measured refinement contrast under exchangeability. The formal gate retains its uncertainty requirements and all 12 reserved seeds. All 228 simulations completed on the retry and all 456 numerical checks passed. An independent signed-impact sum reproduced all 57 paired charges. At the base resolution the response was positive for 19 of 19 seeds, and the mean was +22.74 common charge units (1/4096 in Gaussian NORM per unit). On 32³ the response was positive for 18 of 19, and the mean was +11.74. Halving the timestep on 16³ gave a mean of +21.47, with 19 positive responses. The maximum absolute mesh or timestep shift was 26 common charge units. Only one fine-grid response exceeded this observed scale in magnitude. The run used 3.59 rank-hours with peak RSS of 2.13 GiB per rank. The archived driver configures the original 5e−13 target and does not publish per-solve norms. The first startup attempt was blocked by sandbox MPI sockets. [Results and provenance](../../../test_output/gc_pic/fo-s1-independent-calibration.Bkxv3FKp/results.md)

**7 December 2026, S1 exploratory decision-size screen.** The user chose fresh seeds 2801–2812 to preserve the formal decision cases. All 144 local AMPS runs and 288 numerical checks passed. Independent signed impact sums matched all 36 sphere responses. At the 16³ baseline and half timestep, 12 of 12 responses were positive. On 32³, nine were positive and three negative. The 32³ mean was +7.83 units versus +21.33 on 16³, where each unit is 1/4096 extensive NORM charge. The largest absolute mesh and timestep shifts were 51 and 5 units. The directional screen was inconclusive against the predeclared 11-of-12 rule. The conditional calibration and formal held-out decision remain pending. [Results and provenance](../../../test_output/gc_pic/fo-s1-prescreen.32oEwhUV/results.md)

**7 December 2026, S1 sphere impact attribution.** The offline local analysis verified all 72 saved sphere traces on the 12 exploratory seeds and reproduced all 36 signed charge responses and all 24 paired refinement shifts. Eight geometry and attribution unit tests passed. Fine-grid seed 2803 was already reversed at time 5.5. Earlier non-grazing events with the matched survivor remaining farther than R/64 from the surface contributed −24 of its −25 charge-unit mesh shift. A stricter R/16 cutoff retained a −8-unit subtotal. Seeds 2802 and 2807 had more time-window or clearance dependence. No new AMPS launch was required, and the formal decision remains pending. [Per-seed contact and clearance analysis](../../../test_output/gc_pic/fo-s1-screen-impact.mEq3uKTI/README.md)

### Periodic edge/face and composite-nodal ECSIM · 9 December 2026

The experimental scalar NORM field solvers now share reusable cochain
and nodal operators across the bounded fixture, periodic crossing driver
and optional fast-wave build. Periodic assembly uses physical leaf
owners and the congruent-image mesh check. The ordinary native path is
the default. The initial refined-periodic transport replay found a stale
leaf list following the explicit splits. Refreshing that list before
weight initialization allowed all 96 driven comparison cases to pass.

The bounded regression, all 16 periodic vacuum cases, all six periodic
fault controls and the unequal-weight patch checks passed. The native
fast-wave Table target passed its three comparison files and reproduced
all six sampled files byte for byte. On the fast-wave mesh the linked
native and composite-nodal vacuum and magnetic Ampère rows agreed
exactly on one and four ranks. With identical old B, the initial current
and two particle-response actions agreed within 1.67e-16. The affine
magnetic variant passed four linked seam and patch cases. Both optional
fast-wave advances completed 60 steps on four ranks with 783,360 markers
and passed the residual and work checks. The final runs held their MPI
ownership fixed through all sampling breaks. The native periodic,
nonuniform periodic and bounded constant-field Table targets also passed. The final sampled first-mode
magnetic amplitude differed from native by +12.42% for edge/face and
−0.11% for composite nodal. The application record and the remaining
verification scope are in
[the campaign](../../../test_output/gc_pic/periodic-ecsim.d5Fp9aWu/README.md).
[Algorithms and numerics](../ecsim/README.md#native-edgeface-and-composite-nodal-field-advances)

### Native bounded fixed-AMR guard and wind replay · 12 December 2026

The native standalone full-orbit guard rejects mixed leaf contacts on
one, two and four ranks before legacy deposition or matrix assembly.
Eight linked checks passed, including both equal-level build controls
and three injected MPI moment route faults. Composite nodal passed the cold and
both signed-current controls on the four-rank fixed patch.

Four-rank 50-step replays gave mixed-case inflow magnetic RMS values of
1.1550 and 0.3626 nT with original and independent fine-weight loading
for composite nodal. The external results were 1.1382 and 0.3403 nT.
On the uniform fine control, native bounded relative, composite nodal
and the external solve gave 0.3609, 0.3721 and 0.3702 nT. The matched
native mixed arms remain SKIPPED. A separate uniform laboratory test
found the native walls already hold E fixed. A matched magnetic gather
recovers about 99% of the wind-speed gap. Matching the Faraday update
on the outermost physical cells in the private control reduces the
first-step wall B difference from 0.348 nT to `5.20e-11 nT` and
brings both species' final speeds within `6e-8 km/s` of composite nodal.

A distributed filter prototype passed six MPI replays and detected both
planted faults. The production schedules, formal common-state bounds
and periodic N/A evidence are still open. The native constrained mode
remains an architecture decision. [Evidence and reproduction](../../../test_output/gc_pic/native-amr-closure.7dHMDrH0/REPORT.md)

### Experimental native constrained ECSIM on the fixed wind patch

The bounded full-orbit wind driver can now select native constrained
assembly. It uses one distributed electric matrix across the two
levels, shares the composite-nodal trace and particle kernels, and
keeps the native step entry and magnetic slot rotation. The default
bounded native guard still refuses unequal levels. Three startup source
controls include the co-drifting neutral case and both charge signs.

Each of the four mixed same-state cases completed 50 steps for the
two loadings and two current laws. The largest relative action
difference was 5.14e-16. The separate 50-step AMPS and FLEKS histories
finished on the same body-free fixed patch. Matching the AMPS tuple
receipts gave at most 9.77e-14 nT difference in any final magnetic
component. Inflow RMS was 1.1550 nT with original loading and 0.3626 nT
with fine weights in either AMPS path. FLEKS gave 1.1382 and 0.3403 nT
with its own sampled populations. The independent snapshot
reconstruction, periodic guard and N/A comparisons, distributed
preparation and timing, live regridding and body tests remain open.
[Configuration, results and run commands](../../../test_output/gc_pic/native-amr-implementation.RP7QPp2g/REPORT.md)
