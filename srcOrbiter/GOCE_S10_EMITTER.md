# Isolating the SPARTA inlet sampling effect at speed ratio ten

The earlier [S=10 slab replay](GOCE_COMMON_FORCE_SPEED.md#locating-the-smaller-offset)
reproduced all native force histories and reported velocity offsets in
the original SPARTA face emitter. Replacing its draws with a
Mersenne Twister changed the generator and its initialization together.
This experiment uses SPARTA's own subtractive `RanKnuth` in every arm.

## Experiment

The serial SPARTA build initializes the face emitter from two draws of
its master `RanMars`. A second draw supplies the reset that controls the
emitter stream. Reset converts its scalar to a positive integer and
advances the emitter by 100 draws. The diagnostic preserves the master
draws and that warmup. Its two initialization arms use the native
master-supplied scalar and an independently selected integer. The
separate integer spans the permitted positive range, is set through
the same native reset, and preserves the `RanKnuth` recurrence.

Cross these initialization choices with four schedules in the native
`FixEmitFace::perform_task_onepass` loop.

| Schedule | Intervention |
| --- | --- |
| Native order | Preserve the original one-pass sequence. |
| Swap tangent | Exchange the draws for the Box–Muller angle and radius. Consume exactly the same two draws. Check that the accepted X velocities, proposal counts and particle counts remain identical. |
| Pad particle | Consume one otherwise unused variate after assigning the particle's insertion time. |
| Accept first | Draw the acceptance variate before its normal proposal and consume it even for a candidate with outward velocity. Preserve the proposal support and envelope. |

The fixture is the original S=10 single-oxygen slab deck, including
its serial grid, open faces, CLL constructor, gas settings and
discrete exposure. In an isolated private SPARTA build the emitter
keeps all insertion calculations and random calls. The inlet-only
mode clears newly inserted particles from its local list immediately
before returning from the native one-pass call. This prevents mover
and wall forces after the draw sequence is complete. The only initial
conditions used here are the archived test conditions. The recorded
inlet population includes X-high velocities on steps 801–2800.

Before comparing the new runs, replay all four original slab runs and
four widely separated runs from the earlier repeat cohort. Require
byte-identical native force histories when transport is enabled.
Require exact equality of the X-high population, velocity sums and
squared sums from the older instrumented replay, both with and without
transport. These replayed decks are checks on instrument equivalence
and contribute no new seeds to the factorial.

Use 512 fresh deck seeds, with an independent reset integer allocated
to each, across all eight arms. Preserve the full 4,096-run roster and
per-run digests. The independent sampling unit is a trajectory.
The primary quantities are the signed Cartesian components of
the X-high mean velocity in m/s. Test each arm against the analytical
mean under its own flux tilt and cutoff, compare each order against
native order within its initialization arm, and compare the two
initializations at each order. The last two groups pair by deck
seed identifier. Report pointwise 95% Student intervals alongside
Holm-adjusted p-values across the 54 two-sided tests. The deterministic
zero X contrast under tangent-role swap is retained in that family.
Report the observed acceptance rate, mean velocity conditional on
acceptance of the first proposal, and successive accepted velocity
correlations descriptively.

With thermal scale \(g=\sqrt{2k_BT/m}\), inward ratio
\(s=-U_X/g > 3\), the accepted thermal normal coordinate
\(b=(U_X-v_X)/g\) has density proportional to
\((s+b)e^{-b^2}\) on \([-3,3]\). Its mean gives the expected X
coordinate. The two tangential components have the signed bulk
means. The normalization of the restricted density also predicts
the approximate acceptance fraction for the native envelope. A
difference under a diagnostic intervention identifies dependence on
the numerical setup. This inlet experiment supplies no drag
correction or spacecraft qualification.

## Reproduction

Run from the AMPS root with the local original S=10 and replay
archives and the pinned serial SPARTA source and static library.
Choose fresh output directories and use only the available core
pool. The following commands preserve the registered physical inputs
and raw auxiliary measurements.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=test_output/srcOrbiter/goce-s10-emitter-factorial-20261224
/usr/bin/python3 -B srcOrbiter/test/goce_s10_emitter.py prepare "$out"
/usr/bin/taskset -c 24-32 /usr/bin/python3 -B -u srcOrbiter/test/goce_s10_emitter.py run "$out" --workers 9
/usr/bin/python3 -B srcOrbiter/test/goce_s10_emitter_report.py "$out" "$out/analysis"
```

## Audit and effective emitter states

On December 24, 2026 the nine workers completed 4,096 inlet trials
between 13:06 and 13:14 CST. The eight full-transport calibration runs
matched the original force histories byte for byte. All eight
inlet-only calibration runs matched the same native X-high counts,
velocity sums and squared velocity sums exactly. The fresh experiment
recorded 7,054,155,691 accepted X-high insertions. The 512 new deck
seeds had no overlaps in the 29 previously archived plans checked.
[Frozen plan](../test_output/srcOrbiter/goce-s10-emitter-factorial-20261224/plan.json) ·
[Calibration readback](../test_output/srcOrbiter/goce-s10-emitter-factorial-20261224/validation.json).

The first analysis stopped at its independence audit. Every native
reset integer had remainder 127 modulo 128, consistent with
truncating a nonzero 24-bit `RanMars` value times `2³¹−1`.
Deck seeds 309583251 and 266676531 produced the reset integers
1671487103 and 671487103. The subtractive generator initializes
its table from `abs(161803398 − integer) mod 1000000000`,
which maps both integers to 509683705. All four order variants
produced byte-identical numerical tallies for the two native streams.
No starting-state alias involved the independent initialization.
The original audit failure and analysis source are retained.
[Initial audit log](../test_output/srcOrbiter/goce-s10-emitter-factorial-20261224/analysis-initial.log).

For the corrected analysis, retain all 512 rows per arm and the same
arithmetic mean in every contrast. Join the duplicated deck pair
in all arms, yielding 511 dependency groups. For a contrast with
observations \(x_i\), let the residual score of group \(g\) be
\(s_g = \sum_{i\in g}(x_i-\bar{x})\). Estimate its mean variance
as \(G\sum_g s_g^2/[(G-1)n^2]\), where \(G\) is the number of groups
and \(n\) is the number of rows. Use Student quantiles with \(G-1\)
degrees of freedom. This reduces to the usual variance of the mean
for singleton groups. Independently recalculated all 54 means and
standard errors from the published per-seed rows. A sensitivity
calculation using one of the aliased deck identifiers in every arm
gave the same Holm decisions for all 54 tests.
[Independent check](../test_output/srcOrbiter/goce-s10-emitter-factorial-20261224/analysis/independent-check.log).

## Results

The analytical X-high mean is (−5490.811423, 624.337242, 468.252932)
m/s. Each entry below is the signed measured mean minus that
component in m/s. Bold entries indicate a significant difference
under the two-sided Holm 0.05 screen.

| Initialization | Draw schedule | X | Y | Z |
| --- | --- | ---: | ---: | ---: |
| Native | Native order | **−0.0908** | **−0.1158** | **−0.0641** |
| Independent integer | Native order | **−0.0726** | **−0.1362** | **−0.0647** |
| Native | Swap tangent | **−0.0908** | **+0.1472** | **+0.1642** |
| Independent integer | Swap tangent | **−0.0726** | **+0.1468** | **+0.1567** |
| Native | Pad particle | −0.0246 | +0.0241 | **+0.0558** |
| Independent integer | Pad particle | +0.0038 | +0.0064 | **+0.0645** |
| Native | Accept first | **−0.1047** | **+0.1284** | **+0.0821** |
| Independent integer | Accept first | **−0.0897** | **+0.1390** | **+0.0751** |

All twelve comparisons between initialization choices at fixed
order have Holm-adjusted p = 1. The tangent swap changes Y and Z
by +0.2630 and +0.2283 m/s with native initialization and by
+0.2830 and +0.2214 m/s with independent initialization. It preserves
the X mean, particle count and proposal count exactly in all 1,024
pairs. This change in the tangential mean reveals a dependence
on which of the two draws fills each Box–Muller role after normal
acceptance. Padding moves X toward the analytical mean by +0.0662
and +0.0764 m/s, with adjusted p = 0.000395 and 0.000051,
respectively. The padded Z offsets remain detectable. Accept-first
reorders the normal rejection draws and changes the signs of the
Y and Z offsets from negative to positive under both initializations.

The analytical X-high proposal acceptance probability for the
native envelope is 0.294654. The original
order gives 0.294775 with native initialization and 0.294756
with independent initialization. Under an independent uniform
sequence, velocities of particles accepted on the first proposal
and on subsequent proposals have the same expected mean. For the
native order their observed X means differ by +0.141 m/s with the
native initialization and +0.165 m/s with the independent
initialization. These are descriptive conditioning diagnostics.

The intervention localizes the observed bias to draw use by the
native emitter with this generator at the tested flow. The
stopped sampling sequence and role dependence prevent attributing
the full effect to a particular raw generator lag or to the
rejection predicate alone. The alternate seed initialization test
preserves the original recurrence and integer-to-state mapping.
The spacecraft plan remains held at the original slab gate.
[Complete estimates](../test_output/srcOrbiter/goce-s10-emitter-factorial-20261224/analysis/report.json) ·
[Paired comparisons](../test_output/srcOrbiter/goce-s10-emitter-factorial-20261224/analysis/paired-contrasts.csv) ·
[Velocity offsets](../test_output/srcOrbiter/goce-s10-emitter-factorial-20261224/analysis/inlet-factorial.png).

## Changing the inlet generator at fixed input and draw schedule

The [initial-state audit](test/goce_s10_seed_audit.py) checks the
effective emitter reset of the four registered runs, four nominal
diagnostics, 128 exploratory runs, 512 unmodified repeat runs and
512 new factorial decks. It uses the registered initialization
through the emitter constructor and a zero-step SPARTA run on each
earlier deck. The eight full-transport replays provide exact checks
on the reduced initialization. Of the 1,160 decks, 1,159 have
distinct reduced states. The one duplicated pair is confined to
the new factorial. This rules out exact duplication as the cause of
the earlier four-run force result. Distinct states alone cannot
establish statistical independence.

The [second intervention](test/goce_s10_rng_control.py) isolates
generator choice while keeping the same physical inputs, reset
integer for each deck and schedule of calls. The private copy of
the pinned serial one-pass emitter uses the C++ standard library
`mt19937_64` for its uniform draws. Sample an integer uniformly
from 1 through 999,999,999 inclusive and multiply it by the same
double-precision value of 10⁻⁹ that SPARTA uses. Both generators
therefore supply values on the same open-interval grid. Seed each
with the original effective rank-zero integer and discard 100
uniforms. The two algorithms have different internal states.
The master generator, physical inputs, normal rejection envelope,
tangential transformation, count rounding and assignment of
insertion positions and times are unchanged. The run uses one
emitter, one rank and collisionless monatomic O. It tests this
specific use of the generator and provides no correction to the
SPARTA executable used for the registered comparison.

The four transport checks use the original four decks, one per
schedule. Require nonzero scored wall hits with transport, zero
wall hits without transport and bitwise equal numeric inlet ledgers
in each pair. Then run all four schedules on the 512 new decks in
inlet-only mode. Each deck is paired with its native initialization
in the original factorial. For both generators, the tangential
role swap must reproduce the same counts, first-accept totals,
proposal totals and normal mean for each deck.

The [analysis](test/goce_s10_rng_report.py) keeps all 512 deck
identifiers and the same 511 groups. The family of 42 two-sided
comparisons comprises three components each of four alternate
generator offsets relative to the analytical target, four native
minus alternate contrasts at the same schedule, three alternate
schedule changes relative to its original order and three
differences of schedule changes between generators. The last
comparison evaluates the interaction directly. Keep both exact
zeros from the tangential swap on X. Apply Holm adjustment at
0.05 within this follow-up. All plotted intervals are pointwise.
First-accept frequencies, mean attempts per acceptance and
first-minus-later accepted velocity differences are descriptive
checks outside the primary family.

To reproduce from the AMPS root, keep the original factorial archive
at its recorded location and use new directories for outputs.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=$(mktemp -d test_output/srcOrbiter/goce-s10-engine-check-XXXXXXXX)
/usr/bin/python3 -B srcOrbiter/test/goce_s10_seed_audit.py "$out/identity"
nice -n 7 /usr/bin/python3 -B -u srcOrbiter/test/goce_s10_rng_control.py "$out/mt" --workers 9
digest=$(cut -d' ' -f1 "$out/mt/plan.sha256")
/usr/bin/python3 -B srcOrbiter/test/goce_s10_rng_report.py "$out/mt" "$out/analysis" --expected-plan "$digest"
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test*.py'
```

## Results of the controlled generator change

The 2,048 additional inlet runs completed at 13:27 CST on
24 December 2026, with 3,527,082,973 scored X-high insertions.
The four paired transport checks and every tangential-swap ledger
check passed. In the original order, the residuals relative to the
clipped flux integral and the paired differences were as follows.

| Component | Native residual (m/s) | Alternate residual (m/s) | Native minus alternate (m/s), pointwise 95% interval | Holm p for difference |
|---|---:|---:|---:|---:|
| X | −0.09081 | −0.01073 | −0.08007 [−0.11509, −0.04506] | 0.000261 |
| Y | −0.11577 | −0.00173 | −0.11404 [−0.15145, −0.07663] | 1.44 × 10⁻⁷ |
| Z | −0.06407 | +0.00353 | −0.06760 [−0.10328, −0.03192] | 0.00614 |

All 12 alternate-generator mean residual intervals include zero,
as do all nine alternate-generator schedule changes. Nine of the
12 same-order generator contrasts pass the Holm significance screen.
The other three involve the extra draw per particle. For **all three**
changes of schedule the Y and Z responses differ significantly
between the two generators. The swap of angle and radius alone gives
a difference in response of +0.2723 m/s in Y and +0.2410 m/s in Z.
None of the three X interactions meets the adjusted significance
criterion. The X offset under the original order is detectable in
the direct generator comparison.

For context, the analytical success probability per proposal is
0.29465363. With the original order the native first-accept
frequency exceeds this by 0.0000835 (SE 0.0000153) and the mean
attempts per acceptance differ from its reciprocal by −0.001396
(SE 0.000098). The corresponding alternate-generator differences
are +0.0000029 (SE 0.0000156) and +0.000208 (SE 0.000099).
These descriptive comparisons show why the acceptance sequence
deserves scrutiny. They do not establish an error in the formula
for the rejection probability.

An independent calculation integrated the normal density in m/s
using the physical mass from `gas.species`, the SPARTA Boltzmann
constant and the temperature from `slab.in`. It read the raw
insertion moments and verified all 42 estimated differences, group
standard errors and Holm decisions. Excluding the later member
of the shared-state pair changed no decisions. A second run of the
reader produced identical CSV, JSON, PNG and PDF files.

The controlled change identifies sensitivity to the combination of
the native subtractive generator and the emitter's use of its draws.
The measured difference is already present in incident velocities
before transport or CLL reflection. Identifying a particular recurrence
lag, predicting the entire force residual or endorsing a production
replacement would require further evidence. The zero-spanning
intervals for the alternate generator constrain the size of a mean
shift at this state. Other speeds, geometries and moments remain
outside this check.

[Generator comparison figure](../test_output/srcOrbiter/goce-s10-rng-control-20261224/analysis/inlet-engines.pdf)
· [All paired tests](../test_output/srcOrbiter/goce-s10-rng-control-20261224/analysis/contrasts.csv)
· [Rejection statistics](../test_output/srcOrbiter/goce-s10-rng-control-20261224/analysis/rejection-descriptive.csv)
· [Control report](../test_output/srcOrbiter/goce-s10-rng-control-20261224/analysis/report.json)
· [Independent recalculation](../test_output/srcOrbiter/goce-s10-rng-control-20261224/checks/verify_arithmetic.py)
· [State audit](../test_output/srcOrbiter/goce-s10-seed-identity-20261224/audit.json).
