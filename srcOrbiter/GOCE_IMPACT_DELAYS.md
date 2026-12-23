# GOCE startup from an empty simulation box

The [eight-seed analysis](GOCE_STARTUP_AND_SCATTER.md) found a shift in
deceleration at 013 and in simulated impact count at 038. A particle
from the inflow can take a long time to reach the hull. A scattered
particle can also return to the concave surface. These two processes
need different checks.

The analysis uses the archived, collisionless N500 calculation with
normal-drift injection, Mersenne Twister, seven gases, six MPI ranks
and one thread per rank. Each epoch has fixed inflow and attitude.
The uniform 400 K, convention-A DRIA wall with accommodation 0.82 is
the study control. Its parameters are uncalibrated for flight.

## First arrivals

Consider a first impact at a point on the surface at elapsed time
\(t>0\). Trace the incident ray backwards. If the source box was empty
initially, a direct impact missing relative to steady inflow must
backtrack to a position inside that box at time zero. Let \(r_j\) be
the greatest coordinate distance between any point of the hull and
either box face along axis \(j\). All three constraints
\(|v_j|\le h_j=r_j/t\) apply simultaneously. The [calculation](tool/goce_direct_startup.py)
uses the source mesh in metres, both configured offsets of half the hull
span, and the extents of the realized volume grid. The three reach
limits are 7.96574985, 3.03839994 and 3.54899991 m.

For one species with number density \(n\), velocity \(U\), molecular
mass \(m\) and thermal standard deviation \(\sigma=\sqrt{k_B T/m}\), the
velocity-box probability has the upper bound

\[
 p_* = \prod_j \min\left(1,
 \frac{2 h_j}{\sqrt{2\pi}\sigma}
 \exp\left[-\frac{\max(|U_j|-h_j,0)^2}{2\sigma^2}\right]\right).
\]

This uses the largest Gaussian density in each interval. The full
reservoir also bounds the truncated incoming flux of the corrected
normal sampler. Let \(A_f\) denote the outward area vector of panel
\(f\) and let \(P_j\) be the larger of the two sums
\(\sum_f( A_{fj})_+\) and \(\sum_f(-A_{fj})_+\). Subadditivity of
the positive part bounds the sum of incident fluxes over all panels
without visibility testing. Occlusion can only reduce the number of
direct hits. The missing molecular arrival rate is bounded by
\(R_*=n p_*\sum_j h_j P_j\) in s⁻¹.

With convention-A DRIA and accommodation \(\alpha\), the emitted
flux distribution has mean square speed \(4k_B T_r/m\), with
\(k_B T_r/m=(1-\alpha)|v|^2/3+\alpha k_B T_w/m\). Applying the
triangle inequality and the RMS speed bound gives the following
upper bound on the magnitude of the missing mean force in newtons.

\[
 F_* = R_* m\left(\lVert h\rVert +
 \sqrt{4\left[(1-\alpha)\lVert h\rVert^2/3+\alpha k_B T_w/m\right]}\right).
\]

Average the decreasing bounds at the left endpoint of each sampled
move. For hits per move multiply the rate by the species time step
and divide by the species particle weight. For deceleration sum the
species force bounds, divide by the flight-case mass and convert to
µm/s². Allow a relative \(10^{-6}\) for the printed step and weight
in the conservative direction. These bounds apply to the expectation
under the ballistic source model. They exclude Monte Carlo scatter,
solver discretization errors and subsequent impacts.

| Epoch | W0 upper bound on missing simulated hits per move | W0 upper bound on missing deceleration magnitude (µm/s²) |
| --- | ---: | ---: |
| 001 | 0.004771 | 2.587 × 10⁻⁹ |
| 013 | 0.003973 | 4.197 × 10⁻⁹ |
| 025 | 0.004812 | 2.942 × 10⁻⁹ |
| 038 | 0.003917 | 4.373 × 10⁻⁹ |
| 050 | 0.004774 | 2.794 × 10⁻⁹ |

The displayed bounds are rounded upwards. W0 is moves 1,575–2,574,
followed by consecutive 1,000-move windows. At 013 the sum of the
W0 and W2 force bounds, expressed as deceleration, is below
4.27 × 10⁻⁹ µm/s². The observed W2−W0 shift is +0.04370 µm/s².
At 038 the W0 bound for **helium alone** is 8.688 × 10⁻⁶ simulated
hits/move, compared with an observed helium shift of +0.305125
hits/move. Atomic hydrogen accounts for most of the bound on total
hits. Slow direct inflow cannot account for the sizes of these
shifts as systematic effects.

[Inputs and hashes](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/direct-final/receipt.json)
· [Species bounds](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/direct-final/species.csv)
· [All four windows](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/direct-final/totals.csv)
· [Analytic tests](test/test_goce_direct_startup.py)

## First and subsequent impacts in a linked replay

The [timing instrument](tool/goce_impact_delay.py) replays the first
archived N500 trajectory at 038. The six rank seeds are 2015700006
through 2015700011. A private build uses three padding bytes of the
84-byte particle record. Byte 73 marks a prior impact. Bytes 74 and 75
encode the one-based injection move, low byte first. MPI migration
carries the tag. The instrument clears it only in the temporary sort
signature so it cannot affect ordering. The solver advances a newly
injected particle through the remaining fraction of its first move.
Consequently a delay of zero indicates the same move, with a potentially
nonzero transit time. Every impact records the existing unaveraged
momentum rate in N, species, injection move, impact move and prior-hit
flag. The instrument makes no additional random draws.

The checks require byte-identical force and component histories and
final force record, zero initial particles, exact counts and particle
budgets, and agreement of signed and absolute momentum sums to
\(10^{-11}\) of the componentwise absolute sum in every species and
window. The first native sample precedes the first move. The final
extra advance is included in the inventory only. This leaves
\(N=5574\) sampled moves.

For a delay \(d\) in moves, only \(N-d\) injection cohorts could
have produced an observed impact at that delay. In an initially
empty fixed flow, the fraction of a window \(B=[a,b]\) exposed to
that contribution is

\[
 g_B(d)=\frac{\min(b-a+1,\max(0,b-d))}{b-a+1}.
\]

Under stationary injection and time-invariant scattering, estimate
the startup contribution to W1−W0 by summing
\([g_{W1}(d)-g_{W0}(d)]/(N-d)\) over impacts. Multiply by the
recorded momentum rate projected along the negative along-track unit
vector and divide by mass for deceleration. Only lags 1,575–3,573
can affect this particular difference. Longer delays can still
affect the absolute steady mean. The empirical lag plot counts events
observed by the end of the run and therefore has right censoring.
A single same-seed replay supplies no independent replication or
confidence limit for the population of rare returns.

## What the timing replay found

All ten force and component records and the final force file matched
their archived SHA-256 digests. All 70 species-window counts agreed
exactly. The largest signed or absolute momentum discrepancy was
3.15 × 10⁻¹⁵ of the corresponding absolute sum, rounded upwards.
The final inventory accounts for 19,508,399 injected particles and
928,374 particles still in the box. The last, unscored advance contained
259 additional impacts.

| Recorded impacts through move 5,574 | Count | Maximum lag (moves) | Count at lags 1,575–3,573 |
| --- | ---: | ---: | ---: |
| First | 1,382,993 | 1,517 | 0 |
| Subsequent | 112,543 | 2,614 | 6 |
| Helium first, included above | 219,488 | 690 | 0 |
| Helium subsequent, included above | 19,945 | 1,277 | 0 |

The six events are three N₂, two Ar and one O₂ return. Their
exposure-corrected W1−W0 contribution is +0.0008634 hits/move and
+8.63 × 10⁻⁷ µm/s². This same realization has a measured difference
in the simulated output of +0.698 hits/move and +0.14684 µm/s².
The eight-seed mean changes are +0.290375 hits/move and
−0.00276 µm/s². The first archived realization belongs to that
ensemble. Its replay must never be counted as a ninth realization.
The sampled delays supply little support for a persistent startup
explanation. A population estimate of the rare-return contribution
still needs independent trajectories.

![Recorded flight delays and W1 minus W0 response](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/impact-clock-replay/report/impact-delays.png)

The upper panel gives the count with delay at least as long as the
horizontal coordinate. Curves end at the longest observed delay in
each category. The shaded lags have a nonzero window contrast, shown
in the lower panel before division by the number of exposed cohorts.
[EPS](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/impact-clock-replay/report/impact-delays.eps)
· [Counts at each lag](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/impact-clock-replay/report/lag-counts.csv)
· [Per-species analysis](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/impact-clock-replay/report/delays.csv)
· [Audit and totals](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/impact-clock-replay/report/result.json)

## Reproduction

The source archive and its dependencies are the ones listed in
[GOCE startup and seed scatter](GOCE_STARTUP_AND_SCATTER.md). Use the
AMPS checkout root and a fresh directory. The launcher checks the
six-core allocation and MPI task group. The CPU ranges below are the
ones used on this host. The build checks all generated sources against
the archived N500 build and admits the observer additions and generated
date stamps. No checked-out solver source is edited.

```bash
export OPENBLAS_NUM_THREADS=1
work=$(mktemp -d "$PWD/test_output/srcOrbiter/goce-impact-XXXXXXXX")
driver=srcOrbiter/tool/goce_impact_delay.py
/usr/bin/python3 -B srcOrbiter/tool/goce_direct_startup.py "$work/direct"
taskset -c 13-15 /usr/bin/python3 -B "$driver" build "$work/clock" --jobs 3
taskset -c 12-17 /usr/bin/python3 -B "$driver" run "$work/clock"
/usr/bin/python3 -B "$driver" report "$work/clock" --output "$work/report"
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test_goce_*startup*.py'
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p test_goce_impact_delay.py
```

The first timing process received SIGTERM during the eighth window.
[Interrupted run](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/impact-clock/)
and [retry](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/impact-clock-replay/)
are separate. The retry reuses the same private executable,
SHA-256 `5f218e7202730ea8f05729ab33293d1429c4e5aa4c60ecb3336a4c845ad6e228`,
and creates new native startup caches. All seven completed force
and component records from the interrupted attempt match the retry
byte for byte. Only a completed replay enters the analysis.
[Build identity](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/impact-clock-replay/build.json)
· [Rank seeds and reference](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/impact-clock-replay/replay.json)
· [Observer tests](test/test_goce_impact_delay.py)
