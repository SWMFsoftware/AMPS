# GOCE numerical follow-up

## Burn-in and seed scatter

The first Round 1 analysis rechecks all 24 six-rank corrected-flux
trajectories from the longer burn-in study. The native file audit reopened
the force, component, rank, build, time-step and exposure records. The
three frozen fixed-condition cells each contain eight fresh Mersenne
Twister seeds. All 24 passed the native integrity audit. The numerical
comparison retains the original 1,000-move window and the three following
nonoverlapping windows of the same size. The pointwise two-standard-error
screens share the earlier window. They measure an observed contrast at
its uncertainty and do not establish a bound on remaining startup bias.

The 001/N500 scatter rejection from the earlier sample did not recur at
the same window in the follow-up. The new pointwise scatter (p) values
are 0.600 for that 1,000-move window and 0.624 for the three pooled later
windows. For 025/N500, the pooled late-window variance is 25.4% of the
variance reconstructed from the three separate sample variances under
zero cross-window covariance. The observed covariance contribution is
−0.000229858 (µm/s²)², and the pooled scatter statistic flags low scatter
with (p=0.0343). Eight trajectories give limited evidence about the
population covariance or its cause. At 025 the final-window N500 minus
N31.25 deceleration is +0.01265 µm/s² with a combined SE of 0.05002 µm/s².

Seventeen of eighteen paired deceleration and hit-rate screens pass. The
flag is a −0.09484 µm/s² change in the first following 025/N31.25
deceleration window with SE 0.03045 µm/s². Its aggregate hit-rate
contrast passes. Write the deceleration of each species as its simulated
impact count times its mean deceleration contribution per simulated
impact within the equal-duration sample. The change equals the count
change multiplied by the mean of the per-impact contributions plus the
per-impact change multiplied by the mean count. The aggregate count
term is −0.09872 µm/s², led by atomic oxygen. The aggregate mean-impulse
term is +0.00388 µm/s². The count term's nominal 95% interval includes
zero. The corresponding force partition changes are +0.01481 µm/s²
normal and −0.10965 µm/s² tangential. This is descriptive attribution.
The 1,512 exact decomposition rows close to the native force projection.
It remains possible that the observed shift is a fluctuation.

The qualified 0.2% precision statement remains specific to the numerical
exposure and estimator. All three pooled estimates meet the empirical
mean-SE criterion. Only 001/N500 and 025/N500 meet the 0.2% target for the
single-run SD and for the pointwise 95% interval half-width at that
longer exposure. The low-count 025 cell still fails those two screens.
The remaining numerical convergence and flight-observation gates are open.
[Native re-audit](../test_output/srcOrbiter/goce-phase3a-round1-analysis-gq7FHbt3/burn-in/)
· [Component and seed-covariance diagnostics](../test_output/srcOrbiter/goce-phase3a-round1-analysis-gq7FHbt3/attribution-final/).

## Particle transport observer

This verification uses the production `ForceFreeCutSurface` mover in an
isolated replay of the archived GOCE 025/N31.25 configuration. The
archived mover and corrected flux sources agree byte for byte with the
current checkout. The build preserves the archived D3 wall configuration
and links the same production mover. The observer reads all native hit
segments and one in 257 of the other segments and move endpoints. The
phase of the deterministic stride differs by rank. It performs a
long-double plane and triangle-area calculation independently of AMPS
cut-face membership and block traversal. A closed-oriented-connectivity
check precedes an independent signed-solid-angle test of endpoints.
Near-plane, edge, grazing and segment-end cases that can affect the
decision are kept in the explicit ambiguity count. The numerical margins
are 1 nm of distance, (10^{-8}) in area coordinates and (10^{-10}) in
the angle criterion. The scan includes separate counts for missing,
unexpected and wrong-distance intersections and same-move repetitions.
It adds no random draws, sorting keys, particle metadata or corrections.

The observer reads all hits to confirm the mover's shortest crossing
within this diagnostic's resolved set. Sampling omitted-hit segments
and endpoints gives finite coverage. A clean replay would leave both
the unsampled segments and the deliberately ambiguous set outside its
verified scope. The prior reflected-particle ledger remains the separate
check on histories repeated across multiple time steps.

The deterministic tetrahedron fixture passed eight analytic checks,
including penetration, clear crossing and edge uncertainty. The isolated
build and MPI preflight passed on six physical cores. The first linked
attempt regenerated the normal-vector and center-node volume caches. Its
sampled geometric checks were clean, and its first nonempty force window
had seven hits where the archived run had five. The exact replay screen
failed and the result is retained.

The second replay used the three initialization cache inputs copied by the
original launcher. All three force and component files were byte-identical
to the archived run, with all six ranks passing the topology check. Over
141,314,465 moves, the audit found zero strict-inside points among 1,097,781
sampled endpoints. There were zero clear missing, unexpected or
wrong-distance intersections among 591,379 checked segments, including
all 41,520 native hits. It observed 26 subsequent intersections within
the same move. The counters closed and none of the observed geometry
comparisons fell in the ambiguity band. The matched-cache screen passed.
Same-seed reuse is a controlled replay and adds no new independent
realization to the long-burn-in campaign.
[Regenerated-cache diagnostic](../test_output/srcOrbiter/goce-phase3a-transport-20261222/replay-audit.json)
· [Matched-cache audit](../test_output/srcOrbiter/goce-phase3a-transport-20261222/replay-matched-cache-audit.json).

```bash
base=test_output/srcOrbiter
plan="$base/goce-phase3a-burn-in-20261222"
out="$base/goce-phase3a-round1-replay"
mkdir -p "$out"
/usr/bin/python3 -B srcOrbiter/tool/goce_burn_in.py report "$plan" "$out/burn-in"
/usr/bin/python3 -B srcOrbiter/tool/goce_burn_in_diagnostics.py "$plan" "$out/burn-in" "$out/attribution"

g++ -std=c++17 -O2 -Wall -Wextra -Werror srcOrbiter/test/test_goce_transport_geometry.cpp \
  -o "$out/test-goce-transport-geometry"
"$out/test-goce-transport-geometry"
taskset -c 0-5 /usr/bin/python3 -B srcOrbiter/tool/goce_transport_observer.py build "$out/transport"
taskset -c 0-5 /usr/bin/python3 -B srcOrbiter/tool/goce_transport_observer.py replay "$out/transport" \
  --use-reference-cache
```
