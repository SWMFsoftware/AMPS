# GOCE production-window readiness

**24 December 2026.** The proposed W1–W3 production average uses 3,000
moves after move 2,574. Round 3 established its ensemble precision on
three fixed N500 states. Production qualification still requires
evidence about how much that average shifts relative to a later
disjoint exposure within each trajectory. The existing 0.2%
statistical precision scale provides context for the size of a shift.
Selecting a practical startup-bias tolerance is a separate decision.

Reopened all 64 frozen Round 2A trajectories and reproduced the 744
archived window rows byte for byte. For each state, pair the later
and earlier decelerations within a trajectory and use the SD across
independent trajectories. The comparison stays within the frozen
geometry, inflow, wall law and numerical settings. The paired
unit accounts for shared state and covariance between windows.
The readback also reproduces the older equal-duration contrast of
W4–W5 minus W2–W3.

| Epoch | Available pairs for W4–W5 minus W1–W3 | Mean shift (µm/s²) | Pointwise 95% interval (µm/s²) | 0.2% of W0 (µm/s²) |
|---|---:|---:|---|---:|
| 013 | 28 | −0.002735 | [−0.015449, +0.009979] | 0.022775 |
| 025 | 0 | — | — | 0.017206 |
| 038 | 24 | +0.007086 | [−0.009007, +0.023178] | 0.022451 |

The 038 upper bound slightly exceeds the reference scale. The 013
interval fits inside that scale for the W1–W3 candidate, while the
archive's W4–W5 minus W2–W3 lower bound is −0.024064 µm/s² and
extends beyond it. The contrast depends on the candidate windows.
The descriptive 013 and 038 results use a 2,000-move reference.
A 3,000-move, disjoint late reference would use W4–W6 and require
native records through move 8,574. W6 is absent at all three states.
The matching 025 archive ends at W3 after move 5,574.

## Focused extension and disposition

The sizing CSV gives conditional interval widths for the **observed**
contrasts. It reports a zero-center scenario and a scenario with the
observed absolute shift, at the measured SD and its one-sided 95%
upper bound under independent normal seed contrasts. For example,
at 038, using the current W4–W5 comparison with its observed shift,
a pointwise 95% width would fit within the 0.2% reference at 27 or
44 total independent trajectories, depending on the SD scenario.
The corresponding numbers for an illustrative three-state
Bonferroni confidence family are 39 and 66. These are precision
scenarios. The missing W4–W6 contrasts have no empirical SD for
sizing, and the observed shifts and SDs have their own sampling
uncertainty.

A single cold replay at 025 through W6 could check whether the
extended deck reproduces the native prefix and measure runtime.
The original median was 655 s through move 5,574 on six ranks.
Extrapolating runtime linearly with moves gives about 1,008 s to
W6. That cost estimate is conditional on stable per-move work.
The archived output receipts preserve force histories and launch
settings. No usable continuation state was identified for these
runs. Replay of an existing seed preserves the number of
independent trajectories. A short pilot leaves the population
shift unresolved, and no short extension qualifies the W1–W3
window across all three states. Production-window qualification
remains open. Mesh, time-step and flight validation are separate
from this readiness audit.

## Reproduction

Use a new output directory from the AMPS root. The script reads
the native Round 2 archive and its sealed plan.

```bash
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  srcOrbiter/tool/goce_publication_round4a.py \
  test_output/srcOrbiter/goce-publication-r4a-readback
```

[Late-reference estimates](../test_output/srcOrbiter/goce-publication-r4a-20261224/results/late-reference-comparisons.csv)
· [Conditional sizing](../test_output/srcOrbiter/goce-publication-r4a-20261224/results/conditional-sizing.csv)
· [Audit manifest](../test_output/srcOrbiter/goce-publication-r4a-20261224/results/summary.json)

## 025 engineering replay

A separate replay began on 24 December 2026 at 21:40 CST after the
SPARTA jobs released cores 8–13. It uses the first archived Round 2
025 trajectory, seed 2016000012 and six rank seeds through
2016000017. The original executable, BDF, species, conditions and
numerical input stay fixed. The stop request moves from 4575 to
7575. The sampling loop stops at the first output on or after that
request, recording W4–W6 through move 8,574. The archive contains
the exact command, solver timings and both native force histories.
The replay adds zero independent trajectories.

Use a fresh output directory and the assigned six physical cores
when the host has capacity. The Open MPI launcher needs local socket
access.

```bash
out=test_output/srcOrbiter/goce-publication-r4a-025-replay
driver=srcOrbiter/tool/goce_publication_round4a_replay.py
/usr/bin/python3 -B "$driver" prepare "$out"
/usr/bin/python3 -B "$driver" start "$out"
# After the worker-exit receipt records AUDITED:
/usr/bin/python3 -B "$driver" report "$out" --report-output "$out/readback"
```

The native audit compares the original force and force-component
records byte for byte, including W0–W3, and verifies the realized
volume mesh. The report summarizes W1–W3 and W4–W6 for this one seed.
[Replay archive](../test_output/srcOrbiter/goce-publication-r4a-025-replay-20261224/)

**Completed at 22:10 CST.** All ten original records in each force
history reproduced byte for byte, including the species hit counts.
The realized mesh digest also matched. The measured MPI solver wall
time was 1,824.62 s during the concurrent workload. This is the
direct measurement for this repeat. The preceding 1,008 s estimate
extrapolated earlier runs that stopped after W3.

| Exposure | Mean deceleration (µm/s²) | Model-particle hits |
|---|---:|---:|
| W1–W3 pooled | 8.610453 | 829,405 |
| W4 | 8.641942 | 275,984 |
| W5 | 8.625199 | 276,219 |
| W6 | 8.587124 | 276,301 |
| W4–W6 pooled | 8.618088 | 828,504 |

The disjoint pooled shift for this seed is +0.007635 µm/s²
(+0.088674%). This establishes a successful same-seed extension and
provides an exposure and runtime measurement. The independent
late-window variance and the production startup bound remain open.
[Replay report](../test_output/srcOrbiter/goce-publication-r4a-025-replay-20261224/result/report.json)
· [Native windows table](../test_output/srcOrbiter/goce-publication-r4a-025-replay-20261224/result/windows.csv)
