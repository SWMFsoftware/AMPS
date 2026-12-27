# Population charge audit on a fixed 2:1 mesh

## Scope and setup

This numerical test measures the extra instantaneous charge source produced by a zero-time population operation. A merge can preserve total charge, momentum and kinetic energy while changing the charge on individual test functions. Both production solvers use the same audit. Their actual midpoint deposit and their unmodified particle histories are evaluated separately. No new solver option is enabled. No observational data are used.

Supply a completed, observed, disabled population trajectory from the bounded lunar application. Each input directory must contain the rank-local `population_config_v1`, `population_particles_v1`, `population_ids_v1`, `population_cells_v1`, `population_transport_v1`, `population_current_v1` and `population_trace_v1` files. These files come from the [application observer](../../srcMoonPlasma/population_observer.h) and [deposit observer](../../src/pic/particle_population/population_response_driver.h). Ordinary nightly CSVs alone cannot provide a replay. First require the same run with the observer disabled to agree on all numerical outputs and field generations.

The [runner](run_charge.sh) builds outside the source tree. From the checkout root select a fresh path and set the two inputs to the desired observer directories.

```sh
out=$(mktemp -d "$PWD/test_output/gc_pic/charge.XXXXXXXX")
bash test/particle_population/run_charge.sh "$out/standalone"
CHARGE_WINDOW_START=2 bash test/particle_population/run_charge.sh "$out/linked" "$native" "$nodal"
python3 -B test/particle_population/charge_faults.py "$out/linked/charge_replay" "$native"
```

A new full record can be scored without rebuilding. For 600 advances at 0.1 s, use 401 as the first push after 40 s. The separate full-history prefixes always start at 1.

```sh
"$out/linked/charge_replay" "$native" "$out/native60" 401
```

An optional fourth argument selects `fast` (the default), `charge`, or
`diagonal` after the window start. Run the methods on a common tape to
compare against the same OFF defect. The fast tables retain their original
schema. For the Phase 2 smoke tapes, use window start `2` and a fresh output
directory for each method.

```sh
"$out/linked/charge_replay" "$native" "$out/native-fast" 2 fast
"$out/linked/charge_replay" "$native" "$out/native-charge" 2 charge
"$out/linked/charge_replay" "$native" "$out/native-diagonal" 2 diagonal
python3 -B test/particle_population/charge_faults.py "$out/linked/charge_replay" "$native" --method charge
```

An explicitly shorter diagnostic interval, such as pushes 2–3 of a three-push smoke, exercises prefix restart only. It cannot replace a 60 s history. Store the executable, input and source digests, the worker layout, solver, disabled policy, seed and per-case run logs.

## Weak charge and current

The [charge library](../../src/pic/particle_population/population_charge.h) uses solver positions in the Moon frame, normalized velocities and normalized time. In this fixture the box is $[0,4]^3$ and one length unit is a quarter of the full physical width. The trace uses integer offsets from the lower physical corner in finest cell widths. Match each local marker list to this geometric key and require exactly one physical owner. The closed event point at a boundary can lie at the upper end of a cell. Actual marker positions use half-open cells. The observer's adapter channels 0 and 1 represent electrons and ions. Read their actual AMPS identifiers from the configuration for the response and operation draws.

Let $e$ be the positive elementary charge value recorded by the active model, $W_0$ its number scale and $s$ the species charge sign. A stored marker with solver weight $w$ represents $s e W_0 w$ coulombs. With $S_c$ the local trilinear shape and $P_{ci}$ the actual trace from independent master $i$ to corner $c$, the test function is $\psi_i=\sum_c S_c P_{ci}$. The scatter is the transpose of this interpolation. Every incident leaf contributes to the same master, including coarse parents of hanging corners. Collect the scalar charge and event impulses in coulombs

$$
Q_{is}=s e W_0\sum_p w_p\psi_i(x_p),\qquad
F_{is}=s e W_0\left(\sum_{in}-\sum_{out}-\sum_{hit}\right)w_p\psi_i(x_{event}).
$$

The plasma loses a collected ion and gains positive charge when it loses an electron. A trajectory hitting the sphere contributes at its actual contact, with the full pre-impact weight. The stationary opposite body deposit is a separate centre ledger. Use the recorded face intersections, including both inlet and exit in a rim transit. The model admits new particles after its velocity update. They have no current contribution to the preceding field solve.

For each species, leaf, corner and component, the source observer writes the integrated laboratory midpoint

$$
L_{cd}=\sum_p s w_p S_c(x_{old,p})v_{p,d}^{mid}.
$$

Use the laboratory moment, including the drift absent from the relative field source. Retain the unmodified model's full-step moment even for a marker absorbed during the push. An independent witness uses stable trajectories and both velocities, $v^{mid}=(v_{old}+v_{new})/2$. For a loss the outgoing or impact record supplies $v_{new}$. Check the discrepancy against $2\times10^{-11}$ times the gross absolute old/new velocity contributions at that species and corner. A zero scale must agree exactly. A corrupted relative-only current should fail this check.

For the pair of corners $a$ and $b$ differing only in direction $d$, with $a$ the lower corner, $\partial_dS_b=(S_a+S_b)/h=-\partial_d S_a$. Contract the actual shape moments with these two coefficients. Thus the weak transport term adds $eW_0\Delta t(L_{ad}+L_{bd})/h$ to $b$ and subtracts it from $a$ before applying $P^T$. This is the particle quadrature of the shape derivative. A volume division or extra shape deposition would change the discrete diagnostic. Preserve the AMR trace before combining owners.

The frozen denominator increment is $D_i^0=Q_i^{0,-}(k)-Q_i^{0,+}(k-1)-T_i^{lab}(k)-F_i(k)$. The candidate numerator increment is $\delta_i=Q_i^+(k)-Q_i^-(k)$ at zero elapsed time. The signs $-$ and $+$ label pre- and post-operation populations. Both are on the same completed physical push. A numerical deletion has no physical contact or boundary event. This diagnostic measures the mixed-mesh weak residual. It makes no exact Gauss-law or downstream force claim.

## Reset and evolving forecasts

[Transport replay](replay_transport.h) and the [offline adapter](charge_replay.cpp) call the actual keyed AMPS `Plan` path for each eligible coarse ion cell. The policy uses target 27, merge trigger 41, 16 old, three attempts and weight-ratio factor 4. The fast method retains 10 markers per full group. The charge and diagonal methods each retain 15. The diagonal version enforces the three separate diagonal kinetic moments. Velocities use the NORM solver units and a reference factor of one. M1b selects downstream cells, M2b adds lateral cells once. Both exclude the recorded protected cells and the current arrivals. Electron edits and fine-cell edits are forbidden. The measured surface mask and body ledger need their separate driver checks.

1. **Reset.** Each sweep starts from the current OFF list. Earlier accepted edits are discarded. This can overestimate repeated exposure.
2. **Evolving.** All three methods retain a subset of the original positions and velocities. The prescribed electromagnetic acceleration depends on the species charge-to-mass ratio, without dependence on marker weight. Each survivor therefore follows its OFF trajectory under these recorded fields. Bind the output to its corresponding input slot, which can have a different order from the original work list. Carry edited weights as storage corrections, rescaling them once on a final destination base change. A deleted marker remains absent, including on later disabled contact records. Follow the ID through changes of rank and slot. Reject edits that alter a trajectory, non-dyadic changing bases, duplicate lineages, missing exits, mismatched weights and stale arrivals. Recheck every original marker or physical boundary event on the disabled tape. A missing inlet slot is valid only when the same marker also exits in that push.

This replay uses actual production transport records. It does not run a second mover or change the fields, boundary reservoir or wall potential. Its scope excludes splitting, new velocities or positions, collisions, feedback-regulated inlets and self-consistent field changes. Those cases need a separate linked replay.

## Diagnostics and interpretations

For each master, take the maximum absolute signed prefix of $D^0$ and independently of $\delta$. Track the first push attaining each peak. The corresponding per-cell maxima $D$ and $P$ use every independent master in the cell's corner support. The maxima may occur at different times and masters. Compute the signed sum over species **before** taking absolute values. Prefixes preserve transient errors that cancel later. A cell outside a selected scope can share affected masters with a cell inside it.

Outward long-double intervals propagate the stored inputs through charge evaluation, transport, flux, prefixes, cell maxima and the scaled baseline. The allowance $u$ encloses the absolute numerical errors of $P$ and $D/10$ added together. The independent [fraction test](charge_interval.py) checks 512 nontrivial enclosures. This bound begins at the stored observer inputs, including the independently scored midpoint moments. It does not bound upstream physical-model, field-solve or storage errors.

| Product | Meaning |
|---|---|
| `charge-steps.tsv` | OFF census, trial exposure and surviving inventories, suppression of contacts and exits, one-push signed peaks and largest midpoint discrepancy to date |
| `charge-single.tsv` | Same-push ratios, affected cells and provisional excess count by channel |
| `charge-masters-from-*.tsv` | Signed endpoint, sum of absolute increments, peak and arithmetic enclosure for every master in the window |
| `charge-cells-from-*.tsv` | Per-leaf peak and master/time witnesses, absolute sums at those masters, allowance and diagnostic outcome |
| `charge-summary.tsv` | Median, 95th, 99th and maximum ratios and exceedance counts across all cells of each window |
| `charge-activity.tsv` | Per-eligible-leaf attempts, accepted groups, removals, draws, refusals and counts for the charge and diagonal methods |

Channels are 0 electron, 1 proton, 2 signed total. The positive-denominator diagnostic is $\max(0,P-u)/D$. Zero-denominator cells are separate. A `WITHIN` requires the upper endpoint of $P$ to lie within the lower endpoint of $D/10$, or an exact structural no-op. `EXCESS` means the nominal $P$ exceeds $D/10+u$. Otherwise the decision is `UNRESOLVED`. The 10% ceiling remains provisional. No per-application allocation is approved by this runner.

A charge-method cell map includes the lower and upper endpoints of $P$, $D$ and $D/10$. A within-ceiling result can contain a nonzero impulse from stored-weight rounding. For the four Phase 2 tapes, [campaign verification](charge_campaign.py) compares all seven fast tables to their archived versions, checks the common OFF master rows and independently checks each candidate cell against the exported intervals.

A successful replay process means records were complete and consistent. **Always inspect the charge summary separately.** An evolving excess or persistent zero-denominator excess stops that scope for investigation. Missing evidence leaves the qualification SKIPPED. Never raise the threshold to clear an observed excess. Exit codes 0, 1, 2 and 77 mean successful data processing, a laboratory-current discrepancy, malformed data or another execution error, and unavailable input, respectively. [Fault checks](charge_faults.py) verify the expected failure reasons on private copies.
