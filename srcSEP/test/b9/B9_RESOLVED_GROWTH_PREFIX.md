# Resolved B9 growth at the first feedback update

The diagnostic replays two 100 s host intervals of the 600 m⁻³ stationary proton shell on the forward wave branch. It uses the original eight growth seeds, at both 12 and 30 representatives per occupied pitch node. The first interval uses identical waves in each live/frozen pair. Feedback first enters at 100 s when the live mover reads the updated wave owner. Each arm records the initial particle state, the two endpoint states, every pitch jump, and the before/after contents of each occupied wave bin.

## Result on the archived seeds

All 32 native cases passed. Both arms reproduced their archived 0–200 s aggregate and per-bin traces byte for byte. The 3,552,715 recorded jumps passed the independent resonance-bin and work checks. The largest absolute error in a live bin's magnetic payment was 1.38 × 10⁻¹⁷ J. The two arms agreed exactly through 100 s for every key.

| Representatives per node | Measured live−frozen | Mean-field prediction | Expected work given sampled particles and waves | Population–wave interaction |
|---|---:|---:|---:|---:|
| 12 | +4.544 ± 1.761 | −0.0762 | +1.219 ± 0.169 | +1.282 ± 0.146 |
| 30 | +0.788 ± 1.223 | −0.0762 | +0.539 ± 0.138 | +0.531 ± 0.105 |

Values are mJ of particle work in the **100–200 s** interval, with one marginal standard error over eight keys. At 12 representatives the empirical mean contrast is largest in bins 35 (+1.528 mJ) and 32 (+1.473 mJ). The predicted interaction is distributed over multiple bins, led by 33 (+0.218 mJ), 32 (+0.178 mJ) and 34 (+0.177 mJ). Plugging each sampled wave array into the mean particle population gives only −0.064 mJ on average. Restoring the particles that actually produced those waves changes the predicted sign. With 30 representatives the interaction decreases by a factor of 2.41. Two marker levels cannot establish its asymptotic rate.

This identifies a finite-weight contribution at the first feedback update. The remaining measured-minus-conditioned difference is +3.325 ± 1.665 mJ at 12 representatives and +0.249 ± 1.169 mJ at 30. Neither marginal 95% Student interval excludes zero. Full-window accumulation and the refusal probability remain open. A longer conditional-work diagnostic would require the joint particle and wave state at each host boundary.

The rebuilt linked binary SHA-256 is `fb87bdff532834f6c6a98244f6bf90c3f9df47cdd65611a51b264db637903b5b`. The first launch was blocked at MPI socket initialization. The successful replays and both independent integrations are archived in the [prefix campaign](../../../test_output/srcSEP/b9-bin-prefix.xq0mExvO/).

## How the diagnostic distinguishes the mechanisms

1. Verify the two native intervals byte for byte against the corresponding full-window aggregate and bin CSVs. Require identical first-interval populations and work for the live and frozen arms. Decode each jump's bin using its midpoint resonance, and compare its signed magnetic payment with the owner's change. The frozen arm books the energy externally.
2. Independently recover particle work by bin from the population counts at each end of the interval. In a connected pitch hemisphere with a reflecting wall, the net rightward crossings of a link equal the loss of population to its left. Multiplying by the link work per crossing, γ_A v_A p′ Δμ, gives the work in joules. This uses the recorded statistical weights. Recrossings cancel. Compare its sum with particle kinetic energy decoded from velocities, and its live per-bin work with −2 times the change in magnetic energy.
3. Propagate the finite-volume master equation for one interval with fixed wave coefficients. On a link, the count current is (D/Δμ)(N_i/m_i − N_{i+1}/m_{i+1}), with m_i equal to the accessible dual width divided by the particle clock factor. The generator is similar to a real symmetric tridiagonal matrix. Its matrix exponential gives the interval's expected work. The two-step mean-field result is independently checked against the existing B11 BDF integrator.
4. Evaluate the second interval three ways. The **mean-field** calculation uses expected particles and expected waves. The **wave-only perturbation** uses expected particles and each seed's measured waves. The **conditioned** calculation uses each seed's measured particles and waves. Each contrast uses the same initial population in its own frozen arm. Subtracting the wave-only contrast from the conditioned contrast measures the contribution of the sampled population interacting with its own wave update. This conditioning averages over unrealized future jumps. It does not condition on a particle's hidden residual optical depth.

The receipt records all 128 signed bin contributions and marginal standard errors, plus the totals for every seed. Bins ranked after inspecting these eight seeds are descriptive. The audit preserves the original full-window refusal population and makes no claim about the probability of rejecting a later batch.

## Reproduction

Use a linked field-line executable rebuilt with the diagnostic schema in this checkout. The original 2,400 s schema still requires the full window. From the AMPS root, choose unused destinations:

```sh
archive=test_output/srcSEP/b9-refinement.9KZCP5LP/paired
python3 -B srcSEP/test/b9/replay_resolved_growth_prefix.py /path/to/amps /tmp/b9-prefix-native "$archive"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b9/audit_resolved_growth_prefix.py \
  /tmp/b9-prefix-native "$archive" /tmp/b9-prefix-audit.json
/usr/bin/python3 -B srcSEP/test/b9/test_resolved_growth_prefix.py
```
