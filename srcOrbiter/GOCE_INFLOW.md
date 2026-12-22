# Orbiter face-normal inflow

The opt-in Orbiter boundary rate now integrates the drifting Maxwellian over the same inward normal support as the production velocity sampler. It is used for boundary-block eligibility, Poisson event rates and species particle-weight initialization. A boundary block qualifies when at least one species enters at least one external face.

Enable the correction in a generated Orbiter build with `define AMPS_ORBITER_NORMAL_FLUX _PIC_MODE_ON_` in the `#General` configuration. The production files are [BoundaryInjection.cpp](BoundaryInjection.cpp) and [NormalFlux.h](NormalFlux.h). Rank 0 logs `GOCE normal-flux injection enabled` when the boundary list is initialized. Historical builds and references use their original configuration and rates.

## Rate and sampler support

Let $\mathbf n$ be the outward unit normal and $\mathbf U$ the bulk velocity in the same Cartesian frame. Inward drift is $\mu=-\mathbf U\cdot\mathbf n$ in m/s. For molecular mass $m$ in kg, temperature $T$ in K, and density $n_s$ in m⁻³, let $q=\sqrt{2k_BT/m}$ and $a=\mu/q$. The thermal coordinate $t$ has reservoir density $e^{-t^2}/\sqrt\pi$. The incident speed is $q(t+a)$.

The native sampler proposes the normal thermal component in $(−10,10)$ and accepts positive inward speeds with flux weighting. Its number flux in molecules m⁻² s⁻¹ is

$$
J=\frac{n_s q}{\sqrt\pi}\int_{\max(-10,-a)}^{10}(t+a)e^{-t^2}\,dt ,
\qquad a>-10 .
$$

When outward drift is at or beyond that support, $a\le -10$ and $J=0$. This prevents selecting a particle that the sampler cannot generate. The implementation uses the same arithmetic for $1/q$ and the velocity projection as the sampler. The integral uses the Gaussian antiderivative for its first-moment term and the error function for its probability term. For outward drift it uses complementary error functions to retain the small tail. Within 0.05 thermal units of the cutoff, it instead integrates the convergent Taylor series of the shifted exponential to avoid subtracting almost equal terms. Incoming flux is independent of the tangential bulk velocity. Invalid thermodynamic inputs, malformed normals, nonfinite drifts and rates outside the representable range are rejected.

No renormalization is applied to the reservoir. The fraction of its 1-D thermal probability removed by the proposal cutoff is $\operatorname{erfc}(10)\approx2.0885\times10^{-45}$. The omitted inward **flux** is bounded by $n_s q[e^{-100}/\sqrt\pi+|a|\operatorname{erfc}(10)]$, using $(t+a)_+\le |t|+|a|$ outside the support. For an outward drift $b=-a\ge10$, a sharper absolute bound is $n_s q\,e^{-b^2}/(4b^2\sqrt\pi)$, from comparison of the shifted integrand with $s e^{-2bs}$. A relative error can be large for these vanishing outward-tail rates. Tangential thermal components retain the existing unrestricted sampling.

The event rate is $J A/W$ for face area $A$ and particle weight $W$. The weight initializer receives the sum of $J A$ over external faces and applies its existing global reference-count and time-step normalization. The runtime input requires positive density for each configured species. An analytical zero-density control checks the block eligibility predicate without changing that independent runtime requirement.

## Verification

The independent rate oracle uses 160-point Gauss–Legendre integration of positive incoming speed against the drifting thermal density. The audit spans both drift signs, zero drift, the sampler cutoff, velocities on either side of the old total-speed threshold, an empty last species and invalid states. It also compares per-face and aggregate rates for seven species using the archived GOCE epoch 025 inflow. The 2 m × 3 m × 5 m rectangular box used for aggregation is a numerical fixture. The archived specimen uses its original boundary and geometry.

- All 131 valid face cases and all seven GOCE species aggregate rates pass. The maximum relative differences are $6.67\times10^{-15}$ and $3.78\times10^{-15}$. Four invalid inputs were rejected. [Independent rate receipt](../test_output/srcOrbiter/goce-normal-flux-20261221/analytic/receipt.json) · [Per-face rates](../test_output/srcOrbiter/goce-normal-flux-20261221/analytic/face-flux.csv) · [Species aggregates](../test_output/srcOrbiter/goce-normal-flux-20261221/analytic/goce-species-aggregate.csv)
- The separately linked D3 CPU MT sampler object passed first and second inward speed moments at eight drifts, including two near GOCE side-face conditions. Each condition uses 250,000 draws from a separately initialized MT19937 stream. The maximum discrepancy was 3.143 standard errors against a five-standard-error control. All draws were inward and within native thermal support. This checks the sampled normal law. The linked full-run logs establish the opt-in and particle weights for the corrected campaign. [Sampler moments](../test_output/srcOrbiter/goce-normal-flux-20261221/linked-final/sampler-moments.csv) · [Linked sampler receipt](../test_output/srcOrbiter/goce-normal-flux-20261221/linked-final/receipt.json)
- The archived GOCE N₂ state at 025 has large tangential drift relative to its side faces. From the native inflow, the corrected per-density flux is about 224.807 and 216.048 m/s through opposite Z faces and 360.667 and 120.980 m/s through opposite Y faces. The legacy approximation gives 8.759 and 0 m/s for the Z faces and 239.687 and 0 m/s for the Y faces. A face rate does not measure the fraction that reaches the spacecraft. [Scientific review](GOCE_SCIENTIFIC_REVIEW.md#boundary-injection)

## Replay

The source checkout for the opt-in overlay is `8ff141cce307ef30b5262a69fabe0623887e4b23` with the two working-tree changes above. The native velocity probe links the archived D3 generated object and RNG from the GCC 9.4 / Open MPI 4.0.3 CPU MT build, source `079617526077489cacb81b1ac7ac6034b56f854c` as recorded by that build. The [exact link command](../test_output/srcOrbiter/goce-normal-flux-20261221/sampler-build-command-replay.txt) and [build receipt](../test_output/srcOrbiter/goce-convergence-mt-builds-20261221/build-N500.json) preserve configuration and identity. The first sampler probe attempted MPI-aware seed setup without MPI initialization. The final probe seeds the production MT state directly, with the rank-level initialization tested in the separate convergence receipt.

```bash
out=test_output/srcOrbiter/goce-normal-flux-replay
mkdir -p "$out"
g++ -std=c++17 -O2 -Wall -Wextra -Werror srcOrbiter/test/goce_normal_flux_probe.cpp -o "$out/probe"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_normal_flux_audit.py "$out/probe" "$out/analytic"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_normal_flux_audit.py "$out/probe" "$out/linked" \
  --sampler test_output/srcOrbiter/goce-normal-flux-20261221/goce-normal-flux-sampler
```

The audit reads only the inflow of a previously inspected 28 October development state. A simulation with corrected injection and clean MT provenance is required to quantify the effect on force. Legacy GOCE flight comparisons are retained as diagnostic results.
