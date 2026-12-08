# Proposed magnetic reconstruction library for full-orbit ECSIM

## Decision and scope

Keep magnetic diffusion off by default. An application that transports both a bow-shock front and Alfvén waves needs two properties at the *same* settings. It must reduce ringing at a sharp gradient and preserve the amplitude, phase and polarization of resolved waves. A useful comparison library would let AMPS change the face reconstruction independently of the speed, timestep treatment and field solver. Its first consumer would be the existing experimental uniform-periodic, full-orbit magnetic EMF. The scalar library, startup interface and independent selective-midpoint trial are implemented. Application qualification follows the gates below. Current executable settings are documented in [SETTINGS.md](SETTINGS.md).

The periodic front has a continuously differentiable, finite-width magnetic transition set at initialization. Vacuum Maxwell evolution supplies a known transported profile. A solar-wind shock additionally needs the correct particle compression, momentum flux and energy partition. Passing this front would qualify only the transport comparison. The complementary test launches a cold circularly polarized plasma wave. [Linked test contract](../../../test/srcGCUniformOscillation/FO_FRONT_WAVE.md)

## Spatial algorithm and ownership

For direction d, let b_i be one component of the cell-centred magnetic field in solver units. Write l=b_i−b_(i−1), r=b_(i+1)−b_i. Return a slope increment s_i with units of B. At face i−1/2 set b_L=b_(i−1)+s_(i−1)/2, b_R=b_i−s_i/2 and j=b_R−b_L. Constants have j=0. Linear profiles have j=0 for the linear-exact limited methods; piecewise constant retains the first difference. Use the same face once for all corners that share it.

| Method | Definition of s_i | Role |
|---|---|---|
| Piecewise constant | 0 | Reference with the greatest smoothing of a resolved monotone gradient among these options. AMPS already provides the lagged and constant-coefficient midpoint forms. |
| Minmod | sgn(l) min(\|l\|,\|r\|) for equal nonzero signs, otherwise zero | Existing production experiment and regression anchor. Limiting Cartesian components separately can create harmonics in a circular wave. |
| Monotonized central (MC) | minmod of 2l, (l+r)/2, and 2r; any sign disagreement gives zero | First new **offline** comparison. Usually retains more slope on smooth ramps. Measure front overshoot as well as wave purity before adding a runtime choice. |
| Van Leer | 2lr/(l+r) for equal nonzero signs, otherwise zero | Optional comparison if MC and minmod show distinguishable tradeoffs. Use a scaled harmonic mean to avoid overflow. |

For each corner construct E_u=Σ_d (a_d/2c) e_d × average_4(j_d). The average uses the four transverse faces of the same direction. Advance B with −c Δt C(E_mid+E_u), where C is the native corner-to-centre curl. The particle mover gathers E_mid. The implicit Ampère equation must see the corresponding magnetic increment at its own time level. Applying this correction a second time to the particle gather or directly smoothing B after Faraday changes the work and divergence equations. Keep the native curl null-mode control.

On a uniform mesh use one owner per cell and lower corner. Publish B, compute and exchange owner slopes, compute and exchange owner jumps, then assemble the corner EMF. This allows a four-cell face stencil to use successive one-neighbour exchanges. Batch by direction only after verifying byte counts against the existing field-only plan. Rebuild topology caches after repartition. The field solver must cache the same lower-corner E that the halo actually publishes.

## Library interfaces and experimental extensions

* Factor a pure scalar slope and face reconstruction into a small header under src/pic/ecsim. A method enum selects Constant, Minmod, or MC. A face function takes the two centre values and their already computed increments, and returns the left state, right state or signed jump. The numerical kernel owns no mesh, MPI state or units conversion. Keep the existing public MagneticDiffusion::Configure interface as a compatibility entry point.
* Configure **spatial method**, **speed policy**, **time treatment**, and optional **sensor** separately. Validate allowed combinations once before the first solve. Initially support fixed nonnegative a_d/c, the existing old-time methods, and the existing constant-coefficient midpoint method. Reject unsupported combinations explicitly. Both deck selection and API selection must resolve to one effective configuration. Emit the requested and effective choices, coefficients, limiter activation, extrema and Courant bound in the run receipt.
* Use scalar increments componentwise for reproducing established methods. In a second experiment allow one scalar sensor shared by the two transverse components; a coordinatewise limiter can select different nonlinear coefficients as a circular vector rotates. Test rotation covariance by rotating the initial polarization continuously about the direction of propagation. A sensor of |B| alone would miss a rotation at constant magnitude. A candidate based on vector differences must be invariant to a uniform guide offset and to a rotation of the transverse basis. Define dimensionless normalization and the zero-denominator branch before any run.
* Set the first comparison speed explicitly. A local bulk-flow speed suppresses correction in vacuum and in a stationary plasma, and would change the question answered by the front/wave pair. Qualify any bulk-speed policy separately on transported plasma, including sparsely occupied cells. Retain the explicit Courant check Σ_d a_d Δt/h_d ≤ 1 for the existing lagged operator.

## Signed work and a selective midpoint experiment

Use the discrete volume inner product. With B_mid=(B_new+B_old)/2 and an adjoint-compatible periodic curl, the extra magnetic work is

    W_u = −(c Δt / 4π) <C† B_mid, E_u>.

A lagged jump depends on B_old. Even monotone reconstructed face states do not fix the sign of this inner product for an implicit fast wave. Keep the old-field and field-change terms in the ledger and retain the known positive-work counterexample. A one-dimensional limiter property is insufficient to establish a multidimensional electromagnetic energy bound.

If the physical tradeoff warrants another time treatment, first prototype E_u=K^n C†B_mid with a nonnegative scalar at each corner (or a symmetric positive-semidefinite tensor in the volume inner product). Use the **old** fields only to select and freeze K during that solve. K has units of length in Gaussian field units with E and B in the same units. The resulting work is −(c Δt/4π)‖(K^n)^(1/2) C†B_mid‖². This is a distinct discretization; reproducing the scalar MUSCL face jump is a separate question. Test whether a shared smoothness sensor activates strongly at both compressive and rotational fronts while preserving smooth circular waves. A variable K generally does not commute with C or C†. Use a coupled E/B midpoint reference on a small mesh, or a converged scheme with both original equation residuals checked. Reusing the constant-κ elimination without a fresh derivation would invalidate the work claim.

## Acceptance and implementation order

1. Establish the native operator on one and four ranks using the owner/stencil audit and the two-step exact vacuum update. Independently compare all component histories in the three-period cold-wave test.
2. Before introducing a new solver setting, test scalar methods on constants, affine ramps of both signs, extrema, signed steps and periodic sine waves. Check sign reversal, field offsets, reflected indices, face orientation and finite inputs. Run the nonlinear real-space reference at both h and both Δt on the frozen front/wave pair. Compare a rotated circular launch and the generated harmonic spectrum. Select a candidate only if it can address the observed failure; a lower fundamental damping rate alone is inadequate.
3. If the offline candidate meets the paired physical gates, implement one new opt-in method. On one and four ranks repeat the linked reference checks, the off-history negative control, signed work, energy, divergence and independent time/grid refinement. Keep the existing twofold overshoot, one-coarse-cell width, 2% wave amplitude/phase and 0.4% purity/support limits. An off arm below the ringing floor cannot establish suppression. Compare wall time and exchanged bytes; numerical agreement on two ranks/layouts alone cannot establish scalability.
4. Before planetary use, add a transported **plasma** front with independently specified pressure/current balance and a shock benchmark with independently specified upstream/downstream states. Measure particle heating by species, momentum and energy fluxes, and wave transmission. A vacuum characteristic gives no bound on ion or electron heating.
5. For physical walls or an embedded sphere, specify which data exist on each fluid-side face and how physical boundary or surface conditions supply the EMF. Count every reduced-order face and include boundary Poynting flux in the work ledger. For AMR, match the line-integrated edge EMF across coarse/fine faces, verify the discrete divergence identity and run both directions of an oblique wave crossing. Keep bounded, body and refined-mesh use experimental until those tests pass.

## What the comparison establishes

At the frozen a_d/c=1/8, lagged minmod reduced the coarse front overshoot from 6.322% to 4.656% of the magnetic jump. The gate requires at most 3.161%. At the same spacing, the largest fundamental amplitude loss fell from about 4.7% per period with constant midpoint diffusion to 0.376% with lagged minmod. Single-mode distortion across fields and species nevertheless reached 1.73%, above the 0.4% limit. All generated transverse profiles, including harmonics, agreed with the nonlinear discrete reference within 2.3×10⁻⁹ of their respective launch amplitudes across the two grids and timesteps. This comparison changes both reconstruction and time treatment; the discrete reference isolates the behavior of the actual combined method. [One-rank results](../../../test_output/gc_pic/fo-reconstruction.KSicIlf1/minmod1/result.json) · [Four-rank results](../../../test_output/gc_pic/fo-reconstruction.KSicIlf1/minmod4/result.json)

Holding the old-field time treatment, speed and grid fixed, the **offline MC forecast** gives 5.043% coarse front overshoot, 0.053% maximum wave loss per period and 0.322% maximum distortion at the coarse base timestep. All three resolvably ringing front points miss the twofold reduction. The second-order spatial reconstruction improves the wave, but changing the slope formula alone at this coefficient is a poor candidate for the joint requirement. Use MC as a low-dissipation reference. Give the next development budget to the shared, rotation-invariant sensor and the signed-work midpoint prototype above. Compare against both a rotational discontinuity and a compressive gradient, and predeclare the sensor law and speed before scoring. Leave solar-wind production defaults off. [Reproducible MC forecast](../../../test_output/gc_pic/fo-reconstruction.KSicIlf1/mc-preview.json)

## Frozen first selective-midpoint trial

On the original axial periodic card define the three adjacent centre-field increments at a corner as u=B_(i−1)−B_(i−2), v=B_i−B_(i−1), w=B_(i+1)−B_i. Use both transverse components as one vector. Freeze

    χ_i = |w−2v+u| / (|w|+2|v|+|u|),     K_i = (h/16) χ_i

at the beginning of each step. The norm is Euclidean. For zero denominator set χ=0. The triangle inequality gives 0≤χ≤1. The denominator and the numerator are invariant to rotations and a uniform magnetic offset. For a sampled circular wave with angular increment kh, χ=sin²(kh/2) everywhere. The maximum speed a/c=1/8 and all other sizing are those of the previous card. There is no fitted activation threshold.

Use a direct periodic two-field midpoint solve with both cold species on the wave card. Compute the residuals of Ampère, Faraday and each velocity equation independently in physical space. Require each normalized residual, the accumulated field-plus-particle energy ledger error and the rotated-copy discrepancy to be below 1e−10. Measure the physical front width and overshoot and the wave amplitude, phase and distortion with the original gates on both grids and timesteps. Numerical controls include zero sensor on constants and affine data away from the seam, the circular-wave sensor formula, a discontinuous-coefficient case that detects reversing curl and coefficient order, and a negative-semidefinite work check on every step. Launch an additional constant-magnitude rotating front B_y+iB_z=exp(i π f/2) with E=−iB. Its exact vacuum solution translates at c. Check resolved nonzero activation and energy loss on both front types and compare rotated copies at angle 0.37 rad. Report errors against the exact translated vector profile for the rotational front. No planetary shock or kinetic validation status is assigned to these manufactured controls. A candidate missing the paired physical gates remains in the offline evaluator.

### Implemented trial and decision

The scalar library and file/API dispatch are active in AMPS for lagged constant, lagged minmod and constant midpoint. The library exposes MC slopes for independent comparisons. The vector sensor is also available as a standalone C++ numerical kernel. The independent axial reference freezes the coefficient at B_old and solves Ampère, Faraday and the cold species simultaneously for the midpoint fields. This yields a definite magnetic work sign. An old-time sensor can still introduce a first-order time error in a nonlinear coefficient; the energy identity alone cannot certify temporal order. [Scalar kernels](magnetic_reconstruction.h) · [Vector sensor](magnetic_sensor.h) · [Coupled reference](../../../test/srcGCUniformOscillation/oracle/fo_selective_midpoint.py)

| h | Timestep factor | Native front overshoot | Selective midpoint | Maximum wave loss per period |
|---|---:|---:|---:|---:|
| 1 | 1 | 6.322% | 5.229% | 0.0464% |
| 1 | ½ | 5.314% | 4.192% | 0.0466% |
| ½ | 1 | 2.089% | 1.890% | 0.00582% |
| ½ | ½ | 0.00115% | 0.00479% | 0.00585% |

All twelve numerical control groups passed. All four waves passed, three resolvable fronts failed the twofold reduction, and one native front rang below the selection floor. The sensor activated on the constant-magnitude rotating front and gave negative net work at all four settings. Its initial peak activation was 0.371 on the coarse rotational front and 0.370 on the coarse compressive front; the coarse circular wave gave 0.00961. The largest scaled original-equation residual was below 1.0×10⁻¹⁴, the accumulated energy defect below 2.1×10⁻¹⁴, and the rotated-copy discrepancy below 3.5×10⁻¹⁴. Keep this candidate in the reference evaluator. Planetary shocks, body boundaries and AMR remain open application gates. [Trial metrics and decisions](../../../test_output/gc_pic/fo-selective.ZcGJRsNw/selective-final.json)

A stronger activation (8χ/(1+7χ)) with (a/c=1/8) and (1/4) failed
the same offline gate. For the smaller cap, three resolvable fronts
retained 57–70% of the native overshoot. For the larger cap only the
coarse half-step front reached the target, retaining 47%. The fine-grid
base-step circular wave exceeded the rotation bound at both caps.
At the larger cap it also put 2.58% of its normalized amplitude outside
the fundamental, above the 0.4% purity limit. Both candidates remained
dissipative in the measured energy balance. Neither qualified for a linked
trial. [Frozen offline card](../../../test_output/gc_pic/fo-three-local.4amDN8Vl/p2/card.md) · [Results](../../../test_output/gc_pic/fo-three-local.4amDN8Vl/p2/result.json)

## B-P2 magnetic feedback and transported-front decision · 8 December 2026

The periodic reference now differentiates the full magnetic, electric and cold-species update. Let $x$ hold corner $E$ and centre $B,v_e,v_i$, let $C$ map corner to centre, and let $L$ include the magnetic block $-C\,\mathrm{diag}(K^n)C^\dagger$. On one push $y-x=\Delta t L(K^n)(x+y)/2$. Perturbing the actual state changes the chosen diffusivity as well as the evolved fields. For an old-field selector its tangent satisfies

$$
(I-\Delta t L/2)\,\delta y
=(I+\Delta t L/2)\,\delta x+
 \Delta t\,(\delta L)\,(x+y)/2 .
$$

The additional magnetic row is $-\Delta t C[(\delta K)\, C^\dagger B_{1/2}]$. Both real components of the complex transverse representation enter $\delta K$. A finite-difference test of this term excites the same near-grid perturbation seen in the old failing circular-wave runs. The eigenvalue calculation uses the discrete *damped* circular carrier and removes its phase advance. Physical amplitude gives the stability criterion. A constant magnetic perturbation has exactly unit gain and appears to grow relative to the damped carrier. Positive dissipation of total energy remains compatible with transfer from the carrier into a side mode. [Jacobian, neutral-mode control and signed probes](../../../test/srcGCUniformOscillation/oracle/fo_magnetic_feedback.py)

The new trial fixed $a/c=1/4$ and the activation before looking at its scores. With $s(t)=u^2(3-2u)$, $u=\mathrm{clip}(t,0,1)$, and $p=1/1024$, it used $f(\chi)=p\,s(\chi/p)+(1-p)s[(\chi-1/64)/(1/8-1/64)]$. The flat part has a positive diffusion coefficient and zero slope for both resolved wave grids. All four wave rows passed the physical and absolute-growth checks. The largest measured absolute spectral radius was $1+6.2\times10^{-15}$ against $1+10^{-7}$. All 32 signed probe checks passed. With a shared varying $K$, a one-corner placement error raised the independent Faraday residual to 0.00186, compared with an original-equation residual below $10^{-14}$ on the correct update. [Frozen test card](../../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/p2/card.md) · [Full results and spectra](../../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/p2/final/feedback.json)

| Grid and step | Native overshoot | Candidate overshoot | Fraction of native (limit 50%) | Added width in coarse cells (limit 1) |
|---|---:|---:|---:|---:|
| Coarse, base | 6.322% | 3.561% | 56.33% | 1.0775 |
| Coarse, half | 5.314% | 2.778% | 52.27% | 1.0384 |
| Fine, base | 2.089% | 1.668% | 79.84% | 0.3954 |
| Fine, half | 0.00115% | 0.1235% | Native below ringing floor | 0.2385 |

The offline candidate **FAILS** the paired decision. Removing the feedback on the two circular carriers improved wave purity and stability, but every resolvably ringing front missed the suppression requirement. At the finest timestep the candidate also introduced visible ringing into the quiet native case. The below-floor suppression comparison keeps its original **SKIPPED** verdict. All twelve equation, work and rotation control groups passed. The linked trial is **SKIPPED** at the offline predecessor. The plateau law is available in the numerical reference. Production magnetic diffusion defaults to off. [Original physical gates and replay commands](../../../test/srcGCUniformOscillation/FO_FRONT_WAVE.md)
