# Design A coronal shocks · Fourth technical review

**19 December 2026** · [Draft 4.0](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md) · [Response to review 3](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v3.md) · [Previous review](DESIGN_A_CORONAL_SHOCK_REVIEW_v3.md)

**Recommendation. Retain the architecture and phase order. Resolve the Stage B energy and audit definitions before freezing DP1a.** The most consequential physical issue is the transition between boundary regimes. The corrected radial example is sound, but the rule for nearly radial fields can amplify a small disturbance by orders of magnitude. Resolve that before DP3. The remaining issues can be handled when the corresponding tests are specified.

I verified the five response-manifest entries and the other source hashes in the response. Rerunning the response script reproduced its archived output byte for byte. The examples below come from a [separate calculation](../../test_output/axisymmetric_mhd/design-a-review-v4-20261219/review_v4_checks.py) with [saved results](../../test_output/axisymmetric_mhd/design-a-review-v4-20261219/review_v4_checks.out). They test the proposed rules. No two-dimensional solver result was generated or scored.

## What the response resolves

| Prior finding | Disposition in Draft 4.0 |
|---|---|
| 1. Mass correction and ledger | **Core correction resolved.** Use one effective face flux, the matching quiet stencil and the accepted-step scale. Complete the energy and audit definitions in findings 1–2. |
| 2. Reference precision | **Partially resolved.** The new interval comparisons are sound for valid bounds and positive denominators. The claimed guarantee on pre-run precision is too strong. See finding 4. |
| 3. Conducting boundary | **Radial example resolved.** Six incoming modes at $u=250$, $a=300$, $v_A=200$ km/s have six independent constraints. The nearly parallel limit, transitions and reversal need further work. See finding 3. |
| 4. Moving the base | **Resolved in design.** Keep the local reservoir targets, the separate total and excess measurements, DR2 as primary and [V14](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L768) as a diagnostic. |
| 5. Timing | **Time sampling resolved in design.** Step localization removes the previous 15 s sampling floor. The physical width estimator remains unspecified. See finding 5. |
| 6. Split-field energy | **Sign and cancellation resolved.** The local sum and the shear control are correct. The compressive slab may also have an exact discrete identity. See finding 6. |

## 1. Choose one stored energy and reconcile the two ledgers

**Before DP1a** · [N11](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L617) · [Response §1](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v3.md#L73) · [Parent §4](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L194) · [Parent Appendix A2](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L702)

The new summation-by-parts identity works. Its meaning depends on which energy the solver stores. The [current recovery](src/meridian_solver.cpp#L353) uses gas, kinetic and magnetic energy $E$ with no gravity. The [parent specifies](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L211) storage of $\mathcal E=E+\rho\Phi$. Draft 4 applies gravitational work as a source and checks the combined balance. Both formulations can give the same result if the potential moment is consistent. Combining their updates counts gravity twice.

I used one second, left and right mass rates of $(5,4.8)$ kg/s, quiet rates $(3.1,3)$, reference rates $(3,3)$, and left, cell and right potentials $(-6,-5,-4)$ J/kg. Suppress other energy differences to isolate gravity. The effective rates are $(4.9,4.8)$, giving $\Delta M=0.1$ kg.

| Contribution | Increment |
|---|---:|
| $W(F_{\rm eff})-W(F_{\rm ref})$ to $E$ | −3.7 J |
| $\Phi_i\Delta M_i$ | −0.5 J |
| Combined increment from the face potential transfers | **−4.2 J** |
| Combined face increment plus a second work update | **−7.9 J** |

**Fix.** Keep the parent's combined energy as the authoritative Stage B variable. For the subtracted wind, integrate the outward flux $F_E-F_{E,q}+\Phi_f(F_{\rm num}-F_{\rm num,q})$ once. Define $F_E$ here as the fluid and magnetic flux excluding potential energy. Use $W$ as an independent check on the recovered $E$. For the unsubtracted wind retain the physical heating and full potential flux. Specify the same discrete potential moment for initialization, recovery, restart and the audit. If retaining the Stage A energy variable instead, explicitly amend the Stage B storage and archive convention and implement only the work update. Record the convention in the schema.

There is a second requirement in [A2 item 5](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L704). It asks for the correction as a separate term and its decay under refinement. [N11](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L628) requires the additive equilibrium term to be zero. Keep zero in the **effective** ledger. In a parallel **raw** ledger retain the signed difference between the applied update and the unsubtracted operator, using the same stencil and sources. Check that both recover the same inventory. Measure the correction to the *net operator* on smooth quiet states, since a physical quiet face flux need not vanish with mesh size. Preserve the [parent inventory and duplicate-gravity checks](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L439).

## 2. Give the independent audit something it can compare

**Before DP1a** · [Audit definition](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L688) · [Tag rule](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L606) · [V2e](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L737)

[Stage A](src/meridian_solver.cpp#L894) reduces the boundary faces to one number per quantity and stage. [Commit](src/meridian_solver.cpp#L1201) combines the stages. Those totals cannot be used for a face-by-face comparison. Even separate face totals and stage totals lose information.

Take two faces and two stages with weights already included. The rows are stages. Both arrays have stage totals $(7,7)$, face totals $(8,6)$ and unsigned throughput 14. Their sum of absolute entry differences is 4.

$$
A=\begin{pmatrix}5&2\\3&4\end{pmatrix},\qquad
B=\begin{pmatrix}6&1\\2&5\end{pmatrix}.
$$

**Fix.** Compare the independently reconstructed expected transfer with the transfer actually applied to each boundary cell, keyed by accepted step, stage, face and quantity. Accumulate $\sum |A_{nsf}-B_{nsf}|$ **before** cancellation, then use the stated $10^{-12}T$ test per quantity. Compare the signed aggregate separately with the accepted-step ledger. A streaming comparison with provisional accumulators suffices. Retain discrepancies and discard rejected trials. To catch an omission from both the update and the ledger, reconstruct from the input or an independent boundary solve upstream of the possible omission. Re-summing the same final flux array cannot see that fault. Retain the independent physical quadrature in [parent §9.4](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L362).

**Special case for tags.** The diagnostic $B_{\rm eff}=B_{\rm raw}-B_q+B_{\rm ref}$ cannot be applied blindly to independently upwinded tag rates. Let the three mass rates be $0.2,1.3,1.0$ kg/s and the left and right live fractions be $0.25,0.75$. The effective mass flux is $-0.1$ kg/s. The tag must use the right fraction, giving **−0.075 kg/s**. The [raw donor rule](src/meridian_solver.cpp#L568) gives **+0.05 kg/s** with an untagged reference. Audit tags as $C_{\rm donor}(F_{\rm eff})F_{\rm eff}$, including a sign reversal with unequal fractions. A uniform-fraction test cannot detect a wrong donor. Include this one-face test even if the first solar cap runs without tags.

## 3. Test the conducting boundary through a change of regime

**Before DP3. Highest physical risk** · [Projection and transitions](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L285) · [Response §3](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v3.md#L119) · [V3d](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L742)

The response correctly repairs the parallel six-mode case. The [supplied check](../../test_output/axisymmetric_mhd/design-a-review-v3-response-20261219/independent_checks_v3.py#L208) counts ranks at selected states. It does not solve a perturbed boundary trace through a transition. Three separate tests are needed.

### Small tilt can produce a large transverse perturbation

Keep $u=250$, $a=300$ and $v_A=200$ km/s. Tilt the field in the meridional plane, with the flow along the field. Use magnetic perturbations in velocity units at the fixed background density. There is one outgoing fast wave. Hold the reservoir fixed and perturb only the interior normal velocity by $d$. The response is a derivative at $d=0$.

For nonzero small tilt the priority rule can select $\rho,p,v_n,B_\phi$. Write $b_n=v_A\cos\theta$, $b_t=v_A\sin\theta$, $s=-c_f$. The linearized outgoing fast invariant has coefficients $1,1/s,-b_nb_t/(s^2-b_n^2),sb_t/(s^2-b_n^2)$ on $(\delta u,\delta p/\rho,\delta v_\theta,\delta b_\theta)$. With the selected targets and the conducting relation, its face value equals $d$, giving

$$
\frac{\delta b_\theta}{d}=\frac{s^2-b_n^2}{b_t(s-u)}.
$$

This diverges as the tilt goes to zero. At exactly zero tilt the rank rule correctly skips $v_n$. I checked the invariant against the primitive Jacobian and solved the scaled system independently. The two singular values in each row refer to the smallest singular value on an orthonormal incoming basis. Both choices impose the two electric conditions, density and pressure. The velocity choice also fixes $v_n,B_\phi$, the field choice $B_\theta,B_\phi$.

| Tilt | Velocity choice, smallest singular value | Velocity choice, $\delta b_\theta/d$ | Field choice, smallest singular value | Field choice, $\delta u_{\rm face}/d$ |
|---:|---:|---:|---:|---:|
| 30° | 0.2823 | −1.29 | 0.3002 | 1.1561 |
| 1° | 0.01694 | −26.1 | 0.4824 | 1.00024 |
| 0.1° | 0.001696 | −260 | 0.4829 | 1.000002 |
| 0.01° | 0.0001696 | −2,604 | 0.4829 | 1.000000 |
| 0° | Rank loss | — | 0.4829 | 1 |

The proposed conditioning floor may reject some rows. It does not by itself provide a regular approach to the axis. This matters for a localized driver that starts radial and develops a transverse field. It does not predict the actual tilt or amplification in a driven run.

**Fix.** In this six-mode neighborhood use the two magnetic targets continuously through alignment. Across other regimes, test all permitted constraint subsets on scaled variables before freezing the choice. Require compatibility, a lower singular-value limit and bounded response to an outgoing perturbation. Prescribe how adjacent choices meet. Test both field polarities and decreasing tilts down to exact alignment. The general distinction between prescribed and realizable boundary changes is discussed in [Tarr et al., equations 49–53](https://arxiv.org/pdf/2311.02281#page=33). The example above tests Draft 4's own target rule.

### A change of targets can alter a wave whose speed stays finite

[The continuity claim](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L298) holds if only the amplitude of the crossing characteristic changes. The priority rule re-solves the other amplitudes too.

Take radial $v_A>a$, normalize $\rho=a=1$, and cross $u=a$. Set the reservoir increments in density and pressure to zero, the normal velocity target to a small $\eta$, and the interior outgoing acoustic increment $w_-=\delta u-\delta p=0$. This is compatible with a conducting radial field.

- Below sonic speed the outgoing condition and pressure give $\delta u=0$. The mass-flux perturbation vanishes.
- Above sonic speed both acoustic waves enter. The targets give $\delta u=\eta$ and $w_+=w_-=\eta$. Their mass-flux increments are $(u+1)\eta/2$ and $-(u-1)\eta/2$. As $u$ approaches 1 from above, the first tends to $\eta$ and the second to zero.

The linear flux response has a finite jump even for arbitrarily close speeds. **Require a compatible transition law.** For a continuous drive, match the new target to the outgoing solution at the crossing and control the other incoming amplitudes through the transition, or derive the boundary trace from a stated reservoir Riemann problem. Specify how the chosen trace is checked against its own characteristic signs. In V3d halve the distance to each transition from both sides and measure one-sided fluxes, including a deliberately incompatible drive. Merely logging the change of set cannot certify continuity.

### Reversed flow also requires a consistency test

For $u=-250$, $a=300$, $v_A=200$ km/s and a radial field, only the forward acoustic mode enters. It cannot change either tangential electric condition. An outgoing transverse velocity perturbation with zero transverse magnetic perturbation gives a nonzero electric residual. With one density target the incoming matrix has rank **1 of 1** and the augmented system has rank **2**. There is no solution.

Require a scaled residual test for the mandatory equations in addition to rank and conditioning. Specify this deep reversal as an expected refusal if unsupported. Keep a separate supported shallow reversal test. At setup enforce the full vector equality $v_n\mathbf B_t=B_n\mathbf v_t$. Parallel tangential vectors alone do not enforce the required magnitudes.

## 4. Distinguish a reference estimate from a guarantee

**Before freezing the corresponding rows** · [Scoring rules](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L700) · [Response §2](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v3.md#L92)

The formulas for lower and upper orders work for positive intervals. The $0.1155$ factor holds for a **measured** pair with $d_c=4d_f$. At planning time the true pair may be second order and the measured pair may differ.

Let the exact value be zero, true candidate errors $4d,d$, and one shared reference $-0.1d$ with a valid bound $0.1d$. The measured discrepancies are $4.1d,1.1d$. The draft's own lower order is $\log_2(4/1.2)=1.737$, below 1.8. The decision is unresolved. With opposite signed candidate errors $-4d,d$, it falls to **1.663**. Neither is a failure of the candidate method.

To guarantee a decision for a true second-order pair at $d=d_{\min}$ under arbitrary allowed errors, budget once for displacement of the measured discrepancies and once for their interval widths. For equal bounds a sufficient worst-case condition is

$$
\frac{4d-2\epsilon}{d+2\epsilon}\ge 2^{1.8},
\qquad
\frac{\epsilon}{d}\le\frac{4-2^{1.8}}{2(1+2^{1.8})}=0.05776.
$$

**Fix.** Use $0.05d_{\min}$ where that guarantee is required, or keep $0.1d_{\min}$ as a starting target with a predeclared refinement rule. For [V3b](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L740) the former means $5\times 10^{-6}$ in pulse units. **Keep the 52 km V8 figure as a planning target.** V8 only asks for separation. Decidability depends on the actual gap. With two equal 52 km bounds the measured gap must exceed 104 km. [Risk 11](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L883) should avoid promising a decision from that budget alone.

The proposed factor of three remains an estimate. For a constructed reference sequence $(0.216,0.204,0.201)L$ converging to a biased value $0.2L$, the differences show exact second order and yield $0.009L$ as the estimated allowance. Against true value zero a candidate at $1.1L$ would appear to pass at $0.908L$. Freeze which rows require certified bounds. For empirical estimates require independent checks of common bias and label the evidence accordingly. Do not call a refinement estimate a proven bound.

For implementation, compare nonnegative error endpoints directly against $2^{p_0}$ times the fine endpoints. Treat the all-zero case as an identity or an unresolved order, never a measured slope. The [response example](../../test_output/axisymmetric_mhd/design-a-review-v3-response-20261219/independent_checks_v3.py#L187) currently maps every nonpassing magnitude to FAIL. Add an overlap fixture, for example $d=0.95L,\epsilon=0.1L$. Record unresolved as a reason under the [existing status vocabulary](include/amps_mhd/result_row.hpp#L12). A missing required reference warrants SKIP. A measured failure of an explicit resolution requirement, including the V12b envelope, remains FAIL.

## 5. Freeze how the tracker measures angular support

**Before DP4a** · [Onset definition](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L462) · [Accepted-step sampling](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L486) · [V9d](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L760)

Keep the new per-step test. I recover about 2,581 km for two ideal brackets at 2,500 km/s in the costing example. This covers the time sample alone. The width definition still permits an implementation that counts the cells whose centers qualify, then sums their full widths.

**A proposed additional V9d fixture.** Use a symmetric off-axis patch growing continuously at $0.005^\circ$/s in full width. It persists through the measurement. Its center lies one eighth of a coarse cell beyond a cell center. The mesh spacing is $h=180^\circ/512$. The true $3h$ threshold is reached at 210.94 s. With continuous time and exact pointwise classifications, the third-nearest center enters the patch as follows.

| Angular mesh | Full width at third center | Apparent onset |
|---|---:|---:|
| Original | $2.25h$ | 158.20 s |
| Shifted by half a cell locally | $2.75h$ | 193.36 s |

The spread is 35.16 s, equivalent to **52,734 km** at 1,500 km/s. It exceeds the 34,785 km budget without any front-position error. This is a counterexample to one possible width estimator. Draft 4 has yet to choose one.

**Fix.** Define angular endpoints using the margins that control eligibility. Bracket each edge between the last resolved admissible and the adjacent resolved inadmissible sample. Allow interpolation only for a continuous, resolved margin on a single tracked patch with a checked error estimate. Do not bridge gaps or combine separate branches. Propagate endpoint uncertainty into the earliest possible and first certain $3h$ crossing, then apply persistence and the existing outer envelope. Define the shifted mesh with both polar faces fixed. Exercise slow and fast growth, both phases and a masked edge. Keep the 60 s, $0.05R_\odot$ and 20 s criteria unchanged. A missing earlier interval can still enlarge or censor the bracket even when every accepted step was sampled.

## 6. Separate exact induction identities from truncation-error tests

**Before DP6** · [N3](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L538) · [V5d](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L750) · [Cell field](include/amps_mhd/meridian_mesh.hpp#L173) · [Discrete curl](src/meridian_solver.cpp#L831)

The corrected sign and a nonzero exchange are necessary. Nonzero exchange does not ensure a measurable truncation error. In a Cartesian slab take uniform $B_0$ along $x$, compression varying along $y$, and the same accepted edge voltages for the magnetic update and the energy transfer. In unit geometry the stencil gives

$$
\Delta C_j=-\frac{B_0}{\mu_0}(\mathcal V_{j+1}-\mathcal V_j),
\qquad
H_j=+\frac{B_0}{\mu_0}(\mathcal V_{j+1}-\mathcal V_j),
$$

where $\mathcal V$ includes the time weights. The identity holds for any voltages and hence also a compressive wave. My periodic sinusoidal stencil gives $\sum |H|=4$ per strip and $\eta=0$ at 512, 1024 and 2048. A slope from these values is undefined. Finite precision may leave only rounding noise.

A single sign fault can also disappear in the aggregate. Repeating the strip over $N$ rows and $N$ steps gives denominator $4N^2$. Reversing a unit transfer in one cell on one step adds 2 to the numerator. At 1024 this gives **$4.77\times10^{-7}$**, well below $10^{-3}$, and the ratio decreases as $N^{-2}$ for the same fault schedule.

**Fix.** Derive the proposed discrete identity before seeing output, as N3 requires. For stencils with algebraic cancellation, require a local rounding bound and agreement with an independently calculated physical transfer. Retain the $10^{-3}$ ceiling and order 1.8 on a configuration with a demonstrably nonzero leading discretization error. Specify that configuration before launch, including how the energy flux actually applied is compared to the constrained-transport voltage. Test the reversed transfer locally in the affected cell and step. A separate wave-speed and amplitude test remains necessary because identical wrong voltages on both sides can cancel.

## Worksheet and immediate actions

| Decision | Recommendation |
|---|---|
| DA-01, DA-03, DA-04, DA-07 | Retain the controlled axisymmetric domain, both poles, AM0 then anchored AM1, and the matched extension. Keep AM2 separate. |
| DA-02, DA-05 | Accept the reservoir concept and DR2-first sequence. Revise transitions and conditioning before DR1 qualification. Keep V14 diagnostic. |
| DA-06, DA-11, DA-12 | Keep the independent offline export, the synthetic-only continuation and the current exclusions. No event, SEP or production claim follows here. |
| DA-08, DA-10 | Keep the generic N11 work in DP1a, subject to [the Stage A report and Stage B decision](DECISIONS.md#L218). Incorporate findings 1–2 into the pre-run contract. Retain the later mixed-stencil and restart checks. |
| DA-09 | Keep V10 diagnostic. Resolve the uncertainty rules and identity cases in findings 4 and 6. |
| DA-13 | Retain the physical limits and accepted-step clock. Add the angular-support fixture before the pilot. |

Two editorial fixes will help implementation. The [change table](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L34) names V2g, but the test table ends at V2f. Also qualify [“before any 2-D output”](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L763) by phase. Freeze the 1-D positive control and DR2 parameters before DP4a's first 2-D pilot output, as the [work order](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md#L842) intends. Earlier Stage A and DP3 output has separate gates.

## Evidence and reproduction

The checkout was based on `1dfd438956573b8a6c1a6e4e0f576d3069299258`. The MHD directory was untracked. The review package preserves the reviewed bytes, a relative-path manifest and the calculation scripts. The proposal, response, decision record and solver were left unchanged. The review is independent technical advice and does not grant approval under DECISIONS items 20–23.

| File | SHA-256 |
|---|---|
| [Draft 4.0](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md) | `967a9a5ed8c3926448705089848fd076517ed3684b5be0c9453a701bbd1f1f33` |
| [Response 3](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v3.md) | `5087374833b211668cbbcca361873705e208c3f78d06068d2ef00ade2b3f1ba6` |
| [Previous review](DESIGN_A_CORONAL_SHOCK_REVIEW_v3.md) | `c9ed951da427c4bac3755006b3fd6622136cafc288b5bea24c23c74485270a85` |
| [Meridian solver](src/meridian_solver.cpp) | `495978b8dd3dfa477f307d78e1e38c76096fb9cdf04d86c128f180a3fd813e19` |

Run from the AMPS checkout or the extracted package. The byte comparisons were checked with Python 3.8.10 and NumPy 1.17.4. Different numerical libraries may change the final printed digits.

```bash
set -eu
base=test_output/axisymmetric_mhd
response=$base/design-a-review-v3-response-20261219
review=$base/design-a-review-v4-20261219
out=$(mktemp -d)
/usr/bin/python3 -I -B "$response/independent_checks_v3.py" > "$out/response.out"
/usr/bin/python3 -I -B "$review/review_v4_checks.py" > "$out/review.out"
cmp "$out/response.out" "$response/independent_checks_v3.out"
cmp "$out/review.out" "$review/review_v4_checks.out"
```
