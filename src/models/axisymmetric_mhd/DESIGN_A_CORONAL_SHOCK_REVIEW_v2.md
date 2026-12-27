# Design A coronal shock proposal · Second technical review

**19 December 2026 · [Draft 2.0](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md) · [Response to the first review](DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v1.md)**

**Recommendation — retain the architecture and revise the qualification plan before approving the runs.** The main physical corrections are sound. V2 distinguishes a compression from a fast shock, separates the quiet corona from the eruption, corrects the outer characteristic speed and limits the deliverable to an offline record. I would proceed with the general-purpose solver design. I would withhold approval of the proposed test sequence and formation-time claim until the items below are resolved.

The most consequential remaining issue for **implementation** is that Stage B needs the quiet-state interface before the phase scheduled to supply it. For **physics**, the outer-boundary experiment can change the very wind it is intended to hold fixed. For **interpretation**, the first persistent resolved patch can be later than the first physical shock. Report the distinction explicitly.

| Decision point | Required change | Where to check it |
|---|---|---|
| Before Stage B's pulse test | Move the shared quiet-state interface ahead of its first use | Finding 1 |
| Before freezing DP2–DP3 tests | Define usable ledger and reference scales, consistent tracer transport and boundary constraints | Findings 2–4 |
| Before the extension and formation runs | Preserve the overlap equilibrium, define temporal and spatial resolution and handle missing coverage | Findings 5–6 |
| Before DP7 release | Separate the offline record from any successful extrapolation | Finding 7 |

I verified the local seven-entry evidence manifest, reproduced both revised Python outputs byte for byte, and ran independent scalar calculations. I did not execute the two-dimensional solver, a particle model or an event comparison. The [current status](STATUS.md#L5) and [decision 20](DECISIONS.md#L218) still govern Stage A scoring and the separate Stage B decision. This review grants neither.

## 1. The release sequence has circular dependencies

[§9, DP0–DP8](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L589) · [§10, risk 7](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L633) · [Stage B pulse test](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L310)

DP1 requires Stage B evidence. Stage B must launch a perturbation with equilibrium subtraction enabled. The [current initializer](src/meridian_solver.cpp#L1043) stores the initial operator, and [the integrator](src/meridian_solver.cpp#L1097) subtracts it. Both the [implementation note](STATUS.md#L402) and v2 correctly identify the problem. DP2 still owns N11 and cannot begin until DP1 passes.

There are two more ordering conflicts. DP2 asks for V1 and V2d before DP3 provides the ambient, boundary rules and independent references. DP4 requires V12, which names all of V8 and V9. V8c belongs to DP6 and V9b is assigned to DP7. The curved-surface extraction test is precisely the test needed *before* trusting the localized onset in DP4.

**Repair the dependency table in place.**

| Order | Deliverable | Release evidence |
|---|---|---|
| DP0 | Stage A report, decision on the shared interface with the Stage B go-ahead | Frozen scope, expected rows, source and reference identities |
| Early DP1 | Minimal generic N11, including restart identity, before Stage B uses subtraction | Quiet equilibrium, successful small-pulse launch and deliberate wrong-reference rejection on the Stage B wind |
| End DP1 | Stage B and inventory of interfaces actually exercised | Existing Stage B gates unchanged |
| DP2 | N4/N5 and independent robustness controls | V4, with the generic N11 regression repeated |
| DP3 | AM0/AM1 inputs, N9 and the radial, quadrature and boundary references | V1–V3, including V2d on AM1 |
| Early DP4 | N12 and independent Cartesian and curved-surface fixtures | V9a–c before localized scoring, plus the 200-step timing pilot before the campaign |
| End DP4 | DR2, DR1, radial controls, localized comparison | V8b, V8a, V12 and full V11 measurements. Explicitly exclude V8c from this dependency |
| DP6 and DP7 | Magnetic tests on their own path. Offline writer after verified tracking | V5 and V8c for the magnetic path. Separate export and continuation results for DP7 |

Move the response's N11 details into the normative proposal. Store the quiet operator with quiet source and boundary callbacks, including magnetic faces and edge voltages. Restore it from the original quiet identity on restart. Never rebuild it from the checkpoint's disturbed state. Freeze each phase's references **before that phase's first output**. DP4 is too late for DP2–DP3 controls.

## 2. A correct implementation can fail the new scoring conventions

[§7, lines 503–510](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L503) · [Current ledger implementation](src/meridian_solver.cpp#L1276)

**Zero initial inventories.** The proposed scale is the initial domain total. AM0 initially has zero momentum. A DR1 tracer initially has zero mass and then enters at the base. Signed momentum or magnetic flux can cancel globally. Multiplying zero by the stated relative tolerance demands exact zero even after finite transfers. Dividing by this scale gives an undefined diagnostic.

Use the existing ledger's sum of absolute operands for each conserved quantity. In symbols, with accumulated boundary, source and equilibrium adjustments $B,S,K$,

$$
R=I_f-I_0-B-S-K,\qquad
D=|I_f|+|I_0|+\sum_j(|B_j|+|S_j|+|K_j|).
$$

Use $|R|\le\epsilon D$ with the original $\epsilon$. Require exact zero when **all** scale operands vanish. Specify the index $j$ to match the increments actually accumulated. For V3c, independently integrate the realized face fluxes by face and stage, check inflow and outflow separately and compare with the ledger. Copying the same net flux accumulator into both sides of a test cannot detect cancellation. Keep the [parent CT normalization](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L441) separate. Test a zero-start tracer and a case with equal and opposite transfers, then deliberately omit one contribution.

**Reference limits.** The new universal multiplier of $10^{-3}$ gives V4c a reference budget of $10^{-16}$ in normalized units for the $10^{-13}$ comparison. This is smaller than the spacing between binary64 values just above one. It requires genuinely independent higher precision or an exact identity for general data. V8's 0.5% radius gate at 1.5 solar radii implies only **5.22 km** of reference uncertainty against **5,218 km** of candidate allowance. The reference may be expensive even if the MHD run is affordable.

Freeze a row-by-row oracle table. Distinguish exact identities, high-precision analytic values and numerically refined references. For the latter include the reference error in the decision and demonstrate the proposed accuracy before launching the candidate. Define the outcome when an order is unmeasurable under the 100-times rule. Use an independently specified exactness check for exact cases and otherwise report unresolved order. Keep an evaluated tolerance miss as a failure. Require V4c's forced recovery path to execute and score it separately from whether the unforced blast naturally needed correction.

## 3. Equilibrium subtraction must preserve a uniform material tag

[§5, N5 and N11](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L440) · [Face mass and tag transport](src/meridian_solver.cpp#L562) · [Stage update](src/meridian_solver.cpp#L1105)

This is a conditional defect mechanism worth testing before adapting the current subtraction. For an initially untagged quiet wind, the stored quiet tag rate is zero. Its discrete mass rate need not be zero in every cell. Consider a uniform, fully tagged region with equal raw mass and tag increments $\Delta M$. If the update subtracts a quiet mass increment $\Delta M_q$ only from mass, the new fraction is

$$
C'=\frac{M+\Delta M}{M+\Delta M-\Delta M_q}.
$$

With $M=1$, $\Delta M=10^{-3}$ and $\Delta M_q=10^{-8}$ this gives **1.00000000999**. Opposite sign silently dilutes the parcel. The numbers are a constructed algebraic control. The actual quiet residual in Design A has yet to be measured. Repeated step halving can reduce the single-step violation while leaving the cumulative drift.

**Fix.** Either demonstrate exactly balanced quiet mass transport, or use a shared well-balanced face mass flux for continuity and passive transport. For AM1 one option is the numerical flux minus its quiet numerical value plus the exact steady face-integrated mass flux. The analytic contribution has zero net divergence in each cell. Upwind the tag using this same effective flux and its sign, including during fallback. Use that flux consistently for the boundary and gravity budgets. Retain the total injected parcel and the excess over ambient as distinct quantities, as in [parent §9.4](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L362).

**Check.** Advect constant fractions 0, 0.4 and 1 through a nonuniform quiet wind and a driven region with matching inflow. Repeat with a local flux correction and restart, require fraction preservation and global tag balance, and catch the one-sided subtraction above. Include a nonuniform tagged parcel so that a frozen tracer cannot pass.

## 4. Make the driven boundary compatible with the electric field

[§4.4](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L243) · [V3a–d](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L522)

The 4 → 5 → 7 count is correct for the stated parallel, magnetically dominated example. Once the field at the base tilts, the Alfvén and fast speeds split. For local $a=185$ km/s, $v_A=506$ km/s and a 30° angle to the radial normal, the slow, normal Alfvén and fast speeds are **157.3, 438.2 and 515.3 km/s**. At 480 km/s six characteristics enter. Add the 4 → 5 → 6 → 7 case and its reversal. At parallel propagation with $a>v_A$ it is the slow and Alfvén speeds that coincide. At a purely tangential field more modes can be neutral at rest.

More importantly, a reservoir projection and a perfectly conducting base can prescribe different incoming amplitudes. For positive radial $B_n$ take a linear transverse perturbation $b=\delta B_t/\sqrt{\mu_0\rho}$ at a sub-Alfvénic inner face. With coordinates increasing radially outward, $w_{\rm out}=\delta v_t+b$ travels toward the base and $w_{\rm in}=\delta v_t-b$ travels into the grid. Zero tangential electric field gives $\delta v_t=M_A b$, hence

$$
\frac{w_{\rm in}}{w_{\rm out}}=\frac{M_A-1}{M_A+1}.
$$

The quiet example gives **−0.99256**. Taking zero incoming transverse amplitude from an undisturbed reservoir would instead give zero reflection. Either implementation could hold the stored radial magnetic flux fixed by overriding the boundary voltage. V3a alone cannot discriminate them. This example uses the local linear limit of the [characteristic formulation cited in v2](https://arxiv.org/abs/2311.02281).

**Fix.** State whether DR1 keeps the base conducting. I recommend retaining it for DR1, solving for incoming transverse amplitudes subject to $v_n\mathbf B_t-B_n\mathbf v_t=0$ and applying reservoir targets only to the remaining independent modes. Use the same physical state for the Riemann flux, both tangential electric components and the induction update. A prescribed azimuthal loop voltage alone covers only one component. Freeze treatment of rank loss, reversal and incompatible reservoir data. A different electric-field drive would need a separately declared energy and magnetic-flux history.

**Check.** V3c should recover the amplitude above, reverse field polarity with the appropriate characteristic convention, and detect a reservoir-only fault. Include the six-incoming case in V3d and test the transitions at both RK stages. For the sub-slow base distinguish incident waves from advected entropy introduced at the inflow. Check the energy and tag fluxes realized by the face solve, since the requested reservoir history may differ from the realized history.

## 5. Preserve the manufactured wind when moving the outer boundary

[AM1 pressure and heating](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L203) · [outer-domain check](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L272) · [V12](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L542)

The corrected 20-radius margin is sound. There is a separate experimental control issue. The pressure is an integral from the sample point to the **end of the domain** plus $p_{\rm out}$. Resetting the same temperature at a new outer radius shifts the pressure throughout the overlap. A constant pressure offset also changes the manufactured heating by $\gamma\Delta p\,\nabla\cdot\mathbf v/(\gamma-1)$.

For illustration I extended the §4.3 Leblanc example from 30 to 60 solar radii, keeping the density, wind and magnetic normalization fixed. The proposal has yet to choose an extension. This table shows the consequence of one plausible implementation.

| Radius in solar radii | Original $T$ (MK) | Extended $T$ if the new endpoint is reset to 1.5 MK | Pressure change | New $Q$ / original $Q$ |
|---:|---:|---:|---:|---:|
| 5 | 2.099 | 2.086 | −0.65% | — |
| 10 | 1.221 | 1.131 | −7.39% | 0.462 |
| 15 | 0.917 | 0.697 | −23.99% | 0.261 |
| 20 | 0.960 | 0.558 | −41.83% | 0.269 |

**Fix.** Anchor pressure at a fixed physical radius. For an extension from $R$ to $R'$ use

$$
p(R')=p(R)-\int_R^{R'}\rho(s)\left[v(s)v'(s)+GM_\odot/s^2\right]ds .
$$

In this example that requires **$T(60)=5.218$ MK**. The 60-radius wind remains radially superfast, 398.7 versus 345.9 km/s. This temperature is a consequence of matching this manufactured profile. It is not a proposed coronal measurement. If the continuation makes the extended atmosphere inadmissible, choose another supported extension before output.

**Check.** Append faces to preserve the original mesh. Compare quiet cell averages, integrated magnetic fluxes, $p,Q$, gravity, source histories and the input pulse throughout the common domain before any driven run. Match the time sequence or account for its difference separately. Repeat this discipline for the promised base-height sensitivity, holding the DR2 deposit at the same physical coordinates and explicitly defining what stays fixed for DR1. There is currently no named row for the base-height check in §10.

## 6. DA-13 needs separate definitions for detection and physical formation

[Onset rule](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L382) · [DA-13](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L655)

**My recommendation for DA-13 is a maximum combined width of 60 s and 0.05 solar radii (34.8 Mm) for a resolved onset.** These are proposed engineering budgets for owner review. The time allowance is one fifth of the [five-minute SEP timing product](../../srcSEP/validation/physics/BASTILLE_CORONAL_ONSET_PROPOSAL.md#L222). A later SEP study must still propagate front uncertainty through particle release and transport. The spatial allowance is one third of the 0.15-radius gap between the base and the lower planning height. Neither number follows from an observation of shock formation.

| Example radial rate | Travel in 60 s, solar radii | Time to span 0.05 solar radii |
|---:|---:|---:|
| 500 km/s | 0.043 | 69.6 s |
| 1,500 km/s | 0.129 | 23.2 s |
| 2,500 km/s | 0.216 | 13.9 s |

The 0.13-radius number in DA-13 is a conversion at one speed. At the nominal speed it uses 86% of the base-to-planning gap. For a flank use the measured radial track for height and the normal speed for jump conditions. Begin with 10 s tracking cuts and a 5 s repeat during formation, retaining inexpensive front diagnostics at internal steps. Freeze 20 s persistence in both. Test a half-cadence phase shift. These are sizing choices, subject to a pre-run analytic extraction check.

**What is being timed?** Three cells at 512 angular cells span 1.055°, or 19.2 Mm at 1.5 solar radii. A genuine fast patch can exist before it grows that wide. The interval in v2 times the first persistent patch meeting that width. The distinction also affects localized axial and fixed-ray claims.

- Keep the primary patch definition fixed. Report first resolved branch on each ray, first persistent patch of the prescribed width, and the extrapolated axial limit separately. Check the axis using regular even fits to shrinking caps. Do not infer the axis from the first cell alone.
- Mark narrower, short-lived or poorly fitted candidates explicitly. Missing coverage, an ambiguous branch, or an unresolved earlier candidate cannot establish physical absence. For first anywhere, an unexamined sector can leave only an upper bound. If the branch has no admissible track at the previous cut, do not fabricate a height from speed times cadence.
- For each mesh, phase, time step, cadence and domain, form uncertainty-expanded intervals. Require compatible brackets for the **same track and angular region**, then apply both width limits to the outer envelope from the earliest lower bound to the latest upper bound. An intersection alone can conceal large uncertainty. Test a known growing patch on a curved analytic surface, a brief sub-width patch, two competing flanks, an early masked interval and a shock present at the first cut.
- Keep an independently controlled positive case for V12. A scientific run with complete evidence for no fast shock is informative. It cannot qualify successful onset extraction. DR2 supplies no material contact, so mark contact, thickness and contact-bounded sheath inventory as inapplicable there. Require a separate resolved DR1 case for those quantities.

## 7. Make the offline record independently releasable

[§4.7](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L310) · [V13](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md#L543)

V2 correctly narrows the physical scope. The content list still omits explicit sample coordinates and schema version, and V13 combines a file-format test with an extrapolation and a connection claim. A later consumer may have no justified fit through 10 solar radii when the axial fast branch is absent there.

**Split V13.** First verify the writer with an independent offline reader. Require a schema version, actual cut time, angular or parametric coordinate, surface position, track lineage, units, frame, state labels, uncertainties, coverage masks and reasons for absence. Round-trip a valid rotated triad and transform the physical vectors accordingly. Reject nonorthogonal or left-handed triads, inconsistent metadata, invalid units and forbidden interpolation. Preserve a legitimate missing patch without treating it as file corruption.

Then evaluate continuation only on eligible tracks with a separately frozen fit, reliability budget and predeclared stop radius beyond 20. Prevent later samples from entering centered speed estimates or smoothing at the fit endpoint. Change withheld cuts and verify that the fitted parameters and predictions remain unchanged. Define “connection” as a test on prescribed synthetic rays or field lines within this controlled domain, with a stated angular and timing error. No Earth connection is established here. An unavailable or failed continuation leaves the audited record usable within its measured support.

## Remaining changes and disposition of review 1

| Original issue | Evaluation of v2 |
|---|---|
| R1. Fast branch | Accept the inequalities and parallel controls. The 20-radius example is a positive control, despite V9c's “negative controls” heading. Implement the coverage rules in finding 6. |
| R2. Quiet reference | Correct physical remedy. Move it forward and test passive tags under subtraction. |
| R3. Boundaries | The regime split is appropriate. Resolve the projection and electric-field compatibility in finding 4. |
| R4. Ambient | Accept the quiet radial model as a manufactured test and the strong-field deferral. Require the matched extension. The input files are planned deliverables. |
| R5. Handoff | Accept the offline scope. Separate export from the predictive test. |
| R6. Robustness | Accept the revised pressure flag, fast Mach number and atomic correction. In V4b score a density alternating mode in density units and a transverse velocity residual in velocity units. Restore the original separate velocity check if intended. Specify pole parities and test a correction on the shared stage edge. |
| R7. Split field | The continuum energy equation is correct. Before DP6, give the discrete cross-term residual a bound. In V5c a smooth driven solution has no jump normalization or exact Riemann oracle. Give it a smooth amplitude and a separate reference. Treat exact equality across representations explicitly. |
| R8. Magnetic driver | Accept static matching before driving. Specify total field coefficients, surface traction and net-force tolerances before V8c. Tag that result separately from a launched DR3 calculation. |
| R9. Resources | Accept the revised memory floor and two-direction planning model. Actual throughput, output size and correction costs await V11. |

**Cost interpretation.** At 1024 angular cells the archived quiet estimate to 20 solar radii is 4.84–6.65 serial hours. At 2048 it is 38.75–53.25 hours. One full-length run of each driver at each of those two meshes alone would take **87–120 serial hours** under those assumptions, before other variants. This is a four-run scenario, not a measured duration or a requirement that every sensitivity run extend to 20. Use shorter formation-only runs where the claim ends at onset. Size the full matrix and output separately. The revised script retains the direction-independent upper bound for radial speed in quiet cells. Its base denominator is about $541+539$ km/s, while the directional example in §8 uses $508+539$. The two estimates differ by about 3% locally.

**Worksheet.** Retain the controlled-scope recommendations for DA-01–05, DA-07–08 and DA-12, subject to the corrections above. For DA-06 and DA-11 release only the offline record under this scope. For DA-09 revise the rows and keep V10 diagnostic. For DA-10 move only the shared prerequisite into the separately authorized Stage B work. For DA-13 use the two explicit budgets in finding 6. The earlier reviewer column records the first review and should not be read as approval of the new limits.

## Evidence and replay

The inspected working tree was based on `1dfd438956573b8a6c1a6e4e0f576d3069299258`. The MHD files were untracked. These hashes identify the actual reviewed inputs.

| File | SHA-256 |
|---|---|
| Draft 2.0 | `ef378fbd12b91602e75d9c36f6baabcd6c5a7cc989fd73b1b44c734873973ea1` |
| Review response | `a88da3d2e9b6449416387e8371142ce83b97d870b4c895710d394e3bc9343c79` |
| First review | `9c1a6071cc98704738065f42c96864aba93c0ad5c76ba7c17ca2ed07b018e357` |
| Meridian solver | `495978b8dd3dfa477f307d78e1e38c76096fb9cdf04d86c128f180a3fd813e19` |
| Imported v1 cost model | `40ccf51f93719adf32bbbed0a0f017acdab1f13ef7ee8f316ef869b8294b59e0` |

The [review calculations](../../test_output/axisymmetric_mhd/design-a-review-v2-20261219/v2_checks.py) and [full numerical output](../../test_output/axisymmetric_mhd/design-a-review-v2-20261219/v2_checks.out) accompany this report. The extension check uses adaptive integration of §4.3, with the constants used for the first review. The calculations also test characteristic counts, the conducting-base relation, tracer algebra, resolution and cost. They are analytical examples, not observations or evidence of solver performance.

The following commands reproduce the local checks from the AMPS root. I used Python 3.8.10, NumPy 1.24.4 and SciPy 1.10.1. The supplied v2 cost script and original response manifest contain absolute paths. The portable review package includes their originals, the imported v1 module, a relative manifest and instructions for replay away from this checkout.

```bash
set -eu
base=test_output/axisymmetric_mhd
source_dir=$base/design-a-review-response-20261219
review_dir=$base/design-a-review-v2-20261219
out=$(mktemp -d)
(cd "$source_dir" && sha256sum -c SHA256SUMS)
/usr/bin/python3 -I -B "$source_dir/independent_checks.py" > "$out/independent_checks.out"
/usr/bin/python3 -I -B "$source_dir/design_a_cost_v2.py" > "$out/design_a_cost_v2.out"
/usr/bin/python3 -B "$review_dir/v2_checks.py" > "$out/v2_checks.out"
cmp "$out/independent_checks.out" "$source_dir/independent_checks.out"
cmp "$out/design_a_cost_v2.out" "$source_dir/design_a_cost_v2.out"
cmp "$out/v2_checks.out" "$review_dir/v2_checks.out"
```
