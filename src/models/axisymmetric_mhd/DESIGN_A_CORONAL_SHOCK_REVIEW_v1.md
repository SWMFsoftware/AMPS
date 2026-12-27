# Technical review of Design A for coronal shocks

**19 December 2026 · Review of [draft 1.0](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md) · Recommendation to the owner**

**Revise before authorizing the coronal runs.** Retain the general-purpose axisymmetric solver, whole meridian, 1.05–30 solar-radius starting domain, and separate offline handoff. The design can address how a specified disturbance steepens in a prescribed corona. The proposed radial tests could pass without establishing that the tracked compression is a fast MHD shock. The current equilibrium subtraction could also hold the initial eruption perfectly still. Both problems are detectable with small, controlled tests before a campaign.

This review concerns **Design A**, the proposed coronal extension. **Stage A** is the earlier generic meridian solver. The [status record](STATUS.md#L5) and [owner decisions 20–23](DECISIONS.md#L218) keep Stage A qualification, Stage B authorization and Design A approval separate. This report gives recommendations for DA-01 through DA-12. It does not approve gates, change existing limits or qualify any run.

## Decision summary

| Priority | Issue | What would close it |
|---|---|---|
| Before freezing the study | R1. The measured front may be on the wrong shock branch | A formation definition, negative controls and a localized, multi-angle convergence test |
| Before implementing the drivers | R2. The initial perturbation can enter the subtracted reference | A separate quiet state, verified launch and restart |
| Before freezing the boundary tests | R3. Static, sub-slow and driven faces need different data | A boundary regime table and tests of waves, transitions and magnetic flux |
| Before selecting the ambient runs | R4. The cost proxies do not define admissible winds | Fully specified equilibria, radial characteristic margins and magnetic-flux checks |
| Before releasing any handoff | R5. The proposed surface has more information than the existing consumer can represent | A versioned offline product and a withheld continuation test |
| Before each affected phase | R6–R9. Robustness, split-field energy, the magnetic driver and cost claims need sharper tests | The phase-specific checks below |

**What I checked.** I inspected the proposal, parent design, current meridian source, archive schema, local magnetic-driver example and existing shock provider. I reproduced both planning outputs byte for byte and independently evaluated the scalar examples below. No Stage A or Design A solver case, SEP model or observational comparison was run. Numerical examples using §8 are checks on the proposal's reasoning, with no claim that the proposed drivers attain those states.

## R1. Test when and where a regular fast shock forms

[§§4.6–4.7](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L190) and [§7, V8–V10](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L270)

V8a and V8b compare radii for spherically symmetric drivers. With radial flow and $B_r\propto r^{-2}$, the magnetic force vanishes and the induction equation preserves the field. Changing its strength changes the wave speeds while leaving this gas-dynamic trajectory unchanged. Agreement to 0.5% in radius cannot tell whether the front is a fast shock. V9 tests an existing jump. It does not time the emergence of the first admissible patch.

There is a further constraint at the nose. For a smooth axisymmetric surface the normal on the axis is radial. A regular axisymmetric vector has zero transverse component there. An exactly axial solution cannot produce a finite transverse switch-on field at that point. Off-axis patches can behave differently, and a finite first angular cell is an average over a cap.

For a parallel gas jump with $\gamma=5/3$, let $u_1=V_s-v_{r1}$, $X=\rho_2/\rho_1=4M_{s1}^2/(M_{s1}^2+3)$ and $M_{A1}=u_1/v_{A1}$. Then $u_2=u_1/X$ and $|v_{An,2}|=v_{A1}/\sqrt X$. The [parent fast-shock rule](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L476) requires **$M_{A1}^2>X$** on this branch, in addition to the upstream fast, downstream subfast, entropy and jump checks.

| Quiet §8 example, $V_s=1500$ km/s | $u_1$ | $c_{f1}$ | $M_{A1}^2$ | $X$ | $u_2$ | $\lvert v_{An,2}\rvert$ | $c_{f2}$ | Ordering |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 10 solar radii | 1151.6 | 721.6 | 2.55 | 3.71 | 310.3 | 374.5 | 666.6 | Fails downstream |
| 20 solar radii | 1112.5 | 380.5 | 8.55 | 3.69 | 301.3 | 198.0 | 645.5 | Satisfies these inequalities |

All speeds are in km/s. The 10-radius example has superfast inflow and fails by 64 km/s downstream. This is a counterexample to admission by speed or radius alone. The table uses the isothermal costing inputs, independent of the eventual AM1 deck.

**Recommended change to DP4.**

1. Retain V8a/b for radial dynamics. Record pressure-front, material-edge and qualified fast-shock positions separately. A thermal pulse supplies no injected material edge by default. Never infer a contact from a pressure maximum.
2. Add a localized cap and a localized thermal pulse. Freeze the driver energy or flux history, width, support, end time, cadence, axial limit estimator, fixed off-axis rays and minimum resolved angular width before output. For example, require a contiguous patch covering at least three cells of the coarsest scoring mesh, holding that angular width fixed on refinement. Report first anywhere, first on axis and first on each named ray separately.
3. At each candidate, apply both independent side fits from parent §13, the full moving-frame mass, momentum, energy and induction jumps, normal-field continuity, compression and entropy. Require positive resolved margins in $u_1-c_{f1}$, $c_{f2}-u_2$ and $u_2-|v_{An,2}|$. Carry speed and side-fit uncertainty through each sign. Keep equality, switch-on limits and unresolved states explicit.
4. Report the bracket from the last resolved absence to the first qualifying patch that persists for a fixed physical duration, for example two nominal output intervals, unchanged when cadence halves. Record its time, height and angular support. If the first usable output already has a shock, report only an upper bound on onset time. A resolved absence through the end is a legitimate physical result. Missing side fits leave onset unresolved. Neither permits an invented handoff.
5. Require nested or mutually compatible onset brackets under mesh, phase, time-step, output-cadence and outer-domain changes. Predeclare a maximum bracket width in seconds and meters from the intended science resolution. For propagation retain [parent §16](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L539) limits of 1% in radius, 2% in speed and compression, 2° in obliquity and 5% in sheath thickness when both surfaces resolve. Retain tighter individual V8/V9 limits. Include a deliberately shifted angular mesh or sampling phase.
6. Test a smooth compressive wave, the two parallel states above, an equality case, a contact and an unresolved double front. A tracker accepting the first table row as a regular fast shock must fail. Use a Cartesian oblique jump for the local oracle and a separate curved axisymmetric synthetic surface with analytic normals and independently constructed local jumps for the spherical tracker. A globally uniform Cartesian field oblique to the symmetry axis breaks the symmetry. Label the constructed surface as an extraction test. Qualify propagation with smoothly driven runs under [decision 20, term 5](DECISIONS.md#L225).

The 1.2–2 solar-radius range is useful for planning resolution. [Gopalswamy et al.](https://arxiv.org/abs/1301.0893) measured CME heights of 1.20–1.93 solar radii at metric type II onset in 32 cases. Those are observational proxies. Do not require a simulated onset inside that interval or infer connection to Earth from the nose.

## R2. Separate the undisturbed equilibrium from the eruption

[§5, N1–N2 and N7](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L216), V1–V2 and V8b

[Initialization](src/meridian_solver.cpp#L1043) evaluates the supplied initial solution into `keq`. [Combine](src/meridian_solver.cpp#L1095) subtracts those rates from each stage with equilibrium subtraction on. With subtraction enabled, if DR2 is supplied as an initial overpressure, the first derivative is exactly $L(U_0)-L(U_0)=0$. With stationary forcing and boundaries, both stages and every subsequent step reproduce the initial disturbance. An initially inserted DR3 has the same risk. This is a consequence of reusing the current interface unchanged, before any Design A implementation exists.

**Fix.** Give the problem separate immutable quiet-state and driven-initial-state definitions. Construct $K_{\rm eq}=L_h(U_{\rm quiet};Q,g,\mathrm{quiet\ BC})$ including face fluxes, edge voltages and sources. Initialize $U_0=U_{\rm quiet}+\delta U$ consistently in conserved variables. Evaluate the evolving operator with the actual boundary history. Include the quiet state, driver, heating, gravity and boundary definitions in [restart identity](src/meridian_solver.cpp#L1361). Record the initial perturbation energy, later boundary work and equilibrium corrections separately.

**Tests to close.** Restore the [parent two-run pulse test](AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#L310). For a pure pressure perturbation check the injected energy $\int\delta p\,dV/(\gamma-1)$ and the initial change of momentum density against $-\nabla\delta p$ in the smooth interior. Verify outward propagation, convergence against the independent radial solution and a restart mid-pulse. Deliberately store the perturbed state as the reference and require the launch check to catch it. Include a time-driven DR1 whose first interior stencil is exactly quiet.

Split V2 into exact preservation with subtraction, truncation error without subtraction at one common physical time, and perturbed solutions with both modes. A zero residual after self-subtraction gives no measurable convergence order. Use the same physical end time for V1b on every mesh. Define zero-error handling, the reference quadrature error in physical units and the ledger scale before scoring.

## R3. Specify face data for each boundary regime

[§§4.4–4.6](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L171), N9, V1–V3 and V5a

The four incoming waves at the base apply to positive sub-slow AM1 flow. AM0 has a stationary entropy characteristic and no superfast outlet. The dipole control can also have $B_n=0$. The parent driven cap starts with superfast inflow. Reusing its time envelope does not specify a ramp from the new sub-slow state. The [current boundary types](include/amps_mhd/meridian_solver.hpp#L102) provide building blocks, with the proposed face rules still to implement.

| Regime | Proposed closure |
|---|---|
| AM0 and static dipole | Supply analytic equilibrium ghost states on both radial boundaries, consistent hydrostatic face balance, zero tangential electric field and a declared boundary rule for perturbations. Handle zero-speed modes explicitly. Exclude these controls from the wind outflow requirement. |
| AM1 base, $0<v_r<c_{\rm slow}$ | Use four independent face constraints, e.g. density, pressure and two transverse velocity components relative to the field. Solve the remaining state using the outgoing compatibility relations. Test rank and conditioning at a parallel field. A copied parallel ghost velocity must not become a fifth imposed face value. |
| DR1 ramp and decay | At both Runge–Kutta stages determine incoming and outgoing wave subspaces from the boundary state. Prescribe a reservoir or target state projected on incoming modes and obtain outgoing amplitudes from the interior. Specify the tag on inflow, zero-speed tolerance, degeneracies, flow reversal and what happens if the boundary solve has no solution. |
| AM1 outer faces | Require a resolved positive margin in $v_r-c_{f,r}$ at every face and stage. Preserve the worst location and time. If physical inflow persists, end the supported interval and test a larger domain or separately qualified incoming data. Halving the time step cannot repair a permanently subfast exterior. |

For a parallel field with $v_A>a$, the inward-to-domain count at the base goes from four to five to seven as outward flow crosses $a$ and then $v_A$. At equality record the neutral modes separately. Use subspace tests that tolerate coincident speeds. [Tarr et al. on MHD characteristics](https://arxiv.org/abs/2311.02281) give a framework for separating incoming and outgoing information. A ghost-cell convention alone does not establish the realized boundary flux.

**Tests to close.** Verify the actual face mass, tag, energy and magnetic flux histories. Drive weak acoustic, entropy and torsional perturbations separately and compare reflected and transmitted amplitudes with the declared boundary solution. Include a ramp through both characteristic changes, an unresolved reversal, a tangential field and a missing-incoming-data fault. Keep V3a. Its zero base voltage verifies flux freezing only. Any future DR4 must change that voltage consistently with Faraday's law.

## R4. Freeze physical inputs independently of the cost model

[§2.1](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L54), [§4.3](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L141), [§8](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L296)

The signs of the AM1 pressure integral and the manufactured energy source are correct. The open choices of density, mass flux, magnetic field and integration constant can change admissibility. The following examples use the quoted Leblanc density, mass per electron $1.167m_p$, mean molecular weight 0.6, and 400 km/s at 215 solar radii. The constant 1.5 MK costing state and the manufactured wind are separate calculations.

### Radial speed and active field

For a strictly radial field the radial fast speed is $\max(a,v_A)$. The maximum over propagation directions, $\sqrt{a^2+v_A^2}$, is a conservative speed for cost estimation. See the [ideal-MHD wave dispersion relation](https://farside.ph.utexas.edu/teaching/plasma/lectures1/node107.html).

| Radius in solar radii | Wind | Quiet radial fast | Quiet upper speed bound | Active proxy $v_A$ |
|---|---:|---:|---:|---:|
| 1.05 | 1.9 | 506.1 | 539.0 | 4888.3 |
| 10 | 348.4 | 721.6 | 745.0 | 1377.5 |
| 20 | 387.5 | 380.5 | 423.3 | 553.4 |
| 30 | 394.5 | 256.0 | 316.1 | 333.5 |

Speeds are in km/s. Correct §4.5. At 20 solar radii the quiet radial proxy is **marginally superfast by 7.0 km/s**. Keep 30 for extra margin and to isolate the handoff from the boundary. Use the full directional eigenvalue for the evolving state.

If $x=r/R_\odot$, the additional $20x^{-3}$ G term treated as a purely radial field has $\nabla\cdot\mathbf B=-20x^{-4}$ G per solar radius. It can size throughput. It cannot initialize a solenoidal AM1. A radial $x^{-2}$ field matching that stronger total field at the base instead gives $v_A(30)\simeq2472$ km/s, far above the 395 km/s wind. This illustrates why **the active case has no demonstrated superfast exit**.

**Fix.** Keep the single-polarity radial field as a manufactured shell test. Its signed flux through a complete sphere is nonzero, even though the inner and outer fluxes balance in the shell. For a stronger radial case select and publish a normalization and domain that pass the actual characteristic check. A real dipole needs angular components derived from a flux function and a compatible steady flow, including induction. A radial wind across an imposed dipole generally evolves the field. Require a separate equilibrium study for that case. Do not count it as already available through N3.

### Pressure, rotation and input freeze

With the same density and wind, integrating §4.3 with $T(30)=1.5$ MK gives $T(1.05)=1.943$, $T(5)=2.099$ and $T(15)=0.917$ MK. Holding those inputs fixed, $T(5)\le2$ MK would require $T(30)\le-5.16$ MK, whereas $T(15)\ge1$ MK requires $T(30)\ge1.85$ MK. The draft says “about 1–2 MK”. Declare whether this is descriptive. If a hard range is needed, change the manufactured density or mass flux analytically before freezing the run. Adjusting $p_{\rm out}$ alone cannot achieve it for this example.

The spiral estimate $\arctan(\Omega r/u)$ gives 3.27° and 5.87° at the two handoff radii. Extending that same expression inward gives 47.9° at 1.05 solar radii because the wind is slow. **The 47.9° value illustrates the breakdown of the approximation near the base.** Restrict the 6° statement to the handoff estimates. A domain-wide bound needs an independent rotating comparison with azimuthal flow and cylindrical distance from the solar rotation axis, e.g. $B_\phi/B_r=(v_\phi-\Omega_F R_{\rm cyl})/v_r$ in a stationary, aligned ideal wind. Do not infer an uncertainty in shock obliquity from the endpoint angle alone.

**Tests to close.** Supply machine-readable AM0 and AM1 inputs with units, composition, signed flux, density coefficients, $\dot M$, $p_{\rm out}$, gravity, quadrature and boundary rules. Publish extrema of $p,T,Q,\beta$, all critical crossings, both boundary margins and continuum momentum, induction and energy residuals. Include a radial $x^{-3}$ fault. Freeze DR1's reservoir, cap taper, time law and tag, and DR2's support, shape, energy and smoothness. Specify physical sampling times, coverage and termination when a front never reaches the target.

## R5. Make the handoff falsifiable before SEP use

[§4.7](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L205), N10 and DP7

The existing [shock provider](../models/sep_corona_swcme/shock_front/provider.h#L19) supports a heliocentric sphere or a fixed-width self-similar cap. Its [data-driven configuration](../models/sep_corona_swcme/shock_front/configuration.cpp#L422) uses a scalar height history. Its [physical scope](../models/sep_corona_swcme/shock_front/README.md#L3) supplies immediate one-sided jump states. A changing $r_s(\theta,t)$, measured downstream history, contact and sheath volume cannot be reconstructed uniquely from that interface.

**Fix and acceptance test.**

1. Select the axial 20-radius crossing as primary and 10 as sensitivity from the same trajectory. Freeze any other named rays in advance. If the axis fails R1, preserve any valid flank science and mark the axial product unavailable. Never substitute a more favorable ray. Report the crossing bracket and interpolate only within the same continuously identified track.
2. Write an offline, versioned history with physical clock and epoch, SI units, inertial triad, angle convention, outward normal, signed field, speed, both reconstructed states, jump residuals, branch, event or track identifiers, masks, uncertainties and source/configuration hashes for each cut. Preserve missing, split and merged patches. For a radial graph check $V_n=(\partial_t r_s)/\sqrt{1+(\partial_\theta r_s/r_s)^2}$. On a flank radial speed and normal speed differ.
3. Choose either a separate shape-preserving reader in a later decision or an explicitly lossy sphere/cap fit. Specify the fit objective, angular weights, overlap mapping into the Parker ambient, field polarity, admissible jumps, wind and drag law, parameter bounds and treatment of an unidentifiable drag coefficient. Reject artificial connections across missing sectors.
4. Before extending to 1 AU, fit only through 10 solar radii, predict 10–20, and compare with the withheld MHD history. Repeat beyond 20 on a run that continues far enough with an outer-domain check. Require an independent round trip, test rotated axes, corrupt units and missing tracks, and measure radius, speed, normal, compression, Mach number and connection changes. Freeze a separate continuation-error budget before fitting. Report any jump in the field and plasma states at the switch. The V9 extraction tolerances alone cannot certify this extrapolation.

The first deliverable should be the offline file and an independent audit. Keep native SEP ingestion, downstream transport and event attribution behind their separate decisions.

## R6. Define one conservative correction for shocks and low pressure

[§5, N4–N6](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L225) and [§7, V4](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L280)

**N4.** “Normalized pressure jump” has several inequivalent definitions. Freeze the two-direction version of [Mignone et al., Appendix B, Eq. B1](https://arxiv.org/pdf/1110.0740#page=31) or state the exact departure. For example, sum $|p_{i+1}-p_{i-1}|/\min(p_{i+1},p_{i-1})$ over the two mesh directions using thermal pressure, test strictly above 5, and require negative physical velocity divergence computed with the spherical metric. Specify pole and boundary parity, slope-limiter stencil and the union of flags touching each face. Use one face flux shared by both cells and one constrained-transport voltage shared by all faces at each edge.

**N5.** For each stage form a tentative solution, flag inadmissible cells, correct each affected face once, rebuild the dependent edge voltages, then reconstruct the candidate from the unmodified stage input. Recheck all impacted neighbors, thermal pressure with the corrected field, tags, the ledger and magnetic flux. Enlarge the correction set monotonically up to a frozen limit. If it still fails, reject the complete step atomically and retry under the existing limit. Never commit partial updates or silently floor pressure. Compare a forced correction across a pole-adjacent stencil and a shared edge against an independent first-order update. Force a failed second stage and verify rollback of time, state, registers and accepted counters.

**V4b/c.** Specify an upstream **normal fast Mach number**, angle and compatible exact downstream branch. With $\beta=0.01$ and $\gamma=5/3$, $v_A/a=\sqrt{2/(\gamma\beta)}=10.95$. A sonic Mach 10 example would be subfast. Seed a reproducible odd–even perturbation, subtract the physical transverse reference motion, and define a measured alternating-mode amplitude. A symmetry-preserving unperturbed input alone can hide the instability. In V4c require a fixed physical end time, samples that exercise correction, a finite retry budget and the stated ledger limits. A run that accepts zero steps cannot pass. Keep N6 off pending a separately reviewed switch, accumulated energy-error budget and tests through the switch.

## R7. Close the split-field energy equation and its tests

[§5, N3](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L235) and V5a–c

For a static, divergence-free and curl-free $\mathbf B_0$, define $\mathcal E=-\mathbf v\times(\mathbf B_0+\mathbf B_1)$ and $\Phi=-GM_\odot/r$. With the proposed $E_1$ and the usual full ideal-MHD energy flux $\mathbf F_E$, one conservative continuum target is

$$
\partial_t(E_1+\rho\Phi)+\nabla\cdot
\left(\mathbf F_E+\rho\Phi\mathbf v-
\frac{\mathcal E\times\mathbf B_0}{\mu_0}\right)=Q .
$$

This follows by subtracting the time derivative of $\mathbf B_0\cdot\mathbf B_1/\mu_0$ using Faraday's law. The background self-energy is constant. If the code keeps gravitational work as a source, use the same mass flux to recover this balance independently. Derive the momentum flux and spherical stresses with the same convention for subtracting the static background stress. State how one face $\mathbf B_0$, one normal total flux, the Riemann flux in its actual frame and the edge electric field combine. Explicitly audit the discrete cross-term residual. Continuum cancellation does not guarantee discrete cancellation.

- **V5a.** Check flux-function initialization, discrete divergence, and the unsubtracted static force residual in addition to the preserved equilibrium. Test a deliberately mismatched field at one edge.
- **V5b.** Uniform slab dispersion is a suitable oracle. On the shell, radial field strength, density, flow and area generally vary. Use an independently integrated linear radial problem with identical boundaries or an analytic variable-coefficient solution. Bound its error separately.
- **V5c.** A tangential magnetic discontinuity in $B_0$ violates the curl-free assumption. Use a uniform field and a parallel gas-dynamic Riemann problem for the three representations, plus an oblique case with the jump entirely in $B_1$ and only a common constant field transferred between representations. Keep initial-jump limitations explicit. Include a smooth driven case for release. Freeze a norm, convergence criterion and absolute scale for vanishing signals in place of “at truncation level”.

## R8. Define the total magnetic equilibrium of DR3

[§4.6 and V8c](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L198)

Superposing an internally force-free sphere on a background can introduce $\mathbf J_{\rm rope}\times\mathbf B_{\rm ambient}$ and an interface stress. Specify the interior and exterior **total** fields and the perturbation the solver adds. A correct field at isolated interior points cannot establish force balance across the boundary.

In the inspected local `EEE_ModMc18.f90`, lines 296–331, consider the unscaled, image-free case outside the central cutoff. At a spherical Bessel $j_1$ zero the returned interior normal component vanishes. The exterior dipole with moment $-\mathbf b_{\rm conf}R^3/2$ contributes $-\mathbf b_{\rm conf}\cdot\hat{\mathbf r}$ at the surface. Adding the same uniform field on both sides leaves that difference unchanged. The center branch also evaluates `Delta/Distance2ConfCenter` at zero distance if called exactly at the center. These observations concern reuse of this point routine in isolation. They make no claim about a complete external MHD run.

**Fix and test.** Start with a static matched solution in a uniform exterior field, no image terms, gravity or expansion. Use the analytic center limit and a poloidal flux function. Match the normal field, pressure and magnetic traction at the sphere, including any explicitly modeled surface current. For example, an exterior uniform field plus its cancelling dipole can give zero normal field at the surface with a separately normalized interior solution. Verify the field and stress from both sides, center and pole limits, cut-cell fluxes, net force and convergence of the volume residual away from any sheet. Check the surface traction separately. Then introduce the velocity pulse and record its energy as a driven experiment. Keep pointwise MC18 comparisons diagnostic.

## R9. Correct the resource estimate and isolate optional optimizations

[§8](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L296), V6, V7 and V11

**Memory.** The 512 bytes/cell provision is below the current allocation. Counting the [work arrays](src/meridian_solver.cpp#L115), [three rate sets](src/meridian_solver.cpp#L319) and [three states](src/meridian_solver.cpp#L1040) gives a useful lower bound for the current double-precision layout.

| Allocation | Doubles per cell, ignoring padding |
|---|---:|
| Primitives and two slopes | 24 |
| Two sets of five fluxes, toroidal induction and signal speeds | 14 |
| Face data for edge voltages | 20 |
| Three sets of six cell rates, two face rates and one edge voltage | 27 |
| Three solutions, each with six cell and two face quantities | 24 |
| Total before tags | 109 |

At $2185\times2048$, that is **872 bytes/cell or 3.63 GiB**. Each tag adds 11 doubles per cell, giving **4.00 GiB with one tag**. Geometry, masks, ghost padding, output, restart buffers and future features add more. Measure peak resident memory through a full write and restart.

**Time.** The scalar cost calculation and its archived outputs agree byte for byte. The [actual timestep](src/meridian_solver.cpp#L875) uses $\mathrm{CFL}\min 2V/\sum_f A_f\alpha_f$. In a locally square cell this is about $\mathrm{CFL}\,\Delta r/(\alpha_r+\alpha_\theta)$. At the quiet base the two directional speeds are about 508 and 539 km/s, compared with a scalar planning speed of 541 km/s. The local step can be about half the planning value. The corresponding multiplier varies across the campaign. Recompute the cost model using both directions and the actual ambient. Keep the 200-step pilot, then measure representative launch, propagation and output segments separately. Record active fraction, failed attempts, time per accepted physical second, memory and bytes per cut. The assumed 70° and $1.1r_s$ mask does not demonstrate the bitwise support or the forecast speedup.

**N7/V6.** Seed the active set with changed cells, boundary and source inputs at both stage times, and any changing magnetic faces. Expand over the full reconstruction, face, edge, limiter and correction dependencies. Preserve the global CFL bound including skipped cells. A completely quiet grid with a changing base is a mandatory fault control. Compare canonical physical arrays, accepted time sequence and conservation totals bitwise, with separate performance counters and provenance. The [archive manifest](archive/include/amps_mhd/schema.hpp#L351) includes run and configuration identifiers, so correctly recorded on/off configurations can have different whole-archive digests.

**N8/V7.** Defer multirate work until the measured serial cost justifies it. Specify stage-time interpolation, coarse/fine integrated flux replacement, edge-voltage synchronization, divergence preservation, global rollback and restart at synchronization points. [Balsara's divergence-free AMR work](https://arxiv.org/abs/astro-ph/0112150) gives a related precedent for electric-field correction under time subcycling. Test a smooth wave and a driven shock crossing a band boundary in both directions, change band placement, and repeat with forced failure during a fine substep. Require the original V7 smooth-order and conservation gates plus shock-position, jump and onset stability. Keep the single-rate path available for all qualification.

## Recommendations for the owner worksheet

These are reviewer recommendations for [§11](DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md#L361). The owner decision column in the draft remains untouched.

| Row | Recommendation | Conditions |
|---|---|---|
| DA-01 | Conditional yes | Controlled formation and propagation with the axial limitation and off-axis branch tests in R1. No Earth-connection claim. |
| DA-02 | Yes for level 0 | Keep 1.05 solar radii. Test sensitivity to basal reflection and height. Allow formation outside the planning range and censor unsupported times. |
| DA-03 | Yes | Whole meridian, with both poles tested. Make N7 optional and qualify against a full update. |
| DA-04 | Conditional yes | AM0, then a fully specified quiet AM1. Require a separate strong-field equilibrium. Defer AM2. |
| DA-05 | Yes with sequencing | Start with a smooth thermal pulse after R2, then DR1 after R3. Require R7–R8 before the magnetic driver. Keep GL98 and TD99 out of this axisymmetric study. |
| DA-06 | Conditional | Retain 20 as the primary export distance and 10 as a sensitivity. Test drag extrapolation on withheld in-domain data first. |
| DA-07 | Conditional | 30 is a starting outer radius for the quiet wind. Admit each wind separately, check every stage and run an extension test. Static controls have their own boundary. |
| DA-08 | Revise order | N4/N5 first. Measure the quiet reference. Let N3 proceed independently of N7/N8. Require N3 before strong-field use and defer N8 until justified. |
| DA-09 | Revise tests | Preserve quantitative limits. Add R1–R3, R5 and the affected numerical tests. Keep V10 diagnostic, with inputs and comparison times fixed before DP4. |
| DA-10 | Separate phase | Keep Stage B reproducible. If it needs N4/N5, record that decision before output, default the features off and rerun affected predecessor tests. |
| DA-11 | Yes, separate decision | Approve an offline product only after R5. A native reader needs its own contract and verification. |
| DA-12 | Yes | Retain serial execution, non-rotating wind, no AMPS linkage, no SEP reader or particles, and no event use. |

### Suggested order for revision and qualification

1. **DP0–DP1.** Record Stage A results and any limitations, obtain the separate Stage B decision, then identify exactly which gravity, heating, archive, restart and tracking interfaces have passed. Correct §5's carry-over statement against [the recorded exclusions](DECISIONS.md#L286). A compiled option or a separately tested archive library does not establish this coupled path.
2. **Before DP2–DP4 outputs.** Freeze the boundary and driver records, independent references, expected rows, failure controls and uncertainties. Make sub-slow boundary and pulse-launch tests prerequisites to V8. Add the localized formation test to the DP4 release column. Archive the pre-run choices with the actual source tree.
3. **After the quiet reference.** Use measured performance to schedule DP5. Separate it from DP6. Test DP7 geometry on manufactured surfaces early and require the matched withheld trajectory before treating it as a continuation. Carry all modified modes through restart and ledger checks. Keep the solar problem pack optional and repeat a solar-disabled build of the generic tests.
4. **Release only the supported result.** A run can demonstrate propagation, establish no regular shock on a specified interval, or leave onset unresolved. Report each separately. An unresolved shock or unavailable continuation cannot support SEP injection. An evaluated gate outside tolerance remains a failure.

## Reproduction notes

The review used the local working tree over `1dfd438956573b8a6c1a6e4e0f576d3069299258`. The library directory was untracked at inspection. The checkout ID alone cannot reconstruct it. Preserve the reviewed files and the two planning scripts with the review package.

| Input | SHA-256 |
|---|---|
| Design A proposal v1 | `2723b4d39d2d21fdef2705b40eb6ac84d063cc161ce1ad75ee4ec4fc36e511cd` |
| Parent proposal v3, draft 3.1 | `f61e8633e5ffbb66e20f2da64e1d6a9f64e8b03b567ba9b81d270d715e19b88b` |
| `src/meridian_solver.cpp` | `495978b8dd3dfa477f307d78e1e38c76096fb9cdf04d86c128f180a3fd813e19` |
| `SWMF/util/EMPIRICAL/srcEE/EEE_ModMc18.f90` | `daf9060faed89bcc78ee20d5d369c5c316c4459fcfb22100a59f458b71254bf8` |
| `cost_model.py` | `40ccf51f93719adf32bbbed0a0f017acdab1f13ef7ee8f316ef869b8294b59e0` |
| `design_a_cost.py` | `904886d6459f327f3cde3fc82802f3baae2a20a714bfdb4adbe6eed306526485` |

The following local replay requires the archived planning directory. All four checksums and both byte comparisons agreed using Python 3.8.10 and NumPy 1.24.4. These checks establish reproducibility of the assumptions and arithmetic only.

```bash
# From the AMPS repository root. Keep the original evidence unchanged.
cd test_output/axisymmetric_mhd/design-a-20261219
sha256sum -c SHA256SUMS
review=$(mktemp -d)
/usr/bin/python3 -B cost_model.py > "$review/cost_model.out"
/usr/bin/python3 -B design_a_cost.py > "$review/design_a_cost.out"
cmp cost_model.out "$review/cost_model.out"
cmp design_a_cost.out "$review/design_a_cost.out"
```

### Independent scalar calculations

The following Python calculation reproduces R1 and R4 without the planning scripts or any solver. I used SciPy 1.10.1. The tabulated values are rounded for display.

```python
"""Independent scalar checks for Design A v1. No solver imports or MHD runs."""
from math import atan, degrees, pi, sqrt
from scipy.integrate import quad

# Match the cgs constants of the planning script. x is r/R_sun, speeds in km/s.
mp, kb, rs, gm = 1.6726e-24, 1.380649e-16, 695700., 1.3271244e11
ct = kb / (0.6 * mp) / 1e10  # p/rho per kelvin, (km/s)^2/K
a = sqrt((5/3) * ct * 1.5e6)
omega = 2*pi / (25.38*86400)

def n(x):
    return 3.3e5/x**2 + 4.1e6/x**4 + 8e7/x**6

def u(x):
    return 400*n(215)*215**2 / (n(x)*x**2)

def va(x, extra=0.):
    return (2.2/x**2 + extra/x**3) / sqrt(4*pi*1.167*mp*n(x)) / 1e5

# Integrate dp/dx divided by the constant converting n_e to mass density.
# The outer integration constant is added separately, so the same integral
# also gives the required outer temperature for any requested local T.
def integrand(x):
    du = u(x)*(2*4.1e6/x**3 + 4*8e7/x**5)/(n(x)*x**2)
    return n(x)*(u(x)*du + gm/rs/x**2)

def offset(x):
    return quad(integrand, x, 30, epsrel=1e-11)[0] / (ct*1e6)

print("a =", a, "km/s")
print("x, wind, VAquiet, VAproxy, radial fast, speed bound, proxy angle(deg), AM1 T(MK)")
for x in (1.05, 1.5, 5, 10, 15, 20, 30):
    print(x, u(x), va(x), va(x,20), max(a,va(x)), sqrt(a*a+va(x)**2),
          degrees(atan(omega*rs*x/u(x))), (offset(x)+1.5*n(30))/n(x))
for x, target in ((5,2),(15,1)):
    print("T30 (MK) for", x, target, "MK:", (n(x)*target-offset(x))/n(30))
print("x, shock-frame inflow, compression, MA^2, u2, VAn2, cf2")
for x in (10,20):
    w = 1500-u(x)
    m2 = (w/a)**2
    X = 4*m2/(m2+3)
    # Hydrodynamic branch of a parallel jump at gamma=5/3.
    a2 = a*sqrt((5*m2-1)/(4*X))
    print(x, w, X, (w/va(x))**2, w/X, va(x)/sqrt(X), max(a2,va(x)/sqrt(X)))
print("VA30 for a radial field matching the active proxy at base:", va(30)*(1+20/(2.2*1.05)))
```
