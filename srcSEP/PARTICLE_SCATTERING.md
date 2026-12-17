# Particle scattering and return across a moving CME shock

**External review proposal · revision 3 · 15 December 2026 · AMPS field-line application `srcSEP`**

Baseline checkout `21ecfac2c7a3e09747a9c6d5af5d1038d2629e23` with the [moving-front development changes](validation/physics/BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#moving-shock-geometry-and-remaining-transport-work). The native input and coupled runs below are proposed. The conditional full-domain grid matrix and data timing check are reported in the [implementation record](validation/physics/BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#moving-tube-grid-pilot). The current executable still removes returning particles. The coupled pilot and observational comparison remain **SKIP**.

## 1. Decision requested

Should a proton overtaken by the shock be lost from the calculation, or can it diffuse downstream, cool, return and gain more energy? The choice can change both the inferred production above 100 MeV and the intensity received at 1 AU. I recommend preserving absorption for existing runs, adding an explicit **continue downstream** option, and using continuation in the four-rank Bastille Day pilot.

**Expected scope.** The best prospect is to resolve when the modeled rate of first acceleration above 100 MeV weakens, if it does. Changing the full-length end condition shifted all three late 1 AU threshold fluxes by more than 1% in the grid pilot. Keep the observer curves, but treat attribution of the two-hour changes as conditional until a separately supported sheath calculation resolves the sensitivity. The early production history still requires refinement of the first-crossing rates and a bound on the omitted downstream contribution. [Pilot boundary results](#conditional-grid-pilot-results) · [Sheath requirements](#32-how-far-behind-the-front-can-the-model-follow-a-proton)

| Decision for review | Recommendation | Evidence required before using it |
|---|---|---|
| User control | One `returning_particles` key in the existing `source: shock` block. Use `absorb` for deletion and `pass` for continued transport. | Same incident pulse under both policies, from the file through native execution and restart |
| Shock crossing | Evolve the distribution through the discontinuity on a conservative grid. Use the existing Parker particle mover in the smooth exterior. | Shock work, first returns and spectra against independent solutions |
| Downstream scattering | Begin with local Bohm scattering in a prescribed expanding tube. Vary the downstream region independently of the upstream handoff. | Bound the influence of the inner boundary, obliquity and scattering assumptions for each reported channel |
| Interpretation | Separate acceleration, outward release, recapture and arrival. Run the variable-speed case and two controls before adding self-excited waves. | Verified histories and uncertainties for all three runs, with a separate decision on observational eligibility |

This amendment specifies the file switch, adopts `pass` for downstream continuation, and adds a downstream extent test. The conditional grid campaign used the revision 3 design. Record approval, version and hash of the amendment with the accepted design **before the first native moving-source particle run**. Keep the Sun-to-1 AU selection and scoring rules. No comparison with a particle measurement may choose a transport parameter or an inner boundary. [Moving-shock pilot](validation/physics/BASTILLE_MOVING_SHOCK_PILOT_PROPOSAL.md) · [Revision 3 design](validation/physics/bastille_moving_shock/pilot_design_v1_review3.json) · [Sun-to-1 AU selection and scoring](validation/physics/BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md#6-work-package-d--execute-and-compare)

**Review guide.** Start with the [input contract](#2-input-and-crossing-contract), [downstream model](#3-downstream-plasma-and-particle-physics) and [boundary estimate](#5-how-much-downstream-volume-is-enough). The [implementation tests](#6-remaining-development-and-acceptance-tests) and [run sequence](#7-recommended-runs) specify what must succeed before the pilot.

**Response to review.** Revision 3 separates the deliberately short trials from the two comparisons that decide downstream adequacy. It replaces the earlier fixed ceiling with a geometric error limit. The 1% tolerance on each deciding comparison is unchanged. The [previous design](validation/physics/bastille_moving_shock/pilot_design_v1.json) and [original design](validation/physics/bastille_moving_shock/pilot_design_v1_review1.json) remain available at their existing paths. Assign a new filename and digest to each further revision.

### What is available

- [`AdvanceParker`](util/sep_parker_core.cpp#L8) already advances a proton along a smooth tube using spatial diffusion, its gradient, area change and adiabatic work. The [native mover](parker_mover.cpp#L135) samples first passage and deletes the marker on return. [Initial returns](reduced_shock_boundary.cpp#L261) take a separate deletion path. Both must dispatch on the same policy.
- The [MHD jump](../src/models/sep_coronal_cme/src/mhd_jump_solver.cpp) supplies the state immediately behind a supported fast front. The [background adapter](adapters/reduced_shock_background_adapter.cpp#L152) requires a separate capability for a physical downstream volume. Evaluating the ambient wind at a point inside the sphere would assign unshocked plasma to a shocked particle.
- [`AdvanceTubeShock`](../src/models/sep_coronal_cme/include/sep_coronal_cme/matched_shock_transport.h#L138) accepts moving volumes, relative face speeds, diffusion resistance and smooth divergence. Its existing partition test splits a single linear system. The moving coefficient provider, downstream history, particle exchange and joint restart still need implementation.
- [One- and four-rank geometry](validation/physics/BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#moving-shock-geometry-and-remaining-transport-work) agreed for 1,673 cuts over 100,272 s. The assumed seed supply fell between one hour and the endpoint while compression **increased** from 1.418 to 3.641. Neither quantity determines the high-energy intensity. Section 5 sizes the unresolved return problem using that front.

## 2. Input and crossing contract

### One switch in the application input

Edit the existing `.in` block. The deck fixes the source physics. A CLI argument may confirm an explicit setting and must fail on conflict. These are **fragments for the proposed reader**, with the other source fields omitted. The front provider's `.event` file continues to describe the background only.

```text
#begin source: shock
  ! Legacy behavior. Record the first inward shock hit and remove its weight.
  returning_particles = absorb
#end source
```

```text
#begin source: shock
  ! Continue into the shocked plasma with an explicit seed source.
  accelerator = matched-tube
  seed_fraction = 1e-6
  returning_particles = pass
#end source
```

An inward crossing means a change from upstream to downstream **relative to the moving front**. For an outward sphere the signed upstream distance is $\ell=R-R_{\rm sh}(t)$. A shock can overtake a proton whose heliocentric radius is increasing. The sign of the magnetic polarity, heliocentric velocity or pitch cosine alone cannot classify this event.

| Input and source | Behavior on first inward shock contact |
|---|---|
| `accelerator = legacy-net` (also the legacy default), return key absent or `absorb` | Preserve `delete`. Stop work and residence at the hit, record weight and kinetic energy under `ShockReturn`, remove the marker once. |
| `pass` with the proposed `matched-tube` accelerator and `seed-input` | Retain the population. The downstream solution can advect it away or diffuse it back. Transfer between two numerical representations changes neither total weight nor energy. |
| Identical prescribed upstream pulse, either key | Run both policies on identical initial data with no continuous injection. This is the production boundary comparison in §7. |
| Legacy net escape plus `pass`, or a shock-centred seed plus an absorbing face at its birth point | Reject before launch. The former would recycle an already prescribed escaping spectrum. The latter would absorb a diffusive source placed on its own absorbing boundary. |
| Missing downstream data, unsupported mover or incompatible coupling with `pass` | Return a typed unsupported-configuration error. Never fall back to deletion or reuse upstream coefficients. |

The key selects the fate of incident particles. The source selects *which population is injected*. To compare the policies alone, change only this key in the pulse deck. A comparison of the legacy net source with the new seed accelerator changes both. Do not attribute that difference entirely to return. In the pilot, `pass` means continued transport of the represented protons. A marker may become a weighted contribution to the downstream grid. It does not require a ballistic path through the compression or one enduring particle identifier per physical proton.

### Source normalization belongs to the deck

In the current reduced field-line source, [`sourceNetFraction`](util/sep_initialization.cpp#L892) becomes [`releaseFraction`](main.cpp#L759) and enters [`NetProtonRate`](reduced_shock_particles.cpp#L198). A released fraction counts protons already supplied to the escaping spectrum. A seed fraction counts protons entering an accelerator, some of which can remain there or be lost downstream. There is no general conversion factor. The existing [example](examples/reduced-shock/field_line.in#L160) specifies $3.4\times10^{-4}$ for the former. The new trial uses $10^{-6}$ for the latter. Never copy one into the other.

| Resolved `source: shock` mode | Required fraction, dimensionless and finite in [0,1] | Forbidden input | Computed once |
|---|---|---|---|
| `accelerator = legacy-net` or omitted on a legacy deck | `injection_efficiency` | `seed_fraction`, seed energy and matched controls | Net released number per second from the existing source |
| `accelerator = matched-tube` | `seed_fraction` and explicit `returning_particles = pass` | `injection_efficiency`, both release-distance keys and legacy spectral overrides | Seed number per second, `seed_fraction` times `SweptProtonRate` |
| Controlled incident-pulse fixture | Neither fraction. Supply the fixed initial distribution and explicit return policy. | Continuous sources | Initial inventory only |

Reject both keys together, either wrong-mode key, missing required keys and a matched deck without an explicit selector. Zero is an explicit fraction and cannot stand for absence. This amendment applies to the reduced field-line source. Preserve the distinct `srcSEP3D` configured-rate convention.

### Proposed matched source settings

The pilot deck generator would write these assignments in the **same** source block. Retain the other keys required by [the shared input contract](../src/INPUT_FILE.md#5-shared-sep-layout-srcsep-and-srcsep3d-content-schema-6). The switch and new accelerator controls are optional at the schema level and checked as a group for the selected mode. The file sets a geometric error tolerance for the local tangent. Apply the independent, time-dependent depth restriction in §5 before evaluating any particle result.

```text
#begin source: shock
  returning_particles = pass
  accelerator = matched-tube
  seed_fraction = 1e-6
  seed_kinetic_energy_j = 1.602176634e-14
  downstream_profile = jump-tangent
  downstream_scattering = local-bohm
  downstream_tangent_error_limit = 0.10
  downstream_extent_fraction = 1
  downstream_support = wind-sheath-proxy-v1
  downstream_end = zero-gradient-outflow
  bohm_multiplier_upstream = 1
  bohm_multiplier_downstream = 1
  accelerator_perpendicular_ratio = 1
  confinement_normal_m = 1e8
  transition_normal_m = 1e8
  transfer_offset_normal_m = 1e8
  transfer_half_width_normal_m = 1e7
#end source
```

Here `downstream_tangent_error_limit` sets $\epsilon$ in the §5 geometric limit. Require $0<\epsilon<1$ and the value 0.10 for this pilot. Apply `downstream_extent_fraction` (1, 0.5 or 0.25) to the smaller of the geometry and support limits at each time. Reject any independent fixed arclength override. At each fraction the paired deck changes only `downstream_end` to `absorbing`. The four fields ending in `_normal_m` are normal distances. The offset is measured from the **end** of the upstream transition. Require finite positive lengths and multipliers, a nonnegative diffusion ratio, a seed fraction in [0,1] and a seed within the resolved grid. The smooth-recovery experiment adds a named profile and explicit widths and tail factor. Require the additional data only for that experiment. Never infer a downstream extent from the upstream release distance.

### Parser and compatibility work

The schema-6 field-line reader now parses explicit legacy and matched source
records. A matched record retains the seed fraction, kinetic energy and input
locations in its own typed record. Its SWCME assignment layer contains the
background only. A command-line accelerator choice can confirm an explicit
file choice. Explicit return and normalization assertions must agree with the
file after canonicalization. Native startup returns an unsupported-capability
error for matched-tube pending the downstream volume and two-way particle
transfer. The historical deck and net-release defaults remain executable.

The shared reduced source now evaluates a monoenergetic seed window from a
single admitted midpoint state. It requires the caller's predeclared minimum
obliquity cosine and refuses unresolved overlap or support edges. A separate
candidate update tests deposited seed energy against the physical seed count,
accounts for positive shock work and applies the 1% incident-energy screen to
the interval and cumulative totals. The caller owns the quadrature,
activation cuts, per-tube identity, resolved-grid deposition and checkpoint
publication. Those runtime bindings and a physical reservoir remain open.

The following items describe the complete intended path, including the
remaining runtime changes.

1. Extend the [shared schema-6 key](../src/models/sep_common/sep_input_layout.h#L417) from `kSrcSep3d` to `kBoth`. Retain the [3D reader's own restrictions](../srcSEP3D/runtime/configuration_io.cpp#L757). Keep `transparent` unsupported in `srcSEP` and reject `pass` in `srcSEP3D`. A transparent front would omit the jump. Add no second spelling in `physics: swcme`.
2. Add an optional typed field and presence flag to [initialization](util/sep_initialization.h#L123), [assignment](util/sep_initialization.cpp#L374), [required-key validation](util/sep_initialization.cpp#L859) and canonical input serialization. Record the originating file and line. Reject repeated keys in a resolved block and unknown tokens. Existing inputs without the key retain their fingerprints and defaults.
3. Accept `absorb` and `delete` as synonyms in the field-line file and [CLI](util/sep_cli.cpp#L669). Map both to `ReturnPolicy::Delete` and record the canonical spelling `absorb`. Use `pass` for `ReturnPolicy::Pass`. Preserve case-insensitive CLI values, both argument forms and the existing duplicate-CLI rule. Compare final explicit CLI values after canonicalization. On decks with explicit source settings, `--shock-accelerator`, `--shock-source-normalization` and `--shock-return-policy` may only repeat the file choice or its derived normalization. Reject disagreement before allocation. A command alone cannot activate a matched source. Preserve legacy no-key invocations and their defaults in [`main.cpp`](main.cpp#L747). A legacy CLI request for unsupported `pass` remains an error.
4. Branch on the resolved accelerator before the [required-key walk](util/sep_initialization.cpp#L859) and [SWCME source synthesis](util/sep_initialization.cpp#L889). Make `injection_efficiency` conditionally required only on the legacy route. Carry `seed_fraction` in a separate typed field. It must never populate `sourceNetFraction`, `releaseFraction`, the generic injection efficiency or a synthesized `source.injection_efficiency`. For matched input implement a background-only resolver with the required wind and geometry checks. Bypass the legacy spectrum requirements and source generator. Refuse a source-bearing background override. Do not satisfy the old resolver by inserting a dummy fraction. Preserve the old SWCME and 3D paths.
5. Extend [configuration validation](util/sep_reduced_particle_options.h#L60) and the [startup binding](main.cpp#L747). Matched transport derives `seed-input` from `accelerator = matched-tube`. Require reduced particles enabled, the Parker mover, a supported downstream profile and prescribed scattering with feedback off. Log the application, resolved accelerator, normalization, canonical policy, fraction key and value, units, deck location, CLI assertions and actual source callback. Require identical records across ranks and the same active mode at injection.
6. Preserve old enum ordinals and checkpoint decoding. Version the [run record](util/sep_run_configuration.cpp#L273) for matched physics. Bind accelerator, canonical policy, normalization, typed fraction, seed energy, coefficient source, geometry, cap, time controls, random keys and all table hashes to the effective configuration and [physics checkpoint](physics_checkpoint.cpp). Refuse a changed policy on restart. A run with legacy state cannot gain a downstream inventory by loading a new input file.

## 3. Downstream plasma and particle physics

### 3.1 Coordinates, flow and compression

Use SI units internally. Times are elapsed physical seconds from the declared UTC epoch. Compute velocities and the outward normal $\mathbf n$ in the same heliocentric inertial frame. Use $x$ for instantaneous shock-attached arclength **increasing downstream**, with upstream $x<0$, shock $x=0$ and downstream $x>0$. In the local planar limit $d\ell=-c_i\,dx$. Use actual intersections on the curved line. For side $i=1$ upstream or $2$ downstream define

$$
u_i=V_n-\mathbf U_i\cdot\mathbf n,\qquad
c_i=|\hat{\mathbf b}_i\cdot\mathbf n|,\qquad
a_i=u_i/c_i,\qquad
r=\rho_2/\rho_1=u_1/u_2 .
$$

Here $u_i$ is the positive normal inflow in the front frame and $a_i$ the corresponding speed through the attached tube at the jump. Require $u_1>u_2>0$, continuous normal field, a regular fast branch, increasing entropy and the full conserved MHD fluxes. Handle both magnetic polarities. Resolve the onset of the shock within a step. Reject a grazing or unresolved intersection and singular projections. Never impose an angle floor.

The shock patch processes $n_{p1}u_1 A_{\rm sh}$ protons per second. With tube flux $\Phi>0$ in Wb,

$$
A_i=\Phi/|\mathbf B_i|,\qquad A_{\rm sh}=\Phi/|B_n|,\qquad
A_i a_i=A_{\rm sh}u_i .
$$

Use [`SweptProtonRate`](util/sep_reduced_source.cpp) once. Start with zero event particles. Inject $\eta_{\rm seed}=10^{-6}$ of the swept number at $T_0=0.10$ MeV on the shock. Deposit between neighboring kinetic-energy representatives if necessary to conserve number and energy. The shock accelerates the retained distribution on both sides. End injection when the front becomes subfast. Continue existing particles under a qualified smooth continuation with the shock work removed. Reject an occupied interval with unresolved connectivity or no such continuation.

### 3.2 How far behind the front can the model follow a proton?

A CME sheath occupies the region between the shock and ejecta. Its field and fluctuations can differ from both the ambient wind and the ejecta. Extending one jump state all the way to the Sun would require information the jump solver cannot supply. [Kilpua, Koskinen & Pulkkinen (2017), review of ICMEs and sheaths](https://doi.org/10.1007/s41116-017-0009-6)

For the **local pilot**, use the previously declared kinematic downstream volume. Hold the tangent at its instantaneous downstream direction, with $A_{20}=\Phi/|B_{2,\rm sh}|$ and $a_2=u_2/c_2$. Evolve

$$
A_2(x,t)=A_{20}(t)\left(1-\frac{c_2(t)x}{R_{\rm sh}(t)}\right)^2,\qquad
|B_2(x,t)|=\Phi/A_2(x,t),
$$

$$
\partial_t(A_2\rho)+\partial_x(A_2 a_2\rho)=0,\qquad
\theta_2=\frac{\partial_t A_2+\partial_x(A_2a_2)}{A_2}.
$$

Evaluate $\partial_t$ at fixed attached $x$ and include changes of $A_{20}$, $c_2$ and $R_{\rm sh}$. Account separately for any additional grid motion. Initialize $\rho(x)=\rho_{2,\rm sh} A_{20}/A_2(x)$ at first activation. Subsequently supply the jump density only at inflow. Advect older material and its age. Resetting the entire sheath to each new jump would change mass and adiabatic work. Verify $\theta_2=-D\ln\rho/Dt$ for smooth, positive flow. Exclude the discontinuity from this derivative.

At the nominal downstream end $X$, impose zero diffusive gradient and count advected weight and energy leaving the domain. This closes a **truncated** calculation. Record $X$, $c_2 X/R_{\rm sh}$, residence, losses and returning flux by energy and cohort. Require $R_{\rm sh}-c_2 X$ within supported radii, positive volume, resolved geometry and outward relative flow at this exit. Reject unsupported extension, including a moving boundary that needs unspecified inflow. Use the ceiling and the second end condition in §5. A geometrically reachable position can lie inside the ejecta.

If §5 shows a material boundary effect, exclude the affected results from decline attribution. Reopening requires a **separately supported downstream solution**. Use the same conservative solver on a connected tube through the sheath, with supplied time-dependent area, mass flux, flow divergence, field, scattering and a declared inner boundary. Verify the jump join, domain of validity, mass continuity and material ages. A spatially resolved MHD provider or a separately reviewed continuation must supply the missing states. If the line encounters an ejecta interface, prescribe and test its transmission and return before traversing it. Record losses at the actual inner boundary independently from numerical truncation. Reserve conclusions about precipitation at the Sun for a model with inner magnetic geometry, pitch-angle transport and a loss-cone boundary. No downstream boundary condition in this pilot establishes precipitation.

### 3.3 Scattering and diffusion on both sides

Use local plasma-frame momentum $p$, speed $v$ and proton kinetic energy $T$. With $M=m_pc^2$ and $c$ the speed of light,

$$
pc=\sqrt{T(T+2M)},\qquad v=\frac{pc^2}{T+M},\qquad
pv=\frac{T(T+2M)}{T+M}.
$$

The proposed strong-scattering approximation uses [the common mean-field Bohm evaluator](../src/models/sep_common/parallel_diffusion/parallel_diffusion.cpp#L491). For protons of charge $+e$ set

$$
r_{g,i}=\frac{p}{e|B_i|},\qquad
\lambda_{\parallel,i}=\xi_i r_{g,i},\qquad
\kappa_{\parallel,i}=\frac{\xi_i pv}{3 e|B_i|}.
$$

Here $r_g$ is the 90° gyroradius in metres, $\lambda$ is in metres and $\kappa$ in m²/s. Use the local **downstream** field from §3.2 after crossing. Set $\xi_1=\xi_2=1$ initially and test 3 on both sides. This assumes scattering on a gyroradius scale. It is a model of strong turbulence with no measured amplitude, universal lower limit or guarantee of validity. [Drury (1983), §§2–3, diffusive shock acceleration](https://doi.org/10.1088/0034-4885/46/8/002)

Distinguish three different coefficients. A locally gyrotropic tensor gives the shock-normal coefficient

$$
\kappa_{n,i}=\kappa_{\parallel,i}c_i^2+\kappa_{\perp,i}(1-c_i^2).
$$

The pilot takes $\kappa_\perp/\kappa_\parallel=1$ in the unresolved accelerator. To reproduce the same normal variance $2\kappa_n dt$ in the **one-dimensional** local coordinate, use $\kappa_{s,i}=\kappa_{n,i}/c_i^2$. This follows from $d\ell=-c_i dx$ on a locally straight segment. In particular, $\kappa_s=\kappa_\parallel$ only in the field-aligned transport limit $\kappa_\perp=0$ or at parallel incidence. The reduction preserves a local normal variance. It does not describe actual transverse particle motion or justify applying the $1/c_i^2$ factor to the whole heliosphere. Use [Xu & Lazarian (2022), Eq. 36](https://arxiv.org/pdf/2111.04759#page=7) for the normal projection and [Zank et al. (2004), *Perpendicular diffusion coefficient for charged particles of arbitrary energy*](https://doi.org/10.1029/2003JA010301) for perpendicular diffusion physics. Keep the purely field-aligned limit as an oblique verification case. · [Perri et al. (2022), acceleration time and obliquity](https://doi.org/10.1007/s11214-022-00892-5)

**Physical sensitivity.** Change the common accelerator ratio $\epsilon=\kappa_\perp/\kappa_\parallel$ from 1 to 0.1 on both sides in a full history, holding the Bohm multipliers and all other settings fixed. The normal coefficients then scale by $F_i=c_i^2+0.1(1-c_i^2)$. Recompute the effective tube diffusion, upstream transition, confinement diagnostic, acceleration, returns and observer response. Leave the prescribed exterior unchanged. At 1 h, 2 h and the late comparison midpoint the downstream coefficient drops by factors 1.64, 2.40 and 4.84. At 2 h, side 2 supplies 59.5% of the nominal acceleration time in §3.4. Applying both $F_i$ reduces that instantaneous time by 35.2%. This motivates a separate run. It predicts no particular change in observed flux.

| Region | Law for the transport coefficient | Scope |
|---|---|---|
| Immediate downstream | Local $\kappa_{s,2}$ using $B_2(x,t)$ and the downstream projection | Retain this closure throughout the **local** downstream pilot domain. Test its extent before claiming a channel. |
| Extended sheath | Supply an independent $\lambda_\parallel(x,p,t)$ or a qualified pitch-angle coefficient. Use the actual local field and flow. | Separate physical sensitivity. Require a source for the sheath length and scattering history. |
| Farther sunward | Follow the connected field through supplied downstream plasma using Parker transport where isotropy holds. | No automatic return to the undisturbed upstream solar-wind law. Use a focused calculation or leave unsupported regions unscored. |
| Immediate upstream | Use $\kappa_{s,1}$ through normal distance $L_c=10^8$ m. | Follow the upstream field and time-dependent jump. |
| Upstream transition and exterior | Over $L_t=10^8$ m interpolate $\ln\kappa_s$ from the local accelerator law to $\ln(v\lambda_{\rm ext}/3)$ using $3w^2-2w^3$, $w=(\ell-L_c)/L_t$. Beyond this layer use the exterior law alone. | $\lambda_{\rm ext}=0.06892\,{\rm AU}\,(R/{\rm AU})(p/p_{\rm ref})^{1/3}$, with $T_{\rm ref}=0.4834$ MeV. This is the historical pilot prescription. |

A useful **additional model-only comparison** is a smooth recovery from strong downstream scattering. For a controlled straight tube take a fixed downstream normal core width $10^8$ m and a further $10^8$ m transition. Use the same logarithmic blend with $w=(c_2 x-10^8\,{\rm m})/(10^8\,{\rm m})$ inside this transition. At greater depth prescribe $\lambda_{\rm tail}=f_\lambda\lambda_{\rm ext}(R,p)$ with $f_\lambda=0.1$ and $1$ as two stress cases. Preserve the downstream flow and field. This brackets two prescribed scattering strengths, with no claim that either represents the actual sheath. Keep both widths fixed in the §5 trials. If the allowed normal depth ends within the transition, report the actual coverage. A trial that never samples the tail supplies no evidence for its effect. Do not enlarge the domain to expose it. Compare the same local Bohm control on each mesh. Check the scale separation in §3.6 before using a diffusive tail. The 2012 event study by [Wijsen et al. (2022), Eqs. 3–7](https://arxiv.org/pdf/2201.06454#page=5) provides precedent for separate foreshock, sheath and interplanetary prescriptions. The two factors and widths here are review choices for a controlled experiment. No 2012 fit is imported into July 2000.

### 3.4 Particle transport, acceleration and downstream return

Write $y=\ln(p/p_{\rm ref})$, $g=4\pi p^3 f$, with isotropic phase-space density $f$. A grid element holds $A g\,dx\,dy$ particles. The smooth, shock-attached conservative [Parker transport equation](https://doi.org/10.1016/0032-0633(65)90131-5) in this geometry is

$$
\partial_t(A g)+\partial_x J_x+\partial_y(A\dot y g)=S,\qquad
J_x=A(a g-\kappa_s\partial_x g),\qquad \dot y=-\theta/3 .
$$

Here $S$ is number injected per second per metre per unit $y$. For moving numerical faces use $a-v_{\rm face}$ in the face flux and the true beginning and ending cell volumes. A material face carries convection once. An expanding parcel cools, and a smoothly compressed one heats. The energy change follows $dT/dt=pv\dot y$. Recompute the scattering coefficient as $p$ and $B$ change. Integrate the face resistance $\int dx/\kappa_s$ through both half cells with the correct side-specific coefficients. Resolve discontinuities explicitly.

In the thin-shock diffusion limit use a common isotropic $f_{\rm sh}$ at fixed $p$ and impose the conservative jump

$$
J_x(0^+)-J_x(0^-)+
\partial_y\!\left[\frac{A_{\rm sh}}{3}(u_1-u_2)g_{\rm sh}\right]
=\dot N_s\,\delta(y-y_0).
$$

The positive term inside brackets is the upward current in log momentum. Compute shock work by summing momentum-face transfers times the corresponding kinetic-energy difference, including the open ends. Independently check the pressure-work integral $A_{\rm sh}(u_1-u_2)\int pv\,g_{\rm sh}\,dy/3$. Never add a second kick on transfer, count a grid crossing as a new seed, or include the shock compression again in smooth cooling. The no-cooling control disables only smooth momentum work.

Check against the steady, planar, test-particle limits with no remote escape near the energies tested, and with scattering centres moving with the plasma,

$$
f_{\rm sh}\propto p^{-q},\quad q=\frac{3r}{r-1},\qquad
\tau_{\ln p}=\frac{3}{u_1-u_2}
\left(\frac{\kappa_{n,1}}{u_1}+\frac{\kappa_{n,2}}{u_2}\right).
$$

These are the shock phase-density index and local mean time per unit $\ln p$. An acceleration time between two momenta requires integration over $\ln p$. Finite age, escape, smooth work and changing compression can all alter the evolving spectrum. Never impose the steady slope or the instantaneous Bohm confinement energy as the released spectrum. For a separate upstream absorbing-boundary benchmark use [Ohira, Murase & Yamazaki (2010), Eqs. 6–8](https://arxiv.org/pdf/0910.3449). The nominal calculation solves both directions.

Far enough downstream, outward plasma advection relative to the shock competes with diffusion back to it. In a stationary straight tube with constant $a_2>0$, a proton that starts at $x>0$ has eventual return probability $\exp(-a_2 x/\kappa_{s,2})$. This solves $\kappa_{s,2}P''+a_2 P'=0$ with $P(0)=1$, $P(\infty)=0$. A diffusion starting exactly at the discontinuity touches it repeatedly. The familiar small downstream escape fraction of order $4u_2/v$ per *kinetic acceleration cycle* assumes near isotropy and $v\gg u_2$. Applying it as a deletion probability at every numerical contact would make the answer depend on the time step. Use the transport equation for return and record resolved excursions separately. [Drury (1983), §2](https://doi.org/10.1088/0034-4885/46/8/002)

### 3.5 From a prescribed coefficient to self-excited waves

For the first runs prescribe scattering and set scattering-centre drift to zero. A second stage can compare the two turbulence models once each has qualified downstream inputs. In the weak-focusing, nearly isotropic diffusion limit,

$$
\lambda_\parallel=\frac{3v}{8}\int_{-1}^{1}
\frac{(1-\mu^2)^2}{D_{\mu\mu}(\mu,p,x,t)}\,d\mu,\qquad
\kappa_\parallel=\frac{v\lambda_\parallel}{3}.
$$

The pitch cosine $\mu$ is relative to the oriented local field and $D_{\mu\mu}$ has units s⁻¹. The isotropic test law $D_{\mu\mu}=v(1-\mu^2)/(2\lambda_0)$ must recover $\lambda_0$. Use the full pitch domain, test convergence through $\mu=0$ and distinguish an integrable isolated zero from an interval with no scattering or disconnected hemispheres. No gap filling by a fitted floor. A divergent integral, inaccessible hemisphere or unresolved scattering law leaves this reduction unavailable. [Van den Berg, Strauss & Effenberger (2020), Eqs. 10–14](https://arxiv.org/pdf/2012.07570#page=16) · [AMPS scattering specification](../src/models/sep_common/pitch_angle_diffusion/PITCH_ANGLE_SCATTERING_MODEL.md)

Before running either turbulence model downstream, specify transmitted and reflected waves at the shock, propagation directions in the local plasma frame, polarization and wavenumber mapping, incoming spectra, cascade, damping and the return of exchanged energy to the plasma or particles. Resolve a spectral reconstruction for integrated storage independently of the particle outcome. Carry one authoritative wave state per representation. A compressed mean field alone supplies none of these spectra. If there is wave drift, recompute both spatial transport and the scattering-centre compression and work. [Tammi & Vainio (2006)](https://arxiv.org/abs/astro-ph/0609400) illustrate this effect for parallel shocks. Their transmission law needs a separate justification at the oblique pilot front.

For a future comparison run each model with evolving waves and with its feedback frozen, starting from the same admitted background and seed history. Compare branch powers, signed growth and damping, $\lambda_\parallel$, returns, energy exchange and 1 AU spectra. A model with unsupported angular coverage cannot supply a downstream Parker coefficient for the affected bins.

### 3.6 Applicability diagnostics

At each source epoch and energy record $3u_1/v$, $3a_i/v$, $3|\kappa_s\partial_x f|/(vf)$ where resolved, $r_g$ relative to the scattering layer, and $\lambda_\parallel$ relative to the field focusing length $|\partial_x\ln |B||^{-1}$ and the distribution gradient length. Report the duration and source weight affected. In a region with effective normal transport distinguish the numerical tube gradient diagnostic from a measured pitch anisotropy. Compare $L_{\rm diff}/R_{\rm sh}$ and the finite-age excursion against available geometric support.

The 0.10 MeV source has $3u_1/v$ near 0.97 at nominal onset. A value at or above unity requires a kinetic injection calculation for any resulting physical claim. Smaller values alone do not certify accuracy. Check earliest causal transit and compare against focused transport before making prompt or directional claims. Require simultaneous differences within 5% of the resolved reference peak for the proposed Parker timing test. Require the separate focused check on each folded HSTOF calibration channel. Retain unresolved results as conditional. [Strauss & Effenberger (2017), §5.1.1, p. 41](https://arxiv.org/pdf/1703.06192#page=41) discuss near-Sun focusing, anisotropic SEPs and the need for focused transport. The numerical limits here are project criteria.

## 4. Transfer between the accelerator and Parker particles

The **physical shock** is at $\ell=0$. Both transfer surfaces lie **upstream**. A return to the grid means the particle can subsequently hit the shock, diffuse outward again or remain in the precursor. It does not by itself prove a downstream crossing.

```text
Sunward                                                        Outward
   downstream     shock      precursor       common coefficients     1 AU
   x > 0          x = 0                    D-h              D+h
   |----------------|------------|----------|----------------|---------->
   |<--------- accelerator grid owns outward population ---->|
                                            |<--- exterior particles ----
                                            <--- return      ---> release
```

1. Use $D=L_c+L_t+10^8$ m and $h=10^7$ m, both in normal distance. Solve for their moving roots on the advected line. Require $D-h>L_c+L_t$. The grid retains a proton until its first outward passage at $D+h$. The exterior marker retains it until its first inward passage at $D-h$. The solvers must agree throughout the overlap on area, drift, diffusion, divergence, time and physical position.
2. Obtain outward weight by removing it at the grid's outward transfer boundary. Transfer only this first-passage current. Do not interpret the two coefficients of an interior finite-volume flux as independent physical streams. Represent the transferred distribution by packets stratified in momentum and crossing time, preserving total number and kinetic energy in each group.
3. In smooth arclength coordinates the [Parker core](util/sep_parker_core.cpp#L54) advances
   $dx=[a_{\rm rel}+\partial_x\kappa_s+\kappa_s\partial_x\ln A]dt+\sqrt{2\kappa_s}\,dW$.
   Transform signs to the native line orientation. On an advected mesh include material motion once. Use [first passage](reduced_shock_boundary.cpp#L323) against the moving inward surface, including paths that hit and finish back outside. Refine the local bridge for variable coefficients and curvature. A marker initially inside the surface requires immediate routing and an ownership audit.
4. Deposit returned number and kinetic energy at $D-h$ at the crossing time. Preserve the original cohort, parent weights, species, momentum, physical coordinate, crossing ordinal and remaining time. Consume only the work and detector residence accrued before the hit. Use a time-ordered exchange queue with subcycling or a verified implicit boundary response so exchange in both directions can occur within one step. Assign a shared endpoint once under the half-open interval convention and checkpoint any pending transfer.
5. At the shock the grid solves the jump in §3.4. In the absorbing pulse control use zero incident density at the absorbing face and count first-hit current. In the transmitting run permit signed current in either direction. A smooth-coefficient particle step across an unresolved jump can bias the solution. [Zhang (2000)](https://doi.org/10.1086/309429) discusses the special stochastic treatment of discontinuous shock transport. This proposal keeps the discontinuity inside the conservative grid.
6. Integrate through [the native step](main_lib.cpp#L1425), [injection and terminal accounting](reduced_shock_particles.cpp), and [the Parker mover](parker_mover.cpp#L43). Give one rank ownership of the shock grid and use native segment ownership for exterior particles. All ranks, including empty ranks, participate in acceptance. Key draws by campaign, line, cohort, interval, packet, operator and crossing ordinal. Restore random state, observers, queues and both populations on rejection. Publish only after joint acceptance.

The transport law at 100 MeV near 1 AU gives an illustrative rms diffusion time $(2h)^2/(2\kappa_\parallel)$ of about 0.00019 s before projection. This is a warning about repeated transfers. It sets neither the global step nor a mean return time. Test the cost on a pulse before starting the full matrix. If necessary, integrate repeated excursions using a local transition kernel verified against first-passage distributions, elapsed time, work and detector residence. A crossing-count ceiling must report exhaustion. It must never discard a remaining population.

## 5. How much downstream volume is enough?

### Reproducible estimate

The [front probe](validation/physics/bastille_moving_shock/front_sizing.cpp) at 100,272 s gives $u_1=713.534$ km/s, $r=3.64064$, $|B_n|=7.94337$ nT and $\theta_{Bn,2}=70.3202^\circ$. Normal field continuity then gives $|B_2|=23.5874$ nT, $u_2=195.991$ km/s and $a_2=581.986$ km/s. These are the **conditional front inputs** at the 1 AU proxy.

The table uses $\xi_2=1$ and isotropic normal diffusion. $L_2=\kappa_{s,2}/a_2=\kappa_{n,2}/(u_2 c_2)$ is an arclength scale for downstream return. For a constant-coefficient half-line, the probability of hitting the shock by time $t$ from a downstream distance $X$ follows by integrating the first-passage density obtained by images,

$$
H(X,t)=\tfrac12\operatorname{erfc}\!\left(\frac{X+a_2t}{\sqrt{4\kappa_{s,2}t}}\right)
+\tfrac12 e^{-X/L_2}\operatorname{erfc}\!\left(\frac{X-a_2t}{\sqrt{4\kappa_{s,2}t}}\right).
$$

| Proton energy, MeV | $\kappa_{n,2}$, m²/s | $\kappa_{s,2}$, m²/s | $L_2$, AU | $H(5\times10^8\,{\rm m},1\,{\rm h})$ | $H(2\times10^9\,{\rm m},1\,{\rm h})$ |
|---:|---:|---:|---:|---:|---:|
| 0.4834 | 1.366×10¹³ | 1.204×10¹⁴ | 0.00138 | 0.0881 | 0.000040 |
| 1 | 2.825×10¹³ | 2.491×10¹⁴ | 0.00286 | 0.301 | 0.00605 |
| 10 | 2.811×10¹⁴ | 2.479×10¹⁵ | 0.0285 | 0.845 | 0.484 |
| 30 | 8.348×10¹⁴ | 7.361×10¹⁵ | 0.0845 | 0.925 | 0.718 |
| 100 | 2.690×10¹⁵ | 2.372×10¹⁶ | 0.272 | 0.963 | 0.856 |

**Read the conditioning carefully.** The last entry refers to a 100 MeV proton *already at* the trial cap under an additional hour of constant conditions. The physical simulation ends at that snapshot. The number does not estimate how many protons reach the cap or the error caused by truncation.

### Production and the two observation hours

The following calculation uses the nominal one-minute grid. For each comparison hour its nearest sample is 12 s before the midpoint. The reference length $X_0=2\times10^9$ m is the old largest trial arclength. Keep it only as a historical denominator. The new arclength comes from the geometry and support limits below. The normal scale is $d_2=c_2 L_2=\kappa_{n,2}/u_2$ and the local time scale is $t_2=L_2/a_2$.

| Time from first knot | Downstream angle | $L_2/X_0$, 10 MeV | 30 MeV | 100 MeV | $d_2$ at 100 MeV, m | $t_2$ at 100 MeV, h |
|---|---:|---:|---:|---:|---:|---:|
| 3,600 s, 1 h | 41.29° | 0.00195 | 0.00580 | 0.0187 | 2.81×10⁷ | 0.00893 |
| 7,200 s, 2 h | 53.57° | 0.00891 | 0.0265 | 0.0852 | 1.01×10⁸ | 0.0587 |
| 9,120 s, first sampled downward crossing of $T_B=100$ MeV | 53.76° | 0.0155 | 0.0461 | 0.148 | 1.76×10⁸ | 0.124 |
| 20,640 s, 14 July 16:29:48 UTC | 49.46° | 0.0830 | 0.247 | 0.795 | 1.03×10⁹ | 0.998 |
| 96,240 s, 15 July 13:29:48 UTC | 69.85° | 1.94 | 5.75 | 18.5 | 1.28×10¹⁰ | 17.7 |

The early scale is smaller, but even at 9,120 s the frozen eventual return probability from $5\times10^8$ m is $\exp(-X/L_2)\simeq0.186$ at 100 MeV. This is conditional on reaching that location. A small early cap still needs testing, particularly for the integral channel above 100 MeV. $T_B$ is a confinement diagnostic. It does not date the end of production.

At the late hour **all three scales exceed the old cap**. The 100 MeV normal scale is about 0.0854 AU. The 17.7 h time scale motivates a full history of stored, cooled and returning particles. It is neither a residence-time measurement nor proof of a significant stored contribution. Do not initialize the late window from an empty domain or infer a source decline from a late flux whose downstream sensitivity remains unresolved. A steady uniform downstream solution can have exactly zero gradient even with large $L_2$. Test the transient directly.

Reproduce the screening table from the AMPS root with the current registered front check. The independent arithmetic below uses MeV for $T$ and $M$. The factor $10^6$ converts $pv/e$ to volts for a proton. In the first table the two hit probabilities are dimensionless. In the second table the last columns are metres and hours.

```bash
mkdir -p test_output/srcSEP
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-review3.XXXXXXXX")
MAKEFLAGS=-j4 python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir "$out/run" --only bastille-regular-front \
  --only bastille-matched-plane --only bastille-absorbing-accelerator \
  --only bastille-material-line
d=srcSEP/validation/physics/bastille_moving_shock
# The material-line step requires local MPI sockets. If it alone encounters
# a launcher error, keep the original receipt and rerun only that step on
# a host with local MPI communication. The front sizing reads the first run.
geometry="$out/run/bastille-material-line"
if [ ! -f "$geometry/geometry.json" ]; then
  MAKEFLAGS=-j4 python3 -B tools/sep_test_orchestrator.py --app srcsep \
    --output-dir "$out/mpi-retry" --only bastille-material-line
  geometry="$out/mpi-retry/bastille-material-line"
fi
MPLCONFIGDIR="$out/mpl" /usr/bin/python3 -B "$d/plot_line_geometry.py" \
  "$geometry" "$out/geometry-plot"
python3 -B - "$out/run/bastille-regular-front" "$d/pilot_design_v1_review3.json" <<'PY'
import csv, hashlib, json, math, sys
from pathlib import Path
folder, plan = map(Path, sys.argv[1:])
report = json.loads((folder / "variants.json").read_text())
table = folder / "minute.csv"
if (report["design_sha256"] != hashlib.sha256(plan.read_bytes()).hexdigest()
        or report["cases"]["nominal"]["minute_sha256"] != hashlib.sha256(table.read_bytes()).hexdigest()):
    raise ValueError("mismatched design or nominal front")
spec = json.loads(plan.read_text())["pilot_downstream_support"]
eps = spec["geometry"]["relative_radius_error_limit"]
fractions = spec["trial_fractions_of_maximum"]
# Use the readback of the nominal regular branch. The source reports speed
# in km/s and field in nT. The angle is acute on either magnetic polarity.
with table.open(newline="") as stream:
    for row in csv.DictReader(stream):
        t = float(row["elapsed_s"])
        if t not in (3600, 7200, 9120, 20640, 96240, 100272):
            continue
        if row["status"] != "solved-fast-shock":
            raise ValueError("unsupported front")
        c2 = math.cos(math.radians(float(row["theta2_deg"])))
        b2 = 1e-9 * float(row["abs_Bn_nT"]) / c2
        a = 1e3 * float(row["u1_km_s"]) / float(row["compression"]) / c2
        # Change only the normal projection of the two Bohm coefficients.
        # Weights are proportional to 1/(B_i u_i) for the common p and xi.
        c1 = math.cos(math.radians(float(row["theta1_deg"])))
        b1 = 1e-9 * float(row["B_nT"])
        ratio = float(row["compression"]) * b1 / b2
        w2 = ratio / (1 + ratio)
        f1, f2 = (0.1 + 0.9*c*c for c in (c1, c2))
        # R and all arclengths are in m. Restrict the pilot to the
        # projected support and the local radial error budget at this epoch.
        R = float(row["radius_Rsun"]) * 695700000
        if not 0 < c2 <= 1 or not 0 < eps < 1:
            raise ValueError("unsupported tangent or geometric allowance")
        support = spec["proxy_normal_depth_m_at_1au"] * (R / 149597870700) / c2
        geom = 2 * eps * c2 * R / (1 - ((1-eps)*c2)**2)
        xmax = min(support, geom)
        # Independent Cartesian radius on the straight line. Rationalize
        # the radius difference to avoid cancellation near parallel fields.
        def radius_error(X):
            radial = R - c2*X
            side = X * math.sqrt(1-c2*c2)
            return side**2 / ((math.hypot(radial, side) + radial) * c2 * X)
        print("epoch, support, geometric limit, Xmax, relative errors at support and Xmax",
              t, support, geom, xmax, radius_error(support), radius_error(xmax))
        print("normal reduction, weight2, fractional time saving",
              1/f2, w2, 1 - ((1-w2)*f1 + w2*f2))
        for T in (0.4834, 1, 10, 30, 100):
            M = 938.272088
            kn = 1e6 * T * (T + 2*M) / (T + M) / (3*b2)
            k = kn / c2**2
            length = k / a
            # Freeze this snapshot for a hypothetical extra hour. This is
            # conditional on starting at X and is independent of the source.
            dt = 3600
            width = math.sqrt(4*k*dt)
            def hit(X):
                return 0.5 * (math.erfc((X+a*dt)/width)
                              + math.exp(-X/length)*math.erfc((X-a*dt)/width))
            print("T, kn, ks, L2/AU, H1, H2", T, kn, k, length/149597870700,
                  hit(5e8), hit(2e9))
            print("L2/X0, normal depth (m), time (h), eventual hit from 5e8 m",
                  length/2e9, c2*length, length/a/3600, math.exp(-5e8/length))
            # Eventual return in an infinite frozen medium for a proton
            # already at a trial end. No observer intensity enters this table.
            ends = [2e9, support] + [f*xmax for f in fractions]
            print("T, old, support alone, quarter, half, full",
                  T, *(math.exp(-X/length) for X in ends))

# Independent sizing check in dimensionless arclength z = X/R.
# Bisect the Cartesian radius inequality on the supported segment.
# No expansion beyond support is needed when the endpoint is already safe.
total, worst = 0, 0.0
for name, case in report["cases"].items():
    path = folder / "variants" / name / "minute.csv"
    if hashlib.sha256(path.read_bytes()).hexdigest() != case["minute_sha256"]:
        raise ValueError("front history digest mismatch: " + name)
    active, limited = 0, 0
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["status"] == "subfast-front":
                continue
            if row["status"] != "solved-fast-shock":
                raise ValueError("unresolved jump: " + name)
            angle = math.radians(float(row["theta2_deg"]))
            c, s = math.cos(angle), math.sin(angle)
            if not 0 <= angle < math.pi/2:
                raise ValueError("unresolved tangent: " + name)
            hi = spec["proxy_normal_depth_m_at_1au"] / 149597870700 / c
            exact = min(hi, 2*eps*c / (1-((1-eps)*c)**2))
            def excess(z):
                return math.hypot(1-c*z, s*z) - (1-c*z) - eps*c*z
            if excess(hi) > 0:
                limited += 1
                lo = 0.0
                for _ in range(64):
                    mid = (lo+hi)/2
                    if excess(mid) > 0:
                        hi = mid
                    else:
                        lo = mid
            active += 1
            worst = max(worst, abs(hi/exact-1))
    print(name, "active, limited by geometry", active, limited)
    total += active
print("total active, maximum relative root difference", total, worst)
PY
```

The 15 December repeat produced 15 PASS for the existing front, planar transport and absorbing accelerator groups. The first MPI launcher reported an infrastructure ERROR because local sockets were unavailable. A separate material-line run with local MPI access produced 3 PASS. One and four ranks gave identical geometry at all 1,673 cuts. The independent readback used the following SHA-256 digests.

| Input or result | SHA-256 |
|---|---|
| Material line `line-1.csv` and `line-4.csv` | `5eacec2dc72b118bf6c4e4468d6c09fb4bb727319d8a5dd8ffc4c862f3d4a627` |
| Complete nominal `minute.csv` | `2cdf2cce7a7e28425c2c6c5f2933a725f83e4cad6d040773c6b502bfdf0e61c1` |
| [Event input](validation/physics/bastille_moving_shock/conditional.event) | `b773ad5a1804b0ee67f5eec326353a20eeeed66159ad742e196fa478833b1f31` |
| [Revision 1](validation/physics/bastille_moving_shock/pilot_design_v1_review1.json) | `3b4d860d3432723316c900fa42e371f8a1eb90e4f6d2a159f03aadd116ed65ce` |
| [Revision 2](validation/physics/bastille_moving_shock/pilot_design_v1.json) | `1bd598efee0515888ce92982e90f1e0aa91dcdfcb05d9afff8debf2bfd5655ed` |
| [Revision 3](validation/physics/bastille_moving_shock/pilot_design_v1_review3.json) | `7896f4e29fdd405625246c9ca6560b81f6dd85f1bd584adbfff702e7640667f7` |

The new `variants.json` carries the revision 3 design hash. The nominal front CSV is byte-identical to revision 2. These checks cover existing components. The tables are analytical sizing.

### Physical support limit before any particle calculation

**Conditional pilot.** [Lepping et al. (2001), Table I and §1](https://lweb.cfa.harvard.edu/~jkasper/publications/Kasper-2001-SolPhys-Bastille.pdf#page=4) place the Wind S2 shock at 14:35 UTC and the following magnetic cloud MC2 at about 19:00 on 15 July, with roughly half-hour boundary uncertainty. They identify strongly variable sheath fields in between. [Section 4](https://lweb.cfa.harvard.edu/~jkasper/publications/Kasper-2001-SolPhys-Bastille.pdf#page=13) gives an **upstream** speed along the normal of $650\pm50$ km/s. The archived `raw/lepping2001.pdf` SHA-256 is `2b2a306cfdfe1ee97d928668dbb9885122639dab78ff3027faf0174056462857`.

Keep the deliberately short **pilot** support proxy. Take 18:30 as the early cloud edge and 600 km/s as an assumed speed. Multiplying 14,100 s by this speed gives $d_*=8.46\times10^9$ m at 1 AU. This uses the low end of the upstream speed range. Neither that speed nor the shock-frame $u_2$ measures passage of the sheath past Wind.

For scale, [Lepping et al. (2001, p. 303)](https://lweb.cfa.harvard.edu/~jkasper/publications/Kasper-2001-SolPhys-Bastille.pdf#page=17) give a separation of about 4.5 h and a cloud-front speed of about 1,100 km/s. Their product is $1.782\times10^{10}$ m, **2.11 times the pilot proxy**. That crossing estimate also assumes steady convection and ignores projection, expansion and flank geometry. Neither estimate establishes the instantaneous normal thickness along the connected line. Use the smaller value to restrict extrapolation of a single jump state, without claiming a confidence bound. For the pilot let $d_{\rm proxy}=d_*R/{\rm AU}$, with $R=R_{\rm sh}(t)$. The normal depth projects to arclength $X_{\rm support}=d_{\rm proxy}/c_2$.

### Geometric limit of the straight downstream tube

For the spherical front write $c=c_2(t)$ here only. At arclength $X$ the local area prescription uses radius $R-cX$. A straight line with that tangent also has a transverse displacement $X\sqrt{1-c^2}$. Its true heliocentric radius is $\sqrt{R^2-2RcX+X^2}$. Require the omitted radius to be at most a fraction $\epsilon=0.10$ of the projected normal depth $cX$. The 10% choice comes from the review after inspecting the front geometry. Freeze it before generating any moving-source particle result. It limits an error in position only. It supplies no accuracy guarantee for scattering, flux or the real downstream field.

For a resolved $0<c\le1$, $X>0$ and $R-cX>0$, the bound is

$$
\frac{\sqrt{R^2-2RcX+X^2}-(R-cX)}{cX}\le\epsilon
\quad\Longleftrightarrow\quad
X\le X_{\rm geom}=\frac{2\epsilon cR}{1-(1-\epsilon)^2c^2},\qquad
X_{\max}=\min(X_{\rm support},X_{\rm geom}).
$$

The equivalence follows by squaring with positive right side $R-(1-\epsilon)cX$. For $c=1$ the radial approximation is exact throughout the positive-radius domain. The formal root lies outside it. Reject unresolved grazing intersections. Require valid radii and volumes independently. Compute both limits at every source and transport step. A value for $X_{\max}$ is an upper limit on a proposed domain, never permission to follow the tangent through unsupported plasma.

| Nominal epoch | $X_{\rm support}$ | $X_{\rm geom}$ | $X_{\max}$ | Relative radial error at $X_{\max}$ |
|---|---:|---:|---:|---:|
| 1 h | 0.720 | 2.65 | 0.720 | 2.31% |
| 2 h | 1.44 | 2.52 | 1.44 | 5.49% |
| 2 h 32 min | 1.73 | 2.98 | 1.73 | 5.57% |
| Early comparison midpoint sample | 3.11 | 7.07 | 3.11 | 4.09% |
| Late comparison midpoint sample | 23.7 | 11.0 | 11.0 | 10.0% |

All lengths in this table are in $10^9$ m. The restricted support proxy sets the early domain. At the late midpoint using that proxy alone would incur a 22.1% radial error relative to the projected depth. The geometry limit therefore binds. The old $2\times10^9$ m ceiling has no role in selection. On the nominal minute grid the geometry limit sets 793 of the 1,648 active lengths. Across the seven background histories (11,567 active snapshots), the maximum relative difference between the analytic limit after applying support and the independent Cartesian bisection was $1.98\times10^{-14}$. This checks the geometry calculation only.

Use the same rule on each background history. For a paired physical contrast also verify both histories on the smaller common supported extent at each time. Count extra common-domain runs separately and retain the original nominal history. Split at changes of the limiting constraint. Include the moving end in the swept volume and outward advective flux $A_2(a_2-\dot X)g$. Reject unsupported inflow. Record failures explicitly instead of clipping coefficients.

**Independent event calculation.** The Wind interval constrains one location. Neither the adopted inward scaling nor a uniform local tangent is established by that measurement. The pilot's assumption of zero offset in converting the LASCO leading edge to a shock proxy supplies no measured standoff. Before sealing P3 require a separately justified normal depth along the connected trajectory from a shock/ejecta reconstruction or a measured sheath crossing with velocity, orientation, uncertainty and a supported radial evolution. Restrict the local domain to that support and the local arclength ceiling. Missing physical support over the contributing history leaves the affected event inference **SKIP** even if the proxy runs agree.

### What the return calculation predicts

For a proton already at the indicated end the infinite-time frozen model gives $P_{\rm return}=\exp(-X/L_2)$. The three right columns use fractions of the **new** $X_{\max}$. The first two probability columns show why the choice of end matters. All energies are monoenergetic probes.

| Epoch | MeV | Old fixed end | Support alone | Quarter | Half | Full |
|---|---:|---:|---:|---:|---:|---:|
| 2 h | 100 | 8.04×10⁻⁶ | 0.000213 | 0.121 | 0.0146 | 0.000213 |
| 2 h 32 min | 100 | 0.00119 | 0.00294 | 0.233 | 0.0542 | 0.00294 |
| Early midpoint | 10 | 5.88×10⁻⁶ | 7.25×10⁻⁹ | 0.00923 | 0.0000852 | 7.25×10⁻⁹ |
| Early midpoint | 100 | 0.284 | 0.141 | 0.613 | 0.376 | 0.141 |
| Late midpoint | 10 | 0.597 | 0.00221 | 0.492 | 0.242 | 0.0585 |
| Late midpoint | 30 | 0.840 | 0.128 | 0.787 | 0.620 | 0.384 |
| Late midpoint | 100 | 0.948 | 0.528 | 0.929 | 0.862 | 0.743 |

**Interpretation.** At 2 h 32 min a deliberately short end is much more exposed than the full end. The late hour is at risk in all three bands, particularly above 100 MeV. Expect the high-energy production history to be more accessible than an attribution of $\Delta_{10}$, $\Delta_{100}$ or $\Delta_H$ at 1 AU. Plan for the possibility that all three changes require the extended sheath solution.

These are conditional probabilities for a stationary half-line. A transient signal also depends on how much weight reaches the end, at what energy, how much time remains and how returns affect the observer. A small probability at 100 MeV cannot certify an integral above 100 MeV. A large value alone cannot establish a failed comparison. Apply the percentage criterion to the modeled observables below. Report stored and returned weight from cohort tags separately from the response to changing the end condition.

### Domain decision before the native campaign

1. Use the full deterministic history from the empty start for each $X(t)=f_X X_{\max}(t)$ with $f_X=1/4,1/2,1$. Hold the common interior resolution and physical coefficient profiles fixed. Test **both end conditions at every extent**, including the physical ceiling. For `zero-gradient-outflow` set $\partial_x g=0$ and count the advective loss relative to the moving end. For `absorbing` impose $g=0$ at the face and account for diffusive loss. Integrate the actual numerical flux for $A_2[(a_2-\dot X)g-\kappa_{s,2}\partial_x g]$ with its energy over every interval. The second condition changes only the remote particle boundary. Keep the same plasma solution and shock return policy in both runs.
2. On the longer domains tag first arrivals at each shorter end. Follow their later cooling, recapture, acceleration and contribution to each observer exposure through the actual time remaining. Count a first visit once per proton. Record repeated fluxes separately. Compare shock production, signed release, cumulative losses and upstream bands, and compare downstream inventories over **common volumes**. Bound the effect of omitted material separately. A tag at a shorter end measures only what returns from the additional modeled region. For the region beyond full support require an independently justified bound on contributions from particles reaching that end or a separately supported downstream model. Never use agreement of the two end prescriptions alone as this bound. The two closures need not bracket the true sheath.
3. **Only two differences decide boundary sensitivity.** Use the full-length zero-gradient outflow result $Z_1$ as baseline for each history. Compare $A_1-Z_1$ (absorbing versus zero-gradient at full support) and $Z_{1/2}-Z_1$ (last length step with zero-gradient outflow). Here $A_f$ denotes the absorbing solution at fraction $f$, distinct from the tube area. Compute the differences on the same observable, exposure and common physical volume. Keep the remote boundary distinct from absorption at the shock.
4. **Diagnostics.** Publish all six histories. Show both quarter-domain solutions, the absorbing length sequence and all remaining end and length contrasts. A large quarter-domain shift alone cannot veto a result. In a homogeneous steady half-line, test the conditional return law at each trial end against $\exp(-X/L_2)$. Under that law, doubling depth squares the probability. Use the finite-time $H(X,t)$ for a stopped pulse. Do not require exponential or monotonic decay of the transient observer differences. Check numerical implementation errors independently at every length.
5. **Common tolerance.** Use simultaneous 95% intervals over both deciding differences and all declared bands, times and contrasts, with shared keys for paired runs where sampled. Include numerical error. Require both difference intervals within ±1% of the resolved $Z_1$ peak for profiles and ±1% of the magnitude of the corresponding $Z_1$ value for each resolved hourly band and integral. A large early peak cannot excuse a late discrepancy. Derive each late/early ratio and hardness from its own complete history. For positive resolved ratios $R$, require the two intervals for $\ln(R_{\rm test}/R_{Z_1})$ inside $\pm\ln(1.01)$. For near-zero signals or unresolved denominators apply a predeclared absolute test where defined or report unresolved.
6. Publish the two full-length values and their full spread by band and epoch as **boundary-condition sensitivity**. Show the last length shift and numerical intervals separately. If either deciding interval lies outside its tolerance, record **FAIL / closure-limited**. If either crosses a limit without resolving an excess, record **FAIL / insufficient precision**. Both must be contained for a boundary-sensitivity **PASS**. A missing physical input or unavailable omitted-tail bound still leaves the affected qualification **SKIP**. Exclude unsupported results from decline attribution and all dependent claims, including D2 or D3 as appropriate. Retain independent early diagnostics. Passing the proxy test supports only the conditional calculation.
7. Stop at the declared ceiling. No doubling into possible ejecta, fitting of the cap to particle fluxes or replacement of a failed case by a sensitivity. If the boundary matters, use the independently supported solution in §3.2 before reopening the affected results. Repeat these checks with each changed physical history.

### Conditional grid pilot results

The 30 s grid with 128 momentum bins per decade ran both deciding comparisons. Values below are percentage changes from the full-length zero-gradient baseline at the virtual 1 AU observer. The early hour is 14 July 16–17 UTC and the late hour is 15 July 13–14 UTC. [Implementation record](validation/physics/BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#15-december-pilot-results) · [Grid receipt](../test_output/srcSEP/bastille-matched-pilot.UUoRYupU/matrix/results.json)

| Threshold | Early, full absorbing | Early, half zero gradient | Late, full absorbing | Late, half zero gradient |
|---|---:|---:|---:|---:|
| >10 MeV | −0.44% | +0.35% | −1.76% | −0.91% |
| >30 MeV | −0.47% | +0.38% | −8.60% | −3.06% |
| >100 MeV | −1.56% | +1.01% | −26.80% | −6.38% |

The early >10 and >30 MeV point estimates fit within 1%. The early >100 MeV point estimate is sensitive to the full-length end condition. All three late fluxes exceed 1% under that change, and the full-length absorbing end shifts the two-hour log changes by −0.0134 for $\Delta_{10}$, −0.296 for $\Delta_{100}$ and −0.283 for hardness. These are finite-time flux differences. The stationary return probabilities explain why to run the checks. Cohort tags are needed to quantify how much of the observer signal spent time downstream and returned. The point estimates leave the observer changes unresolved for attribution in this pilot. Formal qualification still requires numerical uncertainty and an independent omitted-tail bound.

## 6. Remaining development and acceptance tests

Implement in the following order. The independent reference, configuration work and observer tests can proceed in parallel. Register new selectable cases in [the SEP orchestrator](../tools/sep_test_orchestrator.py) and use [the long runner](../utility/nightly/runners.long.json) for linked MPI campaigns. Retain existing IDs and add explicit case counts. The labels below are work items, not claims of registered tests.

| Work | Deliverable and independent check | Failure the test must expose |
|---|---|---|
| A. File and runtime | Verify both legal modes from file through actual injection and restart. Test mode omission, both/absent/wrong fraction, zero and one, invalid range, nonfinite input, aliases, contradictory CLI, unsupported provider/mover and cross-mode restart. At fixed sweep verify each separate rate and absence of the other source. Run PCLI01–12 before and after edits, REDCLI01–04, SINT, 3D input and the 2013 regression. | CLI reinterprets a deck, a fraction appears twice, legacy synthesis remains active, or requested and applied settings disagree |
| B. Time-dependent grid | Assemble upstream and downstream volumes, face motion, resistance, compression and age from the same accepted interval. Check uniform remesh, expanding pulse, injection, deceleration, shutdown, both polarities and momentum tails. | Reusing upstream $B$, resetting the sheath, acceleration during subfast periods or double cooling |
| C. Independent reference | Use a separately discretized single-domain method of lines with stiff integration and independent coefficient quadrature. Test planar steady slope, oblique jump, finite-age pulses and curved tubes near 2.5 and 5 solar radii and 1 AU. Then run §5. Verify constant and moving ends against analytic mass and energy fluxes, a steady uniform outflow and a transient pulse. | Missing swept volume, ignored diffusive loss, extension past support, or a peak-only test that hides a late discrepancy |
| D. Native exchange | Exercise both mover return paths. Verify $H(X,t)$ with a stopped downstream pulse, upward first passages, hidden hits, repeated excursions in one step, a shock sweeping an outward marker and exact endpoint ties. | Deleting a return, applying an entire extra step or confusing a transfer with shock contact |
| E. MPI and restart | Compare continuous and checkpointed one- and four-rank runs with common keys. Save on each side of transfers and during a pending queue. Reject altered physics. Inject failure on just one rank after advancement. | Partial commit, duplicated weight, discarded random state, stale observer or reordered exchange |
| F. Observation operator | Test constant and power-law intensities, detector crossings through the overlap, time-bin edges, threshold integration, energy units and missing exposures. Refuse an early data join or a sensitivity labeled primary. | Double sampling, momentum Jacobian error, extrapolation or unsealed residuals |

### Quantitative gates

For each accepted interval and cumulatively, require

$$
N_{\rm start}+N_{\rm seed}=N_{\rm end}+N_{\rm loss},\qquad
K_{\rm start}+E_{\rm seed}+W_{\rm sh}+W_{\rm smooth}=K_{\rm end}+E_{\rm loss}.
$$

Include upstream, downstream, grid, packets and pending contributions once. Reconcile internal transfers on both owners before cancellation. Count shock absorption, actual spatial exits and both momentum tails separately. Put any discarded numerical energy in the residual. Check normalized residuals against summed absolute operands, exactly zero for an empty account.

| Criterion | Proposed or inherited gate |
|---|---|
| Jump and geometry | Retain [front and source gates](validation/physics/BASTILLE_MOVING_SHOCK_PILOT_PROPOSAL.md#5-tests-required-to-launch), including compression and jump residuals ≤ $10^{-8}$ and analytical seed-rate relative error ≤ $10^{-10}$. |
| Conservation and work | Deterministic balance ≤ $10^{-8}$. Compensated native balance ≤ $10^{-10}$. Constant-divergence momentum error ≤ $10^{-11}$ relative and refined variable-flow error ≤ $10^{-3}$. No negative populations. |
| Return law | Simultaneous absolute error ≤ 0.01 for nondegenerate pulse hit probabilities at $X/L_2=0.25,1,3$ and $t a_2^2/\kappa_{s,2}=0.25,1,4$. Test exact zero downstream population in the initially empty absorbing case. |
| Coupled accuracy | Within 5% of each resolved reference peak and 5% of cumulative escape energy through the same fixed physical surface. Include independent reference uncertainty. |
| Downstream limits | Verify the Cartesian radius and its analytic limit independently, including parallel incidence, grazing refusal and a change of limiting constraint. Plant a >1% discrepancy in each deciding difference separately and verify exclusion of dependent contrasts. A quarter-only shift or an absorbing half-length shift must leave that decision unchanged. Missing physical depth must prevent event admission even when both ends agree. |
| Numerical sensitivity | Each contribution ≤ 1% of the fine channel peak, total ≤ 3%, including interactions. Apply §5 to depth separately. Paired interface changes must stay within ±1% of each central resolved threshold integral. |
| Instrument operator | Deterministic analytical band and exposure errors ≤ $10^{-8}$ relative and exact masks. |
| Test-particle regime | Require $E_{\rm seed}+W_{\rm sh}\le0.01\int \rho_1 u_1^3 A_{\rm sh}\,dt/2$ over every source interval and cumulatively. Include stored and downstream protons. Retain violations without lowering the trial yield. |
| Transaction | Each rejected candidate preserves the full starting state digest. Preserve identities, transfer balances and observer coverage on restart. |

Use paired whole-run differences for numerical variants and independent keys across replicates. Declare every cut, band, direction and variant before the test. Use simultaneous 95% Bonferroni intervals within each declared family, exact binomial bounds for independent first-hit trials, and include deterministic errors. Size independent repetitions from disjoint timing and variance runs. Freeze absolute tolerances for near-zero effects before production or report unresolved upper limits. Keep known-empty states exactly empty. Do not replace zeros by log floors. A missing prerequisite is **SKIP**, a missed evaluated gate is **FAIL**, and a build, runtime or data-integrity fault is **ERROR**. Only a met criterion earns **PASS**.

## 7. Recommended runs

### Preflight and controls

Use a clean isolated build including the reviewed changes. Keep all outputs in a new campaign directory under `test_output/srcSEP/`. Seal the [conditional input and revision 3 design](validation/physics/bastille_moving_shock/pilot_design_v1_review3.json), versions, controls, uncertainty tests and exposure selectors before generating spectra. Generate the application `pilot.in`, provider event and assets, CLI arguments, source settings, random-key manifest and observation masks together. Check the actual runtime values. The nominal history begins at 14 July 2000 10:45:48 UTC and ends at 15 July 14:37:00 UTC. It is a spherical interpolation of projected leading-edge heights with an imposed 1 AU endpoint. This is a conditional model clock.

| Order | Campaign and minimum work | Decision or output |
|---|---|---|
| 1 | Reproduce the component checks in §5. Recheck one- and four-rank geometry for both the moving variable-speed front and the constant-speed control. | Verify regular roots, activation, line support, transfer surfaces, downstream extent and observer roots. |
| 2 | Two upstream pulse policies × one and four ranks, plus the downstream first-passage tests in §6. Repeat adverse orientations and one-rank rollback. | Verify the switch and benchmark return cost independently of injection. |
| 3 | Three coupled histories below × three fractions of supported depth × two end conditions, **18 deterministic histories** before refinements. | Measure 10, 30 and 100 MeV production, return and late flux. Stop affected native runs if the reference is unresolved. |
| 4 | Three 30-minute physical intervals × one and four ranks. Start at activation, centre on the maximum local $pv/\tau_{\ln p}$ at 100 MeV, and end at passage. Reuse coincident intervals. | Measure transfer cost, tail precision, actual load distribution, memory and restart. Restore accumulated populations for the later windows. |
| 5 | Three complete four-rank runs of **27 h 51 min 12 s** each at the admitted maximum with zero-gradient outflow, before independent replicates and refinements. | Publish conditional particle histories after the applicable tests. Check both end implementations in linked pulse tests and compare native histories to their matching deterministic references. |
| 6 | Independent refinements, then the physical variations below. Run the wave comparison separately after §3.5 qualifies. | Establish numerical uncertainty first, then robustness to the physical assumptions. |

For the policy comparison initialize a pulse comprising three monoenergetic groups upstream of $D+h$ on a straight line, with prescribed constants on each side. Use 1, 10 and 100 MeV groups with the same initial weights, positions, times and keys in each file. Disable later injection. Use the same upstream grid, handoff and cooling in both runs. Measure first contact with an auxiliary stopped copy in the transmitting run. Its hit distribution must match the absorbing control until contact. In `absorb` the loss equals the incident first-hit weight. In `pass` show downstream residence, a resolved return to upstream and the transmitted-plus-remaining balance. Repeat on an oblique moving front. Changes to scattering or normalization invalidate this contrast.

| Complete run | Trajectory and cooling | Difference to interpret |
|---|---|---|
| Nominal | Variable-speed front, `pass`, smooth work on | Time evolution of the coupled source and 1 AU response |
| Cooling control | Same front and `pass`, smooth work off on both sides | Contribution of smooth energy change including any change in diffusion after cooling |
| Speed control | Constant speed between the same endpoints, `pass`, smooth work on | Effect of the alternative front history including changed compression, seed supply, scattering and return |

All three keep the same ambient model, line anchor, epoch, trial yield and observing rules. Recompute each trajectory's jump. Keep the [earlier fixed-spectrum calculation](validation/physics/BASTILLE_PARKER_PILOT.md) separate. No decline or maximum energy is imposed. Rerun at half yield to verify linearity and doubled tube flux to verify invariance of intensity with twice the extensive inventory.

### Numerical and physical variations

- Use a 60 s host window (1,672 windows including the last 12 s), split at changes of regime and exposure edges. Begin with 200 transfer time strata per window and independent development keys starting at 2000071401. Use 30 s and 15 s, half and quarter layer and line spacing, 10 and 1 km root tolerances, smaller transfer substeps, fourfold packet count and refined detector quadrature. Check jointly refined settings.
- Resolve 0.10 MeV–3 GeV for output. Start the computational grid at 0.01 MeV, extend past 10 GeV and use 64, 128 and 256 cells per decade in momentum. Include exact threshold faces. Check both momentum tails, cooling back into bands, downstream extent and 2 AU versus 4 AU or farther upstream coverage with appropriate provider support.
- Holding the physical profile fixed, change $D-(L_c+L_t)$ to $0.5,1,2$ times $10^8$ m. Independently vary $h$ through $10^7,5\times10^6,2.5\times10^6$ m. This gives five distinct interface settings including the centre. Check the three threshold integrals and, before any absolute calibration, the three HSTOF counts.
- Keep the [existing one-at-a-time variants](validation/physics/BASTILLE_MOVING_SHOCK_PILOT_PROPOSAL.md#6-execution-plan-and-resource-decision) for field strength, plasma density, deprojection, seed energies, confinement and transition widths, scattering normalization, radial scaling and constant downstream area. Add the common accelerator $\kappa_\perp/\kappa_\parallel=0.1$ variation and the two downstream recovery cases in §3.3 separately. Test each at the six §5 boundary settings before using its physical contrast. Never substitute a better-fitting sensitivity run for the nominal one.

Use the [native build and launch contract](validation/physics/BASTILLE_MOVING_SHOCK_PILOT_PROPOSAL.md#6-execution-plan-and-resource-decision) with one OpenMP thread per MPI rank, the switch in the input file and no duplicate return setting on the campaign command line. The matched invocation is a **future** interface. Time each segment by rank and phase. Estimate wall time as setup plus the sum of physical phase durations times their measured wall seconds per simulated second, plus checkpoint and plotting costs. Include independent replicates and prefix integration. Publish the range before launching the full set. The geometry timing cannot predict the cost of particle recrossings.

## 8. Evidence and release conditions

For each run retain the exact command, resolved input, revision and patch hashes, compiler, MPI layout, executable hash, data manifests, random keys, effective particle counts, memory, elapsed seconds and complete logs. Save the source and flow record, incoming energy, numerical balances, accepted time cuts and checkpoint identities. Export CSV and JSON plus captioned PNG and PDF. Show complete time profiles alongside hourly summaries.

| Figure | Required information |
|---|---|
| Front and scattering | Radius, speed, Mach numbers, $r$, both fields and angles, $3u_1/v(p_0)$ and seed rate. Profiles of $\kappa_s$, $\kappa_n$, $\lambda_\parallel$, material age and cap position for representative energies. |
| Production and return | Shock spectra, upward momentum current through 10, 30 and 100 MeV, first upward crossings, upstream release, inward return, downstream inventory, recaptured weight, terminal loss and work. |
| Boundary sensitivity | Show normal depth, supported arclength, actual end position, $L_2$, cooling, returns and losses by birth hour. Plot both end conditions and their spread by band and exposure. Separate the two deciding differences from the short-domain diagnostics. Show the two depth limits and the radial error. Mark closure-limited results and show which derived quantities they exclude. |
| 1 AU observer | Hourly differential energy spectra and integral time profiles. Label $J(T)=v(dn/dT)/(4\pi)$ with units and frame. Combine disjoint grid and particle residence once per exposure. Show which source epochs contribute to each hour. |
| Comparison after release | GOES-8 EPS >10, 30, 50, 60 and 100 MeV, >100/>10, ACE/SIS >10 and >30 MeV, eligible SOHO/HSTOF bands and HEPAD context. Preserve native exposures, flags and gaps. |

Use a fixed diagnostic surface at $\ell=2L_c$ in the nominal case and count repeated excursions only after resolving $10^7$ m on opposite sides of that surface. Keep first-visit tracers separate from signed fluxes and numerical transfers. Count first acceleration through each threshold once even if cooling later brings the particle below it. For the two predeclared hours, use the [nine simultaneous production and arrival contrasts](validation/physics/BASTILLE_MOVING_SHOCK_PILOT_PROPOSAL.md#7-figures-and-interpretation). A resolved fall in production requires a negative upper simultaneous bound for the late-minus-early first acceleration rate. A change at the observer alone cannot establish it.

**Observation release is separate.** The conditional pilot can deliver model-only spectra even if the event reconstruction remains unavailable. Require an independently selected connected front, plasma and magnetic histories, ephemerides, instrument operators and uncertainty bounds before any nominal overlay. Verify archive hashes using the [event preparation record](test/event_2000_07_14/README.md). Use complete upstream exposures ending no later than the earlier of model passage and the 15 July UTC limits of 14:16:19 for ACE, 14:17:36 for SOHO and 14:37:00 for GOES. No residuals or observed overlays for sensitivities.

Only the independently admitted primary event calculation (P3) can enter [D2 and D3](validation/physics/BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md#d3-frozen-comparisons-and-decisions). D2 requires a single yield fit, response, live time and the focused comparison in the 15 July 12:45–14:15 UTC HSTOF window. D3 compares 14 July 16:00–17:00 with 15 July 13:00–14:00 UTC. In the linear event-excess calculation the common yield cancels in late/early ratios. Keep the sign test, the simultaneous seven-coordinate family and the $\ln 2$ limits for the two log changes and their difference. Preserve the prehistory gap and report earlier observed arrivals outside model support.

**Completion for this proposal** requires an applied and restartable switch, the matched accelerator, downstream error bounds, native one- and four-rank evidence, all three full histories and the stated diagnostics. A failed or unavailable channel retains its result and reason. The external review should decide whether the Wind-based support proxy and paired end tests suffice for a conditional pilot. Any event claim requires its own downstream support and the §5 error checks.
