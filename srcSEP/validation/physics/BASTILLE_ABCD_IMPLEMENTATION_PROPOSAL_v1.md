# Implementing the Bastille Day continuous shock experiment

**External review draft 1.0  ·  17 December 2026  ·  AMPS / srcSEP**

**Decision requested.** Approve the four implementation streams, the shared data contracts and the criteria for releasing the first controlled experiment. Reserve approval of the event inputs, production campaign and scientific conclusions for separate decisions. No new simulation results are claimed here.

**What happened to the protons already present when the fitted shock ended?** In the archived experiment, removing the accelerator also removed its scattering layer and changed the plasma carrying the particles. At the join, the gross transfer rate across 10 MeV was still 92% of its maximum. A tracer replay attributed 78% of the intermediate-grid peak above 10 MeV to protons that were already downstream beyond the layer at that instant. The tracer identifies where those particles were. It cannot tell us what continued shock evolution would have done to them.

We propose to branch one saved state three ways. Propagate it passively, continue the shock without new seeds, then continue with new seeds. The last pair measures the incremental effect of new injection under prescribed transport. The earlier high-energy rise requires a separate coronal reconstruction.

| Stream | First deliverable | What depends on it |
|---|---|---|
| A · Moving shock | A replayable branch point, continued front and bounded downstream volume | The first three matched histories and later passage |
| B · Corona | Dated, spatially supported alternatives for formation and connection | Early-source and event claims |
| C · Particle physics | A tested injection, return and transport interface | A native Parker and focused comparison |
| D · Measurements | An exposure ledger, verified detector operators and decision records | Interpretation of every contrast |

**Recommended release.** Start all four on independent fixtures. Release the first finite-volume experiment when A and the required part of D pass and a continuation has independent support. Keep the empirical event interpretation conditional on B, C and detector qualification. An unsupported interval remains visible in the results.

This specification accompanies the [reconstruction working paper](BASTILLE_LASCO_RECONSTRUCTION_WORKING_PAPER.md) and the [scientific campaign proposal](BASTILLE_CONTINUOUS_SHOCK_CAMPAIGN_PROPOSAL.md). The [review worksheet](BASTILLE_ABCD_REVIEW_WORKSHEET_v1.csv) assigns each work item an owner role, dependencies, evidence and a decision. Dotted labels such as C.1 identify implementation tasks. The existing C1–C7 stages and registered test IDs retain their meanings.

## 1. The baseline and the limits of the present code

The 14 July 2000 pilot follows one reconstructed line from 1.1 solar radii to 2 AU. The fitted interval is 10:44:52.545–11:33:43.337 on an approximate solar UTC clock. It starts with no accelerated population, then switches to passive transport until 18:00. The Earth position is an interior observation point. Particles can cross it more than once.

Across 11:00–18:00 the fine C35/45 WSO history gives 1.36 pfu above 10 MeV against 2,923 pfu on GOES-8. Its above-100 to above-10 fluence ratio is 0.295 against 0.106. The comparison includes ambient particles in the measurements and uses nominal band edges. One proton flux unit (pfu) equals one proton per square centimetre per second per steradian. These are retrospective diagnostics. The factors are unsuitable for setting a yield, field normalization, start time or pass margin.

### What the source audit changes

| Boundary | Existing behavior in the reviewed tree | Implementation decision |
|---|---|---|
| Front | [Provider](../../../src/models/sep_corona_swcme/shock_front/provider.h) evaluates a finite leading surface, local jump and ambient samples. Its [capability check](../../../src/models/sep_corona_swcme/shock_front/provider.cpp#L639) refuses a physical downstream volume. | Preserve this refusal for the ambient provider. Add a separately tested volume owner. |
| Native entry | [Main](../../main.cpp#L511) calls [RequireNativeParticleFront](../../adapters/reduced_shock_background_adapter.cpp#L460). The tabulated v1.4 cap is refused. | Keep the negative test. Admit a new combination only through explicit capabilities and a complete source and return path. |
| Transport | [AdvanceTubeShock and AdvanceSmoothTube](../../../src/models/sep_coronal_cme/include/sep_coronal_cme/matched_shock_transport.h) are conservative grid operators. The archived driver calls them directly. | Recover the driver as a versioned control. Verify linked stochastic transport separately. |
| Material line | [AdvanceSmoothCoronalTube](../../util/sep_coronal_transport.h) handles smooth intervals including rezone. The pilot retraces the Earth line. | Carry a persistent flux label. An observer changing lines cannot move the old population onto a new line. |
| Sampling | The archived pilot interpolates cell means at Earth. [SpacecraftStep](bastille_moving_shock/spacecraft_observer.h) integrates the radial pilot. | Extend the operator to a curved moving line and actual instrument exposures. |

A successful standalone grid result can support a numerical mechanism study. A production claim requires the linked mover, actual boundary dispatch and restart path, with the same physical inputs. Formal validation of this event remains **SKIP**.

## 2. Release zero and reproducible ownership

**Work item S0.** The integration lead preserves the existing evidence before changing a driver. The audited checkout has base **66433137b57328619a24c44728076248d7e29284** and local modifications. The base commit alone cannot reproduce the calculation. Section 18 identifies the archived manifests.

1. Verify all three manifests in place. Inventory tracked changes and untracked source dependencies. Separate build products, downloaded data, local paths and output trees from source. Record compiler, flags, libraries and environment. Never rerun a launcher into the old result directory.
2. Recover the algorithms in the archived geometry, particle and cohort scripts into a reviewed source module under **srcSEP/validation/physics/bastille_moving_shock**. Keep separate source files for extracting observations, fitting, building cases, calling shared C++ kernels, evaluating cohorts and producing figures. Remove hard-coded workstation paths. Preserve the original driver digest and review every delta.
3. In an isolated clean checkout of the proposed source revision, rebuild the shared libraries through their normal make targets. Recreate one WSO and one MDI trace and branch, then all 32 scans and 22 historical histories before claiming full replay. Store exact commands, versioned decks and processed-input digests. Retain the original three numerical resolutions.
4. Compare identical builds using canonical scientific records excluding paths and wall times. Require identical numerical payloads for a deterministic same-build replay. An unexplained difference blocks release. For changed toolchains preserve both records, quantify the discrepancy against independent convergence evidence and review it before admitting a replacement baseline.

### Smallest unit of delivery

Each item adds its failing fixture first, then the implementation and reader, then documentation. The pull request identifies existing production callers, configuration precedence, failure path, migration, negative controls and test placement. A source-only check cannot satisfy a linked requirement. Developers can run manufactured fixtures without any observational archive.

The integration lead owns shared schemas, native dispatch, result readers and build registration. A owns the interval state and candidate commit. B publishes read-only geometry and plasma evidence. C owns particle transfer and scattering. D reads committed states and owns observation products. Integrate by interface version. Require one lead to resolve a shared-header change and rerun all consumers.

**Exit.** Provide a replay report with one row per expected case, zero unexplained differences, and a dependency list that another reviewer can follow without a private scratch directory. Work on prototypes may start before that exit. Comparisons to the historical result may not.

## 3. Shared records and the physical clock

**Work item S1.** Agree on these versioned records before integrating any two streams. Names are proposed. Use typed C++ views at runtime and a documented, portable on-disk schema. Publish a small round-trip fixture with each schema. Internal physical quantities use SI. A unit and frame are part of the field definition.

| Record | Required contents | Owner and rejection rule |
|---|---|---|
| Run specification | Case, parent, intervention, code and executable hashes, inputs, units, solver, grids, validity, statistical family, seed and rank layout | Integration. Reject inherited defaults that change physics or an unlisted case. |
| Surface interval | Start and end, interpolation coefficients, shape, support, local normal and speed, patch ID, measurement uncertainties and alternatives | B supplies evidence. A evaluates it. Reject a rear root, unsupported extrapolation or mixed frame. |
| Tube interval | Permanent flux label, orientation, face positions, volume, field, density, pressure, flow, divergence, scattering, contact and end types on both sides | A. Reject missing side, stale generation, nonpositive volume or invalid area. |
| Crossing and inventory | Species, birth cohort, owner, transfer ID, epoch, remaining time, momentum, pitch status, weight, work, RNG index and unresolved returns | C. Reject duplicate ownership, lost remainder or invalid frame. |
| Exposure | Product version, channel, detector position and look, UTC edges, live intervals, response ID, quality, predicted integral, support and reason | D. Reject invented coverage, altered units, duplicated exposure or unrecorded geometry. |

**Clock.** Record both UTC strings and integer nanoseconds relative to the declared simulation origin, with a pinned time conversion. Use half-open intervals. The initialization is 09:00 UTC on 14 July. Preserve the historical inertial longitude zero fixed by the 09:55 Earth vector. Rotating to another basis must rotate all vectors and maps together. Transform frames at explicit epochs. Store spacecraft reception, inferred photon emission and local particle times separately. Never subtract a photon delay from the in-situ data.

**Event ownership.** Split at knots, starts, root births and losses, transfers, cadence changes, support limits, exposure edges and checkpoints. At a common edge commit the elapsed interval once, then select the new branch before its first source evaluation. A transfer exactly on the edge is represented once, with zero remaining old-step time. Test a tie and its immediate floating-point neighbors. Retain the uncertainty on an observed edge separately from the precision of a code timestamp.

## 4. Stream A — continue the front without changing the past

### A.1 · Freeze and extend the trajectory

Extend the [front configuration and interpolation](../../../src/models/sep_corona_swcme/shock_front/configuration.cpp) and the [surface evaluator](../../../src/models/sep_corona_swcme/shock_front/provider.cpp). Preserve all accepted pre-join polynomial coefficients. Appending data to a shape-preserving cubic interpolation can change the old last derivative and the particle state before the join.

For an added interval of duration $H$, let $z=(t-t_j)/H$. For each scalar component with endpoint values $a,b$ and rates $v_a,v_b$, evaluate

$$
y(z)=(2z^3-3z^2+1)a+(z^3-2z^2+z)Hv_a
+(-2z^3+3z^2)b+(z^3-z^2)Hv_b .
$$

Hold the original value and left derivative at the join. For the first implementation keep the fitted cap axis and width fixed. Derive new apex constraints from subsequent C3 images and independently associated features. Require positive radius, admissible speed at endpoints and every interior extremum, continuous normal velocity at the join and support for the entire requested interval. A more flexible shape requires B's identifiability tests. If the join cannot satisfy the constraints, refit the common history and regenerate all three controls.

**Tests.** Recover an analytic expanding sphere and an oblique finite cap. Append a knot that would change the old last derivative under a global refit. Compare the old coefficients, every prefix science record and the common checkpoint digest. Deliberately select the generating sphere's rear root, miss a pair of roots inside a step, and let an extremum violate monotonicity between valid knots. Require a distinct rejection for each. Detect grazing contact as a separate class.

### A.2 · Carry the material line

Use [CapturePhysicalStep](../../adapters/reduced_shock_background_adapter.h) and [material geometry](../../util/sep_reduced_geometry.cpp) with one immutable configuration and one generation for the accepted step. Advance labelled faces in the declared flow. Trace from the instrument separately to identify the sampled tube. Measure flux, volume, swept faces and compression on both sides. Split at the source surface. Crossing a mesh or instrument boundary alone cannot create or destroy particles.

Report no surface, no hit, unresolved, subfast and solved fast distinctly. A supported subfast interval turns off fresh shock work and seeds while existing protons continue moving. An unsupported front or field prevents a physical continuation through that interval. An unobserved but still shocked line retains its history. Demonstrate these distinctions with two lines, an observer switch, a subfast gap and a restart at reactivation.

## 5. Stream A — downstream plasma and rollback

### A.3 · Build a volume from independently supported plasma

Give the new volume provider a side-specific state query and a support mask. Prefer an event magnetohydrodynamic (MHD) solution with density, pressure, velocity and field. If only a reduced sheath is justified, tabulate material parcels by time of crossing, initialize them from the regular jump, evolve mass, magnetic flux and thermal state with a stated expansion law, and stop at the independently supported contact. Verify continuity of normal mass flux and normal field at the shock. A tangent extension of the last jump remains an engineering alternative. Preserve the ambient provider's refusal to assert a physical sheath.

With inward arclength $x$, heliocentric radius $R$ and positive inward radial cosine $c_2$, the local straight approximation is acceptable only when

$$
\sqrt{R^2-2Rc_2x+x^2}-(R-c_2x)\ \leq\ 0.10\,c_2x .
$$

Intersect that bound with physical sheath support, the permitted radial range and the provider's validity. Track the active constraint continuously. Test the Cartesian distance directly, including radial and grazing limits. Keep the normal projection for the acceleration law distinct from this radial projection. Where the actual tube is available, integrate its metric directly.

**Boundary experiment.** For every deciding history start from initialization at one quarter, one half and all supported depth, each with zero-gradient outflow and a zero-density absorbing end. Keep interior spacing and physical coefficients unchanged. Compare full absorbing against full outflow and half outflow against full outflow. Both deciding differences must meet §15. Keep the other cases diagnostic. Preserve boundary displacement and signed flux even when the allowed depth shrinks. Independently bound omitted returns with a supported larger solution or a conservative finite-time transport bound. A stationary return estimate alone cannot bound an evolving energy band.

### A.4 · Commit one physical step

Extend the step at [main_lib.cpp](../../main_lib.cpp#L1456) and [physics checkpoint](../../physics_checkpoint.h) through a private candidate state. Capture the interval, locate crossings, form the metric, advance, reduce ledgers, check all ranks, then publish field, particles, exposure increments and the next checkpoint together. A failure on any rank discards the candidate everywhere. Buffer output until the collective decision. Do not mutate prior checkpoints.

Restart before and after activation, at the fit join, at a transfer and at passage. Compare uninterrupted, write-and-continue and fresh-process resume on one and four ranks. Force a stale epoch and one-rank rejection after a proposed deposit. Require the old digest, no extra exposure, and exactly one deposit on retry.

## 6. Stream B — recover an early front that the images support

### B.1 · Assemble the measurements and their clocks

Extend [coronal inputs](../../test/event_2000_07_14/prepare_coronal_inputs.py), [image processing](../../test/event_2000_07_14/prepare_coronal_imaging.py) and [front projection](../../test/event_2000_07_14/screen_front_projection.py). Keep immutable original bytes, calibrated derivatives, software versions, quality selections, masks and all rejected candidates. Separate optical disturbance, material rim and radio source. Ask two analysts to extract traces independently with particle plots excluded from the workflow.

| Evidence | Procedure | What can block use |
|---|---|---|
| SOHO/EIT 195 Å | Reprocess Level 0.5 with the event-date calibration or verify a calibrated product. Start with 10:12:52 and 10:24:10 reception and examine the 10:36 feature. Compare derotated fixed and running differences. | Unresolved saturation, pointing, cosmic rays, exposure, limb geometry or association |
| LASCO C2 and C3 | Repeat the sequence join and detector-specific differences. Extend C3 past the last fitted knot. Retain catalog and gradient tracks, uncertainties and non-detections. | A change of feature or an unconstrained line-of-sight depth |
| Metric and interplanetary radio | Acquire calibrated time-frequency data covering the candidate fundamental and harmonic. Record receiver gaps, interference, drift and possible band splitting. | No measured support at 65 or 130 MHz in the selected Phoenix-2 data. A published pick can constrain timing conditionally. |
| Spacecraft | Extend geometric ephemerides for each instrument through its required interval. Check transformations with a second calculation at knots and passages. | Unsupported epochs or a substituted Earth position in a spacecraft-specific calculation |

The [SOHO EIT processing documentation](https://soho.nascom.nasa.gov/solarsoft/soho/eit/doc/eit_ssw.html) identifies the calibration tools. Save the actual software and correction-table identities used. Retain the 10:17.2, approximately 10:19 and 10:28 radio reception alternatives from the [working paper](BASTILLE_LASCO_RECONSTRUCTION_WORKING_PAPER.md). The [Gopalswamy et al. accepted manuscript, p. 7](https://cdaw.gsfc.nasa.gov/publications/gopal/gopal2012SSRv_GLE.pdf#page=7) motivates a 130 MHz harmonic candidate. Preserve emission mode and source region as unresolved until tested.

**Exit.** A reviewer must be able to reproduce every fitted point from image or spectrum identifiers and processing decisions. Insert a duplicated timestamp, a wrong filter, a missing calibration plane and a second light-time correction. Each must fail its intended check.

## 7. Stream B — separate geometry from plasma inference

### B.2 · Recover a family of surfaces

Begin with the eight original geometry hypotheses on the two field backgrounds. Fit the observed projected edge at each supported position angle using the actual spacecraft distance and occultation mask. Preserve correlated center, plate-scale, roll and clock errors. Model edge-family disagreement as a structural alternative. Reproduce the five versus three split in connected fast crossings from the archive as a migration check. This split supplies no prior probability.

Fit evolving width or axis drift only after evaluating the weighted sensitivity matrix of projected coordinates to fitted parameters. Normalize perturbations by independently supported parameter ranges. Report singular vectors, rank versus noise, profile intervals and prediction changes. Reserve complete sectors and epochs where the remaining fit is overdetermined. A zero residual from one fitted height per epoch cannot justify extra axes. Retain unresolved alternatives whenever a parameter change inside measurement uncertainty flips connectivity. [Rouillard et al. (2016)](https://arxiv.org/abs/1605.05208) used multiple views for another event. The same depth constraint cannot be assumed here.

### B.3 · Evaluate plasma at the candidate patch

Start with the [background preparation](../../test/event_2000_07_14/prepare_coronal_background.py) and [polarized-brightness profile](../../test/event_2000_07_14/coronal_pb_profile.py). Compare the WSO CR1965 and MDI magnetic boundaries with their quality and observation epochs. The old flux multipliers of 10.0311 and 1.55334 deserve a separate field-strength uncertainty study. Do not propagate the common outer normalization as a coronal measurement.

Forward-project a candidate electron density through the Thomson scattering kernel, instrument footprint and background subtraction. Preserve line-of-sight ambiguity, temporal separation and calibration uncertainty. Use spectroscopic pressure, composition and outflow constraints only where their footprints overlap. Treat plasma pressure as a required input for fast-mode classification. The [Young et al. archive](https://zenodo.org/records/4321563) provides simulation products. The local extracts of streams 352 and 353 lack the needed pressure and complete surface support. Seek the parent time-dependent volume with grid, time alignment, boundaries and energy closure. Check it against independent fields and timings. The [Török et al. eruption model](https://arxiv.org/abs/1801.05903) illustrates that event-specific calculations can still have appreciable arrival and orientation errors.

**Radio test.** For harmonic number $h$, use $f=h\,8980\sqrt{n_e}$ in Hz for electron density in electrons per cubic centimetre. A 130 MHz second harmonic needs about $5.24\times10^7$ electrons per cubic centimetre. Test upstream and compressed density separately. Apply a supported compression just once. Fit the drift as well as frequency. A radio-compatible flank does not fix the density on Earth's line.

## 8. Stream B — classify the first supported connection

### B.4 · Submit a signed interval to A

For each admissible front and plasma pair store the local surface point, outward unit normal, velocity in the agreed inertial frame, front normal speed $V_n$, upstream velocity, density, pressure, field and covariance. Define $u_1=V_n-\mathbf U_1\cdot\hat n$. For an isotropic ideal MHD closure use

$$
v_A^2=\frac{B^2}{\mu_0\rho},\quad a^2=\frac{\gamma P}{\rho},\quad
c_f^2=\frac{a^2+v_A^2+\sqrt{(a^2+v_A^2)^2-4a^2v_A^2\cos^2\theta}}{2}.
$$

Mass density includes the declared composition. The acceleration source counts protons separately. Use the signed field-normal cosine for particle orientation. Determine the fast margin $u_1-c_f$ over jointly supported inputs. Require positive inflow, a regular compressive jump, characteristic ordering and a transverse leading-surface hit. Compare the solver to an independent solution of the conservation equations, including mass, normal field, tangential electric field, momentum and energy. A missing primitive cannot be converted to zero.

| Event | Evidence to emit | Censoring or exclusion |
|---|---|---|
| Formation in covered region | Last supported nonfast and first solved fast patch anywhere surveyed | Incomplete surface coverage cannot establish the first shock globally. |
| Connection | Bracket of a solved fast hit on a persistent line sampled by the observer | A positive first sample gives only an upper bound on onset under that hypothesis. A missed trace leaves a gap. |
| Injection and release | First supported seed flux and outward crossing distribution by energy | A fast root alone gives neither a seed count nor a release time. |
| Detection | First supported exposure satisfying a frozen criterion | Only a qualified detector and causal transport can support an arrival claim. |

Refine both time spacing and **all** local tracing limits. The previous 30 and 15 s scans share a local radius cap. Halve that cap as well as the global spatial step. Test changes of polarity, tangency, rim contacts and two intersections inside a step. For a proposed five-minute product require combined numerical timing uncertainty within one bin. Report broader physical brackets at their supported resolution.

**Decision rule.** Report a common onset interval only if all admitted members support a transition on the same identified patch. If plausible reconstructions disagree on occurrence or connection, retain conditional histories and require extra measurements or independently tested evolving MHD for a unique interpretation. A physical split is a scientific outcome.

## 9. Stream C — seed supply, input semantics and shock work

### C.1 · Select a single accelerator through the input deck

Implement the reviewed [source contract](../../PARTICLE_SCATTERING.md) through the [shared layout](../../../src/models/sep_common/sep_input_layout.h), [initialization](../../util/sep_initialization.cpp), [CLI](../../util/sep_cli.cpp), [run configuration](../../util/sep_run_configuration.cpp) and native initialization. This is a **proposed fragment**, insufficient to run a case today. Complete decks must also name background, end conditions and scattering.

```text
#begin source: shock
  accelerator = matched-tube
  seed_fraction = 1e-6
  seed_kinetic_energy_j = 1.602176634e-14
  returning_particles = pass
#end source
```

Keep the legacy net release fraction in its existing field. Reject it in matched mode. Reject matched fields on the legacy path. Preserve presence flags, value origins, serialization, versioned checkpoint readback and the current default. Canonicalize delete and absorb to absorb for the field-line input. A CLI choice may confirm an explicit deck. It cannot turn a legacy release rate into a seed rate. Check the existing 3D consumer separately. Keep its restrictions.

### C.2 · Count physical seeds and their energy

At a transverse crossing with flux magnitude $\Phi$, field strength $B_1$ and acute obliquity $\theta_1$, compute

$$
A_n=\frac{\Phi}{B_1\cos\theta_1},\quad
\dot N_s=\eta_s n_pu_1 A_n,\quad
\dot E_{\rm in}=\tfrac12\rho_1u_1^3 A_n .
$$

Resolve a finite overlap area near grazing incidence or refuse that patch. Count the swept tube once. For a physical reservoir integrate the incident distribution and selection law over incoming velocities. Record which portion is already represented. A particle energized again keeps its birth cohort. Thermal, suprathermal, initial and separately supported flare populations need mutually exclusive definitions and energy ledgers.

Preserve the 0.1 MeV monoenergetic case above as the control. Test 0.3 and 1 MeV separately at the same swept fraction. Export the seed anisotropy diagnostic $3u_1/(v\cos\theta_1)$ through the entire history. It exceeded unity in the pilot. Event inference requires C.3 or an independently bounded approximation. Apply the 1% energy screen per source interval and cumulatively. Reject an excessive trial without lowering its yield.

## 10. Stream C — kinetic crossing and return

### C.3 · Resolve a crossing in the local moving frame

Use [the boundary routines](../../reduced_shock_boundary.cpp) for root discovery and controlled first-passage tests. Keep the old absorption route separate. Reuse root tables and the crossing tests from PrepareBoundary and CheckBoundary. An inward matched crossing must bypass the terminal deletion in AbsorbInitialReturn. The matched route must carry an incident proton into a physical state on exactly one side of the shock. Crossing sunward does not by itself destroy a proton.

1. Construct the outward unit normal, surface velocity and two plasma frames at the crossing epoch. Transform energy and direction consistently. Sample incident flux with the positive inward relative normal speed as weight. For a gyrotropic distribution integrate the gyrophase dependence of that weight where the selected closure requires it.
2. Use a documented shock transition model. For the adiabatic test, in a supported frame with vanishing motional electric field and zero potential, conserve particle energy and the first magnetic invariant. An incident particle can transmit only when its downstream parallel momentum squared is nonnegative. Test the critical pitch from either side. Reject an unavailable frame, missing potential model or unresolved ratio of gyroradius to transition thickness for a physical interpretation.
3. Compare with an independently supported scattering transition when adiabatic ordering fails. Archive the conditional reflection, transmission and return distributions by incident momentum, pitch and obliquity. Do not substitute a free injection parameter inferred from GOES. A missing transition model limits the claim to a conditional range.
4. Propagate transmitted particles in the evolving downstream state. Classify first return, terminal loss and finite-time residence separately. Count later crossings as exchanges of the same inventory. Include angular and energy changes in the same accounting frame. The grid compression operator and the resolved kinetic shock must never energize the same crossing twice.

**Analytic pulse.** For distance $X>0$ measured away from a fixed shock, constant outward drift $a>0$ and spatial diffusion $\kappa$, the probability of hitting zero by time $t$ is

$$
H=\Phi_N\!\left(\frac{-X-at}{\sqrt{2\kappa t}}\right)
+e^{-aX/\kappa}\Phi_N\!\left(\frac{-X+at}{\sqrt{2\kappa t}}\right).
$$

Here $\Phi_N$ is the standard normal cumulative distribution. The large-time limit is $\exp(-aX/\kappa)$. Test all nine combinations of $Xa/\kappa=0.25,1,3$ and $ta^2/\kappa=0.25,1,4$. Require simultaneous absolute error at most 0.01. Reverse the drift as a sign control. In an absorbing empty-downstream test require exactly zero downstream inventory. Never use an infinite-time probability as the expected transient count.

## 11. Stream C — the two-way transfer and mover comparison

### C.4 · Separate physical confinement from numerical transfer

Define a continuous physical diffusion profile on both sides. Historical replay uses an arclength-based blend and upstream projection as in the archived pilot. The proposed matched deck uses normal distances. Translate distances by integrating the local signed normal projection along the actual line. In the planar reduction with effective normal diffusivity $\kappa_n$ and constant cosine $c$, a surrogate arclength diffusivity $\kappa_s=\kappa_n/c^2$ reproduces that normal diffusion. Declare this surrogate explicitly. It is not a microscopic cross-field mover. For the accelerator compare local perpendicular-to-parallel ratios 1 and 0.1. Use each side's own field and angle. Validate the reduction before extending it to a curved interface.

Place the outer handoff at $D+h$ and the returning handoff at $D-h$, beyond the physical transition. With fixed confinement and transition lengths, vary the offset of $D$ past the transition over 50, 100 and 200 million metres. Vary $h$ independently over 10, 5 and 2.5 million metres. Use 100 and 10 million metres as the central pair. This gives five settings. Resolve first passage during the substep, including hidden diffusive returns between like-sided endpoints. Continue the remaining physical time with the new owner.

Track every transfer with one debit and one credit. Conserve number and kinetic energy when projecting into momentum bins. Use a declared sub-bin reconstruction and an explicit tail ledger. A focused inflow needs a flux-weighted pitch distribution. An isotropic density alone cannot supply that distribution without a tested closure. Within the overlap count each owned contribution once. Keep separate residence and work histories by birth cohort. For a constant-coefficient bridge with both endpoints at distances $x,y>0$ from a fixed wall, verify the conditional hidden-hit probability $\exp[-xy/(\kappa\Delta t)]$. Refine variable fields and wall motion against a separate first-passage solution.

### C.5 · Test two distinct comparisons

First replay one outward current with common imposed incoming conditions or identical terminal loss at the interface. Compare [AdvanceParker](../../util/sep_parker_core.h) and [AdvanceFocusedTransportDmumu](../../util/sep_focused_transport_core.h) through their production wrappers. Check **fte-mfp** where its provider supplies the same law. Then enable returns on both sides and repeat. The second contrast includes changes in the release distribution.

The uniform reference uses $D_{\mu\mu}=v(1-\mu^2)/(2\lambda_\parallel)$ and its derivative $-v\mu/\lambda_\parallel$. Test free streaming, magnetic focusing, zero pitch flux at both endpoints, pitch relaxation, strong-scattering diffusion and passage time. Use the full gyrotropic coefficients where required. The [focused transport primer](https://arxiv.org/abs/2012.07570) motivates comparing anisotropy as well as intensity. A successful grid split or isotropic test cannot qualify angular transfer.

## 12. Stream C — independent reference and energy audit

**Reference design.** A contributor independent of the implementation builds a single-domain method of lines on a different mesh with independent quadrature, discontinuity conditions and stiff integration. Provide planar and expanding-tube cases at 2.5 and 5 solar radii and 1 AU. Both comparison points lie inside the domain. Run a kinetic angular reference as well where the tested approximation requires it. Converge the reference before scoring the candidate. A solution computed by the candidate kernel cannot serve as its own oracle. Verify the same area, divergence and frame conventions in both regions. For smooth flow recover the material momentum law d ln p / dt = −div U / 3. Exclude the shock jump from that divergence when the accelerator separately pays compression work.

In the steady, planar test-particle limit use the shock-frame normal speeds $u_1>u_2>0$, compression $r_c=u_1/u_2$ and phase-density slope $q=3r_c/(r_c-1)$. Check the no-escape power law and finite escape separately. The reference mean acceleration time from $p_0$ to $p$ is

$$
\bar{t}=\frac{3}{u_1-u_2}\int_{p_0}^p
\left(\frac{\kappa_{n1}(p')}{u_1}+\frac{\kappa_{n2}(p')}{u_2}\right)\frac{dp'}{p'} .
$$

Compare the full age-dependent spectrum, cumulative escape current and finite-time upper tail with the transient reference. An arrival can precede the mean. Use a scatter-free causal test for an earliest transit. [Drury (1983)](https://doi.org/10.1088/0034-4885/46/8/002) provides the planar acceleration framework. These idealized solutions do not determine the event's injection efficiency.

### Conservation across owners

For each interval sum stored, escaped and incident contributions in one frame. With $W$ positive into particles and explicit loss energy $L$ positive outward, require

$$
\Delta E_{\rm stored}+E_{\rm exits}+L
= E_{\rm seeds}+E_{\rm inflow}+W_{\rm shock}+W_{\rm smooth}+W_{\rm waves}.
$$

Include both ends, momentum tails and unresolved inventory. For number conservation omit work and count only terminal particle losses. A shock-side transfer cancels globally. Score each side before cancellation. A signed cohort work diagnostic identifies reacceleration of old particles. An Eulerian density has no individual last-passage time.

Compute $E_{\rm seeds}+W_{\rm shock}$ against the integrated incident kinetic energy on the same patch and interval. Retain positive and negative work separately. Include downstream residents and losses through the ledger once. Record an unsupported energy denominator explicitly. Keep smooth cooling and wave work separate from the accelerator charge.

## 13. Stream D — exposure and response

### D.1 · Publish the observation inventory before fitting

Extend [event preparation](../../test/event_2000_07_14/prepare_event.py) with product-specific versions, native identifiers, raw and processed digests, units, species, energy bounds, time-tag meaning, quality, live time, detector orientation, response and ephemeris. Preserve both original and converted epochs. Keep every missing interval. Freeze the inclusion table without access to new model residuals.

| Product | First useful output | Additional admission before quantitative use |
|---|---|---|
| GOES-8 and GOES-10 EPS | Separate five-minute series for corrected integral p3, p4, p7 and native differential channels. Retain raw timing audit. | Verify product corrections, contamination, acceptance, saturation, background and geomagnetic access for each spacecraft. |
| HEPAD and ACE SIS | High-energy tail and independent hourly context. Keep the ACE 17–18 gap. | Identify response tails, species, flags and time support. Do not convert an integral channel to a point spectrum. |
| SOHO HSTOF | Conditional D2 count prediction at 0.408, 0.483 and 0.557 MeV | Require look and exposure geometry, velocity transformation, angular response, absolute calibration and focused comparison in the actual interval. |
| Wind and other missions | Independent timing or additional channel coverage | Require product documentation, valid particle species and detector position. Use only the role declared before comparison. |

Use the [NOAA instrument archive](https://www.ncei.noaa.gov/products/goes-1-15/space-weather-instruments) to locate the applicable EPS and HEPAD documentation. A product-level description alone does not establish a usable response.

### D.2 · Predict the recorded quantity

For an effective area before angular integration $G_i(E,\Omega,t)$ and differential directional intensity $j$, form expected counts

$$
C_i=\int_{\rm live}dt\int dE\int d\Omega\ G_i(E,\Omega,t)\,j(E,\Omega,t).
$$

For an isotropic density integrated over an energy bin, the diagnostic intensity per energy is the bin average of speed times differential density divided by $4\pi$. Record the quadrature and convert square metres to square centimetres explicitly. Do not integrate an already solid-angle-integrated geometric factor twice. Apply the documented count-to-product estimator to simulated counts or compare in count space. Keep true, background and measured channels distinct. A nominal top-hat comparison is descriptive. Test a constant spectrum, a power law, a narrow line at a band edge and a directional beam. A reversed look axis, factor of $4\pi$, MeV-to-joule error or duplicate live-time correction must be detected.

## 14. Stream D — timing, interpretation and figures

### D.3 · Sample moving lines without mesh-induced rises

Extend [the observer](bastille_moving_shock/spacecraft_observer.h) and [exposure comparison](bastille_moving_shock/compare_observer_exposures.py). At each quadrature time locate the actual instrument and its supported line. Resolve changes in the containing cell, shock passage, response, quality and owner. Integrate the reconstructed distribution on each smooth interval. Preserve both sides of mixed exposures, their covered time and fluence. Missing coverage must invalidate the full-bin comparison.

Test a uniform signal, a spatial ramp on a moving mesh, a discontinuity crossing mid-exposure and a curved-line transit with an independently known integral. Repeat with non-nested grids and shifted observer positions. Report peaks at a cell transition and plateaux entered there. Archive one-minute or finer model histories during the rise and the original exposure integrals. Crossing times are brackets. Do not align peaks or assign a time from the first nonzero Parker tail.

### D.4 · Freeze the decision table

| Question | Required output and interpretation |
|---|---|
| Prompt arrival | Compare 1%, 10% and 50% peak crossings on common valid exposures. Use a labeled window peak until the entire day is covered. Censor gaps and pre-existing signals. Include disjoint energies so fast protons shared by integral bands remain visible. |
| Sustained rise | Show 11:00–18:00 on 14 July and compare 15–16 with 17–18 separately for both GOES spacecraft. Publish absolute intensity, fluence, hardness and cohort differences together. |
| Inherited D2 calibration | Only an independently admitted primary P3 can use the 15 July 12:45–14:15 HSTOF fit. Require all three count checks, linearity at two yields and positive observations. Fit one mean log scale once and repeat energy screening. |
| Inherited D3 trend | On that primary retain GOES-8 14 July 16–17 and 15 July 13–14. Require positive and negative changes respectively above 10 and 100 MeV with zero excluded. Quantitatively require all three residual intervals including log hardness inside plus or minus ln 2. |

Here D2 and D3 retain their meanings in the [Sun-to-Earth plan](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md). P3 is the independently selected primary physical history in that plan. For linear excess, yield cancels from D3. Missing HSTOF calibration alone cannot block it. No such cancellation is presumed with additive backgrounds or nonlinear feedback.

**Figure contract.** Deliver the front and connection timeline, shock and detector spectra, exposure-matched time series, differential spectra at common hours, cumulative returns and signed work. Publish the machine-readable rows behind every mark, including masks, energy widths, angular convention, units and confidence or scenario labels.

## 15. Acceptance criteria and uncertainty

These are release limits for the applicable claim. Retain stricter inherited limits. A percentage of peak applies to a profile where specified. It cannot excuse an error in a separately scored late-hour integral.

| Check | Reference and required result |
|---|---|
| Geometry, jump and injection | Analytic geometry and independent jump solution. Correct branch, signed normal, root count and support class. Relative jump and compression error at most $10^{-8}$, analytic swept-rate error at most $10^{-10}$. |
| Material and budgets | Recover $p/\rho^{1/3}$ on a smooth comoving parcel. Relative momentum error at most $10^{-11}$ for constant divergence and $10^{-3}$ for refined variable flow. Deterministic balance within $10^{-8}$ and compensated native balance within $10^{-10}$ of summed absolute operands. Empty sums exact. No negative populations. |
| Transport | Independent planar and curved transient. Error at most 5% of the resolved band peak and 5% of cumulative escape energy. Require the pulse checks in §10. |
| Depth and handoff | Both deciding end comparisons and each interface shift within ±1% of the central resolved quantity. Profiles use central peak, hourly values and fluences their own magnitudes. For positive ratios require log differences within ±ln(1.01). Include the HSTOF channels. |
| Detector and refinement | Analytic band and exposure errors within $10^{-8}$ relative, exact masks. Each numerical contribution at most 1% of fine peak, total at most 3% including interactions. Numerical tenth-peak timing uncertainty at most five minutes. |
| Parker applicability | Against the focused solution, within 5% of band peak and one five-minute timing bin. In the calibration window require simultaneous 5% of each focused count. Use a qualified focused result for an ineligible Parker band. |
| State and applicability | Exact owner counts and rollback, restart within frozen arithmetic bounds, per-interval and cumulative test-particle energy fractions at most 1%. |

**Intervals.** Freeze every deciding case, cut, band and intervention before the physical run. Keep the SEP records out of the selection of the front, seed population, field and turbulence. For a family of $K$ scalar tests allocate two-sided error $0.05/K$ with skipped slots retained. Add deterministic reference and discretization bounds to sampling intervals. Keep structural ranges and instrument systematics visible. For near-zero denominators require a reviewed absolute criterion before launch or report an unresolved bound. Do not use a numerical floor.

**Outcomes.** PASS requires an evaluated criterion wholly met. FAIL records an evaluated miss, with an inconclusive label when an interval straddles a limit. Missing capability or evidence gives SKIP. An execution, integrity or parser failure gives ERROR. A failed coordinate blocks dependent attribution. Preserve all computed values.

## 16. First release — the controlled simulations

**Gate G1.** Require S0, S1, A.1–A.4, D.1, D.3 and D.4 plus the analytic band control of D.2. Full detector inference also requires the actual response. Use the frozen monoenergetic law with the analytic swept-rate and energy checks from C.2. It does not need the new native kinetic source. Obtain independent post-join kinematics and a bounded volume before labeling the result physical. An analytic continuation on manufactured inputs tests the machinery only.

### Build the common prefix once per configuration

Use C35/45 WSO, C35/45 MDI and G4/45 WSO as the initial engineering cases. These are the 35° tilt catalog and four-sample gradient families with 45° cap half-width, using the named magnetic maps. Run r1 and r2 from the same physical specification. The archived spatial counts are 137 and 273, the momentum counts 99 and 195, with active step limits 15 and 7.5 s. Repeat decisive comparisons at r3, with 409 cells, 291 momentum bins and a 5 s active limit. A terminal fitted segment should preserve the actual fractional time at the join.

| History | Action after the last fitted knot | Use |
|---|---|---|
| R0 archive | Retain historical ambient transport and the old three-knot geometry | Test migration on the original mesh and 2 AU domain. |
| R0 matched | Keep the new common pre-join history, then disable accelerator, work and layer using the documented passive operator | Comparator for R1. Preserve all inventory and charge any metric change explicitly. |
| R1 | Continue the front, plasma, shock work and scattering, with no subsequent births | R1 minus matched R0 measures the joint effect on stored particles. |
| R2 | Same as R1 with permitted new seeds | R2 minus R1 isolates new supply in linear prescribed transport. |

Branch the committed checkpoint before injection into the next interval. Include the partially accumulated detector exposure and all RNG states. Require identical prefix hashes within each matched set. Keep the driver clock and observation support identical after branching. Validate the passive transition with a conservative remap if needed. If the new plasma or geometry changes the prefix, rerun matched R0.

**Decisive diagnostic.** Evolve old and new cohorts separately and together on the same R2 operator. With linear transport require the sum to reproduce the combined state and the old population to reproduce R1 within the ledger bounds. Report contributions, including signs, at the shock, the interface and the observer. A changed scattering or flow history across R1 and R2 invalidates this attribution. For a nonnegative linear solution, new seeds can only increase or leave unchanged an absolute fluence. Their contribution can still steepen a decline if their fractional share falls with time. A resolved negative increment triggers an audit of the source and comparison operator.

## 17. Subsequent releases and scientific limits

### G2 · Early source and native transport

**G2a.** For R3 add B.1–B.4, the supported A history, the supported seed and detector records and all relevant G1 checks. Start at 09:00 on 14 July, run to 18:00, then check earlier starts at 06:00 and 00:00 where supported. Run three histories on the same reconstruction. The first allows all supported sources. The second suppresses births before the first LASCO epoch. The third suppresses those births and early shock work. Preserve the distinct legacy cutoff 11:10:45.322 as a separate sensitivity. No pre-existing population makes the early-work difference empty in the suppressed pair. If the first connected accelerator occurs after the cut, report the lack of leverage.

**G2b.** For R4 introduce the qualified kinetic seed and return law. Keep the upstream reservoir identical. Test each change separately before the coupled result. For R5 compare replay and two-way propagation under C.4–C.5. Require the independent transient, linked native, MPI and detector checks. A refitted R3 minus R2 mixes geometry and source effects. Only the controls sharing the R3 reconstruction isolate the early contribution.

### G3 · Passage and the next 48 hours

Use the extended domain from initialization. Require support beyond the farthest shock plus the entire scattering layer and a verified escape guard. Check 3 AU against 4 AU or farther where supported. A provider ending at 2.5 AU cannot qualify the extension. Continue through 17 July 14:37, 77 h 37 min from the proposed start. Preserve earlier outward crossings and possible returns to 1 AU.

Branch at the admitted passage into continued injection and no new seeds with identical work and plasma. The primary is the log fluence ratio above 10 MeV in complete independently connected sheath hours. Retain ln(1.25) as the materiality threshold. Recheck reachability and the uncertainty of omitted tails independently. Require the entire uncertainty interval below it for a small contribution or above it for a resolved material contribution. Report the 30 MeV secondary and the 100 MeV tail. Preserve cloud, unknown and all-hours engineering histories separately. The [Wind chronology](https://epact2.gsfc.nasa.gov/don/01Lepping.pdf#page=4) is a local reference. Each observer needs its own passage and connectivity mask.

### G4 · Wave feedback

Compare a prescribed partner and a live partner for Track A, Track B resolved and Track B integrated. Require moving-line qualification, consistent wave energy conventions, support and losses, one payment owner and signed particle-wave closure. Keep reconstructed integrated spectral shapes labeled. Publish spectra, local energy growth and damping after transport subtraction, work and detector intensities. Do not attribute nonlinear changes by linear cohort subtraction.

## 18. Work volume, automation and evidence

### Cost the actual stages

| Release | Logical volume before extra controls | Scheduling decision |
|---|---|---|
| S0 | 32 scans and 22 historical particle histories | Clean replay. Prior serial particle medians were 18.4, 62.2 and 171.4 s at r1, r2 and r3. |
| G1 | Three geometries times two resolutions times three branches give 18 logical histories. r3 adds nine if all three are retained. | Start with one triplet. Time active evolution and I/O before dispatching the others. |
| Depth study | Six depth and end choices per history. Applying all to the 18 G1 cases gives 108 total including the central 18. | Rebuild each depth from initialization. Share only proven identical prefixes within a depth. |
| G2 | At least three early histories times two transport treatments per reconstruction and resolution. Five transfer settings per selected central case. | Separate development keys, reference solves, R4 controls and full replicated costs. |
| G3 and G4 | Two post-passage arms per qualified prefix. Six live and passive wave arms per qualified configuration and replicate. | Measure wall time, peak memory and checkpoint size before requesting full resources. |

For the new convergence study use 60, 30 and 15 s host windows with separate substeps, and 64, 128 and 256 momentum cells per decade. Vary spatial, pitch, interface and detector resolution individually and jointly. Price these separately from r1–r3.

Use four MPI ranks and one OpenMP thread per rank for the initial linked study, with a one-rank comparison. Historical scans were independent serial processes. For each phase measure wall seconds per simulated second on the intended layout. Price shared prefixes once plus all suffixes, setup, restarts, output and analysis. Report core-hours and wall hours separately. Do not infer a 77-hour run time from passive timing.

Use whole independent histories as replicates. Share keys within a matched intervention. Estimate paired spread at target weight with disjoint development keys. For planning take the largest $\lceil(z_{1-0.025/K}s_{j,U}/h_j)^2\rceil$, with a prespecified upper spread estimate and sampling half-width at most one third of that margin. Verify coverage and tails independently. Use exact binomial intervals for independent pulse trials. Publish the cost and precision decision before generating production keys.

### Evidence pins

The three **SHA256SUMS** files under **test_output/srcSEP** were verified for this review. The following prefixes identify their full hashes in the accompanying checksum index.

| Local directory | Manifest digest prefix |
|---|---|
| [bastille-lasco-c23.b1B7QwSk](../../../test_output/srcSEP/bastille-lasco-c23.b1B7QwSk/SHA256SUMS) | 6acab1a88c05135a |
| [bastille-lascodeck-particles.e7waKag9](../../../test_output/srcSEP/bastille-lascodeck-particles.e7waKag9/SHA256SUMS) | 25c9d84c273ac349 |
| [bastille-source-analysis.6ICszkDv](../../../test_output/srcSEP/bastille-source-analysis.6ICszkDv/SHA256SUMS) | efd4edded12051ed |

## 19. Integration sequence and review decisions

### Integration and registration

Build through [srcSEP/makefile](../../makefile) and the existing coronal libraries. Keep the supplied command-line parser and existing three movers. Add tests to [the SEP orchestrator](../../../tools/sep_test_orchestrator.py) and explicitly select long cases in [the long runner](../../../utility/nightly/runners.long.json). The current **sep-bastille-shock-development** entry has four jobs and a 20-minute limit. Keep bounded tests within measured capacity. Give longer linked studies a separate measured slot. Never reduce a physical test to meet a scheduler budget.

Retain existing checks for the finite cap, material line, coronal transport, observer and particle inputs. A step definition alone does not ensure selection. Test the actual scheduler expansion and reject missing, duplicate, stale and failed rows. Recheck PCLI01–PCLI12 around parser and initialization changes. Exercise help, malformed input, existing decks, canonical readback, restart and the native globals on both file and CLI routes. Run strict warnings, ASan, UBSan and decomposition checks on the appropriate fixtures.

| Merge order | Independent work | Integration evidence |
|---|---|---|
| S0 and S1 | Archive replay, schema examples, build and test-reader design | Reproducible source inventory and round trip |
| First parallel work | A.1–A.2 front and tube, B.1–B.2 images, C.1 and C.3 configuration and crossing fixtures, D.1–D.2 measurement records | Local tests with independent references and planted defects |
| Second parallel work | A.3–A.4 volume and commit, B.3–B.4 plasma and topology, C.2 and C.4–C.5 source and movers, D.3–D.4 exposure and decisions | Complete branch, supported intervals, transfer ledger and detector tests |
| Release reviews | G1 can precede complete B and C. G2 uses their physical results. G3 and G4 need separate scope decisions. | Required receipts, unresolved rows, runtime and a signed release decision |

Each case receipt must include identity, source changes, input digests, build and environment, rank layout, random streams, elapsed seconds, memory, measured values, tolerances, artifact hashes, status and reason. Preserve rejected attempts. Recompute plotted points from the receipts in a clean environment.

**Questions for the panel.** Is the first passive branch a faithful intervention? Which downstream data can justify the required depth? Can the early front be identified with the existing viewing geometry? What independent source can bound the seed population and transition physics? Which actual detector products can support absolute comparisons? Approve, return for revision or defer each item separately in the worksheet. Record the reviewer, date, rationale and reviewed digest. Preserve v1 and issue a new version after material changes.
