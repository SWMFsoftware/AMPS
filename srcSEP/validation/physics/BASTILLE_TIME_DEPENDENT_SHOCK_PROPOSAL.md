# Bastille Day SEP transport with an evolving shock source

**Implementation proposal for independent review · 14 December 2026 · AMPS base `21ecfac2c7a3e09747a9c6d5af5d1038d2629e23`**

**Decision requested.** Build and verify a two-way match between the shock accelerator and the exterior field-line transport before fitting the Bastille Day proton yield. Reuse the AMPS moving front, moving magnetic line and Parker and focused movers. Keep the existing one-way injector for reproducible controls. Establish the prescribed-scattering baseline before running the two self-excited turbulence models.

**Current evidence.** The previous uniform-line pilot and the local sizing calculation in §2 are exploratory. An evolving Bastille Day front has yet to be reconstructed and run through the native particle driver. Event validation remains **SKIP**. A successful source implementation will support a controlled turbulence comparison even if the event inputs support only conditional intervals.

**Review revision.** The matched-edge spectra in §2.1 now agree with the independent review. The absorbing shock removes most particles launched close to it in the local diffusion calculation (§2.2). P3 and its single yield calibration are **conditional on the new matched calculation** (§5.5) and its position-independence tests (§8.1). The $10^8$ m scale describes the strongly scattering region in a trial profile. It no longer sets a physical launch distance. The full event campaign includes particle and wave comparisons (§§8–9).

**Implementation evidence.** The shared code now has the absorbing finite-age accelerator and the full-domain planar solver with finite-volume transport, shock compression and a downstream volume. The solver also supports decomposition across a face of the same planar grid. The [development record](BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md) lists the checks and remaining native integration. The [event preparation tool](../../test/event_2000_07_14/prepare_event.py) audits archive coverage and timing. The corrected Parker and focused campaigns, yield fit and coupled A/B event runs remain SKIP.

## 1. What needs explaining

The [28-hour precursor calculation](BASTILLE_PARKER_PILOT.md) prescribes a phase density at a planar shock, turns it on at 10:54 UTC on 14 July 2000 and holds it fixed. The [three-channel fit](run_bastille_parker.py#L320) gives $q=5.10884$ near 0.4834 MeV. The [boundary operator](run_bastille_parker.py#L120) advances $f/f_s$ with boundary value one. The [high-energy extension](compare_bastille_parker_radiation.py#L176) restores the same power law through 3 GeV. The net diffusive current can change, even though the boundary value stays fixed. A spacecraft approaching that boundary sees a monotonically increasing step response. Increasing resolution cannot generate a late decline.

Two retrospective GOES-8 hourly means illustrate the problem. These are the last complete hour with matching ACE/SIS coverage and the last complete upstream UTC hour, with 12 five-minute EPS records in each. Quantities are integral proton flux in pfu (particles cm⁻² s⁻¹ sr⁻¹). The original `source-audit/audit.json` and `source-audit/source_audit.py` in the [pinned supplement](#10-reproduce-the-local-sizing-and-review-inputs) give both hour choices, $J_{\rm ref}$, $q$ and $r_{\rm end}=q/(q-3)=2.423$ for the exploratory softening exercise.

| Channel | 14 July 16–17 UTC, observed / pilot | 15 July 13–14 UTC, observed / pilot |
|---|---:|---:|
| >10 MeV | 5,552.5 / 22.66 | 21,216.7 / 51.51 |
| >100 MeV | 368.0 / 6.96 | 71.7 / 10.36 |
| Ratio of the two means, >100 divided by >10 | 0.0663 / 0.307 | 0.00338 / 0.201 |

The [NOAA EPS archive](https://www.ncei.noaa.gov/data/goes-space-environment-monitor/access/avg/2000/07/goes08/csv/g08_eps_5m_20000701_20000731.csv) already reads 8.18 pfu above 100 MeV at 10:45–10:50 UTC, before the model clock begins. The [LASCO halo catalogue](https://cdaw.gsfc.nasa.gov/CME_list/halo/halo.html) records first appearance at 10:54:07 and only three height measurements. First appearance cannot define first acceleration. A simultaneous change in source strength, spectral shape, access to the shock and subsequent particle cooling is plausible. The observed decline alone cannot separate them.

There is also a quantitative reason to replace the fixed low-energy pivot. Under the old intensity conversion $J_{\rm ref}=367.46$ pfu/MeV at $T_{\rm ref}=0.4834$ MeV. For test-particle compression $1<r\le4$, the hardest power law has $q=4$, hence $J(T)\le J_{\rm ref} p_{\rm ref}^2/p^2$. The old passive half-line problem with zero initial event content cannot exceed that boundary envelope. With $M=m_pc^2$ in MeV, even integrating to infinity gives

$$
J(>T)\le J_{\rm ref}\,\frac{T_{\rm ref}(T_{\rm ref}+2M)}{2M}\ln(1+2M/T).
$$

At 10 MeV this is **931 pfu**, far below the recorded peak of 24,000. This conditional bound applies to the old normalization and passive geometry only. The [HSTOF cross-figure scale discrepancy](BASTILLE_PARKER_PILOT.md#hstof-pulse-height-reconstruction) must be resolved before using that calibration for absolute efficiency. A single fitted amplitude cannot remedy the different temporal trends.

## 2. A local calculation with the existing AMPS shock

I ran [bastille_shock_source_sizing.cpp](bastille_shock_source_sizing.cpp) against freshly built AMPS libraries. This diagnostic varies the normal speed at **one fixed upstream state**. It calls the production MHD jump, compression spectrum and Bohm diffusion routines. There is no fitted trajectory, event score or simulated observation here.

The near-exposure records supply $n_p=3.77$ cm⁻³, $|\mathbf B|=9.862$ nT, field direction along the mean GSE vector $(8.696,2.989,-3.672)$ nT and a radial wind of 582.5 km/s. The local normal is the unit vector along $(-0.93,0.26,0.26)$ in GSE. I assumed a proton-electron gas, $T_e=T_p=200,000$ K, $\gamma=5/3$, isotropic Bohm diffusion on both sides and no accelerator losses in the age column. These temperatures and the speed sweep are hypotheses. This is a local plane calculation with the pilot's velocity convention. The event reconstruction must put spacecraft and model velocities in a common inertial frame.

| $V_n$ (km/s) | $u_1$ (km/s) | Fast Mach | Density compression | $q$ | 0.1 → 100 MeV time (h) | $\kappa_{1n}(100)/u_1$ (AU) | Escape energy at $10^8$ m / 0.01 AU (MeV) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 900 | 358 | 2.97 | 3.07 | 4.45 | 78.93 | 0.1200 | 0.530 / 7.96 |
| 1,150 | 608 | 5.04 | 3.65 | 4.13 | 27.09 | 0.0707 | 0.900 / 13.56 |
| 1,600 | 1,058 | 8.78 | 3.88 | 4.04 | 9.00 | 0.0406 | 1.567 / 23.71 |

At 1,150 km/s the local momentum e-folding time at 100 MeV is **51.62 h**. Integrating from 0.1 MeV gives **27.09 h**. Multiplying both diffusion coefficients by three gives **81.26 h** for the same energy interval. Escape can stop the process well before then. None of these local times is a Sun-to-Earth acceleration time.

Two implications matter for review.

- With the upstream state fixed, deceleration softens the spectrum. Along a real trajectory the fast speed, obliquity, field and seed population change too. [Lepping et al., §4](https://epact2.gsfc.nasa.gov/don/01Lepping.pdf) report a fast Mach number of $6.5\pm1.0$ at Wind. Do not impose a linearly decreasing compression or infer a measured compression of 2.42 from the old fitted slope.
- The size of the accelerator changes the inferred cutoff by more than an order of magnitude. The high-energy particles seen at Earth may have been released much earlier. Retain previously released populations as the shock weakens. Derive the cutoff from the moving front and report its sensitivity to confinement.

The [SOHO instrument guide](https://umtof.space/pm/whatplot.html) and [product description](https://spase-metadata.org/NASA/NumericalData/SOHO/CELIAS/PM/CDF/PT30S) identify `Vth_p` as the **most probable** proton thermal speed. With the 92 km/s near-window median, $T_p=m_p V_{\rm th}^2/(2 k_B)=512,696$ K. The expanded sweep holds $T_e=200,000$ K fixed and changes only $T_p$. At 1,150 km/s this gives $M_f=4.638$, $r=3.540$, $q=4.181$ and 27.38 h to 100 MeV with $\xi_i=1$. Keep the original row for comparison. Neither a held SOHO record nor this assumed electron temperature identifies the coronal plasma.

### 2.1 Escaping spectrum at the same age edge

The [escape calculation](bastille_escape_sizing.py) reads $q=4.132446$ and the two escape energies from the original-temperature C++ rows. For this **shape comparison only**, set $p_{\rm age}=p_{\rm esc}$ for both laws. The third row specifies an illustrative escape energy, with no claim about where that condition occurs. Each median and threshold fraction is conditional on upstream release. The last two columns instead use the same unit seed throughput at $p_0$.

| $T_{\rm esc}$ (MeV) | Median, earlier law / free escape (MeV) | Released fraction above 10 MeV, earlier law / free escape | Free escape, upstream per seed | Downstream per seed |
|---:|---:|---:|---:|---:|
| 0.9003 | 0.191 / 0.565 | 0 / 0 | 0.17076 | 0.67002 |
| 13.558 | 0.282 / 8.492 | 0.567% / 33.62% | 0.03698 | 0.92906 |
| 1,000 | 0.335 / 553.24 | 6.56% / ≈100% | 0.003805 | 0.994415 |

The remaining steady throughput crosses the imposed momentum edge. For example, the first row leaves 0.15922. Charging that entire remainder to the escaping particles would change the median and violate the stated escape spectrum. It is **not** a count of particles stored in the accelerator. Section 5.4 defines the time-dependent inventory.

Two integrations give these values. One evolves the momentum flux in $y=\ln(p/p_0)$ and integrates $qGF\,dy$. The other integrates $4\pi p^2 u_1 G f_0\,dp/dT$ in kinetic energy with adaptive quadrature and $dp/dT=1/v$. Their five median estimates differ by at most $1.7\times10^{-6}$ MeV. The independent review reproduced the matched-edge results after correcting an integration limit of $40p_{\rm esc}$ to $p_{\rm esc}$. Extending the integration changes the population being compared. Low-energy particles are strongly suppressed when the escape energy is high. Conditional spectra alone cannot predict the temporal evolution at Earth.

At the 0.9003 MeV scale the boundary factor at 0.1 MeV is $1.24\times10^{-4}$. The upstream Bohm diffusion length there is about $1.11\times10^7$ m. With the pilot's interplanetary mean free path, the **parallel** diffusion length $\kappa_\parallel/u_1$ at the same energy is about 0.13 AU. Handing that full seed population to interplanetary transport can introduce an artificial early low-energy component.
## 2.2 How an absorbing shock changes the signal

The [local return calculation](bastille_return_sizing.py) isolates a boundary effect. Use the 1,150 km/s row, the GSE angle from §2 and the prescribed exterior mean free path from §6. Freeze coefficients for one pulse at 1 AU. Measure distance $z>0$ along the field into the upstream. A normal launch offset $L_{\rm inj}$ gives $d=L_{\rm inj}/c_n$, where $c_n=|\hat b_1\cdot\hat n|=0.83467$. The shock closes at $u_1/c_n=729$ km/s. At fixed energy take $\kappa=v\lambda_\parallel/3$, $a=-u_1/c_n+2\kappa/{\rm AU}$ for a local radial area gradient, and $dz=a\,dt+\sqrt{2\kappa}\,dW$. Also report gradients 0 and $3/{\rm AU}$, the latter including the proposed radial derivative of $\kappa$. These are constant-coefficient estimates.

With absorption at zero, subtract the reflected Gaussian times $\exp(-ad/\kappa)$ from the free Gaussian. Integrating over positive $z$ gives survival $S_{\rm abs}$. At the **same point** $z$ the ratio of killed to unbounded pulse densities is different. With $\sigma=\sqrt{2\kappa t}$ and $\Phi_N$ the standard normal CDF,

$$
S_{\rm abs}=\Phi_N((d+at)/\sigma)-e^{-ad/\kappa}\Phi_N((-d+at)/\sigma),
\qquad
\frac{n_{\rm abs}(z,t)}{n_{\rm free}(z,t)}=1-\exp[-dz/(\kappa t)] .
$$

| Kinetic energy (MeV) | $\kappa/(u_1/c_n)$ (AU) | Survival at 1 h | Survival at 6 h | Point density ratio at 1 h |
|---:|---:|---:|---:|---:|
| 0.1 | 0.106 | 0.779% | 0.195% | 0.942% |
| 0.4834 | 0.303 | 0.569% | 0.204% | 0.331% |
| 1 | 0.492 | 0.485% | 0.197% | 0.204% |
| 10 | 2.270 | 0.294% | 0.168% | 0.044% |
| 100 | 9.926 | 0.201% | 0.156% | 0.010% |

Use $L_{\rm inj}=10^8$ m for this diagnostic only and $z=0.022$ AU as an illustrative **along-line** distance. For 0.4834 MeV, changing only $L_{\rm inj}$ from $5\times10^7$ to $2\times10^8$ m changes the 1 h point ratio from 0.166% to 0.660%. Even starting at $d=z$ leaves 15.7% surviving at 1 h and 8.6% at 3 h. The large attenuation is enough to disqualify the old prescription for yield fitting. The factor of four is a local small-offset effect. Neither an event-wide $1/R$ trend nor a 100–500-fold yield correction follows from this calculation. At these offsets $d\ll\lambda_\parallel$. A diffusive first passage at that scale also needs a kinetic check.

At fixed coefficients survival tends to zero for $a\le0$ and to $1-\exp(-ad/\kappa)$ otherwise. An observer can sample particles before they return. A continuous moving source, changing fields, finite propagation speed, cooling and detector exposure all affect that signal. Report the returned weight and the observer response separately.

The steady nominal row in §2.1 costs $0.09614+0.18215+0.15922\times0.90028=0.4216$ MeV per seed including throughput at the imposed edge. With $m_pu_1^2/2=1.932$ keV per swept proton, the 1% screen would limit $\eta_{\rm seed}$ to $4.58\times10^{-5}$ in that slice. This illustrates why fitting away deletion is dangerous. Recompute the screen from the time-dependent ledger for P3.


## 3. Production reuse and gaps

| Existing entry point | Reuse | Required work |
|---|---|---|
| [Shared front provider](../../../src/models/sep_corona_swcme/shock_front/provider.h) and [schema contracts](../../../src/models/sep_corona_swcme/shock_front/README.md) | Front position, velocity, local fast-mode classification, oblique Rankine–Hugoniot jump and immediate downstream state | Prepare a dated Bastille deck. Qualify a finite front over the open coronal and Parker background if the spherical control fails timing. |
| [Reduced adapter](../../adapters/reduced_shock_background_adapter.h#L68) and [material geometry](../../util/sep_reduced_geometry.h) | Explicit-time field, flow, line motion, normal, compression, both magnetic fields, supported intersections | Expose a continuous history of the same connected patch and bracket changes of support. |
| [Tube source](../../util/sep_reduced_source.cpp#L13), [native injector](../../reduced_shock_particles.cpp#L148), [shared DSA spectrum](../../../src/models/sep_coronal_cme/src/particle_source.cpp#L56) | Physical protons per second, stratified birth time, first-passage placement, keyed momentum and angular draws, particle identity and ledgers | Keep the old sampler for controls. Add a signed interface ledger and a separate return path to the resolved shock layer. |
| [Common parallel diffusion](../../../src/models/sep_common/parallel_diffusion/parallel_diffusion.cpp#L491) | Relativistic mean-field Bohm coefficients using each side's own field | Add explicit normal projection and separate accelerator and propagation settings. |
| [Parker adapter](../../parker_mover.cpp#L114), [Parker core](../../util/sep_parker_core.cpp), [return boundary](../../reduced_shock_boundary.cpp#L323) | Tube area drift, adiabatic momentum evolution, keyed diffusion and first return to a moving shock | Reuse first passage to transfer ownership at the inner interface. The current terminal shock policy remains a deletion control. |
| [2013 event harness](../../test/event_2013_04_11/README.md) and [CME01](../../test/cme_shock_evolution/README.md) | Raw manifests, event preparation, production configuration, observer reports and offline replay | Reuse the machinery with July 2000 inputs and independent geometrical constraints. Leave the historical fixtures unchanged. |

The legacy [analytic radial model](../../shock_analytical_model.cpp#L44) reaches compression one at 0.2067 AU. The [legacy field-line source](../../field_line.cpp#L640) has its own compression cap. Neither is the reduced source above. Preserve both for compatibility. Use **one** authority for the event, with no second analytic injector, resolved shock-compression gain, inner-boundary SEP population or direct shock-wave injection.

## 4. Reconstruct the event before generating particles

### 4.1 Clock, geometry and data admission

Use elapsed SI seconds from 14 July 2000 10:03 UTC as the proposed reporting clock (flare onset). Prepare through 15 July 15:00 UTC, a 28 h 57 min span. Keep absolute UTC in every product. The reporting origin gives no permission to inject particles or extrapolate a front. Start the dynamics only at the first supported epoch. Bracket earlier formation with separate, dated coronal scenarios if necessary. Leave earlier observations unmatched where no defensible initial population or shock history exists.

1. Assemble a checksummed event directory under `/data/vtenishe/sep_validation_data/bastille_day` with a versioned supplement for missing products. Preserve the existing manifest. Record raw selectors, time standards, release versions, coordinate/velocity transforms, quality flags, gaps and the derivation code.
2. Obtain independently identified shock or wave-front heights, projection uncertainties and formation times from imaging and radio evidence. Treat LASCO CME leading-edge heights as proxies with a stated shock standoff model. A catalogue plane-of-sky speed is insufficient to identify the connected shock speed. Use L1 magnetic/plasma ramps and positions to constrain arrival, with the [ACE–SOHO 61–107 s ordering](BASTILLE_20000715_OBSERVATIONAL_VALIDATION_PROPOSAL.md) and Wind's 14:34:50 UTC ramp. Transform the Wind plasma-frame normal speed using the same upstream velocity. Keep the terrestrial 14:37 UTC sudden commencement as a GOES proxy.
3. Prepare the event's potential-field source-surface (PFSS) harmonics and rotation, open-field geometry, plasma composition, wind, density, pressure, proton and electron temperatures. Use the 2013 convention of a 2.5 solar-radius source surface as a **proposed sensitivity baseline**. Verify the selected line is open. Do not use the 2013 magnetogram or the positive-test dipole. Resolve SOHO repeated values, ACE plasma gaps and Wind electron time-order problems before selecting a plasma lineage.
4. Transform spacecraft locations and front constraints into heliocentric inertial coordinates. Trace the core field through Earth at a declared anchor epoch and advect the material line. At each sample record spacecraft-to-line separation, tangent, nominal radius and projected arc length. One material line does not follow Earth throughout a day. Repeat with anchors at the first supported epoch, mid-run and near arrival. Treat radial observer samples as conditional proxies whenever the spacecraft cannot be assigned to the same tube within an independently established transverse coherence length.

### 4.2 Geometry choice and fallback

Use the existing v1.3 heliocentric sphere with monotone piecewise cubic (PCHIP) radius history as the first wiring and sensitivity case. Its radial normal cannot be replaced by the Wind normal while retaining that sphere. Check the predicted crossings at the spacecraft's actual positions and the observed normal cone before admitting any geometry. The ACE–SOHO lag restricts one component only. Require joint timing and local-normal consistency with stated measurement errors. A failed check leaves that geometry diagnostic.

For the preferred finite front use the existing self-similar expanding (SSE) cap equations. The [current schema](../../../src/models/sep_corona_swcme/shock_front/configuration.cpp#L342) couples v1.3 open tubes and PCHIP to a sphere. First check whether the existing finite-cap history and ambient domain already cover the requested interval. Where they do not, add a new versioned profile combining the existing cap evaluator, PCHIP apex history and open-tube ambient. Extend cache, interpolation, front-foot, endpoint, fingerprint, checkpoint and material-domain checks together. Fit width, axis and history using **only** front evidence. Keep the family of admissible histories. If no member fits, require independent MHD or non-self-similar front evidence. Do not choose geometry using proton residuals.

Record the connected root at every source substep. Require a supported leading, transverse intersection and the same continuous branch on the release surface. Exclude spurious rear roots. Distinguish genuinely subfast intervals (zero births) from solver failure or missing support. Tangencies, unresolved multiple barriers or topology changes with surviving particles require a certified split or explicit refusal. Existing source activation and occupied-boundary restrictions must be exercised in a dry run.

## 5. Source and accelerator design

### 5.1 Strength and particle measure

At every birth epoch evaluate the front and the upstream plasma from the same immutable interval. Orient $\hat n$ into the upstream plasma. Use the positive inflows in the **shock-normal frame**

$$
u_i=V_n-\mathbf U_i\cdot\hat n,\qquad
r=\rho_2/\rho_1=u_1/u_2,\qquad
q=3r/(r-1).
$$

Use the mass compression from the accepted fast jump and audit the speed ratio independently. Require $u_1>u_2>0$. The along-line intersection speed $u_1/|\hat b_1\cdot\hat n|$ is a different quantity. Do not use it in the normal acceleration time. The primary spectrum assumes test particles with negligible scattering-centre drift. Report $v_A/u_1$ and treat drift as a separate sensitivity before drawing conclusions about acceleration.

For the conserved flux $\Phi$ in webers, the shock patch has area $\Phi/|\mathbf B_1\cdot\hat n|$. Its processed ambient proton rate is

$$
\dot N_{\rm sw}=n_{p1}u_1\,\Phi/|\mathbf B_1\cdot\hat n|.
$$

This already evolves with the shock. A decline in density alone need not decrease the total source on a flux tube because the intercepted area can increase. Never substitute electron density, the full spherical area or a magnetic compression ratio.

Define $T(p)=\sqrt{p^2c^2+m_p^2c^4}-m_pc^2$, $v=dT/dp$ and $p_0=p(0.10\ {\rm MeV})$ in the local plasma frame. Use rationalized kinetic energy at low momentum. The seed threshold represents the entrance to an unresolved accelerator. Use the shock-frame normal flows for the DSA rates. This mixed-frame diffusion approximation requires small flow speeds compared with particle speed.

**Separate input and output.** Let $A_{\rm sh}=\Phi/|\mathbf B_1\cdot\hat n|$ and inject $S(t)=\eta_{\rm seed}\dot N_{\rm sw}$ protons/s at $p_0$ into the accelerator. Use $\eta_{\rm seed}=10^{-6}$ as an exploratory scale. In the matched case the shock supplies seeds once. Compute outward and inward transfers from the two transport solutions in §5.5. A particle can cross the interface more than once. Keep `releaseFraction` and `NetProtonRate` unchanged for the existing net source. Factor out the common swept-proton rate, give the new seed efficiency its own typed configuration and send only the corresponding transport transfers to the mover. Multiplying the released population again by the instantaneous shock throughput would count injection twice. The legacy unsupported `gross-emission` mode stays disabled.

In the steady, planar test-particle limit the shock distribution has phase-density index $q$ well below the escape scale. An isotropic number spectrum includes $4\pi p^2$ per unit momentum. The [DSA review](https://doi.org/10.1088/0034-4885/46/8/002) and the [PATH model](https://doi.org/10.1088/0004-637X/693/1/894) motivate the compression and acceleration laws. The flux that actually reaches a finite boundary needs an additional transport calculation.

### 5.2 Acceleration, escape and rollover

Use the [shared maximum-energy contract](../../../src/models/sep_coronal_cme/model.md#105-maximum-energy) and the two instantaneous jump limits. The normal tensor projection for the accelerator is

$$
\kappa_{in}=\kappa_{i\parallel}\cos^2\theta_i+
             \kappa_{i\perp}\sin^2\theta_i,\quad
\kappa_{i\parallel}=\xi_i\,p v/(3e|\mathbf B_i|),\quad
\cos\theta_i=\hat b_i\cdot\hat n .
$$

Use the existing mean-field Bohm evaluator separately on sides 1 and 2. Propose $\xi_1=\xi_2=1$ and $\kappa_\perp/\kappa_\parallel=1$ as a strong-scattering sizing case, then $\xi_i=3$ together and a projection ratio of 0.1 separately. These choices are uncertain accelerator inputs. The tensor represents unresolved shock cycling only. It adds no perpendicular motion to the field-line mover. Refuse absent or zero normal diffusion, unsupported obliquity, magnetic nulls and invalid downstream jumps. Do not use the interplanetary mean free path or one upstream value on both sides.

The local e-folding time and energy gain are

$$
\tau_{\ln p}=\frac{3}{u_1-u_2}
\left(\frac{\kappa_{1n}}{u_1}+\frac{\kappa_{2n}}{u_2}\right),\qquad
\frac{dp}{dt}=\frac{p}{\tau_{\ln p}},\qquad
\frac{dT}{dt}=\frac{pv}{\tau_{\ln p}}.
$$

Integrate along the **connected front history**. For fixed $\xi_i$ and projection ratios, $\kappa_{in}=a_i(t)pv$ makes the energy gain independent of $p$ at a given time. Integrate $(u_1-u_2)/[3(a_1/u_1+a_2/u_2)]$ in joules per second. Integrating the evolving rate avoids replacing the entire prior trajectory by today's shock. This is a reduced model of the connected accelerator. It assumes neighbouring patches share history while the root slides across the front. Repeat with independently traced fixed front directions to bound that assumption.

For the absorbing benchmark define the normal confinement scale $L_{\rm esc}$ by

$$
\kappa_{1n}(p_{\rm esc},t)/u_1(t)=L_{\rm esc}(t).
$$

For the proposed Bohm law, $H=u_1 L_{\rm esc}/a_1=p_{\rm esc}v_{\rm esc}$ in joules gives $T_{\rm esc}=(H-2M+\sqrt{H^2+4M^2})/2$ with $M=m_pc^2$ in joules. The sizing code uses a cancellation-safe evaluation. Require a monotone root or an explicit unsupported status for future laws.

### 5.3 Absorbing free-escape benchmark

Choose $x$ along the flow in the shock frame, so the shock is at 0, upstream at $x<0$ and the absorbing surface at $-L$. The spatial normal in §5.1 points toward decreasing $x$. Use $L=L_{\rm esc}=10^8$ m in the normal direction for the nominal **absorbing benchmark** only. In a locally steady planar patch with spatially uniform $u_1,\kappa_{1n}$, solve $u_1 f_x=\kappa_{1n} f_{xx}$ with $f(-L,p)=0$ and $f(0,p)=f_0(p)$. Define

$$
X=\frac{u_1L}{\kappa_{1n}}=\frac{H}{pv},\qquad
G=\frac{1}{\exp(X)-1},\qquad
\frac{f(x,p)}{f_0(p)}=\frac{\exp[u_1(x+L)/\kappa_{1n}]-1}{\exp X-1}.
$$

The outward current is the magnitude of the negative $x$ flux. At the boundary $\kappa_{1n}f_x(-L)=u_1G f_0$. The shock jump with a spatially homogeneous downstream gives

$$
-\frac{d\ln f_0}{d\ln p}=q(1+G),\qquad
f_0(p)=f_0(p_0)\exp\left[-q y-q\int_0^yG(y')\,dy'\right],
\qquad y=\ln(p/p_0).
$$

The corresponding upstream and downstream rates are $4\pi A_{\rm sh}p^2 f_0 u_1 G$ and $4\pi A_{\rm sh}p^2 f_0 u_2$ per unit $p$. See Ohira, Murase & Yamazaki (2010), *Escape-limited Model of Cosmic-ray Acceleration Revisited*, [Eqs. (4)–(8), especially (6)–(8)](https://arxiv.org/pdf/0910.3449#page=3) ([publisher](https://www.aanda.org/articles/aa/pdf/2010/05/aa13495-09.pdf#page=3)). Their Eq. (8) gives the signed current $-u_1 f_0 G$ with this orientation. $G$ multiplies a flux and may exceed one. It is not a probability. For $X\gg1$ it suppresses leakage exponentially. For $X\lesssim1$ the escape current grows relative to $u_1 f_0$ while the shock spectrum steepens. Thus $X=1$ defines a **scale**, not an independent absorbing edge in momentum. The reduced benchmark keeps only the finite-age characteristic as a hard upper edge. Do not also apply the earlier exponential or truncate again at $p_{\rm esc}$.

Equivalently, the steady flux across momentum is $F=(4\pi/3)A_{\rm sh}(u_1-u_2)p^3f_0$, with $F(0)=S$ in the $y$ coordinate. Hence

$$
F/S=\exp[-(q-3)y-q\int_0^yG\,dy'],\quad
\frac{d\dot N_{\rm esc}}{dy}=qG F,\qquad
\frac{d\dot N_{\rm down}}{dy}=(q-3)F.
$$

In a steady slice $F(y_{\max})+\int_0^{y_{\max}}(qG+q-3)F\,dy=S$. In the limit $L\to\infty$ the upstream flux tends to zero at fixed momentum. The usual $p^{2-q}$ **number** shape is recovered on the downstream side. Using it directly for the upstream escape rate was the error in the earlier design.

**Limits of this approximation.** The ratio $\tau_{\ln p}/(\kappa_{1n}/u_1^2)>3$ follows from §5.2. It does not guarantee stationarity immediately after switch-on, at a newly populated momentum, or across a rapid change of connection. At each momentum record elapsed time since first population, $\kappa_{1n}/u_1^2$, $L/u_1$, $L^2/\kappa_{1n}$, front variation times, both diffusion lengths relative to curvature and $\tau_{\ln p}|\nabla\cdot\mathbf U|/3$. In a planar transient control directly evolve the spatial transport equation on both sides with the momentum jump, common seed history and moving escape boundary. Test both an age-limited pulse and falling confinement. Require the band-integrated upstream flux and cumulative escaped energy to agree within 5% of their respective resolved reference peak and total on the comparison interval, including numerical uncertainty. If the test misses, retain the reduced run as a sensitivity only and use the transient solver for those histories. Do not assert that every birth sees the steady profile. See the [time-dependent escape study](https://doi.org/10.3847/1538-4357/ad93b2).

For a spatially varying coefficient at constant upstream speed and a genuinely absorbing boundary, replace $X$ by $\int_{-L}^0u_1/\kappa_{1n}(x,p)\,dx$ in the current, shock steepening and root $X=1$. A transmitting interface with nonzero exterior density changes that boundary condition. Its current must come from §5.5.

### 5.4 Reduced accelerator history and budget for the absorbing benchmark

For the one-way benchmark only use a reduced time-dependent momentum-space population per connected tube. This is an explicit modeling assumption to test against the transient controls. For $n(y,t)$ protons per unit $y$ still accelerating and $F=n/\tau_{\ln p}$ protons/s crossing momentum, evolve

$$
\partial_t n+\partial_y F=-qG F-(q-3)F,\qquad F(0,t)=S(t).
$$

The residence time in §5.2 is a baseline approximation for the finite boundary. In the constant-state limit the steady solution is exactly §5.3. In a varying shock the characteristics sample the previous $q,G,\tau_{\ln p}$, so a new shock slope cannot instantaneously replace the entire old population. Never multiply this time-dependent $F$ by a second steady steepening factor.

1. Start from an empty accelerator on the first supported connected fast patch. Integrate $d\ln p_{\rm age}/dt=1/\tau_{\ln p}$ from $p_0$ at that epoch. The initial age is zero. Bracket independent prehistory if the actual formation predates coverage. The leading characteristic carries no particles relative to its moving edge. A nonzero instantaneous flux through a fixed diagnostic momentum cut is a different quantity.
2. Advance the number conservatively on a log-momentum grid using positive characteristic remapping or a conservative flux method. Integrate both competing removal rates over each accepted interval. For frozen coefficients along a characteristic use survival $\exp[-(qG+q-3)\Delta t/\tau_{\ln p}]$ and partition the removed weight in the ratio $qG:(q-3)$. Integrate the injected time strata and energies at removal. Extend the grid through $p_{\rm age}$ or account explicitly for a numerical outflow and refuse an unbounded tail. A fall of $T_{\rm esc}$ increases the loss rate of already accelerated particles. It never deletes them silently.
3. On physical cessation or disconnection stop new seed input. Account for every remaining particle and joule in an explicit unresolved inventory until a terminal prescription is justified. Never automatically release it all or count it as downstream. Refuse a quantitative score if this affects a scored window. A failed jump solve or missing history is an error or missing input, never a zero-source interval.
4. Store the retained number $N_a=\int n\,dy$, energy $K_a=\int Tn\,dy$, and both per-side loss spectra. Compute seed energy $E_s=\int T_0 S\,dt$ with $T_0=0.1$ MeV, and acceleration work $W_a=\iint pvF\,dy\,dt$. Use joules internally. For a complete interval with no unresolved or numerical exit require

$$
N_s=\Delta N_a+N_{\rm esc}+N_{\rm down},\qquad
E_s+W_a=\Delta K_a+E_{\rm esc}+E_{\rm down}.
$$

Include any explicitly retained terminal inventory or grid outflow on the right. Match $N_{\rm esc},E_{\rm esc}$ to the transport source in expectation, then reconcile the actual weighted Monte Carlo draws separately. The downstream flux is a sink in this model. No downstream spatial population is claimed.

5. Apply the proposed 1% test-particle screen to **all** $E_s+W_a$ over each physical source interval and cumulatively relative to $\int \rho_1u_1^3 A_{\rm sh}/2\,dt$. Including seed energy is conservative. Use the ledger identity to check that stored energy changes and downstream loss were included once. Do not add all previously retained energy again. Fail a nonzero input with zero available power. Refuse excessive efficiency, without rescaling. The comparison-only leakage controls below have no independently closed accelerator. Report their released-power lower bound separately and do not use them for an energy-qualified claim.

### 5.5 Matched shock layer and exterior required for P3

**Separate three distances.** Use $L_c$ for the physical scale of the strongly scattering precursor, $D$ for a movable numerical interface, and $L_{\rm inj}$ only for the old one-way launch diagnostic. All three are positive distances along the upstream normal. Project them onto the actual field-line roots for the event. The nominal $L_c=10^8$ m and the $5\times10^7$, $2\times10^8$ m and $0.01R_{\rm curvature}$ alternatives describe hypotheses about scattering. They provide no evidence for a physical point of release. A $0.3R_{\rm sh}$ launch would already place a 1 AU observer inside that offset when a spherical shock passes 0.769 AU.

**First matched profile.** Let $\ell=-x$ in the local upstream plane. Prescribe the strong-scattering normal coefficient $\kappa_B$ from §5.2 for $0\le\ell\le L_c$. At $\ell\ge2L_c$ match the line-only exterior coefficient $\kappa_e=c_n^2\kappa_\parallel$ on the normal. Between them use

$$
w=(\ell-L_c)/L_c,\qquad
\kappa_n=\kappa_B\left(\kappa_e/\kappa_B\right)^{w^2(3-2w)}.
$$

This positive smooth interpolation is a proposed sensitivity model. Vary the transition thickness from $L_c/2$ to $2L_c$, hold the physical profile fixed when changing $D$, and include its derivatives in any particle approximation. Distinguish the local projected accelerator tensor from actual transport between field lines. No marker changes field line. Report $\int_0^{L_c}u_1/\kappa_n\,d\ell$ and its unity crossing as confinement diagnostics only. Do not impose $f=0$ at $L_c$ or $D$, multiply the matched solution by $G$, or impose a second age cutoff. The transient solution sets the populated momenta.

**Use the planar problem as a benchmark.** On a common shock-frame mesh extending upstream and downstream, solve the time-dependent version of the transport equation in the cited Eq. (4),

$$
\partial_t f+u\partial_x f=\partial_x(\kappa_n\partial_x f)
+\tfrac13(\partial_x u)p\partial_p f+Q_s,\qquad
Q_s=\frac{S(t)\delta(x)\delta(p-p_0)}{4\pi A_{\rm sh}p_0^2}.
$$

Use the measured jump or controlled $u_1,u_2$, side-2 diffusion from §5.2, an initially empty event population and no incoming event particles at remote boundaries. Resolve the jump weakly with continuous $f$ and $[\kappa_n f_x]_{1}^{2}+(u_2-u_1)p\,\partial_p f_0/3+\int Q_s\,dx=0$. Use the comoving smooth-flow term away from the jump when extending to the event. Require independent upstream and downstream domain-extension tests on losses and detector responses. Count downstream loss at the remote outflow, keep particles still downstream in inventory, and allow diffusion back upstream. A return is neither a terminal removal nor another seed. The compression term supplies shock work once. Do not also charge the §5.4 momentum gain or downstream sink.

For a steady, uniform upstream segment with $f(-D)=f_D$ and constant $u_1$, the signed outward current is $u_1(f_0-e^{X_D} f_D)/(e^{X_D}-1)$, where $X_D=\int_0^D u_1/\kappa_n\,d\ell$. This follows by integrating $u_1 f-\kappa_n f_x$ once. Test both signs and zero current. Setting $f_D=0$ recovers §5.3. A finite density there can cancel or reverse the flux. Never sample a negative net current as a positive birth rate.

**Use tube geometry for the event layer.** Solve the smooth equation in §6 on both sides with the same $A(s,t)$, $\nabla\cdot\mathbf U$, arclength map and boundary motion as the Parker exterior. Store finite-volume particle number with the tube volume and include area and swept-volume changes in face currents. Keep the normal shock compression and its work at the jump. In the radial example the nominal handoff reaches $4.1\times10^8$ m, giving $\Delta\ln A=0.423$ at $2.5\,R_\odot$. Add an independent transient spherical/tube reference and test omitted area drift and smooth cooling. Before allowing a planar surrogate require the geometry and diffusion-to-focusing ratios ≤0.05 and pass the direct 2% transport comparison defined in the [Sun-to-1 AU proposal](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md#near-sun-geometry-and-planar-admission). Log these diagnostics throughout the supported source history.

**Connect to native transport.** Establish the monolithic tube reference before qualifying the particle–grid overlap. Start the overlap beyond the transition at $D=\ell_{\rm end}+\{5\times10^7,10^8,2\times10^8\}$ m, where $\ell_{\rm end}$ is the actual transition end. At each location match the distribution and integrated flux relative to the moving interface. For a normal surface at $x_I=-D(t)$ the positive upstream flux per unit momentum is $4\pi A_I p^2[\kappa_n f_x-(u-\dot x_I)f]$. Convert between interface-normal area and tube cross section with the same magnetic flux and local projection. Include swept volume, changing area and interface velocity, including $\dot D$. Test oblique motion. Never compare a current per unit normal area directly with one per unit tube area.

Use one authoritative owner for each volume and interval. In the first hybrid implementation use adjacent finite-volume cells with conservative paired transfers or a resolved overlap with separated first-passage surfaces. For the latter, hand a marker to the exterior on first outward arrival at $D+h$ and back to the layer on first inward arrival at $D-h$, with $h>0$ and $D-h>\ell_{\rm end}$. Both solvers must implement the same physical coefficients throughout the overlap. Return weight, momentum, direction where applicable, identity and event time to the inner solve. Advance the remaining substep there. Carry any subsequent outward crossing as a transfer of existing weight. Sum disjoint owner contributions to the observable and include the intervening inventory when comparing currents on different surfaces. For focused transport match the two directional crossing distributions to a kinetic layer or a verified angular reconstruction. An isotropic flux alone is insufficient.

Use the matched solution to define the time-, momentum- and direction-dependent outward and inward transfers. There is no universal one-way release plane. Test sensitivity to splitting, overlap and angular treatment before reducing the layer to a tabulated boundary operator. Such an operator must retain history and respond to incoming particles. No prescribed replay of a one-way release history qualifies as P3.

**Downstream return check.** In the isotropic downstream, plane parallel, test-particle limit with $v>u_2$, the probability of return from a shock cycle is $[(v-u_2)/(v+u_2)]^2$ and the loss is approximately $4u_2/v$ for $u_2\ll v$ ([Jones 1994, Eq. (20)](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/EB7E75E9088FBDD199202758ED9628EC/S0252921100077812a.pdf/a-theoretical-review-of-diffusive-shock-acceleration1.pdf#page=3)). Use this as a kinetic limit check. A contact of a Brownian trajectory with an interface is not a completed cycle. Applying this probability on every contact makes the answer resolution dependent. The resolved downstream calculation already includes losses.

**Return diagnostics.** For deletion controls, publish the weighted fraction deleted by the shock versus elapsed age, including 1, 3 and 6 h, by release time, energy and radius. Record the denominator, censoring, other terminal causes, energy removed and first-return distribution. Separate survival from exposure-weighted channel intensity. A particle already deleted cannot contribute to later exposure bins. For all arms track resolved inward excursions from a fixed diagnostic plane $D$ to $D-h$, followed by recovery to $D+h$. Count an initial return only after an outward crossing of $D+h$. Start with $h=10^7$ m, repeat at half and quarter width with smaller root and time errors. For one-way controls use their launch plane for $D$. Record paths that hit the shock before arming separately. The excursion count depends on $h$. Use the stability of channel responses, the signed current and inventories for convergence.

For observers within the layer use the local resolved distribution and directional response. Reject double sampling in the overlap. Where the layer is unresolved, mask the affected exposure with its original denominator and report SKIP for a required comparison. Never move the boundary or shorten the exposure to recover calibration. The current [terminal deletion](../../reduced_shock_boundary.cpp#L280) and [unsupported pass option](../../util/sep_reduced_particle_options.h#L66) cannot implement this match.

### 5.6 Sampling, chronology and safe publication

For matched runs prepare the background, swept flux and seed quadrature once per material interval. Evolve the layer and exterior together, exchanging time-resolved fluxes and iterating or subcycling to convergence within the same candidate. A separately precomputed escape history cannot respond to returning particles. Advance the physical seed population only once across ranks. Stage the state with the source event, then publish after collective readiness. Failure must leave all particle lists, overlap ownership, counters, shock state, RNG positions and ledgers unchanged.

For the absorbing controls only, use the following sampler. Compute $\log G=-X-\log[-\mathrm{expm1}(-X)]$ and use scaled log weights for weak shocks. Account for underflow with a tail bound. Physical draws invert the cumulative integral of $J_y=qG F$ normalized by $\dot N_{\rm esc}=\int J_y\,dy$. Uniform proposals in $y$ over $[0,y_{\rm age}]$ use $w_j=(\Delta t/N)y_{\rm age}J_y(y_j,t_j)$. A zero integral produces no births. Do not feed a sampled rate through a second efficiency or allocate the missing weight to surviving bins. Record the effective number of samples and consider stratification over equal escaping-probability intervals when high-energy leakage is narrow.

Preserve separate keys for time, momentum and direction. Index transfers by crossing ordinal as well as particle identity. Preserve the minimum-speed escape check for the legacy net spectrum, the positive normal flux for focused transport and the corresponding Parker marginal where derived from a kinetic boundary. Refuse incompatible spectra. Retain the original no-cutoff source, its defaults and identity for old experiments. Include particles above the 3 GeV reporting endpoint that later cool into the observed range and those that fall below 0.1 MeV. Bound truncated number, energy and channel flux explicitly.

## 6. Transport and adiabatic work

Use the production `parker` mover with the smooth background in a moving, expanding flux tube. Prescribe scattering and disable particle-wave feedback for this campaign. In material coordinates the isotropic transport equation away from the front is

$$
\frac{D f}{Dt}=
\frac{1}{A}\partial_s(A\kappa_\parallel\partial_s f)
+\frac{1}{3}(\nabla\cdot\mathbf U)p\,\partial_p f,\qquad
A=\Phi/|\mathbf B|.
$$

$D/Dt$ follows the plasma, $s$ is instantaneous physical arc length and $p$ is plasma-frame momentum. The native forward particles represent $4\pi p^2 A f\,ds\,dp$. The [existing update](../../util/sep_parker_core.h) in the local line coordinate uses

$$
ds=(a_{\rm rel}+\partial_s\kappa_\parallel+\kappa_\parallel\partial_s\ln A)\,dt+
\sqrt{2\kappa_\parallel}\,dW,\qquad
p_b=p_a\exp\left[-\frac13\int_a^b\nabla\cdot\mathbf U\,dt\right].
$$

For a plasma-comoving line $a_{\rm rel}=0$. Mesh motion already carries convection. Use the physical Cartesian velocity-gradient trace from the same background even on a comoving line. The spherical radial check is $\nabla\cdot\mathbf U=2U_r/R+dU_r/dR$. For a purely advected parcel $p/\rho^{1/3}$ is conserved. At constant radial speed $p\propto R^{-2/3}$. Apply the momentum law to relativistic particles before converting back to kinetic energy. For example a purely advected 100 MeV proton carried from 0.5 to 1 AU loses about 59 MeV. A freely diffusing particle has its own residence history.

- Use `SEP::AccountAdiabaticCoolingFlag`, read back its effective value and record per-step physical divergence. Keep a separate cooling-off control through the existing configuration or an isolated diagnostic build. Verify that the transport coefficients, injection and field motion are unchanged.
- Account for partial lifetimes, material motion and support limits. Reuse the [Brownian bridge](../../reduced_shock_boundary.cpp#L323) at the moving ownership boundary. Advance to the first passage before changing owner and complete the residual interval exactly once. Terminate at the shock only in deletion controls. Re-evaluate $v$ and $\kappa$ after energy changes. Check physical exit times at both tube ends.
- Do not include a broadened shock velocity jump in $\nabla\cdot\mathbf U$. Only the inner shock solve or the stated control source supplies acceleration there. Do not add an extra Parker cooling step to the focused mover. Its pitch-dependent work has a separate [focused transport derivation](https://arxiv.org/abs/astro-ph/9408056).
- Use the historical $\lambda_\parallel=0.06892\,{\rm AU}\,(p/p_{\rm ref})^{1/3}$ at 1 AU, with $T_{\rm ref}=0.4834$ MeV, as the comparison anchor. Propose a radial factor $R/(1\,{\rm AU})$ in the expanding run and a constant-radial-factor control via the [existing coefficient options](../../test/event_2013_04_11/event.args). Carry its spatial derivative. This prescription does not derive scattering from observed wave power.

Parker diffusion can propagate an early signal faster than particles travel. Report mean free path relative to gradient and focusing lengths and $3|\kappa_\parallel\,\partial_s f|/(vf)$ by energy and time. Compare the same seed input and physical layer with `fte-dmumu` using $D_{\mu\mu}=v(1-\mu^2)/(2\lambda_\parallel)$ and its derivative. Check earliest possible travel times along the actual path. Use the focused calculation for prompt anisotropy and timing. Retain diffusion only where the focused comparison meets a declared accuracy budget. Do not turn a harmonic threshold alone into a physical verdict.

## 7. Implementation sequence and tests

### 7.1 Change list

| Order | Change | Deliverable and stop condition |
|---|---|---|
| 1 | Add `srcSEP/test/event_2000_07_14/` using the 2013 preparation pattern. Prepare input hashes, event settings, observer definitions and a geometry-only trace. | Review coverage, source history, shock arrival residuals, normal, patch, minimum escape speed and exposure masks before any production particle run. If event geometry is unavailable, continue controlled verification only. |
| 2 | Extend the shared front only as required. Build the §5.3–5.4 benchmarks, then the planar transient accelerator, downstream volume and matched upstream profile in §5.5. | Reproduce analytical limits, source-on, cessation, finite-age turnover and recovery. Price the layer mesh and subcycling separately. Block P3 and fitting until the coupled implementation agrees with the full-domain reference. |
| 3 | Bind the source and conservative two-way transfer through [reduced options](../../util/sep_reduced_particle_options.h), [CLI](../../util/sep_cli.cpp), existing `source: shock` input, [native injector](../../reduced_shock_particles.cpp), source lifecycle and [checkpoint owner](../../physics_checkpoint.cpp). | Proposal for an opt-in `finite-age-escape` mode. Require explicit seed efficiency, seed energy, diffusion multipliers and projection ratios, profile, interface, overlap, return and remote boundary settings, closure selection and error controls. Fingerprint every choice. Reject contradictory legacy controls and unknown units. |
| 4 | Integrate [native sampling](../../sampling.cpp), observer-time windows, cooling diagnostics and the energy/number audit. Add the prescribed Parker and focused comparisons with matched returns. Evaluate the fixed-profile split sweep before fitting. | Ensure any required outer extension, time sampling or native bridge correction is tested in production. Keep the old analytic and reduced-source regression outputs. |
| 5 | Complete the controlled matrix, then the conditional event campaign and readiness review. | Freeze the seed law, layer physics, coupling and observer settings before the turbulence experiments in §9. |

Checkpoint the event and root identities, onset and integration epochs, momentum mesh, spatial cells on both sides, retained population and energy, interface positions, crossing ordinals, pending transfers, overlap ownership, age characteristic, last active status, accumulated seed, acceleration, escape, downstream and unresolved ledgers and configuration digest. A resumed run must restore those fields or reproduce them by audited replay. Version the checkpoint and reject incompatible images.

Use the existing normal build with `./Config.pl -install -application=test/sep_reduced_front__field_line -spice-path=nospice -openmp=on` and `make -j8` in an isolated build checkout. Supply the HCI ephemerides offline. Reuse `--input`, `--reduced-shock-event`, `--reduced-shock-particles on`, `--shock-energy-sampling log-uniform`, `--particle-mover parker`, `--coefficient-source prescribed`, `--turbulence-source prescribed` and `--no-particle-coupling`. Do not add another parser. Confirm effective values at the actual birth and mover calls. `--shock-return-policy delete` and `--shock-source-normalization net-upstream-escape` apply only to compatible one-way controls. Add explicit seed-input and matched-return options for P3. These options and the proposed cutoff mode are unavailable today.

### 7.2 Proposed verification contract

Preserve `CME01`, `PARK01–07`, `SINT25N–32N`, `CRS11`, `PD02-BOHM`, the shared front tests and the 2013 regression. Add separately named cases in the normal registry and [orchestrator](../../../tools/sep_test_orchestrator.py), with the long event and MPI refinements in the weekly routine. These are proposed engineering tolerances to freeze before the new runs. An observational acceptance threshold is a separate decision.

| Check | Independent reference and proposed gate | Fault that must be detected |
|---|---|---|
| Front and clock | Analytic constant-speed sphere and displaced cap, known oblique plane crossings, material trajectory and analytic jump limits. Require front spatial residual ≤ declared root tolerance, timing error ≤ root tolerance divided by relative normal speed for transverse constant-speed tests, RH residual ≤ $10^{-8}$. | Radial speed used at the flank, incorrect velocity frame, duplicated root or wrong clock. |
| Normal rates | Integrate a prescribed smooth variable $n_p,u_1,\Phi,B_n$ history independently. Check pointwise rate and $r=u_1/u_2$ to $10^{-10}$ relative on regular fixtures. Replay the actual birth-time quadrature exactly before testing its ensemble mean. | Missing obliquity, $n_e$ used for $n_p$, area counted twice, magnetic compression substituted. |
| Steady upstream profile and flux | For $r=1.05,1.5,2,3,4$ and $X=0.01,0.1,1,10,100,1000$, compare the interior profile at quarter points, both boundary values, signed current, shock slope and upstream/downstream spectra with the analytical §5.3 solution. Use a distinct extended-precision reference. Require normalized profile error ≤ $10^{-9}$ and relative current error ≤ $10^{-8}$ for representable regular values. Compare log flux to $10^{-8}$ absolute in the suppressed tail. | Reversed normal, missing escape factor, missing shock steepening, replacing the escaped spectrum by the shock spectrum or treating $G$ as a probability. |
| Spectral law | Independently integrate $4\pi p^2 u_1 G f_0$ and its downstream counterpart in kinetic energy with the correct Jacobian. Check number, energy, thresholds and CDF on the same compression grid. Absolute CDF error ≤ $10^{-9}$, nonzero ordinary moments within $10^{-8}$ relative. Bound omitted tails to $10^{-12}$ of each full moment. | Incorrect $p^2$ measure, borrowed tail weight, refitting a per-arm amplitude, duplicate efficiency or disappearance of downstream energy. |
| Acceleration and escape | Constant-state energy ramp, pulse, changing fields and oblique tensors. Compare age characteristics with an independent adaptive ODE and root solve. Require $10^{-8}$ relative on regular constant fixtures and $10^{-4}$ on varying resolved histories. Verify loss partitions with an independently integrated characteristic and perform the spatial transient check in §5.3. | Local time substituted for accumulated age, upstream field reused downstream, age advanced per marker, loss at a moving edge counted twice, sudden disappearance of the retained inventory. |
| Cooling and motion | Check $p/\rho^{1/3}$ on advected parcels, uniform-divergence exponential, compression sign, moving versus fixed coordinates, birth and return fractions. Require relative error ≤ $10^{-11}$ for the constant step and ≤ $10^{-3}$ for refined variable flow. | Double convection or cooling, wrong sign, use of $T$ in place of $p$, full-step work for partial lifetimes. |
| Absorbing return control | At frozen coefficients compare first passage and pulse density to §2.2 for both drift signs and zero drift. For a point detector use the Green function, for finite cells integrate it over cell width. Compare against a separate finite-volume solution for varying sources. | Missed bridge hit, survival substituted for observer response, normal offset used as along-line distance. |
| Matched current and downstream volume | Use the finite-$f_D$ solution in §5.5 for positive, negative and zero currents. Normalize absolute current error by $u_1\max(f_0,f_D)$ and require ≤ $10^{-8}$ on nonempty regular fixtures. Verify the isotropic kinetic downstream return limit separately. | Deletion at contact, missing inflow, duplicated shock gain, wrong projected area or velocity at moving interface. |
| Coupled transport | Compare the split scheme with the unsplit transient reference for pulses, continuous seed supply, changing confinement, moving front and inertial observer on either side of the split. Require the §7.3 refinement budget and the §8.1 handoff gate. | Double count in overlap, a one-way source, stale return or failure to complete the remaining substep. |
| Sampling and transport | Test physical and log-uniform proposals with independent moments, time and energy marginals, return probability and band counts. | Biased weights, missed first passage or counting one transfer twice. |
| Transaction and restart | One and four ranks, strict warnings, ASan/UBSan, repartition, restart before/after both outward and inward transfers and refusal on one rank. Require identical keyed event ownership, no duplicate or lost births, matching state digests for deterministic paths and no writes after refusal. | Replayed source window, reset age, leaked candidate or stale observer state. |

For one-way runs audit §5.4 separately from the exterior, with $N_{\rm initial}+N_{\rm born}=N_{\rm retained}+N_{\rm deleted}+N_{\rm exit}+N_{\rm retired}$ for the latter. Test sampled transfer against the deterministic escape flux in time, momentum and energy. For the physical **joint** domain require

$$
N_{\rm initial}+N_s=N_{\rm final}+N_{\rm far,up}+N_{\rm far,down},\quad
K_{\rm initial}+E_s+W_{\rm shock}+W_{\rm smooth}
=K_{\rm final}+E_{\rm far,up}+E_{\rm far,down}.
$$

All inventories include the layer on both sides, exterior and in-flight transfers once. Include any separately identified truncation or unresolved bins explicitly. Terminal deletion is forbidden in matched cases. Interface transfers cancel by paired weight, energy and epoch. Reconcile the local plasma-frame energies with explicit changes of frame. Measure $W_{\rm shock}$ from the jump momentum flux independently of the energy residual. In the isotropic plane limit it is $\int A_{\rm sh}(u_1-u_2) P_{\rm SEP}(0,t)\,dt$ with $P_{\rm SEP}=4\pi\int p^3v f_0\,dp/3$. Apply the 1% screen to $E_s+W_{\rm shock}$ even when particles later return or cool. Account for smooth-flow work separately.

Require scaled cumulative residuals ≤ $10^{-8}$ on refined deterministic accelerator fixtures. In the sampled ledgers compare actual injected and transported weights, rather than their expected values. Require closure within $10^{-10}$ times the sum of absolute operands using compensated reductions, with exact zero for empty ledgers. Record rejected proposals separately. Plant omitted transfers, a lost terminal weight and a reversed work sign.

For stochastic comparisons freeze the coordinates, seeds and selection before launching scored runs. Use independent whole-run seeds as replicates. Keep shared-key controls paired. Allocate a two-sided 95% simultaneous family across the listed stochastic coordinates with Bonferroni and Student intervals on seed means after checking coverage on known laws. Use exact binomial intervals only for independent unweighted Bernoulli trials. Require the complete intervals within ±2% of the analytic moment for nonzero bulk source tests, ±0.01 for probabilities and ±5% of the channel peak for the controlled transport profiles. Size from separate pilot seeds. A design with inadequate precision remains unscored. Report evaluated criteria that miss tolerance as FAIL, execution faults as ERROR and missing capabilities as SKIP.

### 7.3 Physical run and cost preflight

Start locally with four MPI ranks and one thread per rank. Use the existing native field-line ownership. Report actual particle and work distribution, memory, idle time and per-case wall seconds. A four-rank command does not prove a four-way speedup on one line. The earlier 80 s finite-volume extension provides no native runtime estimate.

- Begin with a 30-minute physical pilot at source activation, another near maximum acceleration and a late interval resumed from a physically consistent saved state. A late cold start cannot represent accumulated high-energy particles. Record accepted substeps, effective counts by energy, first returns and cost per active particle. Measure on one and four ranks.
- First full trial settings are a 60 s host step, native adaptive mover substeps, a material line starting at 1.1 solar radii where supported, geometric chord target $0.01R$, 200 stratified time samples per step and 60 s model readout. That is at most 1,737 host windows and 347,400 proposed seed samples per connected root for the reporting span. Split at exact source, shock and exposure cuts. Refine a separate layer mesh and subcycle on transport, jump and exchange times. The global chord and 60 s step do not resolve the precursor. Measure repeated transfers and recompute the actual cost.
- Start with at least 2 AU of **radial** coverage and independently extend to 4 AU and farther as needed. Admit the geometry and ambient support over the complete buffer first. Compare the same observables under extension. The high-rigidity diffusion length may invalidate a short outer domain. Do not borrow the previous straight-line 40 AU buffer as a physical Parker length.
- Refine step, chord, boundary root tolerance, accelerator quadrature, layer cell width, subcycling, $D$, $h$, observer cadence, statistical weight and outer domain independently. Propose 60 → 30 → 15 s, $0.01R\to0.005R\to0.0025R$, 200 → 800 samples, root tolerance 10 → 1 km and output 60 → 30 s as starting levels. Use paired shifts plus uncertainty. Require each numerical contribution ≤1% of the predeclared channel peak and their sum ≤3% before interpreting spectral differences. Report insufficient precision and price the required seeds from measured variances before a large launch.

Use the maximum over the common time grid of the absolute **model** channel response on the fine prescribed run as the peak scale for refinement. Freeze the grid and channels first. Require exact zero in a known empty control and an independent absolute sensitivity limit for unresolved event tails. For the Parker approximation itself propose a 5% peak-scale ceiling on the simultaneous discrepancy from F1 for each retained channel over the same complete windows. Use tighter numerical and sampling budgets for this comparison if their combined uncertainty exhausts that ceiling. A channel that exceeds the ceiling stays in the report with a failed diffusion approximation and its focused result.

## 8. Campaign and observational comparison

Use the same front and input manifest per scenario. Keep the old Dirichlet pilot separate. For prescribed legacy controls define $g_\infty=(q-3)(p/p_0)^{2-q}/p_0$ per unit momentum. Use $d\dot N/dp=Sg_\infty C$ with no compensating renormalization. P0, P1 and P4 take $C=1$ on the fixed 0.10 MeV–3 GeV band. P2L and P3L reproduce the earlier leakage law, $C=\exp[-(p/p_{\rm esc})^2]$ below its old edge and zero above. Reproduce that edge by integrating the age gain subject continuously to $T_*\le T_{\rm esc}$ and restarting at the seed after a loss of support. These sensitivity arms intentionally bypass the kinetic escape budget. Keep the diagnostic launch geometry fixed for a given pair. Use the same numerical seed multiplier for all arms. It has the meaning of an unattenuated yield in these controls alone. P2D and P3D use the reduced absorbing benchmark of §§5.3–5.4 followed by first-return deletion. They reproduce the previous boundary assumption. Hold its **entire escape history** fixed while varying $L_{\rm inj}$ alone over $5\times10^7,10^8,2\times10^8$ m. Separately vary the physical confinement with the launch offset fixed. Never use D or L controls to calibrate.

| Run | Moving-front source | Cooling | Purpose |
|---|---|---|---|
| P0 | Fixed $q=5.10884$, fixed support | Off | Native geometry and returns |
| P1 | Local $q(t)$, fixed support | Off | Isolate the compression history |
| P2L | Earlier direct leakage with rollover | Off | Earlier cutoff prescription |
| P3L | Same source as P2L | On | Earlier leakage with cooling |
| P2D / P3D | Reduced free-escape spectrum, one-way launch, shock deletion | Off / on | Quantify the absorbing boundary bias |
| P2 | Two-way matched shock and exterior (§5.5) | Off | Energy ordering, residence and return |
| P3 | Same matched system as P2 | On | Conditional primary Parker calculation |
| P4 | Same as P1 | On | Cooling with fixed support |
| F1 | Same seed input and physical profile as P3, kinetic matching | On | Focused transport, timing, pitch distribution and return |

Report the >100 and >10 MeV source rates, observer fluxes and their ratio versus time for P2L, P3L, P2D, P3D, P2 and P3 **before** interpreting P2−P1. Report a ratio as unavailable if its denominator is unresolved or zero. Compare P2D−P2L and P3D−P3L at fixed launch geometry for the changed escape law and history. P2−P2D and P3−P3D include two-way transport and the resolved precursor. Also compare P2D and P3D across launch offsets to isolate deletion sensitivity. Separate spectral shape with the matched-edge calculation of §2.1. P2L−P1 isolates the older cutoff prescription. P2−P1 measures the full change of accelerator treatment. Neither a null P2L response nor a changing conditional median identifies the event mechanism.

Also run the P3 mechanism with fixed normal speed on a controlled plane and otherwise identical inputs to its decelerating plane control. Vary the upstream plasma separately to test whether the inference survives changes in Mach number. These controls do not supply event observations.

### 8.1 One conditional calibration for the entire matrix

Freeze this rule and the [GOES trend decision contract](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md#d3-frozen-comparisons-and-decisions) before the first moving-source particle calculation, including the model-only pilot. The event has already been inspected and all comparisons are retrospective. The log changes in the two GOES thresholds and their hardness ratio are independent of the overall yield under linear prescribed transport and consistently defined event-excess intensities.

**No fit until matching is demonstrated.** At fixed trial yield, primary front, scattering profile, detector response and full 12:45–14:15 UTC window, move only the computational interface, then vary $h$ independently as in §5.5. Use paired shared-key differences across whole-run replicates. Include all three channels, all declared split and overlap contrasts against the central split, and the monolithic tube comparison in the simultaneous family. For each channel require the complete interval for the change in integrated predicted counts relative to the central split within ±1%, with a positive resolved denominator. Include time, space and tube-reference uncertainty. Check the §7.3 profile budget separately. Any resolved launch-distance scaling, failure of this bound, insufficient precision or missing reference leaves the absolute calibration unavailable. Keep P3 conditional at the trial value. The $L_c$ sweep changes physical scattering and is reported separately without refitting.

1. Apply the [pre-pilot design and independent event locks](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md#6-work-package-d--execute-and-compare). No pilot output or GOES agreement may select the primary front, background, source, downstream closure or transport law. Only the **primary P3** history with $\xi_1=\xi_2=1$, isotropic accelerator diffusion at the shock, $L_c=10^8$ m with transition thickness $L_c$, qualified two-way matching, cooling enabled and the independently designated reference front and plasma may supply a fitted yield. Pin that front from independent geometry and plasma evidence before any pilot overlay or physical P3 execution, whichever comes first. If the primary geometry is unavailable, report the admissible trial cases separately and leave the primary verdict and absolute fit unavailable.
2. Require a fully modeled 15 July 12:45–14:15 UTC exposure, HSTOF channels 7–9 at approximately 0.408, 0.483 and 0.557 MeV, traceable absolute response and a qualified phase-density conversion. Schedule F1 for all three channels in this exposure. Require simultaneous Parker-minus-F1 folded count differences inside ±5% of resolved F1 counts. For positive folded event signals $O_j$ and corresponding P3 predictions $M_j$ at $\eta_{\rm trial}=10^{-6}$ use equal log weights and set $\eta_{\rm seed}=\eta_{\rm trial}\exp[\sum_{j=7}^9\ln(O_j/M_j)/3]$. Report residuals, covariance and uncertainty. Check linear scaling with two trial yields. A missing or unresolved channel leaves calibration unavailable.
3. Carry the one fitted value and its shared uncertainty unchanged into every length, diffusivity, temperature, geometry, return, mover and turbulence case. Save each amplitude relative to primary P3. Re-evaluate the complete accelerator power screen for each physical case. Values outside $[0,1]$ or above the energy allocation invalidate the case. No clamping, independent refits or post-scaling a nonlinear live run. Without an eligible calibration, keep the fixed trial efficiency and label results conditional.
4. For each calibration channel and arm, tag every modeled contribution by seed entry, first outward passage beyond the physical transition, most recent passage, return history and corresponding shock radii. Use first passage for the main split. Count contributions observed inside the layer before any such passage in a separate category. Use the launch event in one-way cases. Report the fraction of response-weighted modeled counts released **during** that exposure versus earlier, separately from the fraction released locally at shock radius $\ge0.9$ AU versus at smaller radius. Give the joint two-by-two table and Monte Carlo uncertainties. Use the observer's actual exposure and the same response weights as in the fit. The spatial split is a reporting convention. Zero predicted support has no defined fraction.

At the original-temperature reference state the local $T_{\rm esc}$ is 0.900 MeV, 0.300 MeV with $\xi_i=3$, and 0.450 MeV at half length. Under the earlier hard cap the second case excludes all three nominal centers, and the half-length case still admits the 0.408 MeV center. In the absorbing benchmark $X=1$ no longer excludes a channel by itself. For P3 compute the actual history, age edge, detector response and cooling before judging coverage. Even a case with no instantaneous local source can receive earlier particles.

### 8.2 Observational products

Apply the [instrument-specific passage masks](BASTILLE_SUN_TO_1AU_PARKER_PROPOSAL.md#5-work-package-c--observation-operators). The pilot and sensitivity reports contain model values only until independent P3 selection is sealed. Even after selection, keep the pilot variants separate from observational comparisons.

| Dataset | Output and interpretation |
|---|---|
| GOES-8 EPS | Average over complete five-minute windows at >10, 30, 50, 60, 100 MeV. Keep nominal response, magnetospheric transmission and high-energy tail uncertainties explicit. Report flux, fluence, peak time and >100 / >10 evolution. |
| GOES-8 HEPAD | Differential intensities averaged over nominal 350–420, 420–510 and 510–700 MeV. Keep as context until backgrounds and response functions are available. |
| ACE/SIS | Only the six overlapping hourly >10 and >30 MeV records. Preserve fills. Do not infer a late ACE decay from missing data. |
| SOHO/CELIAS/HSTOF | Keep the 13 published proton channels, early broad-band products, exposure times and directional response. Report isotropic Parker projection separately from focused-folded values. |
| ACE/MAG | Keep the original wave windows and qualified measurement masks for the later turbulence study. A prescribed-scattering run makes no live wave-growth prediction. |

Publish columns for emission time, particle momentum, relative velocity at release, time of passage, shock distance and sample exposure so the reconstructed intensity can be audited. For an isotropic differential number density per kinetic energy $dn/dT$, use $J(T)=v(dn/dT)/(4\pi)$ in SI per steradian. Convert area and energy once. For a focused run integrate the directional distribution against the detector acceptance and propagate velocity-frame and spacecraft-motion corrections. Never equate a model particle count or a number rate at release with the observed flux.

At each complete hour publish particle spectra at the actual model observer, release spectra, separately tagged birth-time and release-radius contributions, background, $T_{\rm age}$, $T_{\rm esc}$, $r$, $M_f$, $V_n$, $u_1$, $q$, field geometry, first-return and deleted fractions by energy and release cohort, inward and outward currents, downstream inventory and loss, number and work ledgers, effective particle counts and missing-exposure reasons. Provide the five-minute time profiles with no post-ramp continuation in an upstream-only model. Distinguish intensity, number density and injected number rate. Partition the >100 MeV flux by release epoch to tell whether earlier acceleration or continued local release dominates.

To diagnose spectral softening use the log change in the ratio of the >100 and >10 hourly means from §1 and the change in each individual channel. Compare P1−P0, P2−P1, P3−P2, P4−P1 and F1−P3 under the same input draws. A fall in both energies can reproduce a high-energy decline while failing to reproduce the observed low-energy rise. Preserve that result. If the single source cannot account for both, examine independently supported seed evolution, high-energy escape and connection changes before considering a distinct impulsive population. No extra component may be fitted to hide a residual.

## 9. Gate before repeating Track A and Track B

Proceed to a **controlled** coupled comparison only after the source, cooling, return, chronology, convergence and replay checks are complete. Freeze the following together.

1. A reviewed front and input-domain envelope, accepted source chronology, one seed efficiency, retained inventories, transfer rules and weights, verified split independence, temperatures, geometry, tail treatment, observer definitions, numerical errors and timing evidence.
2. A shared focused-transport contract on a moving line. Parker supplies the isotropic baseline. The [A6 scope](A6_NATIVE_TRANSACTION_PLAN.md#L26) excludes active shock sources, and the [B9 production guard](../../legacy_b9_exchange.cpp#L72) requires a stationary diagnostic with cooling disabled. Both require distinct extension and qualification for pending births, moving material, return, adiabatic work, supported resonances, migration, positivity and rollback. Do not disable those guards or directly couple a pitch-resolved collision law to an isotropic Parker state.
3. For the first comparison, hold the **accelerator** diffusion, seed input and matching prescription identical in both tracks. Compare live and frozen waves within each model using the same pre-existing dimensional spectrum, transport domain and same physical seed source. Allow the inward current and subsequent release to differ with exterior scattering. Publish those differences alongside the transport contrasts. Use the agreed conditional $2\times10^5(k/k_1)^{-5/3}$ nT² m spectrum over common supported wavenumbers with $k_1=6.37\times10^{-8}$ rad/m. Preserve branch/helicity conventions, slab fraction, cascade and incoming boundary history explicitly. Check resonance support through the high-energy bands. Flag unsupported channels. Avoid double counting prescribed and wave-derived scattering.
4. Report live-minus-frozen differences in proton profiles, differential spectra, wave power spectra and growth/damping, with the source work separated from exchanged wave energy. This comparison includes transport-driven returns to the same accelerator. Directly changing the accelerator diffusion with generated waves requires a separate experiment. A fixed-release replay is a transport diagnostic only.

A common verification failure stops the comparison. A missing absolute calibration permits a declared source sensitivity study only. The [observational proposal](BASTILLE_20000715_OBSERVATIONAL_VALIDATION_PROPOSAL.md) retains its separate geometry, ambient-transfer, precision and independent validation requirements. A better fit to the already inspected GOES data cannot establish validation.

## 10. Reproduce the local sizing and review inputs

The [probe](bastille_shock_source_sizing.cpp) is a read-only C++17 sizing tool. It has no statistical or acceptance gate and does not run the native AMPS driver. The 48 rows cover three normal velocities, two common diffusion multipliers, four lengths and two proton temperatures. From the repository root, use a new output directory and stop on any command failure. The Python calculation uses NumPy, SciPy and Matplotlib. It writes the two quadratures and number and energy balances to JSON, with the CSV digest. The PNG compares conditional shapes only. The [return sizing script](bastille_return_sizing.py) reads those same two receipts and records 96 local slices at three elapsed times. The analytic survival and a separate integral of the pointwise absorbed density agree to $1.4\times10^{-16}$ absolute in this run. This is a numerical cross-check of the local estimate only.

```sh
set -e
mkdir -p test_output/srcSEP
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-shock-sizing.XXXXXXXX")
make -j4 -C src/models/sep_coronal_cme lib BUILD="$out/coronal" >"$out/coronal.log" 2>&1
make -j4 -C src/models/sep_corona_swcme lib BUILD="$out/front" >"$out/front.log" 2>&1
make -j2 -C src/models/sep_common/parallel_diffusion all BUILD_DIR="$out/diffusion" \
  LIBRARY="$out/libparallel_diffusion.a" >"$out/diffusion.log" 2>&1
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror \
  -Isrc/models/sep_corona_swcme -Isrc/models/sep_corona_swcme/include \
  -Isrc/models/sep_coronal_cme/include -Isrc/models/sep_common \
  -Isrc/models/sep_common/parallel_diffusion -Isrc/models/swcme \
  srcSEP/validation/physics/bastille_shock_source_sizing.cpp \
  "$out/front/libsep_corona_swcme.a" "$out/coronal/libsep_coronal_cme.a" \
  "$out/libparallel_diffusion.a" -o "$out/shock-sizing"
"$out/shock-sizing" >"$out/final.csv"
/usr/bin/python3 -B srcSEP/validation/physics/bastille_escape_sizing.py \
  "$out/final.csv" --plot "$out/escape.png" >"$out/escape.json"
/usr/bin/python3 -B srcSEP/validation/physics/bastille_return_sizing.py \
  "$out/final.csv" "$out/escape.json" >"$out/return.json"
sha256sum "$out/final.csv" "$out/escape.json" "$out/return.json" \
  srcSEP/validation/physics/bastille_shock_source_sizing.cpp \
  srcSEP/validation/physics/bastille_escape_sizing.py \
  srcSEP/validation/physics/bastille_return_sizing.py
```

GNU 9.4.0, NumPy 1.24.4 and SciPy 1.10.1 on the review checkout gave the following provenance. Use the CSV digest to identify this run, not as a portable numerical tolerance. Regenerate the [prior comparison](BASTILLE_PARKER_PILOT.md#radiation-energy-extension-and-goes-8ace-comparison) separately. For the means in §1 select complete GOES-8 EPS exposures by `start_UTC` and `stop_UTC` within each stated UTC hour from `native-cadence-comparisons.csv`, then take the arithmetic mean of each quantity.

| Input or output | SHA-256 |
|---|---|
| Sizing C++ source | `0f3c4ae1e79292fcbe3c9f09009299cc70ad85c4901da9338889f5dd0d2f5c81` |
| Sizing CSV | `c08a3c1a61a7133067e44ef764903e291df53b23227e0fababd617ff79265619` |
| Escape sizing Python source | `171049ea976f7c11a859f9aa0fadeea16796cd760267df105c1d0acb49f6589e` |
| Escape sizing JSON | `d13b9cd40b11403848c9eb1cacb82c4e00b2a684a3644bfd7b5905ca9d89849e` |
| Return sizing Python source | `4aba02a2bfcb7d9227a7e5b860940f9b55ae635102e6e347cbfab7589390efc6` |
| Return sizing JSON | `f84a7e48cd8b15c63f6dae912347baffec542ed732d43613d8deac49251319ce` |
| `/data/vtenishe/sep_validation_data/bastille_day/SHA256SUMS` | `85db7d2848e777bda9d7ea6cbb8efba2e04feb226ed386541485ee73e01a6f10` |
| `derived/preflight-review11.json` (whole file, using `background_by_window.boundary`) | `3051b0b5120e97c9f0150dd2500f0b6bc07e44470b99b8191af19cc310048d1d` |
| `radiation-pilot-v1/SHA256SUMS` | `65f7edd6e27ba75870cbb580434bc8d360922dc7f1717d69dbe24134f4b09708` |
| `source-audit/audit.json` | `c50308a1296b17e25482b8768b4937d884bcb83b4cb1ee01870deac0f49a6945` |
| `source-audit/source_audit.py` | `9aab78abb1a1a29cf6502eb9c98adf4d2f24174e4dd8b9822081760414a65d35` |
| Prior matched cadence CSV | `ded7e544c6b6369f5a4ef32058e2fc5a97bf546867e069913d7a7ca68a219b4c` |
| GOES-8 EPS July file | `05d095692f3118c40398211e10d8f78c0109fa4d60eaba3fd8f4d9471cfd5fb9` |
| GOES-8 HEPAD July file | `e4b86e226ea4793f639b6fe63d87f24de1d5ae2c81e9bcd3cc00ed80c86059b5` |
| ACE/SIS OMNIWeb extract | `8de3755d88e40085c0b12ce42cdb9e09404e4b896d888c859589247703127285` |

The versioned supplement is `/data/vtenishe/sep_validation_data/bastille_day/radiation-pilot-v1`. Its own `README.md`, `provenance.json` and `SHA256SUMS` cover the original observations, exact source selectors, model receipts and source audit. The parent manifest is unchanged. Run `sha256sum -c SHA256SUMS` separately in each directory. Point the [radiation comparison](compare_bastille_parker_radiation.py#L126) at the supplement's `observations/` directory. Copy the supplement to scratch before replaying `/usr/bin/python3 -B source-audit/source_audit.py` there. That script writes a new receipt and figure. Keep generated products in per-run output directories.
