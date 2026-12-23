# Phase 3 advanced scattering

The [linked oxygen experiments](MANUAL.md#experimental-oxygen-beams)
now exercise the explicit escape chain and one diffuse–CLL interpretation
through the AMPS cut-surface mover and wall callback. The material and
beam restrictions still apply. The sections below describe the earlier
standalone studies, including alternative sampling rules.

The roughness work tests the existing 3D-RAW microscopic collision chain
and measures how many histories remain unresolved at fixed computational
budgets. The diffuse–CLL work implements an offline beam sampler and tests
the published alternatives against independent moments and physical
constraints. Both studies leave the experimental models outside the GOCE
runtime wall selector.

The follow-up tested the PANTERA collision-count rule in a specimen-fixed
3D-RAW frame. It passed the implementation checks and failed detailed
balance in the smooth-wall control. The Figure 8 follow-up favored folded
normal velocity and independent transverse phases among the four tested
diffuse–CLL interpretations. The fixed beam coefficients still fail the
equilibrium energy check.
[3D-RAW thermalization and beam sweep](GOCE_RAW3D_THERMALIZATION.md)
· [Diffuse–CLL Figure 8 comparison](GOCE_DCLL_BEAM.md).

## P3. Anisotropic roughness and trapping

Jorge et al. specify the anisotropic Gaussian slope distribution and compare
the resulting scatter with FEP and Alodine-coated aluminum data. Section
5.2.1 requires a principal direction fixed to the surface. In its specular
anisotropic test, rotating the principal direction with every incident
particle breaks Maxwellian preservation. Section 5.2 and the supplement
leave the numerical treatment of long trapped histories unresolved. In
particular, Figure 14 estimates a thermal-desorption component using the
angular distribution analysis in Eqs. 12 and 15. It does not define that
component by reaching a fixed collision budget. The authors' later
roughened Kapton study uses Liang's model in Fortran with a different
roughness distribution. It supplies supporting beam plots and does not
settle the earlier FEP and Alodine computation.
[Jorge et al. 2025 and supplement](https://cris.vub.be/ws/portalfiles/portal/133302523/Anisotropic_Washboard_Model_with_SI.pdf)
· [Liang et al. 2018](https://doi.org/10.1016/j.jcp.2017.08.061)
· [Jorge et al. 2026](https://doi.org/10.1021/acs.jpcc.6c02192)

### Archive25 and the Kapton H benchmarks

The archive contains the journal PDF and 16-page supplement for
Jorge et al., *J. Phys. Chem. C* **130**, 10650–10671 (2026).
Section 3.2 describes a Fortran implementation of Liang's washboard
model. It follows repeated local collisions through escape from the
potential well and forms macroscopic statistics from final velocities.
The paper gives no count cutoff or special re-emission rule for the
2025 FEP and Alodine calculations. The reported thermal-desorption
fraction in Section 3.1 comes from fitting the angular flux components
of the laboratory data.

Table 3 and Figures S15–S17 identify the following additional
comparisons. The incidence angles are measured from the surface normal.
The `N` column is the order of the gamma roughness model. Both CL
accommodation coefficients are defined for local kinetic energy.

| Material and beam | Reference | Mean slope (A) | (N) | Well depth, kJ/mol | Normal accommodation | Tangential accommodation |
|---|---|---:|---:|---:|---:|---:|
| Pristine Kapton H, 7.1 eV Ar at 60° | S15, isotropic Gaussian | 0.60 |  | 50 | 0.90 | 0.15 |
| Pristine Kapton H, 7.1 eV Ar at 60° | S15 and Table 3, gamma | 0.70 | 1 | 40 | 0.92 | 0.22 |
| Kapton H sample IV, 7.1 eV Ar at 60° | S17 left and Table 3, gamma | 1.75 | 1 | 40 | 0.92 | 0.22 |
| Kapton H sample II, 5.4 eV O at 60° | S17 right and Table 3, gamma | 0.75 | 1 | 47 | 0.76 | 0.15 |

Figure S17 right gives in-plane relative total angular flux. The
supplement reports an energy accommodation of approximately 0.68
from the hybrid model and a gamma-model relative error of +0.3%
against that estimate. The integral is derived from the fitted model
and the experiment supplies the angular-flux markers. Figure S15
also provides fractional energy transfer. The paper describes the
samples as held at ambient temperature and gives no exact wall
temperature for these simulations. Matching Figure S15's Gaussian
case requires local tangential CL accommodation. The current AMPS
3D-RAW implementation conserves both local tangential components.
Matching the gamma cases additionally requires their slope distribution.
The benchmark applies to the stated Kapton H samples and gases.

[Article PDF](/data/vtenishe/goce/raw/gas-surface-interaction/jorge/acs.jpcc.6c02192.pdf)
· [Supplement PDF](/data/vtenishe/goce/raw/gas-surface-interaction/jorge/jp6c02192_si_001.pdf).

### Archive24 and the original collision rule

[Liang, Li and Ye (2018)](https://doi.org/10.1016/j.jcp.2017.08.061),
pp. 111–115, resolves the trapping rule for the parent model. Section
4.1 preserves the two local tangential velocity components and applies
the CL law to the local normal. For an upward trajectory, Eq. 21 gives
the probability of reaching the top of the well. Eq. 22 integrates to
the complementary probability. AMPS first makes that binary choice,
then samples a collision normal conditional on another impact. At the
top of the well an atom with insufficient normal energy reverses its
macroscopic normal velocity and keeps both tangential components.
Section 4.2 follows it to escape. Appendix A sums over collision counts
without a fixed cutoff. These details agree with the default
[microscopic sampler](../src/models/surface/SurfaceRaw3D.h).
An exhausted computational budget still leaves the trajectory unresolved.

There is a factor-of-four inconsistency in Figure 9. Its entry and exit
boxes change $v_z^2$ by $W/(2m)$, which transfers only $W/4$ in kinetic
energy. The escape diamond and Sec. 4.2 compare $m v_z^2/2$ with $W$.
AMPS uses $2W/m$ for the change in squared normal speed, as required by
energy conservation and independently by [Fan and Manson (2009)](https://doi.org/10.1063/1.3073831),
Eqs. 1–2. No solver arithmetic changed. A two-impact smooth-wall test
sets $W=2k_BT_w$, normal accommodation 0.75 and known Gaussian draws.
It tests the return count, both tangential components and the final
normal energy of $17k_BT_w/16$. In a separate negative control the
printed Figure 9 factors gave $2.93997k_BT_w$ and failed.

The [standalone test](test/test_raw3d.cpp) also covers Figure 8 with
isotropic slopes, rigid local reflections, zero well depth and an
equilibrium incident flux. Each row uses one million particles. The
two energy means must each equal one in units of $k_BT_w$ by Eq. 14.
The difference uses the paired particle energies and the existing
six-standard-error criterion plus $2\times10^{-6}$. The plotted
roughnesses specify the inputs. The equilibrium law supplies the targets.

| Mean slope A | More than one impact | Mean tangential energy | Mean normal energy |
|---:|---:|---:|---:|
| 0.2 | 23,893 | 1.00014 | 0.998768 |
| 0.5 | 133,744 | 1.00122 | 1.00077 |
| 1.0 | 408,517 | 1.00076 | 0.999385 |
| 1.5 | 644,390 | 0.999549 | 1.00151 |
| 2.0 | 788,345 | 1.00080 | 1.00070 |

GCC 9.4.0 optimized and UndefinedBehaviorSanitizer builds gave identical
reports using the test's mt19937_64 seed 615944213. Disabling upward
recollisions in an isolated negative control failed the mean polar
cosine check at A = 0.2. The explicit smooth-well reciprocity check
passed again. The transferred PANTERA rule still failed.
[Test reports](../test_output/srcOrbiter/goce-phase3-liang-20261219-ltJ8urlM/)
· [Long trajectories at normal incidence](GOCE_RAW3D_FIGURE14.md#normal-incidence-with-natural-escape).

Three further method checks delimit what can be inferred from the PDF set.

- Fan and Manson Eq. 3 propagates the remaining trapped distribution.
  Their residual cutoff estimates a trapping time for xenon. It gives
  no oxygen-specific criterion for re-emitting or discarding particles.
- [Anton et al. (2026)](https://doi.org/10.1063/5.0345730), Eqs. 87,
  97 and 98 and the discussion on p. 30, give sufficient conditions
  on visibility and escape for a multiple-reflection kernel. A check
  on geometrical shadowing alone cannot establish escape times through
  a deep attractive well.
- [Park and Jun (2025)](https://doi.org/10.1063/5.0276122), Sec. III,
  use local CLL with velocity-dependent corrugation. Their Eq. 14
  concerns facet selection. It supplies no choice of phases or normal
  sign for the Appar diffuse–CLL mixture. Before adapting their method,
  check the normalization of accepted transitions. Section III.C
  repeats proposals until acceptance, so the accepted density at
  fixed incident velocity is the proposal times its acceptance
  probability divided by the mean acceptance at that velocity.
  Forward and reverse normalizations must be accounted for in a
  detailed-balance test.

### Archive22 and the public PANTERA implementation

`~/Archive22.zip` passed its CRC checks. It contains Pietro Parodi's
2025 KU Leuven dissertation, *Modeling and particle methods for plasma
simulation applied to Air-Breathing Electric Propulsion*. The PDF has
266 pages and SHA-256
`48e710f9a916c6839a00194c9965c4e15995fe20be2499c4d63312f6fe4d7147`.
The archive SHA-256 is
`5c65264bc4426242595bbbc914bbb20bcc19ebea078fe0d417eb51c672ca249e`.
Section 3.3, printed p. 54, describes replacing long-lived histories
with diffuse re-emission at the wall temperature. Figures 3.5–3.8
report thermalization, Maxwellian preservation and binned reciprocity
tests in the thermal regime. Section 6.1.1, printed p. 144, says the
argon–aluminum fit for DRAG-ON was undisclosed.
[Dissertation record and full text](https://www.researchgate.net/publication/398986191_Modeling_and_particle_methods_for_plasma_simulation_applied_to_Air-Breathing_Electric_Propulsion).

Chapter 4 points to the public PANTERA repository. At revision
`ff15336ebd85a440c7e2c17117e08ab0543af071`, `WB_SCATTER` uses a threshold
of 20 for the total microscopic collision count, including both
downward and upward collisions. It checks for a count strictly greater
than 20 after the inner upward-collision loop and uses full normal and
tangential accommodation about the macroscopic normal at the wall
temperature. This supplies an identifiable closure for PANTERA and its
sampling location. The original public kernel commit on 14 August 2024
contains the same threshold. The integration history mentions a
kernel from Pedro and preliminary joint verification.
[Threshold and closure](https://github.com/vonkarmaninstitute/pantera-pic-dsmc/blob/ff15336ebd85a440c7e2c17117e08ab0543af071/src/washboard.f90#L26-L43)
· [Switch to diffuse re-emission](https://github.com/vonkarmaninstitute/pantera-pic-dsmc/blob/ff15336ebd85a440c7e2c17117e08ab0543af071/src/washboard.f90#L165-L175)
· [Integration history](https://github.com/vonkarmaninstitute/pantera-pic-dsmc/commit/074e5a1c84104c17a11a786d295f8f4e37a5e745)
· [Original public kernel](https://github.com/vonkarmaninstitute/pantera-pic-dsmc/commit/f7e744ae12816f9499844e3f7fc76a7ae2ca4827).

The PANTERA wall callback defines its tangent basis from each incident
particle. Jorge's anisotropic benchmark requires a principal direction
fixed to the specimen. The examined public branch and tag histories
also lack PANTERA's required `Max_P.csv`, `Max_neg_P.csv` and
`Pup_write.csv` lookup tables. The threshold is a source-supported
sensitivity option. Its use in Jorge's FEP and Alodine Figures 13–14
remains unconfirmed, as do the specimen directions and numerical
reference curves. The thesis does not cover diffuse–CLL.
[PANTERA wall callback](https://github.com/vonkarmaninstitute/pantera-pic-dsmc/blob/ff15336ebd85a440c7e2c17117e08ab0543af071/src/timecycle.f90#L1700-L1721)
· [PANTERA table reader](https://github.com/vonkarmaninstitute/pantera-pic-dsmc/blob/ff15336ebd85a440c7e2c17117e08ab0543af071/src/initialization.f90#L1491-L1550).

### Smooth-wall reference

At a flat wall with full **normal** accommodation the emerging normal
energy at each microscopic collision inside the well is exponential with
mean \(k_BT_w\). A planar well of depth \(W\) is crossed with probability
\(p=\exp(-W/k_BT_w)\). If a trajectory is still in the well after \(N\)
collisions, the probability of that event is \((1-p)^N\). For escapes the
outer normal energy is again exponential by memorylessness. The two
tangential components stay constant in this smooth limit.

At \(W/k_BT_w=4\), the new test compares the existing microscopic
sampler to the geometric survival law at 8, 32 and 64
collisions. It tests mean outer normal energy separately for escapes
before or at collision 32 and escapes after 32, using a six-standard-error
limit and the suite's existing numerical allowance. It also checks
tangential momentum, the count of well returns, and the absence of a
replacement velocity on censored histories. In 200,000 incidents, the
64-collision censored fraction was 0.304755 against 0.306337 from the
geometric law. The existing slope, recollision, equilibrium and
material-frame rotation tests also pass.
[Microscopic sampler](../src/models/surface/SurfaceRaw3D.h)
· [Tests](test/test_raw3d.cpp)

### Deep-well collision budgets

The diagnostic reproduces the prescribed monoenergetic O-beam setup at
451.9 kJ/mol and 373.15 K using the inputs in Jorge's Table 2 and the fixed
material fits for Figure 14. The two Table 2 geometries are each sampled
along both principal axes as a sensitivity comparison. Which orientation
matches the specimens' tracked principal axes remains unresolved. Each row
uses 10,000 independent incident histories. The four budgets for that row
come from the same trajectories. Each trajectory is sampled once to the
largest cap, and escapes after a smaller cap count as censored at that
cap. These fractions therefore measure runtime sensitivity to a
collision limit. They cannot identify a thermal-desorption fraction or
supply a complete force estimate.
[Beam conditions](https://doi.org/10.1007/s12567-025-00628-5)
· [Standalone budget driver](test/audit_raw3d_collision_budget.cpp)

| Fit | Material and incidence from normal | Incident azimuth | Unresolved at 256 | Unresolved at 4,096 | Unresolved at 16,384 | Unresolved at 65,536 |
|---|---|---:|---:|---:|---:|---:|
| Table 2 | FEP, 60° | 0° | 202 | 199 | 192 | 168 |
| Table 2 | FEP, 60° | 90° | 24 | 24 | 24 | 22 |
| Table 2 | Alodine-coated aluminum, 45° | 0° | 1,362 | 1,319 | 1,200 | 821 |
| Table 2 | Alodine-coated aluminum, 45° | 90° | 1,616 | 1,572 | 1,448 | 945 |
| Figure 14 | FEP, 60° | 0° | 652 | 652 | 649 | 631 |
| Figure 14 | Alodine-coated aluminum, 45° | 0° | 1,212 | 1,127 | 917 | 387 |

All 60,000 simulated histories either escaped or reached a collision
budget. There were zero internal sampling failures. The Figure 14 FEP
case still has 6.31% of histories unresolved after 65,536 collisions.
The Alodine cases show a larger change in the unresolved fraction as
the budget increases. The complete escape distributions remain
unqualified at this cap.

Production use requires the original 3D-RAW reference implementation or
explicit documentation of escape, thermalization, and any long-history
treatment for the laboratory comparison. It also requires the specimen
principal-axis orientation, numeric angular and energy-flux data, and a
comparison of complete histories against the published benchmark. The
flight application additionally needs exposed surface and gas-specific
parameters, dated wall temperatures and an orientation for each
anisotropic patch.

## P7. Diffuse–CLL

The author-uploaded manuscript explicitly identifies Table 2 as the
algorithm used for Figure 8. Table 2 takes the absolute value of the
diffuse normal projection and uses the same phase for both transverse
contributions. Eq. 33a prints a signed normal projection and separate
transverse phases. The audit implements Table 2 literally and changes
each of the two choices independently. The joint variant uses the two
Eq. 33a choices with Table 2's drift and single application of each scale
factor. This isolates those discrepancies without interpreting the
appendix's separate notation for the scaling of the drift.
[Author-uploaded manuscript, Tables 2–3 and Appendix 8.1](https://www.researchgate.net/publication/399065709_Gas-Surface_Interaction_Model_for_Very_Low_Earth_Orbit_VLEO_Systems)
· [Journal record](https://doi.org/10.1016/j.ast.2025.111550)

### Published-version check from Archive21

The user-supplied `~/Archive21.zip` contains the version of record for
Jorge et al. (`jp5c01627.pdf`), the Appar and Poovathingal manuscript
(`GSI_VLEO_Appar_Poovathingal.pdf`), and their published article
(`1-s2.0-S1270963825016141-main.pdf`). All three PDFs open and the
archive's CRC checks pass. Archive SHA-256 is
`aade1ee596dd56f3fe8bda76208970425cdd4f5410f9079e4bc20678ce266f6a`.

- Jorge's journal version confirms the surface-fixed principal direction
  in §5.2.1, Table 2's beam coefficients, and Figure 14's use of Eqs. 12
  and 15 to estimate trapping and accommodation. The long-history
  termination rule and numerical figure data remain unspecified in the
  supplied PDF. Its linked supplement was already reviewed separately.
  [Article](https://doi.org/10.1021/acs.jpcc.5c01627).
- The published diffuse–CLL article retains the manuscript's Table 2
  absolute-value normal term and shared transverse phase, Table 3
  coefficients, and approximately 18% high-energy fraction. Its
  Appendix Eq. (A.21a), numbered (33a) in the manuscript, still uses
  the signed normal term and separate transverse phases. The publisher
  PDF contains Figure 8 as an image. The data availability statement
  says the authors provide the data on request. The paper gives neither
  the numerical Figure 8 curves nor a full-range parameterization.
  [Article](https://doi.org/10.1016/j.ast.2025.111550).

### Numerical audit

The driver reads the archived Table 3 fit for 5 eV atomic O at 60° from
the outward normal on amorphous silica at 675 K. It constructs the
incidence-plane frame with positive tangential velocity along the
incoming tangential projection and normal velocity negative on arrival.
Velocities in the model equations use the most probable wall thermal
speed \(c_{\rm mp}=\sqrt{2k_BT_w/m}\). The tangential parameter is an
energy accommodation coefficient. The corresponding CLL memory on the
incident in-plane velocity is \(\sqrt{1-\alpha_t}\), which the outer
coefficient \((1-\alpha_t)s_2\) then multiplies.

The oracle uses Rice and Gaussian moments and a one-dimensional
quadrature of the signed normal tail. In \(c_{\rm mp}\) units, the two
transverse amplitudes are \(a=\alpha_t d_3\) and
\(b=(1-\alpha_t)s_3\sqrt{\alpha_t}\). With independent phases the
transverse variance is \((a^2+b^2)/2\). With a shared phase it
increases by \(\pi ab/4\). Combining this result with the in-plane
Gaussian variance and the in-plane memory term gives the outgoing
tangential energy under a wall-temperature incident Maxwellian flux.

The sampler passes all 32 numerical comparisons across the four
interpretations using 500,000 draws per interpretation and six standard
errors plus a \(10^{-9}\) allowance. The two physical checks are reported
separately.

| Interpretation | Nonoutward beam draws | Transverse RMS (km/s) | Energy above the incident beam energy | Tangential energy ratio at wall equilibrium |
|---|---:|---:|---:|---:|
| Table 2 as printed | 0.000% | 2.120 | 20.99% | 30.576 |
| Folded normal, independent phases | 0.000% | 1.749 | 20.03% | 28.533 |
| Signed normal, shared phase | 23.001% | 2.120 | 17.91% | 30.576 |
| Eq. 33a sign and phase with Table 2 scales | 23.001% | 1.749 | 17.10% | 28.533 |

The analytically integrated nonoutward probability is 23.003% for
either signed variant. The energy fractions describe each uncorrected
formula's beam output, including the inadmissible samples where
applicable. A thermal wall can transfer energy to a particle. The beam
tail is a comparison observable, not a general conservation criterion.
The literal Table 2 tail is 20.985% ± 0.058 percentage points of sampling
uncertainty. The paper reports approximately 18%. Numerical Figure 8
data and the authors' precise implementation would be needed to resolve
the discrepancy. Adopting a signed normal term to match the approximate
tail would violate impermeability.

A reciprocal kernel requires a tangential energy ratio of one at wall
equilibrium. Both phase choices fail that requirement when the beam-fit
parameters are applied there. This is a test of extending the fixed
beam fit to general incident conditions. It supplies no equilibrium
calibration at those conditions. A published or independently qualified
formulation with the appropriate equilibrium behavior, outward support,
and a joint angular and energy reference across the required
species, materials and flow states is needed before general GOCE use.

## References for resolving the open formulation questions

- Jorge, P. D. C., Schwartzentruber, T. E., Hubin, A., Magin, T. E.,
  & Minton, T. K. (2025). “Modeling Hyperthermal O-Atom Scattering
  Dynamics on Satellite Materials.” *The Journal of Physical Chemistry C*,
  129(27), 12486–12501. Section 5.2, Table 2, Figure 14 and the supplement
  specify the 3D-RAW construction and fits. The unresolved detail is the
  treatment of long-lived trapped histories in the published computation.
  [Paper](https://doi.org/10.1021/acs.jpcc.5c01627)
  · [Full article and supplement](https://cris.vub.be/ws/portalfiles/portal/133302523/Anisotropic_Washboard_Model_with_SI.pdf).
- Liang, T., Li, Q., & Ye, W. (2018). “A physical-based gas–surface
  interaction model for rarefied gas flow simulation.” *Journal of
  Computational Physics*, 352, 105–122. This precursor describes the
  reciprocal washboard model and microscopic collision chain on which
  the anisotropic extension builds. [Paper](https://doi.org/10.1016/j.jcp.2017.08.061).
- Parodi, P. (2025). *Modeling and particle methods for plasma simulation
  applied to Air-Breathing Electric Propulsion*. PhD dissertation,
  KU Leuven. Section 3.3 documents an implementation of Liang's
  washboard model that switches to diffuse re-emission at the wall
  temperature after a prescribed number of trapping returns. It gives
  a binned reciprocity check in Figures 3.7 and 3.8. Chapter 4 links
  the [PANTERA implementation](#archive22-and-the-public-pantera-implementation),
  which supplies the numerical threshold used by its public kernel.
  [Author-uploaded dissertation](https://www.researchgate.net/publication/398986191_Modeling_and_particle_methods_for_plasma_simulation_applied_to_Air-Breathing_Electric_Propulsion).
- Caseiro Jorge, P. D. (2025). *Gas and plasma surface interactions in
  hyperthermal rarefied flows: application to very low Earth orbit
  platforms*. PhD dissertation, Vrije Universiteit Brussel and the von
  Karman Institute for Fluid Dynamics, 261 pp. The abstract covers the
  anisotropic washboard study and the FEP and Alodine comparison.
  The university lists a full-text embargo through 11 December 2027.
  [University record](https://researchportal.vub.be/en/publications/gas-and-plasma-surface-interactions-in-hyperthermal-rarefied-flow/).
- Xu, C., Caracciolo, A., Jorge, P. D. C., Gouzman, I., Pilinski, M. D.,
  & Minton, T. K. (2026). “Inelastic scattering dynamics of hyperthermal
  O atoms on engineering surfaces relevant to satellites in low Earth
  orbit.” *CEAS Space Journal*, 18, 541–558. First published online in
  2025. These are the atomic-oxygen beam measurements for checking FEP
  and Alodine scattering, including time-of-flight and angular fluxes.
  [Paper](https://doi.org/10.1007/s12567-025-00628-5).
- Appar, A., & Poovathingal, S. J. (2026). “Gas-Surface Interaction Model
  for Very Low Earth Orbit (VLEO) Systems.” *Aerospace Science and
  Technology*, 170, 111550. Table 2 specifies the Figure 8 beam sampler,
  Table 3 supplies its coefficient fit, and Appendix 8.1 gives the
  conflicting Eq. 33a. The numerical Figure 8 data and the corresponding
  author implementation would resolve which operations produced the
  reported output.
  [Paper](https://doi.org/10.1016/j.ast.2025.111550)
  · [Author-uploaded manuscript](https://www.researchgate.net/publication/399065709_Gas-Surface_Interaction_Model_for_Very_Low_Earth_Orbit_VLEO_Systems).

### Additional benchmarks with direct relevance

- Appar, A., & Poovathingal, S. J. (2026). “Investigation of Atomic
  Oxygen Interactions with Amorphous Silica Surfaces under VLEO
  Conditions.” *AIAA SciTech 2026 Forum*, AIAA 2026-2267. Sections II–III
  describe the molecular dynamics setup, including its scattered-particle
  criterion, and report angular and energy distributions at limiting
  incidence angles. These are companion data for the O–silica problem.
  The study leaves the 60°-from-normal diffuse–CLL implementation
  discrepancy open. [Paper](https://doi.org/10.2514/6.2026-2267)
  · [Open manuscript](https://e-archivo.uc3m.es/bitstreams/c8c095a0-3642-47b9-b677-cc2a9bc158a4/download).
- Goto, A., Jorge, P. D. C., Xu, C., Gouzman, I., & Minton, T. K.
  (2025). “Atomic-Oxygen Effects on a Siloxane-Polyimide Block-Chain
  Copolymer (BSF-30).” *ACS Applied Polymer Materials*, 7(19),
  13125–13138. The beam experiments on oxidized BSF-30 provide the
  experimental silica-passivated surface comparison cited by Appar and
  Poovathingal. Preserve the measured sample and temperature differences
  when comparing with the amorphous-silica molecular dynamics results.
  [Paper and supplement](https://doi.org/10.1021/acsapm.5c02500).
- Jorge, P. D. C., Goto, A., Xu, C., Hubin, A., Magin, T. E.,
  & Minton, T. K. (2026). “Inelastic Scattering Dynamics of Argon
  and Oxygen Atoms on Roughened Kapton H Surfaces: Experiments and
  Modeling.” *The Journal of Physical Chemistry C*, 130(30),
  10650–10671. Sections 2–4 provide beam and thermal-desorption checks
  across controlled roughness. The follow-up uses an isotropic gamma
  roughness model and different specimens. [Paper and supplement](https://doi.org/10.1021/acs.jpcc.6c02192).
- Chen, Y., Gibelli, L., Li, J., & Borg, M. K. (2023). “Impact of surface
  physisorption on gas scattering dynamics.” *Journal of Fluid Mechanics*,
  968, A4. The public LAMMPS and analysis files provide an independent
  example for separating adsorbed and scattered populations. The smooth
  test surfaces have a different physical setup from the 3D-RAW FEP
  and Alodine benchmarks. [Paper](https://doi.org/10.1017/jfm.2023.496)
  · [Code and data](https://doi.org/10.7488/ds/7473).
- Anton, S.-V., Sousa Alves, B., Siemes, C., van den IJssel, J.,
  & Visser, P. N. A. M. (2025). “A wave scattering approach to modelling
  surface roughness in orbital aerodynamics.” *Advances in Space
  Research*, 76(2), 811–864. Its C++ implementation provides a separate
  rough-surface scattering benchmark with published test-particle
  comparisons. It uses a wave-based model with a different treatment
  of roughness. [Paper](https://doi.org/10.1016/j.asr.2025.05.069)
  · [GSI ToolBox](https://doi.org/10.4121/52e59c45-5187-44e0-8fec-a77c6d769c8b).

## Reproduction

Run from the AMPS root with the system Python, NumPy, SciPy and a C++17
compiler. The commands write into a fresh local directory.

```bash
out=$(mktemp -d test_output/srcOrbiter/goce-phase3-scattering-replay-XXXXXXXX)
coef=/data/vtenishe/goce/processed/gas-surface-interaction/coefficients
/usr/bin/python3 -B srcOrbiter/tool/audit_dcll.py \
  "$coef/dcll-table-3.csv" "$out/dcll-audit.json"
g++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -Isrc/models/surface \
  srcOrbiter/test/test_raw3d.cpp -o "$out/test-raw3d"
"$out/test-raw3d"
g++ -std=c++17 -O3 -Wall -Wextra -Werror -pedantic -Isrc/models/surface \
  srcOrbiter/test/audit_raw3d_collision_budget.cpp -o "$out/audit-raw3d"
"$out/audit-raw3d" 0.60 0.60 0.75 40.0 2.65669645265334e-26 373.15 \
  451.9 60 0 10000 2016121811 256 4096 16384 65536 > "$out/table2-fep-azimuth-0.csv"
```

The tests used AMPS revision `cf3546d` with the files in this workstream,
GCC 9.4.0, NumPy 1.24.4 and SciPy 1.10.1. The smooth-well tests also
passed with UndefinedBehaviorSanitizer. The collision-budget executable
rejected nonincreasing budgets. The saved tables include actual counts
at every horizon.
[Full collision-budget invocation](../test_output/srcOrbiter/goce-phase3-roughness-dcll-dnYTXEgp/run-raw.sh)
· [Local results directory](../test_output/srcOrbiter/goce-phase3-roughness-dcll-dnYTXEgp/)
· [Diffuse–CLL audit](../test_output/srcOrbiter/goce-phase3-roughness-dcll-dnYTXEgp/dcll-audit-final.json)
· [Source hashes](../test_output/srcOrbiter/goce-phase3-roughness-dcll-dnYTXEgp/source.sha256)
· [Executable hashes](../test_output/srcOrbiter/goce-phase3-roughness-dcll-dnYTXEgp/executables.sha256)
· [Papers and coefficient hashes](../test_output/srcOrbiter/goce-phase3-roughness-dcll-dnYTXEgp/sources-and-coefficients.sha256)
· [Sanitized test log](../test_output/srcOrbiter/goce-phase3-roughness-dcll-dnYTXEgp/raw3d-ubsan.log)
