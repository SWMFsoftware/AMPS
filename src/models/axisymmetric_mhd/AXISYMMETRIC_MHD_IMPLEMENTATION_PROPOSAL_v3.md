# A reusable axisymmetric ideal MHD solver for AMPS

**External review and implementation specification · Draft 3.1 · 18 December 2026**

**First applications** — magnetized flow benchmarks, the solar corona and wind, and shock-driven solar energetic particle (SEP) transport. The 14 July 2000 Bastille Day event is the first proposed science application.

**Decision requested.** Recommend whether the owner should authorize a standalone serial C++17 research library under `src/axisymmetric_mhd/` for five controlled problem packs only. Section 3.5 specifies the limits. The library runs without AMPS particles, SEP physics, spacecraft files, solar dependencies or MPI. Its verification tools include an archive writer and a standalone inspection reader. Appendix D specifies a potential later SEP consumer under a separate decision.

**Scope and authority.** This is a proposed design. The 10 November 2026 regional decision and BG3D-4 §6 still prohibit an MHD runtime. A separate executable still advances MHD and requires the bounded exception in decision 01. The existing analytical regional provider stays unchanged. Linking even the read-only adapter to AMPS, running a particle campaign, parallel qualification and event admission are separate decisions. No approval, solver implementation or event validation is claimed.

### How to use this document

This is one editable Markdown file. It includes the original acceptance limits, earlier numerical evidence, a complete proposed build and data contract, algorithm references, work assignments and reviewer decision fields. All tables and equations are editable text. Repository paths identify implementation locations. External readers do not need the checkout to assess the design.

| Reader or implementer | Start here | Result to review |
|---|---|---|
| Physics reviewer | §§1–2, 4–6, 8–9, 13, 15–16 | Model limits, physical inputs and what the proposed experiments can establish |
| Numerical developer | §§3–7, 10–12 and Appendix A | Reusable geometry, conserved state, fluxes, magnetic update and tests |
| Coronal model developer | §§8–9 and Appendix B | Closed verification wind, independent boundary driver, physical coronal extension |
| Data and interface developer | §14 and Appendix C | Versioned writer, reader, sampling, units, masks and restart |
| SEP developer | §§13–16 and Appendix D | Native entry points, material motion, shock semantics, scatterers, checkpoint and tests |
| Integration lead | §§17–19 and Appendices E–F | Dependency order, commands, deliverables, fault tests and review decisions |

### What changes in this revision

The shared AMPS source root is **`src/axisymmetric_mhd/`**. A problem package owns each physical application. The core owns the numerical update. The archive reader owns immutable data access. Each consumer owns the interpretation of that data. A new application must be possible without editing a Riemann solver, registering an SEP mover or changing the plasma file format.

**Changes following review of draft 3.0.** This revision separates the sudden piston diagnostic from a smooth driven release test (§9), fixes the consequences of a planar failure (§10), measures the startup signature (§10A), sets the ring scoring mesh (§12), replaces insensitive pulse coordinates (D8) and narrows decision 01. The tests are specified before any candidate solver output. Reviewer sketches motivate the changes. They are not measurements of the proposed implementation.

**End-to-end example.** A coronal researcher runs `amhd-run` with a solar input, checks the global magnetic flux, recovered shock and sheath, and seals the output. The same volume and surface files can be inspected without SEP. After independent qualification, an SEP user selects their digest in a particle input, supplies field-line seeds and transport physics, and runs the existing particle executable. The adapter obtains the plasma for each particle substep. It cannot call the solver. A laboratory user can omit the solar packages and run a pressure pulse with the same numerical methods. Appendix E separates the commands that work today from the targets to implement.

**Geometry limit.** Version 1 resolves two coordinates and all three components of the velocity and magnetic field, often called 2.5D. It supports an axisymmetric spherical shell and planar verification problems. Each additional application or consumer requires an independent decision and its own qualification. A truly three-dimensional eruption, non-axisymmetric instability, general unstructured geometry, resistivity and a multi-fluid plasma require additional equations or geometry and new tests.

### Scientific question behind the first application

A coronal mass ejection (CME) displaces the solar wind. The driven shock, compressed sheath and leading material interface can have different speeds. Protons encounter the shock, reside in the sheath, diffuse back and cool in expanding plasma. Resetting the sheath when an optical fit ends changes the experiment even at zero injection.

First determine whether transverse motion and magnetic stress change the plasma relative to matched radial columns. Then vary acceleration and injection on the identical plasma history. Record failures of connection and numerical support explicitly. The first deliverable is a controlled plasma solution with uncertainty and validity intervals. The long-term objective is a defensible comparison with spacecraft observations.

## 1. What the existing calculations establish

### A local accuracy failure survives global convergence

The AMPS Cartesian reference advances two exact traveling fast shocks and a material contact for 180 s. Its first-order Harten–Lax–van Leer (HLL) calculation conserves the domain inventory, including boundary fluxes. Yet a local state sampled well away from either shock is still inaccurate. The pointwise metric is a maximum over scaled conserved components outside a fixed exclusion band. A value of 0.015 means 0.015 of the specified field unit. It is not a percentage of a potentially tiny local value.

| Archived solution | Profile $L_1$ at 6,400 cells | Position error in cells | Maximum scaled error | Local decision |
|---|---:|---:|---:|---|
| Oblique fast shock | 0.005294 | 0.805 | 0.03968 | FAIL |
| Perpendicular fast shock | 0.003175 | 0.852 | 0.01655 | FAIL |
| Material contact | 0.007090 | 1.194 | $2.02\times10^{-17}$ | PASS |

The oblique and perpendicular maxima at 1,600, 3,200 and 6,400 cells are respectively 0.07121, 0.05513, 0.03968 and 0.03296, 0.02337, 0.01655. Section 10 retains the original 0.015 gate. Repair must establish which waves carry the defect.

### Retaining the sheath changes the experiment

For two hypothesized contact histories, five angular quadrature rings and 1,280 radial cells, the plasma mass within the inner 35 degrees at the final cut was **1.388 and 1.492 trillion kg** when carried forward. Restarting from ambient plasma at the join gave 0.931 and 1.024 trillion kg in the same shells. Independent radial columns omit exchange between rings.

In the lower history, five of 60 tracked outer compression cuts met the radial shock screen. The stored energy contrast $100(E_{R1}/E_{R0}-1)$ isolates continued shock work at common scattering. The side mesh changed from 128 to 256 cells at a 15 s maximum step and 5 km shock half-width.

| History | Contrast at 128 | Contrast at 256 | Contrast shift | Absolute R1 energy shift |
|---|---:|---:|---:|---:|
| Lower | +1.80% | +1.64% | −0.153 percentage points | +8.84% |
| Upper | +2.02% | +2.00% | −0.019 percentage points | +0.49% |

Shifts use unrounded inventories. Both arms move together, so the ratios are more stable than the lower absolute energy. The lower contrast still shrinks by about 8.5% of its own value. Keep both convergence checks. These quantities describe stored proton energy, with escape and cooling included.

## 2. Scientific scope and alternatives

### A controlled experiment with a falsifiable null

Start with a nonrotating, axisymmetric wind. Impose identical radial inflow histories in a set of independent columns and in the coupled meridional calculation. In the angularly uniform limit the two must agree within the radial verification tolerance. Localizing the drive in latitude permits transverse pressure forces, magnetic tension and flux exchange. Integrate the actual fluxes across a cut at 35 degrees. Test whether those transfers and geometric forces account for the difference from the column calculation. The coupled-minus-column difference should vanish for uniform forcing. For a cap it may change sign with angle and time. Retain the full history in either case.

### Matched radial control

Use the same executable for both arms. For each angular cell use identical face-averaged forcing, radial geometry, equilibrium subtraction, Riemann flux, limiter, timestep sequence, boundary data, heating and tracer. Advance both with the minimum admissible step and retry both on either rejection. For this control start with $v_\theta=v_\phi=B_\theta=B_\phi=0$ and $r^2B_r$ constant. The columns suppress all angular exchanges, set transverse velocities identically to zero and suppress the corresponding induction and torques. Retain radial spherical curvature, including transverse diagonal stresses. Suppress the entire polar momentum equation, since retaining its geometric source alone would create a spurious force.

The coupled arm uses the full equations. With angularly uniform drive, require differences below $10^{-10}$ in background-scaled density, pressure, velocity and field on short smooth controls. Through the shock require agreement within the refinement bounds of §16. Compare sector transfers, sheath energy and compression only after this null test. Older Lagrangian columns provide historical context.

| Candidate | Appropriate use | Outstanding limitation |
|---|---|---|
| Independent radial columns | Fast parameter exploration and the radial limit | No lateral magnetic force or transverse flux. |
| Local jump solver plus prescribed surfaces | Shock branch and ideal jump consistency | Insufficient to propagate a sheath or supply its history. |
| Axisymmetric ideal MHD | Controlled interaction between the shock, sheath and field geometry | Suppresses longitudinal structure and non-axisymmetric instability. |
| Independently constrained 3-D solution | Event topology, tilted eruption and longitudinal structure | Requires volume fields, clocks, boundary history, resolution and independent validation. |

### Which symmetry is being assumed

Use a Sun-centered inertial frame. For the controlled cap, the symmetry axis is the driver axis. Store an orthonormal right-handed triad mapping solver components to heliocentric inertial Cartesian coordinates (HCI). A rotating Parker wind instead singles out the solar rotation axis. A source at nonzero colatitude in that symmetry becomes a ring. Revolving a tilted CME around the rotation axis changes its geometry.

After separate approval, run a rotating aligned case. Treat a tilted reconstruction projected onto a meridian as a sensitivity study. If admissible axes change connectivity, shock branch or observer side, withhold event attribution and obtain time-dependent 3-D fields. Neither axial symmetry nor a fitted visible edge identifies the Earth-connected shock.

## 3. Library boundaries, reuse and authority

### 3.1 Direction of dependencies

```text
                    amhd-run (offline application)
                       |       |            |
                  problem    solver      writer
                    packs       |           |
                        common types + schema
                                      |
                             read-only archive library
                                /             \
                     standalone tools       future consumers
                     and verification     SEP, corona, other codes
```

Arrows here describe data flow. The linker dependency is stricter. Reader and writer each depend on the schema. The reader has **zero dependency** on the writer, problem packs, integrator, Riemann solver, PIC, SWMF, MPI, Python or application globals. The solver knows only value types, mesh operators and problem interfaces. The offline driver assembles a run. For decision 01 only the standalone verification tools open files. A future authorized consumer could import the reader separately. Cross-check this by linking a reader-only executable with no solver library present and inspecting its symbols.

### 3.2 Source layout and proposed targets

All names in this table are proposed. Use namespace `AMPS::MHD` for the reusable code. A filename in an application directory below denotes an adapter, never a second implementation of an MHD equation.

| Proposed files relative to `src/axisymmetric_mhd/` | Responsibility |
|---|---|
| `CMakeLists.txt`, `README.md`, `cmake/` | Opt-in standalone build with build-tree headers only, explicit floating-point and sanitizer options. Keep the default AMPS application build unchanged. |
| `include/amps_mhd/{status,types,mesh,problem}.hpp` | SI types, vector and tensor algebra, non-owning array views with checked extents, immutable run configuration and physics callbacks. |
| `src/{geometry,state,boundary,reconstruct}.cpp` | Static metric integrals, initial cell integrals, field moments, primitive recovery, ghost states and limited reconstruction. |
| `src/{hll,hlld,uct,source,step,ledger}.cpp` | Face fluxes, edge voltages, source quadrature, Runge–Kutta stages, rejection, conservation and accepted-state diagnostics. |
| `problems/{planar,axial_wave,wind,cap,magnetic_ring}/` | Independent problem factories, analytic inputs, boundary histories and example decks. Solar constants enter here. |
| `analysis/{surfaces,inventory}.cpp` | Optional shock/contact tracking and moving-volume budgets on complete output. Analysis failure never rewrites the plasma. |
| `archive/include/amps_mhd/{schema,reader}.hpp`, `archive/src/{codec,reader,writer,sampler}.cpp` | Schema, strict checks, immutable views, region-aware queries and transactional output. No private C++ object dumps. |
| `apps/{run,inspect}.cpp`, `tests/`, `reference/` | Command entry points, deterministic checks, independent reference implementations, tests and receipt tools. |
| Outside the library, `srcSEP/adapters/mhd_archive_adapter.{h,cpp}` | Proposed future adapter to the shared SEP material and snapshot contracts. No custom PIC code belongs in the solver. |

Proposed build targets are `amhd_types` (interface), `amhd_solver`, `amhd_problems`, `amhd_reader`, `amhd_writer`, `amhd_analysis`, `amhd-run` and `amhd-inspect`. Reader and writer share only the codec and types. Solar problem packs must be removable at configure time. A public header must compile in isolation with a standard C++17 compiler. The PIC build may eventually import only the reader and its dependencies.

### 3.3 AMPS code to audit and reuse

| Existing component at revision `1dfd438` | Use | Limit |
|---|---|---|
| `src/models/sep_corona_swcme/` cross-ray transport, static sectors, CT and fluid update | Compare HLL fluxes, SI rotations, opposite transfers, edge incidence and rollback. | Their Cartesian reconstruction over a full ring cannot represent every meridional moment. Preserve the regional implementation. |
| `src/models/sep_coronal_cme/src/mhd_jump_solver.cpp` | Independent comparison on regular fast branches with matching composition and signs. | It supplies local jump states, without a downstream history. |
| `src/models/sep_coronal_cme/src/matched_shock_transport.cpp` | Downstream deterministic transport control, shock work and return currents. | It is a particle transport solver. Keep it outside the MHD library. |
| `src/models/sep_common/` and `srcSEP/` | Existing immutable snapshot publication, material admission, production movers, end conditions and sampling. | See Appendix D for required extensions. A readable volume does not qualify material motion. |

A reviewer may use the old implementations for comparisons. Never use one helper on both sides of its own correctness test. Preserve the old HLL failure receipts and build commands.

### 3.4 Applications and extension limits

| Application | Problem supplies | Independent demonstration | Claim when passed |
|---|---|---|---|
| General magnetized fluid | No gravity or heating, uniform axial state, pressure ring or propagating wave | Cylindrical reference, analytic advection, symmetry and conservation | Coupled ideal-MHD dynamics on the stated geometry |
| Solar wind and corona | Central potential, composition, heating, fields, wind and boundary characteristic data | Exact steady wind, hydrostatic control, wave propagation and independent observations of the background | A controlled wind first. A physical coronal state needs separate evidence. |
| Driven CME | Time-dependent plasma and electric boundary data, material tags | Piston solution, onset, ring-by-ring conservation and clear contact/shock separation | Dynamically evolved shock and sheath for a specified drive |
| SEP transport | No new plasma driver. The consumer supplies its line seeds, scattering, acceleration and detectors. | Immutable archive replay, field and material tests, native mover and detector tests | Only the explicitly qualified transport domain |
| Other central bodies or laboratory setups | New units-normalized SI inputs, potential, geometry-compatible boundaries and optional scalar tags | Zero-solar-dependency build and independent problem-specific oracle | No implied solar or SEP interpretation |

### 3.5 Bounded exception under consideration

The architecture can serve multiple applications. Decision 01 is narrower. If granted, it permits serial offline development, independent references, tests, controlled archived solutions and readback by the in-tree inspection and verification tools. Enable only these five named packs.

| Pack | Allowed uses within the proposed exception |
|---|---|
| `planar` | Initial jumps, contacts, the sudden wall diagnostic and ramped piston, including planar degeneracy controls |
| `axial_wave` | Smooth wave, polar symmetry and kinematic induction controls |
| `magnetic_ring` | Non-solar pressure perturbation and cylindrical verification |
| `wind` | Analytic verification wind and static equilibrium in §8 and B3 item 1 |
| `cap` | Synthetic cap, no-drive and matched-column tests, including offline surface and budget analysis |

Implement the pack registry as an explicit allowlist. Refuse any other problem, dynamically loaded callback, physical event deck or application selector. Keep the artifacts local to the standalone build. Exclude public installation, exported SDKs, default AMPS linkage, MPI evolution, live background publication, application readers and event use. Verify that configuring or building the stock AMPS targets adds no solver source, symbol, initializer or launch command. A common directory under `src/` confers no runtime authority.

Each added pack, application or consumer requires a separate owner decision identifying its code, physical inputs, tests and support interval. The rotating wind, physical lower corona, eruption reconstruction, distributed execution and native SEP adapter are future work. The regional rule and all BG3D-4 and G1–G4 gates remain in force. Appendix F contains the decision record and the proposed regional cross-reference.

## 4. Continuum problem and energy accounting

Use ideal, nonrelativistic, single-fluid MHD in SI. For a spherical application let $r$ increase away from the chosen origin, $\theta$ be colatitude from the chosen axis and $\phi$ the right-handed azimuth. Take $\partial_\phi=0$ while retaining $v_\phi$ and $B_\phi$. The first closure uses an isotropic total thermal pressure $p$, $\gamma=5/3$ and the magnetic permeability $\mu_0=1.25663706212\times 10^{-6}$ H/m, matching the AMPS baseline. Any conversion of measured electron density or temperature requires documented ion composition and pressure partition.

Let $\rho$ denote mass density, $\mathbf v$ bulk velocity, $\mathbf B$ magnetic field, $\Phi$ a fixed potential (zero for the non-solar tests and $-GM_\odot/r$ for the wind), $Q$ a specified volumetric heating rate in W m$^{-3}$ and $C$ the injected material mass fraction. Define

$$
\begin{aligned}
P_t &=p+\frac{B^2}{2\mu_0}, &
T_{ij} &= \rho v_i v_j+P_t\delta_{ij}-B_i B_j/\mu_0,\\
E &= \frac{p}{\gamma-1}+\frac{\rho v^2}{2}+\frac{B^2}{2\mu_0}, &
\mathcal E &= E+\rho\Phi,\qquad \mathbf E_{\mathrm{el}}=-\mathbf v\times\mathbf B .
\end{aligned}
$$

The continuum equations in coordinate-independent notation are

$$
\begin{aligned}
\partial_t\rho+\nabla\cdot(\rho\mathbf v)&=0,\\
\partial_t(\rho\mathbf v)+\nabla\cdot\mathbf T&=-\rho\nabla\Phi,\\
\partial_t\mathcal E+\nabla\cdot[(\mathcal E+P_t)\mathbf v
             -(\mathbf v\cdot\mathbf B)\mathbf B/\mu_0]&=Q,\\
\partial_t\mathbf B&=-\nabla\times\mathbf E_{\mathrm{el}},\qquad \nabla\cdot\mathbf B=0,\\
\partial_t(\rho C)+\nabla\cdot(\rho C\mathbf v)&=0 .
\end{aligned}
$$

The energy flux includes potential energy carried by the same numerical mass flux. Adding gravitational work again would count it twice. Momentum retains the force $-\rho\nabla\Phi$. In §5 the radial gravitational term is shown for the solar case. Set it to zero for the pressure-ring problem. Use the tracer to distinguish material origin from compression. Advect its fraction with the signed mass flux and a bound-preserving reconstruction. In a smooth adiabatic parcel $p/\rho^\gamma$ is conserved when $Q=0$. Entropy increases at an admissible shock.

**Model limits.** Resistivity, kinetic shock structure, electron heat conduction, radiative cooling, multi-ion drift, wave pressure and SEP back-reaction are absent. Prescribed heating in a verification problem has no standing as event heating. A later coronal model must justify its energy closure and quantify its effect on the fast speed.

## 5. Finite volumes in a spherical meridian

Write $R=r\sin\theta$ for cylindrical radius and $\Delta f=f_+-f_-$ for increasing-coordinate differences. A cell spans two radial and two angular faces. Use analytic measures with factored differences and stable trigonometric identities near the axis.

$$
\begin{aligned}
V &=\frac{2\pi}{3}\Delta(r^3)(\cos\theta_- -\cos\theta_+),\\
A_r(r_f)&=2\pi r_f^2(\cos\theta_- -\cos\theta_+),\\
A_\theta(\theta_f)&=\pi\Delta(r^2)\sin\theta_f,\qquad
\ell_\phi=2\pi R,\qquad A_\phi=\tfrac12\Delta(r^2)\Delta\theta .
\end{aligned}
$$

Store volume integrals of $\rho,\rho v_r,\rho v_\theta,R\rho v_\phi,\mathcal E,\rho C$. Store magnetic fluxes separately. Each increasing-coordinate face has one integrated flux. The low-index cell subtracts it and the high-index cell adds it. Interpolate or integrate products with the appropriate volume or face weight. Recover azimuthal velocity from the integrated angular momentum and the reconstructed density-weighted lever arm. Regular variables near the pole are $v_\phi/R$ and $B_\phi/R$.

For a vector of physical flux components write $\mathcal D F=r^{-2}\partial_r(r^2 F_r)+(r\sin\theta)^{-1}\partial_\theta(\sin\theta F_\theta)$. Then

$$
\begin{aligned}
\partial_t(\rho v_r)+\mathcal D T_{r\cdot}
   &=(T_{\theta\theta}+T_{\phi\phi})/r-\rho GM_\odot/r^2,\\
\partial_t(\rho v_\theta)+\mathcal D T_{\theta\cdot}
   &=(T_{\phi\phi}\cot\theta-T_{r\theta})/r,\\
\partial_t(R\rho v_\phi)+\mathcal D(R T_{\phi\cdot})&=0 .
\end{aligned}
$$

Integrate $1/r$ and $\cot\theta/r$ against the exact cell measure. For constant isotropic pressure the radial and angular source integrals equal $p\Delta A_r$ and $p\Delta A_\theta$. This identity must hold through the axis. Track axial angular momentum separately from the radial and polar ledgers. Their component sums have geometric sources.

Use basis rotations at quadrature points [6], including for off-axis reconstruction. Represent perturbations around a known equilibrium with exact integrated equilibrium flux and force cancellation. Test the full unsplit operator separately to expose a missing force that subtraction could hide.

## 6. Magnetic induction and compatibility

### Magnetic flux is authoritative

Following constrained transport [2,3], let $F^B_r,F^B_\theta$ be oriented face fluxes in webers, $F^B_\phi$ the toroidal flux through one meridional cross-section, and $\mathcal V=\ell_\phi E_{\mathrm{el},\phi}$ the common edge voltage. For an accepted stage Faraday's law gives

$$
\begin{aligned}
\dot F^B_r&=-\Delta_\theta\mathcal V,\qquad
\dot F^B_\theta=+\Delta_r\mathcal V,\\
\dot F^B_\phi &=-\Delta_r\int_{\theta_-}^{\theta_+}r E_{\mathrm{el},\theta}\,d\theta
                  +\Delta_\theta\int_{r_-}^{r_+} E_{\mathrm{el},r}\,dr,\\
V D_B &=\Delta_r F^B_r+\Delta_\theta F^B_\theta .
\end{aligned}
$$

The last numerator is unchanged because the two mixed differences cancel. There is no toroidal contribution to the divergence in this symmetry. Initialize the meridional fluxes from a common flux function $\Psi$ with $F^B_r=\Delta_\theta\Psi$, $F^B_\theta=-\Delta_r\Psi$. Keep a consistent gauge on the axis. Reconstruct local poloidal fields from these metric-weighted fluxes. Use $A_\phi$ for the toroidal cross-section and a consistent volume moment for pressure recovery.

### One dissipative update for fluid and field

Supply the identical face-normal field to both Riemann states. Use the upwind constrained-transport (UCT) construction of Mignone and Del Zanna [4] with the face solver's wave branches. Rotate corner states to the same basis. Take the toroidal induction fluxes from the corresponding face Riemann solutions. Require the correct one-dimensional induction limit, including sign and dissipation. Verify it for both coordinate directions with an oblique field.

Use CT-updated fields in primitive recovery. Retain the conservative total-energy flux. Record the difference between the magnetic energies inferred from a provisional cell update and the authoritative staggered update. An unbooked correction to total energy or a reset of thermal pressure invalidates the step.

Axis edges have exactly zero voltage. On a polar reflection $v_r,B_r$ and scalars are even, while the two transverse components of each vector are odd in the continued meridional chart. Integrate the zero-area face exactly. Skip the collapsed face when constructing the Riemann problem. Recover axial limits from the adjacent regular moments. A nonzero polar flux, incompatible boundary voltage or stale edge generation invalidates the candidate.

## 7. Reconstruction, fluxes and time advancement

### Reference method and proposed production candidate

Retain piecewise-constant HLL as the comparison case. The candidate uses second-order piecewise-linear reconstruction of primitives about metric centroids [5], a monotonized central limiter on physical slopes and a multidimensional unsplit update. Evaluate the local wave problem in a common right-handed orthonormal frame. Use HLLD [1] for ordinary states, its zero-normal-field branch where defined and compatible UCT [4]. Register exact zero, both signs approaching zero, vanishing transverse field, a hydrodynamic limit and strongly magnetized positive-pressure states.

At a face set $a^2=\gamma p/\rho$, $v_A^2=B^2/(\mu_0\rho)$ and $v_{An}^2=B_n^2/(\mu_0\rho)$. Then

$$
c_f^2=\tfrac12\left[a^2+v_A^2+
  \sqrt{(a^2+v_A^2)^2-4a^2v_{An}^2}\right].
$$

Compute the discriminant as $(a^2-v_A^2)^2+4a^2 v_{At}^2$, where $v_{At}$ uses the transverse field. Bound the timestep with the largest bounding signal speed $\alpha_f$ at each face, including both states. For the ring solver propose

$$
\Delta t \le 0.35\min_i\frac{2V_i}{\sum_{f\in i} A_f\alpha_f}.
$$

Also enforce source, positivity, boundary-motion and exact output-time constraints. Use two-stage strong-stability-preserving Runge–Kutta with consistent boundary data at $t$ and $t+\Delta t$. Weight face, edge, source and external-work contributions by the same stage weights. Recheck the bound in both stages.

### Separate HLLD degeneracy exercise

For parallel propagation the magnetosonic speeds are $\max(a,v_A)$ and $\min(a,v_A)$. At $a=v_A$ all three positive wave speeds coincide [8]. A repeated characteristic can make common eigenvector formulas indeterminate. This is a distinct numerical test. Use equal states and weak transverse waves on planar faces with $a/v_A=1,1\pm10^{-6}$, $B_t/|B_n|=0,10^{-8}$ and both normal polarities. Include parallel faces at the pole and equator in the meridional replay. Require finite conservative updates, exact branch reporting, positive pressure and the §11 CT bound. Equal states must recover the physical flux within $10^{-12}$ of the flux unit. Report HLL fallback separately. A fallback-only run leaves HLLD on that branch unverified.

### Rejection is atomic

1. Validate input, ghost geometry and state. Reconstruct admissible slopes. Where a high-order state fails, reduce the slope toward its valid cell average and record the reduction.
2. If an intermediate Riemann state is singular, unordered or unphysical, recompute the affected shared flux and adjacent voltages using the declared HLL fallback. Recheck both cells and the corner neighbors. Never change a committed flux locally.
3. If any stage fails, discard the full candidate on every rank. Retry with half the timestep, at most eight halvings. Reject invalid input immediately. No invented mass, pressure floor or post-step tracer clipping is allowed.
4. Validate conservation, finite $p,\rho>0$, $0\le C\le1$ and CT before committing. Archive fallback location, reason and extent. A fallback that supplies either sampled shock plateau requires an independent local accuracy check before that patch can be used.

## 8. A reproducible background and its boundaries

### Analytic steady wind for verification

Use $r_0=2.5R_\odot$, $R_\odot=6.957\times10^8$ m, $GM_\odot=1.3271244\times10^{20}$ m$^3$ s$^{-2}$, $u_0=600$ km/s, $\rho_0=10^{-14}$ kg m$^{-3}$ and $v_{A0}=200$ km/s. The verification domain is a northern hemisphere, $0\le\theta\le\pi/2$, $r_0\le r\le50R_\odot$. With $x=r/r_0$, prescribe

$$
\begin{aligned}
v_r&=u_0,\quad \rho=\rho_0 x^{-2},\quad
B_r=\sqrt{\mu_0\rho_0}\,v_{A0} x^{-2},\\
p&=p_0 x^{-3},\qquad p_0=\frac{\rho_0 GM_\odot}{3r_0},\\
Q_{\mathrm{eq}}(r)&=\frac{2\gamma-3}{\gamma-1}\frac{u_0 p_0}{r_0} x^{-4}.
\end{aligned}
$$

The transverse components vanish. Radial mass and magnetic fluxes are constant, magnetic pressure and tension cancel, and $dp/dr=-\rho GM_\odot/r^2$. The pressure equation $u_0\,dp/dr+2\gamma p u_0/r=(\gamma-1)Q_{\mathrm{eq}}$ fixes the heating. Hold this function of radius fixed during the drive. The base pressure is about $2.54\times10^{-4}$ Pa, sound speed 206 km/s and field 22.4 microtesla. The inflow is superfast. These are verification inputs chosen to admit a known solution.

### Boundary and steady-state checks

At the inner radial face supply the prescribed incoming state and compatible tangential electric field. The outer boundary uses outward characteristics. Reject an interval if an incoming characteristic appears without external data. Test boundary influence by increasing the outer radius while preserving the interior mesh. Initially $C=0$.

At the equator use reflection symmetry with $v_\theta=B_\theta=0$ and even tangential components for this local hemisphere. Account for the nonzero open flux through the two radial boundaries with opposite orientations. This is a sector test. A full Sun requires balanced polarities, supported current sheets and their own tests. Use full angular extent for the separate axial wave tests.

Require two background runs, one integrating the unsimplified equations and one preserving the steady profile by equilibrium subtraction. Add a small resolved pressure pulse to both. Its motion tests whether the subtraction accidentally suppresses real dynamics.

## 9. How the shock is produced

### 9.1 Two piston histories with separate purposes

Freeze both histories before obtaining new-solver results. The wall starts at $x=0$. The upstream gas is stationary in the laboratory with $\gamma=5/3$, $\rho_1=d$, $a_1=U=1{,}400$ km/s and $p_1=d a_1^2/\gamma$ in the §10 units. Set transverse velocity and field to zero. Run both $B_n=0$ and $B_n=0.1B_*$. Use a translating Cartesian grid of length $2\times10^9$ m, impose the exact upstream state at the far boundary and score at 180 s. Repeat at 1,600, 3,200 and 6,400 cells, CFL 0.35. Record both pressure and density in every cell touching the wall. Keep the same numerical branch and limiter as in the planar tests.

For wall speed $w=\dot x_w$ advance laboratory conserved quantities using the relative flux $F-wU_{\mathrm{cons}}$ on **every** moving face. All faces translate together. Do not introduce an accelerating-frame body force into the lab momentum. Reflect the relative normal velocity at the wall and use the wall Riemann pressure. Require zero relative mass flux and account for the normal stress $p_w-B_n^2/(2\mu_0)$ and its work rate per area $w[p_w-B_n^2/(2\mu_0)]$. Account for far-face sweep, including magnetic energy, with the same sign convention. Verify the constant-field solution as well as the gas solution. In this strictly parallel configuration the magnetic stress is constant and the gas-dynamic jump is unchanged.

### 9.2 Sudden start and wall heating

Set $w=U$ for $t>0$. Use the exact solution with $M>1$ determined by

$$
U/a_1=\frac{2(M^2-1)}{(\gamma+1)M}.
$$

The shock speed is $M a_1$, the downstream velocity is $U$ and the separation grows as $(M a_1-U)t$. At 180 s the shock is 218.87 Mm ahead of the piston, leaving 58.87 Mm downstream outside the 160 Mm exclusion. Use the exact compression $(\gamma+1)M^2/[(\gamma-1)M^2+2]$ and pressure jump $p_2/p_1=1+2\gamma(M^2-1)/(\gamma+1)$. Retain the 1% shock-speed and integrated-work gates and the conservation and boundary checks. Measure speed from shock displacement divided by elapsed time and work from the independently accumulated moving-face flux.

A sudden start creates a discontinuity. In the wall frame the shocked gas rests against the wall. A stationary entropy error can persist there while a more diffusive method spreads it over several cells. This wall-heating mechanism is documented by [Noh](https://doi.org/10.1016/0021-9991%2887%2990074-X) and [Rider](https://doi.org/10.1006/jcph.2000.6544). Its magnitude depends on the scheme and reference frame.

Retain the all-cell local measurement outside the shock exclusion, **including the wall cell**, and report the 0.015 comparison as a wall-heating diagnostic. Output the signed density, pressure, specific entropy proxy $\ln[(p/p_2)(\rho_2/\rho)^\gamma]$, velocity and conserved errors against distance from the wall, peak location and integrated absolute error. Record an exceedance without awarding a local PASS. It does not decide the driven local release gate. Do not remove a fixed number of wall cells, smooth the density or select the solver that smears the defect most. Keep numerical wall-adjacent states in this control out of downstream physics products.

### 9.3 Smoothly driven local release test

Prescribe $T_r=40$ s, $w(t)=U\sin^2(\pi t/(2T_r))$ for $0\le t\le T_r$ and $w=U$ thereafter. This makes speed and acceleration continuous at both ends of the ramp. Set

$$
x_w(t)=
\begin{cases}
U[t/2-T_r\sin(\pi t/T_r)/(2\pi)], & 0\le t\le T_r,\\
U(t-T_r/2), & t>T_r.
\end{cases}
$$

Land exactly on the ramp end. Use the physical wall position at every time, verify $x_w(180\ \mathrm{s})=224$ Mm and check the equality of volume change and signed face sweeps at each stage. A uniform state on the translating mesh with compatible open boundaries must remain uniform. Pressure, acceleration and entropy histories in this test can be spatially varying even downstream. The sudden-start similarity solution cannot serve as its reference.

1. **Independent reference.** Solve the one-dimensional gas Euler equations in Lagrangian mass coordinates, using a separate code with a time-dependent velocity boundary, exact gas Riemann flux and independently limited high-order reconstruction. With mass per area $m$ increasing away from the piston, evolve $\partial_t(1/\rho)=\partial_m v$, $\partial_t v=-\partial_m p$ and $\partial_t e=-\partial_m(pv)$ for gas specific total energy $e=p/[(\gamma-1)\rho]+v^2/2$. Integrate cell positions from the piston and specific volumes. Extend the reference domain beyond the furthest moving face with an upstream causal buffer. Verify its sudden-start shock trajectory and integrated work analytically before using its smooth solution. The parallel-field reference adds the constant magnetic energy and stress analytically.
2. **Reference uncertainty.** Begin at 25,600, 51,200 and 102,400 uniform mass intervals per initial $2\times10^9$ m. Compare on the candidate's exact moving cell volumes by conservative overlap in laboratory coordinates. Halve the reference timestep separately and refine the remap quadrature. Use the sum of absolute last spatial, temporal and remap changes as the numerical uncertainty estimate, accepting it only when successive changes decrease. Require at most 0.0015 scaled local uncertainty on the scored cells and at most 0.1% for speed and work. Refine further if needed. If the oracle cannot meet these requirements, the driven row is SKIP and release stays blocked.
3. **Score.** Locate the shock using the leading half-density jump between the ambient and the extrapolated immediate post-shock state. Compare average laboratory speed over 135–180 s and cumulative wall work over 0–180 s against the reference. Require each relative difference, including reference uncertainty, at most 1% on the finest grid. At 180 s fix the mask from the reference front alone. Score every cell center more than 160 Mm from it, including the first wall cell. Include any borderline cell that can fall outside the excluded band within the reference location uncertainty. Require nonempty support on both sides and a resolved shock. Missing support blocks the test.
4. **Local gate.** On the 6,400-cell grid the maximum absolute conserved-component error in §10 laboratory units **plus** its reference uncertainty must be strictly below **0.015** for each field case. Report the two sides separately at every level. Neither the sudden-start result nor the smooth inflow below can substitute for this gate. Section 10 governs failure and repair.

### 9.4 Primary meridional driver

Use a finite-duration inflow of tagged material at the fixed inner radius. Its leading interface moves freely. This choice separates a prescribed ejection from the emergent shock and avoids an unspecified conducting wall cutting magnetic flux. Let $S(y)=\sin^2(\pi y)$ on $0<y<1$, zero elsewhere. Set $W=1$ through $25^\circ$, then taper as $\cos^2[\pi(\theta-25^\circ)/(2\times20^\circ)]$ to zero at $45^\circ$. Convert all angles to radians before evaluation. For $T=3600$ s set $g=W S(t/T)$ and impose

$$
v_r=u_0+(1400\ \mathrm{km/s})g,\quad
\rho=\rho_0(1+2g),\quad p=p_0(1+2g),\quad B_r=B_{r0}.
$$

Keep transverse components zero and set $C=1$ on the driven inflow wherever $g>0$, zero elsewhere. Thus the tracer denotes the entire injected parcel during the pulse. It is distinct from the excess mass flux over the unforced wind. Record both. Parallel inflow gives zero boundary tangential electric field and zero Poynting flux. The imposed kinetic and enthalpy fluxes power the disturbance. Recover the excess boundary mass and energy independently by time and solid-angle quadrature, including the gravitational term. For zero drive explicitly disable the tracer.

Run for 10,800 s, output every 60 s and repeat at 30 s. Sample the complete cap and fixed angles $0,15,25,30,35,40,45,60^\circ$. Compare zero drive, uniform drive, localized independent columns and the coupled cap. A tracer edge is a material marker. Require speed and jump checks before identifying a physical contact. A later specified moving magnetic driver must supply its own flux-compatible interior and mechanical work.

## 10. First release gate — repair the planar shock

### Frozen benchmark

Retain BDAY-PMHD01 through 04 and the original score. The domain is $[0,2\times10^9]$ m, the initial jump is at $7\times10^8$ m and the final time is 180 s. Fix the exterior states. Use the fixture's $\gamma=5/3$, CFL 0.35 and SI units $d=10^{-17}$ kg m$^{-3}$, $u=10^6$ m/s, $p_*=du^2$, $B_*=\sqrt{\mu_0p_*}$. Both shocks move at 2,600 km/s. The independently derived compression ratios are approximately 2.40233 and 2.53341. The contact moves at 550 km/s.

For each conserved component compare with the exact integral of the translated step over that cell, including a cut cell. Divide each error by its unit in $(d,du,du,du,B_*,B_*,p_*)$. Sum absolute component errors and weight by cell length divided by domain length. Keep the local maximum over components and cell centers farther than $1.6\times10^8$ m from the exact jump.

| Required check | Frozen acceptance criterion |
|---|---|
| Bounded and deep meshes | 400, 800, 1,600 and separately 1,600, 3,200, 6,400. Each successive profile error below 0.95 times the preceding error. Each finest error below 0.025. |
| Local profile | Finest deep-grid maximum strictly below 0.015 for every translating case. Publish field, position and side of worst error. |
| Position and pressure | Density midpoint within four cells on every level. Finest contact pressure defect at most $5\times10^{-13}p_*$. |
| Conservation and boundary | Every level within $3\times10^{-12}$ relative inventory residual and $3\times10^{-9}$ of field unit times domain length for exact boundary support. |
| Refusal | Uniform preservation, invalid density or pressure, rewind, no rejected-state change. |

### Diagnostic result, 17 December 2026

For the oblique and perpendicular shocks, respectively, the measured local orders $\log_2(e_N/e_{2N})$ are 0.369, 0.474 and 0.496, 0.498. A startup disturbance carried at downstream laboratory speed $v_{2x}=V_s(1-1/r_c)$ for compression $r_c$ should trail the shock by $(V_s-v_{2x})t$. The archived HLL peaks follow this trajectory. Their **density deficit** produces the largest scaled error in laboratory normal momentum. Section 10A quantifies this frame dependence and decomposes the gas and magnetic pressure changes.

### Diagnose before choosing a repair

Replay first-order HLL, second-order HLL, first-order HLLD and second-order HLLD at identical output times. Save error profiles at 0, 15, 45, 90, 135 and 180 s. Project outgoing perturbations onto local characteristic families where the eigenbasis is regular. Separate an initially face-aligned jump from a translated subcell initialization with exact averages. Check both directions and normal-field limits. Hold the original gates fixed.

The nominated release method is second-order HLLD with UCT. Other combinations identify causes. Contact resolution may preserve a higher peak even while integral errors shrink. The reviewer's HLLD estimates are risk indicators from a separate sketch. They cannot predict the outcome of the actual implementation.

### Disposition fixed before the first candidate run

**A local FAIL stops advancement of the dependent serial solver.** Record the failing row as FAIL and the candidate as EXPERIMENTAL. Keep P4 open and record blocked downstream qualification as SKIP with the failed predecessor. This applies to every frozen §10 test, the driven test in §9.3 and all mandatory §9.2 checks. The sudden-start local diagnostic has no release vote. Neither integrated convergence, higher resolution beyond the scored grid, nor a different combination in the matrix overrides a miss.

1. Preserve the first failed invariant, input and executable digests, all mesh profiles, wave branches, reconstruction, stage and CFL histories, and localized defect and ledger traces. Repeat on the same binary to check reproducibility.
2. Limit work on the failing path to diagnosis, repair and retesting. Independent oracles, mesh identities and archive tests may finish without claiming dependent success. Do not proceed to coupled serial qualification, controlled production, parallel qualification or any application release.
3. Use the phase, startup and piston experiments in §10A to distinguish initialization, boundary, wave-speed and reconstruction effects. Require a conservative, physically justified repair with its own negative test. Do not move the exclusion band, select a favorable phase or smooth the exported state.
4. Rerun the complete bounded and deep planar matrix and both piston histories after a repair. Unlock dependent work only when all mandatory rows pass on the same source and build. If no compliant repair is available, return to technical review with the open defect. A changed method or reference requires a versioned decision and a fresh qualification run. The historical failures stand.

## 10A. What moves with the downstream plasma

The original planar source and constants match their archived hashes. A read-only diagnostic evolved both shocks on all three deep meshes, starting each output time from the original initial condition. The 180 s scan covers the complete scored domain outside the original exclusion. All six maxima reproduce the archived values. The 90 and 135 s scans cover only 30 Mm on either side of the predicted material trajectory. They are diagnostics outside the final score.

| 6,400 cells at 180 s | Oblique | Perpendicular |
|---|---:|---:|
| Downstream speed in km/s | 1,517.72 | 1,573.72 |
| Predicted lag (Mm) | 194.81 | 184.73 |
| Measured lag (Mm) | 194.41 | 184.41 |
| Density $\Delta\rho/d$ | −0.0261 | −0.0105 |
| Momentum $\Delta(\rho v_x)/(du)$ | −0.03968 | −0.01655 |
| Energy $\Delta E/p_*$ | −0.0310 | −0.00245 |
| Thermal $\Delta p/p_*$ | $+1.66\times10^{-5}$ | +0.021266 |
| Magnetic $\Delta p_B/p_*$ | $-1.51\times10^{-5}$ | −0.021266 |
| Total $\Delta P_t/p_*$ | $+1.44\times10^{-6}$ | $-2.96\times10^{-8}$ |

At 180 s the peak normal velocity errors are below $4\times10^{-7}u$. In the laboratory frame $\Delta(\rho v_x)=v_{2x}\Delta\rho+\rho_{\mathrm{num}}\Delta v_x$. The first term alone gives −0.0396841 and −0.0165470 in units of $du$, within $7.4\times10^{-7}$ of the measured momentum errors. The laboratory momentum scaling amplifies an advected density deficit. Gas pressure is nearly unchanged for the oblique case. In the perpendicular case magnetic pressure offsets a gas pressure error. The latter admits coincident modes, so calling both peaks pure entropy waves would go beyond the evidence. Retain the laboratory score.

**Startup timing from the archived profiles.** For a disturbance generated at the moving front and carried at the exact downstream velocity, the inferred creation time is $t_g=t-(x_s-x_{\mathrm{peak}})/(V_s-v_{2x})$. At 6,400 cells the cell width is 0.3125 Mm. Recompute with unrounded positions and velocities in the profile summary identified in §19.

| Shock | $t_g$ from 90 s | From 135 s | From 180 s | One cell in relative travel time |
|---|---:|---:|---:|---:|
| Oblique | 0.404 s | 0.245 s | 0.374 s | 0.289 s |
| Perpendicular | 0.387 s | 0.504 s | 0.317 s | 0.304 s |

The three cuts on each branch trace the peak to the first half-second within one-cell timing resolution. This supports generation during startup under the advection hypothesis. It does not identify a particular update, rule out further emission or prove an HLLD outcome. Record every accepted and rejected attempt through at least the first 32 accepted steps and the first second, whichever ends later. Follow signed perturbations along the predicted material trajectory, compare the displaced initialization and both piston histories, and retain the full 180 s score. Less numerical diffusion can leave a sharper peak.

## 11. Independent verification of the multidimensional update

The following are **proposed** limits for approval before new production output is inspected. Existing stricter limits remain in force. Names below describe test families. Register their permanent identifiers with the test specification.

| Test family | Independent solution or invariant | Proposed release limit |
|---|---|---|
| Ring geometry | High-precision quadrature on stretched shells, polar caps and rotated axes. Sum to analytic solid angle and volume. | Relative error at most $10^{-12}$ on resolved positive measures. Exact zero at collapsed edges. Integer edge incidence cancels exactly. |
| Flux and CT | Arbitrary smooth $\Psi$, signed edge voltages and reverse orientation. Compare Stokes integrals. Repeat at both poles and rank seams. | Initial flux imbalance at most $10^{-13}$ of face scale. Subsequent drift at most $10^{-12}$ of the local scale defined below. |
| Balance | Constant pressure, uniform axial field, radial wind, then deliberately omitted curvature, magnetic tension or gravity. | Equilibrium-preserving run changes density, pressure, field and velocity by at most $10^{-10}$ of their scales over 10,800 s. Unsubtracted wind must converge. |
| Smooth waves | Torsional wave, oblique smooth advection and angular pressure pulse. Compare with exact linear waves or an independent solution. | Finest two refinement pairs show volume-weighted $L_1$ order at least 1.8 in smooth regions. |
| Piston and material | Exact sudden piston and independent smooth ramp, moving density contact, throughgoing tracer and zero-drive cap. | Shock speed and integrated work within 1% for both histories. Local error below 0.015 for the ramp, sudden wall peak diagnostic only. Correct ordering, no tracer outside $[0,1]$. |
| Inventory | Independent time integration of boundary inputs, heating and geometric impulses. Repeat across restart and MPI partition changes. | Algebraic closure within $10^{-10}$ of summed absolute operands. Independent smooth boundary quadrature within 0.1%. |

**Normalizations.** Use compensated sums. For CT drift compare the signed flux sum against its initial value, scaled by the initial sum of absolute face fluxes plus cumulative absolute time-integrated edge contributions with incidence multiplicity. Also require instantaneous imbalance within $10^{-10}$ of the maximum sum of unsigned face fluxes over the mesh and report its local fraction. An identically zero scale requires exact zero residual. For smooth variables use the prescribed background density, pressure, field magnitude and characteristic speed. Scale waves by their imposed amplitude.

**Fault controls.** Reverse a face, omit a curvature term, double an edge voltage on one cell, duplicate gravity work, remove transverse stress and corrupt a restart generation. Each must trip its named invariant even when the bulk energy happens to agree.

## 12. Tests that cannot pass by solving radial columns

### Propagate a known wave across both coordinate directions

Use a static, uniform medium with no gravity or heating and axial field $B_z$. In spherical coordinates $B_r=B_z\cos\theta$ and $B_\theta=-B_z\sin\theta$. For $z=r\cos\theta$ the linear outgoing torsional wave is

$$
\delta v_\phi=\epsilon v_A(R/r_{\max})\cos[k(z-v_A t)],
\qquad \delta B_\phi=-\sqrt{\mu_0\rho}\,\delta v_\phi .
$$

Use a full shell $r_0\le r\le 2r_0$, $r_{\max}=2r_0$, $k=2\pi/r_0$, $a=1.5v_A$ and compare after one period. Set $p=\rho a^2/\gamma$ while holding $B_z$ and $\rho$ fixed. Parallel propagation still pairs the slow and Alfvén speeds. The triple coincidence is isolated in §7. Apply the §11 order gate to this unequal-speed case alone for torsional convergence. Set incoming characteristics from the analytic wave. Run opposite amplitudes $\epsilon=\pm10^{-4}$ and repeat at half magnitude. Take the antisymmetric response divided by twice the positive amplitude. Demonstrate that residual nonlinear contamination is below one tenth of the measured discretization error. Compare phase, amplitude, polar regularity and integrated axial angular momentum, including the boundary torque.

### Test meridional induction and finite lateral motion

1. Translate a compact, smooth poloidal flux loop along the axis in the passive-field limit. Prescribe $v_z$ only for this kinematic induction test. With $\Psi(R,z,t)=\Psi_0(R,z-v_zt)$, integrate the exact face fluxes. Test both velocity signs, nonzero $B_\theta$ and passage near the axis. Require the smooth order and CT gates of §11.
2. In fully coupled MHD use the same $a=1.5v_A$ axial background. At constant density add a 20% Gaussian overpressure centered on the ring $(R,z)=(1.4,0.5)r_0$ with standard deviation $0.04r_0$. Compare at $t=0.1r_0/\sqrt{a^2+v_A^2}$, before boundary influence. An independent axisymmetric cylindrical finite-volume calculation uses different coordinates, flux discretization and mesh. Compare volume-averaged pressure, meridional momentum and magnetic perturbations in common physical bins.
3. On the predeclared **512 by 1,024** radial by angular ring mesh require each summed absolute difference below 3% of the corresponding reference perturbation norm, including the reference refinement bound. Require a nonzero lateral energy flux with the reference sign over preselected flanks. A radial-only mutant must miss at least one gate. Refine the independent calculation until its contribution is below 1%. If unavailable, record SKIP.

Use 64 by 128, 128 by 256 and 256 by 512 radial by angular cells for the smooth tests, with separate temporal refinement. Add resolution for the ring disturbance. Preserve identical physical comparison locations through remapping.

## 13. Identifying the shock, contact and sheath

### Track three different objects

**Compression.** Locate connected negative-divergence layers with rising total pressure along the upstream-to-downstream direction. Seed candidates from local maxima of $-\nabla\cdot\mathbf v$ with pressure increase across the stencil. Retain all candidates, including weak and merging ones. Repeat detection with half and double the predeclared width. Track the gradient-weighted center and a separate pressure midpoint. Artificial viscosity from the older radial code is unavailable here.

**Shock.** Fit a local surface to the connected ridge. For $r=r_s(\theta,t)$ use the outward unit normal proportional to $\mathbf e_r-(\partial_\theta r_s/r_s)\mathbf e_\theta$ and normal speed $V_s=\partial_t r_s/\sqrt{1+(\partial_\theta r_s/r_s)^2}$. A folded front requires a parametric representation or an unresolved flag. Compare centered and one-sided time fits against the mass-jump speed. Keep split, merged and missing tracks explicit.

**Material boundary.** Track the leading $C=1/2$ crossing, bracket it by 0.1 and 0.9, and verify its normal speed against the material flow. A threaded contact requires continuity of normal field, tangential electric field and stress, with vanishing cross-interface mass flux in its frame. Record the measured jump and mixing width. A tracer edge alone does not certify a contact.

### Fast-shock admission

Rotate to the local normal. Set $u_i=V_s-\mathbf v_i\cdot\mathbf n$ for an outward shock overtaking the wind. Require $u_1>c_{f1}$, $c_{f2}>u_2>|v_{An,2}|$, $1<\rho_2/\rho_1<4$ and positive $\Delta\ln(p/\rho^\gamma)$. Treat characteristic equality, switch-on limits and unresolved intervals separately. Compute $\theta_{Bn}$ from $|\mathbf B_1\cdot\mathbf n|/|\mathbf B_1|$.

Use four quiet cells outside the layer and an independent six-cell fit after a one-cell gap, on each side. Neither fit may cross another layer. Test the full jump $[F_n-V_s U]=0$, including transverse momentum and induction, and continuity of $B_n$. Retain the 5% resolved-profile screen relative to the larger flux operand on each side. Where a component vanishes by symmetry, require its exact symmetry or a separately frozen absolute bound. Independent ideal jump roots require $10^{-8}$ relative agreement. Never replace the simulated downstream plasma with a jump reconstruction.

Integrate the moving sheath with cut-cell fractions and boundary speeds. Require both one-sided fits, all branch decisions and shock/contact separation to survive mesh and cadence variation before supplying a patch. A missing or ambiguous side blocks that interval.

## 14. Plasma archive and SEP coupling

Appendix C specifies the file format and Appendix D gives the integration sequence. The generic writer produces plasma fields. The track and line products are optional until their consumer requires them.

### Contract for an accepted epoch

| Record | Required fields and checks |
|---|---|
| Header | Schema, source and executable hashes, configuration, coordinate triad, handedness, SI units, epoch, elapsed SI seconds, step interval, grid and predecessor digests. |
| Volume and faces | Coordinates, exact measures, mass, momenta, energy, $\rho C$, face fluxes, toroidal flux, recovered primitives, heating, divergence and validity masks. Include both sides of tracked discontinuities. |
| Surfaces | Persistent identifiers and parents, time bracket, position, normal, normal speed, compression, obliquity, entropy and jump residuals, stencil variation, contact and shock confidence separately. |
| Ledger | Initial and final inventories, face transfers, external work, sources, geometric impulses, rejected attempts, fallback map, clock and restart generation. |
| Line export | Material label, arclength, HCI position and tangent, cross-section, flow and field, smooth divergence, intersections, observer side and validity interval. |

Only publish complete epochs. Use checksummed immutable chunks and a final manifest. A truncated file, stale epoch, mismatched grid or rejected step cannot enter the next consumer. Reconstruct the fields from common fluxes. Preserve the sign of magnetic polarity when assigning streaming directions.

### Future snapshot consumption, subject to separate authorization

After separate authorization, Stage 4 may only read sealed files after the solver exits. Use the same archived bytes for every particle arm. The consumer must neither link the MHD evolution library nor start it, request new epochs or modify a producer state. Test with the executable absent. Missing support means SKIP. Corrupt or stale files mean ERROR.

Trace $d\mathbf x/ds=\mathbf B/|\mathbf B|$ in three physical components. Check against analytic straight and helical lines. Carry the flux-surface label and advected footpoint, including azimuth. Verify flux transport and $A_{\mathrm{tube}}|\mathbf B|$ for a narrow resolved tube. A field null, current-sheet ambiguity, unsupported rotating footpoint or unresolved multiple intersection ends the relevant interval. Use signed-distance coordinates for side-preserving interpolation. Split the transport step at each supported shock or observer crossing. Never average the two plateaus across a moving jump.

For a stationary observer split time integration at moving mesh faces and shocks. Integrate the reconstructed spectrum over exposure, detector response and spacecraft trajectory. Preserve missing samples. A cell-center jump can bias the rise time even when a nested mesh gives the same crossing.

Use the existing Parker calculation for first deterministic controls. Its smooth $d\ln p_{\mathrm{part}}/dt=-\nabla\cdot\mathbf v/3$ excludes the shock jump when the acceleration operator handles that jump. Count each seed once from the shock-relative incident flux through the intercepted area. Explicitly distinguish seed fraction from net escape fraction. Preserve both outward and returning particles across a two-way handoff with a single owner and energy receipt.

Native acceptance requires linked AMPS execution and independent focused transport comparisons using `fte-mfp` or `fte-dmumu` as appropriate. Unsupported downstream or handoff capability retains its refusal. Magnetic-field evolution supplies large-scale plasma. The scattering spectrum and active wave feedback require their own qualification.

## 15. Event admission and comparison with observations

### Independent constraints on the plasma

The controlled wind begins at $2.5R_\odot$. It cannot date shock formation below that radius. A physical run that claims an earlier start requires an admitted lower-coronal volume or a new inner boundary treatment with validated incident characteristics and an independently established prehistory. An inward continuation of a LASCO fit is insufficient.

| Input | Role in admission | Reason to withhold a claim |
|---|---|---|
| SOHO/LASCO C2 and C3 images | Recover observation times, viewing geometry and angular extent. Forward-model line-of-sight Thomson brightness from electron density. Distinguish leading compression from ejecta. | A projected edge alone is ambiguous. Retain masks, calibration, alternative surfaces and withheld images. |
| Wind and Cassini radio spectra | Align receiver clocks using source-dependent light travel. Check plasma-frequency density under both fundamental and harmonic interpretations. | Frequency lacks a unique emission site. Arrival-time overlap alone cannot identify a shock patch. |
| Magnetograms, wind and independent plasma volume | Constrain magnetic topology, composition, density, temperature, heating and orientation. Compare characteristic speeds and mapped footpoints. | Missing parent fields, missing history or unresolved line connection blocks event use. |
| ACE, Wind, SOHO and, farther out, NEAR plasma or field data as available | Test independent shock arrival order, normals, upstream field, compression and sheath thickness at actual spacecraft locations. | Respect cadence, held samples, gaps, timing ambiguity and longitude. Preserve spacecraft-specific shock masks. |

**Present evidence.** The last withheld LASCO fixed-background comparison leaves approximately 0.999 of the measured brightness RMS as residual for the carried test columns. A common radio window supplies timing constraints, without a unique association. These records justify model development. They leave the event input gate open. A published 3-D Bastille Day eruption calculation [7] is a comparison candidate if its volume data and conventions can be obtained.

### Freeze before running the physical case

Pin data bytes, native headers, transformations, observation selection, event clocks, driver, background, scattering, seed fraction, model alternatives and interpretation gates. Preserve solar-emission time separately from image and radio reception and the in-situ spacecraft clock. Keep the optical prefix from 10:44:52.545 to 11:33:43.337 and proposed continuation through 12:38:04.302 solar UTC on 14 July 2000 as historical candidates. Freeze the absolute time conversion in the input manifest.

SEP spectra already examined in development are retrospective evidence. Do not tune the corona or release law on their residuals. A confirmatory score requires independent data and a separately reviewed statistical contract.

If admitted, continue first to 18:00 UTC on 14 July, then through each observed shock passage and finally to 17 July at 14:37 UTC. This requires a larger grid and an outer-boundary test, initially comparing 3 and 4 AU with matched interior resolution. Track particles that travel beyond the detector and scatter back. Compare hourly differential spectra and integral intensities above 10, 30 and 100 MeV against eligible GOES and ACE products with their own response and coverage. Do not infer magnetic connection during a cloud passage from a Parker spiral alone.

## 16. Deciding whether a plasma history is fit for particles

### Numerical uncertainty precedes interpretation

For the controlled cap use logarithmic radial faces and uniform $\theta$. Start with $256\times64$, $512\times128$ and $1024\times256$ on the hemisphere. Cover the full driven interval. Repeat with changed face phases, including $769\times193$, so surfaces and observation points do not always meet common faces. Compare at common physical coordinates, separately halving timestep and output cadence. Repeat the deciding run with extended radial support. Keep the physical mask fixed and also publish the union of unsupported intervals.

For the primary controlled comparison require the last two levels to agree within 1% in front and contact radii, 2% in normal speed and compression, $2^\circ$ in obliquity and 3% in each integrated sheath inventory. Require separation to exceed the combined extraction widths and location errors. Report both the inferred separation and its error in meters. A small percentage of heliocentric radius can exceed the entire sheath thickness. Require thickness itself stable within 5%. Score once both surfaces are resolved. Report earlier unresolved times explicitly, including uncertainty in first formation. If no interval qualifies, release no coupled case.

Measure the sheath budget over moving boundaries with the flux $F_n-V_b U$ for boundary speed $V_b$. Include lateral flux, heating, gravity in the momentum balance and geometric sources. Sum the same face ledger over a fixed 35-degree sector as a separate check. Require the unsplit fixed-sector ledger to close to $10^{-10}$ and the independently remapped moving-volume balance to 1% of absolute transfers including inventory terms. A nonzero transverse effect must survive this remapping uncertainty.

Use changes relative to the finer value on positive quantities. For zero or nearly zero signals carry an absolute uncertainty with a predeclared scale, or leave the coordinate unresolved. For every claimed physical difference require the interval including numerical and extraction errors to exclude zero. Report mesh, timing, stencil and boundary shifts separately and use their conservative sum unless joint refinement supports a tighter bound.

### Particle comparison on the identical stored prefix

Fork passive transport (R0), continued shock work on existing particles (R1), and shock work plus new seeds (R2). Include R0 with R1 scattering held fixed, and a fresh-only replay. In prescribed linear transport require R2 to equal R1 plus fresh particles within the numerical ledger tolerance. Keep energy gained at the shock, cooling, downstream storage and escape separate.

Carry forward the existing SEP release contract. Require 5% transient accuracy, 1% interface and depth stability, detector integration within $10^{-8}$ relative on analytic controls, numerical intensity shifts within 1% of fine peak per contribution and 3% combined, and timing within five minutes. Compare Parker with focused transport to 5% of band peak and one five-minute bin, and to 5% of each focused calibration count. Require test-particle energy fractions at most 1% per interval and cumulatively. Report unresolved bands separately. These limits cannot establish an observational fit.

## 17. Implementation order, resource budget and evidence

| Stage | Accountable work | Release evidence |
|---|---|---|
| 0 · Contract | External technical review and separate owner decision | Record exception scope and exclusions, frozen tests, interfaces and independent derivation. |
| 1 · Independent foundations | Planar repair, geometry, independent references and archive checks | Reproduce historical failures. All §10 and mandatory §9.2–9.3 rows must pass before Stage 2. On failure follow the stop rule in §10. |
| 2 · Serial solver | Fluid and magnetic updates share one face and edge contract. Independent reviewer controls acceptance. | Sections 11–12 including pole, equilibrium, wave, transverse force, rollback and fault tests. |
| 3 · Controlled release | Serial verification wind, cap inflow and tracker within §3.5 | Matched columns, coupled cap, §13 extraction and §16 stability. Separate approval for parallel extension. |
| 4 · Future reader | Separately authorized snapshot-only consumer and transport checks | No solver symbols or process, archive round trip and supported particle return. |
| 5 · Campaign | Event analyst and independent scorer | Separate admission, frozen input manifest and signed review of releases and limitations. |

### Cost the actual update before committing to a campaign

The finest initial cap grid has 262,144 cells. At a planning allowance of 512 bytes per cell for state, stages, faces and scratch space, the field arrays require about 128 MiB before halos and output. A raw 16-double record per cell is 32 MiB per cut. At 181 one-minute cuts it is 5.66 GiB, excluding face arrays, metadata and checkpoints. Check both free space and peak resident memory.

At the base $\Delta r\simeq5.1$ Mm and $r_0\Delta\theta\simeq10.7$ Mm. An illustrative estimate using 2,500 km/s in both directions gives roughly 0.48 s per step at CFL 0.35, about 22,400 steps and 5.9 billion cell steps for three hours. This is sizing arithmetic. Measure a 200-step pilot including the driven state and I/O, then project elapsed time using observed steps per simulated hour and measured full-step throughput. Include retries and both Runge–Kutta stages.

Build serial first. If the parallel extension is authorized, compare one and four MPI ranks, changing partition boundaries through the driver and shock. Assign each global face and edge one writer, exchange signed results, reduce the timestep and failure flags collectively and commit only on global success. Require identical masks and ownership, full ledgers within §11 limits and normalized field differences within $10^{-10}$ on short deterministic controls. Benchmark OpenMP separately.

## 18. Decisions for external reviewers

### What would change the recommendation

1. **Symmetry.** Is a controlled cap sufficient to isolate transverse effects? Which independent measurements could establish the axis and line connection for a later event calculation? If the answer depends on longitude, retain the controlled solver and require a 3-D event history.
2. **Driver.** Does a finite inflow and a separately verified moving piston answer the intended physical question? If measured ejecta stresses or topology are essential, require a magnetic driver with explicit interior data before interpreting the sheath.
3. **Closure.** Are ideal single-fluid MHD and the stated verification heating adequate for the controlled interval? Identify where conduction, additional pressure components or a separate thermodynamic solution become essential.
4. **Numerics.** Are the energy and CT updates compatible through near-zero normal field, axis crossings and fallback? Which independent benchmark would distinguish a low-pressure energy error from physical shock heating?
5. **Physics release.** Are the jump, contact and thickness bounds sufficient for a line to receive a downstream state? Require an explicit alternative test for any proposed replacement before production output is inspected.
6. **Observational scope.** Which inputs remain independent after the existing comparisons? Identify missing metadata or volume fields that require withholding event claims even if every controlled check passes.

### Reporting and failure rules

**PASS** means the declared criterion was evaluated and met. **FAIL** means an evaluated miss, including an uncertainty interval straddling a required bound. **ERROR** denotes a build, integrity, parser or execution failure. **SKIP** means required data, capability or qualification was unavailable. Preserve the first failed invariant and all blocked dependencies. No aggregate score may conceal a failed component. A controlled PASS carries no event verdict.

Use standalone CTest for the controlled library. A separately authorized SEP integration must register its bounded cases in the SEP orchestrator with expected rows in the long-runner configuration. Keep the convergence matrix, independent solutions and physical campaign separately selectable. Include exact build and replay commands, hashes of all source inputs and data, configuration, compiler and flags, executable, process layout, wall time, peak memory, logs, metrics and failure traces. Restart, interrupted output and a rejected epoch are mandatory negative controls.

**Requested disposition.** Use the review table in Appendix F to record the recommendation on the limited exception in row 01 and the proposed tests. The owner alone can authorize the offline serial work. Further parallel, linked-reader, transport and event releases require distinct decisions. No review response changes the standing restriction by itself.

## 19. References and reproducible evidence

### Numerical methods and solar application

[1] T. Miyoshi and K. Kusano (2005). [A multi-state HLL approximate Riemann solver for ideal magnetohydrodynamics](https://doi.org/10.1016/j.jcp.2005.02.017). Journal of Computational Physics 208, 315–344. HLLD construction and the zero-normal-field limit.

[2] C. R. Evans and J. F. Hawley (1988). [Simulation of magnetohydrodynamic flows — A constrained transport method](https://doi.org/10.1086/166684). The Astrophysical Journal 332, 659–677. Staggered magnetic-flux evolution.

[3] T. A. Gardiner and J. M. Stone (2005). [An unsplit Godunov method for ideal MHD via constrained transport](https://doi.org/10.1016/j.jcp.2004.11.016). Journal of Computational Physics 205, 509–539. Compatibility of induction and multidimensional fluxes.

[4] A. Mignone and L. Del Zanna (2021). [Systematic construction of upwind constrained transport schemes for MHD](https://doi.org/10.1016/j.jcp.2020.109748). Journal of Computational Physics 424, 109748. Consistent upwind edge electromotive forces.

[5] A. Mignone (2014). [High-order conservative reconstruction schemes for finite volume methods in cylindrical and spherical coordinates](https://doi.org/10.1016/j.jcp.2014.04.001). Journal of Computational Physics 270, 784–814. Curvilinear volume moments and reconstruction.

[6] J. M. Stone, K. Tomida, C. J. White and K. G. Felker (2020). [The Athena++ adaptive mesh refinement framework](https://doi.org/10.3847/1538-4365/ab929b). The Astrophysical Journal Supplement Series 249, 4. Conservative angular momentum and curvilinear MHD.

[7] T. Török et al. (2018). [Sun-to-Earth MHD simulation of the 14 July 2000 “Bastille Day” eruption](https://doi.org/10.3847/1538-4357/aab36d). [Open manuscript](https://arxiv.org/abs/1801.05903). Event context and a possible independent 3-D comparison.

[8] P. L. Roe and D. S. Balsara (1996). [Notes on the eigensystem of magnetohydrodynamics](https://doi.org/10.1137/S003613999427084X). SIAM Journal on Applied Mathematics 56, 57–67. Repeated characteristic speeds and regular eigenvector representations.

[9] E. N. Parker (1965). [The passage of energetic charged particles through interplanetary space](https://doi.org/10.1016/0032-0633(65)90131-5). Planetary and Space Science 13, 9–49. Isotropic transport and adiabatic energy change.

[10] R. Lionello, J. A. Linker and Z. Mikić (2009). [Multispectral emission of the Sun during the first whole Sun month](https://doi.org/10.1088/0004-637X/690/1/902). The Astrophysical Journal 690, 902. Physical energy transport in coronal modeling.

[11] N. J. Kong, J. J. Payne, J. Zhu and A. M. Johnson (2024 manuscript). [Saltation Matrices. The Essential Tool for Linearizing Hybrid Dynamical Systems](https://arxiv.org/abs/2306.06862). First variation across a moving event surface. Appendix D derives the special case for continuous position and a discontinuous fluid velocity.

### Evidence retained from revision 2

The implementation inventory uses AMPS revision `1dfd438956573b8a6c1a6e4e0f576d3069299258`. The planar run, cap columns and stored proton energies are historical development results. They were evaluated before this general library was proposed. The historical profile probe used GCC 9.4.0, C++17, one process and three independent output times per shock per mesh. No calculation of the proposed production solver is represented here.

| Record from the December 17 review | SHA-256 of the original bytes |
|---|---|
| Draft 2 Markdown | `ebe41ddf2970a4a5cb91cc049e6988eb9d9b4ca7b841eeb493dad7244c0bbf1d` |
| Baseline numerical extracts | `df514fe548073b93a078a023824862da173095372366cc256ea13ecab3eea309` |
| Profile summary | `1f4699ca8e95bce2c4e40bdf61427d3503a1aea3aa520a32934f39477db8de55` |
| Diagnostic sample table | `eaf400746d01675b6959492f48b127ac5da5980a101c66a92bc0b7a669c7942f` |

The earlier implementation is documented under `srcSEP/validation/physics/` in `BASTILLE_PLANAR_MHD.md`, `BASTILLE_PISTON_CAP_COLUMNS.md`, `BASTILLE_COMPRESSION_TRACKS.md` and `BASTILLE_PISTON_SEP.md`. The regional restriction is in `src/models/sep_corona_swcme/docs/CROSS_RAY_EVOLUTION_SCOPE.md` and `BG3D4_CODEX_REVIEW_AND_CORRECTIONS.md` §6. These paths identify the historical evidence. Sections 1 and 10A reproduce the deciding measurements in this document.

## Appendix A. Numerical implementation contract

These choices define a reproducible first implementation. The independent verifier owns different code and quadrature. Preserve the distinction between measured results in §§1 and 10A and all proposed acceptance tests.

### A1. Public interfaces and state transitions

Implement these symbols or document a one-to-one mapping before parallel development. This sketch specifies signatures and ownership. Supply the ordinary includes, definitions and error plumbing in the implementation.

```cpp
#include <cstdint>
#include <string>
#include <variant>
#include <vector>

namespace AMPS::MHD {
enum class Code { ok, invalid_input, unsupported, missing_coverage,
                  corrupt, singular, nonphysical, retry_step, exhausted,
                  generation_conflict, io_failure };
struct Error { Code code; std::string operation, detail;
               std::uint64_t epoch, index; int stage; };
template<class T> using Result = std::variant<T, Error>;
struct Vec3 { double x, y, z; };
struct Primitive { double rho, p; Vec3 v, B; std::vector<double> fraction; };
struct Source { Vec3 force_N_m3; double heating_W_m3; };
struct FaceInput { Primitive minus, plus; double Bnormal_T, face_speed_m_s; };
struct Solution;
struct Trial;
struct Mesh;
struct Config;
struct FaceFlux;
struct SamplePoint;
struct BoundaryPoint;
struct BoundaryState;

struct Problem {
    virtual ~Problem() = default;
    virtual Result<Primitive> initial(const SamplePoint&) const = 0;
    virtual Result<double> psi_Wb(const SamplePoint&) const = 0;
    virtual Result<double> potential_J_kg(const SamplePoint&) const = 0;
    virtual Result<Source> source(const SamplePoint&, const Primitive&) const = 0;
    virtual Result<BoundaryState> boundary(const BoundaryPoint&,
                                           const Primitive&) const = 0;
};
Result<Mesh> build_mesh(const Config&);
Result<Solution> initialize(const Config&, const Problem&);
Result<FaceFlux> solve_face(const FaceInput&, const Config&);
Result<Trial> propose(const Solution&, const Problem&, double dt_s);
Result<Solution> commit(Solution&&, Trial&&);
}
```

Complete the forward-declared types before instantiating any result objects. `BoundaryState` contains the imposed incoming characteristic data, tangential electric field, conductor speed, magnetic normal flux policy and provenance. Define `SamplePoint` with time, physical center/face coordinates, inertial position, local orthonormal basis, metric and global index. `BoundaryPoint` adds the outward unit normal and side. Const callbacks are pure, including on rejected attempts. The zero-field and gravity-free problems return zero for the appropriate fields. The base potential is static. A supplied non-potential force density contributes $\mathbf v\cdot\mathbf f$ to the energy source. The solar gravity already in §4 stays out of this callback.

`Solution` holds generation, accepted physical time, immutable mesh and run identities, conserved arrays, authoritative magnetic fluxes, tracer masses and compensated ledgers. `Trial` holds its parent generation and identity, candidate state, residuals and diagnostic counters. Validate generation and all storage before moving anything. Commit is a no-allocation swap after validation. A failed commit must leave the caller's state usable. Discard a failed trial including boundary accumulators. No global singleton in the library.

### A2. Mesh, storage and reconstruction

Use binary64 arithmetic without fast-math, checked size products, zero-based global indices and two ghost layers. Physical cells have $0\le i<N_r$, $0\le j<N_\theta$. The angular index varies fastest, $k=iN_\theta+j$. Each field has its own contiguous vector. Keep face and edge data at their native locations.

| Quantity | Physical shape | Meaning and units |
|---|---|---|
| `mass, pr, ptheta, lz, etot, tag_mass[q]` | $N_r\times N_\theta$ | kg, kg m/s, kg m/s, kg m²/s, J and kg. Each tag is individually bounded and may overlap unless marked exclusive. |
| `flux_r` | $(N_r+1)\times N_\theta$ | Wb, oriented toward increasing radius |
| `flux_theta` | $N_r\times(N_\theta+1)$ | Wb, toward increasing colatitude |
| `flux_phi` | $N_r\times N_\theta$ | Wb through one meridian, positive along azimuth |
| `emf_phi` | $(N_r+1)\times(N_\theta+1)$ | V, integrated along the azimuthal ring |
| `Fr, Ftheta` | Associated face arrays | Area-integrated rates of change of every conserved fluid variable, plus face induction flux densities and UCT coefficients |

For the Cartesian test specialization use unit area, signed Cartesian momenta, uniform shared $B_x$ and cell-integrated $B_y,B_z$. No spherical force or ring lever arm. An effectively one-dimensional radial solar run still uses shell volumes, radial stress sources and the ring measures.

1. Compute exact volumes and face measures from §5, store regular coordinate moments and validate monotone positive radii. Use radial volume coordinate $r^3/3$ and angular volume coordinate $-\cos\theta$ for mean-preserving slopes. Use metric moments for face means. Verify centroids with independent quadrature. For smooth initialization and volume sources use at least two Gauss points per transformed direction. Use exact cut fractions at prescribed discontinuities.
2. Obtain face-normal fields from flux and area. At a cell center interpolate the two bracketing $r^2 B_r$ and $\sin\theta B_\theta$ moments with actual face separations, then divide by the metric at the positive-area centroid. Obtain $B_\phi$ from the meridian mean and the regular near-axis moment $B_\phi/R$. At a collapsed pole use even or odd limits and exact zero edge circulation. Reconstruct regular axial fields in cylindrical components near the poles. A uniform axial field must pass a dedicated pole test. If the simple two-face reconstruction misses that test, use the flux-function moment reconstruction in C4, preserving every face integral.
3. Use $\int\rho R v_\phi\,dV$ to recover rotation. Near the pole use the ratio of angular momentum to $\int\rho R^2\,dV$ for angular rate. Subtract $\int\rho\Phi\,dV$ with identical density moments in energy recovery and equilibrium initialization. Evaluate $p=(\gamma-1)(E-\rho v^2/2-B^2/(2\mu_0))$ after dividing by volume. Track the minimum ratio of internal to total positive energy and any cancellation. Stop on failed positivity. Do not introduce an entropy switch without a separate conservation analysis.
4. On each smooth patch use a linear polynomial about the metric centroid. For the monotonized central limiter take minmod of twice the left divided difference, the central secant and twice the right divided difference. Opposite signs give zero. For equilibrium runs limit the deviations from the analytic profile. Evaluate both sides at the same face, rotate to the local basis, replace reconstructed normal fields by their common face value and recompute energy. Near a shock use one-sided monotonicity. Use bounded scalar mass fractions with the Riemann mass flux as carrier.
5. A static mesh uses midpoint face means at second order. Use the same quadrature for stresses, induction, torque and potential energy, retaining exact areas. The torque is the flux of azimuthal momentum times face lever arm integrated with the correct weight. At every interior and boundary face add $\Phi_f$ times the numerical mass flux to the gas-plus-magnetic energy flux once. Use the same quadrature on both sides of a shared face. For equilibrium subtraction use $L_h(U)-L_h(U_{\mathrm{eq}})$ for the complete spatial operator, including boundary terms. Store the reference correction as its own ledger term, measure its decay under refinement, and keep the unsubtracted test. A forced boundary uses the unforced equilibrium only in the reference operator.

### A3. Face solver in a local frame

Implement a pure face kernel with variables in the order $(n,t_1,t_2)$ and $b=B/\sqrt{\mu_0}$ **only inside this derivation**. The conserved density is $(\rho,\rho\mathbf v,E,\mathbf b)$, $u=v_n$, $P=p+b^2/2$. Use a single $b_n$ for both states. The stationary normal flux in these variables is

$$
F=(\rho u,\ \rho u\mathbf v+P\mathbf n-b_n\mathbf b,\
      (E+P)u-b_n\mathbf v\cdot\mathbf b,\ u\mathbf b-b_n\mathbf v).
$$

Convert induction flux back to tesla m/s at the API boundary. For the translating Cartesian wall solve in the face frame with speed $w$. Transform fluxes back to the inertial control volume with $G_\rho=F'_\rho$, $\mathbf G_m=\mathbf F'_m+w\mathbf n F'_\rho$ and $G_E=F'_E+w F'_{m,n}+w^2F'_\rho/2$. For tangential field use the relative induction flux. The 1-D normal field is fixed. This control does not authorize a moving spherical mesh.

Take $S_L=\min(u_L-c_{fL},u_R-c_{fR})$, $S_R=\max(u_L+c_{fL},u_R+c_{fR})$. Use the exterior state for a supersonic fan. Otherwise the two-wave HLL flux is

$$
F_{\mathrm{HLL}}=\frac{S_RF_L-S_LF_R+S_LS_R(U_R-U_L)}{S_R-S_L}.
$$

For the five-wave HLLD candidate [1] define $A_K=\rho_K(S_K-u_K)$, $K=L,R$. In formulas below an asterisk denotes an intermediate state. Compute

$$
S_M=\frac{A_Ru_R-A_Lu_L+P_L-P_R}{A_R-A_L},\quad
P^*=P_K+A_K(S_M-u_K),\quad
\rho_K^*=\frac{A_K}{S_K-S_M}.
$$

Check both evaluations of $P^*$ and store their common value. With $D_K=A_K(S_K-S_M)-b_n^2$ use

$$
\begin{aligned}
\mathbf v_{tK}^*&=\mathbf v_{tK}-\frac{b_n(S_M-u_K)}{D_K}\mathbf b_{tK},\\
\mathbf b_{tK}^*&=\mathbf b_{tK}\frac{A_K(S_K-u_K)-b_n^2}{D_K},\\
E_K^*&=\frac{(S_K-u_K)E_K-P_Ku_K+P^* S_M+
 b_n(\mathbf v_K\cdot\mathbf b_K-\mathbf v_K^*\cdot\mathbf b_K^*)}{S_K-S_M}.
\end{aligned}
$$

The normal velocity is $S_M$. Set $h_K=\sqrt{\rho_K^*}$, $\sigma={\mathrm{sign}}(b_n)$, $\epsilon_L=-1$, $\epsilon_R=+1$ and $S_K^*=S_M+\epsilon_K|b_n|/h_K$. Across the two rotational waves use

$$
\begin{aligned}
\mathbf v_t^{**}&=\frac{h_L\mathbf v_{tL}^*+h_R\mathbf v_{tR}^*
                    +\sigma(\mathbf b_{tR}^*-\mathbf b_{tL}^*)}{h_L+h_R},\\
\mathbf b_t^{**}&=\frac{h_L\mathbf b_{tR}^*+h_R\mathbf b_{tL}^*
                    +\sigma h_Lh_R(\mathbf v_{tR}^*-\mathbf v_{tL}^*)}{h_L+h_R},\\
E_K^{**}&=E_K^*+\epsilon_K h_K\sigma
       (\mathbf v_K^*\cdot\mathbf b_K^*-\mathbf v^{**}\cdot\mathbf b^{**}).
\end{aligned}
$$

Select the state spanning zero by ordered speeds $S_L,S_L^*,S_M,S_R^*,S_R$. Apply the Rankine–Hugoniot flux increment $S(U_{\mathrm{after}}-U_{\mathrm{before}})$ across each traversed wave starting from the corresponding exterior side. Zero-speed jumps must give identical limiting fluxes to roundoff. At $b_n=0$ use the two distinct star states separated by $S_M$ and omit the rotational solve. For near coincidence classify each denominator against $64\epsilon_{\mathrm{mach}}$ times the sum of magnitudes of its same-unit terms. Use the documented analytic limit where defined, otherwise flag the face and use HLL with a consistent edge reconstruction. Reject a singular HLL fan. Do not zero a small physical field in the archived state. Test both signs, both normal orientations, limiting equal states and the pressure-balanced translating contact.

### A4. Shared-edge induction and step ordering

Use a right-handed $(r,\theta,\phi)$ basis at the edge. Thus $F_r(B_\theta)=-E_\phi$, $F_\theta(B_r)=E_\phi$, $F_r(B_\phi)=E_\theta$ and $F_\theta(B_\phi)=-E_r$. The signs refer to the physical electric field before multiplication by edge length. Construct **one** voltage shared by the four incident faces. Store no independently evolved cell-centered poloidal field.

For an implementable reference take [4, manuscript version 2](https://arxiv.org/abs/2004.10542v2), equations 29–35 and 38–45, §5.2. Use its UCT-HLLD coefficients from the **same fan** as the fluid flux. Apply the transverse interpolations in physical directions $x=r,y=\theta$ after rotating to the edge basis. The contribution from the $x$ fan reconstructs $-v_x B_y$ plus dissipation of $B_y$ across $x$. The $y$ fan contributes $+v_y B_x$ minus dissipation of $B_x$ across $y$. Use the two parallel-face averages of the upwind and diffusion coefficients as in equations 34–35. At a vanishing normal field use the matching three-wave induction limit. For HLL the left and right weights are $s^+/(s^++s^-)$ and $s^-/(s^++s^-)$, with $s^+=\max(0,S_R)$ and $s^-=\max(0,-S_L)$. Dissipation multiplies the right-minus-left field jump by $s^+s^-/(s^++s^-)$. Do not add a second copy of face dissipation. Apply the spherical metric only to the assembled physical voltage. Check constant states, both one-dimensional limits, a four-state corner and a field loop against a separately coded reference. An edge touching a fallback face recomputes a compatible HLL stencil. Propagate solver changes to common faces and incident edges until consistent or reject the stage.

```text
advance(accepted, stop):
    dt = min(CFL bound, source bound, next input knot, next output, stop) as durations
    for attempt = 0..8:
        make a fresh trial from the unmodified parent
        K0 = spatial_operator(parent, t)
        Y  = parent + dt*K0                # fluid integrals and magnetic fluxes
        validate Y, fill ghosts at t+dt, recompute CFL and source bounds
        K1 = spatial_operator(Y, t+dt)
        Z  = (parent + Y + dt*K1)/2
        audit Z and ledger using dt*(K0+K1)/2
        on collective success: swap, increment generation, then publish
        on retryable failure: destroy trial, halve dt and retry
        on invalid data or exhausted retries: preserve parent and stop
```

The spatial operator fills ghost data, recovers primitives, reconstructs states, solves faces, builds edge voltages, integrates geometric and physical sources, then differences fluid fluxes and curls magnetic voltages. Rebuild affected fluxes before any dependent cell commits. A step with no positive representable duration is an error. Freeze all input and output knots and land on their exact declared times.

## Appendix B. Problem packs, decks and coronal applications

### B1. Configuration rules

Use one strict UTF-8 key–value file for the standalone driver. Read one assignment per line, strip leading and trailing ASCII whitespace, allow blank lines and whole-line `#` comments. Names are case-sensitive. Decimal numbers use a period and optional exponent. Preserve the input bytes and a canonical resolved representation. Reject duplicates, unknowns, fractional counts, out-of-range values, NaNs, infinities, extra tokens and unit mismatches. All dimensional fields carry their units in the name. Do not inherit ambient values from an SEP deck. The separate AMPS deck in D2 uses its existing parser.

The first complete controlled input below is a **proposed file** for the new executable. It is intentionally separate from current runnable AMPS inputs. Problem version 1 fixes the formulas, constants and profiles in §§7–9. Use the permeability in §4, record its numerical value in SI and assert it against the reference build. No solar package implicitly chooses a particle seed, observer or scattering law.

```ini
schema=amhd-run-1
problem=solar-cap-1
geometry=spherical-axisymmetric
frame=controlled-inertial
r_min_m=1739250000
r_max_m=34785000000
r_spacing=log
theta_min_rad=0
theta_max_rad=1.5707963267948966
nr=256
ntheta=64
gamma=1.6666666666666667
gravity=point-mass
gm_m3_s2=1.3271244e20
heating=steady-wind-1
rho0_kg_m3=1e-14
u0_m_s=600000
alfven0_m_s=200000
inner=driven-superfast
outer=outgoing-superfast
lower_angle=axis
upper_angle=equator-reflect
drive=localized
pulse_duration_s=3600
pulse_delta_u_m_s=1400000
pulse_gain=2
core_angle_rad=0.4363323129985824
edge_angle_rad=0.7853981633974483
transport=full
solver=hlld
reconstruction=mc
induction=uct-hlld
integrator=ssprk2
balance=steady-wind-1
cfl=0.35
max_halvings=8
start_s=0
stop_s=10800
output_stride_s=60
checkpoint_stride_s=1800
```

Implement the listed keys exactly. In §9.4, both density and pressure use the multiplier $1+Gg$, where $G$ is the dimensionless `pulse_gain`. At $G=2$ and $g=1$ both reach three times their undriven values. Reject the obsolete density-only name and test the two peak ratios independently of the velocity increment. The following controls change only the named keys of the cap problem. Hash their complete resolved decks. The inertial triad of `controlled-inertial` is the identity. Its time origin is a synthetic zero used solely in verification. The hemisphere is a sector with prescribed boundary parity. Reject its use as an Earth-centered event solution.

| Run | Explicit change relative to the card | Comparison |
|---|---|---|
| Wind | `drive=none`, all driver terms and tag injection vanish | Prescribed state with and without `balance=none`. Report unsubtracted residuals. |
| Uniform | `drive=uniform` sets $W=1$ at every inlet point, including the equator | Compare `transport=full` and `transport=columns` in lockstep. |
| Cap | `drive=localized` | Compare the same two modes. Include lateral inventory and angular profiles, then apply §16. |
| Numerical controls | Paired `solver=hll` and `induction=uct-hll`, then `reconstruction=constant` for first order | Retain every result. These controls do not replace the HLLD qualification. |
| Duration and axes | Repeat with `output_stride_s=30`, half CFL, each §16 grid and a larger outer domain | Change one input at a time, then jointly. Preserve the original interior radial faces on extension by appending full cells with the same ratio. |

Use `amhd-run --compare-columns` to run the full and column variants with common accepted timesteps. For individual replay permit a checked step schedule from that pair. Independent adaptive runs on dissimilar schedules do not establish the lateral contrast.

### B2. A complete non-solar application

Supply `magnetic-ring-1` as a built-in verification profile implementing §12. Specify SI defaults for this named fixture only. Use $r_0=1$ m, $r_{\max}=2$ m, $\rho=1$ kg/m³, $v_A=1$ m/s, $a=1.5$ m/s, $\gamma=5/3$, $B_z=\sqrt{\mu_0\rho}\,v_A$, $p=\rho a^2/\gamma$. The material starts at rest. Set gravity and heating to zero, both angular edges to axes, and both radial boundaries to the unperturbed exterior with a causal buffer. Add the pressure ring in §12 with exponent $-[(R-1.4r_0)^2+(z-0.5r_0)^2]/(2(0.04r_0)^2)$. Use $\Psi=\pi R^2B_z$ to initialize fluxes. Archive the initial and final states, the unperturbed equilibrium and the perturbation. Use the same geometry and numerical library as the corona. Reject solar keys for this input.

The independent cylindrical reference solves the axisymmetric cylindrical equations on a different grid, with physical pressure and magnetic tension, independent face and source quadrature and a distinct converged flux scheme. Compare conservative physical bin integrals in $1.15\le R/r_0\le1.65$, $0.25\le z/r_0\le0.75$ using 32 by 32 uniform bins and measure outward flux through the two $R$ flanks at $1.34r_0$ and $1.46r_0$ over $0.4\le z/r_0\le0.6$. Record normals pointing away from the ring and time-integrated perturbation flux relative to the stationary state. Enlarge the independent reference domain until changing its boundaries changes every retained norm by less than 0.1%. Use exact physical volume overlap or integration refined to this same remap budget.

For reproducibility distribute `examples/magnetic-ring-1.in` with exactly the following choices. The named problem supplies the B2 constants, no tags, uniform radial and angular spacing, a full shell, two axes, no equilibrium subtraction, initial and final output only and stop time from §12. The solver, reconstruction, induction, integrator, CFL and maximum halvings are the same as B1. List all expanded defaults in the resolved input. Use $128\times256$, $256\times512$ and $512\times1024$ cells for the refinement series. The 3% accuracy gate applies to the finest ring mesh only. At the ring center $r/r_0=\sqrt{2.21}$ the Gaussian width spans approximately 2.2, 4.4 and 8.8 angular cells respectively. The two coarser meshes establish the refinement trend. Do not choose the best of the three. A diagnostic run with one inert passive tag may additionally check that adding the tag leaves the fluid update unchanged.

```text
schema=amhd-run-1
problem=magnetic-ring-1
geometry=spherical-axisymmetric
frame=controlled-inertial
nr=256
ntheta=512
```

### B3. Coronal pathway independent of SEP

A solar user should be able to request wind, field topology, wave propagation, compression and thermodynamic profiles without instantiating particles. Only item 1 lies within the proposed offline exception. Items 2–4 each require an additional decision.

1. **Equilibrium.** Reproduce §8. Add a static control with $v=0$, zero or current-free field and constant isothermal ratio $c_T^2=p/\rho$. For a point mass initialize $\rho=\rho_b\exp[GM(1/r-1/r_b)/c_T^2]$, $p=c_T^2\rho$, no heating. The adiabatic energy equation permits this stationary state. Keep the verification shell and reference base pressure and density from §8. Prescribe the same analytic exterior with no incoming perturbations and integrate the gravitational force consistently. Check the §11 steady and perturbation tests for both equilibria.
2. **Rotating aligned wind.** Supply the rotation rate, rotation axis, footpoint motion, density, radial magnetic field, temperature/composition and the actual incoming characteristics. In an inertial frame the electric condition follows the tangential velocity of the rotating conductor. Evolve tangential field and flow, then compare the stationary induction invariant $R(v_\phi B_r-v_r B_\phi)$ along each radial streamline where latitudinal components vanish. Check angular momentum including Maxwell torque. For a radial wind at fixed latitude with negligible exterior $v_\phi$, the far-field check is $B_\phi/B_r\simeq-\Omega R/v_r$ for a field line rotating at $\Omega$. It is a kinematic limit. It does not prescribe the interior magnetic geometry.
3. **Lower corona.** Supply a flux-balanced axisymmetric magnetogram projection, an independent pressure/density/temperature model, heating law, mass composition and open/closed field masks. Preserve the source map and quantify longitude loss. A base inside a critical surface needs a characteristic boundary solver. In the face-rest frame count inward waves from $v_n$ and $v_n\pm c_f,v_n\pm |v_{An}|,v_n\pm c_s$ with $c_s$ here denoting the slow magnetosonic speed. Use the outward domain normal, so negative characteristics enter. Constrain normal flux via Faraday, take outgoing data from the interior, prescribe only independently supported incoming combinations, and resolve tangential electric data consistently. A zero speed, contradictory inputs or changing wave count needs a separately tested characteristic limit. The first superfast inlet **must reject** this operating regime. Require reflection, transcritical-wind and force-balance tests before lowering the base.
4. **Physical thermodynamics and drive.** A physical coronal application should evaluate heating, field-aligned heat conduction and optically thin radiative loss [10]. For example, incorporate $\mathbf q=-\kappa_\parallel\hat b(\hat b\cdot\nabla T)$ in the energy flux and $Q=H-n_e n_H\Lambda(T)$ in the source. These are future modules. Require the species closure, heat-flux regime, coefficient table and its validity area, radiative-loss units, boundary heat flux, stiff integration and positivity tests before enabling them. Require a separate benchmark for static conductive balance, a cooling parcel and grid-refined outflow. No universal heat law or density normalization is authorized here. Add the driven ejecta only after the quiet wind remains stable.

Record minimum and maximum plasma beta, fast and Alfvénic critical surfaces, mass and angular momentum fluxes, magnetic polarity, field-line endpoints and energy terms at each release. Use independent solar measurements to constrain the wind, never the SEP intensity being predicted. A Sun-to-AU domain extension requires a common clock, matching fluxes and explicit geometric support through each join. A change of solver or boundary may not reset the sheath.

### B4. Adding another problem

Once the owner has approved the additional application, register a stable problem name and version, accepted geometry, required fields and units, forcing and boundary methods, a closed map of allowed keys, a dimensioned reference state, tests and a human-readable validity statement. Add a zero-source or symmetry control and at least one nontrivial independent reference. Prove that disabling the solar pack removes every solar input requirement. A change to conserved variables, newly evolved magnetic topology, moving mesh or dimensionality is a versioned numerical project. A user-supplied force or boundary history within the existing contract is a problem pack.

## Appendix C. Portable archive and sampling specification

### C1. An explicit first interchange format

Use a dependency-light schema named `amhd-series-1`. Version 1 uses UTF-8 metadata and raw little-endian arrays. It needs no HDF5 or MPI installation. Standard scientific formats may be added as converters with round-trip tests. Frozen files are data. Never deserialize executable callbacks, opaque pointers, compiler structs or MPI layouts.

```text
run/
  config.txt                  resolved, versioned input
  grid/                       face coordinates, bases and dimensions
  epochs/0000000000/          first accepted cut
  epochs/0000000001/          second accepted cut
  ...
  tracks/                     optional shock and contact evidence
  index.tsv                   file inventory with hashes
  series.txt                  root metadata and index digest
  SEALED                      digest of the final series.txt
```

Only the root metadata and seal fall outside the inventory. The archive identity is the SHA-256 of the exact `series.txt` bytes. The seal contains that 64-character lowercase hex string followed by LF. Explicitly supply the expected identity out of band when importing a physical case. Recomputing hashes detects corruption. It cannot establish who approved a physical input.

- Use `key=value` lines for metadata. Keys are unique ASCII identifiers in bytewise sorted order. LF line endings, decimal integers with no padding, floating numbers in the C locale with round-trip precision, no tabs or newlines inside values. Use versioned enum tokens and a single space between vector components. Reject unknown required versions or malformed records.
- `index.tsv` has header `path, kind, dtype, shape, unit, bytes, sha256` with actual tabs as delimiters. Sort rows by relative path. Use `kind` from `array,meta,table,config` and `dtype` from `f64,u64,u32,u8,utf8`. Shapes are comma-separated extents or `-` for text. Use C array order, last index fastest. Disallow absolute paths, symbolic links, duplicate records, parent traversal, integer overflow and unindexed payloads. Hash exact bytes with a vetted SHA-256 implementation isolated in the codec. Include independent known-answer and single-byte corruption tests.
- `series.txt` contains schema, run identifier, inventory digest, code revision and tree digest, resolved configuration digest, compiler and flags identifier, number of cuts, geometry, basis, frame identity, origin, physical clock and conversion identity, triad, handedness, dimensions, tag names, $\gamma$, $\mu_0$, potential, EOS and composition identifiers, coverage and capability list. Include declared units `SI`. For inertial rotation matrix $Q$, columns are solver axes in the declared common frame. Require $Q^TQ=I$ and $\det Q=+1$ within $10^{-12}$. A conversion to HCI must declare the origin, velocity and any rotation-rate terms. The first native reader accepts only a fixed Sun-centered inertial transformation.
- Write to a fresh sibling temporary directory. Close, sync and check files, then publish by same-filesystem atomic rename with no replacement only after the seal is complete. Checkpoint output has its own identity. A consumer must not follow a writer's in-progress directory. All MPI ranks must agree on the archive and release digests. Hash-check the selected records before providing any field-line data.

### C2. Required arrays, epochs and derived records

The following names are normative for a spherical shell. Files containing binary arrays have suffix `.bin`. Each cut has `epoch.txt` with integer ordinal, monotone binary64 elapsed seconds printed with round-trip precision, exact physical origin identifier, accepted step count, generation, predecessor cut digest, grid digest, scope and capability mask. Compute the cut digest over its sorted index rows including terminating LFs. Use a zero digest for the initial parent. The file index gives every file's digest. Record the final accepted timestep and its CFL, minima, maximum div-B residual, solver fallbacks and rejection counts.

| Path or field group | Shape | Content |
|---|---|---|
| `grid/r_face_m`, `grid/theta_face_rad` | $N_r+1$, $N_\theta+1$ | Monotone SI face coordinates, same grid at every cut. Reader independently recomputes volumes, areas and lever arms. |
| `mass,pr,ptheta,lz,etot,flux_r,flux_theta,flux_phi,tag_mass_N` | A2 | One file per field per cut, all binary64. Sources of truth for restart and readback. No ghost cells. |
| `rho,p,v,B,div_v,heat,div_B` | Cell shape plus trailing 3 for vectors | Physical spherical components, gas pressure, density, divergence in s⁻¹, W/m³ and T/m. Cache for inspection. Check against recovered values and discrete operators. |
| `region,valid,flags` | Cell shape | `u8,u8,u32`. Region codes 0 unknown, 1 smooth ambient, 2 compressed sheath, 3 tagged ejecta, 4 transition, 5 unresolved. Validity is zero or one. Flags record cut cells, fallbacks, axis limits and missing one-sided support. |
| `ledger.tsv` | Rows per conserved integral, sector and interval | Start, finish, signed inward and outward transfers, physical sources, geometric sources, equilibrium adjustment, absolute scale and residual. Include magnetic flux imbalance and external work. |
| `tracks/surfaces.tsv` | One row per surface sample per cut | Ordinal, track ID, parent IDs, type, branch, angular support, position, normal, signed speed, classification, local widths, fit variation, jump residuals and reason for invalidity. |
| `tracks/limits.tsv` | One row per side and stencil | Track ID, ordinal, angular sample, side, stencil, distance to nearest excluded cell, primitive components, optional derivatives, extrapolation uncertainty and validity. |

Use integer branch and track identifiers unique within a run and a declared schema revision for table columns. No surface files are required for a qualified smooth-only product. No shock query is possible without paired supporting rows. If a cut is ambiguous, preserve the reason and an invalid flag. Never fabricate a plateau for a missing side.

For physical consumers add a versioned, hashed supplemental description with event origin and clock transformation, species masses and charges, number-density conversion, proton/electron pressure split if used, physical region and topology map, observational support intervals and approval identity. The generic `ambient` code alone cannot mean open coronal flux or Parker exterior. A physical profile is assigned by the consumer only after validating these data. A controlled solution may have no event or composition identifier beyond `controlled` and `unspecified`.

### C3. Standalone reader API

Propose value or immutable shared-pointer results with the following operations. Every failure carries requested time, spatial point, track or region, missing capability and remedy. No current-time global, hidden extrapolation or one-entry mutable cache.

```text
Reader.open(directory, expected_digest, required_schema) -> Series
Series.cover(begin_s, end_s, uses)                       -> Window
Window.query(position_m, epoch_s, region, side, track)  -> PrimitiveSample
Window.gradients(query)                                -> Gradients
Window.surface(track, epoch_s, angle)                   -> SurfaceSample
Window.intersections(segment_or_line, epoch_s)          -> ordered list
Window.material_path(x0_m, t0_s, t1_s, tolerances)      -> PathResult
```

Load only the bracketing cuts and validated metadata on demand, pinning all referenced generations throughout a read. Use a bounded immutable cache with per-reader ownership. A host step may span many output intervals. Require full contiguous coverage. Use left-closed/right-open time intervals, with equality to the last time supported only as the final state. A missing interior cut invalidates the interval. Archive rollover never changes the physical integration clock.

### C4. Reconstruct the field without inventing monopoles

Use $\Psi$ as the magnetic flux from the axis to a given ring. Fix its reference value on the axis. At each cut reconstruct corner values by summing signed radial fluxes along $\theta$. Check the alternative path via $-\Delta_r\Psi=F_\theta^B$. A disagreement beyond §11 invalidates the cut. For a partial shell without an axis, store a gauge anchor. Across connected smooth cells interpolate a common continuous $\Psi$ with shared edge traces. The minimal conservative interpolant is bilinear in $(r^2,\sin^2\theta)$ on a single hemisphere for a uniform axial field, but $\sin^2\theta$ loses monotonicity across the equator. For the general sampler use $(r^2,1-\cos\theta)$ on the whole domain, add the exact axial equilibrium if used, and reconstruct the remaining variation using limited shared-edge polynomial slopes. Never join stencils across a jump. Recover

$$
B_r=\frac{\partial_\theta\Psi}{2\pi r^2\sin\theta},\qquad
B_\theta=-\frac{\partial_r\Psi}{2\pi r\sin\theta}.
$$

Preserve corner differences exactly. Take analytic polar limits. Verify constant axial and radial fields, field loops and integrated face fluxes on the actual mesh. A bilinear prototype alone cannot qualify gradients. Use a smooth polynomial with sufficient derivative accuracy, for example a tensor Hermite reconstruction with limited shared corner derivatives on accepted smooth patches. Validate its curl and derivatives against independent manufactured fields. Record any cells where only first-order primitive sampling is available.

In smooth space-time intervals interpolate the poloidal flux function and toroidal flux consistently, then reconstruct the field. Interpolate mass, momentum and energy with conservative volume weights and enforce positivity by admission. For an interior field sample use a differentiable reconstruction in the containing smooth region. Report interpolation errors separately from evolution errors by doubling spatial and temporal resolution. CT on the producer mesh alone does not establish frozen-in evolution of a traced material line.

For each moving discontinuity use a tracked local normal and signed distance $d$. For a query at an intermediate time reconstruct the **same side** at both bracketing cuts at corresponding distances from the two surface locations. Use the same surface ID, orientation and neighbors. Interpolate within its branch and its one-sided support only. At $d=0$ require a requested side. Preserve a shared normal magnetic field, test flux compatibility against the bracketing limits and report reconstruction defects. A branch crossing, curvature ambiguity, insufficient support or failure of the induction bound must withhold the derivative or trajectory. Never interpolate through a physical jump to make a continuous line appear.

### C5. Durable restart

A restart adds the complete accepted generation, unrounded clock, next knot, output cursor, accumulated compensation terms, fallback and rejection history, boundary phase, geometry and field digests and any persistent problem state. Restart only from a complete accepted step. A diagnostic dump lacks this authority. Record source, configuration and partition identities. Restart at a knot, in a pulse and after a rejected candidate. Compare with an uninterrupted trajectory. One-rank deterministic replay with identical reductions must reproduce the arrays bitwise. Use §17 bounds for changed reductions. Reject altered source history and changed physical parameters. Preserve the rejected candidate's reason without advancing time.

## Appendix D. Plugging the archive into the native SEP model

This appendix specifies later work under separate authority. **Do not import solver headers into a particle mover.** The production boundary is the existing SEP background, material and line transaction. Plots made from standalone plasma files cannot qualify native coupling.

### D1. Existing production path and proposed changes

The following inventory is pinned to AMPS `1dfd438956573b8a6c1a6e4e0f576d3069299258`. Recheck the named symbols at implementation time. A new type or option below is explicitly proposed.

| Existing path or entry point | Required implementation |
|---|---|
| `src/models/sep_common/sep_input_layout.h`, `srcSEP/util/sep_initialization.{h,cpp}` | Register the background block and field origins for srcSEP only. Parse, validate, fingerprint and serialize its fields. Keep existing source modes and return-policy checks. |
| `srcSEP/util/sep_cli.{h,cpp}` and `sep_run_configuration.cpp` | Use the current options and post-compile input path. Add a reader build feature and resolved provider identity. Include help, round-trip and configuration conflict tests. |
| `src/models/sep_common/sep_background_snapshot.{h,cpp}` | Append `Provider::MhdArchive` without renumbering existing values. Require `Ownership::ImportedReadOnly`. Extend names, all switches, deserialization, snapshot bounds and checkpoint validation. |
| `src/models/sep_common/sep_material_background.h` | Add new snapshot and qualified material profiles. Implement profile-specific admission in `Lookup`, `Require`, descriptor validation and `Interval::BindSnapshot`. Preserve every existing rejection. |
| `srcSEP/util/sep_backend_admission.h` | Add a distinct backend. Inventory-level selection cannot prove physical support. Require the actual profile, region, requested capability and interval. |
| `srcSEP/adapters/mhd_archive_adapter.{h,cpp}` (new) | Hold the sealed series, mapping to HCI, query cache, stable IDs, track catalog and material owner. Provide preflight, candidate construction, commit and restore. |
| `srcSEP/util/sep_background_runtime.{h,cpp}` | Extend `ConfiguredProvider`, `CurrentConfigurationFingerprint`, `DeclaredParticleCoordinateFrame` and `PrepareSnapshotForParticleStep`. Publish immutable metadata through `SnapshotStore`. Leave the model-owned and SWMF handoff paths intact. |
| `srcSEP/main.cpp` and `srcSEP/main_lib.cpp` | Add explicit archive dispatch during setup and before legacy per-step writers. Implement the host sequence in D5. No second driver loop or separate clock. |
| `srcSEP/field_line.cpp`, `adapters/field_line_bundle_adapter.cpp` and `util/sep_material_tube_kinematics.{h,cpp}` | Register traced line records and non-affine geometry with explicit generations. Reuse current line-mesh requests where valid. A single-epoch coronal bundle and the existing affine test case are insufficient. |
| `srcSEP/transport_common.cpp` and `transport_common.h` | Extend `LoadParticle`, `EvaluateLocalBackgroundAt`, validity limits, spatial stencils, shock query and publication. Preserve particle identity, keyed random state, birth time and signed line coordinate. |
| `srcSEP/parker_mover.cpp`, `focused_transport_mfp.cpp` and `focused_transport_dmumu.cpp` | Keep the three current mover dispatches. Route sampled fields and substep validity through the common context. Replace any provider-specific radial crossing assumption for the archive branch. |
| `srcSEP/reduced_shock_boundary.cpp`, `reduced_shock_particles.cpp`, `shock_injection.cpp`, `util/sep_source_lifecycle.cpp` | Extract reusable crossing, inventory and birth logic behind an interface. Retain legacy absorb behavior. The new matched branch requires its own volume and two-way transfer evidence. |
| `srcSEP/physics_checkpoint.{h,cpp}`, `physics_checkpoint_state.h` | Version the archive, line, interface, source, particle, timing and wave state. Restore only from quiescent, matched generations. |

### D2. Selection, preflight and refusal behavior

Proposed extension to the existing SEP input grammar. This is a **fragment**, not a runnable event deck. Replace the symbolic digest and supply a verified line seed, physical frame and time mapping, particle species, scattering law, step, observer schedule and boundaries. During preliminary stages run with no active source and zero particles. Enable the second block only at the matched-source gate.

```text
#begin background: mhd_archive
  series = plasma/series.txt
  series_sha256 = <sha256-of-the-approved-series-file>
  profile = mhd-material-1
  time_map = event-time-map.txt
  line_seeds = line-seeds.tsv
  surface_policy = require-unique-fast
  outside_support = reject
#end background

#begin source: shock
  enabled = true
  accelerator = matched-tube
  seed_fraction = 1e-6
  seed_kinetic_energy_j = 1.602176634e-14
  returning_particles = pass
#end source
```

The example represents a 0.1 MeV test proton. The fraction is an engineering input. No yield is inferred from GOES. Reject `injection_efficiency` in matched mode and matched-only fields in legacy mode. Retain the legacy canonical return names and CLI confirmation behavior. A new CLI selector, if added, may confirm the explicit archive choice but may never silently switch the plasma authority. A deck without the block must preserve the current defaults and no-argument behavior.

1. In `main.cpp` handle help before allocating PIC, MPI-dependent model storage or reading an archive. Parse via the current initialization path and resolve conflicts before side effects. Reject simultaneous analytic shock driving, SWCME publication, a reduced front, SWMF ownership, local evolution or a second geometry loader. The library entry point accepts explicit configuration. It never parses standalone process arguments.
2. Validate series hash, paths relative to the input, all referenced hashes, seals, numeric bounds, epoch support and allowed profiles. A clock map contains the PIC origin, the corresponding archive elapsed time, time standard, leap-second table identity when needed and validity interval. Use $t_{\mathrm{archive}}=t_{\mathrm{PIC}}+t_{\mathrm{offset}}$ after conversion to common SI elapsed seconds. Never infer this offset from a flux rise.
3. Resolve and hash line seeds containing permanent line ID, seed epoch, HCI position in meters, signed magnetic polarity, arclength direction, flux magnitude in Wb, radial or path endpoints and observer definition. Refuse missing flux for a physical particle rate. An instrument position is an interior sample unless the actual deck makes it a physical endpoint.
4. Check the supported build, fixed timestep, simulated horizon, storage, composition, wave source, mobility and capabilities. Collectively agree on a fingerprint before any rank publishes geometry. Include the archive, schema, grid, clocks, EOS, composition, line file, mapping, method versions and support policy. Keep mover choice in the full run identity separately so changing mover cannot change the plasma.

### D3. Extend the material contract narrowly

Implement `ArchiveOwner final : SEP::Background::Material::Owner`. Its `Identity()` returns a stable `Descriptor`. Use `Sample(Query)`, `Move(x,t0,t1)`, `Shock(x,t)` and `Contact(x,t)` for actual queries. Implement `Inverse` only after an independent inverse-map test. Declare no capabilities based on the presence of a filename. Sample returns the matched position, epoch, generation, region, side, interface identity, HCI velocity and field, density, thermal pressure, $\gamma$, declared species and branch-preserving tensors with units s⁻¹ and T/m.

| Profile or operation | Admission requirement | Explicit refusal |
|---|---|---|
| `MhdSnapshotV1` | Primitives at a valid location and supported cut. Diagnostic only. | Any material move, native driver, downstream or acceleration request. |
| `MhdMaterialV1` | All existing `MaterialRequirements` including species, thermodynamics, both gradients, dense time and trajectory. Independent profile qualification on the actual permitted regions. | A primitive-only cut, uncovered step, invalid gradient or unqualified region. |
| `Use::PhysicalDownstream` for this profile | Explicit downstream-volume, shock and contact evidence, valid bracketing tracks, admitted flow and region, shock-to-end support and a named boundary closure. | A local jump alone, a missing sheath, unsupported cloud topology or a track merger with no unique branch. |
| Accelerator and particle return | All preceding requirements plus a qualified source, scattering model, transition rule and conservation test in both directions. | A return into a nonexistent volume or an unqualified particle–grid handoff. |

Currently `Require` rejects physical downstream use and `Interval::BindSnapshot` assumes a Parker exterior, `Provider::ReducedShock` and model-owned storage. Keep that branch unchanged. Add a keyed profile/provider/ownership dispatch for the new profile. Check the descriptor's actual requested regions instead of passing `ParkerExterior` unconditionally. Match event identity, native configuration fingerprint, line generation, snapshot generation, immutable window and coverage. The existing `field_line_generation()` comparison must still match the applicable descriptor's snapshot generation. Keep explicit presence for geometry generation zero. Extend profile and region codecs using new stable numeric codes, reject unknown bits and test old serialized records.

Use `Material::Interval::Create` and `RequireStep(begin,end,fixedDt,region)` on each covered region as appropriate. The requested host end is exactly `begin + fixedDt`. The descriptor for a step spans that entire interval, including bracketing cuts held internally. Never shorten a fixed host step to fit the last archived cut. Refuse production startup or stop at the previous complete host epoch according to the declared run horizon.

### D4. From volume to material field line

1. Invert the fixed rotation to get the solver position. Compute $r,\theta,\phi$ with a stable two-argument arctangent. Interpolate C4 fields and rotate all three physical components back to HCI. Axisymmetry removes azimuthal derivatives of the component values only. The basis rotates with azimuth.
2. For $\mathbf w=\mathbf v$ or $\mathbf B$, define $G_{ij}=\partial w_i/\partial x_j$ in the local orthonormal basis, including the connection terms. Then rotate with $G_{\mathrm{HCI}}=MGM^T$, where $M$ has the three local basis vectors as HCI columns. With $\partial_\phi=0$ use

$$
G=\begin{pmatrix}
\partial_r w_r & (\partial_\theta w_r-w_\theta)/r & -w_\phi/r\\
\partial_r w_\theta & (\partial_\theta w_\theta+w_r)/r & -w_\phi\cot\theta/r\\
\partial_r w_\phi & \partial_\theta w_\phi/r & (w_r+w_\theta\cot\theta)/r
\end{pmatrix}.
$$

Check $\operatorname{tr}G_v=\nabla\cdot\mathbf v$ against finite-volume fluxes and $\operatorname{tr}G_B$ against the staggered divergence. Use analytic polar limits. Do not manufacture a full tensor from a radial scalar. A one-sided derivative may use only samples on the same connected smooth branch.

3. Trace both directions with $d\mathbf x/ds=\pm\mathbf B/|\mathbf B|$. Use embedded Runge–Kutta 5(4), proposed initial relative tolerance $10^{-8}$ and absolute length tolerance $10^{-5}$ of the smallest local physical cell width. Cap each accepted arc increment at one quarter of the smaller local mesh width. Split at every encountered surface. Repeat with both tolerances and the step cap reduced. Test a purely toroidal sector, a helical line, radial polarity reversal, nulls, tangencies, a closed loop and loss of connection. Never force a closed field to reach Earth.
4. Move the same material vertices using $d\mathbf X/dt=\mathbf v(\mathbf X,t)$ with dense bracketing in time. In smooth cells integrate $\dot F=G_v F$, $F(t_0)=I$ and $J=\det F$. Check $J>0$, $\rho J=\rho_0$ and $\mathbf B=F\mathbf B_0/J$ against independent interpolation where ideal smooth evolution applies. Compare transported vertices with a retrace through the advected footpoint and measure normal slip, including the azimuth. At a discontinuity stop the smooth integrator, apply the supported moving-interface map and start a new smooth interval. Never apply the smooth deformation identity through a shock. If the crossing map is unavailable, the material interval is unqualified.
5. Preserve physical magnetic flux $\Phi_{\mathrm{tube}}$ per thin tube and compute $A_\perp=\Phi_{\mathrm{tube}}/|\mathbf B|$, $V=\int A_\perp ds$. Use one-sided cross-sections, consistent material face velocities and deformed volumes. A centerline alone does not specify lateral flux through a finite tube. Demonstrate the thin-tube approximation by reducing the cross-section or integrate perturbed neighboring lines. The existing affine map in `sep_material_tube_kinematics.h` cannot be declared globally valid for this non-affine geometry. Add a verified non-affine path or refuse the interval.
6. Store stable vertex and segment IDs separately from indices. A remesh creates a conservative old-to-new overlap map for particle weights, wave energy, tracer and observer support. Remap each particle once by physical position and side. Reject folds and ambiguous nearest-line projections. The SEP coordinate frame remains `PlasmaComoving`. Material motion already transports the plasma in HCI. Adding the bulk parallel velocity again to a comoving displacement double-counts advection.

#### D4.1. Deformation of a material element through a resolved shock

Use a separate crossing update for the **plasma**. Let the signed distance be positive upstream, $\nabla g=\mathbf n$, $\partial_t g=-V_s$ on the front. The throughgoing fluid has $u_i=V_s-\mathbf n\cdot\mathbf v_i>0$, with 1 upstream and 2 downstream. Locate the unique crossing in time, advance to it with the upstream velocity and resume at the same physical position with the downstream velocity. A neighboring trajectory displaced by $\delta\mathbf x^-$ reaches the front later by $\delta\tau=-\mathbf n\cdot\delta\mathbf x^-/(\mathbf n\cdot\mathbf v_1-V_s)$. Comparing the trajectories at the same time adds $(\mathbf v_1-\mathbf v_2)\delta\tau$ to their relative displacement. This is the continuous-position case of [11]. Apply the following jump to the deformation gradient only.

$$
F^+=S F^-,\qquad
S=I+\frac{(\mathbf v_2-\mathbf v_1)\mathbf n^T}{\mathbf n\cdot\mathbf v_1-V_s},
\qquad
\det S=\frac{u_2}{u_1}=\frac{\rho_1}{\rho_2}.
$$

At an ideal mass-conserving shock with continuous normal magnetic field and tangential electric field in its rest frame, verify $\mathbf B_2=S\mathbf B_1/\det S$ independently from the two one-sided states. Compare transported neighboring vertices with the derivative above by reducing their initial separation and event tolerance. Use the parallel and oblique planar controls and a moving curved manufactured surface. Test normal-vector reversal with consistent side and speed conventions. Reject an unresolved relative speed, tangency, contact with zero mass transfer, unsupported front merger or failure of the mass and induction checks. Do not use this plasma map to accelerate a particle. D7–D8 give the particle crossing rules.

### D5. A complete production host step

The current standalone loop publishes SWCME before `amps_time_step()` and resets wave accumulators before the particle call. The step in `main_lib.cpp` prepares the background, freezes a driver window, enters a guarded read around `PIC::TimeStep()`, then handles geometry and turbulence. Existing reduced-shock geometry and the scalar shock radius cannot stand in for the archive. Dispatch **before** legacy pre-step publication and the one-time cached divergence setup. All writes through post-step diagnostics and the checkpoint belong in the inventory.

```text
t = SimulationTimeSeconds()
w = reader.cover(t + offset, t + fixedDt + offset, required_uses)
prepare a candidate line map, immutable material owner and full-step metadata
validate all regions, tracks, gradients, masks, sources and owner generations
assert quiescence and all-rank agreement
publish the prepared departure view with the existing SnapshotStore
freeze the native driver window and stage births for their true times
enter ParticleReadPhase at t
    call PIC::TimeStep() once through the existing driver
    each mover samples at its own physical substep time
leave ParticleReadPhase
close the driver window and reconcile return and migration receipts
apply the accepted geometry map once and one authorized wave update
check particle, wave, volume and observer balances on all ranks
commit the end state, release outputs and checkpoint only after success
```

Use `AssertProviderMayWrite`, `PreparePublication` and `CommitPublication` only with complete, matching backing arrays. `PrepareSnapshotForParticleStep` must recognize an already prepared step without publishing twice. Call `FreezeNativeDriverWindow`, `GetNativeDriverWindow`, `BeginParticleRead`, `AcquireForMover` and `CloseNativeDriverWindow` in their existing order. A particle born inside the interval advances for its remaining physical time. Do not call `ReducedParticles::Native::BeforeGeometry`, `ReducedShock::Native::Advance` or the corresponding after hook for this provider. Implement the equivalent archive-specific inventory transaction.

Do not reuse `CurrentShockRadiusM()` as a global shock position, update a radial distance cache for all lines or pass one guessed radius pair into a wave solver. Keep live wave evolution disabled until a per-segment driver, signed work and immutable background ownership pass. In prescribed mode prevent a legacy automatic wave initialization from replacing imported or separately specified spectra.

**Failure semantics.** The native call can mutate particle lists, caches, counters, wave buffers, sample clocks and random streams. A snapshot token alone is insufficient for rollback. Inventory the writes and use shadow state or validated pre-step snapshots for a transactional path. Until such rollback is demonstrated, stop collectively after any in-step failure, quarantine output and resume only from the last verified checkpoint. No in-place retry after a partially applied PIC step. Require injected failures before publication, after birth, after MPI exchange and before checkpoint publication.

### D6. Supplying the three movers

In `transport_common.cpp` add an archive branch **before** the radial and legacy provider fallbacks. `EvaluateLocalBackgroundAt` must use the actual substep position, epoch, line orientation, side and requested derivatives. Return the physical validity limit and the next cut or interface time. `SelectParticleSubstep` takes the minimum of existing mover constraints, remaining host/birth time, archive knot, field-line boundary and crossing limit. Crossing a snapshot interval never resets a collision clock. Preserve the signed convention for $s$ and pitch cosine $\mu$ relative to the actual $\mathbf B$. Route all three paths through the established registry and their production kernels.

| Mover | Required data at the substep | Verification |
|---|---|---|
| `parker` / `AdvanceParker` | Plasma-comoving line coordinates, $\kappa_\parallel$, its required spatial derivatives, true volume divergence, tube geometry and local advection convention | Uniform diffusion, constant-divergence cooling and independent curved transient including return |
| `fte-mfp` / `AdvanceFocusedTransportMfp` | Mean free path, field magnitude and focusing, velocity gradients and residual optical depth | Same scattering law in matched controls, collisions spanning an archive knot, one-sided shock timing |
| `fte-dmumu` / `AdvanceFocusedTransportDmumu` | $D_{\mu\mu}$, its $\mu$ derivative, focusing, flow tensor, pitch-domain guards and stochastic stream | Pitch diffusion and wall tests, moving-frame energy and convergence with resolved shock transition |

The isotropic reference [9] in an inertial frame is

$$
\partial_t f+\mathbf v\cdot\nabla f=
\nabla\cdot(\boldsymbol\kappa\nabla f)
+\frac{\nabla\cdot\mathbf v}{3}\partial_{\ln p_{\mathrm{part}}} f+Q_{\mathrm{seed}}.
$$

In smooth regions the forward momentum law is $d\ln p_{\mathrm{part}}/dt=-\nabla\cdot\mathbf v/3$. The parallel diffusion operator on an isolated tube is $A_\perp^{-1}\partial_s(A_\perp\kappa_\parallel\partial_s f)$. Its drift contains the area and coefficient derivatives under the corresponding Itô convention. Reuse the verified kernel. Avoid duplicating focusing or drift in the adapter. A separate prescribed scattering provider must declare which closure supplies $\lambda_\parallel$, $\kappa_\parallel=v_{\mathrm{part}}\lambda_\parallel/3$ where applicable, or $D_{\mu\mu}$. Large-scale MHD fields alone cannot determine these quantities.

### D7. Shock crossings, seeds and the downstream region

**Locate the encounter.** Let $g(\mathbf x,t)$ be signed normal distance, positive upstream. Find roots of $g(\mathbf X(s,t),t)$ on each moving line segment. Bound changes in time and arclength before discarding an interval. Subdivide at turns, tangencies and multiple candidates, then use a bracketed root on each monotone subinterval. Compare local interpolation and finer intervals. Preserve all candidates and their IDs. Use a deterministic, half-open event convention that consumes a crossing at the end of an accepted substep once, then starts the next substep with the recorded side. An unresolved event ordering invalidates the affected particle step. Check the trajectory of a crossing relative to material vertices using

$$
\left.\dot s_{\mathrm{shock}}\right|_{\mathrm{local}}
=\frac{V_s-\mathbf n\cdot\mathbf v_{\mathrm{mesh}}}{\mathbf n\cdot\hat{\mathbf t}},
$$

where $\hat{\mathbf t}$ is the **signed** line tangent and the denominator must be distinguishable from zero. Use this local relation as a consistency test. The root in space-time controls the crossing. A near-tangent line cannot be rescued by imposing a minimum cosine.

**Seed budget.** For a thin tube with locally transverse intersection, form $c_i=|\hat{\mathbf b}_i\cdot\mathbf n|$, $A_n=\Phi_{\mathrm{tube}}/(|B_1|c_1)$ and $u_i=V_s-\mathbf v_i\cdot\mathbf n$. Check flux and area independently on both sides. Integrate only over supported, connected fast-shock patches, covering each physical flux element once.

$$
\dot N_{\mathrm{seed}}=\eta_{\mathrm{seed}} n_{p1}u_1 A_n,\quad
\dot E_{\mathrm{seed}}=T_{\mathrm{seed}}\dot N_{\mathrm{seed}},\quad
\dot E_{\mathrm{incident}}=\tfrac12\rho_1u_1^3 A_n.
$$

Use physical proton density from the actual composition. A mass density cannot be converted to proton number by assuming hydrogen when the input is unspecified. Preserve the declared seed reservoir, energy frame, injected statistical weights and fractional carry. A particle returning to the shock is never counted as another swept proton. Keep the test-particle energy limit of §16. Hold unsupported source intervals invalid. Zero injection is a separate physical control.

**Two sides.** Determine upstream and downstream from the shock and throughgoing fluid, regardless of radius or sign of motion along the field. In the sheath sample the actual advected density, pressure, $B$, flow and derivatives. Obtain scattering from a separately qualified regional prescription or wave state. Never extend the immediate post-jump speed and field through an entire ejecta cloud. A particle crossing sunward may diffuse back toward the shock and return outward. Preserve identity, time, momentum, pitch, random counters and residence history. Record terminal boundary loss only at a declared absorbing boundary. Reject a profile that provides a shock surface without the traversed downstream state.

### D8. Keep particle work and ownership unambiguous

Begin with a deterministic, prescribed-scattering comparison before any native hybrid. Map the line metric to `ShockTubeMetric` in `src/models/sep_coronal_cme/include/sep_coronal_cme/matched_shock_transport.h`. Order faces along increasing coordinate toward downstream for that operator. Supply actual start/end volumes, tube-normal areas, face-relative speeds, smooth divergence excluding the selected jump, shock-normal area and cell-to-cell diffusion resistance $\int ds/\kappa_s$. Use momentum-major, bin-integrated number densities in m⁻³. Call `AdvanceTubeShock` on the supported shock layer, `AdvanceSmoothTube` away from the shock, and `RemapShockTubeVolumes` for accepted geometry changes. Preserve the first-order split-time refinement test. Check the native result against an independent solution as well as this code.

| Region or operation | Exclusive owner in the first matched design | Accounting rule |
|---|---|---|
| Smooth exterior | Native field-line mover | Smooth adiabatic change, propagation, scattering and return. No shock jump in its velocity derivative. |
| Resolved accelerating layer | Conservative grid operator | Compression and injection once, one inventory per cell and momentum bin. |
| Outgoing transfer | Grid until acknowledged by particle owner | Debit outgoing physical number and energy, create weighted particles with birth times at the transfer surface. |
| Returning transfer | Native until acknowledged by grid | Debit the returning particle and deposit number and energy into the corresponding time slice. Consume its remaining physical time once. |
| Fully kinetic shock control | Separate focused calculation | A supported kinetic transmission/reflection law replaces grid compression for these crossings. No simultaneous grid shock work. |

**First hybrid domain.** The grid extends through the entire accepted downstream segment to the declared physical end. It alone owns the downstream population in this configuration. Return to the shock occurs inside that grid. Sample a downstream observer from the grid's reconstructed distribution and an upstream observer from its owning representation. In the overlap add the two disjoint populations at the same exposure and with identical unit conversions. Never sample a particle in transit on both sides of its acknowledgement. Advect separate tags for earlier and fresh populations. Individual histories end at deposition. Retain their transfer IDs and cohort totals without inventing individual pitch or passage histories for a mixed grid cell.

Use a zero-gradient diffusive end with accounted advective outflow and an absorbing-end control at full physical support. Compare full with half support for the zero-gradient case. The 1% depth gate in §16 applies separately to these two contrasts. Retain quarter depth and the remaining absorbing series as diagnostics. A failed gate limits that band and epoch. A physical contact is a separate tracked boundary, never an automatic particle sink. If a supported downstream segment does not reach the observer, return unavailable there. A later native downstream exterior must qualify its own pair of transfer surfaces, first-passage and angular tests before replacing the grid on that side.

The numerical exchange location is independent of the physical confinement length. In the upstream normal distance put transfer surfaces at $D+h$ outward and $D-h$ returning, both beyond the transition. Hold the scattering profile fixed. Use the five control pairs (offset of $D$ beyond transition, $h$), in Mm, $(100,10)$, $(50,10)$, $(200,10)$, $(100,5)$ and $(100,2.5)$. Convert to arclength by integrating the normal projection. The local planar projection is $\kappa_n=\kappa_\parallel c^2+\kappa_\perp(1-c^2)$. A line surrogate $\kappa_s=\kappa_n/c^2$ requires a transverse crossing and independent validation. It provides no cross-field particle motion. Retain the ratios $\kappa_\perp/\kappa_\parallel=1$ and 0.1 as controlled sensitivities where the projected law is used.

Resolve the **first** passage in a substep, including crossings hidden by two same-side diffusive endpoints. For constant $\kappa$ and positive distances $x,y$ from a planar absorbing surface the conditional crossing probability is $\exp[-xy/(\kappa\Delta t)]$. Sample a consistent first-passage time. For curved, moving, variable-coefficient interfaces refine the local approximation against an independent transient. Validate the constant-coefficient pulse for initial distance $X>0$ and drift $a>0$ away from the boundary with

$$
H(t)=\Phi_N\left(\frac{-X-at}{\sqrt{2\kappa t}}\right)
  +e^{-aX/\kappa}\Phi_N\left(\frac{-X+at}{\sqrt{2\kappa t}}\right),
$$

Here $\Phi_N$ is the standard normal cumulative distribution. Freeze the following **nine pairs**, with each row evaluated at both drift signs. Define $b=X|a|/\kappa$ and $\tau=ta^2/\kappa$. Use the signed drift only in the solution and trajectory. In a dedicated absorbing control require zero downstream inventory. Absorption cannot qualify a passing shock.

| $b$ | $\tau$ | Away from boundary, $a>0$ | Toward boundary, $a<0$ |
|---:|---:|---:|---:|
| 0.25 | 0.0625 | 0.420417 | 0.539826 |
| 0.25 | 0.25 | 0.629150 | 0.807845 |
| 0.25 | 1 | 0.735143 | 0.943943 |
| 1 | 0.25 | 0.091680 | 0.249212 |
| 1 | 1 | 0.262589 | 0.713792 |
| 1 | 4 | 0.353299 | 0.960367 |
| 3 | 3 | 0.032046 | 0.643671 |
| 3 | 4 | 0.038436 | 0.772017 |
| 3 | 6 | 0.044854 | 0.900911 |

Compute the oracle at full precision. The table gives rounded checks on the signs and scaling. The confidence allowance below is 0.00395205, leaving 0.00604795 for the measured difference. In draft 3.0 a routine returning zero could meet that gate at $(3,0.25)$ for either sign. Retain that pair, $(3,1)$ and $(0.25,4)$ for diagnostic tail calculations outside the scored family. On the revised grid $\min(H,1-H)\ge0.0320$ for every sign and pair. Include deliberately never-cross and always-cross controls. Each must fail at every scored coordinate.

For this analytic test use $N=262144$ independent paths per coordinate, nine coordinates for each sign of drift. Define the dimensionless cases using the magnitude of the drift and insert its signed value in $H$. Freeze the production random stream, master seed 20000714 and the disjoint mapping of sign, coordinate and path number before execution. Require $|\widehat H-H|+\sqrt{\ln(2\times18/0.01)/(2N)}\le0.01$ at every coordinate. This is a simultaneous 99% Hoeffding bound for independent Bernoulli paths. Path bundling or shared randomness within a coordinate would require a new uncertainty calculation. This case checks the transfer algorithm under constant coefficients. It does not qualify a physical scattering law.

Each exchange receipt holds run, epoch, line, patch, cohort, event ordinal, stable transfer ID, donor, recipient, crossing position/time, signed number, kinetic energy and the frame. Use conservative moment-preserving bin deposition with explicit overflow. Sample an outgoing distribution from the physical flux, with any unresolved angular law declared as an input. Do not invent an angular distribution from an isotropic cell mean for a claimed focused comparison. Sum every debit with its matching credit. Never release an epoch with duplicate IDs, orphan receipts, negative inventories, lost remainder time or an unqualified shock transition.

### D9. Turbulence, diagnostics and durable particle restarts

- **First run.** Keep the plasma immutable, the scattering provider prescribed and separately hashed, and live particle-wave exchange off. Verify the fixed background on each mover independently. Run R0, matched-scattering R0, R1, R2 and fresh-only as specified in §16. Each fork begins from the identical accepted prefix.
- **Later wave comparison.** Track A and each Track B representation consume the same incident plasma and seed history. Initialize wave power only from a declared spectrum. Evolve a separate wave ledger with the established single authoritative representation, deterministic reduction and one update per interval. Never add fluctuating magnetic energy a second time to the archived mean field. A physically significant wave or energetic-particle pressure requires a new feedback model and authorization.
- **Particle state.** Preserve line and vertex IDs, field orientation, arc coordinate, momentum/energy convention, pitch, exact birth/return time, statistical weight, cohort, pending interface and boundary clocks, RNG key and counters, and all live grid, source and wave inventories. Pin selected cuts and both bracketing digests, geometry registration and generation, complete input identity and any active side. No raw memory handles in the checkpoint.
- **Observation.** Read ephemerides in an explicitly transformed frame. Use signed line proximity and supported flux-tube footprint for observer association. No automatic nearest-line match. Integrate intensities over exposure times, detector response, angular view and channel intervals. Retain missing data, separate cut markers, full precision time tags and explicit physical units. Preserve the difference between differential intensities and integral fluxes. Include particle return past 1 AU, shock passage and disconnected intervals.
- **Diagnostics.** Export per-epoch field state, shock position, Mach number, obliquity, contact and sheath thickness, connection mask, injection rate, incident kinetic power, work, adiabatic change, escape, transfer and inventories. Plot these alongside time-resolved energy spectra, integral intensities and wave spectra when supported. Show uncertainty and validity masks on the same time axis. The five-minute or hourly average of a discontinuous profile must be integrated across its actual transition time.

### D10. Native acceptance ladder

| Order | Required demonstration | Condition to advance |
|---|---|---|
| 1 | Reader-only test, then linked zero-particle load | No solver symbols or execution. Hash changes, missing cuts and changed frame must be detected. Old provider tests unchanged. |
| 2 | Material owner on smooth radial, affine and non-affine fields | Correct HCI derivatives, polarity, flux, volume, reversible smooth map and coverage. Wrong geometry generation, sparse capabilities and unsupported regions reject. |
| 3 | Field-line movement with no scattering or injection | Plasma translates once. Detect deliberately doubled advection. Preserve particle weights under remeshing and migration. |
| 4 | Prescribed transport on a smooth background | All three mover paths, direct field probes, focused/Parker comparison, valid time splitting and observer controls pass. |
| 5 | Moving shock and physical volume | Shock and contact identified separately, downstream sampled on its own side, conservation for the nine pulse cases, both transfer directions and §16 accuracy. |
| 6 | MPI and restart | One and four ranks with a crossing on the rank boundary, checkpoint before and after transfer, reordered work and rejection controls. Preserve IDs, masks and ledgers. |
| 7 | Controlled analysis and later physical study | Common-prefix contrasts, aperture and scattering sensitivities, onset and detector checks. Event admission remains independently required. |

For each step store one row per test, never merge unavailable cases into a successful aggregate. Until the corresponding authority and capability exist, the later steps are planned work.

## Appendix E. Handoff to the implementing team

### E1. First authorized change and independent seeds for verification

Before editing production code, record the current revision, status, effective repository rules, release authority, target names and available build tools. Re-run the original fixture unchanged. This **existing diagnostic** can be built independently at the inventory revision from the AMPS root. Use a new output directory. Record both exit codes. The second invocation deliberately exposes the previous failures.

```bash
p=srcSEP/validation/physics/bastille_moving_shock
mkdir -p test_output/srcSEP
out=$(mktemp -d test_output/srcSEP/planar-baseline.XXXXXXXX)
c++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic \
    -Isrc/models/sep_coronal_cme/include \
    "$p/check_planar_mhd.cpp" -o "$out/check_planar_mhd"
"$out/check_planar_mhd" > "$out/bounded.log" 2>&1
bounded=$?
"$out/check_planar_mhd" --plateau-probe > "$out/deep.log" 2>&1
deep=$?
printf 'directory=%s bounded=%s deep=%s\n' "$out" "$bounded" "$deep"
```

On 18 December 2026 this replay at the inventory revision returned 0 on the four bounded checks and 1 on the deep probe. At 6,400 cells the two local errors were 0.0396833978 and 0.0165470622 against the retained 0.015 limit. The contact and restoration checks passed. These results reproduce the original failure and specify the repair target. A successful build or the bounded result alone cannot release the new solver.

Reconstruct the oracle independently from the following fixture-unit values. The primitive order is $(\rho,p,v_x,v_y,v_z,B_y,B_z)$. Upstream for both shocks is $(1,0.18,0,0.1,-0.05,0.8,0.4)$, $V_s=2.6$, $B_x=0.57$ or $0$. In the shock frame set $m=-2.6$, $u_2=m/r_c$. For trial compression $r_c$ use the tangential amplification $(m^2-B_x^2)/(m^2/r_c-B_x^2)$, $\Delta\mathbf v_t=B_x\Delta\mathbf B_t/m$ and

$$
p_2=p_1+m^2(1-1/r_c)+(|\mathbf B_{t1}|^2-|\mathbf B_{t2}|^2)/2 .
$$

Solve equality of the shock-frame energy flux in $2.2<r_c<2.8$. Verify its physical branch, then transform the downstream velocity to the lab. For the contact use $B_x=0.57$, common $p=0.18$, $\mathbf v=(0.55,0.1,-0.05)$, $\mathbf B_t=(0.8,0.4)$ and left/right densities 2.4 and 1. The initial jump has the left state on its low-coordinate side. Use the numerical units in §10. Neither a rounded compression ratio nor a candidate solver result is the exact state.

Run the new library on the same physical cases through a separate thin fixture adapter. Keep the old fixture implementation as a comparison. A pass requires traversing the actual new solver. The first deliverable should include a minimal build, SI types, the input validator, planar initialization, one HLL step and complete ledger, a failed-step restoration test and an independent exact flux comparison. Do not start a physical event run from that increment.

### E2. Target commands and automation contract

The following are **future interface acceptance tests**. The build owner must implement the targets, build-tree paths and command syntax before reporting them as runnable. Run as a separate shell script. Keep the default AMPS build unchanged. The `planar-release` group includes all mandatory §9.2–9.3 and §10 checks. Register a final mandatory receipt check within each CTest group, ordered after its members, which compares current-run rows and build identities against an independent expected inventory. It must return nonzero for any required missing, blocked or unsuccessful row. Exercise this with an omitted deep mesh and a stale successful receipt. Do not infer full coverage from the CTest exit code without that check.

```bash
set -eu
m=src/axisymmetric_mhd
mkdir -p test_output/axisymmetric_mhd
job=$(mktemp -d test_output/axisymmetric_mhd/amhd-review.XXXXXXXX)
cmake -S "$m" -B "$job/build" -DCMAKE_BUILD_TYPE=Release \
      -DAMHD_SOLAR=ON -DAMHD_MPI=OFF -DBUILD_TESTING=ON
cmake --build "$job/build" --parallel 4
ctest --test-dir "$job/build" -L planar-release --no-tests=error --output-on-failure
ctest --test-dir "$job/build" -L bounded --no-tests=error --output-on-failure
ctest --test-dir "$job/build" -L qualification --no-tests=error --output-on-failure
"$job/build/amhd-run" --input "$m/examples/solar-cap-1.in" \
      --compare-columns --output "$job/cap"
"$job/build/amhd-inspect" --series "$job/cap/full/series.txt" \
      --verify-all --report "$job/verify.json"
cmake -S "$m" -B "$job/no-sun" -DAMHD_SOLAR=OFF \
      -DAMHD_MPI=OFF -DBUILD_TESTING=ON
cmake --build "$job/no-sun" --parallel 4
ctest --test-dir "$job/no-sun" -L planar-release --no-tests=error --output-on-failure
ctest --test-dir "$job/no-sun" -L general --no-tests=error --output-on-failure
"$job/no-sun/amhd-run" --input "$m/examples/magnetic-ring-1.in" \
      --output "$job/ring"
```

The run target writes `full/` and `columns/` in comparison mode. Inspection must return a nonzero code on missing or invalid required data. No run may overwrite an earlier result. Use a separate debug build with address and undefined-behavior sanitizers. Record wall seconds per case independent of the physics time. For AMPS integration use the actual application configuration and native build registered in the target checkout. Do not hard-code an obsolete configuration command. Verify parser application in the executable, build provenance and behavior on one rank before a multi-rank claim.

### E3. Work packages, sequencing and ownership

Package names are planning labels, not permanent test IDs. One integrator owns the public headers, registry, serialization, configuration, build and shared schema. Every other contributor uses the versioned public contract and reports incompatible requirements before changing it. Keep the independent reference separate from the implementation.

| Package | Depends on | Deliverables and completion test |
|---|---|---|
| P0 · Decision | Review | Record owner authority, scope, exact proposal digest and tests. Resolve the red lines in Appendix F. |
| P1 · Oracle | P0 for new development | Independent shock roots, exact integrated states, startup profiles, Lagrangian ramp and cylindrical ring references, and fault vectors. Reproduce the two old local failures. |
| P2 · Core | P0 | Public SI types, geometry, callbacks, mesh indexing, state validation, exact measures, unit and polar tests. |
| P3 · Archive | P0 and frozen schema | Reader, writer, deterministic keyed fixtures and corrupt-input tests. Independent of solver performance. |
| P4 · Fluid | P1 planar reference and P2 | HLL, candidate HLLD, source and RK update, §9.2–9.3 piston tests and §10. A mandatory failure stops dependent serial work and leaves P4 open. |
| P5 · Induction | P2 and shared P4 face contract | Independent CT and corner identities can proceed alongside P4. Integrated toroidal flux, pressure recovery, waves and the non-solar pack require P4 to pass. |
| P6 · Solar | P2 for input preparation, P4–P5 for execution | Hydrostatic and steady verification wind, controlled cap and matched columns only. Additional solar physics follows separate decisions. |
| P7 · Surface and archive release | P3–P6 | Surface identities, volume tracking, classification and support blocks. Pass all serial gates and independent replay. |
| P8 · Parallel | P7 and separate authority | Cartesian process grid over physical indices, halo and global owner rules, reproducible reductions, checkpoint and restart tests. |
| P9 · SEP reader | P7 and separate authority | D1–D5, zero-particle qualification, valid and deliberately unsupported time windows, geometry and derivative tests. |
| P10 · Particle verification | P9 and separate authority | D6–D10, one-way plasma forcing, matched source, two-way particle return, observer and energy tests. P8 is required for parallel producer claims. |
| P11 · Science | P10, event inputs and independent approval | Fixed run matrix and comparison on admitted intervals only. Evaluate separately whether the symmetry invalidates the intended event interpretation. |

**Initial parallel work after approval.** Assign P1, P2 and P3 independently and a fourth contributor to analytic wind and cap input checks. This assignment authorizes no new SEP calculations. Merge type definitions before the P4/P5 split. The reviewer should receive the specification and original input values before candidate output. Do not conflate a failed physical reconstruction with a failed numerical method.

**MPI convention when authorized.** Assign a global oriented face or edge to the lowest global index of its incident physical cells, independent of rank. Exchange two ghost layers and reconstructed traces, solve each shared face once and communicate identical integrated fluxes. Exchange adjacent face results before constructing one shared edge voltage. Broadcast that voltage to all incident owners. Reduce admissible timestep by minimum and refusal by logical OR, including during correction. Use a fixed global summation order or compensated deterministic tree for ledgers. Restore using global indices, independent of the writer layout. Test the pole, an angular seam through the driver and a shock on an interface.

### E4. Required negative tests and release receipt

| Fault injected in a test build or fixture | Expected first failing check |
|---|---|
| One reversed face or missing transverse stress | Opposite transfer, constant-state balance or ring perturbation |
| Wrong sign of $E_\phi$, duplicated edge, independently updated poloidal cell field | Analytic loop motion, signed flux curl or primitive consistency |
| Omit $R$ from angular momentum, rotate velocities without basis derivatives | Axial torque or Cartesian tensor oracle |
| Skip one energy correction or count gravity twice | Total energy ledger and steady pulse |
| Tamper with inventory, delete cut, substitute provider, replay stale generation | Digest, coverage or snapshot binding before PIC motion |
| Interpolate through jump or reuse the same plateau twice | Side identity, jump residual, entropy or motion check |
| Add background velocity to comoving displacement | Double-advection control |
| Apply both grid and kinetic shock work or duplicate a returning proton | Cohort and energy accounting, paired transfer IDs |
| Move an observer discontinuously between cells | Exposure integral and changed-face-phase timing test |
| Write diagnostics from a rejected state | Monotone accepted generation, restart and publication history |

For every run retain the resolved input, revision and dirty diff identity, compiler and MPI versions, executable digest, build flags, physical constants, launch command, rank and thread layout, random key contract, elapsed time, memory, data and reference hashes, requested and completed tests, worst-state indices, signed budgets, convergence series and rejection log. Use machine-readable rows with fields `name, status, reason, predecessor, measured, unit, threshold, oracle, max_location, elapsed_s, artifacts, digests`. Count PASS, FAIL, ERROR and SKIP separately. Missing expected rows are infrastructure errors. After separate authorization for native SEP integration, register its bounded checks in the SEP orchestrator and expected rows in `utility/nightly/runners.long.json`. Preserve original IDs and keep long experiments and raw data outside version control.

### E5. Items deliberately deferred until evidence exists

This document fixes the controlled experiments and software boundaries. It cannot supply a uniquely constrained erupting corona, the 3-D field at an unobserved shock patch, a physical electron/ion temperature partition, a verified scattering law throughout a cloud or an instrument calibration. The following decisions require separate inputs and cannot be filled by an implementing agent from SEP residuals.

- Decide the physical thermodynamic model, incoming boundary combinations, composition and magnetic driving only from a documented background package. If unavailable, keep the quiet and driven verification cases.
- Place a moving discontinuity or a physical lower boundary only after support for both sides exists. Supply the local shock-transition model and diffusion law with uncertainty before interpreting the native accelerator.
- Freeze physical priors, response functions, analysis periods, confidence limits and observational margins before a new campaign. State which observations have already been inspected. No hardcoded data-dependent amplitudes, copied pilot normalizations or selection of a favorable geometry.
- Where a field line changes topology or enters unsupported ejecta, label the time and band explicitly. A scientific null in admitted data and an unsupported interval are separate outcomes.

## Appendix F. Editable review record

Return the marked-up Markdown. For each row enter **recommend**, **revise** or **defer**, followed by the specific reason and proposed replacement where needed. Blank entries carry no approval. A technical recommendation does not activate code or change the standing regional decision.

| Row | Question for the reviewer | Proposed disposition | Decision and comment |
|---|---|---|---|
| 01 | Should the owner grant the §3.5 offline exception for exactly five packs? | Serial planar, axial wave, magnetic ring, verification wind and controlled cap, including standalone verification readback only. Each new application, pack or consumer needs its own decision. No installation or AMPS linkage. | |
| 02 | Can the general library serve a non-solar problem unchanged? | Require a solar-disabled build and an independent pressure-ring solution. Apply the 3% gate on 512 by 1,024. | |
| 03 | Is the axis and geometry scope sufficient? | Controlled 2.5D cap and aligned wind. Defer tilted-topology claims. | |
| 04 | Are the conserved variables and geometric sources complete? | Qualify metric moments, gravity, axial torque and polar parity independently. | |
| 05 | Are HLLD and UCT consistent at ordinary and limiting states? | Require signed induction, distinct degeneracy tests and explicit fallback reporting. | |
| 06 | Are the separate piston criteria and the §10 stop rule appropriate? | Strict 0.015 for the smooth ramp and frozen planar cases. Sudden wall peak diagnostic only. Speed and work gate both pistons. Mandatory failure blocks dependent work and leaves the solver EXPERIMENTAL. | |
| 07 | Can the matched-column experiment isolate transverse effects? | Same code, timestep and radial inputs, full uniform null, lateral inventory. | |
| 08 | Which coronal model is physically supported? | Approve the analytic verification wind only. Review the lower corona separately. | |
| 09 | Is shock/contact recovery sufficiently discriminating? | Independent tracks and fits, width, branch, support and uncertainty tests required. | |
| 10 | Is the file contract durable and sufficient for a separate consumer? | Cross-check seals, time coverage, field interpolation, physical units, side identity and replay. | |
| 11 | Is any in-process AMPS coupling authorized? | Defer. Future reader may consume completed files only. No evolution linkage. | |
| 12 | Is there enough evidence for a moving material line and downstream motion? | Require D3–D5 before particles and a separate volume decision at shock crossing. | |
| 13 | Can particle return and acceleration be distinguished? | Two-way conservation, no double work, matched scattering and absolute convergence. | |
| 14 | Are the verification and fault tests sufficient for parallel operation? | Qualify serial first, then separately admit distributed execution. | |
| 15 | Can the Bastille Day case be used for a physical validation? | Defer pending independent plasma, connection, detector and transport evidence. | |

**Reviewer** — name, affiliation, date and scope reviewed ______________________

**Blocking revisions and alternative tests** — __________________________________

**Project owner** — decision, date, approved scope, exclusions and exact reviewed digest ______________________

**Initial state** — no exception recorded by this draft. The original regional rule remains in effect. The historical planar shock accuracy failures are open. The proposed solver, native connection and event validation are unqualified.

### Proposed cross-reference in the regional scope record

This replaces the proposed `Regional-scope-cross-reference.patch` for future reviews. The December 17 v2 bundle remains an immutable historical record. The following patch is included here so reviewers need only this Markdown file. Its target is the regional decision document in its authorized checkout. It records a pending request only. The relative links address the new core location and the review table above.

```diff
--- a/src/models/sep_corona_swcme/docs/CROSS_RAY_EVOLUTION_SCOPE.md
+++ b/src/models/sep_corona_swcme/docs/CROSS_RAY_EVOLUTION_SCOPE.md
@@ -71,3 +71,13 @@
 expanded closure identity must precede production selection. BG3D-4 and G1
 remain unqualified until actual required evidence exists; reduced-front and
 new bounded kernel PASS results cannot substitute for it.
+
+## Related proposal for a bounded offline exception · 18 December 2026
+
+[Core MHD draft 3.1, §3](../../../axisymmetric_mhd/AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#3-library-boundaries-reuse-and-authority)
+and [decision 01](../../../axisymmetric_mhd/AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md#appendix-f-editable-review-record)
+request serial offline research for planar, axial wave, magnetic ring,
+verification wind and controlled cap problems only. Each new application
+or consumer needs its own decision. No installation, AMPS linkage or
+regional runtime is authorized. The request is pending. It changes no
+provider and waives no BG3D-4 or G1–G4 gate.
```
