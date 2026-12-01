# Phase 2 derivations for review

These calculations address G-2b and G-2c of [the Phase 2 plan](PHASE2_DESIGN.md). Use code units for the single-particle equations unless a Gaussian conversion is stated.

## G-2b moving magnetization and the lag

In Gaussian units the magnetic-field-dependent terms of the guiding-centre particle Lagrangian are $p_\parallel \mathbf b\cdot\dot{\mathbf X}-\mu B$, in addition to the charge coupling to the electromagnetic potentials. At fixed position, velocity and $p_\parallel$, write $P=I-\mathbf b\mathbf b^T$. Then $\delta B=\mathbf b\cdot\delta\mathbf B$ and $\delta\mathbf b=P\,\delta\mathbf B/B$. Thus the magnetic dipole per represented particle is

\[
\frac{\partial L}{\partial\mathbf B}
=-\mu\mathbf b+\frac{p_\parallel}{B}P\dot{\mathbf X}.
\]

This agrees with the intrinsic term and moving electric-dipole term in Brizard and Tronci. Their moving term is proportional to $(\mathbf b\times\dot{\mathbf X})\times\mathbf b=P\dot{\mathbf X}$. The charge cancels because $q/\Omega=m c/B$ in Gaussian units. In D34 the stored GC part of the transport velocity supplies $\dot{\mathbf X}$ in this term. The cited variational equations establish the unpolarized limit. The Phase 1 polarization term and its energy defects enter through D27 and D30. [Brizard and Tronci, equations 5, 17–19 and 30–31](https://arxiv.org/pdf/1602.05030)

In SI, $m v_\parallel V/B$ has units J/T. Conversion of the moment to erg/G multiplies it by $10^7/10^4=10^3$. For one marker, multiply by its represented count $w$ and divide by the Gaussian cell volume when depositing a magnetization density. NORM uses code units for the moment and volume.

The velocity and parallel-acceleration equations use the same $E^*=E-(\mu/q)\nabla B-(m v_\parallel^n/q)\dot{\mathbf b}_{\rm lag}$ at the response location. The drift proportional to $E^*\times\mathbf b$ has zero dot product with $E^*$. Therefore

\[
q\,\mathbf E^{n+\theta}\cdot\mathbf V_{\rm gc}
= m\bar v_\parallel \frac{v_\parallel^{n+1}-v_\parallel^n}{\Delta t}
+\mu\mathbf V_{\rm gc}\cdot\nabla B
+ m v_\parallel^n\dot{\mathbf b}_{\rm lag}\cdot\mathbf V_{\rm gc}.
\]

This follows from the two kernel equations at the same position, before the predictor changes the transport velocity. The lagged magnetic-direction contribution is independent of the solve's electric field and enters the explicit response $(\hat v_\parallel,\hat{\mathbf V})$.

For a periodic grid, the S₂ deposit and the adjoint curl give a field-energy gain $w\,m v_\parallel^n\mathbf V_{\rm lag}\cdot D^+$ at the marker position used for the deposit. Define $D^+=P^n(\mathbf B^{n+1}-\mathbf B^n)/B^n$ and $D^-=P^n(\mathbf b^n-\mathbf b^{n-1})$, with all fields in these two differences gathered at that one position. The net work of this channel per marker is

\[
R_{\partial b}=wmv_\parallel^n
\left[(\mathbf V_{\rm lag}-\mathbf V_{\rm gc})\cdot D^+
+\mathbf V_{\rm gc}\cdot(D^+-D^-)\right].
\]

For smooth time histories bounded away from $B=0$, the fixed-position identity $\partial_t\mathbf b=P\partial_t\mathbf B/B$ gives

\[
\|D^+-D^-\|\le \frac{\Delta t^2}{2}
\left(\frac{\sup\|\partial_{tt}\mathbf B\|}{B^n}
+\sup\|\partial_{tt}\mathbf b\|\right).
\]

The supports of the two suprema are the forward and backward time intervals at the deposit position, respectively. Also $\|D^+\|\le \Delta t\sup\|\partial_t\mathbf B\|/B^n$. The work is second order per step if the two sampled velocities differ by $O(\Delta t)$. A fixture must bound the difference using the actual transport sampling distance, time staggering, the midpoint parallel increment and the startup rule, keeping $B^*_\parallel$ away from zero. A startup with $D^-=0$ and nonzero $D^+=O(\Delta t)$ needs its own first-step budget. A boundary overwrite adds separate field work through the Faraday defect described in §5.4.

### Exact rotating-field check for GCV-17

For the prescribed spatially uniform rotating field, write $a=B_\perp/|B|$, $\psi=\omega\Delta t$, and let $\mathbf e_r$ and $\mathbf e_\phi$ rotate with the field at $t^n$. For the original unprojected lag this subsection writes $D^-=\mathbf b^n-\mathbf b^{n-1}$. On consecutive exact magnetic levels,

\[
\begin{aligned}
D^- &= a(1-\cos\psi)\mathbf e_r+a\sin\psi\,\mathbf e_\phi,\\
D^+ &= a(\cos\psi-1)(\mathbf e_r-a\mathbf b^n)+a\sin\psi\,\mathbf e_\phi,\\
\|D^+-D^-\| &= a(1-\cos\psi)\sqrt{4-3a^2}.
\end{aligned}
\]

The parallel component of the backward chord is $\mathbf b^n\cdot D^-=a^2(1-\cos\psi)$. The continuum derivative is perpendicular to $\mathbf b^n$. In a control with $\mathbf E^{n+\theta}\cdot\mathbf b^n=0$ and spatially uniform B, the unprojected lag used by the design therefore gives the exact parallel update

\[
v_\parallel^{n+1}=[1-a^2(1-\cos\psi)]v_\parallel^n.
\]

Over the fixed duration T its leading relative change is $-a^2\omega^2T\Delta t/2$. Include this first-order contribution in the GCV-17 parallel-velocity replay. In the inductive fixture the electric parallel impulse is added to this contribution. The control isolates the lag error from electric sampling and supplies a reference for the unprojected scheme. Any projection of the backward chord would define a different discrete response.

The approved tangent lag $\dot{\mathbf b}_n=P^n D^-/\Delta t$ removes this parallel impulse identically and has the same linear dependence on the solve's E. Its rotating-field work difference becomes $\|D^+-P^nD^-\|=2a(1-\cos\psi)\sqrt{1-a^2}$. Both replay variants use the same GCV-17 fields, marker starts, step counts and startup history. Production applies the tangent rate to both the response and the particle term of $R_{\partial b}$.

On uniform B, $B^*_\parallel=|B|$ and the velocity difference in $R_{\partial b}$ has a direct bound. Set $F_n=\mathbf E^{n+\theta}(X^{n+1/2})-(m v_\parallel^n/q)\dot{\mathbf b}_n$. Define $F_{n-1}$ using the previous transport point $Y_{n-1}$ and the previous stored $\dot{\mathbf b}_{n-1}$. Its parallel input in the effective field is $v_\parallel^n$ for the regular R1 transport and $v_\parallel^{n-1}$ for its predictor fallback, even though the coefficient of the streaming term is $v_\parallel^n$ in both. Then

\[
\|\mathbf V_{\rm lag}-\mathbf V_{\rm gc}\|\le
|\bar v_\parallel-v_\parallel^n|+|v_\parallel^n|\|D^-\|
+\frac{\|F_n-F_{n-1}\|+\|F_{n-1}\|\|D^-\|}{|B|}.
\]

Here $\bar v_\parallel-v_\parallel^n=\Delta t\,qF_n\cdot\mathbf b^n/(2m)$ includes the chord term. For the regular previous push the spatial difference of the electric samples is bounded using $\|X^{n+1/2}-Y_{n-1}\|=\Delta t\|\mathbf V_{t,n-1}-\mathbf V'_{n-1}/2\|$. In its fallback the distance is $\Delta t\|\mathbf V'_{n-1}\|$. Both are bounds on the actual transport, including its polarization displacement. A prescribed linear electric field gives this spatial difference exactly. The preceding chord formulas apply to exact magnetic levels. If a discrete fixture advances B with midpoint time samples, use its actual Faraday increment in the work bound and compare its magnetic levels separately to the exact rotation.

With a tangent lag, replace $D^-$ by $P^nD^-$ in the particle work and its bound. Since $D^+=P^nD^+$, $\|D^+-P^nD^-\|\le\|D^+-D^-\|$. The projection keeps the work bound and removes the spurious parallel impulse on uniform B. With nonuniform B, the physical projection of the time derivative along $B^*$ still contributes to parallel acceleration through the spatial curl term.

### GCV-17 inductive fixture stability

Let $s=\omega t$, $\mathbf x=\omega\mathbf X/v_{\perp0}$, $u=v_\parallel/v_{\perp0}$ and $\sigma=\Omega_e/\omega=q B/(m\omega)<0$. The normalized electric field in particle units is $\mathbf e=\mathbf E/(B v_{\perp0})$. The card's e1 has $\mathbf b(0)=(a,0,c_b)=(2,0,1)/\sqrt{5}$. The continuous polarization uses the Eulerian derivative $P\partial_s\mathbf e/\sigma$ at fixed laboratory position. In the frame rotating about $\hat{\mathbf z}$, the homogeneous e1 system is

\[
\begin{aligned}
(x',z')^T &= A(y,u)^T,\qquad (y',u')^T=C(x,z)^T,\\
A &= \begin{pmatrix}
1-a^2c_b/(2\sigma)& a-a c_b/\sigma\\
a^3/(2\sigma)&c_b+a^2/\sigma
\end{pmatrix},\qquad
C = \begin{pmatrix}
a^2/2-1 & ac_b/2-a/(2\sigma)\\
\sigma ac_b/2 & -\sigma a^2/2
\end{pmatrix}.
\end{aligned}
\]

Primes here denote $d/ds$. This follows from $\mathbf e=-\mathbf b'\times\mathbf x/2$ in the laboratory equations, then subtracting $\hat{\mathbf z}\times\mathbf x$ from the position velocity in the rotating frame. The determinants are $\det A=c_b+a^2/(2\sigma)$ and $\det C=a^2(\sigma+c_b)/4$. The finest step requires $|\sigma|\ge1024/(8\pi)$. Throughout that range $\det A>0$ and $\det C<0$, so $AC$ has one positive real eigenvalue. The declared continuum model has an exponentially growing mode. A constant $\mathbf E_0$ changes the forcing and leaves this homogeneous spectrum unchanged at fixed cone angle.

The diagnostic replay uses $\sigma=-48$, $\mathbf x(0)=0$, $u(0)=1/2$, and samples the loaded $X^{1/2}$ from the continuum ON solution for every replica. It uses the same cone angle and $\mathbf e_0=0.05\hat{\mathbf y}$ for the e2 diagnostic. The growing exponent is $1.265655\omega$. At the final integer level e1 reaches $|u|\simeq8.55\times10^{12}$ and the reference electric drift reaches $|P\mathbf e|\gtrsim 2.5\times10^{12}$ over the run. This trajectory lies outside the small-drift ordering. The chord and tangent replays give final $e_{\rm db}$ of $0.1014$ and $0.1200$ at $N=1024$, against the proposed $2\omega\Delta t=0.04909$. Both also exceed the proposed limit at the three coarser levels. The primary RK4 reference at $\Delta t/1000$ agrees with a scaled exponential series to within $7.60\times10^{-11}$ on the unit-scaled reference tracks in these diagnostics.

The fixed-B replicas use the exact interval average, endpoint average or analytic midpoint for the half buffer, with the same analytic field at $t^n$ for the old buffer. They evaluate the predictor with $v_\parallel^{n+1}$ in its streaming term and $v_\parallel^n$ in its effective field. At the predictor both velocity arguments use $v_\parallel^{n+1}$ and the lag remains frozen. Startup uses the unpolarized transport at $t=0$, evaluated at the loaded half-step position with $\mathbf b'(0)$ and the initial parallel velocity. The average advances B by the prescribed increment and its relative affine-curl residual is at round-off. The others deliberately hold B fixed to isolate sample differences. Even after tangent projection, using $\mathbf b^n$ in the midpoint parallel force produces a one-step geometric sampling defect proportional to $-\sigma(\Delta s)^2\mathbf e_{\rm mid}\cdot\mathbf b'_n/2$ at fixed position. A pointwise lag estimate cannot support a total trajectory error bound by itself. [Replay instructions and saved results](../../../test/srcGCOrbits/README.md#gcv-17-design-replay)

A direct laboratory-frame RK4 calculation with the same $N=128$ e1
reference step agrees with the rotating-frame solution to within
$1.44\times10^{-11}$ in all four final components. [Lab-frame check](../../../test_output/gc_pic/gcv17-design-replay.AeqFQW/check_lab_reference.out)

### Paired planar control for review

Take $\mathbf b(s)=(\cos s,\sin s,0)$ and

\[
\mathbf e(s,\mathbf x)=
\hat{\mathbf z}\,[\,\mathbf b(s)\cdot\mathbf x-u_0\sin s+e_a\cos s\,],\qquad
u_0=1/2,\quad e_a\in\{0,0.05\}.
\]

This affine field satisfies $\nabla\times\mathbf e=-\mathbf b'$ and $\mathbf e\cdot\mathbf b=0$. Its interval average is the midpoint value multiplied by $\operatorname{sinc}(\Delta s/2)$ at fixed position. Starting at $\mathbf x(0)=0$, the continuum in-plane rotating-frame position has components $x=u_0\sin s+e_a(1-\cos s)$ and $y=u_0(\cos s-1)+e_a\sin s$. Along this trajectory $e_z=e_a$, while $\partial_s e_z|_{\mathbf x}=-u_0$. Consequently the polarization velocity is $-u_0\hat{\mathbf z}/\sigma$ and the direction-drift velocity is $+u_0\hat{\mathbf z}/\sigma$.

In the discrete tangent and OFF trajectories the position and velocity updates in the plane coincide. The electric field is independent of the axial displacement and all electric samples have zero parallel projection. The tangent-minus-OFF axial displacement over $N$ steps is exactly $u_0N\sin(\Delta s)/\sigma$, giving a relative error $1-\operatorname{sinc}(\Delta s)$ against the continuum difference $u_0 N\Delta s/\sigma$. The unprojected chord independently gives $u_N/u_0=(\cos\Delta s)^N$. The algebraic identities hold on the actual R1 map with polarization ON and provide a test of the direction term separately from in-plane transport. At the four replay levels the paired errors are $6.4131\times10^{-3}$, $1.6056\times10^{-3}$, $4.0155\times10^{-4}$ and $1.0040\times10^{-4}$. The normalized work identity residual for the planar runs is at most $2.33\times10^{-16}$. This is a proposed paired and parallel control. The total-trajectory error still exceeds the original card's bound, so a physically supported absolute-trajectory case and its bound remain a separate requirement for the GCV-17 freeze.

### Absolute planar trajectory candidate for review

This candidate replaces the original four-rotation e1 trajectory with a quarter turn and a new initial state. It keeps the four step counts $N=128,256,512,1024$, $\theta=1/2$, the interval-averaged electric buffer, the total position-error metric and its proposed $2\omega\Delta t$ limit. The paired planar control above retains four rotations as a separate test of the direction drift and false parallel impulse.

In dimensionless coordinates, set

\[
T=\pi/2,\quad q_e B_0/(m_e\omega)=\sigma=-672,\quad
u_0=1/512,\quad \mathbf b(s)=(\cos s,\sin s,0),\quad
\mathbf e(s,\mathbf x)=\hat{\mathbf z}\,(\mathbf b(s)\cdot\mathbf x).
\]

The initial rotating-frame position is $(u_0T/2,-2u_0,0)$. The field has zero parallel component and $\nabla_{\mathbf x}\times\mathbf e=-\mathbf b'$. Let $(r,q,z)$ be the radial, azimuthal and axial coordinates in the frame rotating with B. The continuous in-plane equations are $r'=u_0+q$ and $q'=0$. Their exact solution is $r=u_0(T/2-s)$, $q=-2u_0$. The Eulerian electric derivative along the trajectory is $\partial_s e_z|_{\mathbf x}=q$, so $z_{\rm ON}=-u_0s/\sigma$ and $z_{\rm OFF}=-2u_0s/\sigma$. The direction-drift signal is $|u_0T/\sigma|=4.5654190\times10^{-6}$ in position units. Each numerical run loads the exact ON position at $h/2$ with $u^0=u_0$, where $h=T/N$. The comparator is the full ON position at $T+h/2$.

The start follows from the R1 error expansion. In the old frame $\mathbf b^n=\hat{\mathbf r}$ and the half-field coefficient is $(A,C)=(\sin h/h,(1-\cos h)/h)$. R1 first forms $r_*=r+hu^{n+1}/2$ and $q_*=q+h(Ar+Cq)/2$. It advances $(r,q)$ by $h(u^{n+1},Ar_*+Cq_*)$ before rotating this result by $-h$. In the frame of the physical half-time, Taylor expansion for constant $u$ gives the leading local in-plane defect $h^2(r,-q/2-u)$. Setting $q=-2u$ eliminates the leading azimuthal defect. The remaining leading global radial and axial defects are proportional to $\int_0^T r(s)\,ds$, which vanishes for the stated start.

The scalar recurrence evaluates the trigonometric coefficients and full R1 map at 52 and 76 decimal digits. A separate laboratory-frame vector replay agrees to $2.17\times10^{-12}$ relative to the drift signal. The nominal tangent errors are $8.12790\times10^{-4}$, $2.21098\times10^{-4}$, $5.82575\times10^{-5}$ and $1.49760\times10^{-5}$. Their orders are 1.878, 1.924 and 1.960. The OFF control gives $e_{\rm db}\simeq1$. Reversing the direction derivative gives $e_{\rm db}\simeq2$, and using the unprojected chord gives $e_{\rm db}=3.253$ to $0.405$. Both planted incorrect lags exceed the proposed absolute bound on every level. [Absolute-trajectory replay](../../../test/srcGCOrbits/README.md#gcv-17-absolute-trajectory-candidate)

Omitting the R1 predictor gives $e_{\rm db}=5.268$ to $0.656$, also outside the bound at each level. Spatial constancy of the lag in this fixture makes the old-point and predictor-point magnetic time derivatives equal. A check of stored-lag reuse itself needs a separate nonuniform-field witness or an instrumented check of the particle slot used by both mover calls.

**Proposed physical and mesh inputs.** Use $v_{\perp0}=10^6$ m/s and $\omega=1$ s$^{-1}$, so $B_0=m_e|\sigma|\omega/|q_e|\simeq3.82$ nT and $\mu=m_e v_{\perp0}^2/(2B_0)$. Use the corresponding normalizations for the NORM build. Use a cube with dimensionless half-width $0.02$, 16 uniform cells per direction, one rank, centre B and the S₂ gather/deposit pair. $\omega/|\Omega_e|=1/672$, $|\Omega_e|\Delta t$ ranges from 8.247 to 1.031, and $v_{\perp0}/c\simeq0.00334$. B is spatially uniform. The variation of the normalized electric drift across a thermal gyroradius is $1/672$, and $|\mathbf E|/(B_0v_{\perp0})<0.03$ throughout the box. In the tangent replay every marker and predictor has radius below $0.004202$ and the largest half-field sample is below $0.001535$ in the same field units.

At startup prescribe $B^{-1}$, $B^0$, the exact loaded state, and the unpolarized committed velocity of the exact $s=0$ field evaluated at the loaded position. Before every deposit prescribe the corner $E^n$ and take its snapshot. The half-buffer coefficient is $\overline{\mathbf b}=\mathbf b(s+h/2)\operatorname{sinc}(h/2)$ at every corner. Its discrete curl supplies the exact analytic $B^{n+1}$ increment for the affine field. After the production magnetic update, restore the analytic boundary centres in the card's specified call order and check both B and E buffers at the stages that consume them. Record the marker and predictor positions, their field samples and the two R1 stage velocities. A trajectory must stay within the interior-stencil region throughout the run.

**Proposed round-off support.** The parallel oracle is exactly $u_0$. The control uses $e_v\le10^{-10}$ in place of a relative convergence rule for a vanishing reference error. Independently require the following dimensionless input bounds at both marker positions.

- $\|b-b_{\rm analytic}\|\le10^{-12}$, $b_z=0$, and both $|B_h|/B_0$ and $B_\parallel^*/B_0$ within $10^{-12}$ of one.
- $\|\nabla_{\mathbf x}(|B_h|/B_0)\|\le10^{-11}$ and $\|\nabla_{\mathbf x}\times b\|\le1.5\times10^{-9}$.
- $E_x=E_y=0$ and absolute error at most $10^{-13}$ for each old and half electric sample.
- Vector error at most $1.5\times10^{-9}$ for the stored tangent difference divided by $h$, and an absolute dot product with the gathered $b$ no larger than $10^{-12}$.

Under these uniform bounds, the vector $B^*/B_\parallel^*$ differs from $b$ by at most $5\times10^{-15}$ while $|u|\le0.002$. In the parallel equation the mirror term contributes at most approximately $5.0\times10^{-12}$ per dimensionless time and the direct electric and lag terms add less than $1.1\times10^{-13}$. An independently checked cumulative scalar arithmetic allowance of $5\times10^{-14}$ and initial $u$ error at most $10^{-14}$ give a whole-run error below $9\times10^{-12}$. This bound keeps $|u|\le0.002$.

Allow $10^{-13}$ for the initial position error. The combined parallel, field, lag and arithmetic contributions to each R1 stage velocity must fit a $10^{-11}$ allowance. The parallel term uses at most $9\times10^{-12}$, the polarization field-sample term at most $2(2\times10^{-13})/(|\sigma|h_{\min})$, and the remaining drifts, geometry and arithmetic fit the balance. Verify these budgets from the captured data and independent equations, including the rounding of the displacement update. The exact stage velocity has position Lipschitz constant at most $L=1.002$, since $\|\overline b\|\le1$ and $\|\overline b-b^n\|\le h/2$. The R1 endpoint map has Lipschitz factor $1+hL+(hL)^2/2\le\exp(hL)$. The additional absolute error over the full trajectory is therefore at most

\[
e^{LT}10^{-13}+\frac{e^{LT}-1}{L}10^{-11}.
\]

This is $8.47\times10^{-6}$ relative to the drift signal. Including that uncertainty, the maximum $e_{\rm db}/h$ is below $0.067$ and the smallest supported order is 1.086. These are proposed integrity checks for the linked test. If its records cannot verify the budgets, the affected trajectory or order remains undecided.

The linked GCV-17 witness verifies the approved tangent lag, buffer and boundary integrity, and D34 scatter on the quarter-turn fixture. It bounds the work mismatch to $6.95\times10^{-17}$ between the recorded centre magnetization and the signed corner work on the same stencil. The coupled GCV-10 W-db order still needs support for its wave and loading. The separate polarization-model approximation described by D30 remains in the reference. [Linked trajectory and work tests](../../../test/srcGCOrbits/README.md#gcv-17-quarter-turn-trajectory)

### Periodic coupled witness and the W-db order

The periodic C2 development witness starts from $B^0=B_0\hat x$ and a transverse corner mode $E_y=A\sin(k(x-x_{\min}))$ with $k=2\pi/L$. For this axis-aligned mode all four face differences of $C_1E$ agree. The staggered magnetic amplitude of the backward interval is exactly $2c\Delta t A\sin(k\Delta x/2)/\Delta x$ in solver units. The recorded past level is $B^{-1}=B^0+c\Delta t C_1 E^0$. Both current and lag diagnostics are exercised even if the volume-integrated moving work cancels on the initial periodic mode. At the first step the physical perpendicular magnetic variation comes from the self-consistent solve. The diagnostic recomputes the tangent lag from the actual old levels thereafter.

For the formal W-db fixture, the smooth-history estimate gives the upper bound $|R_{\partial b,n}|\le C_n\Delta t^2$ when the lagged transport differs from the old response by $O(\Delta t)$, so a fixed-time absolute sum is $O(\Delta t)$. The acceptance quantity is the prescribed signed sum. Symmetry, phase or the particle loading can cancel its first-order coefficient. The formal prediction therefore needs the declared wave, marker load and time interval, with the pre-step field history prepared on the same discrete levels. It also needs the true residual work and the independent polarization remainder at each level. A work witness with nonzero pointwise current can verify the sign and scaling without providing that quantitative prediction. [Periodic development witness](../../../test/srcGCUniformOscillation/README.md#periodic-direction-lag-development-witness)

## G-2c discrete polarization displacement and inlet limits

Use $Y_n$ for the point at which the mover evaluates transport. It is the predictor in the regular branch and the start position in the predictor fallback. Let $e_n(Y)$ be the gathered electric field from the deposit snapshot for transition $n$, and use $e_N$ for the declared final level. Define the code-unit matrix $K_n(Y)=m P_n(Y)/(q B_n(Y)^2)$ from the transport geometry. At each $Y_n$, the displacement due to the linear polarization term is

\[
\Delta\mathbf X_{{\rm pol},n}
=K_n(Y_n)\{e_{n+1}(Y_n)-e_n(Y_n)+r_n(Y_n)\},\qquad
r_n(Y)=\frac{E^{n+\theta}_{\rm push}(Y)-e_n(Y)}{\theta}
       -\{e_{n+1}(Y)-e_n(Y)\}.
\]

This expression permits callbacks to break the relation between the push's half-field and the next deposit. With $H_n=K_n(Y_n)$, $z_n=e_n(Y_n)$, and an explicitly declared final sample $(H_N,z_N)$, summation gives

\[
\sum_{n=0}^{N-1}\Delta\mathbf X_{{\rm pol},n}
=H_Nz_N-H_0z_0
-\sum_{n=0}^{N-1}(H_{n+1}-H_n)z_{n+1}
+\sum_{n=0}^{N-1}H_n\{e_{n+1}(Y_n)-e_{n+1}(Y_{n+1})+r_n(Y_n)\}.
\]

Both sums have computable absolute bounds. Use the sum of matrix-increment norms times $\|z_{n+1}\|$ for the first. For the second use $\sum_n\|H_n\|(L_{E,n+1}\|Y_{n+1}-Y_n\|+\|r_n(Y_n)\|)$ if the gathered field is Lipschitz on the actual segments. If such a bound is unavailable, use the recorded raw field differences. This identity includes the movement of the sampling point and the actual callback discrepancy.

For uniform constant $\mathbf B$ and spatially uniform fields satisfying $r_n=0$, a marker loaded with initial position offset $K E^0$ carries the endpoint offset $K E^N$. Its magnitude is $\|v_E\|/|\Omega|$ in code units, since $\|v_E\|=\|P E\|/B$ and $|\Omega|=|q|B/m$. If the inlet starts with the unshifted positions, qualify the resulting displacement and face-crossing bias for the chosen fixture. The difference in the positive influx weights with or without a polarization velocity is bounded pointwise by $|\hat{\mathbf n}\cdot\mathbf v_{\rm pol}|$, because the positive-part map is 1-Lipschitz. The corresponding rate difference is bounded by integrating this quantity against the declared upstream coordinate density and the admitted window. For static fields with matching deposit and push levels the polarization flux correction is zero. In the FD/B0 inlet the normal polarization drift at the exact face is also zero because the Dirichlet electric values there are zero at both levels. A position-only pre-step needs a separate interior transport bound.

For a marker of represented weight $w$, the change in the charge paired with a deposition shape $S_i$ is $qw[S_i(X_b)-S_i(X_a)]$. It equals $qw\int_{X_a}^{X_b}\nabla S_i\cdot dX$ for the path. For a birth at $X_f$, split its first-deposit charge into $qwS_i(X_f)$ at crossing plus $qw[S_i(X_b)-S_i(X_f)]$ along its pre-step. Account for removals at their own event locations. The ECSIM midpoint velocity current and the path integral use different sampling, so the discrete continuity defect remains a measured Phase 3 quantity. Under D29 the marker density includes the charge change of the displacement. Adding a second polarization density from that same displacement would count it twice.

### Reservoir coordinates and initialization

For the GCV-18 coordinate-density fixtures, propose that the reservoir declares the gyro-phase-integrated density $f_X(t,X,v_\parallel,\mu)$ per $d^3X\,dv_\parallel\,d\mu$ in the actual transported marker coordinates. The birth face is stationary in $X$. Use the full upstream bi-Maxwellian density $n_u$ for absolute rates (§9.5 item 4), and use conditional normalization only for the draw. Use the same coordinate convention for an initial load, including at $E_\perp^0\ne0$.

When an upstream model supplies density in unshifted coordinates $Y$, it must also supply a valid map $X=F_t(Y)$. The number-measure pushforward is $f_X(t,F_t(Y),v_\parallel,\mu)=f_Y(t,Y,v_\parallel,\mu)/|\det D_YF_t|$ with the parallel velocity and magnetic moment held fixed. If the map also changes those labels, use the full phase-space Jacobian. Require one-to-one coverage of the sampled region. The preimage of the fixed $X$ face can move, and the corresponding normal transport speed in $X$ is $\hat n\cdot(\partial_tF_t+D_YF_t\,\dot Y)$. Use that face and speed to compute crossing weights. A bulk-flow estimate alone does not define this map or its face data.

For constant uniform $\mathbf B$ and spatially uniform $\mathbf E$ with matching time levels, the exact map for the polarization displacement is $F_n(Y)=Y+K E^n$. Its determinant is 1. An initial load specified in $Y$ at $E_\perp^0\ne0$ therefore starts at $X=Y+KE^0$. A load already specified in $X$ is sampled there directly. On a bounded domain, classify shifted positions in physical $X$ coordinates and account for any resulting truncation. The initial shift has magnitude $\|v_E^0\|/|\Omega_e|$. For nonuniform fields the path sum above includes the changes of $K$, transport sample and field buffer, so $Y+K E$ is only a candidate coordinate prescription whose accuracy and domain need a separate bound. In pairing the two densities with a mesh shape, the shift changes a particle's charge contribution by at most $|q|w L_{S_i}\,\|K E^0\|$ when $S_i$ has Lipschitz constant $L_{S_i}$.

### Driven influx and finite-step error

Write $V_0$ for the accepted D33 law, with the proper inlet magnetic geometry. Write $\Pi$ for the polarization velocity of the transported D29 markers, which at a full discrete step is $K(E^{n+\theta}_{\mathrm{push}}-e_n)/(\theta\Delta t)$. For a specified time-resolved reference on the physical $X$ face, the admitted crossing intensity per area and velocity measure is

\[
 g(t,z)=f_X(t,z)\big[-\hat n\cdot(V_0(t,z)+\Pi(t,z))\big]_+,\qquad
 z=(X_f,v_\parallel,\mu).
\]

Integrate $g$ on each face element over $t\in[t^{n+1/2},t^{n+3/2})$ and the declared window. Its integral $G$ is the expected physical number of attempts. For a Poisson count with a common represented weight $w$, the mean count is $G/w$, and the conditional joint draw is proportional to $g$. Uniform independent birth age $\tau=t^{n+3/2}-t$ is exact for a frozen time-independent intensity. A rate changing with time instead changes the age distribution and may couple it to location and velocity. For example, a rate proportional to $1+s$ for $s=(t-t^{n+1/2})/\Delta t$ gives $P(s<1/2)=5/12$ and $\mathbb E[\tau/\Delta t]=4/9$.

For the D33 frozen law write $g_0=f_0[-\hat n\cdot V_f]_+$, where $V_f$ uses the face's $n+1$ fields. For the same integration window,

\[
 D_g:=\int |g-g_0|
 \le
 \int f_X\left(|\hat n\cdot\Pi|+|\hat n\cdot(V_0-V_f)|\right)
   +\int [-\hat n\cdot V_f]_+\,|f_X-f_0|.
\]

This follows from the Lipschitz constant 1 of the positive part. A time-varying admitted support needs an additional integral on the symmetric difference, or a common admissible support declared for the whole time window. The mean count error is at most $D_g/w$. For a bounded observable $\psi$ and two positive rates, the conditional mean difference is bounded by $\|\psi-\langle\psi\rangle_0\|_\infty D_g/G$. Evaluate absolute intensity errors when a reference rate can vanish. A small absolute change in normal drift alone provides no relative guarantee on a grazing inlet.

For accepted events, let $I$ and $I_0$ be the respective trajectory and owner decision indicators. The corresponding intensity difference satisfies $\int|gI-g_0 I_0|\le D_g+\int g_0|I-I_0|$. Thus an accepted count or moment can change when the pre-step crosses a classification boundary even if the face rate is exact. A moment of the endpoint state also needs the error in the observable itself when both paths are accepted.

For a continuous reference characteristic on the interval from entry $t_e$ to placement $t_X=t^{n+3/2}$, let $L_t,L_X,L_v$ bound the variation of $V_0$ in time, position and parallel velocity on the trajectory tube. Let $U_{\max}$ bound the actual transport speed including $\Pi$, and $A_{\max}$ bound $|\dot v_\parallel|$. Let $\delta_f$ bound the difference between $V_f$ and $V_0(t^{n+1},X_f,v_{\parallel,e},\mu)$, for example a logged callback discrepancy. For the position-only pre-step $X_f+\tau V_f$ and frozen $\mu$, direct integration gives

\[
 \epsilon_X\le
 \tau\left(\delta_f+\tfrac12\Delta t\,L_t\right)
 +\tfrac12\tau^2\left(L_X U_{\max}+L_v A_{\max}\right)
 +\int_{t_e}^{t_X}\|\Pi(t,X(t),v_\parallel(t),\mu)\|\,dt .
\]

The half-step time factor follows from $|t-t^{n+1}|\le\Delta t/2$. The retained entry velocity differs from $v_\parallel(t^{n+1})$ by at most $\Delta t\,A_{\max}/2$ when the reference characteristic extends to both times. If $\Pi$ vanishes on the face throughout the interval and is spatially Lipschitz with constant $L_\Pi$, the last term is bounded by $\tau^2 L_\Pi U_{\max}/2$. In particular, the homogeneous FD/B0 lower-face field gives zero face polarization when both gathered buffers vanish there. Interior variation, callback discrepancies and velocity error still need their own bounds. For discontinuous callbacks use direct piecewise or discrete field differences in place of a smoothness estimate. To control accepted counts and slab moments, also bound the weights of events close enough to a body, face, slab edge or D32 threshold to change classification under $\epsilon_X$.

### Checks and proposed release scope

- In uniform $B_z=1$, take $m=1$, $q=-1$, $\Delta t=32$, $\theta=1/2$ and $\partial_t E_x=-1/4096$ in code units, with a lower $x$ inlet and $E_y=0$. D33 gives zero normal speed. The production polarization-on response gives inward speed $1/4096$, despite $B^*_\parallel/|B|=1$. At admitted density $3/2$, its flux per unit area is $3/8192$. The position omission is $\tau/4096$, or $1/128$ for maximum age. With $E_y=1/256$, the missed fraction remains $1/17$ of the admitted crossing flux. These controls prescribe the fields and use rates in transported coordinates.
- In the same geometry, let $E_x$ be a ramp proportional to $-t x$ and use $E_y=u_0=1/256$, so the normal velocity is $u_0+\alpha x$ with $\alpha=1/1024$. The normal polarization vanishes at the face. The production-kernel R1 composition has Jacobian $1+\alpha\Delta t+(\alpha\Delta t)^2/2=2113/2048$, giving the coordinate-density multiplier $2048/2113$ though $B^*_\parallel$ is constant. At $x=0$ the R1 advance differs from $\Delta t u_0$ by $1/512$. The continuum multiplier for this example is $\exp(-\alpha(t-t_e))$. In general, for $U=(\dot X,\dot v_\parallel)$ at fixed $\mu$ and $J=B^*_\parallel$, use $d\log(f_X/J)/dt=-(\partial_tJ+\nabla_{X,v_\parallel}\cdot(JU))/J$. Use the simple $J(X)/J(X_e)$ multiplier only when the measure has zero defect. A driven discrete reference should instead use the Jacobian of the declared discrete map or evolve the weighted crossing population. The static (a), (a′), and (a″) reference hypotheses remain as declared.
- The user approved the initial D33 scope on 2026-11-30. It uses static matching prescribed fields and homogeneous FD/B0 coupling. Verify face buffers, the reservoir normalization, event support and routing at the actual callback. D36 puts the final response and validity decision on the destination owner before the first deposit. A driven extension needs the reservoir coordinate chart, time-resolved fields and sampling law, and flux and trajectory error budgets. These determine whether the extended rate and pre-step must include polarization transport.
- The smooth GC evolution is of the gyro-phase-integrated population. Ages close to zero are part of the crossing distribution. A lower cutoff $\tau>1/|\Omega_e|$ would alter its rate and moments. Application qualification still needs the scale ordering of the GC model and a prescribed mapping if observations describe full-orbit particles crossing a physical detector.

The two prescribed probes above exercise the algebra and production response header. Production sampler, MPI pending-owner resolution and first-deposit tests still require the frozen GCV-18 cases. Before coding, resolve the scope of driven inlet support, the WI-5 magnetic-direction derivative used in LAGGED mode if it is in scope, and the statistical fixture inputs and error budgets. Run the probes from the repository root.

```sh
python3 -I src/pic/gyro/proposal_checks/phase2_checks/g2c_reservoir.py
probe=$(mktemp -d /tmp/amps-g2c-reservoir.XXXXXX)
g++ -std=c++17 -O2 -Wall -Wextra -Werror -Isrc/pic/gyro \
    src/pic/gyro/proposal_checks/phase2_checks/g2c_reservoir_kernel.cpp -o "$probe/g2c-reservoir"
"$probe/g2c-reservoir"
```

### Production D33 face sampler

The initial WI-7 scope is static matching-field reservoirs and the
homogeneous FD/B0 boundary. The implementation in
[`gc_inlet_sampler.h`](gc_inlet_sampler.h) and
[`gc_inlet_sampler.cpp`](gc_inlet_sampler.cpp) validates the common
declared D32 window at each inlet sample. It evaluates the production
GC response with polarization disabled and forms
$\overline V+(v_\parallel-\overline v_\parallel)B^*/B^*_\parallel$.
The sampled $v_\parallel$ and $\mu$ are unchanged. The rate integrand is

\[
n_u\,
 \frac{\exp[-(v_\parallel-u\cdot b)^2/(2\sigma^2)]}{\sqrt{2\pi}\sigma}
 \lambda e^{-\lambda\mu}\,[-\hat n\cdot V_{\rm D33}]_+,
 \qquad \sigma^2=T_\parallel/m,\quad \lambda=|B|/T_\perp .
\]

For a fixed parallel velocity within D32, the inward weight before
clipping is affine in $\mu$. Compute its endpoints using the response
and integrate the positive segment with the exact exponential moments.
Split the parallel integral at the real zeros of the inward numerator
at $\mu=0$ and $\mu=\mu_{\max}$ and integrate in thermal-speed
coordinates with adaptive Gauss–Legendre quadrature. This split
resolves a narrow inward band even when both ends of the parallel
window are outward. The rate reports its quadrature estimate and
bounds any omitted Gaussian tail by its probability times an inward
speed envelope. Its units are physical particles per area per time in
the mover's units. The callback still integrates that rate over the
area and handles the represented marker count.

The joint draw starts from a truncated Gaussian and a truncated
exponential and rejects against the actual inward normal speed.
The upper bound uses the maximum of the quadratic numerator over
the window and the positive D32 denominator bound. A violated
envelope, exhausted draw, or invalid random value has a typed
status. The standalone production test checks changes in absolute
rate at three inlet angles, SI scaling, the coupled $v_\parallel$
and $\mu$ moments, a narrow inward band, and D32/field/kernel
failure ordering. Run from the repository root.

```sh
probe=$(mktemp -d /tmp/amps-gcv18-inlet.XXXXXX)
g++ -std=c++17 -O2 -Wall -Wextra -Werror -Isrc/general -Isrc/pic/gyro \
    src/pic/gyro/gc_inlet_sampler.cpp \
    src/pic/gyro/proposal_checks/phase2_checks/g2c_inlet_sampler_check.cpp -o "$probe/check"
"$probe/check"
```

The standalone check exercises the production sampler, response, and
inlet rate. It has no distributed owner, deposit, restart, or field
callbacks. Those paths belong to the linked GCV-18 cases.

## Discrete slab equilibrium

Use Gaussian solver units and periodic indexing along the slab. Let $B_z>0$ and $D f_j=(f_j-f_{j-1})/h$ be the derivative from centres to corners for fields uniform in the other two directions. For the loaded markers at E = 0, $\mathbf b=\hat{\mathbf z}$, $\nabla\times\mathbf b=0$, and $B^*_\parallel=B_h$. The production kernel's grad-B drift is $v_y=c\mu_G\,\partial_x\log B_h/q_G$. The parallel current vanishes for the paired parallel velocities at equal weight. Define

\[
S_j(B)=\frac{1}{V}\sum_p w_p\mu_{G,p} W^{(1)}_j(X_p)\,\partial_x\log B_h(X_p),\qquad
m_c=\frac{1}{V}\sum_p w_p\mu_{G,p}W^{(2)}_c(X_p).
\]

Then $J_{y,j}=c[S_j(B)+D m_j]$ and $(C_2\mathbf B)_{y,j}=-D B_j$. The discrete Ampère balance is

\[
D(B+4\pi m)=-4\pi S(B).
\]

Thus a reference Picard step integrates $-4\pi[S(B)+D m]$ periodically and adds the single constant that restores the declared mean flux. Periodic compatibility requires $\sum_j S_j=0$. For an even magnetic profile and reflection-paired sample positions with identical $w\mu_G$, $\partial_x\log B_h$ is odd and the total cancels analytically. The planner can preserve that reflection in the load and check the production sum against the round-off budget. Subtracting a measured mean current would change the fixture.

For an even N-periodic one-dimensional mesh, the inverse of D on zero-mean fields obeys $\|D^{-1}_0\|_\infty\le Nh/4$: the value at each centre is the mean of its differences from all other centres, and each difference is bounded along the shorter periodic path. The folded-free S₂ weights give $\|\delta B_h\|_\infty\le\|\delta B\|_\infty$ and $\|\partial_x\delta B_h\|_\infty\le2\|\delta B\|_\infty/h$. On a positive interval $B_h\ge B_{\min}$ with $|\partial_x B_h|\le G$, set $A_1=\max_j V^{-1}\sum_p w_p\mu_{G,p}W^{(1)}_j(X_p)$. A sufficient local contraction bound for the Picard map is

\[
4\pi\frac{Nh}{4}A_1\left(\frac{2}{h B_{\min}}+\frac{G}{B_{\min}^2}\right)<1.
\]

The bound is sufficient when the chosen positive interval maps into itself. The planner can instead use the finite-dimensional Jacobian of the same loading to obtain a sharper estimate. The amplitude, pressure level and marker loading have to be fixed before using either bound. The linked null-evolution run still checks whether finite-precision displacement and full production field updates preserve the balanced state.

## Prescribed mirror controls for GCV-10

On the symmetry axis of either static mirror fixture, the field is along the axis, $\nabla B_h$ is parallel to it and the spatial curl of the unit field direction vanishes there. With E = 0 the S₂ GC kernel therefore gives the parallel kick $v_1-v_0=-\mu B_h'(z_0)\Delta t/m$. The R1 transport is $z_1=z_0+\Delta t v_1$ and the deposit uses $\bar v=(v_0+v_1)/2$. The phase-space state stays on the axis in exact arithmetic. These identities apply while both the start and predictor stencils are away from D25 wall folds.

For M-lin, put $g=B_0/L$. The quadratic S₂ spline reproduces $B_h(z)=B_0+gz$ exactly. The G channel cancels the midpoint parallel and magnetic-mirror work. The remaining physical energy change is the transport remainder,

\[
\Delta W=R_{\rm tr}=w\mu g\Delta t(v_1-\bar v)=-\frac{w\mu^2g^2}{2m}\Delta t^2.
\]

It is negative each step and sums to $-w\mu^2g^2T\Delta t/(2m)$ over the fixed duration T. This expression evaluates the small remainder without subtracting large absolute energies.

For M-bot, put $m\omega_b^2=\mu B_h''$. S₂ reproduces the quadratic profile up to a spatially constant offset, so the parallel kick and transport give the harmonic leapfrog map. Its exact quadratic invariant is

\[
\mathcal I(z,v)=\frac{wm}{2}\big[v^2+\omega_b^2 z^2-\Delta t\,\omega_b^2 z v\big].
\]

The physical energy omits the last term and its change over the run is therefore $wm\,\Delta t\,\omega_b^2(z_N v_N-z_0 v_0)/2$. This supplies an independent endpoint check on the sum of the per-step transport remainders. An endpoint phase for which the leading difference of $zv$ vanishes can suppress the observed order signal. The fixed GCV-10 levels should be replayed with the map and checked for a nonzero remainder margin before the order is scored.
