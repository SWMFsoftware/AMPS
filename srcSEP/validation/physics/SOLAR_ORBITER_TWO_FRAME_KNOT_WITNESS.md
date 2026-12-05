# Finite-time accumulation in the two-branch off-grid pitch process

The controlled, stationary 0.75/0.25 J slab admits a sequence of alternating scattering marks with positive probability and a finite sum of holding times. This prevents qualification of the off-grid process in §6 of the [model proposal](SOLAR_ORBITER_20220831_MODEL_QUALIFICATION_PROPOSAL.md). The counterexample concerns two simultaneously populated branches. The original one-branch B9 chain on a fixed finite pitch mesh has finite exit rates. The discrepancy in *mean* opposing-branch work at 100 s remains a separate unresolved measurement. This witness does not determine how much of that discrepancy comes from particles near these intersecting nodes.

## A pair of attainable nodes

Use the native slab grid and maximum pitch spacing 0.01. Let \(v_0=2\times10^6\) m/s, \(s=(v_0/c)^2\), and let \(y,z\) be the kinetic energies in the forward and backward wave frames, respectively, divided by \(m_pv_0^2\). The dimensionless primed momentum corresponding to either energy is \(P(y)=\sqrt{y(2+sy)}\). Use the input plasma's \(v_A=B/\sqrt{\mu_0\rho}\) and \(\gamma_A=(1-v_A^2/c^2)^{-1/2}\). Define

```text
r = 2 γ_A² − 1        d = 2 γ_A² v_A/v₀        o = 2(γ_A v_A/v₀)²
kₑ = k_edge[30]      u = γ_A q_p B/(kₑ m_p v₀)
```

Here \(k_e=2.47571579466\times10^{-7}\) rad/m. In branch-oriented coordinates the opposite frame's energy is \(r y+o+d P(y)x\), where \(x\) is pitch along the firing wave's direction. The positive node at the spectral edge has \(P(y)x=u\). On that surface \(z=A(y)=r y+o+d u\). In the backward frame use the fourth of nine equal pitch subdivisions going from \(-1\) to \(-u/P(z)\). Its parallel momentum is \(-(5P(z)+4u)/9\). On that surface \(y=B(z)=r z+o-d(5P(z)+4u)/9\).

Starting on the positive node, a backward mark holds \(z\) fixed and puts the particle on the negative node. A forward mark then holds \(y\) fixed and returns it to the positive node. The two-mark return map for forward energy is \(T(y)=B(A(y))\). The intersection satisfies \(T(y_*)=y_*\) at \(y_*=0.50914067115527\), where the two pitches are approximately +0.95855153 and −0.96229150. The energy and pitch are inside the prepared shell. A positive-measure set of initial phases has positive rate to the positive node in any open interval around this energy.

## Accumulation of marks

On \([0.50913,0.50915]\) the counts of subdivisions used above remain constant. The derivative

```text
T′(y) = r [r − (5d/9)(1+s A(y))/P(A(y))]
```

lies strictly between 0.973 and 0.974 throughout. The endpoint values bound it since the derivative of \((1+sz)/P(z)\) is \(-1/P(z)^3\). The return map takes the bracket into itself, so repeated nearest marks contract \(|y-y_*|\) geometrically. The pitch distance to the targeted opposite node on either leg is proportional to \(|y-y_*|\) to first order. For the backward leg this follows from the energy separation \(y-T(y)\) at fixed \(z\). For the forward leg the separation at fixed \(T(y)\) is \(A(y)-A(T(y))=r[y-T(y)]\). Both proportionality factors are finite and nonzero.

The prescribed off-grid rate to the near node is \(gD'/(m h)\), with \(h\) its distance in pitch. Both wave spectra have positive power on either side of the relevant nodes, both pitches have magnitude below one, and the dual width \(m\) has a strictly positive limit. Thus the near-mark rate is of order \(1/h\). Each other rate stays bounded because its link has finite width. The conditional chance of selecting another mark and the mean holding time are consequently both of order \(|y-y_*|\). Since the geometric series converges, the sum of escape probabilities is finite. The probability of continuing forever, the product of the individual continuation probabilities, is strictly positive. Conditional on that sequence, the sum of mean holding times is finite. The holding times are nonnegative, so their sum is finite almost surely on that event. The continuous-time jump process is therefore explosive. Increasing floating-point precision can postpone the first unresolved link but cannot supply an evolution law after accumulation.

## Reproduction and consequence

Run `make -C srcSEP test-solar-orbiter-marked-history` and `make -C srcSEP test-b9-legacy-exchange`. The marked-history suite reconstructs the surfaces and checks the bracket independently. It queries the compiled generator for 96 successive nearest-mark pairs starting at \(y_*+10^{-8}\), compares both destinations with the analytic node map, and compares the decline in waiting time and escape probability with \(T'(y_*)^{95}\). On the backward leg the first and last mean waits were 1.0430 × 10⁻⁴ and 8.3846 × 10⁻⁶ s. The competing-mark probabilities were 2.4343 × 10⁻⁶ and 1.9569 × 10⁻⁷. The test intentionally selects this conditional path to check its rates. The unconditioned probability of a long trajectory entering this neighbourhood is a separate quantity.

A passing witness establishes detection of the defect. The coupled generator remains unqualified. Preserve atomic refusals for ambiguous physical edges, ambiguous powered interior knots and unresolved residence times. An arbitrary jump-count cap, phase snapping or dropping the remaining time would change the process or truncate the sample. A replacement for independent branch-lattice insertion requires review. One candidate uses a common mesh in the two invariant energies, positive conservative marked conductances and finite holding rates at every mesh state. It needs its own physical-wall, measure, payment, convergence and finite-reservoir tests before adoption.
