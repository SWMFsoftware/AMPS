# A5 independent numerical reference receipts

## FWE25 single-orbit fixtures W1 and E1

The accepted inputs are binary64 SI quantities in
[a5_shared_orbit_fixture.json](../a5_shared_orbit_fixture.json). One proton
orbit starts at wave-frame pitch `ζ = 1/2` and is stopped at `1/4` or
`3/4`. W1 occupies one magnetic bin. E1 has a spectral boundary at
`ζ = 5/8`. Its directed pitch links read the wave energy in the bin they
traverse. The C1 sensitivity calculation averages the one-sided diffusion
coefficients at that boundary. All three cases exchange energy with their
declared bin.

[w1-e1.json](w1-e1.json) stores independent Radau solutions of the continuum
finite-volume problem and the analytic directed-jump lattice at each pitch
spacing. For a directed transition from `i` to `j`, the population flux is
`n_i q_ij(W)`. Its contribution to the receiving population is positive and
that to the emitting population negative. The magnetic energy change is
`−w ΔK_ij n_i q_ij(W)/2`, where `ΔK_ij = Γ_A u_A p′ (ζ_j−ζ_i)` is
plasma-frame kinetic work per proton. The energy factor ½ converts total wave
energy to magnetic energy. Observables are stopped population and
dimensionless magnetic energies at the frozen plasma-time cuts.

[w1-e1-review.json](w1-e1-review.json) records the cross-check with a separately
assembled C++ finite-volume and analytic lattice solver using embedded
RK5(4). Both solvers replayed every accepted time step using two half steps.
The receipt records the mesh changes, arithmetic allowance and signed
spatial errors. The largest cross-solver allowance was `5.657e−5` of its
corresponding spatial limit. The Radau SHA-256 is
`3cb511ff4a00ed98cca5031706805e8796ff3abc6f7471bfc64d8e70afcd5036`.
The accepted pre-engine review SHA-256 is
`bb7e3756c2dfea14ee39f722e26aab0b71d49818b70d823a37cf517c350c3e17`.

To reproduce the derivations, run from the AMPS root with SciPy and NumPy
available to Python. Use a fresh output directory.

```sh
out=$(mktemp -d)
physics=srcSEP/validation/physics
/usr/bin/python3 -B "$physics/freeze_a5_continuum_chronology.py" --output "$out/radau.json"
/usr/bin/python3 -B srcSEP/test/run_a5_orbit_temporal_study.py "$out/cpp" --jobs 4
/usr/bin/python3 -B "$physics/review_a5_w1_e1.py" --reference "$out/radau.json" \
    --cpp-tables "$out/cpp" --output "$out/review.json"
sha256sum "$out/radau.json" "$out/review.json"
```

The native callback reads [W1.inputs](W1.inputs), [E1.inputs](E1.inputs) and
[FWE25.limits](FWE25.limits). These contain an exact serialization of the
approved fixture, 72 history expectations, and their temporal, continuum and
order limits. The callback verifies their SHA-256 digests, the full JSON
receipts and their independent sources before invoking the production A3
kernel. A stale input produces an asset ERROR. This check requires readable
source assets in the configured AMPS checkout. MPI ranks need no Python
interpreter for FWE25.

```sh
python3 -B "$physics/emit_a5_fwe25_native.py" "$out/native"
for asset in W1.inputs E1.inputs FWE25.limits; do
    cmp "$out/native/$asset" "$physics/a5_reference/$asset"
done
cmp "$out/native/sep_finite_wave_a5_assets.h" srcSEP/util/sep_finite_wave_a5_assets.h
make -C srcSEP test-a5-reviewed-lattice
mpiexec -n 2 ./amps --test FWE25 --test-output "$out/native-np2" \
    --test-json "$out/native-np2.json" --test-junit "$out/native-np2.xml"
```

## FWE24 stopped orbit and two-branch continuum

[The numerical record](fwe24-reference.json) and its [scoring manifest](FWE24.limits) contain a 70-digit Green integral on the absorbing
orbit, seven independent discrete backward exit times, three explicit
nonuniform node arrays and five integrated phase measures for reflecting
ends. In F2 the conservative face flux is proportional to
`W_b (n_left/m_left − n_right/m_right)`. Its change of magnetic energy is
`−w ΔE F / 2`. The two-branch chart uses a single resonant bin per branch,
a Gaussian conditioned on their common support, and cuts at plasma-frame
`T` and `2T`. All 18 wave and variance coordinates use independent Python
DOP853 and C++ RK5(4) calculations on the same spatial grid. Each
implementation bisects its actual accepted time grid. Signed population
minima are diagnostics. The spectral exponential check records its own
binary64 discrepancy. The source comparison of nonnegative uniformization
with time integration uses long double.

Before nominal scoring, a second reviewer regenerated the manifest, verified
its 17 parent hashes, solved R1 independently by 70-digit flux shooting and
evaluated the F2 Gaussian onset with 20–64 Gauss–Hermite nodes. The largest
R1 discrepancy was 0.00875 of its allowed exit error. The F2 mean and
variance rates differed by 3.56e−11 and 2.08e−12 relative, respectively.
The largest difference between the two independent F2 time histories was
0.000905 of its allowance. The [pre-score technical review](fwe24-independent-review.json)
identifies the precise manifest and separate scratch-check hashes.

Candidate regeneration uses NumPy, SciPy, mpmath and threadpoolctl.
The following commands use a fresh directory for the reference studies. The final candidate manifest binds the
historical W1/E1 provenance, both F2 derivations and the canonical SI
fixture. Independent review precedes updating the compiled SHA-256 pin.

```sh
out=$(mktemp -d)
phys=srcSEP/validation/physics
/usr/bin/python3 -B "$phys/derive_a5_fwe24_reference.py" "$out/python.json"
g++ -std=c++11 -O3 -Wall -Wextra -Wpedantic -Werror \
  srcSEP/util/sep_finite_wave_a5_reference.cpp \
  srcSEP/test/a5_fwe24_temporal_reference.cpp -o "$out/time-study"
for side in 81 161 321; do
  "$out/time-study" "$side" "$out/time-$side.csv" || exit 1
done
/usr/bin/python3 -B "$phys/freeze_a5_fwe24_checks.py" \
  "$out/python.json" "$out" "$out/candidate"
```

The native and standalone case write seven R1 tables, three F2 tables and
one invariant table. Each row identifies the coordinate, units, reference,
and type of criterion. A spatial-error or diagnostic row reports the
signed difference. Its pass condition, where applicable, is the multi-mesh
convergence or wall test in the FWE24 specification. The nightly source
suite also emits its historical W1/E1 development tables in the same run.
The reviewed W1/E1 convergence results used by FWE25 remain in their own
receipts above.

| FWE24 criterion | Independent check and recorded result |
|---|---|
| Stopped-orbit hit | Resistance-scale probability at the middle point on seven uniform and three frozen nonuniform meshes. |
| Stopped-orbit mean | High-precision backward solutions on each mesh and a continuous Green integral. The prescribed five meshes also carry the second-order and finest-error gates. |
| Reflecting equilibrium | The independent dual integral supplies the populations. Each node's derivative must lie within 16 binary64 epsilons of its outflow scale. |
| Semidiscrete and trajectory invariants | 4,096 one-face I1–I3 probes, five-color reconstruction of every generator column on each of three meshes, both separately isolated branches, frozen-wave uniformization at two resolutions and separate zero-wave trajectories. |
| Chart volume | Each mesh centre agrees with the direct gyrotropic momentum-space integral within the dimensionless relative allowance. |
| F2 onset | Two independent Gaussian integrals and finite-volume mean/variance initial rates at all three resolutions. Convergence order and finest error are scored for each observable. |
| Support and chart domain | At both horizons all three meshes record edge/outside mass. On the coarse mesh each bin's relative energy is compared after moving supports inward and enlarging the domain separately. |

The mutation command compiles changes only in isolated copies of the reference
module and checks the exact assertion each fault trips. It covers midpoint
resistance, an unweighted reflecting density, whole-wave magnetic payment,
the chart phase measure, a generator sink, reversed branch speed and missing
angular integration.

```sh
python3 -B srcSEP/test/run_a5_fwe24_mutations.py "$out/mutations" --jobs 2
```

## FWE27 exact chronology statistics

The SI inputs define a 5 nT expanding plasma, a signed Alfvén boost on
each branch, a single magnetic bin per branch, and an initial 2×10⁷ m/s
proton. G4 starts one particle at plasma pitch 0.4. G4-2 adds a second at
pitch 0.5. The exact material map leaves parallel momentum fixed and
multiplies transverse momentum and both bin energies by `exp(−H Δt/2)`
in each half step. During collisions the material state is fixed at its
midpoint values. A jump exchanges `ΔW_b=−w ΔE/2` with its own branch.

For 2 and 4 host steps per fixture, the tree solves `dP/dt=Q P` on the
marked paths. After more than six collisions in G4 or four in G4-2, a
path enters an overflow state. Each ensemble has 65,536 replicas. For
`p`, the exact probability of a retained or pooled class, the count
acceptance interval is `ceil(Np−6√(Np(1−p)))` to
`floor(Np+6√(Np(1−p)))`, inclusive. The pooled class includes the
overflow and joint classes with expected count below 25. Both true
overflow paths and retained rare paths belong to this count pool. Only
the overflow paths have *zero* truncated magnetic contribution.

For each branch, the estimator of `E[Y]` averages
`Y = W_b 1(n≤d)` in joules over all replicas. Its absolute six-SE
allowance uses the independently computed `E[Y²]`. The native and
standalone scorers execute an eight-path denominator check through the
same accumulator. The scored family has 82 counts and eight moments.
The four tables also record event-count marginals and conditional energy
means as diagnostics. The exact class-tail Bonferroni sums and the normal
approximation for eight moment tails have separate meanings.

The independent pre-score review solves the no-collision law directly.
For a branch with symmetric targets, summing its two marks eliminates
the drift term, giving `λ=2 W A₀(1−ζ²)/(h² |ζ| J)` with
`J=Γ E_pl p′/c²`. At each cut, the exact survivor is
`exp(−Σ Δt λ)` over both branches and all particles. The review compares
this value against the tree and computes the expected separate changes
for stale rates, a start-time coefficient and Lie ordering. A high-
precision binomial probability recurrence checks the exact rejection
tails independently of SciPy's CDF. The [review record](fwe27-tree-review.json)
and [runtime scoring manifest](FWE27.limits) retain the input hashes and
class membership.

```sh
out=$(mktemp -d)
phys=srcSEP/validation/physics
/usr/bin/python3 -B "$phys/derive_a5_g4_reference.py" --verify "$phys/a5_g4_statistics_candidate.json"
/usr/bin/python3 -B "$phys/review_a5_fwe27.py" "$out/candidate"
g++ -std=c++11 -O2 -Wall -Wextra -Wpedantic -Werror -I . \
  srcSEP/util/sep_finite_wave_a5_g4_score.cpp srcSEP/test/a5_g4_score_replay.cpp -o "$out/replay"
# The a5-reference routine writes these four complete A5.7 sample tables.
python3 -B srcSEP/test/replay_a5_g4_score.py "$out/replay" "$sample_directory" "$out/tables"
```
