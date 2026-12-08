# Paired transported front and resolved wave

This is the local physical-performance test for the exact midpoint option in Priority 2. Run each case with laboratory current, diffusion off and midpoint-constant with all three speed fractions fixed at 1/8. Thus κ=h/16 in this mesh study. The numerical coefficient decreases with h. Both arms use the same launch, implicit solver tolerance 2e−13, periodic NORM box 32×4×4, c=1, θ=1/2, compact 81-entry rows and full-orbit Lapenta2017 mover. Space and time refinement are crossed independently. Tests measure engineering criteria proposed in §2 of the improvement proposal. Promotion to an application also needs the existing wind and fast-wave gates.

| Case | Initial state and reference | Window |
|---|---|---|
| front | Vacuum, B_y=f(x), E_z=−f(x), with f(x)=[1+tanh(4 sin(k(x−4)))/tanh(4)]/2, k=2π/32. The two Maxwell characteristics give the exact field f(x−t). The mean is part of this finite-amplitude launch. | t=0…8 at Δt=1/2 or 1/4. At the final sample both fronts have advanced one quarter box. |
| wave | Neutral, cold, resting plasma, n_e=n_i=1, q_e=−1, q_i=1, m_e=1, m_i=25, B₀=25 x̂. A single circularly polarized Alfvén/ion-cyclotron mode propagates parallel to B₀ at wavelength 32. One quiet co-located pair per cell, weight h³, plus coherent velocities from the off eigenvector. Corner E amplitude is 1e−5. | Three continuous wave periods, sampled at 48 or 96 steps per period. |

Use h=1 and 1/2. Both grids cover the same domain and wavelength. Production advances the self-consistent fields and both wave populations through PIC::TimeStep. The particle-free front isolates field transport and has no shock pressure or ion heating observable.

## Independent reference and decisions recorded before the trials

* For the front, compute the exact continuous width 2 asin[atanh(0.8 tanh 4)/4]/k. At each step score the larger width of the two fronts using 10% and 90% crossings from a shape-preserving cubic interpolant within a quarter wavelength of the predicted crossing centre. Check the same estimator on the sampled translated exact profile to within 0.2 coarse cells. Record the largest overshoot or undershoot anywhere in the full window, relative to the unit jump. Require an off overshoot above 0.001, a midpoint overshoot at most half of off, and no midpoint width above the continuous width plus one coarse cell. A control without resolvable ringing is inconclusive.
* For the wave, the continuum frequency is the sub-ion-cyclotron root of ω²−k²−Σ ω_ps² ω/(ω−Ω_s)=0, retaining displacement current. Independently diagonalize the cold two-fluid field/velocity operator. In the discrete operator replace k by K=2 sin(kh/2)/h and use S=cos(kh/2) for each CIC gather or scatter. Advance its four complex amplitudes by the implicit midpoint map, including −κK²B only in the candidate. Launch both arms with the native off eigenvector. Compare both electric and magnetic mode histories and the two species velocities with this independent evolution. The undamped continuum reference sets the engineering criterion. Measure unwrapped phase speed and amplitude loss separately for each physical period and both fields. Require ≤2% error in phase speed and ≤2% excess amplitude loss per period. The off discrete phase bias and the linked-versus-discrete field and velocity error must each be below the 0.4% support budget. Score signed helicity and axial leakage too. Compare plane velocity variance and drift as diagnostics of the cold load.
* Test correctness separately from the physical decision. For the front propagate both staggered Fourier field components by an independent Maxwell midpoint solve, including the full Nyquist component and zero mode. Compare the full history with the linked plane fields within 1e−8 of the jump. For both cases check ownership, population, finite values, the effective solver receipt and the arm's actual EMF record for every nonzero step. Require the worst field-plus-particle energy change less accumulated diffusion work below 0.4% of initial perturbation energy. Record old-field and change work separately. Use a work-sign enclosure of 1e−10 of initial perturbation energy per step. Every midpoint step must be nonpositive within the enclosure and the full run must resolve a loss. Require zero work with diffusion off. All windows inherit the per-step sign bound.
* Save per-case logs, native-binary plane arrays, executable and input identities, commands and machine-readable scores. A malformed or incomplete campaign is ERROR. A measured gate miss is FAIL and retains both arms. Replacing candidate output with off output must be caught. The operator and the wind or bounded-body qualification have separate records.

## Reproduction

Use two private AMPS copies with the local share and util dependencies available. In each tree configure the full-orbit application using the nightly recipe below, then edit the copied top-level fo-application-screen-norm.input before building. Set BlockCells to 16,2,2 for grid 1 and 32,4,4 for grid 2. Check Makefile.def points into that private tree before invoking make.

```sh
./Config.pl -application=test/fo-application-screen-norm -amps-test=off \
  -spice-path=nospice -spice-kernels=nospice -link-option=./share/lib/libSHARE.a
# Set BlockCells in the top-level input for this private tree.
make -j6 amps
```

No runtime mesh override can change these compiled block sizes. From the AMPS root run

```sh
/usr/bin/python3 test/srcGCUniformOscillation/oracle/fo_front_wave.py run \
  /path/to/grid1/amps /path/to/grid2/amps /path/to/new-results --jobs 4
/usr/bin/python3 test/srcGCUniformOscillation/oracle/fo_front_wave.py score /path/to/new-results
```

Python requires NumPy and SciPy. The launcher uses a fresh directory and keeps going after an individual case failure. The scorer returns 0 for PASS, 1 for a measured FAIL and 2 for ERROR. The independent scorer can be rerun without MPI. The binary file stores native float64 in (time, x-plane, 18) order. Its columns are physical cell count, three E components, three B components relative to the uniform guide, fluctuation field energy, then the count, three velocity sums and squared-speed sum for each species. These are sums across the transverse plane. All data use normalized solver units.

## Two-step MPI and limited-reconstruction extension

On the original periodic mesh and native vacuum front, run two full production steps on one and four ranks. After step one, enumerate the actual centre-B and corner-E samples in each assembled Ampère row and compare them with the physical owner at the same wrapped coordinates and field time. Require exact agreement of copied values. Compare both steps against the independent vacuum update to the existing 1e−8 front tolerance. Archive the pre-fix failure. Use an owner refresh as an isolation experiment if discrepancies appear. Keep the original full-window comparisons on each layout.

Trial the existing lagged minmod reconstruction at the original a/c=1/8 against the same native off arm, on both grids and both timesteps, including the three-period wave. Hold all front, wave, work and support thresholds fixed. The reference reconstructs both face states from the previous B independently in physical space at every step. The resulting electromotive force is a known source in the coupled midpoint field and particle equations. Account for generated harmonics in the wave reference. Use the actual signed production work to test the old-time term. A quieter signal alone cannot qualify the method. No coefficient tuning in this trial.

Run the two-step owner check in a fresh directory per layout. Its log and plane file are both inputs to the scorer. From the AMPS root, with absolute paths to the instrumented grid-1 binary and the evidence directory, use

```sh
oracle="$PWD/test/srcGCUniformOscillation/oracle/fo_front_wave.py"
for n in 1 4; do
  d="$results/owner-$n"
  mkdir "$d" || exit 1
  (cd "$d" && OMP_NUM_THREADS=1 mpiexec -n "$n" "$coarse" --fo-front-wave front off 1 1 --two-step >run.log 2>&1) || exit 2
  /usr/bin/python3 "$oracle" two-step "$d" || exit $?
done
/usr/bin/python3 "$oracle" run "$coarse" "$fine" "$results/minmod-4" --ranks 4 --jobs 2 --candidate minmod
```

Repeat the last command with a new directory and `--ranks 1`. The nonlinear oracle resolves the face jump independently for each transverse component and advances all harmonics in the coupled fields and cold velocities. The physical purity check still measures deviation from the launched single circular mode. A calculated harmonic can agree with the discrete oracle and fail physical purity at the same time. For an independent MC forecast run `/usr/bin/python3 "$oracle" preview-mc`. Its output is a discrete-model prediction, separate from a linked run.

## Adoption regression and selective midpoint reference

The driver exercises the ECSIM process-start default for its `off` arm when the command omits `--input`. On a supported uniform periodic full-orbit deck, run the following commands in separate output directories with `coarse` set to the absolute path of the coarse executable and `selector` set to the absolute path of [lagged-minmod.in](reconstruction/lagged-minmod.in).

```sh
mpiexec -n 4 "$coarse" --fo-front-wave front off    1 1
mpiexec -n 4 "$coarse" --fo-front-wave front minmod 1 1 --input "$selector"
```

For exact midpoint diffusion, use the `midpoint` arm with a block specifying `time = midpoint`, `space = constant` and `fixed_speed_over_c = 0.125 0.125 0.125`. Explicit off uses the `off` arm with `time = off`, `space = constant` and `fixed_speed_over_c = 0 0 0`. Each file uses a standalone `#begin magnetic_diffusion` / `#end magnetic_diffusion` block. The fixture checks that the effective setting matches the requested arm. Application drivers can read the same standalone file by calling `MagneticDiffusion::ConfigureFromFile` collectively before their first solve.

The paired launcher copies its candidate file into the evidence packet, records its hash and passes that copy to each candidate run. The scorer checks the effective settings, owner slope counts, Courant number and jump diagnostics.

```sh
oracle=test/srcGCUniformOscillation/oracle
/usr/bin/python3 "$oracle/fo_front_wave.py" run "$coarse" "$fine" "$results/minmod4" \
  --ranks 4 --jobs 4 --candidate minmod \
  --candidate-input test/srcGCUniformOscillation/reconstruction/lagged-minmod.in
c++ -std=c++17 -O2 "$oracle/test_magnetic_reconstruction.cpp" -o "$results/reconstruction-test"
"$results/reconstruction-test"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 "$oracle/fo_selective_midpoint.py" "$results/selective.json"
```

The last command creates a fresh reference result and returns 1 when a physical gate fails. Its coupled model uses the full spatially varying corner diffusivity inside Faraday's curl and rechecks the stored Ampère, Faraday and both species equations after the sparse solve. The rotating constant-magnitude front tests activation and covariance. The compressive front and resolved circular wave use the existing physical criteria. A linked benchmark for a new method requires the paired offline gates first. [Frozen selective-midpoint card](../../src/pic/ecsim/MAGNETIC_RECONSTRUCTION_DESIGN.md#frozen-first-selective-midpoint-trial)

## One-step sensor-feedback, signed modes and front qualification

The B-P2 screen takes a fresh output directory and the archived saturating-law scores. It uses NumPy and SciPy, one BLAS thread, and the same coupled physical scoring code used for the original front and wave. Run from the AMPS root.

```sh
archive=test_output/gc_pic/fo-three-local.4amDN8Vl/p2/result.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/python3 -B \
  test/srcGCUniformOscillation/oracle/fo_magnetic_feedback.py \
  /path/to/new-feedback-results "$archive"
```

The `spectral` rows in `feedback.json` include the physical and carrier-relative one-step radii, eigenvector conditioning, analytic-versus-secant comparisons, and growth of signed magnetic probes. The `wiring` record checks a saved, spatially varying coefficient history against independent curl and energy evaluations, then moves that coefficient by one corner as a negative control. Each compressed history retains the field and species velocity arrays; the physical complex Fourier coefficients include both signed wavenumbers and the stored centre/corner offsets. The probes archive the two actual perturbed trajectories, their coefficient histories, Fourier odd response, work and equation residuals. The `candidate` rows use the existing three-period wave, transported front, rotating front and original thresholds. The run returns 1 on the frozen candidate's physical failure. Return codes 0, 2 and 3 designate PASS, ERROR and SKIPPED respectively on their evaluated gates. The dedicated `linked_trial_eligible` flag checks all applicable rows and allows an expected below-floor native overshoot to remain unscored. [Full scheme and decisions](../../src/pic/ecsim/MAGNETIC_RECONSTRUCTION_DESIGN.md#b-p2-magnetic-feedback-and-transported-front-decision--8-december-2026)
