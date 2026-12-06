# Constrained full-orbit Gauss projection on the periodic 8³ lattice

## Local verification card

Exercise the matrix-free periodic charge projection and re-deposit actual AMPS
markers with `ComputeNetCharge(false)`. Use the standalone full-orbit NORM
application deck with four cells per block in every direction, unit mesh
spacing, one and four MPI ranks, laboratory current, legacy correction off,
stationary laboratory frame, θ=1/2, Δt=1/4, and uniform Bz=1/8. Both species
have unit base represented charge magnitude in the reference loading. Cold
particles have zero velocity. No observations or physical timestep are used.
These are prescribed old and new snapshots for a fixed-field numerical test.

The source is b=η Rγ/(4πγ), with γ=0.51, η=1/2 and
Rγ=div E−4π[(1−γ)ρold+γρnew]. Also save R½. For this card only, cap the
entire direction with one scale so that max over particles and axes of
|δX_d|/h_d ≤ 1/64. Test the Moore–Penrose displacement with one explicit
eligible species, unit periodic cell volume and the other species frozen.
A fresh production charge deposit measures the actual endpoint residual.
A material unsupported component refuses the whole move. A same-cell CIC
knot crossing is counted and re-deposited; a proposed change of particle bin
or an initially nondifferentiable CIC shape refuses the whole transaction.

| Case | Input and expected outcome |
| --- | --- |
| axial | Spectator weight 1+cos(2πx/8)/256. Correctable longitudinal charge. |
| field | Neutral paired loading in Ex=sin(2πx/8)/32 at the corners. Correct the real nonzero discrete field divergence. |
| oblique | Spectator weight 1+(−1)^(x+y+z)/128. Correct the three-direction Nyquist charge. |
| mixed | Sum the axial and oblique perturbations and a second axial harmonic sin(4πx/8)/256. Test a multi-iteration solve. |
| capped | Axial weight amplitude 1/4. Require active cap and measure the realised reduction. |
| mean | Uniform excess spectator weight 1/64. Constant source is incompatible. |
| blind | Oblique weight as above, eligible markers on the y,z integer planes midway between centres. The checkerboard is blind even at zero mean. |
| sparse | Load x=0,1,4,5 only. Opposite ±1/64 spectator excess in the two disconnected components plus alternating ±1/256 inside each. Both projected and unresolved responses must be nonzero. |
| knot-cross | Active x offset 1/2+1/512, axial spectator weight amplitude 1/32. Require a same-bin CIC crossing and exact endpoint accounting. |
| bin-cross | Active x offset 1−1/512, same axial excitation. At least one capped trial would change bins. All markers retain their positions. |
| knot-start | Active x offset 1/2. Reject the undefined two-sided derivative before the solve. |

x,y,z in the weights are integer cell indices. Other launch offsets are 3/4.
The spectator starts 1/32 cell further towards +x in the old charge snapshot,
then moves to its declared new position. Both arrays are measured using the
production deposit. The field-only case uses the same neutral uniform loading.
Run each case with electrons and ions selected in turn. No random sampling.

Independently assemble the scaled charge derivative A from all recorded
eligible markers, diagonalize A Aᵀ and discard eigenvalues below 1e−12 of the
largest eigenvalue for these fixtures. Compare the per-marker displacement,
projected density, exact CIC before/after densities, true residuals and
conserved global charge with absolute tolerance 2e−11 in the specified NORM
units. Compare the marker and density arrays across layouts within the same
bound. For uncapped axial and oblique excitations require the residual gain
within 1e−3 of 1−η; compare the full nonlinear response in every case.
The solve uses 1e−14 for the Frobenius-scaled normal residual, 1e−10 for
relative compatibility and at most 1024 iterations. Geometry refusals and
unsupported sources must match the declared outcome, with exact preservation
of every marker on refusal, every spectator, and every velocity throughout.
Numerical disagreements are FAIL; missing/corrupt records and runtime errors
are ERROR. A refusal control passes only if the expected reason is witnessed.

## Reproduction

In a private checkout with AMPS's normal host MPI build dependencies, configure
the full-orbit application, set its compiled block geometry, and build.

```sh
./Config.pl -application=test/fo-application-screen-norm -amps-test=off \
  -spice-path=nospice -spice-kernels=nospice -link-option=./share/lib/libSHARE.a
sed -i 's/BlockCells=16,16,8/BlockCells=4,4,4/' fo-application-screen-norm.input
make -j6 amps
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 test/srcGCUniformOscillation/oracle/fo_gauss_projection.py \
  ./amps /path/to/new-results
```

Each MPI process writes its owned markers. The first two columns are the
physical cell ID and the eligible flag, followed by signed represented charge,
old position, pre-correction position, proposed displacement and final position.
The centre file contains the physical ID, old and new charge before correction,
div E, requested density change, projected linear change, and the actual charge
after re-deposition. The JSON includes the spectral rank, unsupported fraction,
modal gain, leakage and residuals. A process exit of zero means the receipts
were written. The independent scorer decides the numerical outcome.

The standalone MPI control also checks a known length-squared potential on
a translated mesh with unequal spacings, an empty eligible population, zero
RHS, exhaustion of the iteration budget and a cap set by the smallest cell
width. The exact reference uses Q=−2, h=(2,1/2,1), λ=C+(−1)^x/128.
Its alternating displacement is +2(−1)^x/(128 h_x).

```sh
mpicxx -std=c++17 -O2 -Isrc/pic test/srcGCUniformOscillation/oracle/periodic_gauss_kernel.cpp -o /tmp/amps-gauss-kernel
mpiexec -n 1 /tmp/amps-gauss-kernel
mpiexec -n 4 /tmp/amps-gauss-kernel
```

## Nonlinear endpoint transaction

The same linked fixture and independent SVD/charge evaluator also exercise
the time-step correction API. Use the same 4³ block periodic build and run
the scorer with `--transaction` in a new output directory. This adds the
zero-request control for both species and allows a committed bin crossing.
The mover can exchange ownership before re-deposition. Every case compares
signed represented charges, old and new densities, particle positions and
velocities, returned displacement, actual bin and knot crossings, and the
receipt on one and four ranks. The transaction trace provides outward-rounded
intervals for predicted target decrease, actual decrease, and full-norm
decrease. The independent endpoint objective must be consistent with the
recorded intervals. The kernel controls inject an inadequate first trial,
exhausted trials, uncertain predicted decrease, a full-norm increase,
geometry failure, a regional material veto and nonfinite data.

```sh
c++ -std=c++17 -O2 -Isrc/pic test/srcGCUniformOscillation/oracle/gauss_trial_control.cpp -o /tmp/amps-gauss-trial
/tmp/amps-gauss-trial
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 test/srcGCUniformOscillation/oracle/fo_gauss_projection.py /path/to/amps /path/to/new-results --transaction
```

For planted scorer faults reuse `--fault-controls-from /path/to/mixed-electron-4`
with the same executable argument and a fresh output directory. This tests
the settings receipt, old charge, achieved versus predicted improvement, and
an erroneous endpoint density that preserves every axial Fourier coefficient.
