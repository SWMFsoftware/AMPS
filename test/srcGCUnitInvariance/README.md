# GCV-13 A physical unit invariance

This Phase 2 WI-2 test compares one physical C2 plasma and the prescribed a3
and b2 guiding-center orbits on three unit systems. C2 runs for 200 production
ECSIM steps with GC electrons, full-orbit ions and polarization enabled. The
prescribed orbits use the production implicit GC mover for 12 pushes each. The
mesh, quiet start, data columns, field time levels and solver tolerance come
from [GCV-05](../srcGCUniformOscillation/README.md) v3 C2 and
[GCV-04](../srcGCOrbits/README.md) a3 and b2. Use one MPI rank and one OpenMP
thread. The runs use seed 100 and no random draws or external data.

| Configuration | SI reference length | SI reference velocity | SI reference mass |
|---|---:|---:|---:|
| SI | metre | metres per second | kilogram |
| NORM-1 | 10⁻⁷ e_AMPS² / m_AMU m | 299792458 m/s | m_AMU kg |
| NORM-2 | 1000 m | 299792458 m/s | 2 m_AMU kg |

Here e_AMPS and m_AMU are the code's documented species constants. In NORM-1,
length and mass are the same as in `InitializeAMUChargeNormalization`. The
exact speed c is the same in all three representations. The NORM-2 length and
mass deliberately differ from NORM-1 to exercise the active factors.

The driver uses the production normalization helpers. For number density the
particle count relation is `n_no = n_SI l₀³`, which preserves `w = n h³/Nppc`.
The magnetic moment scales as `mu_no = mu_SI B₀ / (m₀ u₀²)` because `mu B` is
energy. `gcv13.py` reconstructs the factors independently using the GCV-04
oracle and checks the read-back. The physical parameter declarations, step
count, enabled modes, time indexing and the physical speed of light must
agree exactly. Evaluated floating-point conversions and dimensionless input
read-back have a `1e-14` relative envelope for at most 40 rounding operations.
The C2 input checks include `c Δt/h`, `v_perp/c`, `|Ω_e| Δt`, `ω_pe Δt` and
`w/(n h³)`. Here `v_perp` is the prescribed perpendicular speed from `mu B`.
Orbits have no prescribed plasma density or plasma frequency.

The oracle maps the plasma electric field, parallel velocity, ion velocity,
GC transport velocity and normalized energy back to their physical
representations. For a3 and b2 it compares `X/h`, parallel and GC transport
velocities, magnetic moment and normalized energy. C2's quiet start is
checked by marker and corner counts, rank/configuration, initial field,
weights, and all subsequent diagnostics. A trajectory metric is the largest
absolute difference over matched steps divided by the largest magnitude of
that observable over the two trajectories. The maximum of the metrics over
all pairs and fixtures must be at most `1e-11`. The energy reconstruction
includes the parallel/ion kinetic, magnetic moment and polarization energies
and the varying electric field energy for C2. For the prescribed orbit it
uses the analytic field at the push endpoint. Fixed units for the inverse
conversion and peak normalization give the same metric as normalizing each
observable by any one shared positive physical reference scale.

The expected agreement is at or below `1e-12`. Using the old reduced-speed
normalization fails input integrity. Mismatched inputs, incomplete runs, an
unqualified C2 solver step and nonfinite diagnostics produce `ERROR`.
A complete run exceeding the science threshold produces `FAIL`. A linked
comparison can report `PASS` for this matrix only. Formal plan qualification
also requires GCV-04 and GCV-05 on the same production source.

## Procedure

Build the SI and NORM executables in isolated AMPS checkouts with the
GCV-04 and GCV-05 build adapters. Retain the build logs, application inputs,
source revision and diff in the campaign output directory. Then run

```sh
python3 test/srcGCUnitInvariance/gcv13.py prepare "$out/runs"
python3 test/srcGCUnitInvariance/gcv13.py run "$out/runs" \
  --plasma-si "$plasma_si" --plasma-norm "$plasma_norm" \
  --orbit-si "$orbit_si" --orbit-norm "$orbit_norm"
python3 test/srcGCUnitInvariance/gcv13.py check "$out/runs"
```

The run records each executable SHA-256, MPI command, input hash for C2 and
stdout/stderr. Executable read-back, raw trajectories and `result.json` are
kept alongside the parameters. No existing result directory is overwritten
by `prepare` or `run`. Store campaign output under `test_output/gc_pic/GCV-13/`.

## First linked comparison

All nine cases completed in `test_output/gc_pic/gcv13-development.xMet7W/`.
The peak relative difference was `4.1302209597e-12` for the C2 ion velocity
in NORM-1 versus NORM-2. The a3 and b2 peaks were `3.056e-15` and `5.517e-13`.
The comparison passed the frozen `1e-11` threshold. The C2 peak exceeded
the initial roundoff-based expectation of `1e-12`.

The campaign's `analyze_midpoint_residual.py` repopulates the residual in
the independently derived C2 midpoint form `A d[n+1] − B d[n]`, where `d`
is the difference of the mapped trajectories. Propagating the field and
particle rows separately with `A⁻¹ B` gave peak ion differences of
`4.0602e-12` and `1.4669e-13`, respectively, for NORM-1 versus NORM-2.
Across the three runs the recorded true relative residuals were at most
`4.437e-14` with the frozen per-step tolerance `4.5e-14`. The difference was
dominated by the field equation residual in the production step.
The sum of the two single-run GCV-05 electric-field error bounds is
`1.3294e-11` for C2 at the declared tolerance. It exceeds the `1e-11`
comparison threshold and leaves the observed matrix PASS as a measured
result on this build. Future error budgets for this comparison need to
include the solve residual term.

The Phase-1 GCV-05 scope passed in the associated 24-run SI/NORM matrix.
GCV-04 passed all base and sphere gates independently in SI and NORM using
the same WI-2 production source. The checker control with a `1e6 m/s`
normalization read-back produced `ERROR`. A separate control that perturbed
one ion velocity in copied diagnostic output produced `FAIL`.
