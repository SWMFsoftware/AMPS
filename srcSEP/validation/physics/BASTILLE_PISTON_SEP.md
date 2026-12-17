# Parker transport on the Bastille Day piston histories

This conditional engineering calculation transports pitch-angle-averaged
protons through a spherical radial column with tabulated plasma
velocities and magnetic fields from the earlier-start piston runs. A
carbon copy of the particle state at the last fitted epoch, 11:33:43.337
solar UTC, initializes two control branches alongside the active branch.

| History | After the last fitted epoch |
|---|---|
| R0 | Evolving plasma, ambient scattering, zero selected-shock work and zero new seeds |
| R1 | Evolving plasma, active scattering and work at the outer compression, zero new seeds |
| R2 | Same as R1 with continuing seed injection |
| Fresh | Same as R2, starting with no particles at the join |

## Carrier plasma and source

The runtime checks the piston case receipt and pins the bytes of the
cell, compression-region and timeline tables. Each stored cut has
separate one-sided states at the outer compression centroid. Both fits
use the near stencil used in the shock readback. Cells in adjacent
compression regions are excluded from the one-sided stencil. A case
stops at the preceding valid epoch if it encounters an unsupported cut
after the join. It refuses a gap in the time series or an outer
compression whose speed is at or below the plasma speed on either
side. This outer-region selection is an explicit intervention for
the engineering calculation. The [per-region physical checks](BASTILLE_COMPRESSION_TRACKS.md)
are independent of the choice of accelerator. No tuning uses SEP
measurements.

Within each time interval, the carrier boundaries and outer compression
move linearly between archived positions. On each side, velocity and
radial magnetic field are interpolated in a normalized moving radial
coordinate. The shared Parker solver uses spherical cell volumes,
face-relative velocities and a single shock cell. Smooth adiabatic work
comes from radial velocity divergence with the selected shock jump
removed. Secondary compressions contribute to the resolved smooth
profile. Shock work adds only the selected jump. The inner and outer
material boundaries have zero relative advection. The outer particle
boundary absorbs by diffusion and the inner boundary has zero diffusive
gradient.

The imposed scattering is Bohm diffusion within 100 million metres
upstream and through the downstream column, with a second 100 million
metres upstream transitioning to an ambient mean free path. The
ambient mean free path is `0.06892 AU` at 1 AU and 0.48 MeV, scaled
linearly with radius and as momentum to the one-third power. R0 uses
that ambient law throughout. The active branches seed 0.1 MeV
protons at a fraction of \(10^{-6}\) of swept upstream protons.
Integrate \(n_p u_1 A\) and the incident energy flux with four Gauss
nodes over each step. The step uses the mean seed rate and preserves
the seed number and kinetic energy when depositing between momentum
centres. Each interval and the cumulative ledger apply a 1% incident
kinetic energy cap to seed energy and positive shock work. The momentum
grid includes an exact 10 MeV bin face.

The coupled calculation begins at the first epoch with complete
two-sided stencils and zero initial SEPs. At the join the three
branches share the same accepted prefix and cumulative ledger. The
fourth branch isolates the contribution of fresh injection using its own
initially empty state. The integration records particle number and
kinetic energy, shock work, signed smooth work, terminal losses and the
number at or above 10 MeV remaining in the modeled radial domain.
These figures are inventories in a chosen solid angle of \(10^{-4}\)
steradians. A prediction at a spacecraft requires a connected magnetic
tube, observation geometry and a detector response.

## Coupled results

Both 2,560-cell piston cases reach 12:38:04 solar UTC from the same
10:48:52 start. The table gives the inventory at or above 10 MeV, in
units of \(10^{26}\) protons, using 64 transport cells per side and
a 15-second maximum time step.

| Contact history | R0 | R1 | R2 | Fresh |
|---|---:|---:|---:|---:|
| Lower | 2.97 | 13.49 | 35.94 | 22.45 |
| Upper | 3.27 | 19.57 | 53.80 | 34.24 |

Across the coupled runs and resolution controls the worst relative
closure and cohort-addition residual is below \(8\times10^{-16}\).
For the 2,560-cell piston
inputs, doubling the transport resolution and halving its time step
changes the R2 inventory at or above 10 MeV by 2.9% (lower) and
0.052% (upper). The lower R1 total kinetic energy changes by about 19%.
Separate lower-case controls attribute most of that sensitivity to the
transport grid. Halving the maximum time step at 32 or 64 cells changes
R1 energy by 0.4% at each resolution. Doubling the cells on each side at
fixed time step changes it by about 18%. A third resolution of 128 cells
per side and a 7.5-second limit raises R1 energy by a further 11% and the
R2 inventory at or above 10 MeV by 1.1%.
The convergence evidence is specific to each quantity. R1 differs
from R0 in both scattering and shock work. The exact cohort contrast
for new supply is R2 minus R1.

The upper 640-cell run stops at 12:12:52 solar UTC because the next
cut has too little space for its downstream stencil. Keep that partial
history separate from the full-duration comparisons. The inferred
outer region does not meet the local fast-shock screen at all epochs
in either full-duration case.

[Lower-contact receipt](../../../test_output/srcSEP/bastille-piston-sep-lower-exact10/receipt.json) ·
[Upper-contact receipt](../../../test_output/srcSEP/bastille-piston-sep-upper-exact10/receipt.json) ·
[Resolution controls and exact commands](../../../test_output/srcSEP/bastille-piston-sep-lower-exact10/resolution-controls.json) ·
[ASan and UBSan receipt](../../../test_output/srcSEP/bastille-piston-sep-exact10-asan/receipt.json)

The sanitizer run used `ASAN_OPTIONS=detect_leaks=0` because the
traced sandbox prevents LeakSanitizer from inspecting the process.

## Reproduce

From the AMPS root, after running the [refined piston campaign](BASTILLE_PISTON_PREHISTORY.md)
with diagnostics enabled:

```sh
driver=srcSEP/validation/physics/bastille_moving_shock/run_piston_sep.py
cases=test_output/srcSEP/bastille-piston-stream-b-refined-20261217
/usr/bin/python3 -B "$driver" test_output/srcSEP/piston-sep-replay \
  --piston "$cases/lower-contact-n2560" "$cases/upper-contact-n2560"
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --only bastille-piston-sep --output-dir test_output/srcSEP/piston-sep-regression
```

The manufactured verification fixes the gas and moving shock speeds,
then independently integrates the swept source and checks the branch
interventions, conservation and cohort addition at two resolutions.
The coupled transport refinement doubles the number of cells on
each side, from 32 to 64, and halves the maximum time step from 30 to
15 seconds on the same background. The observational event remains
**SKIP** until a supported shock, contact and time-dependent plasma
history can be associated with the connected tube.

## Shock work and spatial controls

The additional control keeps the active arm's scattering, moving
geometry, smooth compression and absorbing upstream boundary in R0.
Both R0 and R1 stop injecting at the join. R1 continues the localized
shock work. R0 suppresses it. Every output field in R1, R2 and the fresh
cohort agrees exactly between the runs that change only R0's scattering.

An independent stationary benchmark tests the transient spatial
operator without a time-step error. At a constant planar shock, one
backward Euler update from the empty state with step \(1/s\)
computes the numerical resolvent. The reference solves
\(\kappa g''-u g'-s g=0\) on each side, with zero density at the
upstream end and zero gradient at the downstream end. It joins the
two exact face currents with the shock's conservative momentum-bin
balance. This shares the log-momentum bins and isolates spatial error.
Refining from 16 to 32 to 64 cells on each side and shrinking the shock
cell gives maximum shock-trace errors of 0.982%, 0.246%, and 0.0613%.
At 64 cells per side, a deliberately wide 40 km shock half cell raises
that error to 26.5% while the relative number and energy ledgers still
close within \(6\times10^{-17}\).

The event-profile test holds the maximum step at 15 s and the momentum
grid fixed. At 64 cells per side, shrinking the shock half cell from
500 km to 5 km changes the absolute final R1 energy by less than 0.08%
in either profile. The lower-contact sensitivity comes mainly from
the resolution outside the shock cell. In the matched-scattering
control at 5 km, the 128-to-256 side-cell refinement changes the
absolute final R1 energy by 8.84% for the lower profile and 0.49% for
the upper profile.

| Profile | R0 final energy | R1 final energy | R1 − R0 final energy | Additional shock work | R1 − R0, count ≥10 MeV |
|---|---:|---:|---:|---:|---:|
| Lower contact | 1.735 | 1.763 | +1.64% | 0.430 | −1.03% |
| Upper contact | 2.013 | 2.053 | +2.00% | 0.677 | −2.38% |

Energy entries are in \(10^{16}\) J in the modeled tube at 256 side
cells. Additional terminal losses account for about 86% and 93% of
the additional shock work in the lower and upper cases, respectively.
The R1–R0 difference in final energy is stable to within 1% from 128
to 256 side cells even as the absolute energies move. On the legacy
64-cell comparison, changing both scattering and shock work increases
the R1 energy over R0 by 351–401%. That larger contrast includes
the substantially different retention of particles under the two
prescribed scattering laws. The quantities are tube inventories and
energy ledgers under the assumed piston histories. They do not
establish a spacecraft flux or convergence of the lower absolute
energy.

~~~sh
driver=srcSEP/validation/physics/bastille_moving_shock/run_piston_sep.py
cases=test_output/srcSEP/bastille-piston-stream-b-refined-20261217
/usr/bin/python3 -B "$driver" test_output/srcSEP/piston-work-replay --work-study \
  --piston "$cases/lower-contact-n2560" "$cases/upper-contact-n2560"
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir test_output/srcSEP/piston-work-regression \
  --only bastille-piston-sep --only bastille-shock-resolvent
~~~

[Lower work and mesh controls](../../../test_output/srcSEP/bastille-work-isolation-lower-20261217/receipt.json) ·
[Upper work and mesh controls](../../../test_output/srcSEP/bastille-work-isolation-upper-20261217/receipt.json) ·
[Sanitized moving-profile test](../../../test_output/srcSEP/bastille-work-isolation-asan-20261217/receipt.json)
