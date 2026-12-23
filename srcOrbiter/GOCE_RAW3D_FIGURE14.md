# GOCE 3D-RAW comparison with Jorge Figure 14

The [linked oxygen experiments](MANUAL.md#experimental-oxygen-beams)
follow all atoms to escape for one prescribed specimen orientation.
The earlier study below analyzes censored trajectories over several
orientations and smaller collision budgets.

This compares the explicit AMPS collision chain with the published
3D-RAW markers and with the beam-derived context in Jorge et al.
Figure 14. The source measurements informed the published fit.
Agreement here is model reproduction evidence. Independent validation
requires an independent beam dataset. [Jorge et al. (2025)](https://doi.org/10.1021/acs.jpcc.5c01627).

## Controls

Use the fixed Figure 14 coefficients at all five printed incidence angles,
from 0° through 60° at 15° increments. For FEP the published values of
$(A,B,\alpha_n,W)$ are $(0.65,0.60,0.78,45.0\,\mathrm{kJ/mol})$. For
Alodine-coated aluminum they are $(1.15,1.20,0.82,32.5\,\mathrm{kJ/mol})$.
Use a monoenergetic O beam at the Xu et al. reported mean incident energy
of 451.9 kJ/mol. Jorge et al. used the monoenergetic treatment in their
calculations and specified a wall temperature of 100 °C. The paper
requires tracking a specimen-fixed principal axis. The calculations
sample azimuths of 0°, 45° and 90° from that axis, with one run at normal
incidence. These are prescribed directions and no direction is selected
using reference residuals. They sample azimuthal sensitivity and give
no bound over unsampled orientations.
[Digitized source provenance](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/oxygen-beam-xu-jorge/README.md)
· [Xu et al. (2026)](https://doi.org/10.1007/s12567-025-00628-5).

Each case uses 10,000 incoming atoms and a distinct pseudorandom seed.
The default explicit sampler retains any unresolved history as censored
at the computational limit. Sample full histories once to 65,536
microscopic collisions and read back the same paths at 4,096 and 16,384
collisions. This gives a nested calculation of the energy contributions.
The gate failure of the experimental PANTERA transfer remains documented
in the [thermalization study](GOCE_RAW3D_THERMALIZATION.md).

## Energy and trapping quantities

Equation 15 defines the all-incident energy accommodation as
$(E_i-\overline{E_f})/(E_i-2k_BT_w)$. This flux-weighted mean requires
the outgoing energy of every incident. Let $u$ be the censored fraction,
$S$ the sum of resolved $E_f/E_i$ divided by all incidents, and
$h=1-2k_BT_w/E_i$. The finite-sample conditional accommodation
is $(1-S/(1-u))/h$. Since outgoing kinetic energy is nonnegative,
the corresponding **all-incident upper bound** is $(1-S)/h$. Positive
energy on censored paths only decreases this bound. If the plotted
model accommodation is $\alpha_{\rm pub}$, matching it would require
an unresolved mean $E_f/E_i=(1-h\alpha_{\rm pub}-S)/u$ for $u>0$.
A negative required mean implies the reference exceeds the sampled
upper bound for that scenario. A nonnegative mean leaves the match
undetermined. The table gives standard errors from the sampled
histories for the two accommodation statistics and uses the
delta method for the unresolved mean, including its count–energy
covariance. Bounds from figure readback are preserved separately.

Equation 12 estimates the thermal-desorption fraction as
$A_{\rm TD}/(A_{\rm IS}+A_{\rm TD})$, where the two fitted fluxes are
integrated over the outgoing hemisphere. The computationally unresolved
fraction measures all trajectories that have yet to escape at a given
numerical budget. The physical fit and numerical censoring count
different events. In particular a long unresolved trajectory may
subsequently escape with any nonnegative energy. The comparison table
retains the plotted thermal-desorption estimates as reference columns
and calculates no trapping residual from censoring. No replacement
velocity, thermal fraction or detector geometry is inferred for
the unresolved trajectories. [Equations 12 and 15](https://doi.org/10.1021/acs.jpcc.5c01627).

## Results

All 26 cases completed with no sampling failures. At 65,536 collisions,
FEP had 100–1,349 unresolved histories per 10,000 and Alodine had
208–574. At 4,096 collisions these ranges were 102–1,376 and 636–1,723.
The explicit chain leaves a substantial unresolved component even at
the higher budget. Selected values below use the 65,536-collision
budget. The uncertainties shown are one sampling standard error.
The plotted model values have a separate readback bound of 0.000551.

| Material | Incidence | Sampled azimuth | Jorge $\alpha_E$ | AMPS resolved $\alpha_E$ | AMPS all-incident upper bound | Unresolved mean $E_f/E_i$ needed to match |
|---|---:|---:|---:|---:|---:|---:|
| FEP | 0° | 0° | 0.784878 | 0.776413 | 0.808263 ± 0.001271 | 0.17199 ± 0.00738 |
| FEP | 60° | 0° | 0.624642 | 0.618032 | 0.644081 ± 0.002010 | 0.29137 ± 0.02655 |
| FEP | 60° | 90° | 0.624642 | 0.462402 | 0.467917 ± 0.001711 | −15.45728 ± 1.60019 |
| Alodine | 45° | 0° | 0.760881 | 0.753910 | 0.763505 ± 0.001722 | 0.07013 ± 0.04514 |
| Alodine | 60° | 0° | 0.689799 | 0.676680 | 0.683695 ± 0.001916 | −0.28945 ± 0.09773 |

For FEP at 30°–60° incidence and either 45° or 90° sampled azimuth,
the published result exceeds the upper bound by 0.01298–0.15672.
These gaps exceed the readback bounds and the reported sampling
standard errors. Unresolved histories cannot account for such a gap
in these sampled scenarios. At 60° incidence and 0° sampled azimuth
the upper bound allows the published FEP result. Matching it requires
a mean energy of 0.29137 times the incident energy in the missing
population. The diffuse wall flux mean at the stated temperature is
0.01373 times the incident energy. The original specimen azimuth and
the treatment of long histories remain unresolved.

The upper figure panels show conditional AMPS estimates and the
digitized context. The lower panels show the published 3D-RAW
value minus the AMPS upper bound. Vertical bars in the lower panels
add the upper-bound standard error to the figure readback bound.
Beam-derived uncertainty bars where available are preserved in the
CSV. An independent readback reproduced all 78 comparison rows and
468 reported statistics from the trajectory files within $2.31\times
10^{-14}$. The standalone 3D-RAW mechanics tests passed.

[Energy comparison PDF](../test_output/srcOrbiter/goce-phase3-raw3d-fig14-mR5o3S4J/comparison/figure14-energy-comparison.pdf)
· [Full comparison table](../test_output/srcOrbiter/goce-phase3-raw3d-fig14-mR5o3S4J/comparison/figure14-comparison.csv)
· [Independent readback](../test_output/srcOrbiter/goce-phase3-raw3d-fig14-mR5o3S4J/all-row-verification.log).

## Normal incidence with natural escape

The [Liang source review](GOCE_PHASE3_SCATTERING.md#archive24-and-the-original-collision-rule)
motivated a separate calculation at normal incidence for each specimen.
At zero incidence the incoming tangential velocity is zero, so rotating
the principal axes about the normal cannot change the integral energy.
The driver sets both angles to zero. No physical specimen direction is
inferred. The beam, temperature and fixed Figure 14 fits are unchanged.

Each material uses 16 mt19937_64 streams of 256 incidents. FEP uses
seeds 202612190000–202612190015 and Alodine uses 202612190100–202612190115.
The earlier sweep uses separate seeds. Each history can take up to
134,217,728 microscopic collisions. The driver rejects incomplete
histories, replacement velocities, invalid outward states and
inconsistent counts. The two shorter horizons below are checkpoints
within the new sample. All particles escaped by 16,777,216 impacts.

| Material | Pending at 65,536 | Pending at 1,048,576 | Longest path | AMPS energy accommodation ± MC SE | Jorge model | AMPS minus Jorge |
|---|---:|---:|---:|---:|---:|---:|
| FEP | 552/4,096 | 366/4,096 | 14,182,670 | 0.805954 ± 0.001928 | 0.784878 | +0.021076 |
| Alodine | 221/4,096 | 0/4,096 | 336,393 | 0.843432 ± 0.001910 | 0.825787 | +0.017645 |

The reported estimator uses the first equality in Jorge Eq. 15 and
the energy of every escaped atom. The graphical readback bound on
each gray model marker is ±0.000551. The original simulation uncertainty
is unknown. Both discrepancies exceed the AMPS sampling error and
readback bound. These comparisons have no remaining censored particles
or dependence on the beam azimuth. They do not identify the cause of
the disagreement. In particular, the fraction pending at a checkpoint
cannot be interpreted as a measured thermal-desorption fraction.

For a direct author comparison, request the unrounded fits and the
exact incident energy, wall temperature and potential step used in the
Figure 14 normal-incidence calculation. Ask how the long histories were
handled and whether energy accommodation used all exit velocities or a
reconstructed mixture of thermal and impulsive populations.

[Numerical comparison](../test_output/srcOrbiter/goce-phase3-liang-20261219-ltJ8urlM/replay/normal-escape.csv)
· [Commands and input hashes](../test_output/srcOrbiter/goce-phase3-liang-20261219-ltJ8urlM/replay/plan.json).

## Normal incidence with wall-temperature replacement

On 22 December 2026, using AMPS `38d23ad`, Phase 3B tested whether
thermalizing the long histories at the stated wall temperature could
raise the mean outgoing energy enough to match the Figure 14 markers.
The test keeps the published coefficients, 451.9 kJ/mol monoenergetic
oxygen beam and 373.15 K wall. It reuses all 4,096 fully escaped
trajectories for each specimen. Every input CSV, executable and command
is recorded in the campaign manifest.

The optional PANTERA control tests a threshold $K$ at the end of
each upward sequence, including the sequence that would otherwise
escape. It replaces exactly those natural histories whose final
collision count exceeds $K$. At fixed $K$ the expected mean
outgoing energy is the sum of the natural energies for histories ending
by $K$ plus the replaced count times $2RT_w$, divided by the
number of incidents. Substituting this analytical mean for the
replacement draws removes thermal sampling noise. The script evaluates
every distinct subset reached by such a threshold in the archive.

An even more permissive bound replaces any chosen subset of histories,
including selection with full knowledge of their natural outgoing
energy. The mean after replacement cannot exceed the mean of
$\max(E_{\rm natural},2RT_w)$ on these paths. The table's SE is
the Monte Carlo standard error of that envelope mean. The reference
lower bound includes the Figure 14 drawing uncertainty after converting
energy accommodation to outgoing energy by Eq. 15.

| Material | Natural mean | Largest threshold mean | Any-subset envelope ± SE | Figure 14 lower readback | Gap after six envelope SE |
|---|---:|---:|---:|---:|---:|
| FEP | 92.690 | 92.705 | 92.934 ± 0.853 | 101.838 | 3.785 |
| Alodine-coated aluminum | 75.986 | 75.996 | 76.287 ± 0.845 | 83.605 | 2.247 |

All energies and gaps are in kJ/mol. Six new direct executions of
`ScatterInMaterialFrame`, with two materials and thresholds 10, 20 and
40 from the oblique-beam study, drew 20,000 incident paths per case with
independent seeds. All 120,000 exited. All six energy means and six
replacement fractions agree with the expectation from the archived
histories within six combined standard errors. The largest differences are
1.621 SE for energy and 2.357 SE for replacement fraction. An
independent Decimal replay reads the original exit velocities and
recomputes the envelopes, threshold means and direct controls.

At the stated beam conditions, replacing a subset of the AMPS natural
histories by a 373.15 K diffuse flux cannot account for the energy gap
within this numerical and figure readback comparison. The bound
over subsets concerns the sampled paths and expected replacement
energies. The six-SE comparison excludes the unknown uncertainty of
the original model estimate. The calculation cannot distinguish
alternative microscopic potential or collision laws, higher-energy
release mechanisms, or different estimators for the plotted means.
The count-triggered rule still fails the earlier equilibrium and
reversal checks. Full Figure 14 reproduction requires the authors'
unrounded fits, numerical normal-incidence output and the original
potential, beam and energy estimator conventions. Resolving the
separate diffuse–CLL question still requires numerical Figure 8
samples and bin definitions and a formulation that preserves the
wall-temperature equilibrium flux.

[Replacement envelope](../test_output/srcOrbiter/goce-phase3b-cutoff-Vw8KILDS/control/replacement-envelope.csv)
· [Direct controls](../test_output/srcOrbiter/goce-phase3b-cutoff-Vw8KILDS/control/direct-controls.csv)
· [Cutoff sweep](../test_output/srcOrbiter/goce-phase3b-cutoff-Vw8KILDS/control/cutoff-sweep.csv)
· [Independent readback](../test_output/srcOrbiter/goce-phase3b-cutoff-Vw8KILDS/readback.log)
· [Diffuse–CLL evidence requirements](GOCE_DCLL_BEAM.md#physical-qualification).

## Finite-path reciprocity at the published well depths

The Round 2 standalone check uses the exact 45.0 kJ/mol FEP and
32.5 kJ/mol Alodine wells in Figure 14, with the fixed material
coefficients and wall temperature. It draws the incident equilibrium
flux at 373.15 K to test reversibility. The hyperthermal beam is a
separate experiment. For each material, 240,000 trajectories were
started with a separate seeded incident and wall generator. Each
sample was followed for at most 512 microscopic collisions.

A complete forward path and its reverse have the same collision
count. The subset that naturally leaves within 512 collisions is
therefore eligible for a test of reversal symmetry. Its outgoing
marginal need not equal the unconditional equilibrium flux. The
audit uses the existing eight outward-velocity cells from the
[shallower well study](GOCE_LABORATORY.md#3d-raw-anisotropic-finite-well-check).
It compares ordered cell pairs only, retaining all incident paths in
the denominator and leaving censored paths unassigned. The existing
minimum of 100 paired events and six-SE criterion are unchanged.

| Material | Natural escapes | Censored | Pairs passed | Pairs skipped |
|---|---:|---:|---:|---:|
| FEP | 199 | 239,801 | 0 | 28 |
| Alodine-coated aluminum | 2,954 | 237,046 | 9 | 19 |

The 9 scored Alodine pairs show no detected imbalance. The smallest
conditional exact-binomial p-value was 0.3776 in the independent
readback. FEP's richest pair had 13 events. These data do not establish
reversal symmetry for the skipped pairs, the normalization of eventual
escape, or agreement with the published beam. The physical clock for
the well histories and the reference trajectory output remain unknown.
[Counts and scores](../test_output/srcOrbiter/goce-phase3b-round2-AnNbrYcU/raw3d-deep-well.csv)
· [Censoring counts](../test_output/srcOrbiter/goce-phase3b-round2-AnNbrYcU/raw3d-deep-well.log).

## Reproduction

Use a C++17 compiler and Python with NumPy and Matplotlib.

```bash
out=$(mktemp -d test_output/srcOrbiter/goce-raw3d-fig14-XXXXXXXX)
g++ -std=c++17 -O3 -Wall -Wextra -Werror -pedantic -Isrc/models/surface \
  srcOrbiter/test/audit_raw3d_collision_budget.cpp -o "$out/audit-raw3d"
/usr/bin/python3 -B srcOrbiter/tool/compare_raw3d_fig14.py \
  "$out/audit-raw3d" \
  /data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/oxygen-beam-xu-jorge/jorge-figure-14.csv \
  /data/vtenishe/goce/processed/gas-surface-interaction/coefficients/3d-raw-jorge.csv \
  "$out/comparison"
```

The comparison manifest records the resolved input paths and SHA-256
digests. The figure is written in PDF, EPS and 300 dpi PNG. Each case
retains its command, individual trajectories and the independent count
report from the C++ driver.

For the two complete normal-incidence checks use the same compiled
driver and a new destination. This step takes about 1.38 billion
microscopic collisions across the two samples.

```bash
data=/data/vtenishe/goce/processed/gas-surface-interaction
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/check_raw3d_normal.py \
  "$out/audit-raw3d" \
  "$data/benchmarks/oxygen-beam-xu-jorge/jorge-figure-14.csv" \
  "$data/coefficients/3d-raw-jorge.csv" "$out/normal" --jobs 8
```

Test normal-incidence replacement from the full natural-escape archive
with the same compiled diagnostic and a fresh output directory.

```bash
data=/data/vtenishe/goce/processed/gas-surface-interaction
archive=test_output/srcOrbiter/goce-phase3-liang-20261219-ltJ8urlM/replay
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_raw3d_normal_cutoff.py \
  "$out/audit-raw3d" "$archive" \
  "$data/benchmarks/oxygen-beam-xu-jorge/jorge-figure-14.csv" \
  "$data/coefficients/3d-raw-jorge.csv" "$out/normal-cutoff"
```

Compile and run the separate equilibrium prefix check.

```bash
g++ -std=c++17 -O3 -Wall -Wextra -Werror -pedantic -Isrc/models/surface \
  srcOrbiter/test/test_goce_laboratory_raw3d.cpp -o "$out/check-raw3d-reversal"
"$out/check-raw3d-reversal" --fig14-path-prefix > "$out/raw3d-deep-well.csv" \
  2> "$out/raw3d-deep-well.log"
```
