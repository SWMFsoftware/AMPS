# Diffuse–CLL oxygen–silica beam comparison

The velocity marginals in Appar and Poovathingal's Figure 8 are most
consistent with a folded normal velocity and independent transverse
phases among the four published-equation interpretations tested here.
This combination has a folded normal term from Table 2 and the separate
transverse phases of Appendix A, Eq. (A.21a). The figure supports that
combination of marginal shapes. The original sampling program and
author-supplied numerical distributions remain unavailable.
[Published article](https://doi.org/10.1016/j.ast.2025.111550).

## Beam and figure extraction

The benchmark uses the Table 3 fit for 5 eV atomic oxygen on amorphous
silica at 60° from the outward normal and a wall temperature of 675 K.
The incident normal velocity is negative, the in-plane tangent follows
the incident projection, and the transverse tangent completes that
frame. The original Table 3 accommodation and scale coefficients enter
all four cases without adjustment. The energy ordinate compares
velocity magnitudes through the dimensionless ratio $E_f/E_i$.

The driver reads the published PDF from `~/Archive21.zip` or takes it
directly. It verifies the PDF SHA-256 and uses Poppler `pdfimages` to
decode the 1750 × 1550 image on PDF page 11. The pixel-to-plot transforms
are affine fits to labeled tick centers. The largest connected component
of blue pixels in each panel gives the DCLL trace. Its vertical midpoint
in each column supplies the readback. Raster bounds use the blue stroke
extent, the largest tick-fit residual and a 1.5-pixel allowance for
tick location and raster sampling. The MD overlay uses readable red
squares with the expected size and sufficient solid red fill.
Crowded, occluded and baseline-overlapping markers are omitted. Only
the blue traces enter the shape comparisons.

The y-axis of each panel is labeled PDF and the displayed maxima are
approximately one. The comparison uses histogram densities scaled to
their own peaks. This normalization compares shapes. Raw sampled densities
and bin edges are also saved for probability calculations. The shape
RMS gives equal weight to readable horizontal image columns, excluding
the antialiased tips. The plotted columns describe one curve and are
correlated. The RMS values are descriptive errors in peak-scaled density.
The reported raster bounds vary the recovered x and y values over their
resolution intervals. They exclude uncertainties from the authors'
simulation, bin construction and normalization.

## Results

The runs use two independent PCG64 seeds and 2 million draws in each
replicate for each interpretation. Within each replicate the four
variants use the same random draws. Each replicate ranks the normal
and transverse alternatives in the same order.

| Interpretation | Normal shape RMS | In-plane shape RMS | Transverse shape RMS | Energy shape RMS |
|---|---:|---:|---:|---:|
| Table 2 as printed | 0.0113 | 0.0087 | 0.2202 | 0.0651 |
| Folded normal and independent transverse phases | 0.0113 | 0.0087 | 0.0065 | 0.0278 |
| Signed normal and shared transverse phase | 0.3274 | 0.0087 | 0.2202 | 0.1337 |
| Signed normal and independent transverse phases | 0.3274 | 0.0087 | 0.0065 | 0.1789 |

Normal-curve RMS raster bounds extend up to 0.0554 for the folded
variants and down to 0.3049 for the signed variants. Transverse bounds
extend up to 0.0396 for independent phases and down to 0.1859 for the
shared phase. The corresponding energy bounds overlap between the two
folded variants. The transverse panel independently distinguishes
their phase conventions.

The known Gaussian in-plane marginal gives standard deviation
4.10136 km/s. The independent-phase transverse marginal gives
1.75131 km/s. The maximum bin error across the two replicates was
3.55 and 3.26 binomial standard deviations, respectively, within the
6-standard-deviation verification threshold for bins with at least
25 expected draws per replicate.

The folded and independent case yields 19.968% above the incident
energy in the full sample, with a Monte Carlo standard error of
0.020 percentage points. The article reports approximately 18%.
The source's blue energy curve ends at $E_f/E_i\approx1.161$ with
positive density. The displayed trace therefore cannot determine the
total probability above incident energy.

### Deterministic energy-tail check

For each audited sampler the three reflected component distributions
are independent at the fixed Table 3 beam state. The shared transverse
phase correlates two terms within that one component. The second check
uses the Gaussian marginals and the conditional Rice and Rayleigh
distributions to bound each squared component's CDF. Conditional
probabilities of symmetric velocity windows decrease with the Rice
shift and with the transverse radius, so radius-bin endpoints give
lower and upper CDFs. For shared transverse phases the cosine is
independent of the sum of two Rayleigh radii.

Convolving these squared-component probabilities on the energy grid
gives bounds on the total tail. On an $N$-bin grid from zero to the
threshold, each squared component differs from its floored bin index
by less than one bin, with overflow recorded separately. A sum of
floored indices at least $N$ implies an actual sum above the threshold
up to the zero-probability equality case. A sum at most $N-3$ excludes
the event. Radius tails beyond the integration limits have probability
at most $\exp(-72)$ per draw. The code checks CDF monotonicity and
convolution mass, and applies a $5\times10^{-12}$ final roundoff
allowance to the discretization bounds. The 4,096- and 8,192-bin bounds
overlap in every case and refinement narrows them.

| Interpretation | Full fraction above incident energy, % | Fraction beyond the plotted endpoint, % |
|---|---:|---:|
| Table 2 as printed | 20.9451–20.9824 | 15.8948–15.9234 |
| Folded normal and independent transverse phases | 19.9881–20.0054 | 15.1898–15.2037 |
| Signed normal and shared transverse phase | 17.8536–17.8815 | 13.6064–13.6280 |
| Signed normal and independent transverse phases | 17.0538–17.0652 | 13.0128–13.0222 |

Integrating the displayed energy trace yields a conditional tail
fraction of 5.4690% over its own visible interval,
$0.00714\le E_f/E_i\le 1.16143$. Propagating the raster bounds gives
4.9814–5.9927%. The absolute probability outside that interval is
unavailable from the image. If the total reported fraction is taken
as exactly 18%, at least 12.7728% of all draws must lie to the right
of the trace. This lower bound follows from
$p=q(1-h-l)+h$ with $q$ the visible conditional tail and $h,l$ the
unplotted high and low fractions, using $l\geq0$ and the largest
allowed $q$. The sampling formulas' deterministic full tail bounds
address the numerical discrepancy independently of Monte Carlo.

## Physical qualification

For the signed normal alternatives 23.0334% of the sampled particles
have nonoutward velocity. Folding the normal term removes the support
violation in this beam. The folded and independent variant still
produces 28.5325 times the correct equilibrium tangential energy if its
fixed beam coefficients are applied at equilibrium. The diffuse
in-plane term alone contributes
$(\alpha_t d_{\parallel})^2/2 = 23.7388$ to the equilibrium ratio.
All four interpretations retain that term. The normal folding and
transverse phase choices therefore leave this failure in place.

The normal component separately fails the stationary wall flux test.
In units of the most probable wall speed, the incoming equilibrium
normal speed follows the same Rayleigh law as the unconditional
impulsive Rice radius. The Rice drift and its Gaussian noise have
complementary variances. With $a=\alpha_n d_1$ and
$b=(1-\alpha_n)s_1$, the equilibrium normal energy ratio is
$a^2/2+b^2+ab$ for the folded law and $a^2/2+b^2$ for the signed law.
These evaluate to 10.756 and 7.1368, respectively. The required ratio
is one. Failure of either this check or the tangential moment check
rules out using the fixed beam coefficients as an equilibrium-preserving
wall kernel. Passing those moments would still require detailed-balance
verification.

Section 5.1 discusses constraining reflected energies to the incident
energy. A universal hard cap at finite wall temperature would make
the energy loss nonnegative on every collision. A stationary equilibrium
flux has equal incident and reflected mean energies. Together these
conditions force zero loss on almost every equilibrium collision, so
such a cap cannot be combined with energy accommodation over a set
of incident states carrying positive equilibrium flux.
[Published article, Section 5.1](https://doi.org/10.1016/j.ast.2025.111550).

A reciprocal wall must preserve the wall-temperature Maxwellian flux
and satisfy detailed balance between incident and reversed reflected
velocities. One candidate family for future work is an incident-independent
probability mixture of already reciprocal, normalized wall kernels at the
same temperature. That construction preserves detailed balance by
linearity. Its fit to the joint angle and energy distributions would
require verification with additional beam data over incident energy and
angle. The offline audit compares all four Figure 8 interpretations.
The [AMPS plate experiment](MANUAL.md#experimental-oxygen-beams) also
implements the folded diffuse normal with independent phases under
`dcll_beam_experimental`. The flight solver rejects this beam model.

The outstanding reference items are the exact Figure 8 sampler and its
normal sign, transverse phases and drift conventions. The numerical
Figure 8 velocity and energy distributions need complete bin edges or
samples, weights, plotting truncation and normalization, and the numerator
and denominator for the reported high-energy fraction. A deployment
study also requires a reciprocal formulation and joint angle–energy
reference data at additional incident energies, angles and temperatures
for qualification over the intended regime. The article's data
availability statement offers the data on request.
[Published article](https://doi.org/10.1016/j.ast.2025.111550).

## Outward normal mapping

The Round 2 quadrature holds the Table 3 constants fixed at their
documented beam condition. It checks whether the ambiguity in the
normal sign could be resolved by rejecting a negative total or
folding that total after combining the diffuse and impulsive terms.
For the signed formula the total is the sum of a scaled Rice
radius and an independent centered Gaussian. Three constructions
are evaluated by integrating over that Rice radius. The probabilities
and probability densities agree at quadrature orders 160 and 320
to absolute differences below $10^{-13}$. The 259 readback columns
use the same exclusion of trace tips and the same independent
peak scale per curve as the original comparison.

| Outward mapping | Normal shape RMS | RMS bounds from raster width |
|---|---:|---:|
| Fold the diffuse term before addition | 0.01125 | 0–0.05528 |
| Condition the signed total on positive support | 0.32860 | 0.30622–0.35301 |
| Fold the signed total after addition | 0.36739 | 0.34364–0.39282 |

The original signed total places 23.0033% of its mass at negative
normal speed. Conditioning or folding that total gives a positive
density limit at zero, whereas folding the diffuse term before
addition gives zero at that boundary. The two signed-total corrections
fit the peak-scaled published normal trace poorly even after allowing
for the raster bounds. This check does not verify an absolute
histogram, determine the original sampler, or establish equilibrium
for the folded law. The complete figure samples and bin definitions
and a reciprocal wall law are still needed.
[Quadrature and readback](../test_output/srcOrbiter/goce-phase3b-round2-AnNbrYcU/dcll-normal/normal-mapping.json).

## Reproduction

Run the normal-mapping readback on the pinned Figure 8 and Table 3
archives in a fresh directory.

```bash
out=$(mktemp -d test_output/srcOrbiter/goce-dcll-normal-XXXXXXXX)
OPENBLAS_NUM_THREADS=1 python3 -B srcOrbiter/tool/goce_dcll_normal_conventions.py "$out/normal-mapping"
```

From the AMPS root, run with Python, NumPy, SciPy, Pillow, Matplotlib and
Poppler's `pdfimages`. Use a fresh output directory whose parent exists.

```bash
comparison=test_output/srcOrbiter/dcll-figure8-replay
coeff=/data/vtenishe/goce/processed/gas-surface-interaction/coefficients/dcll-table-3.csv
/usr/bin/python3 -B srcOrbiter/tool/compare_dcll_beam.py \
  "$HOME/Archive21.zip" "$coeff" "$comparison"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/verify_dcll_energy.py \
  "$coeff" "$comparison/figure8-readback.csv" "$comparison/energy-tail-check.json"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B -m unittest discover \
  -s srcOrbiter/test -p 'test_verify_dcll_energy.py' -v
```

The four-million-draw comparison and the direct-PDF smoke run passed the
Gaussian bin checks and returned identical digitized curves. The
separate 500,000-draw moment audit passed 32 of 32 checks. The JSON
records the verified PDF, figure and coefficient hashes, implementation
hashes, RNG, package versions, raster ranges and numerical metrics.
The deterministic verifier passes the analytic three-Gaussian
chi-square check and a separate 200,000-draw cross-check of all four
energy tails and both equilibrium moments.

[Comparison figure](../test_output/srcOrbiter/goce-dcll-figure8-FUsCnenf/final/dcll-figure8-comparison.pdf)
· [Numerical comparison](../test_output/srcOrbiter/goce-dcll-figure8-FUsCnenf/final/figure8-summary.json)
· [Digitized curves and markers](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/dcll-appar-figure8/figure8-readback.csv)
· [Deterministic bounds and physical checks](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/dcll-appar-figure8/energy-tail-check.json)
· [Independent unit tests](../test_output/srcOrbiter/goce-dcll-tail-oznu2Kuz/final-unit-tests.log).
