# Independent V4 mixed-gas slab replication

## Registration before launch

Round 1 identified a concentration of native V4 drag misses at oxygen
speed ratio 5. Test the center-speed contrast in fresh trajectories
using the full original mixed-gas grid. Include both wall laws (DRIA and
CLL) and all four angles (0°, 45°, 75° and 85°) at each of oxygen speed
ratios 2, 5 and 10. Use eight independent seeds per cell, for 192 one-rank
jobs. Eight gives the same depth as the earlier selected-state repeats
and four disjoint pairs per cell for the dispersion calculation. The
cohort and contrast are fixed before running. The older trajectories
contribute zero samples to the new comparison. The historical criteria
and the historical PASS/FAIL records stay in force.

Use the original seven-gas slab BDF, N500 executable, 293 K reservoir,
300 K wall, density, wall coefficients, startup schedule and final
1,000-slot window for each case. The numerical frame is the Cartesian
mesh frame. Drag is in newtons and is signed along the gas drift. The
template edit is confined to the seed field. The MPI command runs one
rank, one thread and confines each complete run to one of cores 12, 13
and 14. Every replicate includes all three speeds within every
wall-angle stratum. Rotate the three speeds across the CPUs at each
stratum and replicate. Replicate numbers organize the jobs and contrasts
and do not share random numbers. Seeds 2016180001–2016180192 are reserved
for the native runs. Resume interrupted work at the same seed in a new
attempt directory, keeping prior attempts and exit receipts. A valid
scientific FAIL is terminal and counts as a usable realization.

## Frozen endpoints and decision rule

Project each frozen force oracle into the flow direction and subtract
it from the corresponding native drag. Use the independent steady
compound-Poisson standard deviations from the two-order panel quadrature
and the N500 injection weights, evaluated without solver forces. For
each run form the two-vector
$(z_{\rm O},z_{\rm rest})=(e_{\rm O}/s_{\rm O},
(e_{\rm total}-e_{\rm O})/s_{\rm rest})$, where
$s_{\rm rest}^2$ sums the six non-O predicted variances. This transformation
retains both signed residuals and removes the mechanically shared oxygen
contribution. Preserve both transformed coordinates together under every
resampling draw. The V4 native limits still use the original O and total
quantities and sampled uncertainties.

1. **Signed location.** For every stratum and replicate form
   $d=z_5-(z_2+z_{10})/2$ separately for the two coordinates. Compare
   the sum over strata and coordinates of
   $(\sum_r d_r)^2/\sum_r d_r^2$ to its null distribution under sign
   flips. Each stratum-replicate receives one independent common sign
   for both coordinates. Squaring after summing over replicate values
   preserves opposing directions across strata and coordinates.
   Under the null each contrast is centered and jointly centrally
   symmetric. This allows different variances by speed, stratum or
   coordinate. Large numbers of impacts motivate the symmetry
   approximation. The test concerns a center-speed location contrast.
   A bias common to all speeds is visible in the descriptive means.
2. **Increased dispersion.** Pair replicates (1,2), (3,4), (5,6), (7,8)
   within each speed and stratum. For each pair form
   $q=\|z_{r+1}-z_r\|^2/4$. The fixed cell location cancels, and the
   mean of (q) estimates average marginal variance in predicted
   shot-noise units. Compare the equally weighted mean of
   $q_5-(q_2+q_{10})/2$ to its one-sided permutation distribution,
   uniformly reassigning the center label among the three scores
   independently inside each stratum-pair block. The null requires
   exchangeability of the standardized pair differences' squared norms
   within the block. This is a model-based approximation for the
   large-count regime. Differences in centered distribution shape can
   affect the test. A significant positive contrast supports excess
   center-speed dispersion in this metric.

Use 99,999 randomization draws for each endpoint, a plus-one Monte Carlo
p-value, fixed seeds 2016189000 and 2016189001 respectively, and Holm
familywise correction across the two endpoints at 0.05. The location
test is omnibus and two-sided in the underlying contrast. The dispersion
test asks exclusively about an increase. There is no additional
hypothesis test by wall, angle, gas or native miss count. Report signed
means and pointwise intervals, empirical dispersion and native miss
counts descriptively. There is no early stopping or partial-cohort
inference, and no replacement or imputation of missing realizations.
A non-rejection leaves the tested effect unresolved. It supplies no
equivalence bound and does not qualify GOCE flight forces.

Registration artifacts preserve the immutable plan, analysis and
launcher sources, executable and template digests, independent
normalizers, seed ledger, and historical input identities. The report
reopens the complete native window histories and audits linked execution
before comparing new residuals. Sampling and test progress are kept in
per-job receipts along with raw native outputs.
