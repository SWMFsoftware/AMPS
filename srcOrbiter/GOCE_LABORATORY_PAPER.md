# Particle–surface interaction verification

## Experimental and numerical methods

We exercised the particle mover, surface callback and force sampling in
AMPS with a planar triangulated wall and a collimated beam. Each impact
transfers momentum \(m(\mathbf v_i-\mathbf v_f)\) and translational
energy \(m(|\mathbf v_i|^2-|\mathbf v_f|^2)/2\) to the wall. We weighted
and summed these terms over impacts and divided by the exposure time
to obtain the force and power. We resolved momentum transfer
along the outward normal and both directions in the plate plane. The
incidence angle is measured from the outward normal to the reversed
incident velocity. We retained each outgoing velocity and reconstructed
the force and power independently of the native AMPS accumulators.

### Molecular nitrogen controls

We used the nitrogen beam speeds and incidence angles of Cook and Hoffbauer
to exercise specular, diffuse, Maxwell, CLL and Nocilla reflection. The
beam speeds were 1,870 and 3,180 m/s and the incidence angles were 0°,
25°, 50°, 75° and 85°. The direct Nocilla cases used the tabulated outgoing
drift speed, drift angle and effective temperature. We compared the
outgoing velocity moments with an independent half-range integral and
checked the force and translational energy with the individual wall events.
For measured forces we used the publication's engineering uncertainty
envelope of ±10% of the nonzero coefficients, including half of the last
printed digit. The envelope supports a compatibility screen. Its
confidence level and covariance were unspecified.
[Cook and Hoffbauer, NASA TP-3701](https://ntrs.nasa.gov/citations/19980003332)
· [Reduction and verification methods](GOCE_LABORATORY.md).

### Atomic oxygen on rough and silica surfaces

We used four single-threaded MPI ranks with distinct Mersenne Twister
seeds for each oxygen case. The 3D-RAW runs followed 4,096 oxygen atoms
per material and angle at 451.9 kJ/mol (4.68 eV per atom) and 373.15 K.
Each atom entered the attractive potential well, interacted with local
surface normals drawn from the prescribed anisotropic slope law, and
continued until escape. At oblique incidence the projection of the
incident velocity onto the plate was aligned with the prescribed
specimen axis. The axis remained fixed in the specimen frame. The
experimental orientation of that axis is unresolved. The test rejected
unresolved histories if they exhausted the computational collision
budget. We report the energy accommodation
\[
  \alpha_E = \frac{E_i-\langle E_f\rangle}{E_i-2k_{\mathrm B}T_w},
\]
using every outgoing atom. Here \(2k_{\mathrm B}T_w\) is the mean
translational energy of the diffusely emitted thermal flux. The statistical
error bars describe Monte Carlo sampling of the mean. The source markers
carry a separate digitization bound of 0.000551 on \(\alpha_E\).
[Jorge et al., Fig. 14](https://doi.org/10.1021/acs.jpcc.5c01627)
· [Xu et al., beam measurements](https://doi.org/10.1007/s12567-025-00628-5)
· [Source digitization and estimator](GOCE_RAW3D_FIGURE14.md).

| Specimen | Mean slope | Slope anisotropy | Local normal energy accommodation | Well depth (kJ/mol) |
| --- | ---: | ---: | ---: | ---: |
| FEP | 0.65 | 0.60 | 0.78 | 45.0 |
| Alodine-coated aluminum | 1.15 | 1.20 | 0.82 | 32.5 |

The diffuse–CLL case used \(10^6\) oxygen atoms at 5 eV and 60° incidence
on amorphous silica at 675 K. We retained the fit parameters in Table 3
and used the folded diffuse normal term with independent random phases.
The published velocity marginals informed that interpretation. At this
beam point the outgoing normal velocity follows a scaled sum of
independent half-normal and Rice variates. The tangential components
follow Gaussian laws with different variances. We integrated the
normal cumulative distribution and evaluated both Gaussian cumulative
distributions at the seven probability levels also used by the plate
verification. We checked the joint counts in the eight cells formed
by splitting each component at its theoretical median. Independence
gives probability \(1/8\) per cell. We used the existing plate tolerance
of five binomial sampling standard errors. We compared the fraction
of atoms with \(E_f>E_i\) with independent energy integration that
includes the distribution beyond the published plot.
[Appar and Poovathingal, Table 3 and Fig. 8](https://doi.org/10.1016/j.ast.2025.111550)
· [Energy integration and interpretation audit](GOCE_DCLL_BEAM.md)
· [Runtime cases and coefficients](../input/test/beam-oxygen.in).

## Results

### Numerical verification and nitrogen force benchmarks

All 64 configured nitrogen controls completed, with 20,000 impacts
per case. Four additional tabulated Nocilla fits with negative drift
angles were outside the supported input range. Across the completed
cases the largest velocity-moment discrepancy was 3.62 sampling
standard errors. The maximum event-to-stress and event-to-power
discrepancies were \(6.16\times10^{-13}\) and \(3.56\times10^{-13}\)
on the incident momentum and energy flux scales. These checks include
the case that originally encountered spurious re-impact at normal
incidence. Correcting the local tangent basis removed the numerical
failure on replay.
[Nitrogen control cases and numerical checks](../test_output/srcOrbiter/goce-nasa-n2-basis-20261221-segment-07/n2-plate-controls.csv)
· [Normal-incidence numerical diagnosis](GOCE_LABORATORY.md#linked-nitrogen-plate-discrepancy).

The measured nitrogen forces show the importance of checking shear
and pressure separately. Each of the eight specimen and speed series
admitted the diffuse normal pressure shape within the reported
uncertainty envelope. Only Z-93-coated aluminum admitted diffuse shear
at all eight oblique speed and angle settings. On the three other
specimens, a single Maxwell or CLL tangential parameter could not
describe both beam speeds over the tested angles. Some within-speed
dispositions change when the 85° measurements are excluded. The
tabulated Nocilla parameters were fitted to the same force data.
[Measured nitrogen force comparison](GOCE_LABORATORY.md#nasa-results).

### Rough-surface energy accommodation

The 12 oxygen cases yielded 1,045,056 outgoing atoms and zero absorbed
or missing impacts. All 238 previously defined numerical comparisons
passed. The smooth, rigid 3D-RAW case with a finite well reproduced the
specular velocity to within \(2.43\times10^{-16}\) of the incident
speed in every component.
[Linked numerical checks](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/report/numerical-checks.csv).

The 3D-RAW energy accommodation decreased from 0.8080 to 0.6486 for
FEP and from 0.8389 to 0.6929 for Alodine between 0° and 60°.
The angular trend agrees qualitatively with the published model.
The AMPS means exceed the published calculation at all ten conditions.
The difference ranges from 0.01859 to 0.02397 for FEP and from
0.00315 to 0.01506 for Alodine. The results use the published fit at
the declared beam and one specified specimen azimuth. The original
model's sampling uncertainty, full outgoing records and treatment of
long-lived trajectories were unavailable. The difference remains
unresolved. The observed dependence on incidence is a property of
the beam calculation. Fig. 14's measurements also informed the
published model fit.
[3D-RAW comparison and data](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/report/raw3d-comparison.csv).

### Silica velocity and energy distributions

The six silica velocity moments were within 0.81 sampling standard
errors of the analytical results. All 21 marginal probability values
and all eight joint median cells passed the probability check. The
largest standardized residual was 1.99. The fraction above the incident
energy was 20.0266% with binomial standard error 0.0400 percentage
points. The independent integration bounded that fraction for this
sampler between 19.9882% and 20.0054%. The fraction is sensitive to
the sampling interpretation. The article reports approximately 18%,
and the printed energy-density curve truncates the high-energy tail.
The peak-scaled RMS differences from the digitized diffuse–CLL
curves were 0.0106, 0.0111, 0.0075 and 0.0222 for the normal,
in-plane, transverse and energy panels, respectively. They describe
shape over the available plotted range. The original full distributions
are needed for quantitative agreement with published absolute probabilities.
[Analytical probability checks](../test_output/srcOrbiter/goce-lab-paper-20261223-osx3sHrQ/velocity-probabilities-final/velocity-probabilities.csv)
· [Linked comparison results](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/report/results.json)
· [Published energy-tail analysis](GOCE_DCLL_BEAM.md).

Applying the silica fit to an incident wall-equilibrium flux yields
normal and total tangential outgoing-to-incoming mean energy ratios
of 10.756 and 28.5325. Wall equilibrium requires one for each.
This failed extrapolation limits the implemented model to the
published monoenergetic beam conditions. For finite-well 3D-RAW,
the numerical collision count does not provide a physical residence
time. Neither beam establishes scattering coefficients for the
GOCE gas–material combinations.
[Silica equilibrium and 3D-RAW model limits](GOCE_PHASE3_SCATTERING.md).

## Figure captions

1. **Nitrogen force coefficients at 1,870 and 3,180 m/s.** Normal and
   tangential momentum transfer normalized by the incident molecular
   rate times \(m|\mathbf v_i|\). Symbols show the NASA TP-3701 force
   measurements. The Nocilla curves are evaluations of the tabulated
   fits to these measurements. NASA's engineering uncertainty
   represents the envelope used for comparison.
   [Figure](../test_output/srcOrbiter/goce-nasa-n2-20261221-readback/nasa-n2-force-coefficients.pdf).
2. **Atomic-oxygen energy accommodation for FEP and Alodine-coated
   aluminum.** Each AMPS result uses 4,096 completed 3D-RAW trajectories
   at 451.9 kJ/mol and 373.15 K. AMPS error bars show one standard error
   of the mean. The published model and the beam-derived estimates in
   Fig. 14 use separate symbols. The lower panels subtract the published
   model from the AMPS mean at each angle.
   [Figure](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/report/raw3d-accommodation.pdf).
3. **Outgoing atomic-oxygen velocity and energy for the diffuse–CLL
   silica beam.** The incident energy is 5 eV, incidence is 60° and
   wall temperature is 675 K. The line comparison uses separate
   peak normalization for each density. The published points show
   readable samples from the molecular-dynamics series. The dotted
   vertical line in the energy panel marks \(E_f/E_i=1\).
   [Figure](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/report/dcll-figure8.pdf).

## Reproducing the evidence

The oxygen cases are archived with the input deck, run receipts and
native outputs. Rebuild the figures and both numerical checks from
the repository root using a fresh output directory. The replays
verify the original five archived comparison files by SHA-256.
The nitrogen source readback uses the original report, and the
Phase 3 report check reads all 64 completed native trials.
[Laboratory archive and build instructions](MANUAL.md#experimental-oxygen-beams)
· [Nitrogen reproduction](GOCE_LABORATORY.md#reproduction-commands)
· [Phase 3 evidence readback](GOCE_PHASE3_REPORT.md).

```bash
beam_runs=test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/beams
paper_output=$(mktemp -d test_output/srcOrbiter/goce-lab-paper-XXXXXXXX)
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/compare_experimental_beams.py \
  "$beam_runs" "$paper_output/oxygen-replay"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_beam_distribution_checks.py \
  "$beam_runs" "$paper_output/velocity-probabilities"
```
