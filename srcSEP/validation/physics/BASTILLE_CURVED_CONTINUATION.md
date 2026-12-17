# Verification of the Bastille Day continuation on a moving curved tube

The controlled continuation now passes the same evolving geometry,
downstream transport coefficients and spacecraft path to all branches.
The shared tube solver retains the common 90-second prefix and advances
R0, R1 and R2 for a further 64 minutes. The prescribed downstream flow
and diffusion serve as verification inputs. The observed Bastille Day
continuation remains **SKIP** pending the connected shock and sheath.

## Manufactured tube and boundary conditions

The reference tube uses 49 chords of length 30 million metres. Its
central section is radial, and the outer sections bend in two transverse
directions. The shock is at the midpoint of the central chord and the
tube remains outward monotone. Its centre translates radially at
1,550 km/s in HCI. All chord lengths scale by
$a(t)=1+10^{-4}\,t$ with elapsed time $t$ in seconds. Cross-sectional
areas and cell volumes scale by $a^2$ and $a^3$. This is equivalent
to a magnitude $B=B_0/a^2$ at fixed tube flux. Smooth work uses
$\int\nabla\cdot U\,dt=3\ln(a_{\rm end}/a_{\rm begin})$ over each
step. Uniform relative advection on each side adds no smooth
divergence. The normal compression jump is entered once at the shock.
The calculated density integrates each momentum bin and represents
number per cubic metre.

R0 uses source-free smooth evolution after the join. R1 and R2 both
continue the shock with prescribed normal inflows of 1,200 and 400 km/s,
respectively upstream and downstream. R2 also adds 100,000 protons/s.
The upstream cap has prescribed zero exterior density. The downstream
cap uses zero diffusive gradient and permits outflow. Diffusion in the
active downstream part varies as $a^2$ so its crossing resistance scales
as $a^{-1}$. Other active and passive coefficients keep their prescribed
diffusivities and update their resistances with chord length. These
choices test the use of different side-specific coefficients without
introducing unknown event histories. The heat, pressure and magnetic
deformation of the actual sheath require independent physical input.

## Curved observer and detector response

The observer stays on the moving central section at a prescribed offset
from the shock. It crosses the shock at elapsed time 653.25 s, before
the end of the 600–900 s exposure. The shared curved sampler roots its
shock cut at the radius of the shock-centred chord's midpoint. The
continuous diffusive trace is reconstructed from the central cell and
its neighbours with separate slopes on the two sides. This preserves
the cell inventory for the specified constant area within each chord.
The passive branch keeps a smooth reconstruction across that chord.
After the join its fluence is recorded in one unsplit interval.

For a separate 30-second check straddling the shock transit, plug in
exact cell means of a continuous ramp with different derivatives on
either side. Since the ramp is sampled at an affine offset divided by
the affine chord width, its time integral is available in closed form.
The relative fluence error is $4.44\times10^{-16}$ across the two sides.
The reference durations are 13.25 s at upper radius and 16.75 s at lower
radius. A detector offset by 10 km loses all coverage under the same
10 m support tolerance. A second manufactured trajectory touches the
shock radius only at the midpoint of one interval. It contributes zero
duration to the other side. Splitting the time integral there prevents
that isolated contact from assigning an entire integration panel.

The count-space check uses a prescribed 2 cm² effective area over one
pitch hemisphere and five energy bins. A comoving isotropic density is
converted using the speed at the geometric bin centre, $v/(4\pi)$ and
the metre-to-centimetre area conversion. Integrating over 2π steradians
and using the known area yields an independent count expectation.
The receipt includes complete and unfinished exposure fluence,
covered time, predicted counts and response normalization errors.
This response represents a manufactured detector. Spacecraft-specific
acceptance and live time are prerequisites for the event comparison.

## Branch and restart checks

The checkpoint binds the fixed fixture prescription, tube, momentum
grid and cadence to accepted concentrations, signed work, terminal
losses and exposure state. It retains the first 90 seconds of an
unfinished exposure. Every arm resumes in a fresh process and exactly
matches the corresponding uninterrupted output. A mismatched time
step and a truncated prefix both refuse without publishing a result.
The older fixed-tube cases retain their previous checkpoint format.
All 18 deterministic fixed-tube state files match the earlier
registered outputs byte for byte.

| Step | Largest relative number or energy residual | Largest relative difference in cohort addition | Difference after sampling cohorts separately, relative fluence |
|---|---:|---:|---:|
| 30 s | 2.07 × 10⁻¹⁶ | 1.62 × 10⁻¹⁶ | 9.33 × 10⁻⁵ |
| 15 s | 6.42 × 10⁻¹⁶ | 2.73 × 10⁻¹⁶ | 1.24 × 10⁻⁴ |

The transport equation with prescribed coefficients is linear. R1 and
the independently evolved new-seed cohort sum to R2 in density,
inventory and the signed ledger. The limited observation
reconstruction is nonlinear. Reassembling old and new densities at
each step before reconstruction reproduces R2 fluence and expected
counts at roundoff. Sampling cohorts separately gives the residual
reported in the last column. An interpretation of detector cohort
fractions needs to carry this discrepancy, or use a qualified additive
observation operator. Smooth momentum work is negative and spatial and
momentum escape are recorded independently.

The test exercises deterministic candidate and observer operations.
Qualification of the native MPI particle/random-state restart,
event-specific plasma and magnetic connectivity, boundary depth,
transport convergence and measured detector response remains open.

## Replay

~~~sh
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --only bastille-curved-particle-branches \
  --output-dir test_output/srcSEP/bastille-curved-continuation-replay
/usr/bin/python3 -B srcSEP/validation/physics/bastille_moving_shock/check_particle_branches.py \
  test_output/srcSEP/bastille-curved-continuation-sanitized --curved --sanitize
~~~

[Registered checks](../../../test_output/srcSEP/bastille-branch-moving-20261217/final-registered/run_all_test.json) ·
[Strict curved branch receipt](../../../test_output/srcSEP/bastille-branch-moving-20261217/final-registered/bastille-curved-particle-branches/receipt.json) ·
[Sanitizer receipt](../../../test_output/srcSEP/bastille-branch-moving-20261217/final-sanitized/receipt.json) ·
[One- and four-rank coronal adapter replay](../../../test_output/srcSEP/bastille-branch-moving-20261217/current-header-mpi/receipt.json)
