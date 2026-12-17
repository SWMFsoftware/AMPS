# Carrying the sheath on independent angular columns

The multi-column calculation evolves separate plasma histories between the
trial contact and outer boundary, from the earliest LASCO fit through
12:38:04.302 solar UTC. It measures how much a radial apex calculation
misses when applied at other polar angles. The event remains **SKIP**.
Shock and contact identities remain unresolved. The columns omit
transverse force and magnetic induction between rays.

## Geometry and plasma history

The archived C35/45 fit supplies three earlier apex radii and a unit HCI
axis. The two fitted extensions are treated as candidate material
contacts. For each polar angle `theta` the leading intersection of the
ray with the self-similarly expanding sphere gives the trial radial
contact position

\[
r_i(t_k) = R(t_k)\,
\frac{\cos\theta_i+\sqrt{\sin^2\lambda-\sin^2\theta_i}}{1+\sin\lambda},
\qquad \lambda=45^\circ.
\]

The archived times remain on the elapsed solar-emission clock with epoch
2000-07-14 09:55 UTC. The ambient wind stays at 600 km/s on every
ray, matching the radial source model. The solver starts each piston
at that speed and computes later knot speeds from the local secants.
The first Hermite interval therefore departs from exact self-similarity
by up to 0.0514 solar radii at the outer integration angle. The
analytic contact normal at the 35-degree edge tilts 54.2 degrees away
from the radial ray at the supplied knots. A tilted contact would also
impose transverse boundary conditions in a multidimensional calculation. The
present radial models use only radial boundary motion, pressure,
velocity and magnetic field.

Use the same prescribed ambient composition, radial field, interior
driving terms and wind at the remote boundary on each ray. Advance the
shared AMPS spherical Lagrangian piston. At the common join, fork one
reset column at each angle and initialize it with the prescribed ambient
profile. Continue the originally evolved column without a reset. This
keeps the forcing identical between arms at a given angle and preserves
each angular column's swept mass, momentum and energy history.

The reported shell extends from the contact to the outer viscous
compression centroid of the carried column, including possible
intervening compressions. It uses the same physical shell in both
arms. A ray without a detected compression contributes zero *detected
volume* and is tracked by the diagnostic area fraction. Undetected or
unmodeled plasma is outside this mass inventory. Magnetic connectivity
to an observer requires a separate field-line reconstruction.

## Angular and radial integration

Integrate over the inner 35 degrees in the assumed axisymmetric contact.
The 35-degree choice covers the illustrative Sun–SOHO radial angle
and avoids the 45-degree tangent. The remainder of the cap is
outside the scope of this calculation. Gauss–Legendre weights in
\(\mu=\cos\theta\) carry the exact ring measure
\(d\Omega=2\pi\,d\mu\). Each column reports volume, mass, radial
momentum, thermal, kinetic and magnetic energy per steradian after
conversion from its declared flux. The HCI momentum vector is the
axis times the solid-angle integral of \(\mu\) times the radial
momentum. This projection includes azimuthal cancellation. Compare
with a control that extends the apex inventory per steradian uniformly
across the same cone.

Integrate the serialized primitive states over the shell independently
at each retained knot. The exact clipped spherical volume in each
cell multiplies its density, radial momentum density, gas-pressure
energy density, kinetic energy density and magnetic energy density.
The local cell-centred moments and the global staggered energy ledger
are separate diagnostics. Keep the existing threshold of 0.001
relative to the sum of absolute global ledger operands. A 320-cell
flank run failed this gate at 0.001984. The offline fixture uses
640 radial cells after inspecting the refinement, with the
original threshold. The fixture also compares the three apex
artifacts byte for byte with a fresh execution of the earlier radial
driver. The off-axis root, obliquity and ring weights have independent
geometric checks.

## Campaign results

Thirty-two paired column runs cover both contact histories, two radial
resolutions and the distinct rays needed by both angular rules. Main
results below use five angular rings and 1,280 radial cells at
12:38:04.302 solar UTC. Each comparison uses the same shell for the
carried and reset arms.

| Candidate contact | Plasma history | Mass (10¹² kg) | Axial momentum (10¹⁸ kg m/s) | Thermal energy (10²³ J) | Kinetic energy (10²⁴ J) | Radial magnetic energy (10²² J) |
|---|---|---:|---:|---:|---:|---:|
| Lower | Carried | 1.388 | 1.815 | 5.169 | 1.435 | 7.946 |
| Lower | Reset | 0.931 | 0.924 | 1.861 | 0.691 | 7.946 |
| Upper | Carried | 1.492 | 3.289 | 12.116 | 4.311 | 1.985 |
| Upper | Reset | 1.024 | 2.219 | 11.253 | 2.859 | 1.985 |

At the join the carried mass is 3.066 times the reset mass in both
contact cases. At the last epoch the ratios are 1.492 and 1.457.
For the carried cases the new angular calculations yield 18.6% and
18.0% less mass than the uniform apex control, 27.2% and 27.0% less
axial momentum, and 43.5% and 40.9% less thermal energy. The magnetic
energy rises by 13.5% and 9.4% against that control because the
sampled shell includes smaller radii with stronger radial field.
This field prescription contains no transverse magnetic compression.
All sampled rings detect compression in both arms at the last epoch.
The lower carried history has multiple regions at every sampled ring.

At the final epoch the largest volume or moment change from three to
five rings is 0.020%. The same quantity-specific comparison from
640 to 1,280 radial cells changes by at most 1.043%, for the lower
carried thermal energy. The largest global relative work residual
is \(8.897\times10^{-4}\). The maximum difference of the knot-profile
and native inventories relative to their larger magnitude is
\(3.79\times10^{-16}\). These results describe the assumed cone and
its initial wind. Transverse exchange, unsampled cap volume, and
shock and contact interpretation remain open.

## Replay

~~~sh
runner=srcSEP/validation/physics/bastille_moving_shock/run_piston_cap_columns.py
/usr/bin/python3 -B "$runner" test_output/srcSEP/bastille-piston-cap-replay --verify
/usr/bin/python3 -B "$runner" test_output/srcSEP/bastille-piston-cap-campaign-replay
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --only bastille-piston-cap-columns --output-dir test_output/srcSEP/bastille-piston-cap-regression
~~~

The second command verifies the optical and geometry inputs against
the existing pinned receipts, then runs 640 and 1,280 radial cells
and three- and five-ring angular quadratures. The runner records the
source revision, build and input digests, exact commands, wall times
and per-column hashes. The cell profiles retain the original time,
SI units and join identity.

[Campaign receipt](../../../test_output/srcSEP/bastille-piston-cap-campaign/receipt.json) ·
[Time series and integrated moments](../../../test_output/srcSEP/bastille-piston-cap-campaign/cap-inventory.csv) ·
[Registered test, two PASS](../../../test_output/srcSEP/bastille-piston-cap-final-registered/run_all_test.json) ·
[640-cell ASan and UBSan receipt](../../../test_output/srcSEP/bastille-piston-cap-sanitize640/receipt.json).
The sanitizer disables leak checking in the traced sandbox. The full
campaign and the explicit 640-cell sanitizer run preceded the
default offline resolution change. The [campaign source snapshot](../../../test_output/srcSEP/bastille-piston-cap-campaign/runner-source-before-default-update.py)
preserves the exact bytes pinned by those receipts. The final code
also publishes the integrated CSV only after its checks succeed and
reproduces the prior offline fixture table byte for byte.
