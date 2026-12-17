# Bastille Day sheath mass audit

The audit compares the plasma swept through a single transverse cut of a
magnetic flux tube with the plasma in the independently supplied volume
between the shock and contact. The two quantities are

$$
 \left(\frac{M}{\Phi}\right)_{\mathrm{expected}}
 =
 \left(\frac{M}{\Phi}\right)_0
 + \int_{t_0}^{t_1}
   \frac{\rho_1(V_{\mathrm{sh},n}-\mathbf U_1\cdot\hat{\mathbf n})}
        {|\mathbf B_1\cdot\hat{\mathbf n}|}\,dt
 - \left(\frac{M}{\Phi}\right)_{\mathrm{out}},
 \qquad
 \left(\frac{M}{\Phi}\right)_{\mathrm{volume}}
 = \int_{\mathrm{contact}}^{\mathrm{shock}}\frac{\rho}{|\mathbf B|}\,d\ell .
$$

Mass is in kg/Wb, $\ell$ is arclength, and the time integral uses the
inflow in the shock frame. A moving cut contributes its signed outward
flux. Both input paths must declare the same event, permanent material
flux label, flux magnitude and clock. The mass before the integration
interval is an explicit input. The reconstructed profile covers a
contiguous partition of the supported path, with positive magnetic
field magnitude and mass density in each cell. Each cell represents
the declared constant primitive reconstruction over that oriented
portion of the line.

The audit returns both inventories and their signed difference. It
checks for missing time, topology and volume support, a missing initial
inventory, a missing moving-boundary term and stale provider data. It
reports an evaluated mass disagreement separately from unsupported
input. A mass match alone leaves pressure, flow, magnetic topology and
momentum and energy closure to separate checks. The diagnostic does
not infer a contact location or alter the downstream state.

## Verification

| ID | Independent reference | Measured result |
|---|---|---|
| BDAY-SHEATH01 | Oblique transverse shock with moving upstream plasma, two prescribed volume segments and signed loss. Sweep is 16 kg/Wb and the final mass is 24 kg/Wb. | Exact agreement. A wrong density moved the residual by +6 kg/Wb. The test rejects a reversed loss, volume gaps and overlap, missing time coverage and initial mass, incompatible provenance, multiple cuts, and a tangent field. |
| BDAY-SHEATH02 | Constant-speed planar piston driving a gas shock with a weak parallel magnetic field and an impermeable moving contact. The analytic gas shock supplies the swept-mass reference. The production AMPS piston solver determines the density and outer cut independently. | Final relative mass residuals were 0.1372%, 0.0620% and 0.02224% on 300, 600 and 1200 cells. The finest shock position error was 0.01380%. Both finest quantities met the 1% manufactured-case limits. |

The second test integrates the actual Lagrangian cell densities from
the moving piston to the solver's detected shock, clipping the last
cell at that position. It compares the resulting mass per flux with
the analytic swept mass. It also checks the invariant mass of the full
material column. This is a controlled planar verification of the
solver and diagnostic, with no fitted heliospheric parameters.

Run from the repository root using a fresh destination for each test.

~~~sh
/usr/bin/python3 -B srcSEP/validation/physics/bastille_moving_shock/check_sheath_inventory.py \
  test_output/srcSEP/bastille-sheath-audit/strict
/usr/bin/python3 -B srcSEP/validation/physics/bastille_moving_shock/check_sheath_inventory.py \
  test_output/srcSEP/bastille-sheath-audit/sanitized --sanitize
~~~

The runner records compiler, execution commands and durations, complete
source dependency hashes, executable hash and statuses. It builds the
same piston solver used by the radial sheath model, in planar geometry.
It disables leak detection in the sanitizer job because the sandbox
traces the process.

## Event admission

The LASCO continuation provides optical candidates, with unresolved
association to a material contact. The archived particle calculation
also begins at the fitted interval, while the already swept plasma
inventory then depends on the unobserved prehistory. Optical candidates
and the outer heliosphere sheath arrival times leave the coronal
contact, pressure, particle scattering and supporting flow open. The
published stream extracts lack pressure and full volume coverage.
These conditions prevent a Bastille Day mass-closure verdict or a
physical sheath run. See the [front and sheath recommendation](BASTILLE_FRONT_AND_SHEATH_RECOMMENDATION.md).

The next physical inputs are a contact and shock pair tied to the
same time-dependent downstream realization, the prehistory inventory
or its independent uncertainty, and a tube trace through the
plasma including all signed moving-cut fluxes. The reduced piston
model supplies candidates only where its own predicted shock can
account for the optical feature and both material boundaries are
supported. Keep the event's short and longer integration gates closed
until those inputs and their uncertainties are available.
