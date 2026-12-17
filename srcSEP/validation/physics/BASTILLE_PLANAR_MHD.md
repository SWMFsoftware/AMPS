# Conservative planar MHD development for Bastille Day

Stream A's first increment is a conservative one-dimensional ideal-MHD
reference calculation with three-component velocity and magnetic field.
It tests whether a finite-volume discretization can propagate a fast shock and
a material discontinuity with the correct speeds, balance laws and magnetic
and thermal response. These manufactured cases supply reference physics for
the next piston calculation. Event admission remains **SKIP**.

## Domain and discretization

The normal coordinate is Cartesian and fixed in the laboratory frame.
The model evolves cell averages of

$$
U=(\rho,\rho v_x,\rho v_y,\rho v_z,B_y,B_z,E),\qquad
E=\frac{p}{\gamma-1}+\frac{\rho|\mathbf v|^2}{2}
  +\frac{|\mathbf B|^2}{2\mu_0}.
$$

The divergence constraint sets a single, constant $B_x$ on the column.
The conservative normal momentum flux includes total stress, the two
transverse fluxes contain magnetic tension, and the total energy flux
contains magnetic energy transport. The numerical flux is the
two-wave Harten–Lax–van Leer flux, using the extrema of the adjacent
fast-magnetosonic characteristics as its wave-speed estimates. Each face
has one flux for both cells. The time step uses CFL 0.35 in the fixtures,
and the sum of all cell changes equals the signed boundary flux ledger.
Primitive recovery refuses nonpositive density or thermal pressure. The
invalid step leaves the previously accepted state and ledger intact.

The initial discontinuity is at $7\times10^8$ m in a
$2\times10^9$ m domain. All waves are evolved 180 s with fixed
exterior ghost states. Density, velocity and pressure scales are
$10^{-17}$ kg m$^{-3}$, $10^6$ m s$^{-1}$ and $10^{-5}$
Pa. The magnetic scale is $(\mu_0 p_0)^{1/2}$.
The solver uses SI, with $\gamma=5/3$ and the Coronal CME permeability
constant. The reference calculations are deterministic.

## Independent references and criteria

| ID | Exact solution | Verified numerical behavior |
|---|---|---|
| BDAY-PMHD01 | Right-moving oblique fast shock. The signed shock-rest-frame mass flux, normal stress, tangential stress and inductive flux determine the downstream state as a function of compression. An independent scalar energy-flux root selects compression 2.40233 at 2,600 km/s. The reference verifies entropy increase and regular fast-shock characteristic ordering. | Integral accuracy in all seven fields, position, cell inventory and independent integrated boundary support. |
| BDAY-PMHD02 | The same derivation at zero normal field gives a perpendicular fast shock. Compression is 2.53341 and speed is 2,600 km/s. | Same. This limit also tests continuous handling of vanishing normal magnetic tension. |
| BDAY-PMHD03 | A density step at uniform velocity, thermal pressure and magnetic field translates exactly at 550 km/s without shock heating. | Same, with an additional pressure-uniformity gate. |
| BDAY-PMHD04 | Matched ghosts make the uniform-state flux divergence identically zero. A time rewind and nonpositive initial thermal pressure are out of domain. | Uniform-state preservation, two distinct refusals, and unchanged clock, inventory and boundary ledger after rewind. |

The field error sums the absolute differences against exact cell integrals
of the translated states, scaling each field by its fixture unit and
averaging over the column length. The finest 1,600-cell verification
requires this error below 0.025 and a reduction of at least 5% on each mesh
doubling. Every level requires a density-midpoint position error of at most
four cells, a relative conservation residual at most $3\times10^{-12}$
and an exact boundary integral error at most $3\times10^{-9}$ after
scaling by the field unit times domain length. The advected contact must
preserve pressure everywhere within $5\times10^{-13}$ of the pressure
unit. `receipt.json` pins the code inputs, compiler, flags and executable
and lists the measured fields and wall times.

The independent pointwise probe retains the original 0.015 maximum
component error outside a band of $1.6\times10^8$ m on either side of
the exact discontinuity. It is needed for downstream consumers of a local
state and is scored explicitly on the deeper 1,600/3,200/6,400-cell
series. On the initial 100/200/400-cell trials, the integral gate also
exceeded its finest-grid target for all three waves. Increasing resolution
restored integral accuracy while the unchanged pointwise tolerance
continues to fail for the two shocks.

## Results and limits

| Quantity | Oblique fast shock | Perpendicular fast shock | Advected contact |
|---|---:|---:|---:|
| Integral error at 400, 800 and 1,600 cells | 0.05742, 0.03618, 0.01875 | 0.05095, 0.03013, 0.01377 | 0.02769, 0.01917, 0.01404 |
| Integral error at 6,400 cells | 0.005294 | 0.003175 | 0.007090 |
| Midpoint error, cells, at 6,400 cells | 0.805 | 0.852 | 1.194 |
| Pointwise error at 6,400 cells | **0.03968** | **0.01655** | $2.02\times10^{-17}$ |
| Pointwise probe | FAIL | FAIL | PASS |

The bounded verification returned four PASS rows. The two failed
pointwise probes show that the first-order flux still produces local
errors away from the transition even after the integrated profile and
propagation tests pass. The maximum conservation residual is below
$8.7\times10^{-16}$ across the bounded and deep runs. The largest
exact boundary residual across those two runs is $8.5\times10^{-15}$
in the fixture scaling.

This implementation has fixed Cartesian faces and constant exterior
states. Applying it to the observed case requires a moving driver,
curved geometry and a time-dependent upstream and downstream state.
The discrete startup and contact behavior, and the recovery of the
states immediately adjacent to the shock, need to be addressed before
the new solver supplies a plasma history for particle acceleration.

## Replay

~~~sh
driver=srcSEP/validation/physics/bastille_moving_shock/check_planar_mhd.py
/usr/bin/python3 -B "$driver" test_output/srcSEP/planar-mhd-replay
/usr/bin/python3 -B "$driver" --plateau-probe test_output/srcSEP/planar-mhd-plateau-replay
ASAN_OPTIONS=detect_leaks=0 /usr/bin/python3 -B "$driver" --sanitize \
  test_output/srcSEP/planar-mhd-sanitizer-replay
~~~

The sanitizers returned four PASS rows. Leak detection was disabled under
the traced sandbox. The scored plateau command exits nonzero while its
precision requirement is unmet.

[Bounded verification](../../../test_output/srcSEP/bastille-planar-mhd-20261217/receipt.json) ·
[Deep pointwise verification](../../../test_output/srcSEP/bastille-planar-mhd-plateau-20261217/receipt.json) ·
[Sanitizer verification](../../../test_output/srcSEP/bastille-planar-mhd-sanitize-20261217/receipt.json)
