# Lunar plasma boundary conditions

The application supports steady ambient fields and drifting Maxwellian reservoirs in a fixed Cartesian box. Choose the field and particle conditions independently in the `lunar_wind: setup` runtime block.

| Key | Default | Other settings |
|---|---|---|
| `field_boundary` | `pinned` fixes all electric components to the background on the six outer faces. | `characteristic` advances the electric wall degrees of freedom and applies vacuum impedance to tangential perturbations. |
| `reservoir_faces` | `x-max` injects at the sunward boundary for the example wind along negative x. | Set `all`, `none` or a space-separated list from `x-min x-max y-min y-max z-min z-max`. The Lapenta mover removes particles crossing out of any face. |

## Electromagnetic closure

Let $e=E-E_0$ and $b=B-B_0$ be departures from the constant ambient solution. The solver uses Gaussian normalized units with light speed one. For an outward unit normal $n$, set the incoming perturbation characteristic $e_t+n\times b$ to zero. This gives $n\times b=-e_t$ at the exterior trace, with $e_t$ the tangential electric field. The steady ambient fields supply the incident boundary data. The vacuum impedance matches a normally incident Maxwell wave. Oblique incidence and plasma effects can still produce reflection.

Integrating the Ampère curl by parts gives the boundary term $\int_{\partial\Omega}v\cdot(n\times b)\,dA$ for electric test function $v$. Moving it to the left gives the positive trace mass $\Gamma$. Each physical leaf face supplies a quarter of its area to each corner. The transpose of the hanging-node trace distributes this area to the independent degrees of freedom. This row sum of the trace matrix produces a diagonal that integrates constant tangential traces exactly. The two or three incident faces each contribute independently at an outer edge or corner. The volume curl, particle response and Faraday update continue to use the same constrained AMR operator.

With $s=\Delta t/2$, electric volume mass $D$, curl $L$, magnetic cell mass $V_B$ and particle response $K$, the eliminated midpoint matrix is

$$
D+s^2 L^T V_B L + 4\pi s K + s\Gamma.
$$

The prescribed incoming perturbation is zero. Native constrained ECSIM assembles the trace term in the fixed part of the matrix with electric volume scaling. The composite reference applies it directly to the midpoint field. The energy ledger adds the outgoing perturbation work $\Delta t\,e_m^T\Gamma e_m/(4\pi)$ to the changes in field energy and midpoint particle work, then accounts for the solve residual. This work describes the modeled impedance with the incident background excluded.

The separate `bounded_magnetic: ecsim` block controls the particle-facing sample of old B. A prescribed magnetic sample at a face can be combined with either Maxwell closure.

## Particle reservoirs and budgets

For species $s$, let $u=-U\cdot n$ be the inward component of the prescribed drift, $\sigma_s=\sqrt{k_B T_s/m_s}$ its thermal width and $a=-v\cdot n>0$ the incoming normal speed. The number entering per area and time is $n_s[u\Phi(u/\sigma_s)+\sigma_s\phi(u/\sigma_s)]$. Conditional on a crossing, sample $a$ from the normalized density proportional to $a\phi((a-u)/\sigma_s)/\sigma_s$. Sample the transverse velocities from their drifting Maxwellian. At zero temperature the flux speed is $\max(u,0)$ and each injected particle has the bulk velocity.

Poisson draws use the rate times face area and step duration divided by fine particle weight. Seeds depend on physical face and tile, species and step. Each arrival starts uniformly on the tile and within the step. Insert it at its free-flight endpoint for the remaining fraction of the step. The existing mover then advances it on the following step. An arrival that leaves via a second face within the substep books both crossings. A reservoir flight reaching the sphere requires a smaller step so that absorption goes through the production surface callback.

On deletion by the mover, use the first crossed Cartesian face and the launch-cell weight times the individual correction. Book the momentum and energy using the velocity after the full implicit kick, consistent with the mover's time discretization. Interior sphere absorption has a separate diagnostic.

`boundary-flux.tsv` gives the end time in seconds and per-step, face, species and direction macro-particle count, represented weight, signed charge, momentum and kinetic energy. Particle ledger values use normalized units. `field-boundary-work.tsv` records the step-integrated outward perturbation work by face in Gaussian normalized units. Pinned fields produce zero in this boundary-work table.

## Local verification

From the AMPS root, build the independent boundary checks with

```sh
c++ -std=c++17 -O2 -Wall -Wextra -pedantic -Isrc/pic \
  srcMoonPlasma/tools/check_boundaries.cpp -o /tmp/lunar-boundary-check
/tmp/lunar-boundary-check
```

The checks compare exact face area and tangential trace work on uniform and mixed meshes, reservoir flux and velocity quantiles against independent formulas and quadrature, and first-face classification against known paths. A separate one-dimensional midpoint vacuum pulse screens normal-incidence reflection. Long-duration three-dimensional wave return and loaded-wake sensitivity still need qualification. Time-dependent incident fields also require their own discrete Faraday and magnetic divergence checks.
