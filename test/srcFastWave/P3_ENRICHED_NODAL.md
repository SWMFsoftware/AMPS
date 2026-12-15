# Dense bounded-nodal field-space experiment for P3

This offline experiment uses the AMPS fixed 2:1 nodal traces and cell-averaged curl. It exercises part of P3 B1 on a compact mesh in Gaussian NORM with $c=1$. The executable that exports the coefficients uses the production `CompositeNodal::Operator`. The numerical experiment has one process, deterministic inputs and prescribed particle paths. [Linked edge/face cavity](../srcGCCenterHalo/README.md#compatible-charged-cavity-on-the-fixed-amps-hierarchy)

## Electric representation and reference equations

Let $N(x)$ interpolate the constrained old electric coefficients and let $G(x)=\nabla w(x)$ evaluate the gradients of the hanging-constrained Q1 scalar functions. Eliminate all prescribed tangential electric rows and scalar wall columns for a homogeneous grounded cavity. The old curl $L_f$ averages the true curl over each leaf. For the old electric volume metric $D$, select a $D$-orthonormal transverse basis $T$ for the complement of $\ker L_f$. The new field is

$$
E(x) = N_f(x)T a+G_f(x)p+E_{\mathrm{lift}}(x),
\qquad
C=[L_fT,0].
$$

The gradient coefficients $p$ represent the static electric field. The nonzero scalar boundary data define its own piecewise-gradient lift. The homogeneous electric basis $\Psi=[N_fT,G_f]$ has Gram matrix $M=\int\Psi^T\Psi\,dV$. Two Gauss points along each axis integrate every product exactly. Three points reassemble the same forms independently. Keep the cross term $M_{ap}$ in the midpoint solve. For nonzero-frequency modes, eliminating $p$ replaces $M_{aa}$ by $M_{aa}-M_{ap}M_{pp}^{-1}M_{pa}$. The code checks both the full generalized eigenproblem and reconstructed Schur modes.

With unit represented charge moving from $x_0$ to $x_1$, integrate $I=\int \Psi^T\,dx$ over a fixed path split at every crossed cell. Its scalar part is $w_f(x_1)-w_f(x_0)$. With midpoint electric coefficients $e_m$, the field update changes the energy by $-e_m^TI$ in Gaussian units. A zero source leaves the energy fixed during the quiet steps. The paired path in this test crosses an interior 2:1 interface on the centred and shifted fixtures. Both charge signs run, with a separate omitted-current control.

## Test contract and execution

Use the 32-unit cube from the nodal exporter. Select four coarse cells per axis, with width eight, for the dense compact test. The uniform-fine companion has eight cells per axis and width four. The centred patch occupies $[-8,8]^3$, the shifted patch occupies $[0,8]\times[-8,8]^2$, and the wall case touches the $x=-16$ face. The prescribed impulse uses timestep $1/8$. A single source step is followed by eight quiet updates. The manufactured Poisson test prescribes scalar wall values, constructs the weak load with separate quadrature and compares the solved field with the specified discrete field. Near-sphere and near-interface probes use the exact physical coordinates in the evaluator and compare the derivative of the grounded electrostatic energy with the gathered force. The uniform-fine force, force jumps, integrated differences and comparison with the lowest continuum cavity frequency are diagnostic.

Require agreement within $10^{-11}$ for the resolved independent algebraic and charge comparisons. Check the singular-value separation independently of the exact-chain identities. Check the circulation of every scalar column, including prescribed columns, and require matching tangential traces at hanging faces. The planted omitted wall lift, lost hanging trace, missing Gram cross term and omitted current must produce resolved errors. The all-component wind wall additionally requires the free gradients to have zero normal trace. Score that identity separately from the cavity. A calculation with the scalar basis restricted to the nullspace of the normal trace measures the charge degrees of freedom lost under the restriction.

Run from the AMPS root, where `out` is a fresh output directory.

```sh
set -euo pipefail
out=$(mktemp -d)
src=test/srcFastWave
export OPENBLAS_NUM_THREADS=1
c++ -std=c++17 -O2 -I src/pic "$src/nodal_preconditioner_check.cpp" -o "$out/export"
for mesh in uniform central shifted fine wall; do
  "$out/export" 4 "$out/$mesh.tsv" "$mesh" --charge-study
done
/usr/bin/python3 -B "$src/oracle/p3_enriched_nodal.py" 4 "$out/fine.tsv" \
  "$out/uniform.tsv" "$out/central.tsv" "$out/shifted.tsv" "$out/wall.tsv" \
  > "$out/enriched.json"
sha256sum "$out"/{export,*.tsv,enriched.json} "$src/oracle/p3_enriched_nodal.py" > "$out/SHA256SUMS"
```

The JSON verdict applies to each named cavity or wind algebra test. A nonzero program exit signals an invalid or unscorable required algebra check. Production contact coupling requires the separate wall, live source coupling, restart, noise and application accuracy gates. The current evidence includes the enclosed charge represented by the declared weak source, a separate old-solver geometric flux replay, and a pure cavity dispersion diagnostic.

## B1 check with a normal electrostatic wall response

The local wind-wall comparison keeps the original transverse basis zero
on the wall. Its candidate adds the hanging-constrained scalar gradients
with prescribed scalar wall values. A free scalar column vanishes on the
wall and has zero tangential gradient there. Its normal derivative is
allowed to contribute to the field. The all-component control instead
restricts the free scalar coefficients to the null space of their sampled
normal trace. Both arms use the same pinned transverse curl operator and
the same prescribed tangential drive. The dynamic study evolves vacuum
perturbations around that drive.

The dynamic oracle uses the full electric Gram matrix and checks both
original Maxwell rows, each quiet step's weak charge, and signed work.
Three-point quadrature and a direct electric–magnetic block solve supply a
separate check of the matrix and initial source step. The electrostatic
oracle assembles exact tensor-product Q1 element matrices. It measures
force on a fixed unit witness by differencing its interaction energy
inside the leaf. Refinement keeps the physical paths and probes fixed and
reports on-path and offset witnesses separately. It also reports the
integral of the raw normal field separately from the weak boundary
reaction.

Run the compact export recipe above, saving the old cavity result as
`pec-baseline.json`. Then invoke the new scores from the AMPS root.

```sh
export OPENBLAS_NUM_THREADS=1
cp "$out/enriched.json" "$out/pec-baseline.json"
/usr/bin/python3 -B test/srcFastWave/oracle/p3_b1_wind_boundary.py "$out" \
  > "$out/wind-all-steps.json"
mkdir "$out/static"
for n in 4 8 16; do
  for geometry in uniform central shifted wall; do
    "$out/export" "$n" "$out/static/$geometry-$n.tsv" "$geometry" --charge-study
  done
done
"$out/export" 16 "$out/static/fine-16.tsv" fine --charge-study
/usr/bin/python3 -B test/srcFastWave/oracle/p3_b1_static_refinement.py "$out/static" \
  > "$out/refinement-final.json"
```

The compact cases qualify the declared local algebra and prescribed
impulse response of the candidate. Driven plasma, wave reflection, noise,
application force accuracy, and retained charge on an absorbing sphere
have separate prerequisites. AMPS has no wind runtime selection for this
offline calculation.
