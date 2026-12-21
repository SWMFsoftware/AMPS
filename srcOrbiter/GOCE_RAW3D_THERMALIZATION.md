# GOCE 3D-RAW thermalization sensitivity

AMPS now has an offline 3D-RAW sensitivity option for the thermalization
rule published in PANTERA's source. The explicit collision chain remains
the sampler's default. The sensitivity option failed the equilibrium and
reciprocity gates, so it has no runtime wall selector.

## Rule and verification

PANTERA counts upward and downward microscopic collisions, checks for a
total strictly greater than 20 after the upward recollision loop, and
re-emits diffusely in the macroscopic frame at the wall temperature. The
check precedes ordinary escape across the potential step. In the AMPS
variant the same threshold is evaluated at the end of the corresponding
AMPS sequence, when the particle descends or reaches the well boundary.
The microscopic normals retain the fixed material basis and analytical
recollision probabilities of the AMPS implementation. PANTERA uses its
own tabulated probabilities, a 35° angular shortcut and a tangent basis
chosen from the incident velocity. The public PANTERA history lacked the
three tables needed for a linked comparison. Provenance for the treatment
used in Jorge's laboratory computations remains unresolved.
[PANTERA source at ff15336](https://github.com/vonkarmaninstitute/pantera-pic-dsmc/blob/ff15336ebd85a440c7e2c17117e08ab0543af071/src/washboard.f90#L110-L183)
· [Earlier literature and source audit](GOCE_PHASE3_SCATTERING.md#archive22-and-the-public-pantera-implementation).

The standalone sampler returns positive finite outward velocities and
identifies diffuse replacements with a flag. The computational collision
limit still reports unresolved histories, including paths that reach it
inside an upward sequence. A scripted smooth wall exercises the 20th
collision, a natural escape at 21, and the closure's ordering before that
escape. A rough-wall replay exercises a threshold crossed inside an
upward recollision sequence. For a flat wall with full local normal
accommodation and $W=4k_BT_w$, the analytical replacement probability
is $(1-e^{-4})^{20}$. The unit test found 0.69166 in 100,000 incidents,
against 0.690935 analytically. The replacement tangent and normal
moments matched the diffuse wall flux law. Both the optimized build and
the build using UndefinedBehaviorSanitizer passed these checks.
The default Table 2 FEP collision-budget output at azimuth 0° matched
the archived result byte for byte when rerun with the archived seed.
[Sampler](../src/models/surface/SurfaceRaw3D.h)
· [Tests](test/test_raw3d.cpp).

## Physical qualification

For a flat wall with $W=4k_BT_w$ and local normal accommodation 0.15,
the audit samples a Maxwellian flux at the wall temperature. It checks
the reflected normal-energy distribution and counts the change between
low ($E_n/k_BT_w<0.5$) and high ($E_n/k_BT_w>1.5$) normal-energy
bins. Equilibrium requires equal forward and reverse rates because these
bins are invariant under time reversal with the two tangential components
integrated out. The uncertainties below are one sampling standard error
from 200,000 incidents per run. The gate uses six standard errors plus
an absolute numerical allowance of $2\times 10^{-6}$.

| Variant | Mean outgoing normal energy, $k_BT_w$ | Low-to-high minus high-to-low probability | Physical gate |
|---|---:|---:|---|
| Explicit collision chain | 1.00081 ± 0.00225 | +0.000145 ± 0.000625 | Pass |
| PANTERA threshold 20 applied to the AMPS chain | 1.12880 ± 0.00239 | +0.029180 ± 0.000703 | Fail |

Diffuse replacement occurred for 40.44% of low-energy incidents and
7.07% of high-energy incidents. Writing $P_L$ and $P_H$ for the
equilibrium flux probabilities and $C_L$ and $C_H$ for their
intervention fractions, the replacement alone contributes
$P_L P_H(C_L-C_H)=0.029295$ to the flux imbalance. The discrepancy
therefore follows from state-dependent intervention even with correct
diffuse sampling. The bound on trajectory length is symmetric under
reversal in this smooth-wall control. The conditional replacement draws
break that symmetry by sending each group to the same outgoing flux law.
The audit returns a failure code when physical qualification fails.
[Equilibrium and reciprocity audit](../test_output/srcOrbiter/goce-phase3-raw3d-thermalization-yMnVyqYJ/reciprocity.log).

An independent quadrature integrated the smooth-wall Rice transition
density over the retained in-well energies for 20 collisions. The
outgoing mean normal energy is 1.12281 in units of $k_BT_w$ and the
low-to-high minus high-to-low probability is 0.029082. The four
quadrature predictions agree with the simulated cutoff results within
2.52 sampling standard errors.
[Quadrature script](../test_output/srcOrbiter/goce-phase3-followup-20261218-yJyH6ziz/audit-smooth-well.py)
· [Results](../test_output/srcOrbiter/goce-phase3-followup-20261218-yJyH6ziz/smooth-well-audit.json).

## Beam sensitivity

The control sweeps counts of 10, 20 and 40 against the explicit chain,
with each chain allowed up to 65,536 microscopic collisions. It uses
451.9 kJ/mol atomic oxygen at a wall temperature of 373.15 K, with FEP at
60° and Alodine-coated aluminum at 45° from the outward normal. Each
material uses both the Figure 13 Table 2 fit and the fixed Fig. 14 fit.
Angles of 0° and 90° from the material principal axis are two prescribed
orientations. Each run draws 10,000 independent incidents. In the beam
plots both the outgoing energy density and polar angular flux are
normalized by incident count. The angular flux sums over the full azimuth
and divides by the solid angle in each polar band. Unresolved histories
remain visible as missing probability. Mean energy and accommodation in
the CSV describe resolved histories. The diffuse replacement count is a
property of this modeled closure. Jorge's trapping fraction was inferred
from angle-dependent flux and energy using Eqs. 12 and 15.
[Jorge et al. 2025](https://doi.org/10.1021/acs.jpcc.5c01627)
· [Beam conditions in Xu et al.](https://doi.org/10.1007/s12567-025-00628-5).

All 32 beam jobs completed with zero sampling failures. The eight explicit
chains had 24–927 unresolved histories per 10,000 incidents. All three
thresholds eliminated unresolved histories in these sampled jobs. At
threshold 20, diffuse re-emission applied to 0.20–6.15% of FEP and
11.55–16.17% of Alodine incidents across the examined fits and directions.
The longest observed history with this threshold had 23 microscopic
impacts because the closure waits for the end of the upward sequence.
For the Table 2 fits at the prescribed 0° azimuth, the threshold-20
energy accommodation coefficients are 0.5803 for FEP and 0.7712 for
Alodine. The Table 2 model values are 0.56 and 0.76 for those inclinations.
The specimen direction and numerical laboratory curves are required for
an angular comparison with the published results.

Run from the AMPS root using an available C++17 compiler, Python 3,
NumPy and Matplotlib. The expected exit code of the optional
reciprocity audit is 1 because the tested rule fails its physical gate.

```bash
out=$(mktemp -d test_output/srcOrbiter/goce-raw3d-thermalization-XXXXXXXX)
g++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic -Isrc/models/surface \
  srcOrbiter/test/test_raw3d.cpp -o "$out/test-raw3d"
"$out/test-raw3d"
"$out/test-raw3d" --audit-pantera-reciprocity
g++ -std=c++17 -O3 -Wall -Wextra -Werror -pedantic -Isrc/models/surface \
  srcOrbiter/test/audit_raw3d_collision_budget.cpp -o "$out/audit-raw3d"
/usr/bin/python3 -B srcOrbiter/tool/goce_raw3d_thermalization.py "$out/audit-raw3d" "$out/beam"
```

[Beam summary](../test_output/srcOrbiter/goce-phase3-raw3d-thermalization-yMnVyqYJ/beam/beam-summary.csv)
· [Threshold sensitivity figure](../test_output/srcOrbiter/goce-phase3-raw3d-thermalization-yMnVyqYJ/beam/3d-raw-threshold-sensitivity.pdf).

The subsequent Figure 14 comparison uses the explicit collision chain
and quantifies the contribution still possible from unresolved paths.
[Figure 14 reproduction audit](GOCE_RAW3D_FIGURE14.md).
