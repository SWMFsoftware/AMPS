# Fixed 2:1 Maxwell operator witness

The local AMPS mesh probe exercises its regular bounded 2:1 tree construction and writes a global x-fastest finest-tile level map. The offline witness reconstructs the physical leaf cells from these labels, checks exact coverage, and applies periodic identification to that geometry for a particle-free model. Distances use the mesh probe's normalized length, with a half-unit finest tile. Periodic identification is a choice for the matrix experiment. The bounded AMPS mesh probe itself advances no fields.

Let (P) prolong independent electric corner values onto hanging corners by trilinear interpolation. At every leaf centre, the derivative in direction (d) uses the difference of the four-corner means on the two opposing planes divided by the leaf width. Write (C_P=CP) for the resulting Faraday curl. With leaf volumes (V_B), the candidate Ampère curl is (A_B=G_E^{-1}C_P^T V_B). The positive diagnostic metric (G_E) is formed by adding (V/8) at each leaf corner and reducing the weights to independent nodes with (P^T). Both vector metrics use the same weights for each field component. This choice makes the vacuum curl work cancel in the volume-weighted field energy. The arithmetic check does not determine the electric metric to use in a production AMR operator.

The weak magnetic divergence uses the negative volume-weighted transpose of the prolonged scalar gradient. Electric divergence differentiates the three prolonged components on each leaf. The witness measures (D_B C_P) and (D_E A_B) separately, in inverse squared normalized length. It matches sparse actions to independent direct plane differences and corner scatter. It checks constant and affine interpolation, then deliberately omits a hanging-node weight, omits the hanging-node transpose contribution, and duplicates a leaf owner. The unrefined periodic control must close both divergence identities to the arithmetic limit. The refined run reports its actual defects and the location of the maximum row. The existing AMPS nonuniform-mesh refusal remains a separate linked test.

Build `test/gc-center-halo-amr-norm` through the normal AMPS configuration path. Run `mpiexec -n 1 /path/to/amps --amr-mesh-only` and `mpiexec -n 4 /path/to/amps --amr-mesh-only` in distinct output directories. Then run from the source root.

```sh
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  test/srcGCUniformOscillation/oracle/fo_amr_maxwell_operators.py \
  /path/to/one-rank/mesh-levels.txt /path/to/four-rank/mesh-levels.txt \
  /path/to/new/operators.json
```

The December 7 model used 448 coarse leaves, 512 fine leaves, 828 independent corners and 288 constrained corners. Its interpolation, direct-action, work and fault checks passed. The refined magnetic and electric divergence identities failed with maximum entries 0.08333 and 0.94896. The uniform controls were exactly zero. The proposed composite operator needs a compatible divergence/curl design or an independently frozen convergence budget before a linked wave test. No particle crossing, live refinement or production AMR qualification is scored by this evidence. [Local matrix and fault receipts](../../test_output/gc_pic/fo-local-closeout.trEm8O5A/amr/operators-final.json)
