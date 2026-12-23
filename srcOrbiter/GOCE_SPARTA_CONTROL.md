# Controlled AMPS and SPARTA slab comparison

Round 3 compares the two solvers on the closed convex V5 slab. The
archived TU Delft GOCE coefficients and intersecting released spacecraft
mesh are outside this numerical comparison. The gas and wall inputs
below are the already documented V5 verification conditions.
[AMPS V5 baseline](GOCE_SLAB_VERIFICATION.md#pure-species-v5-control)
· [Outstanding GOCE reference inputs](GOCE_SPARTA_REFERENCE.md#inputs-to-request-for-the-archived-082-file).

## Common physical conditions

The AMPS case `cll-s5-a45-o-pure` used normal-flux face injection,
the force-free cut-surface mover, and a neutral O gas with collisions
off. Its independent analytical force check passed. The common slab has
12 outward triangles and retains its original coordinates and order.
SPARTA uses that same metre geometry, open faces in all directions and
the flux-weighted drifting reservoir at each face. Its logs record zero
gas collision attempts. Both solvers report the force on the body in the
mesh axes before normalization by dynamic pressure times 1 m². Drag is
the force component in the gas-minus-body bulk flow direction. Neither
solver's projection-area implementation enters the comparison.

| Quantity | Value |
|---|---|
| Flow | (-2731.4754344206167, 312.16862107664184, 234.12646580748148) m/s |
| Number density and mass | $10^{14}$ m⁻³ and $2.6567628751341245\times10^{-26}$ kg |
| Gas and wall temperatures | 293 K and 300 K in AMPS conventions |
| CLL normal energy accommodation | 0.76 |
| CLL tangential accommodation | 0.5101020514433644 momentum in AMPS, 0.76 energy in SPARTA |
| SPARTA time step | $1.200927\times10^{-5}$ s, the printed AMPS step, and half that value in the refinement |

SPARTA's thermal products $k_BT_g$ and $k_BT_w$ match AMPS after
scaling the SPARTA input temperatures by the ratio of the two compiled
Boltzmann constants. For the tangential CL law, SPARTA's energy
coefficient is $\sigma_t(2-\sigma_t)$, where $\sigma_t$ is the AMPS
momentum coefficient. The native AMPS force is from its last 1,000-slot
window with 50,194 independent hits. The independent CLL panel oracle
integrates over incident Maxwellian flux and the outgoing normal Rice
distribution. Convexity prevents a scattered particle from hitting the
body again.
[SPARTA source at the pinned revision](https://github.com/sparta/sparta/blob/d45cd118e48c77190e32be8163a63e692d91a3e0/src/surf_collide_cll.cpp#L258-L281).

## Sampling and controls

Each SPARTA arm uses four distinct RNG seeds. It starts with an empty
box, burns 800 base-step equivalents and samples five equal 400-step
windows. The half-step run doubles both step counts to match the
exposure time. The nominal and half-step grids have 12 cells per axis.
The larger exterior uses 18 cells per axis, preserving the nominal
physical cell widths. The rotation control cyclically permutes all
geometry and velocity components together and maps the resulting
signed forces to the original axes. An initial SPARTA row written at
the end of burn-in contains only zeros and belongs to no force window.
The reader checks and omits that row and requires all five late blocks.

Use independent SPARTA replicate means for each reported standard
error. Combine them in quadrature with the native AMPS independent-hit
SE or the other SPARTA arm's replicate SE. The prespecified numerical
screens are four combined SE for each Cartesian component and 1.96
combined SE for drag, following the existing slab criteria. These are
pointwise screens. The first-minus-last block contrast is paired within
each seed and reported separately. The run plan gives a kinematic
upper bound on the Maxwellian fraction with axial speed slow enough
that its transit could exceed burn-in. This bound is a reservoir
probability and supplies no force correction.

## Round 3 results

All 16 refined SPARTA jobs completed with zero gas collision attempts.
Each of the four arms recorded 396,527–396,940 wall hits over its
four seeds. The slow-transit probability upper bound was
`1.15e-9` in the larger box. The largest first-minus-last mean
difference was 2.662 paired SE for the larger-box Y coefficient.

| Source | Cₓ | Cᵧ | C𝓏 | Cᴅ | Drag SE |
|---|---:|---:|---:|---:|---:|
| Independent panel integral | −6.583642 | −1.576931 | −1.182699 | 6.238709 | — |
| AMPS native V5 O | −6.540783 | −1.561986 | −1.162421 | 6.199692 | 0.028176 |
| SPARTA nominal | −6.582367 | −1.572522 | −1.180859 | 6.238101 | 0.005191 |
| SPARTA larger box, matched cell width | −6.584896 | −1.576439 | −1.178281 | 6.240381 | 0.006706 |
| SPARTA half step | −6.586701 | −1.576258 | −1.183608 | 6.241736 | 0.003283 |
| SPARTA cyclic axis permutation | −6.580236 | −1.575008 | −1.178128 | 6.235942 | 0.002182 |

All 20 prespecified nominal contrasts passed. The largest absolute
AMPS–SPARTA component difference was 2.382 combined SE in Z, and
their drag difference was 1.341 combined SE. The SPARTA nominal
results were within 2.053 component SE and 0.118 drag SE of the
analytical integral. The larger exterior, half step and cyclic
rotation passed their component and drag screens. These precisions
and the single tested incidence limit the numerical claim. The TU
Delft spacecraft surface and direct-node input request remain open.
The repeat with the final driver reproduced all 80 coefficient
windows byte for byte. Independent Decimal arithmetic agreed on
the arm means, SE and screen results.
[Frozen repeat plan](../test_output/srcOrbiter/goce-phase3b-round3-CYX5pnzP/controls-verified/plan.json)
· [Repeat comparison and recorded output digests](../test_output/srcOrbiter/goce-phase3b-round3-CYX5pnzP/controls-verified/comparison.json)
· [Independent readback](../test_output/srcOrbiter/goce-phase3b-round3-CYX5pnzP/controls-final/independent-readback.log)
· [First exterior comparison with unchanged grid counts](../test_output/srcOrbiter/goce-phase3b-round3-CYX5pnzP/controls/comparison.json).

## Reproduction

Use the pinned SPARTA archive under the persistent GOCE reference
directory and the audited native AMPS V5 case. The two solvers run in
separate output trees.

```bash
out=$(mktemp -d test_output/srcOrbiter/goce-sparta-common-XXXXXXXX)
version=d45cd118e48c77190e32be8163a63e692d91a3e0
source=/data/vtenishe/goce/raw/gas-surface-interaction/sparta/sparta-$version.tar.gz
tar -xzf "$source" -C "$out"
cmake -S "$out/sparta-$version/cmake" -B "$out/sparta-build" \
  -DBUILD_MPI=off -DCMAKE_BUILD_TYPE=Release
cmake --build "$out/sparta-build" --parallel 4
amps_results=test_output/srcOrbiter/goce-v5-pure-round2-20261222
build_receipt=test_output/srcOrbiter/goce-v5-pure-round2-20261222-builds/build-O_NRLMSIS.json
/usr/bin/python3 -B srcOrbiter/test/goce_sparta_slab.py plan "$amps_results" \
  "$build_receipt" "$out/sparta-build/src/spa_" "$source" "$out/controls"
/usr/bin/python3 -B srcOrbiter/test/goce_sparta_slab.py run "$out/controls"
/usr/bin/python3 -B srcOrbiter/test/goce_sparta_slab.py report "$out/controls"
```

The test driver uses the campaign's assigned cores 6–9. Edit the
`CPUS` tuple before generating a fresh plan if those cores are
unavailable. This does not alter the gas or wall settings. The plan
records the executable, source archive, geometry, native AMPS
force record, input hashes, seeds and numerical variants.
