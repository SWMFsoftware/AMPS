# Reducing the electric system in the AMPS edge/face solver

On the same periodic mixed mesh, two linked full-orbit experiments reduced the electric system from 358,744 unknowns to 266,584 and 43,628 respectively. Exact elimination of cell interiors preserves the higher-order solution. Using one integral per physical edge saves considerably more work and changes the resolved wave. These are isolated fast-wave builds. The selectable AMPS backends retain their existing implementations.

## What flux conservation requires

For an oriented edge and face the unknowns are the circulation $e_l=\int_l\mathbf E\cdot d\mathbf l$ and flux $b_f=\int_f\mathbf B\cdot d\mathbf S$. In the fixture's units Faraday advances $b^{n+1}=b^n-\Delta t\,C e^{n+1/2}$. Each row of $C$ sums the oriented edge circulations around a face. The signed sum $D$ of the faces of a volume satisfies $DC=0$ because every boundary edge occurs twice with opposite signs. Consequently $Db^{n+1}=Db^n$ for each discrete volume. Flux through an open surface can change by the circulation around its rim. The three complete periodic cuts have no rim and conserve their net flux. This update propagates any initial divergence. An accurate divergence-free launch is a separate requirement. [AMPS edge and face definitions](../../src/pic/ecsim/compatible_field.h) · [AMPS Faraday update](periodic_fields.h)

At a refinement interface, let $P_j$ expand independent global degrees of form degree $j$ to the local representation. The interface constraints need $d_{\rm local}P_j=P_{j+1}d_{\rm global}$. Both sides then use the same circulation, and a coarse face flux equals the oriented sum of its covering fine faces. The AMR launch integrates a vector potential on the independent edges and takes its discrete curl before adding the uniform guide field. Merely dropping electric entries from the existing curl would lose that guarantee.

## Two reductions on 15,360 physical leaf cells

| Representation | Global electric unknowns in GMRES | Magnetic face fluxes | Resolved divergence constraint | GMRES, steps 1 and 2 |
|---|---:|---:|---|---:|
| Existing higher order | 358,744 | 363,648 | Each of eight subvolumes per leaf | 300, 300 |
| Higher order with static condensation | 266,584 | 363,648 | Same eight subvolumes per leaf | 350, 349 |
| One whole edge and face per geometric entity | 43,628 | 44,832 | Each physical leaf | 94, 94 |

Counts include shared entities only once and eliminate hanging degrees. The base box is periodic, $64\times16\times8$, with coarse spacing 1 and fine spacing 1/2 in an interior patch. All driven mixed-base runs used the same particle loading, guide field, physical timestep, GMRES(60), restart budget of 480 total iterations, and final RHS-relative target of $4.5\times10^{-13}$. The existing mixed-mesh preconditioner uses the electric mass diagonal. The condensed experiment uses its trace restriction. [Configuration and raw run records](../../test_output/gc_pic/edge-space.PgtaydQr/README.md)

### Eliminate six cell-interior unknowns exactly

Each higher-order leaf has two interior edge integrals for each Cartesian component. The corresponding functions have zero tangential trace and are supported on a single leaf. Split the midpoint electric vector into trace and interior parts $e_T,e_I$. In this fixed-mesh, single-cell gather, the interior-interior part of the full loaded operator consists of independent six-by-six blocks. Eliminate and recover them as follows.

$$
(A_{TT}-A_{TI}A_{II}^{-1}A_{IT}) e_T
 = r_T-A_{TI}A_{II}^{-1}r_I,\qquad
e_I=A_{II}^{-1}(r_I-A_{IT}e_T).
$$

Here $r$ is the original right-hand side. The implementation used pivoted local LU and retained both couplings separately because magnetized particle rotation can make the loaded operator nonsymmetric. It recovered all electric unknowns before the ordinary Faraday update and particle push. It independently evaluated the residual of the original, full system at that recovered midpoint. This is the finite-element technique of [static condensation](https://arxiv.org/abs/1801.08914).

The local block-action witness agreed with the full loaded operator to $6.07\times10^{-16}$ relative. The largest reconstructed relative residual over the two steps was $2.10\times10^{-13}$. Across 384 probes, all six Cartesian field components differed from the original run by at most $6.94\times10^{-12}$ of the respective carrier amplitude. The largest subvolume divergence was $1.38\times10^{-16}$ in solver units. Condensation removes 92,160 global solve variables (25.69%). The code still needs the reconstructed interior field for that step and retains its original magnetic resolution.

This implementation measures algebraic equivalence. It calls the original loaded field operator twice per Schur matrix-vector product and uses additional full actions to construct and check the interior blocks. For a performance implementation, assemble the local trace/interior couplings during the existing particle-response pass, cache geometry, refactor the six-by-six response blocks when particle data change, and precondition the resulting trace system. Time setup, recovery, and the particle step together.

### One integral per whole edge and whole face

Use the lowest-order compatible hexahedral pair. Each leaf contributes 12 edge circulations, six face fluxes and one volume before intercell sharing. For $E_x$, the reconstruction is constant along $x$ and bilinear in $y,z$. For $B_x$, it is linear in $x$ and constant in the two face directions. The basis includes the line-length and face-area conversions. Fine-edge restrictions integrate the coarse field over the actual fine segment, including its length fraction and transverse interpolation. The electric and magnetic mass matrices use consistent element integrals with the same restrictions in their transposes. Particles use the reconstructed electric field and its transposed weights in current deposition. These are [first-kind Nédélec](https://defelement.org/elements/nedelec1.html) electric and [Raviart–Thomas](https://defelement.org/elements/raviart-thomas.html) magnetic spaces.

Both mesh sizes gave **exactly zero** for every tested entry of $CG$, $DC$ and the three restriction/derivative commutators. On the base mesh, the eight-step driven case had maximum leaf divergence $1.25\times10^{-16}$ and maximum change of net flux across the three periodic cuts $5.93\times10^{-18}$ in units of guide field times cut area. The largest step work defect was $5.26\times10^{-13}$ of the initial wave field energy. The one- and four-rank two-step probe histories agreed to $1.55\times10^{-15}$ of the carrier. With both cell widths halved, the two-step four-rank run took 175 and 179 iterations and again passed the flux, residual and work checks. Its electric unknown count was back to 358,744. The zero-amplitude mixed run also checked the species density and response rows and stayed stationary. [Run summaries](../../test_output/gc_pic/edge-space.PgtaydQr/summary.json)

A separate sign-fault control applied a nonuniform field in all three directions on a small bounded mesh and on its periodic counterpart. The starting magnetic fluxes had nonzero local divergence. With exact dyadic inputs the update preserved the initial signed flux on every volume exactly for both orders. Flipping one incidence sign on a coarse–fine face produced flux changes of 0.4375 (bounded) and 1.1875 (periodic) for the whole-edge pair. The corresponding higher-order checks also detected the fault. This tests the flux diagnostic independently of the axial wave and uses no particle model. [Whole-edge control](../../test_output/gc_pic/edge-space.PgtaydQr/flux-whole.out) · [Higher-order control](../../test_output/gc_pic/edge-space.PgtaydQr/flux-high.out)

### How much wave accuracy is lost?

The independent axial cold-wave calculation uses each representation's own electric and magnetic mass matrices, curl and marker weights. At $h=1$, $T/128$, the predicted signed frequency errors relative to the continuum are **+0.11555%** for the whole-edge pair and **−0.01987%** for the current higher-order pair. The whole-edge errors in $E_x/E_y$ and $B_z/E_y$ are 0.138% and 0.187%. On this wave, removing the common time discretization gives the following spatial errors.

| Uniform spacing | Whole-edge relative frequency error | Higher-order relative frequency error |
|---:|---:|---:|
| 1 | 1.3571e-3 | 2.0174e-6 |
| 1/2 | 3.3947e-4 | 1.2631e-7 |
| 1/4 | 8.4879e-5 | 7.8974e-9 |

The observed factors in this independent calculation are approximately four and sixteen per grid halving. The one-period linked whole-edge run at $h=1$ differed from its **linear** pointwise probe history by $1.10\times10^{-4}$ of the carrier at full amplitude and $5.52\times10^{-5}$ at half amplitude. Taking half the difference of opposite-sign launches isolates the odd response. Its discrepancy fell to $2.47\times10^{-8}$. The signs and amplitudes are separate full particle runs. The larger raw discrepancy includes finite-amplitude physics. These results verify the linear comparison for this wave and show why a smaller system should be costed at **matched accuracy**. [Independent predictions and linked comparisons](../../test_output/gc_pic/edge-space.PgtaydQr/wave.json)

## Measured cost including setup

The three binaries ran sequentially on the same workstation, four MPI ranks bound to cores, one thread per rank, two driven mixed-mesh steps each. Timings are seconds. Each timed run reproduced the corresponding primary run's full recorded endpoints identically.

| Method | Startup to initial record | Step 1 | Step 2 | Total wall time including shutdown |
|---|---:|---:|---:|---:|
| Existing higher order | 13.65 | 57.73 | 59.34 | 132.58 |
| Higher order, static condensation prototype | 13.26 | 94.58 | 91.65 | 201.15 |
| Whole-edge/whole-face | 3.85 | 2.92 | 2.98 | 10.15 |

The lower-order run was 13.1 times faster including setup (19.8-fold speedup over the two timed steps alone). The exact condensed prototype took 1.52 times as long including setup. These are single two-step measurements per method on this mesh, at equal timestep and grid spacing. They do not establish a speedup at equal physical error or on a cluster. [Commands and elapsed times](../../test_output/gc_pic/edge-space.PgtaydQr/times.json)

## Development decision

For applications that need the current wave accuracy and subcell flux resolution, static condensation is a mathematically equivalent reduction worth trying with a dedicated trace preconditioner. Its present implementation has a higher iteration count. The whole-edge pair is a credible low-cost option when the application tolerates its measured dispersion and leaf-scale magnetic resolution. The decisive comparison would use both methods at resolutions chosen for the same wave error, followed by a full AMR interface transmission/reflection test. Another use for the whole-edge operator is as a coarse space in a preconditioner for the original higher-order solve. This needs its own prolongation, transfer check, and timing test.

These linked tests cover a fixed periodic hexahedral mesh. Physical boundaries, bodies, dynamic refinement and long-time AMR reflection remain open. A discrete magnetic flux identity also does not certify particle charge continuity. The archived AMR scorer reports eight development passes and keeps formal AMR qualification SKIPPED.
