# Improving whole-edge accuracy at fixed electric unknown count

The candidate uses neighboring edge circulations and face fluxes to reconstruct the field inside a cell. The electric system has one circulation per independent edge. The base mixed-slab cold-plasma calculation reduced the largest continuum point-history error from **8.153% to 1.051%**, compared with **1.068%** for the existing higher-order edge/face space. The four-rank AMPS experiment tested recovery of point values. Independent numerical experiments tested the changed Maxwell and particle operators, including oblique propagation and a 2:1 planar trace. A full three-dimensional AMPS time advance with the new operators remains to be built. [Evidence and reproduction](../../test_output/gc_pic/whole-edge-accuracy.JlDFElSd/README.md)

## What can be improved in the present AMPS fixture

In the axial wave, the original whole-edge basis assigns one constant value of $E_x$ and $B_z$ within an $x$ interval. A point probe on a cell face reports the mean of the cell to its right. A field with a nonzero slope then incurs an $O(h)$ point error even when every stored integral is exact. The transverse $E_y$ is already nodal at that probe. Its phase error offers a way to tell whether the time advance also needs improvement.

On three equal-width cells with means $u_{i-1},u_i,u_{i+1}$, the quadratic that integrates to those means gives the following value at the left edge of cell $i$.

$$
u(x_i^+) = \tfrac13 u_{i-1}+\tfrac56 u_i-\tfrac16 u_{i+1}.
$$

A four-step AMPS run used this formula in an additional observer for $E_x,B_z$ at all three established probe planes. The mesh had 45,056 physical leaves, 134,784 electric unknowns and 134,976 magnetic fluxes. It carried 360,448 ions and the same number of electrons on four MPI ranks. The original field, particle, solver, cut-flux and divergence records reproduced the archived four-step run byte for byte. There were 112 GMRES iterations in total. Errors below are maxima over the three probes and five endpoints, normalized to the incident electric or magnetic amplitude.

| Four-step linked plasma run | $E_x$ | $E_y$ | $B_z$ |
|---|---:|---:|---:|
| Original observer | 1.926% | 0.2044% | 1.704% |
| Recovered observer | 0.0977% | 0.2044% | 0.0184% |

These points sample the initial tails and early evolution. Packet passage and interface reflection occur later. The largest measured change in a periodic cut flux was $5.76\times10^{-18}$ of guide field times cut area. The largest discrete magnetic divergence was $2.78\times10^{-17}$ in solver units. [Linked scoreboard](../../test_output/gc_pic/whole-edge-accuracy.JlDFElSd/linked.json)

## Changing the field advance and the particle coupling

Let $e_i$ be the field integral on interval $i$. On intervals $i-1,i,i+1$ fit a quadratic $I(e)(x)$ to the **three integrals**, using the physical width of each interval. Let $Gv$ consist of the oriented nodal differences $v_{i+1}-v_i$. Define the nodal reconstruction by integration within each cell.

$$
N(v)(x)=v_i+\int_{x_i}^x I(Gv)(s)\,ds .
$$

This gives the original value at both endpoints, reproduces a cubic nodal field and satisfies $\partial_x N=I G$. On Cartesian products, the electric $x$ component uses $I_xN_yN_z$ and the positive-normal magnetic $x$ component uses $N_xI_yI_z$. The other components follow by cycling the coordinates. AMPS orients a stored $xz$ face toward $-y$, so the storage adapter must convert its sign when forming the Cartesian $B_y$. [Reconstruction](oracle/whole_edge_reconstruction.py) · [Three-dimensional controls](oracle/check_whole_edge_accuracy.py)

The numerical experiment integrates products of these shapes to form the electric and magnetic mass matrices $M_E,M_B$. Four Gauss points per axis integrate the cubic products exactly. The two original Gauss particle sites per axis still determine the cold particle response. If $H$ interpolates an electric circulation vector to those sites, $H^T$ deposits the corresponding particle current with the same weights. The axial calculation uses the original midpoint rotation for the ions and electrons. Its vacuum operator is $M_E+(\Delta t/2)^2 C^T M_B C$ in solver units with $c=1$. The particle-response term is assembled using the reconstructed $H$ on both sides of the rotation. Consistent use of these operators preserves the discrete work exchange. [Axial time advance](oracle/compact_packet.py)

The magnetic update still sums electric circulations around each oriented face.

$$
b^{n+1}=b^n-\Delta t\, C e^{n+1/2},\qquad
D b^{n+1}=D b^n\quad (DC=0).
$$

A closed cell preserves its initial signed flux, including any initial divergence. A complete periodic cut preserves its net flux. An open face can exchange flux through its rim. The stored magnetic resolution remains one flux per independent face. The polynomial supplies reconstructed subcell values without introducing independently resolved subcell modes.

## Independent whole-flight measurements

The compact periodic slab is 256 units long with refinement on $64\le x<128$ and probes at 32, 96 and 192. The calculation follows the nine-mode packet for 288 units of group travel using an independent sparse direct solve. The continuum reference superposes the cold-plasma or vacuum modes at the measured positions and times. Every run uses the original particle sites, frequencies, physical packet and normalization. For the plasma, $T$ is the central mode period. The quoted error is the maximum absolute error over all components, probes and endpoints divided by the corresponding incident carrier. These results describe the linearized problem. [40 comparisons, flux and energy records](../../test_output/gc_pic/whole-edge-accuracy.JlDFElSd/final.json)

| Plasma method | $h=1$, $T/128$ | $h=1$, $T/256$ | $h=1/2$, $T/128$ | $h=1/2$, $T/256$ |
|---|---:|---:|---:|---:|
| Original whole edge | 8.153% | 7.983% | 4.588% | 4.400% |
| Recovered probes alone | 4.092% | 4.847% | 0.354% | 1.134% |
| Recovered probes and blended transverse electric mass | 4.116% | 4.691% | 0.304% | 1.127% |
| Compatible reconstruction throughout | **1.051%** | **0.314%** | **0.990%** | **0.254%** |
| Existing higher-order edge/face | 1.068% | 0.429% | 0.992% | 0.264% |

The half-consistent, half-lumped transverse electric mass cancels the leading axial vacuum spatial frequency error on a uniform mesh. Its improvement in the plasma packet depends strongly on grid and timestep. At $h=1/2,T/128$ the readout-only and blended cases even give smaller total errors than the compatible reconstruction. Halving the timestep makes both of those results worse as spatial and temporal phase errors cease to cancel. For the compatible reconstruction the same halving reduces the error from 0.990% to 0.254%.

In vacuum on the base mixed mesh the original and reconstructed schemes gave 8.526% and 3.942% at $T/64$, and 7.824% and 1.035% at $T/128$. The readout-only variant gave 2.259% and 5.163% at those two timesteps. A single favorable grid/timestep pair would give a misleading ranking.

A separate three-dimensional Fourier-cell calculation isolates the **spatial frequency error** before midpoint time discretization. It compares the fast branch with the continuous cold two-species Maxwell and momentum equations for the same guide field and $|k|=2\pi/32$. The axial continuum frequency also agrees with the independent cold dielectric root. At $h=1$ the signed relative errors are shown as fractions.

| Propagation direction | Original | Compatible reconstruction |
|---|---:|---:|
| $(1,0,0)$ | $+1.3571\times10^{-3}$ | $-2.7839\times10^{-7}$ |
| $(2,1,0)$ | $+8.4800\times10^{-4}$ | $+6.5315\times10^{-9}$ |
| $(2,1,1)$ | $+5.6105\times10^{-4}$ | $-2.0896\times10^{-9}$ |

The axial reconstructed errors at $h=1/2,1/4$ were $-2.01\times10^{-8}$ and $-1.30\times10^{-9}$. These checks isolate propagation from the choice of observer. The small numbers apply to the stated smooth branch and wavenumber. [Three-dimensional dispersion calculation](oracle/whole_edge_modes.py)

At the base plasma point, the directional observer recovered entrance and exit echoes of 0.0832% and 0.0869% of incident amplitude for the original scheme. For the reconstructed model these were 0.00186% and 0.00044%. Its planted-signal extraction error was 0.00121% of incident amplitude. The exit value therefore lies below the size of the observed extraction error, and even the entrance value is close. The transmission-phase deviation from the continuum changed from $-0.01557$ to $+0.01532$ radian. In vacuum its magnitude increased from 0.01134 to 0.02591 radian at the base timestep. These measurements support the improvement in pointwise accuracy and show why a more accurate spatial representation need not improve every finite-timestep observable.

## The coarse–fine constraint and its cost

A coarse unit face under $B_z=x$ on $0\le x\le1$ has flux $1/2$. An equal split gives each child $1/8$. The exact four child fluxes are $1/16,1/16,3/16,3/16$. Consequently, a sharper coarse trace paired with equal child fluxes would disagree locally even though the parent sum closes exactly.

On a flat periodic 2:1 interface, integrate $I$ on each half-edge to obtain $P_1$ and sample $N$ at the fine vertices to obtain $P_0$. The measured edge commutator $G_fP_0-P_1G_c$ was below $6\times10^{-17}$. The tensor face restriction $P_1^x\otimes P_1^y$ and tangential edge restrictions $P_1^x\otimes P_0^y$, $P_0^x\otimes P_1^y$ then give the same fine flux whether one takes the curl before or after restriction. The largest child-face difference was $4.45\times10^{-16}$. Using the original equal split with the reconstructed edges produced a defect of 0.2823. The linear normal field gave all four analytic child fluxes to $1.4\times10^{-17}$. This test exercises a planar trace with a complete coarse stencil.

On a separate three-dimensional periodic Cartesian product mesh with unequal widths, the pointwise curl and divergence commutators were within $1.07\times10^{-14}$, and the Faraday step preserved every cell's signed flux to $8.89\times10^{-16}$. An injected single-face error of $1/8$ was detected. The full reconstructed plasma flights conserved perturbation energy to $4.0\times10^{-13}$ relative and periodic magnetic flux to $4.1\times10^{-16}$ of the launched absolute flux.

The base one-dimensional loaded system had **640 electric unknowns** for both whole-edge advances. Its stored sparse matrix grew from 2,560 to 7,680 entries. In three dimensions, assembled rows, communication width, setup and preconditioning could outweigh the smaller solve dimension. Timings for the four-step observer concern the original operator. A speed advantage at equal accuracy needs a linked comparison.

## Recommended AMPS decision test

Implement the reconstruction as an opt-in whole-edge experiment. Assemble the transfer first on one interior refined octant, including its edges, corners and periodic images. At that geometry freeze one stencil per shared entity, specify how coarse moments are assembled when neighboring coarse cells are covered by finer leaves, and use the identical transfer and transpose on each owner. Check the identities for every hanging edge and face, child magnetic flux sums, all three periodic cuts, and a manufactured oblique field. Outer walls and embedded bodies require their own one-sided or restricted trace construction.

Then build $M_E$, $M_B$ and the particle gather/scatter from the same reconstruction and repeat the signed loaded packet on one and four ranks at two timesteps. Compare staggered field histories, entrance and exit reflections, particle work, local magnetic flux, iterations, memory, halo bytes and elapsed time including setup against whole-edge and higher-order edge/face at matched accuracy. The existing whole-edge matrix is a natural first preconditioner to cost. Application claims also need a test on sharp spatial gradients, where a smooth unlimited quadratic can overshoot.

The [external review description](WHOLE_EDGE_SCHEME_REVIEW.md) gives the loaded electric system, the work and flux balances, the coarse–fine transfer coefficients and a worked example where child fluxes agree but point traces differ.
