# GOCE wall-law sensitivity and drag-area mechanisms

The corrected-inflow [Round 4 campaign](GOCE_PUBLICATION_ROUND4A_CAMPAIGN.md)
covers 50 prescribed epochs between 28 October 2013 at 21:02:20.192835 UTC
and 29 October at 00:00:00 UTC. Every epoch has six scattering laws, one
six-rank trajectory per law, a common 400 K wall, identical geometry and
gas conditions, and disjoint rank seed identifiers. Each estimate pools
the three equal 1,000-move windows after 2,574 startup moves. The arc
mean uses normalized trapezoidal weights on actual elapsed UTC.
Accelerometer data play no role in these estimates.

## Differences at fixed inflow

The signed contrasts use the DRIA result at the same epoch as the reference.
The percentage is the ratio of the time-weighted mean difference to the
DRIA time-weighted mean. The last two columns give changes in effective drag
area due to the signed momentum components accumulated normal and tangential
to the actual facet at impact.

| Law | Deceleration (µm/s²) | Change (%) | Drag area (m²) | Normal change (m²) | Tangential change (m²) |
|---|---:|---:|---:|---:|---:|
| DRIA | 13.2909 | 0 | 3.87693 | 0 | 0 |
| Diffuse | 11.9639 | −9.984 | 3.49211 | −0.39367 | +0.00885 |
| Maxwell | 11.6826 | −12.101 | 3.40748 | −0.04818 | −0.42126 |
| CLL | 11.1970 | −15.754 | 3.26286 | +0.26238 | −0.87645 |
| Folded partial CLL, e = 0 | 13.3874 | +0.726 | 3.90490 | +0.02930 | −0.00133 |
| Folded partial CLL, e = 0.5 | 12.9773 | −2.359 | 3.78493 | +0.04226 | −0.13426 |

CLL's smaller tangential contribution more than offsets the increase in
the normal component. The diffuse change comes primarily from the normal
component. All 15 pairwise deceleration contrasts retained their respective
signs across the 50 simulated states. The smallest mean contrast, folded
e = 0 minus DRIA, is +0.09647 µm/s², with sampled extrema +0.01641 and
+0.24351 µm/s². Increasing the folded model's eccentricity from 0 to 0.5
at fixed translational energy accommodation 0.76 lowers mean deceleration
by 3.063%. Comparisons across the different model families can change
multiple scattering properties at once. These settings are prescribed
controls. The fitted flight properties of the exposed surfaces remain
undetermined.

The observed extrema describe the range across the sampled model states.
Each state and law has a single simulation, so the data cannot establish
an independent-seed uncertainty at each state. The three windows share
particle histories. The [window assessment](GOCE_PUBLICATION_ROUND4A.md)
documents the open startup-bias question.

[Wall means](../test_output/srcOrbiter/goce-publication-r5b-20261225/wall-means.csv)
· [All 15 contrasts and epoch ranges](../test_output/srcOrbiter/goce-publication-r5b-20261225/wall-contrasts.csv)
· [Figure in EPS](../test_output/srcOrbiter/goce-publication-r5b-20261225/wall-mechanisms.eps)
· [600 dpi PNG](../test_output/srcOrbiter/goce-publication-r5b-20261225/wall-mechanisms.png)

## Changes along the orbit

Let **F** be the gas-on-spacecraft force in the GOCE gradiometer reference
frame, **U** the relative gas velocity and **t** the unit inertial-flight
tangent in that frame. The positive deceleration in µm/s² is
\(-10^6\mathbf F\cdot\mathbf t/m\). The scalar drag along the flow axis is
\(D=\mathbf F\cdot\mathbf U/|\mathbf U|\), with dynamic pressure
\(q=\rho |\mathbf U|^2/2\). The effective drag area is
\(S=D/q=C_D A_\mathrm{proj}\). Projecting the gas and flight axes separately
preserves the effect of off-axis forces.

For every state the tool recomputes the union of the 300 projected BDF
triangles with GEOS. The silhouette spans 0.82918–1.40667 m². The native
raster area exceeds that union by 0.306–0.639%. The tables retain the
raster area, use the union to normalize the reported coefficient, and
check that the native raster area times its own native coefficient
reproduces the same effective area. DRIA's effective area spans
3.72431–4.11163 m². Its coefficient and silhouette change in opposite
directions over much of the arc.

To account for a finite difference, use an arithmetic midpoint of the
endpoint values, denoted by an overbar. The product identity is exact.

\[
\Delta D = \bar S\,\Delta q + \bar q\,\Delta S,\qquad
\Delta S = \bar C_D\,\Delta A_\mathrm{proj}
             + \bar A_\mathrm{proj}\,\Delta C_D .
\]

An alternative split of the same effective area uses species mass
fractions \(f_s=m_s n_s/\rho\), partial drag \(D_s\) and area response
\(B_s=D_s/(q f_s)\).

\[
\Delta S = \sum_s \left(\bar B_s\,\Delta f_s + \bar f_s\,\Delta B_s\right).
\]

All seven modeled species have positive mass fractions throughout this
arc. For DRIA, atomic oxygen and molecular nitrogen supply 59.00% and
38.04% of the time-weighted mean effective area, respectively. Over the
49 consecutive intervals the root mean square changes in DRIA drag, its
pressure term and its area term are 1.322, 1.421 and 0.171 mN. Signed
terms can cancel. The corresponding root mean square changes in effective
area, its mass-fraction term and species-response term are 0.05141,
0.00988 and 0.04760 m². The response includes changes with speed,
temperature, incidence and sampling scatter. The identities allocate
covarying changes algebraically. [Round 4B](GOCE_PUBLICATION_ROUND4B.md)
gives controlled density and composition substitutions at fixed states.

The figure compares each epoch to the first. The table also contains
successive differences, with an initial zero self-difference excluded
from the 49-interval statistics.

[State table](../test_output/srcOrbiter/goce-publication-r5b-20261225/epochs.csv)
· [Species terms](../test_output/srcOrbiter/goce-publication-r5b-20261225/species.csv)
· [Species means](../test_output/srcOrbiter/goce-publication-r5b-20261225/species-means.csv)
· [Decomposition](../test_output/srcOrbiter/goce-publication-r5b-20261225/changes.csv)
· [Figure in EPS](../test_output/srcOrbiter/goce-publication-r5b-20261225/orbit-decomposition.eps)
· [600 dpi PNG](../test_output/srcOrbiter/goce-publication-r5b-20261225/orbit-decomposition.png)

## Reproduction

Run from the AMPS root with Python 3.8+, NumPy, Matplotlib, libgeos_c
and Poppler's pdftops installed. The analysis requires the Round 4
archive, its force export and the tracked BDF. It checks the frozen plan,
export, conditions, native component and force histories before computing
the tables. The renderer needs just manifest.json, epochs.csv,
wall-contrasts.csv and changes.csv from the same analysis directory.
The EPS uses the embedded fonts from the vector PDF to retain the minus
glyphs on the installed Matplotlib 3.1.2.

```bash
out=test_output/srcOrbiter/goce-publication-r5b-replay
/usr/bin/python3 -B srcOrbiter/test/test_goce_publication_round5b.py
/usr/bin/python3 -B srcOrbiter/tool/goce_publication_round5b.py "$out"
/usr/bin/python3 -B srcOrbiter/tool/goce_publication_round5b_figures.py "$out" "$out"
```

All four focused tests passed. A fresh replay exactly reproduced the
seven CSVs and [manifest](../test_output/srcOrbiter/goce-publication-r5b-20261225/manifest.json).
The two EPS files rendered successfully in Ghostscript. Both PNGs have a
fully opaque white background and a width of 3,900 pixels at 600 dpi.
