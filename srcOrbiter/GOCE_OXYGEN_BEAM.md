# Oxygen-beam data for Phase 3

## Goto BSF-30 experiment

Goto et al. used a mixed hyperthermal oxygen beam on AO-exposed sample
B-3 at room temperature without active sample temperature control. The
atomic-O component had a mean incident energy of 482.3 kJ/mol and
an approximate FWHM of 70.74 kJ/mol. The beam and detector angles are
measured from the outward surface normal. The publication gives a
0.344 m sample-to-ionizer path. The time origin corresponds to the
mean-energy O atoms arriving at the sample. The published atomic-O
signals already include corrections for ion flight time and O₂
dissociative ionization. The reference curves are [Goto Figure 2b](/data/vtenishe/goce/raw/gas-surface-interaction/goto/ap5c02500.pdf)
and [supporting Figures S7 and S9](/data/vtenishe/goce/raw/gas-surface-interaction/goto/ap5c02500_si_001.pdf).

The reader identifies the incident atomic-O spectrum by its blue line.
In the 12 S7 panels it records the span of visible yellow measurement
glyphs for each source pixel column. This preserves apparent spread,
overplotting, clipping and missing columns. Adjacent columns may belong
to the same glyph. The result does not contain independent time-bin
counts or experimental error bars. The blue and red fitted components
do not enter the measured signal. Figure S8 is excluded because it
shows molecular oxygen at the detector and its incidence labels and
caption disagree. In S9 the colored markers encode incidence angle.
The radial ordinate retains the publication's common relative-flux
scale. Overlapping markers with uncertain centers are omitted, and the
readback retains both the nominal detector setting and pixel-derived
angle. The plots do not smooth the spectra or fill gaps.

The readback gives a 480.92 kJ/mol mean and a 75.68 kJ/mol width at
half maximum. The width range from the stroke and axis calibration
is 56.98–94.79 kJ/mol. It includes the approximate 70.74 kJ/mol
width in the paper. Use the digitized curve as plot evidence with
that resolution.

## Ideal detector response and specular control

The available instrument information supports a controlled point-detector
mapping. If all emissions leave at the same instant at a speed
\(v=L/t\), their energy is \(E=mv^2/2\). A number flux density in
energy \(P_E\) changes to a number flux density in time by multiplying
by \(|dE/dt|=2E/t\). The ionizer detects number density, which adds
the factor \(1/v\). Thus \(N(t)=P_E(E)2E/(tv)\) up to the detector
gain. This gives the paper's \(P_E\propto t^2N(t)\) relationship.

The script applies this operator to the measured incident-energy shape
for the ideal specular kernel, for which the outgoing and incoming
energies are identical. The nominal 30° incidence and 30° detector
panel is the only nominal specular ray among the figures used here.
The ideal impulse omits the measured beam's arrival-time distribution
at the surface and integrates no detector aperture. Its separate
ordinate displays peak-scaled ideal density with no scaling of the
published data. This checks the operator and the arrival-time scale.
A peak at 44.45 µs on the ideal curve follows from the source energy
distribution and nominal path.
A quantitative AMPS comparison requires an independently specified
wall law for the specimen, the actual wall temperature, and sufficient
metadata for the joint incident speed and arrival time and the
detector aperture. The absolute comparison is **SKIPPED**.

## Minton and Hocker R-plane sapphire comparison case

Minton et al. measured scattered O on oxygen-pre-exposed polished
R-plane sapphire held at 677 K. Figure S6 reports 506 kJ/mol mean
incident energy at 70° incidence and traces at 75°, 55° and 30°
detector angles. The authors specify a 0.344 m surface-to-ionizer
path in Section 2.3. The analytical diffuse control uses the
wall-temperature effusive energy distribution, \(P_E(E)\propto E
\exp[-E/(RT_w)]\), with the same idealized density response as the
Goto control. A common peak-scaled conditional shape is shown
for all three sapphire detector directions on a separate ordinate.
The ideal diffuse peak is 290.66 µs.
[Minton text, Sections 2.3 and 2.4](https://doi.org/10.26434/chemrxiv-2021-x41bm-v2)
· [Published Figure S6](/data/vtenishe/goce/raw/gas-surface-interaction/minton/am1c14196_si_001.pdf).

Hocker et al. used a 7,953 m/s incident O atom, 70° incidence, and
slabs equilibrated at 300 K. Their Table 1 gives 97.00% reflected for
clean R-plane alumina and 99.78% for the oxygen-coated R-plane case.
The corresponding specular ratios are 15.26% and 21.70% conditional
on reflection. These are computational classifications and the
published angular histograms do not supply velocity triples
conditioned on the three detector directions. The specimen
conditioning and temperature also differ. The TOF readback and
simulation setup can therefore support preparation of a controlled
comparison, while the quantitative comparison is **SKIPPED**.
[Hocker Sections 2.2, 2.3.1 and Table 1](/data/vtenishe/goce/raw/gas-surface-interaction/hocker/s12567-025-00656-1.pdf).

## Reproduce the figure readback

The driver requires Poppler `pdfimages` and Python with NumPy, SciPy,
Pillow, and Matplotlib. It verifies the three PDF hashes before reading
any data. The output directory must be new.

```bash
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/digitize_goto_beam.py \
    --raw-root /data/vtenishe/goce/raw/gas-surface-interaction \
    --output test_output/srcOrbiter/goce-oxygen-beam

OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/test/test_goto_beam_tof.py -v
```

The tables record spectrum and marker values, panel metadata,
digitization bounds and coordinates, and the separate ideal
specular and diffuse timing controls. The source checksums and
scope limitations are in `manifest.json`.
