# Same-condition demonstration of self-excited Alfvén turbulence

The demonstrator runs the compiled Track A resonant collision generator and
elastic bin-payment kernel, and the compiled Track B legacy mesh and rate
table. A single driver evolves the represented proton population and applies
the wave payments. It runs A's four-spectrum representation alongside both
the resolved and integrated versions of B. This is a stationary mean-field
kernel experiment. Full AMPS particle sampling, moving-tube evolution and
observational validation have separate qualification gates.

## Relation to the Parker spiral workflow

The standalone executable initializes one homogeneous slab with a fixed
mean field and plasma density. It calls Track A's `BuildGenerator` and
elastic bin-payment proposal, and Track B's `BuildPitchMesh` and
`RateTable`. It then advances the proton counts and the spectrum in that
slab. AMPS creates Parker field lines and advances the transport system
through a separate host entry point. The demonstrator exercises local
resonant scattering and signed wave–particle exchange. A linked
Parker-spiral test would also exercise focusing, wave propagation through
the expanding tube, and feedback on particle transport along the line.
[Slab driver](../../test/b9/b12_slab_demo.cpp) · [AMPS field-line initialization and host step](../../main_lib.cpp)

## Physical conditions

| Input | Shared value |
|---|---|
| Mean magnetic field and bulk motion | 5 nT, homogeneous plasma at rest |
| Proton and electron number densities | Each 4.7923 cm⁻³, no alpha particles |
| Thermal background | Isotropic Maxwellians at 120,000 K each, used to characterize the physical regime |
| Propagating waves | One branch along the magnetic field, with nondispersive Alfvén speed 49.82 km/s |
| Energetic protons | 250 m⁻³, about 5.2 × 10⁻⁵ of the background proton population |
| Wave-frame proton speed | Smooth shell, centred at 2,000 km/s (about 21 keV), with 200 km/s half-width |
| Initial pitch distribution | \(F(\mu)\propto 1+0.2\mu+0.2(\mu^2-1/3)\) in the populated wave frame |
| Wave input | 1 J magnetic in a volume of \(10^{15}\) m³, equivalent to seed rms \(\delta B/B_0=0.01003\) |
| Initial support | \(2\times10^{-8}\) to \(8\times10^{-7}\) rad/m |
| Initial shape | \([1+(10^7\,\mathrm{m}\,k)^2]^{-5/6}\), integrated in linear wavenumber over each owner's bins |
| Duration | 2,400 s of plasma-frame time, with transport, focusing, reflection, cascade and injection disabled |

At the initial cut, A divides the occupied branch equally between left and
right helicities. B uses the same physical energy density. The quadrupole
term gives the two pitch hemispheres different gradients. For positive
protons on the along-field branch, positive pitch selects A's right-handed
power and negative pitch selects its left-handed power. The finite support
leaves a gap about 90° on this isolated slab. Its particles enter streaming
and particle-number diagnostics and do not scatter.

These values represent a dilute energetic-proton population in weak
turbulence. The thermal parameters characterize the background and do not
enter the nondispersive generator. At the highest occupied wavenumber,
\(kd_i=0.083\). The independent warm-plasma screen predicts phase speeds
roughly 6% away from the nondispersive value there. Interpret feedback
differences within the common nondispersive approximation. [Domain screen](b12_native_domain.py)

## Evolution and controls

The initial population is formed from the same wave-frame shell on each
model's pitch grid. On a simultaneous plasma-frame slice the count per
pitch is proportional to \(F/a\), where
\(a^{-1}=\gamma_A(1+v_A p'\mu/E')\). Each speed panel has the same
represented count in both models. Exact cell integrals initialize A, and
exact dual-cell integrals initialize B. In the finest calculation the
initial field-aligned streaming differs by about four parts per million
between these two discretizations.

For adjacent pitch states \(i\) and \(i+1\), their magnetic spectrum sets
the two directed rates. The signed number flux from state \(i\) is

\[
J_i=r_{i\to i+1}N_i-r_{i+1\to i}N_{i+1}.
\]

The driver solves the tridiagonal forward equation with backward Euler.
Each host interval freezes the rates from the committed spectrum. It uses
the same discrete face flux for the particle update and the wave payments.
At fixed wave-frame momentum \(p'\), a pitch change carries plasma-frame
kinetic work \(\Delta K=\gamma_A v_A p'\Delta\mu\). The magnetic
wave payment is \(-\Delta K/2\), because the total Alfvén-wave energy
contains an equal kinetic component. A partitions a transfer at physical
bin edges using its elastic proposal. Resolved B assigns each link to
its legacy resonant bin and uses the shared energy of both harmonics.
Integrated B updates the branch total and reconstructs the fixed seed shape.
Each live arm feeds the updated spectrum into the next host interval.
In the frozen controls the same particle equation runs with a fixed wave
seed and a holding reservoir pays the wave side.

The code decodes particle kinetic energy and field-aligned streaming from
the evolved pitch population. It checks independent kinetic work
\(W\), magnetic change \(\Delta E_B\), and holding work \(Q_\text{hold}\)
using \(W+2\Delta E_B=Q_\text{hold}\). The largest residual in the
finest run was \(9.5\times10^{-16}\) J.

## Comparison after 2,400 s

| Model | Magnetic energy gained | Particle energy change, live | Extra particle work, live minus frozen | Streaming reduction |
|---|---:|---:|---:|---:|
| A, four spectra | 29.952 mJ | −59.904 mJ | −7.131 mJ | 1.566% |
| B, wave-number resolved | 27.718 mJ | −55.436 mJ | −2.652 mJ | 1.450% |
| B, integrated | 26.706 mJ | −53.413 mJ | −0.629 mJ | 1.397% |

Particle anisotropy drives wave growth in all three cases. The feedback is
strongest when Track A can build power preferentially in the part of the
right-handed spectrum that scatters the outward population. Its
right-handed branch energy grows by 32.963 mJ while its left-handed energy
falls by 3.011 mJ overall. Resolved B captures the localization in
wavenumber and shares that power between the two pitch hemispheres.
Integrated B keeps the shape fixed and spreads the additional power across
the full seeded support.

The three runs used successively 120, 240 and 480 requested pitch cells,
12, 24 and 32 speed nodes, and host steps of 20, 10 and 5 s. Refining the
last level changed the A-minus-B feedback contrasts by 0.017 mJ for
resolved B and 0.023 mJ for integrated B. The contrasts themselves are
4.478 and 6.502 mJ in magnitude. This is a joint numerical sensitivity
check with the wave grids held fixed.

## Reproduce

Run the strict and sanitizer smoke, followed by the full three-level demo.

```sh
python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --only b12-compiled-slab-smoke --only b12-compiled-slab-demo \
  --output-dir test_output/srcSEP/b12-slab-demo-reproduction
```

The full run writes `comparison.pdf`, `comparison.png`, `history.csv`,
`spectrum.csv` and `results.json`, plus the generated inputs, raw
spectra and build log. The spectral CSV reports A's two helicities and
their sum conservatively remapped onto the B bins. It identifies the
reconstructed integrated-B spectrum. The raw history retains both A
helicities on their original grid. [Runner](../../test/run_b12_slab_demo.py) · [Compiled driver](../../test/b9/b12_slab_demo.cpp)

The companion `spectrum_and_rates.pdf` and PNG show the final spectrum
and the signed wave-energy growth and damping rates for 0–100 s and
1,200–2,400 s. Each rate is the interval average

\[
\bar\Gamma_E(k)=\frac{\ln[E_B(k,t_2)/E_B(k,t_1)]}{t_2-t_1}.
\]

Positive values are growth and negative values are damping. The rates
are in s⁻¹ and describe magnetic energy. Plotting uses common clipped
wavenumber bins. For A, conservatively remap each helicity's energies
before forming its ratio. Integrated B reconstructs the fixed seed shape
at both cuts, so its fractional rate is the same across the seeded band.
`spectral_rates.csv` includes every bin and all four output intervals,
with the two magnetic energies used in each calculation.

`wave_power_density.pdf` and PNG show the absolute magnetic variance
spectrum. The left panel compares the common seed and the final branch
totals for all three runs. The right panel shows both final Track A
helicities against the equal initial split. The ordinate is
\(P_B(k)=2\mu_0 E_{B,j}/(V\,\Delta k_j)\) in SI, converted to nT² per
rad/m. The sum \(\sum_j P_B(k_j)\Delta k_j\) recovers
\(\langle|\delta B|^2\rangle\), about 0.00251 nT² for the seed.
`wave_power_density.csv` gives this power density at each saved time on
the common wavenumber grid.
