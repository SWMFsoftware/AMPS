# Recombination rate coefficients

The two dissociative-recombination sources of srcMars take their rate coefficient α(Tₑ) from the runtime input:

* O₂⁺ + e⁻ → O + O, the Hot O source (`O/Oxygen.cpp`);
* CO⁺ + e⁻ → C + O, the COpDR Hot C source (`C/Recombination.cpp`).

The case selects a law with `rate_model = NAME`. NAME is a library law compiled into every build or a `rate_coefficient` block of the input. Changing the law needs no rebuild. The code is in `RateCoefficient.h` and `RateCoefficient.cpp`.

## Formula and units

A law is a list of temperature segments. Segment *i* is used for Tₑ ≤ T*ᵢ*, where T*ᵢ* is its upper bound; the first segment whose bound is not exceeded applies. The last bound is always `inf`.

α(Tₑ) = a*ᵢ* · (T_ref,*ᵢ* / Tₑ)^b*ᵢ* · exp(−c*ᵢ* / Tₑ)  [cm³ s⁻¹]

with Tₑ in K. The exponential factor is applied only when c*ᵢ* ≠ 0.

The source multiplies α by the ion and electron densities. M-GITM stores densities in m⁻³, so both are converted to cm⁻³ and the product is converted from cm⁻³ s⁻¹ back to m⁻³ s⁻¹:

rate = α · (n_ion / 10⁶) · (nₑ / 10⁶) · 10⁶  [recombinations m⁻³ s⁻¹]

This conversion is applied once, for every law. A user writes only α.

## Library

| Reaction | `rate_model` | α(Tₑ), cm³ s⁻¹ | Citation in the legacy code |
|---|---|---|---|
| O₂⁺ + e⁻ | `Mehr` | 1.95×10⁻⁷ (300/Tₑ)^0.70 for Tₑ ≤ 1200 K; 7.39×10⁻⁸ (1200/Tₑ)^0.56 above | Mehr and Biondi [1969] |
| O₂⁺ + e⁻ | `Hodges` | 1.6×10⁻⁷ (300/Tₑ)^0.55 | Hodges [2000] |
| O₂⁺ + e⁻ | `Peverall` | 2.4×10⁻⁷ (300/Tₑ)^0.70 | Peverall [2001] |
| CO⁺ + e⁻ | `Rosen` | 2.75×10⁻⁷ (300/Tₑ)^0.55 | Rosen [1998] |
| CO⁺ + e⁻ | `Cloutier` | 6.47×10⁻⁷ (300/Tₑ)^0.53 | Cloutier and Daniell [1979] |
| CO⁺ + e⁻ | `Mitchell` | 2.0×10⁻⁷ (300/Tₑ)^0.48 | Mitchell and Hus [1985] |

The coefficients are those of the legacy srcMars and Hot C handoff code. They have not yet been checked against the cited papers. `Mehr` and `Rosen` are the laws of the frozen O and COpDR inputs and reproduce the former compiled expressions bit for bit.

## User-defined law

Put a named block in the case, or in the species block to share it between cases, and select it by name:

```text
#begin species: O
  #begin rate_coefficient: my-fit
    coefficient_cm3_s = 1.95E-7, 7.39E-8     ! a_i
    reference_temperature_k = 300, 1200      ! Tref_i
    exponent = 0.7, 0.56                     ! b_i
    upper_temperature_k = 1200, inf          ! optional for one segment
    activation_temperature_k = 0, 0          ! c_i, optional, default 0
    reference = where the numbers come from  ! optional, printed in the log
  #end rate_coefficient
  #begin case: o2p-dr-permax2
    rate_model = my-fit
    ...
  #end case
#end species
```

The run stops before the mesh is built if:

* `rate_model` is missing, or names neither a library law of the reaction nor a block (the message lists both);
* a block reuses a library name, is defined twice, or has an unknown key;
* the lists have different lengths, a value is not a finite number, a coefficient or reference temperature is not positive, or the bounds do not increase to a last `inf`.

Every `rate_coefficient` block of the selected case is checked, including blocks it does not select. A photon or EID case rejects `rate_model`.

## Run log

Rank 0 prints the selected law after the configuration SHA-256, for example:

```text
Mars rate coefficient O2+ + e- -> O + O: Mehr (library; Mehr and Biondi [1969]): alpha = 1.95e-07*(300/Te)^0.7 cm^3/s for Te <= 1200 K (relative jump at 1200 K: +0.000119); alpha = 7.39e-08*(1200/Te)^0.56 cm^3/s for Te > 1200 K; alpha(300, 1000, 3000 K) = 1.950000e-07, 8.394977e-08, 4.423826e-08 cm^3/s
```

The relative jump shows how far a piecewise law is from continuous at each inner bound. A user block becomes part of `mars.resolved.in` and of the configuration digest.

## The former 10¹² unit defect

Before this change the laws were `#if` branches selected by `DRO2p` and `DRCOp` in `Mars.h`. Only `Mehr` (O) and `Rosen` (COpDR) were compiled in. The coefficients are similar: the three O₂⁺ laws agree within −18 % to +23 % between 300 and 3000 K. The unit handling around them was not the same:

* the `Mehr` branch computed α · (n(O₂⁺)/10⁶) · (nₑ/10⁶) · 10⁶;
* the `Hodges` and `Peverall` branches computed α · n(O₂⁺) · nₑ · 10⁶.

The densities come from M-GITM in m⁻³ ("Units are SI- Densities: #/m3" in the file header). Without the two divisions by 10⁶, the `Hodges` and `Peverall` rates were 10⁶ · 10⁶ = 10¹² times too large. The older MTGCM text files (`MTGCM_equinox_SL/O2p.h`, header "O2+ ION (CM3)") store densities in cm⁻³, and for those the `Hodges` form was right. When the source moved to M-GITM, only the active `Mehr` branch got the conversion. The commented-out CO⁺ code in `Mars.h` has the same form; the handoff's Cloutier and Mitchell branches already had the conversion. The library applies the conversion in one place, so it no longer depends on the branch.

## Tests

`srcMars/test/rate_coefficients/check_rate_coefficients.py OUTDIR` compiles the production library with the AMPS flags and checks:

* `Mehr` and `Rosen` against the removed expressions, bit for bit, over 50–20,000 K and the segment edges;
* every library law against an independent evaluation in the script, to 10⁻¹⁴ relative;
* user blocks: a restated Mehr–Biondi, an activation term, and each rejection above.
