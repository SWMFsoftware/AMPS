# Bastille Day conditional radio and shock-density comparison

The screen asks which Wind receiver channels cover the frequencies implied
by independently specified shock and plasma scenarios. It uses no
energetic-particle observations and assigns no radio source or shock
trajectory from the Wind spectrum. Physical admission stays **SKIP**.

## Inputs and forward relation

- The [radio reduction](RADIO_IPS_MHD_EVIDENCE.md) supplies native measured
  frequencies and valid sample counts on five-minute Wind reception bins.
  Its receiver-relative PSD is for visual context. RAD1 freeze repeats,
  invalid modes and unsupported cells have already been handled by the
  pinned reducer.
- The [conditional LASCO reconstruction](../../validation/physics/BASTILLE_LASCO_RECONSTRUCTION_WORKING_PAPER.md)
  supplies eight fitted cap geometries evaluated with both WSO and MDI
  backgrounds. There are three surface snapshots per case. The
  [input manifest](bastille_radio_density_v1.json) pins all 48 tables,
  16 decks, the ephemerides, the archived HCI basis and the radio extract.
  These three instants are inherited. No new physical trajectory is fitted.
- The optional radial-piston input preserves each lower/upper contact
  interpretation, numerical resolution and density factor separately.
  Only `conditional-single-fast` rows with both positive electron
  densities, a mutually consistent compression and compression at most
  four enter the radio screen. Other rows carry status and geometry tags
  without emission densities. The compression ceiling follows the
  prescribed ideal gas with (gamma=5/3).

At each regular solved fast patch, convert archived upstream and downstream
mass densities to electron number densities with the deck's fully ionized
proton-alpha mixture. With (a=n_alpha/n_p), the conversion is
(n_e=
ho(1+2a)/(m_p+a m_alpha)). Electron mass is excluded by these decks.
The code verifies the mass jump against the recorded compression. Downstream
density already includes compression. The radio operator uses
(f=h,8980sqrt{n_e}) Hz with (n_e) in cm⁻³ and (h=1,2).
Keep upstream and compressed plasma separate for each emission mode.
For example, a compression of four makes the compressed fundamental
coincide with the upstream second harmonic. An observed band alone cannot
distinguish the emitting side, the mode and the local density.
[Type II emission and shock-source geometry](https://doi.org/10.1029/98JA02614) ·
[Plasma-frequency relation and mode interpretation](https://doi.org/10.1029/2005JA011158)

## Clock and comparison

Compute the vacuum path from each trial patch to the moving Earth proxy
in the frozen HCI frame, with the source time at the archived approximate
solar epoch. Use Wind's maximum geocentric distance during the covered
July 14 UTC day as a scalar path correction bound. This is about
430,387 km or 1.436 light seconds, before the small correction for the
motion of Earth during the bracket. The screen solves the Earth distance
and both Wind-offset bounds at reception. It does not infer the actual
Wind pointing vector, a group delay, or an exact emitting depth in the
LASCO time labels.

For each side and mode record the frequency extrema over solved-fast
patches and their vacuum arrival time envelope. Count observed receiver
centers in that frequency bracket with a populated time bin. A covered
frequency or time cell provides only instrument support. The diagnostic
is an envelope over allowed patches and has no likelihood interpretation.
It cannot connect a detected radio lane to a particular part of the cap.
The plot depicts the actual five-minute time intervals. Log-frequency
display rectangles extend halfway between channel centers and do not
specify receiver bandwidth.

Secant drift intervals keep scenario, side and mode fixed but allow the
emitting patch to vary between supported endpoints. They show how little
the broad density ranges constrain the sign of the drift. The numerical
table contains no picked or interpolation-based observed lane. Wind
reported a second 14:00–14:10 UTC burst during the gap. That receive
window is marked and excluded from the primary support calculation.
[Wind team's event note](https://pwg.gsfc.nasa.gov/istp/events/2000july14/)

## Results and limits

The archived calculation has 20,668 solved fast and 5,828 subfast patch
records. It supplies 192 case-specific frequency envelopes over three
solar epochs. The ranges below are extrema across the retained cases.

| Solar UTC | Upstream F, MHz | Upstream H, MHz | Compressed F, MHz | Compressed H, MHz |
|---|---:|---:|---:|---:|
| 10:44:52.545 | 0.453–2.311 | 0.906–4.622 | 0.634–3.203 | 1.267–6.407 |
| 11:08:58.808 | 0.248–1.038 | 0.495–2.076 | 0.357–1.462 | 0.714–2.925 |
| 11:33:43.337 | 0.166–0.640 | 0.332–1.280 | 0.252–0.916 | 0.505–1.833 |

Only 20 of 128 endpoint secants are wholly negative under patch selection
at the endpoints. All 64 intervals across the second interval include
both signs. All band families overlap the measured receivers over part of
their ranges. Such overlaps do not distinguish the emitting patch or
mode. The vacuum receive envelopes over all archived patches end at
approximately **11:42:05 UTC**. The 280 joined radial-piston rows supply
zero admissible density pairs. No model-backed frequency prediction
enters the later C3 gap or the reported second-radio-burst window.

The next scientific use needs independently defensible continuous
upstream and compressed density and a qualified radio lane with
association uncertainty. Preserve the distinction between a model whose
frequencies are within the observed passband and evidence identifying
the same physical shock.

## Reproduce from pinned inputs

The Python/NumPy unit tests also require neither radio bytes nor
Matplotlib. Plotting uses Matplotlib and the archive replay uses the
pinned receiver NPZ. Run from the AMPS root.

```sh
d=srcSEP/test/event_2000_07_14
p=test_output/srcSEP/bastille-candidate-piston/final/radio-density.csv
digest=$(sha256sum "$p" | cut -d ' ' -f1)
/usr/bin/python3 -B "$d/test_compare_radio_density.py" -v
/usr/bin/python3 -B "$d/compare_radio_density.py" \
    test_output/srcSEP/bastille-radio-forward-20261217/another-replay \
    --piston "$p" --piston-sha256 "$digest" --plot
```

The [combined receipt](../../../test_output/srcSEP/bastille-radio-forward-20261217/final-density-clock/receipt.json)
pins the actual supplied density readback. The numerical artifacts include
the [frequency brackets](../../../test_output/srcSEP/bastille-radio-forward-20261217/final-density-clock/frequency-brackets.csv)
and [drift intervals](../../../test_output/srcSEP/bastille-radio-forward-20261217/final-density-clock/endpoint-drift-brackets.csv).
[Wind/WAVES comparison figure](../../../test_output/srcSEP/bastille-radio-forward-20261217/final-density-clock/wind-shock-frequency-brackets.png)
