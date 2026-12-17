# Bastille Day C3 test of joint sheath and ejecta brightness

The two-layer brightness models leave almost as much signal unexplained as the single-layer models. The best unshifted filled-layer model leaves **94.91%** of the observed RMS in the withheld 12:46 UTC fixed-reference exposure. A deliberate +2 solar-radius displacement leaves **94.76%**. All models leave more RMS residual in the final running difference than zero excess brightness would. The inferred outer layer and inner rim therefore remain optical hypotheses. Assignment of a shock trajectory and material contact remains **SKIP**.

| Hypothesis | Fixed-reference training relative RMS | Fixed-reference 12:46 relative RMS | Running difference 12:46 relative RMS |
|---|---:|---:|---:|
| Slow thin layer | 0.899 | 0.960 | 1.075 |
| Fast thin layer | 0.904 | 0.974 | 1.040 |
| Fast broad layer | 0.854 | 0.963 | 1.042 |
| Two thin layers, original fit is outer | 0.851 | 0.960 | 1.034 |
| Two thin layers, original fit is inner | 0.878 | 0.950 | 1.059 |
| Filled layer and inner rim, original fit is outer | 0.856 | 0.959 | 1.034 |
| Filled layer and inner rim, original fit is inner | 0.882 | 0.949 | 1.061 |
| Filled layer displaced inward by 2 solar radii | 0.853 | 0.952 | 1.068 |
| Filled layer displaced outward by 2 solar radii | 0.907 | 0.948 | 1.061 |

Relative RMS is the residual RMS divided by the RMS of the actual signed brightness difference on the same valid coordinates. A value of 1 is equivalent in RMS to predicting zero excess. The final fixed-reference comparison uses 2,363 profile samples, with observed RMS (3.117\times10^{-11}) mean solar brightness. Adjacent profile samples, sectors and differences share detector data. These are descriptive errors, with no independent likelihood or test threshold. Refitting separate amplitudes per exposure still leaves 0.922–0.948 relative RMS on withheld angles at 12:46 across the unshifted models.

The figure shows a bright excess near the inner edge of the annulus. An
after-fit diagnostic on the same predictions above 7 apparent solar radii
leaves 0.909–0.948 relative RMS for the seven unshifted fixed-reference
models, against 0.907 for the outward displacement. Running-difference
errors rise to 1.108–1.225 for the seven models at those radii. This
diagnostic leaves all trained amplitudes and the comparison table intact.

The best unshifted filled-layer fit gives excess density coefficients of about (1.79\times10^{11}) and (6.44\times10^{10}) m⁻³ at 10 solar radii in the inner rim and outer layer. The thin-layer rival and the displaced controls change the required amplitudes. They normalize assumed emitting volumes along a single line of sight. These values cannot determine the compression ratio, pressure, sheath mass or downstream transport state.

[Withheld-exposure comparison](../../../../test_output/srcSEP/bastille-lasco-thomson-20261217/withheld-brightness.png) · [Machine-readable scores and density hypotheses](../../../../test_output/srcSEP/bastille-lasco-thomson-20261217/primary/thomson-receipt.json) · [Earlier full-annulus analysis](LASCO_FULL_CIRCLE.md)

## Model and observations

The scene uses the archived C35/45 fixed cap axis and width. At the two fitted C3 epochs each single-layer alternative uses the historical optical apex. The slow trial uses 19.125 and 23.775 solar radii at the two follow-ups. The fast trial uses 23.7125 and 30.4875 solar radii. These values are shared with the conditional flow sizing case. Each paired case assigns the original fit to the same inner or outer layer at both fitted C3 epochs. The unmeasured partner there uses the slow-to-fast apex ratio of the first follow-up. This deliberate sensitivity asks whether the alternative assignment is distinguishable from brightness alone.

Each thin layer has 5% fractional apex thickness. The broad single layer uses 25%. A filled outer layer includes the range from the inner to the outer apex in the cap's self-similar coordinate. Its inner thin layer lies beneath it. The control shifts both cap apex boundaries together without changing layer widths. The density perturbation in a layer has a constant nonnegative amplitude times (r^{-2}). This is an emissivity hypothesis. It does not prescribe a flow or impose a jump condition. The model takes an instantaneous snapshot on the existing Sun-centre light-time convention. Layer depths and the prior frame's emitted geometry remain assumptions.

For each native ray, integrate the prescribed electron excess times the Thomson differential cross section over the full finite solar illumination disk and the line of sight. Use (3\sigma_T(1+\cos^2\chi)/(16\pi)) for unpolarized incident radiation. First integrate over azimuth about the local radius. Integrate the remaining incident polar angle with a linear limb-darkening coefficient of 0.6, an assumed optical value. The measured band-specific coefficient is not established here. Normalize by disk-mean radiance. Integrate only the exact ray segments inside the two nested leading radial surfaces and angular cone. This yields dimensionless mean solar brightness. The enclosing integration sphere is Sun-centred so that the radial layer can extend sunward of the generating sphere at a grazing angle. [Howard and DeForest, 2012, Eq. 1](https://www2.boulder.swri.edu/~deforest/ewExternalFiles/The%20Astrophysical%20Journal%202012%20Howard.pdf#page=2) · [Total-brightness forward simulations](https://doi.org/10.1007/s11207-020-01626-y)

Sample calibrated Level 1 detector radiance and model brightness at the same four-pixel bilinear apertures with the native pointing, roll, plate scale and masks. The coarser development grid uses 36 position angles, nine rays per sector and five native radial samples between tabulated radii. Use paired means so that applying the linear fit after detector averaging is exact. This differs from the median edge statistic used to nominate the optical candidates. Require the previous 80% joint support. Keep the resulting masks unchanged in the fits. Use the fixed 09:41 reference and report consecutive-pair predictions independently.

Fit one nonnegative density amplitude per active layer shared over the first three scenes. Withhold the complete last scene from amplitude fitting. Its geometry is already in the earlier rim screen. Withhold PA blocks 60°–80°, 150°–170°, 240°–260° and 330°–350° from amplitude fitting in the other scenes. Running differences use the difference of the two predicted brightness scenes given that shared fit. The four quiet exposures give a background variation control. A descriptive fit to 09:41 minus 08:41 using the same candidate footprint also leaves 95.6–97.1% RMS on the withheld angles. Quiet data are genuine pre-event detector observations. The hypothetical emission templates for that control use the 12:17 footprint and do not identify quiescent structures.

Repeat the filled-layer integration with 24 instead of 12 line-of-sight quadrature points per segment. The RMS change in predicted brightness is below (10^{-25}) mean solar brightness. Remaining uncertainties include orientation/depth, electron distribution, different possible rim identities, background solar changes, time variability of the assumed density amplitude, and the differences between two-dimensional projection and a material surface. This is a bounded screen of one cap family. It cannot exclude a joint model with separately supported density, deformation and geometry from another data source.

## Replay and evidence

Inputs are pinned in the [design](coronal_lasco_thomson_v1.json) and [full-circle receipt](../../../../test_output/srcSEP/bastille-lasco-full-circle-20261217/primary/full-circle.json). The source base is `66433137b57328619a24c44728076248d7e29284` with local additions. No particle data are used. Run from the AMPS root with Python 3.8, NumPy, SciPy and matplotlib.

```sh
p=srcSEP/test/event_2000_07_14
optics=test_output/srcSEP/bastille-lasco-full-circle-20261217
fits=test_output/srcSEP/bastille-lasco-c23.b1B7QwSk/fits.json
soho=test_output/srcSEP/bastille-abcd-first-20261217/soho-horizons-geometric.txt
out=test_output/srcSEP/bastille-lasco-thomson-20261217
/usr/bin/python3 -B "$p/test_lasco_thomson_fit.py" -v
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B "$p/lasco_thomson_fit.py" \
  --packet "$optics/packet" --fits "$fits" --soho "$soho" \
  --full-circle "$optics/primary/full-circle.json" "$out/another-reduction"
/usr/bin/python3 -B "$p/plot_lasco_thomson_fit.py" "$out/another-reduction" \
  "$out/another-withheld-brightness.png"
```

The verification checks recover the analytic finite uniform-disk Thomson moments, two independent analytic radial shell columns including near the cap rim, strict exclusion of a ray missing the layer, and nonnegative density fitting that leaves held-out rows untouched.
