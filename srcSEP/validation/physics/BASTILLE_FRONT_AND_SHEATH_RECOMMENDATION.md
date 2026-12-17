# Recovering the Bastille Day shock and its downstream plasma

17 December 2026 · Recommendation for the first continuous experiment (G1) · **Physical run on hold**

**Reconstruct two surfaces together.** Track the outer compression and the leading edge of the ejecta over the full usable LASCO C3 image. Test whether a plasma model driven by the inner surface can account for the outer surface and the mass between them. The two teams can start from the existing images and the existing AMPS sheath interfaces in parallel. Keep GOES, ACE particle channels and all model–particle residuals out of these choices.

This matters because 78% of the archived intermediate-grid peak above 10 MeV came from particles already downstream beyond the accelerator layer at the end of the fit. Replacing their carrier plasma at that instant would change the experiment. See the [original diagnostic and release conditions](BASTILLE_ABCD_IMPLEMENTATION_PROPOSAL_v1.md) and [current implementation](BASTILLE_ABCD_DEVELOPMENT.md#second-development-batch).

## 1. Where to look for the continued shock

The last fit is at 11:42:06.228 UTC reception on 14 July, approximately 11:33:43.337 solar UTC. The [west-sector screen](../../test/event_2000_07_14/LASCO_RIM_SCREEN.md) leaves multiple possible edges through 14:25. Every 15:19 candidate is sunward of the previous admissible range. Only four of eight original solutions reproduce a qualifying triplet at the anchor. C35/45 does, G4/45 does not. Recheck the original identification as part of the continuation.

### New visibility calculation

I projected the eight original caps for two hypothetical constant apex speeds per cap, the last fitted interval average and the terminal derivative of the fitted monotone cubic. Both are geometric probes only. For every image, count a case once if three adjacent 10° directions put the leading tangent inside the sampled 4.50–25.99 apparent solar radii. The western test uses the three original triplet centres. The expanded test uses all 36 centres. This is a necessary geometric condition. Masks, sensitivity, foreground structure and brightness can further reduce coverage.

| C3 reception UTC | Western triplets, either speed | All angles, last interval average | All angles, terminal derivative |
|---|---:|---:|---:|
| 12:17 and 12:46, each | 8/8 | 8/8 | 8/8 |
| 14:25, 15:19 and 15:58, each | 0/8 | 7/8 | 7/8 |
| 17:03 | 0/8 | 5/8 | 5/8 |
| 17:43 | 0/8 | 4/8 | 5/8 |

For example, the C35/45 final fitted interval averages 2,022 km/s in apex motion. At 14:25 the largest sampled apex still permitting a western triplet corresponds to only 1,207 km/s averaged since the join. Even the outermost accepted western brightness candidate corresponds to about 1,120 km/s. Substantial deceleration is one possibility. A different feature entering the western selection is another. The count above establishes where a search is worthwhile. It neither identifies the shock nor excludes deceleration. The eight alternatives share images and carry no probability weights.

### Proposed work for B.2

1. **Start with the same images.** Freeze the full-circle 10° grid, native masks, paired running and quiet-reference differences, two stencil widths, and missing-data rule before examining new sectors. Build radius-versus-time strips and overlay candidate tracks on each original frame. Include the original fit interval. Use the 12:17 and 12:46 images to follow the feature from west to flank *within the same exposure* before the 99-minute gap. Retain the western failure as a control.
2. **Distinguish the features.** Map a faint outer compression, a bright inner ejecta rim, and ambiguous or absent features separately. Have a second analyst or independent edge method trace without projected tracks. Compare across epochs and position angles, including streamer motion. Project a candidate density distribution through the Thomson brightness kernel and the same image reductions. A double rim is a useful hypothesis for testing, and a measured brightness separation alone cannot locate a material contact. See [coronagraphic shock morphology](https://arxiv.org/pdf/0908.1996#page=4).
3. **Test predictions.** Use the archived eight shapes first. Fit complete sectors and withhold adjacent angular blocks and a complete exposure where the fit remains identifiable. Record correlated uncertainties, detection limits, residuals, competing identities and intervals outside coverage. A wider search increases accidental matches. Apply it also to quiet pairs and radially displaced tracks. The original local 95th percentile is an artifact screen, with no global significance attached. Require continuity of apex position and normal speed at the join, test intermediate speeds and verify fast-mode status on the actual line for both WSO and MDI. Keep geometries with unresolved depth distinct. If the anchor changes, rebuild the common prefix.
4. **Handle gaps explicitly.** Use calibrated Wind/WAVES spectra and independent density envelopes to test the predicted drift for fundamental and harmonic emission on candidate patches. The [NASA event catalogue](https://cdaw.gsfc.nasa.gov/CME_list/radio/waves_type2.html) spans 14 July 10:30 to 15 July 14:30. The [WAVES team's event report](https://pwg.gsfc.nasa.gov/istp/events/2000july14/) describes diffuse emission, a sun-sensor problem and a second burst at 14:00–14:10 on 14 July. Separate that burst. A catalogue interval cannot supply missing shock positions. Check [interplanetary scintillation coverage](https://doi.org/10.1029/2002JA009574) only where the sight lines and times overlap. If association fails, stop the supported history at the last defensible interval.

**Deliverable.** A time-indexed family of front and candidate contact surfaces with common clocks, uncertainties, predicted brightness, support masks, and explicit reasons for every gap. Record whether alternative fits change which tube is shocked. A continuous fit to the wrong feature fails this purpose.

## 2. How to support the downstream volume

**Start a reduced calculation now and seek an independent volume in parallel.** The [AMPS material parcel](../../util/sep_material_sheath.h) checks the local jump and evolves a parcel for externally supplied deformation. It needs a flow field and a contact to turn that local state into a volume. Use the [AMPS piston calculation](../../../src/models/sep_corona_swcme/README.md#selected-production-replacement-per-ray-lagrangian-piston) as a separate consistency test driven by candidate ejecta motion. It predicts its own shock. Compare that prediction with the outer rim. Combining its plasma with a different imposed shock would break the mass and work accounting. Its radial approximation and outstanding refinement issues limit it to development use.

1. **Recover the existing inventory.** Start at or before the first stored particle births. Supply the initial swept plasma and its uncertainty if shock formation precedes the images. Carry each material flux label through the join, including labels temporarily disconnected from Earth. Intersect the reconstructed contact and shock with that curved line. Distinguish normal separation, projected separation and field-line arclength.
2. **Check the mass that fits.** For an ideal, frozen-in, narrow tube with a single transverse shock cut and magnetic flux magnitude $\Phi$, use the upstream density $\rho_1$ and positive relative normal inflow $w_1=V_{\rm sh,n}-\mathbf u_1\cdot\hat n$. The swept mass per flux and the independently reconstructed inventory are

   $$
   \frac{d(M_{\rm swept}/\Phi)}{dt}
      = \frac{\rho_1 w_1}{|\mathbf B_1\cdot\hat n|},\qquad
   \frac{M_{\rm volume}}{\Phi}
      = \int_{\rm contact}^{\rm shock}\frac{\rho}{|\mathbf B|}\,d\ell .
   $$

   The first relation follows from the shock footprint $\Phi/|B_{1n}|$, the second from the tube cross section $\Phi/|B|$. Compare integrated input plus initial mass minus signed losses with the volume inventory, in kg/Wb. Use positive path length. Account for any moving cut explicitly. Refuse grazing intersections, unresolved topology and missing initial mass. A mismatch diagnoses the geometry, history or transport assumptions. Agreement alone cannot recover the pressure or velocity profile.
3. **Make one coherent flow.** Initialize newly swept material with the regular fast magnetohydrodynamic jump. Advance shared parcel faces using one velocity field consistent with the shock and contact. Derive volume change, magnetic deformation and smooth divergence from that map. Verify ordered non-overlapping volumes, positive Jacobians, mass, flux, entropy in smooth adiabatic regions, momentum and energy residuals, and contact normal velocity. Compare the implied standoff and column density with independent image constraints. Specify downstream scattering separately with validity bounds. Do not use the jump everywhere, stretch parcels to fill an arbitrary gap, or discard stored particles when a boundary moves.
4. **Check independent support.** Seek the time-dependent parent MHD fields behind the [Bastille eruption simulation](https://arxiv.org/abs/1801.05903) and [Young et al. archive](https://zenodo.org/records/4321563). Request grid geometry, epoch mapping, units, vector basis, density, velocity, pressure, magnetic field, boundary and energy closure, and sufficient cadence to resolve the passage. The local stream extracts lack pressure and complete surface coverage. Validate timing and orientation independently before any use. Reserve [ACE and NEAR sheath thicknesses](https://doi.org/10.1029/2001GL013293) and [Wind S2 to MC2 timing](https://lweb.cfa.harvard.edu/~jkasper/publications/Kasper-2001-SolPhys-Bastille.pdf#page=4) for later checks at the corresponding spacecraft. Scaling those measurements inward cannot determine the early contact.

**Deliverable.** A supported tube history with field, flow, pressure, density, divergence, scattering, moving volumes and signed boundary fluxes. If distinct physically plausible profiles fit the same imaging constraints, carry their spread through the controls. Where pressure, deformation or magnetic support is missing, keep the corresponding history conditional.

## 3. First decision and run sequence

- Compare both reconstructions first through the 12:46:27.193 reception frame, approximately 12:38:04.302 solar UTC. That gives about **64 minutes past the join** before the long gap. Require support throughout the prefix and overlap. If successful, use this as a short integration check. The full G1 question still needs support through 18:00 UTC.
- While the evidence is assembled, exercise the common checkpoint and the three active paths on a manufactured tube. At the join preserve particle inventory, exposure, random state, field labels and energy ledger. Compare passive R0, continued shock with existing protons R1, and continued shock plus new seeds R2. Require identical pre-branch digests and reproduction of R2 by adding its separately evolved cohorts under the same prescribed transport. The first contrast includes changed plasma and scattering. Only the second isolates fresh seeds.
- Apply [the existing release criteria](BASTILLE_ABCD_IMPLEMENTATION_PROPOSAL_v1.md#15-acceptance-criteria-and-uncertainty). Run both end conditions from initialization at quarter, half and full supported depth. Require full absorbing versus full outflow and half versus full outflow within ±1% per deciding quantity under the specified interval rules. Keep shorter controls diagnostic. Bound missed finite-time returns separately. Missing support gives **SKIP**. A measured boundary miss gives **FAIL / closure-limited** for the affected result. Retain the G1 checkpoint, transport, observer and energy requirements.

The first decision is whether the images and mass budget support the same pair of surfaces for the short interval. If they do not, direct further effort to an independently timed MHD reconstruction. Do not lengthen a physical run through a gap or choose a geometry from its particle agreement.

## Reproducing the visibility check

Source base 66433137b57328619a24c44728076248d7e29284 with the local B.2 additions. Use the [pinned optical packet and fit](../../test/event_2000_07_14/LASCO_RIM_SCREEN.md#replay) from the AMPS root. The [screen receipt](../../../test_output/srcSEP/bastille-abcd-b2-20261217/final/rim-screen.json) has SHA-256 399b8ed9681e1fb4e7687297d8394d8b9fb45e0f61dfac54b139c498c08d07bd. The command prints pairs of western and full-circle counts, first for the final secant and then for the endpoint derivative. The time argument uses the fit's solar clock throughout. The angular extension tests the analytic projection outside the previous fitting sectors without searching for new image edges.

~~~sh
/usr/bin/python3 -B - <<'PY'
from pathlib import Path
import json, sys
import numpy as np
from scipy.interpolate import PchipInterpolator
sys.path.insert(0, "srcSEP/test/event_2000_07_14")
import lasco_rim_screen as r
root = Path("test_output/srcSEP")
p = root / "bastille-abcd-b2-20261217"
f = root / "bastille-lasco-c23.b1B7QwSk/fits.json"
s = json.loads((p/"final/rim-screen.json").read_text())
assert r.digest(f) == s["inputs"]["prefix_fit_sha256"]
assert r.digest(Path(r.__file__)) == s["script_sha256"]
fit = json.loads(f.read_text())
t = np.array(fit["source_elapsed_s"])
catalog = r.catalog_times(p/r.CATALOG)
grid = np.arange(*r.ANNULUS_RSUN, s["radial_sample_Rsun"])
pa = np.arange(0., 360., 10.)
for e in s["epochs"][1:]:
    name = e["product"]
    r.verify_asset(p/name, s["inputs"]["files"][name])
    h, _ = r.read_image(p/name, catalog[name])
    counts = np.zeros((2, 2), int)
    for case in fit["fits"]:
        a = np.array(case["apex_rsun"])
        rates = np.array([np.diff(a)[-1]/np.diff(t)[-1],
                          PchipInterpolator(t, a)(t[-1], nu=1)])
        apex = a[-1] + (e["solar_elapsed_s"] - t[-1])*rates
        z, _ = r.project_cap(apex, case["direction_hci"], case["width_deg"],
                             pa, np.array(e["soho_position_hci_m"]), float(h["RSUN"]))
        ok = (z >= grid[0]) & (z <= grid[-1])
        triplet = ok & np.roll(ok, 1, axis=1) & np.roll(ok, -1, axis=1)
        counts[:, 0] += triplet[:, [25, 27, 29]].any(axis=1)
        counts[:, 1] += triplet.any(axis=1)
        if name == "35055401.fts" and case["case"] == "catalog-t35-w45":
            # Reproduce the separate 14:25 example on the original apex grid.
            step = r.GRID_STEP_RSUN
            radii = np.arange(np.floor(a[-1]/step)+1, 80/step+1)*step
            zw, _ = r.project_cap(radii, case["direction_hci"], case["width_deg"],
                                  r.PAS, np.array(e["soho_position_hci_m"]), float(h["RSUN"]))
            w = (zw >= grid[0]) & (zw <= grid[-1])
            seen = (w[:, :-2:2] & w[:, 1::2] & w[:, 2::2]).any(axis=1)
            assert seen.any() and not seen[-1]
            row = next(x for x in e["conditional_fits"] if x["case"] == case["case"])
            outer = max(x["apex_Rsun"][1] for x in row["candidate_intervals"])
            scale = r.RSUN_M/1000/(e["solar_elapsed_s"] - t[-1])
            print("C35/45 km/s", round(rates[0]*r.RSUN_M/1000),
                  round((radii[seen][-1]-a[-1])*scale), round((outer-a[-1])*scale))
    print(e["reception_utc"], counts.tolist())
PY
~~~
