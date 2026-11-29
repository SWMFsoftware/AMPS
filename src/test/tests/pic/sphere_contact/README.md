# CORE-PIC-SPHERE-CONTACT-001 — segment/sphere contact kernel

Stand-alone qualification of the header-only production kernel
`src/pic/pic_sphere_contact.h`, `PIC::SphereContact::FirstContact`. Every
particle mover that interacts with an internal body sphere uses it, since
Phase 1c (finding F26 of `src/pic/gyro/GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md`
§18; external review of 2026-11-29).

| Item | Value |
|---|---|
| ID / name | `CORE-PIC-SPHERE-CONTACT-001`, nine cases `PIC-SPHERE-CONTACT-*-001` |
| Purpose | The first contact of a straight particle step x_init → x_final with a sphere \|x − c\| = R is classified and located correctly. Before Phase 1c the movers tested only the end point: a chord with both end points outside was missed, and the callback received the radial projection of an inside end point |
| Production capability | `PIC::SphereContact::FirstContact`. It is called through `PIC::Mover::SphereContactPoint`, `RegisteredInternalSphereInteraction` and the `_TARGET_` branches of Boris, Markidis2010, Lapenta2017, the relativistic Boris, the guiding-centre movers and `PIC::GYROKINETIC::Mover_ECSIM_Implicit` |
| Entry point | the kernel itself (header only; no AMPS configuration, no mesh) |
| Configuration | none. `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror` |
| Inputs | segments and spheres given in the test source |
| Independent oracle | closed-form chord geometry in long double. For an x-directed line at transverse offset h from the centre (\|h\| < R), the entry abscissa is x_c − √(R² − h²) and s = (x_entry − x0)/L. The oracle does not use the kernel's quadratic |
| Units | dimensionless, except SCALE-001 (metres, lunar radius 1.7374e6 m) |
| Frame / time | Cartesian; no time dependence |
| Determinism | deterministic; no random numbers |
| Procedure | compile the test with `native/test_main.cpp`, run every case, parse the `[ID] PASS/FAIL` records (`run_test.py`) |
| Metrics and acceptance | Per case, the classification (`Entry`, `EndInside`, `None`, `Invalid`) must be exact. Contact points are checked within 64 ulp of the length scale, and \|x_c − c\| = R within 8 ulp of R. The contact parameter s is checked with a tolerance scaled by the conditioning of the root: 64 ulp when well conditioned, 6.4e4 ulp for the grazing (h = R(1 − 1e-6)) and lunar-scale cases, whose root condition numbers are about 7e2 and 1.7e3 |
| Cases | CHORD (both end points outside, entry at the closed form); GRAZING (just inside: Entry, just outside: None); ENTRY-NOT-PROJECTION (an inside end point gives the entry point, not the radial projection); OUTWARD (outward motion from the surface, or from a point rounded just inside it, is not a contact; inward from the surface is a contact at s = 0); START-INSIDE (keeps the end-point rule); NO-MOTION (zero-length step; a point at the centre is projected along +x); MISS (stops short, moves away, passes outside); SCALE (a 1 km oblique step at lunar radius); INVALID (NaN or Inf positions, R ≤ 0, infinite R) |
| Expected PASS | 9/9 |
| Expected failure modes | An end-point-only classification, which the mutant `if ((c0>=0)&&(a>0)&&(b<0))` → `if (false)` reproduces, fails CHORD, GRAZING, ENTRY-NOT-PROJECTION and SCALE (checked 2026-11-29: 4/9 FAIL). A cancelling root formula would fail the grazing and lunar-scale tolerances |
| Required data / hashes | none. The kernel's SHA-256 is recorded as a metric |
| Predecessors | none (unit level) |
| Artifacts | `sphere-contact-output.txt` (kernel path, its SHA-256 and the case transcript) |
| Status semantics | PASS / FAIL per case; a compile failure is FAIL for every requested case; a registry or case-selection mismatch is ERROR |

Production wiring is checked separately:
- `T4-BOUNDARY-BORIS-CHORD-001` in `CORE-PIC-NATIVE-001`: Boris;
- `test/srcGCOrbits` case s: the GC ECSIM mover through the registered-sphere branch.
