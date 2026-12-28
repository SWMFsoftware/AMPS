# Phase 6 · Ion population control with a trajectory-absorbing Moon

This is the absorbing-sphere engineering part of PC5. It compares two
ways of running the same bounded plasma problem and two locations where
AMPS may reduce the ion inventory. It measures field response, particle
loss and sampling sensitivity. It leaves the ordinary defaults intact.
The tests exercise `srcMoonPlasma`, with no external observational inputs.
They do not establish statistical equivalence or lunar validation.

## Inputs and predecessors

Start with the [Table deck](../../input/test/moon-plasma-nightly.in),
the [Phase 4 independent baseline](phase4.md), the
[body-free comparison](phase5.md) and their scored records. Retain the
numerically eligible charge-diagonal ion policy. The earlier fast merge
did not meet the charge budget. Mixing its results into these cohorts
would change the method under test.

All positions and velocities use the Moon-centred frame. The reduced
problem has a 13,584 km cube, a fixed central patch of width 6,792 km,
coarse spacing 849 km, fine spacing 424.5 km, radius 1,737.4 km, relative
permittivity one and a 0.1 s time step. The wind is −300 km/s along
x and the magnetic field is 1.5 nT along y. The reduced light speed is
3,000 km/s and the ion to electron mass ratio is 16. Both inlet
temperatures are 60,000 K in warm runs and zero in cold controls. Both
solvers use comoving current, characteristic outer fields and six
reservoir faces. Gauss particle relocation and field feedback from the
retained surface charge are disabled. The sphere absorbs at first
contact. No endpoint absorption, reflection or electron merging enters
this comparison.

At launch each physical fine sampling tile gets eight paired candidate
sites. Remove the sites in the solid. Material outside the Moon,
including the nominal wake, therefore starts populated. Keep the same
launch and incoming draws for both sides of each comparison. The
controller uses its own keyed draws. Never interpret these 60 s histories
as evidence of steady throughflow without a launch-weight ancestry test.

## Four streams and their checks

| Stream | Production path and independent evidence |
|---|---|
| A · eligibility | [The owner transaction](../../src/pic/particle_population/README.md#phase-6--trajectory-absorber) follows contact, injection and exchange. Verify the full coarse mask, fine veto, contact masters, protected arrivals and the next response on both methods. |
| B · collection | [Reconcile physical hits and represented collection](phase6_surface.md) against the live particle buffer, reservoir faces, charge store, spectra and binned fluence. A merged marker contributes its actual statistical weight at a later hit. |
| C · linked comparison | [Join the cases](phase5_gate.py), check [direct charge edits](phase6_charge.py) and [redeposition](response.md), then compute the [paired physical histories](phase5_metrics.py). |
| D · sensitivity | [Compare complete three-component fields and current](phase6_sensitivity.md) at matching leaves, against an ordinary repeat and an arithmetic floor. Retain the signed time series and the pointwise peaks. Plant separately labelled perturbations in the offline analysis. |

The [input manual](../../src/pic/ecsim/SETTINGS.md#8-absorbing-sphere-experiment)
defines the three `sphere-` modes. In a continuous experiment the controller
attempts groups of 16 ions with 15 survivors, up to three keyed groupings,
maximum weight ratio four and level target 27. A cell needs more than 40
eligible ions. The downstream mask contains 512 coarse cells. The wider
mask contains 1,632 and includes the downstream cells. Trajectory
contacts are booked first. New inflowing markers count toward the live
inventory immediately but cannot participate in that push's edit.

Before normalizing a tuple's constraint rows, require the weighted
peculiar kinetic energy to exceed $2^{-52}$ times its raw kinetic
energy in the simulation frame. This test protects a cold drifting
beam from resampling driven by tiny velocity differences amplified by
row normalization. It has no absolute speed or temperature threshold.
Rejection leaves all sixteen particles unchanged. The local test
checks both sides of the cutoff, unit scaling, an unresolved drifting
beam and a resolved low-speed distribution near rest.

## Numerical checks and decision sequence

1. Run both solvers on four MPI ranks with one thread per rank. Require
   the ordinary and instrumented OFF histories to match in the physical
   files, solver records, collection ledger and all launch and inlet
   hashes. Require the same first solve and external random draws in
   each active pair. Verify the [admission controls](phase5_wind_guard.py)
   and [planted surface faults](phase6_surface_faults.py).
2. Use seed 8054 for 2 and 50 pushes, separately cold and warm. A
   zero-removal arm must reproduce OFF. Do not assume the initially
   cold plasma will never trigger the controller. Test 150 pushes with
   warm seeds 8301–8304. Run the downstream tests before the wider mask.
3. Check each physical count exactly. Require represented balance within
   `2e-13` on the nonnegative gross scale, spectral closure within
   `1e-12`, a scaled true residual at most `1e-10`, normalized work
   and independent redeposition errors at most `2e-11`. For the charge
   test use the per-leaf and per-channel rule below. A run that did
   not exercise a live edit cannot establish its numerical safety.
4. On each mask compute one minus the ratio of sums of active to OFF
   ion counts over pushes 76–150. Include temporary arrivals. Average
   these four ratios equally. Require at least 5% reduction for the
   longer series. Report the fraction of triggered sweeps removing
   nothing. Also compute the reduction of all live markers in the
   box, including electrons. A smaller inventory by itself says
   nothing about allocated memory or launch-to-exit speed.
5. Follow both eligible masks and the common OFF reference for 600
   pushes. Check agreement with the first 150 pushes before ranking
   by total inventory reduction. Use the 20 successive saved plasma
   samples at 41–60 s, and represented electron and proton rates over
   (40,60] s. Divide each species' incoming weight at the surface by
   the elapsed time. Verify the sum against the individual pushes.
   Report changes relative to the frozen Phase 4 scales for inflow
   magnetic RMS, upstream ion speed, wake ion density, wake electron
   temperature and both collection rates. A missing wake temperature
   remains missing. Four exploratory pairs cannot support a release.
6. Separately, for warm seeds 8501–8508, compare one active downstream
   sweep, the same-seed instrumented OFF history and a fresh ordinary
   launch. Require an edit on push 1, a response at push 2 and no later
   edits. Measure signed, spatial RMS and peak differences over all
   sampled times. A large paired difference after a single perturbation
   can coexist with a small change of a regional mean. The offline
   sensitivity controls do not establish a propagation mechanism, a
   linked zero-net-charge displacement response or tagged ion return.

## Charge references on an absorbing mesh

Let the direct edit on electric master $i$ at push $t$ be
$\delta Q_{it}=eW_0\sum_p\Delta w_{pt}S_{pi}$. Here $W_0$ converts
solver weights to represented particles and $S_{pi}$ is the constrained
shape. For every leaf $K$ and its master set $I_K$ require

$$
\max_{i\in I_K,\,s\le j\le N}
\left|\sum_{t=s}^{j}\delta Q_{it}\right|
\;\le\;0.10\;
\max_{i\in I_K,\,s\le j\le N}
\left|\sum_{t=s}^{j}D^0_{it}\right|.
$$

Use the independently replayed unedited laboratory-current continuity
defect $D^0$, including inlet, outer loss and trajectory contacts. Evaluate
the ion and signed channels separately. The electron edit vanishes.
Use both $s=1$ and $s=401$ in a long run. A short matched OFF prefix
lower-bounds the right-hand maximum. Cold and warm trajectories require
different references. A cold pair can have an almost vanishing signed
defect at launch. Use the entire 50-push cold reference for that screen.

Check every leaf, including solid cells with exactly zero reference.
The direct edit is identically zero if no possible edited leaf shares
any master with it. Recover the complete support from the OFF corner
traces, including constrained hanging corners. The resulting possible
edit footprints are 768 and 2,328 leaves respectively. They include
unedited neighbors. The quick certificate sums per-push worst absolute
corner changes times the maximum eight incident coarse leaves. If
necessary, a complete paired OFF tape permits a sharper signed interval
sum at each master before measuring each prefix on each leaf. A loose
upper bound alone cannot establish a measured violation.

When a signed interval overlaps the limit on the two-push cold screen,
[replay its OFF defect exactly](phase6_exact.py) on all incident
masters using the binary inputs as dyadic rationals. Require the result
to lie inside the original enclosure before using it. Keep both bounds
on the edit. A definite excess is FAIL and remaining overlap without
any definite excess is SKIPPED. Neither condition is a pass.

The late recorder retains the physical store at state 400 and assigns
fresh tape identities there. Record only the following impacts. Check
the rebased observer at states 2 and 3 against both an ordinary launch
and a complete tape. The [independent tap check](phase6_late_contacts.sh)
reconstructs the three linear shape factors from the contact coordinates,
checks signed partition of unity per incident marker, and reconciles
all stored centre charges before and after the push.

## Reproduce

Use a separate configured AMPS checkout with SHARE, Open MPI, C++17,
Python 3.8 or newer and NumPy. The build target configures the active
application. Use a new output directory under an existing parent. The
runner uses up to four simultaneous four-rank jobs, one hardware thread
per physical core. Supply the checked Phase 4 statistics JSON.

```bash
make test_moon-plasma-native_compile TESTCOMPILEJOBS=5
t=test/particle_population
out="$PWD/test_output/gc_pic/pc6-$(date -u +%Y%m%dT%H%M%SZ)"
bash "$t/run_phase6.sh" "$PWD/amps" "$pc4/statistics.json" "$out" impulse
```

Use `short` to stop after the 150-push comparisons or `explore` to stop
after the continuous study. The full `impulse` request also runs the
separate single-sweep comparison. Inspect `checks/short-summary.json`,
`long/summary.json`, `long/exploration.json`, `long/sensitivity.json`
and `long/results.json`. Keep the individual manifests, exact launch
commands, file hashes, compiler record, logs and case directories.

PASS means that the named numerical check or data reduction completed
and met its criterion. FAIL means an evaluated criterion was missed.
ERROR indicates a broken build, invalid configuration or damaged receipt.
SKIPPED denotes unavailable evidence, an unresolved bound or an untested
claim. Fresh paired noise estimation, independent confirmation and larger
mesh performance tests remain separate phases.
