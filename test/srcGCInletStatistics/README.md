# GCV-18 static inlet statistical reference

`reference.py` implements the independent GCV-18 (a) and (a′) references in [Phase 2 design §9.6](../../src/pic/gyro/PHASE2_DESIGN.md#96-test-card-gcv-18-roadmap-label--injection-moments-flux-and-first-step-consistency). `calibrate.py` plans and exercises the class-A, B and C rules. `score.py` accepts separately captured production records. These tools require Python 3 with NumPy and SciPy and run without an AMPS build. The two JSON inputs are declared development fixtures. All generated reports carry `status: development`.

## Physical and statistical contract

Use one rank, an initially empty 16 × 8 × 8 box, inlet −x, deleting other faces, no bodies, and static matching E and B. The local electric field is along y. The magnetic field has constant $B_x>0$ and one row of raw $B_z$ centre values. The reference rebuilds the quadratic B-spline and the physical-boundary fold in one dimension. The x and z weights sum to one for these fields. The reference compares the field and slope with the closed forms on both wall strips. Use the --centre-record option to compare independently captured production centre values and gathers.

For this geometry $\nabla\times b=(b_x\,\partial_y B_z/|B|)b$, so $B^*=B^*_\parallel b$. At fixed $y,v_\parallel,\mu$,

$$
 V_x=b_x v_\parallel+b_z(E_y-\mu\,\partial_y|B|/q)/B^*_\parallel,\qquad
 V_z=b_z v_\parallel-b_x(E_y-\mu\,\partial_y|B|/q)/B^*_\parallel .
$$

$V_y$ and $\dot v_\parallel$ are zero. Thus the predictor and transport geometry is straight in (a) and (a′). The reference evaluates $B^*_{\parallel,\rm here}/B^*_{\parallel,\rm entry}$ on these characteristics. A separate deterministic (a″) development probe integrates a map with nonzero $E_z$, compares the density multiplier with a refined flow determinant, and detects both omission and inversion.

The reservoir number density is the full upstream density with respect to $dv_\parallel\,d\mu$. Restrict the Gaussian–exponential product to the declared window and multiply by $[V_x]_+$ for absolute crossing intensity. The rate retains the omitted probability mass. A crossing's entry time belongs to its half-open step $[t_i,t_{i+1})$. At a resident time $t$, a positive x-speed contributes over the ages between $x_0/V_x$ and $\min(t,x_1/V_x)$. At age $a$, the fraction of transmitting z entry coordinates is $[1-|V_z|a/L_z]_+$. Integrate this factor over the age range and weight by the crossing intensity once. Divide by slab volume to report density and pressure. The pooled parallel pressure is $m w[\sum v_\parallel^2-(\sum v_\parallel)^2/N]/(N_s V_{\rm slab})$, and the perpendicular pressure is $w\sum\mu |B|/(N_s V_{\rm slab})$. A plane crossing is counted within its own half-open time window, including one on a pre-step that subsequently exits before first deposit.

The engine uses independent Gauss rules in face y, parallel velocity and normalized magnetic moment. It splits at y cell edges, conditional velocity edges and branch changes of the clipping and flight functions. The numerical error recorded for each observable is the maximum change from the two preceding refinement orders. The reported sigma uncertainty is handled analogously. A formal claim that the class-A and B tests meet exact error bounds still requires a justified integration enclosure. The separately reported bound on the omitted admissible tail is analytic. It uses Gaussian tail moments, exponential tail moments, the D32 speed bound, and a full-face, full-time upper bound on each bin's possible contribution. Particles outside D32 are reported separately and never used to estimate a GC flux.

For Poisson crossing counts, additive expectations and covariances are the intensity integrals of the contribution and its raw outer product. Class A uses the raw per-marker bound in the compound-Poisson Bernstein cutoff. Class B uses two-sided equal Poisson tails, with the development numerical error treated as a rate interval. Class C uses exact marked-Poisson reference ensembles from Poisson thinning, independent of the quadrature and the production sampler. It scores the maximum standardized deviation across both cases. Ratio scales come from the covariance and first derivative at the population moment. Empty observed ratio bins are set to zero and reproduced in the reference ensembles. Uniform-case E×B is constant and checked deterministically. Calibration and confirmation have distinct declared random streams. M comes from exact binomial calculations, followed by an exact one-sided Clopper–Pearson confidence limit in the confirmation run. The input `--full-calibration-size` runs the planned number of independent ensembles, which can be expensive. Every report retains the formal sample-size plan even when the development sample is requested.

## Run the development checks

From the repository root, choose a new output directory under `test_output/gc_pic/GCV-18/`.

```sh
mkdir -p test_output/gc_pic/GCV-18
out=$(mktemp -d test_output/gc_pic/GCV-18/statistics.XXXXXX)
app=test/srcGCInletStatistics
export OPENBLAS_NUM_THREADS=1
/usr/bin/python3 "$app/reference.py" "$app/candidate.json" --output "$out/references.json"
/usr/bin/python3 "$app/calibrate.py" "$app/candidate.json" "$out/references.json" --plan-only --output "$out/plan.json"
/usr/bin/python3 "$app/calibrate.py" "$app/candidate.json" "$out/references.json" --output "$out/calibration.json"
/usr/bin/python3 "$app/reference.py" "$app/candidate-ordering.json" --geometry-only --output "$out/ordered-geometry.json"
```

The calibration exercises seven explicit alternatives. It redraws $\mu$ independently conditional on y while keeping the correct marginal flux and parallel draw, uses $|v_\parallel|$ for crossing weight, uses $B_0$ in the exponential moment law, uses the reservoir perpendicular bulk drift in place of E×B, drops the torsion denominator from the drift, suppresses z exits, and extends a finite D32 parallel support by 10%. A finite run can have arbitrarily little power against an arbitrarily small support overrun. The production path must enforce the window deterministically and cover the inclusive boundary and the first excluded values with targeted controls. The finite +10% alternative is one power measurement.

The candidate.json input reproduces the plan's illustrative thermal-scale mesh and exercises the reference algebra. It gives $\rho_{\perp,\max}/h=8$ for its declared moment cap and fails the D3 ordering recommendation. The candidate-ordering.json input explicitly sets $h=24\rho_t$, $E_y/(B_0 v_t)=0.025$, $c_{\rm sim}=1$, and uses a code thermal speed of 0.01. Its bounds are $\rho_{\perp,\max}/h\le 1/3$, $\epsilon_g\le 0.04182$, and $E_\perp/(c_{\rm sim}|B|)\le 2.5\times10^{-4}$. Curvature and the parallel electric field vanish. The field planner recalculates $L$ for the declared 0.33 whole-interior magnetic drift ratio. At fixed $E_y$, increasing $h$ indefinitely would make the ratio unattainable because its supremum at $y=7h$ is $3T_\perp/(7h |q|E_y)$. The ordered input also received an independent power pilot. Verify its reduced light speed and event recording in AMPS and declare the corresponding unit-scaled input if the campaign includes SI.

## Linked data contract

The producer should provide two independent files before freeze. First, `centres.json` keys `a` and `a-prime` each have `case`, `units`, `B_centres` (eight raw `[Bx,By,Bz]` entries from successive y centres) and `folded_gather_y_bz_dybz` (`[y,Bz,d_y Bz]` at y/h = 0, 0.25, 0.5, 0.75, 1, 4, 7, 7.25, 7.5, 7.75, 8). Use code units and positions relative to the box origin. Pass `--centre-record centres.json` to `reference.py`. An error in that check is a fixture integrity error before any statistical scoring.

Second, `observed.json` carries `input_sha256`, `centre_record_sha256` when the reference uses captured fields, and `a` and `a-prime` objects. Each case has `units` and `seeds`, a list of run objects covering the declared seed count. Each run object contains:

| Key | Data |
|---|---|
| `seed` | Actual production random seed, unique within the case |
| `attempts` | `[id,face_y,face_z,entry_time,v_parallel,mu,represented_weight]` per crossing, including immediate exits |
| `accepted`, `immediate_exits`, `first_deposit` | Unique IDs from their respective event records |
| `later_exits`, `final_residents` | Unique IDs that close the accepted ledger |
| `snapshots` | String step keys from the input with one `[id,x,y,z,v_parallel,mu,abs_B,v_E_x,v_E_z,w]` per live marker |
| `plane_crossings` | `[id,time]` at each tagged x-plane crossing measured on the actual travelled segment |

With static E and this B geometry there are no physical D32 endpoint exclusions on valid characteristics and no body contacts. The event driver should still check these counts are zero and report any typed failures. First-deposit weights should be checked at production deposit using the destination base weight and correction. Record crossings, deposits, actual residence positions and actual plane events independently. Replaying the production crossings to construct observed residence data could mask a mover defect. Call `score.py CONFIG REFERENCES CALIBRATION OBSERVED --output SCORES`. It checks input identities, event ledgers and per-record support, and applies the candidate limits. Formal freeze also requires the declared AMPS diagnostics and predecessors, a confidence confirmation at the full planned size, a reviewed numerical enclosure and adequate power for the declared faults. Increase seed/marker counts or redesign bins before any production scoring if the planner shows inadequate power.

## Development results

The first candidate's independent fluxes were 0.393303955697259 for (a) and 0.357643858931528 for (a′). The largest quadrature refinement difference and analytic tail bound were $4.25\times10^{-10}\sigma$ and $9.13\times10^{-10}\sigma$. The (a′) gradient length was $14.9546731h$ and its parallel window was $\pm3.30626091v_t$.

The ordered candidate's (a) and (a′) fluxes were 0.00291021776570036 and 0.00213674725146318 in its NORM units. Its maximum observed quadrature change was $2.21\times10^{-7}\sigma$. The analytic missing-window bound was $2.04\times10^{-4}\sigma$. The nonuniform length was $135.2881783\rho_t$, and its D32 limit was $35.2633727v_t$. The chosen parallel sampling window was $\pm9.5v_t$. In the separate (a″) control, the density multiplier times the flow determinant differed from one by $2.13\times10^{-12}$. Omission gave 0.996489 and inversion 0.992990.

The fixed development pilots used 2,048 ensembles in each of the calibration and confirmation sets. Both produced zero class-C confirmation exceedances. The 95% Clopper–Pearson upper bound was $1.462\times10^{-3}$, above the allocation of $4.516\times10^{-4}$. The sample-size planner returned 96,529 for each set for this class breakdown, with a 98.50% probability of confirmation at the design alternative of half the allocation. Both candidates detected missing transverse exits in all 2,048 fault ensembles. The ordered candidate detected parallel-speed weighting in 1,853 of 2,048 ensembles, with a 95% lower bound of 0.8934. The remaining controls were underpowered. Sparse slab E×B ratios also inflated the class-C cutoffs. Before formal calibration, increase coverage of those slabs or use additive contrasts against reference ratios, subject to the same per-class allocations. The formal criterion and the predeclared development seeds were kept fixed.

The ordered 45° candidate's expected pooled count in the last slab was 0.0328 in (a) and $9.92\times10^{-10}$ in (a′). The grazing trajectories leave through z before reaching that slab. A separate geometry-only quadrature with $\alpha=70^\circ$ and $E_y/(B_0v_t)=0.01$ raised those means to 13.5330 and 4.4067 at the same weight and time. Its magnetic drift criterion remains 0.33, and its gradient bound is 0.02258. The minimum drift ratio is at the lower interior edge in the 70° geometry. The geometric planner checks both endpoints because $B_z/(B_x^2+B_z^2)$ attains its interior maximum at $B_z=B_x$. This makes the more normal field a concrete starting point for a new freeze candidate. It still needs an independently declared power and calibration campaign.

## Linked sampled producer

Build the NORM host test using the normal AMPS configuration for `test/gc-inlet-statistics-norm`. This input requires the bounded S₂ pair, named inlet callback, individual weight correction and D37 marker identifier. The test uses one MPI rank and 8×4×4 cells per block so the one-level octree has 16×8×8 physical cells at uniform spacing. Its user-configured domain boundary callback logs the face intersection using the mover's position and transport velocity, then returns the normal deletion outcome. The two transverse walls use the existing D25 magnetic fold.

The linked candidate declares the 70° geometry. Its E and B are prescribed and both production field levels match. The independent planner selects the y-gradient length for the 0.33 bound over the full [h,7h] interior. The preparation stage first measures the compiled electron mass and charge. It scales both temperatures by the ratio of measured mass to the design mass, and scales both E and B by the change in $m/|q|$. This holds the code-unit geometry, thermal velocity, drift velocity and gyrofrequency fixed. It writes the resolved configuration and both raw magnetic centre rows. A second executable invocation obtains the production folded-gather witnesses with no stochastic events.

The callback draws independent Poisson candidate points in each face cell at mean $\Delta t h^2\Gamma_{\max}/w$. Positive S₂ weights give $|B_h|\ge B_0$. The derivative in this family has magnitude at most $g=\partial_yB_z$. D32 gives $B^*_{\parallel}\ge (1-\epsilon_{\tau,\max})B_0$. A conservative whole-face envelope is

$$
\Gamma_{\max}=n_u\left[v_{\max}+\frac{|E_y|+\mu_{\max}g/|q|}{(1-\epsilon_{\tau,\max})B_0}\right] .
$$

The binary64 envelope is rounded outward. Each uniform face point is kept with probability $\Gamma_h(y)/\Gamma_{\max}$ from the production `Inlet::Rate`. Accepted points draw $(v_\parallel,\mu)$ jointly through production `Inlet::Sample`. The production callback calls `Inlet::Submit` with the individual event. The per-step sequence uses `PIC::Mover::MoveParticles()`, the named injection callback, `PIC::Parallel::ExchangeParticleData()`, D36 owner finalization, the particle boundary callback if configured, and `ECSIM::UpdateJMassMatrix()`. The prescribed fields remain fixed between these operations.

The campaign records each thinning proposal and production crossing verdict, D37 identifiers, first-deposit generation and effective weight, every live state just after the completed deposit, and the plane crossings on actual mover and birth segments. The production deposit's aggregate particle energy is checked against the completed deposit's tagged states. The scorer rebuilds the flux at each spatial proposal with separate quadrature and checks coordinates, velocities, energy and exit steps against the independent static characteristic. Position and time limits for this development integrity check are $2\times10^{-12}h$ and $2\times10^{-12}\Delta t$ respectively. The independently computed rate limit is $4\times10^{-11}\Gamma_{\max}$. The formal statistical requirements remain those of §9.6.

Run from the source root after an isolated AMPS build. The preparation stage produces the actual configuration and gather records before the reference and calibration. The eight seed values per case are derived independently from the declared production seed. The capture stage verifies the calibration's input hashes before starting them.

```sh
app=test/srcGCInletStatistics
export OPENBLAS_NUM_THREADS=1
/usr/bin/python3 "$app/run_linked.py" prepare /path/to/amps "$out" \
  --design "$app/linked-candidate.json" --build-identity /path/to/build-identity.txt
/usr/bin/python3 "$app/reference.py" "$out/resolved-config.json" --centre-record "$out/centres.json" \
  --output "$out/references.json"
/usr/bin/python3 "$app/calibrate.py" "$out/resolved-config.json" "$out/references.json" --output "$out/calibration.json"
/usr/bin/python3 "$app/run_linked.py" capture /path/to/amps "$out" --jobs 2
/usr/bin/python3 "$app/score.py" "$out/resolved-config.json" "$out/references.json" "$out/calibration.json" \
  "$out/observed.json" --output "$out/linked-scores.json"
```

### Linked development results, 2026-11-30

The 16 NORM seed runs on one rank passed the linked integrity checks. There were 5,010 spatial proposals and 195 crossings. Production accepted and first deposited 188 markers, rejected none through D32, and observed seven immediate domain exits. The mover recorded 80 later deletions and 41 midplane crossings. Every first deposit used the declared represented weight. The independent position, speed, plane-time and aggregate deposit energy residuals were at most $7.41\times10^{-15}h$, $1.57\times10^{-15}v_t$, $7.11\times10^{-15}\Delta t$ and $3.56\times10^{-16}$ relative. The largest independent pointwise rate difference was $5.07\times10^{-16}\Gamma_{\max}$. Observed attempt totals were 94 and 101 for (a) and (a′), against independent expectations of 96.4085 and 85.8963.

Both cases fell within the development cutoffs. The class-C confirmation rate upper limit was 0.001462, above the allocation of 0.000452. The no-transverse-exit fault was the strongest power control and had a one-sided lower bound of 0.98243. Formal GCV-18 statistical qualification requires confirmed calibration, the declared fault power, and numerical error enclosures. The raw traces, compiled units, fields, preliminary calibration, scores, and build receipts are under `test_output/gc_pic/GCV-18/static-sampled.Moecbf/`.

## B-9 endpoint geometry and B-10 scope controls

A birth segment starts at the authoritative physical face coordinate and ends at \(X_p=X_f+\tau V_{\mathrm{D33}}\). Ownership uses the half-open physical box. An exact outward hit of either wall exits. A tangent on a lower wall stays in the half-open box, and a tangent on an upper wall lies outside it. Thus an edge exits if any coordinate does. A true interior upper endpoint can round onto the wall. The wall-side test compares the exact product \(\tau V_d\) with the difference \(x_{\rm wall}-X_{f,d}\) using error-free heads and the FMA product residual. Only a verified interior upper tie is represented by the adjacent interior binary64 coordinate. The change from the exact endpoint is bounded by one local spacing. Geometry and any pre-step surface contact precede the owner field gather. Exits have zero deposits.

An inside coordinate can also produce an outside index in AMPS's normalized floor lookup. For that one index, the acceptable wall distance is at most \(\gamma_3|x_{\max}-x_{\min}|\), where \(\gamma_3=3u/(1-3u)\) and \(u\) is binary64 unit round-off. This accounts for the rounded physical span, coordinate subtraction, and index division. After repairing a last-index disagreement, require the found leaf to contain the stored half-open endpoint and enforce the ordinary allocation and exchange checks. There is no coordinate perturbation at this lookup stage. The `lookup-roundoff` fixture offsets the z box to [−4,4) and checks that the ordinary lookup fails for its nearest interior upper point before demonstrating successful routing and first deposit. Owner validation rechecks the domain and destination-leaf containment before checking D32 and the response.

Configure the static scope after writing both prescribed magnetic and both prescribed electric levels. The guard compares raw coefficients on the allocated owned mesh so opposing node changes cannot cancel in a gathered value. It records one current field copy at startup and checks equality to that reference before each callback on the fixed topology. At the face and destination, it checks the matching raw local stencil levels again. This stops both a single mismatched level and a steadily changing source that writes matching levels at each step. Its snapshot and scan costs are linear in the allocated static field coefficients. This scope assumes the caller keeps those fields fixed during the callback and through the first deposit. A sender's stale endpoint remains a diagnostic under D36.

The supported coupled FD/B0 fixture supplies the same nonzero homogeneous magnetic vector on every rank and installs the two electric boundary callbacks. The guard verifies all six Dirichlet policies, the actual Dirichlet marks, both raw physical boundary magnetic levels against the declared vector, and both raw electric levels at those boundary corners against zero. The coupled interior still evolves. The pointwise face gather also checks its magnetic support and zero electric field. An artificial change in the boundary magnetic vector with electric data still zero must stop before the callback. No external field coupler is admitted by either declared scope. These checks apply to the supported fixtures and do not provide a driven reservoir model.

`geometry_check.cpp` checks the compensated endpoint and binary64 convention without MPI. `run_guards.py` exercises the linked AMPS callback in the static driver, the coupled FD/B0 startup and per-step guard on the routing driver, and a four-rank endpoint case adjacent to a transverse upper wall. It takes the statistics executable, NORM and SI routing executables, a normal static runtime file from `prepare`, and an output directory. The ordinary `run_linked.py` and GCV-18(c) routing scorer apply the same existing gates to the positive regressions.

The B-9/B-10 campaign passed 23 new linked controls. The original 19 NORM/SI routing and restart regressions passed with a maximum (M1_{\rm inj}=3.365\times10^{-16}). The static sampled replay used the archived reference and calibration files byte for byte. Its 16 runs reproduced the crossing, first-deposit, immediate- and later-exit, and final-resident ledgers exactly. All 188 first deposits retained their inlet weights. The independent wall-side calculation also agreed with exact rational arithmetic for 20,000 rounded endpoints. Evidence is under `test_output/gc_pic/GCV-18/gap-guards.LOVXWR/`.

The existing GCV-23 inlet surface hit and miss reproduced their archived accounting lines byte for byte. The terminal energy was \(3.4286244312500003\times10^{-5}\) in each control. The hit deposited zero, and the miss deposited \(3.4286244312499996\times10^{-5}\) in its single first deposit.
