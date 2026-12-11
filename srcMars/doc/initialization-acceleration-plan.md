# Plan: accelerate the Mars source initialization

Status, 2026-12-11: A1–A4 implemented (`AtmospherePoint.h`, `MTGCM.h`,
`SourceBalance.cpp`, `startup_maps = first-layer`); verification in
`test_output/srcMars/init-acceleration-20261211/` and `STATUS.md`.
Track B is not started.

Basis:

* the profile `test_output/srcMars/hot-oc-runtime-profile-20261211/REPORT.md`;
* a reading of the initialization code at `919e846` plus the staged Hot C
  library.

## 1. Where the time goes

### Phase times

Phase times at 4 ranks (rank 0). Four cases ran at once, so only the ratios
are reliable:

| Case | Total (s) | Source init (s) | Wait for slowest rank (s) | Other (s) |
|---|---|---|---|---|
| Hot O | 100 | 54 | 0 | 46 |
| PDCO | 195 | 127 | 31 | 37 |
| PDCO₂ | 327 | 153 | 46 | 128 (90 s startup map) |
| PICO | 187 | 118 | 31 | 38 |
| EIDCO₂ 1561 Å | 234 | 136 | 58 | 40 |
| EIDCO₂ 1657 Å | 231 | 136 | 59 | 36 |
| COpDR | about 4200 | about 4190 | — | — |

### Cell algorithm

`SpeciesProductionRateCaluclation` (`Mars.cpp`) treats each cell in two
steps:

1. **Gauss–Legendre cube quadrature** at orders 1, 2, 4, … until two
   successive results agree to 1 %. Carbon stops at 64 at the latest, oxygen
   at 8.
2. **Scan** of the final order n on an (n+1)³ uniform grid. It finds the
   maximum and minimum of the rate and the extrema of the four neutral
   densities.

At order 64 one cell costs about 300,000 quadrature evaluations and 274,625
scan evaluations. Each scan evaluation also interpolates four neutral
densities.

### Findings that shape the plan

1. **The integrand is piecewise constant.**
   * Inside the atmosphere grid, `cDataSetMTGCM::Interpolate` (`MTGCM.h`)
     sets its weights to zero (`cAlt=0.0,cLon=0.0,cLat=0.0;`). A point
     therefore takes the value of the grid node below it, not an
     interpolated value. The same line is in `srcVenus` and `srcExo`.
   * The source rate is a step function on the 5° × 5° × 2.5 km M-GITM
     grid, with a further step at the shadow cylinder.
   * Gauss quadrature converges slowly across a step. The cells cut by these
     surfaces are the about 0.8 % that reach orders 32–64, and they take
     about 70 % of the source time.
   * This is a numerical and science issue in its own right, and is listed
     as item B3.
2. **The scan costs about three times the quadrature.** It interpolates five
   fields per point, where the quadrature interpolates one.
3. **Each `Interpolate` repeats work per field.**
   * It does six divisions and a triple-pointer lookup (`double***`) for
     each of twelve values: four validity corners and eight value corners.
   * With the weights at zero, seven of the eight value corners are
     multiplied by zero.
   * Every field from the same file recomputes the same indices.
4. **Coordinates are converted again for each field.**
   * The neutral-extrema scan already shares one conversion across its four
     fields. The rates do not:
     * **Hot O** converts each point three times (Tₑ, O₂⁺, nₑ).
     * **COpDR** converts the same point four to seven times (Tₑ twice, nₑ,
       O₂⁺, CO⁺), plus the shifted points used for the profile corrections.
   * The profile puts 33 % of COpDR's samples in `acos`/`asin`.
5. **Ranks are out of balance.**
   * The partition gives each rank the same number of cells, but the cost
     per cell varies by a factor of about 10⁴.
   * Per-rank busy time differs by up to 50 %, so the other ranks wait
     31–59 s for the slowest.
6. **The PDCO₂ startup map is mostly unused.**
   * The nightly PDCO₂ test turns on `startup_maps`. Rank 0 then writes 45
     million lines (2.5 GB) in about 90 s while the other ranks wait.
   * The check reads four lines, all in the first altitude layer.
7. **The rate callbacks keep no state that depends on call order.** The EID
   totals are filled once at startup. A cell's result depends only on its
   centre, its size and the loaded data, so any rank can compute any cell.

## 2. Ground rules

The plan has two tracks.

**Track A: byte-identical results.**
* Each change must leave every cell's source row bitwise unchanged: the
  integrated rate, the rate bounds and the neutral bounds.
* It must also reproduce the frozen references with an empty DiffNum.
* No reference is touched. A change that cannot meet these conditions is
  dropped or moved to track B.

**Track B: changes results.**
* Each item first gets a measured impact study with defaults unchanged.
* It is adopted only with your explicit approval, and its references are
  re-frozen only with that approval (AGENTS.md).

Neither track changes the AMPS core (`src/`). Every change is in `srcMars`.

## 3. Track A

### A0. Baseline and payload oracle (prerequisite)

* **Baseline timings.** Time each case alone on pinned cores, three
  repetitions, at 4 and 8 ranks: Hot O, the five C replays, and COpDR at
  4 ranks. The profile's times are contaminated by concurrency.
* **Per-cell oracle.**
  * The existing source cache (`--source-cache DIR`) writes each rank's full
    per-cell payload: rate, maxima, minima and neutral bounds.
  * Run every case once with the current build and keep the payloads.
  * A new `srcMars/test/compare_source_payloads.py` compares two payload
    sets bitwise. The cache key differs between builds, so it pairs the
    files by payload digest and cell count.
  * This is the strongest available gate. It checks every cell, and it is
    the only gate for COpDR, which has no frozen reference.
* **Microbenchmark.** Time `CoordinatesAt` and `Interpolate` on real
  M-GITM fields, to rank A1 against A2 before writing them.

### A1. One coordinate conversion per point

* **Change.**
  * Add a point context: x, r and the spherical coordinates, converted on
    first use.
  * The rates and the extrema scan take this context instead of x.
  * Values already interpolated at x within one call are reused: COpDR's
    second Tₑ, nₑ and O₂⁺ lookups.
  * Each distinct point is still converted with exactly the current
    arithmetic. The shifted COpDR points keep their own conversion.
* **Files.**
  * `Mars.cpp`: the cell routine and the scan;
  * `BackgroundAtmosphere.cpp` (`UpdateBackgroundDensityExtrema`);
  * `O/Oxygen.cpp`;
  * `C/Carbon.cpp`;
  * `C/Recombination.cpp`.
* **Why the bits do not change.** Each value is the same function of the
  same double inputs, and the summation order is untouched. All fields come
  from one file with one longitude convention. A load-time check that the
  axes are equal protects this, and falls back to per-field conversion if
  they differ.
* **Expected gain** (estimate, to be confirmed by A0):

  | Case | Gain | Basis |
  |---|---|---|
  | COpDR | about a quarter to a third of source init | most of its 33 % in `acos`/`asin` and the duplicate lookups |
  | Hot O | 10–25 % | |
  | EID | small | one conversion and one lookup per scan point |
  | Photon cases | none | already shared |

### A2. A faster `Interpolate` with the same results

* **Changes.**
  * Index into the contiguous data block directly instead of through
    `double***`. The block is already contiguous, as `InputFieldsDigest`
    relies on.
  * Add a multi-field lookup that computes the indices once for fields
    with equal axes.
  * In-grid fast path: return the lower-corner value directly.
* **Why the bits do not change.**
  * With zero weights the current formula yields 1·D₀₀₀ plus seven products
    0·Dᵢ. That equals D₀₀₀ bit for bit whenever the eight corners are
    finite and D₀₀₀ is not −0.
  * At load time, scan each field for NaN, ±∞ and −0. Enable the fast path
    only for a field that has none. Hot O's `isnan(Te)` check implies that
    NaN may occur in some files, and such a field keeps the full formula.
  * The per-field validity test of the upper corners is kept unchanged.
    The above-grid branch is unchanged.
* **Verification.**
  * A new `srcMars/test/check_interpolation_equivalence.cpp` compiles the
    current function verbatim as the oracle.
  * It compares old and new bitwise on every field of the decks' data:
    * every grid node and cell face;
    * the longitude seam and the poles;
    * the top layer and above-grid points;
    * 10⁷ random points.
* **Files:** `MTGCM.h`, plus callers that use the multi-field lookup.
* **Expected gain:** `Interpolate` is the dominant frame in every case.
  If it gets two to three times cheaper, 25–40 % of source init is saved in
  all cases (estimate).

### A3. Cost-balanced source integration

* **Change.**
  * A new `srcMars/SourceBalance.cpp`, run where `SourceCache::Prepare` runs
    (`main.cpp`, before `PIC::Init_AfterParser`).
  * Split the cell routine into a pure function
    `IntegrateCell(spec, centre, size) → row`. It returns the same row the
    source cache stores.
  1. Each rank lists its cells in the exact traversal order of
     `InitTotalInjectionRate`: centre from `cell->GetX`, size from the node
     bounds, 48 bytes per cell.
  2. The lists are cut into chunks of about 32 cells. Chunk g goes to rank
     g mod P (cyclic), and one `MPI_Alltoallv` sends the tasks.
  3. Each rank computes its chunks, and a second `MPI_Alltoallv` returns
     the rows to their owners.
  4. The owners then restore the rows through the existing
     `SourceCache::RestoreCell` path, as on a cache hit.
* **Why cyclic.**
  * Expensive cells cluster spatially, so a fine cyclic split spreads them.
  * The assignment is deterministic for a given rank count.
  * It needs only collective MPI, with no one-sided operations.
  * If a residual imbalance above about 5 % remains, a dynamic work counter
    (`MPI_Fetch_and_op`) is the follow-up.
* **Why the bits do not change.**
  * The same function receives the same doubles; the owner ships its own
    `GetX` values.
  * On a single host the libm results are the same on every rank.
  * At startup, ranks exchange a numerics fingerprint (fixed libm calls and
    CPU flags). Only ranks with equal fingerprints exchange work.
    Mixed-node runs therefore cannot make a result depend on which node
    computed it.
* **Interactions.**
  * **Source cache.** Rows are written to the cache on a miss as before. A
    hit must be collective: only if every rank hits is the computation
    skipped.
  * **Startup map.** The PDCO₂ map runs earlier, on rank 0 only, so it
    still delays the start. That is what A4 addresses.
* **Runtime switch:** `source_balance = cyclic | off`. `off` is today's
  owner-computes path and stays for comparison.
* **Verification.**
  * Payloads equal to A0's at 1, 2, 4 and 8 ranks.
  * Replays with an empty DiffNum.
  * The log reports busy time per rank.
* **Expected gain:** removes most of the 31–59 s wait at 4 ranks, about
  15–25 % of the C source phase. The gain grows with the rank count.

### A4. Short PDCO₂ startup map (needs your agreement)

* **What it is today.**
  * **When.** Written by `Carbon::StartupMap` (`C/Carbon.cpp`) from
    `main.cpp`, before the mesh is built. It runs only for `reaction =
    co2-photodissociation` with `startup_maps = on`, and only on rank 0.
    In the nightly PDCO₂ run it takes from 2 s to 91 s.
  * **What.** `interpolation.dat`, 2,520,000,090 bytes, Tecplot ASCII. A
    header declares one 300 × 300 zone. It is followed by 500 layers of
    300 × 300 rows (longitude, latitude, altitude in km, rate), from 135 km
    to 1382.5 km in 2.5 km steps.
  * **Values.** The rate is the CO₂ density of `diagnostic_atmosphere =
    PERMAX2` (`MTGCM_equinox_SL/MGITM_PERMAX2.dat`, Ls 270, F10.7 200)
    times a fixed 7.71·10⁻⁷ s⁻¹. That frequency is a "solar low" value
    after Fox and Huebner, from the handoff's
    `srcMars_PDCO2/main.cpp:227–270`, which wrote the map at every start.
    The map is not the model source:
    * the model uses AEQMAX and the EQUMAX spectrum total
      (8.42·10⁻⁸ s⁻¹);
    * the map applies neither the shadow nor the altitude cutoff.
  * **Defects.**
    * The header describes only the first layer, so Tecplot reads nothing
      beyond it.
    * The 434 layers above the PERMAX2 top (298.75 km) are scale-height
      extrapolations.
    * The in-grid layers show 5° blocks, because of the zeroed
      interpolation weights.
  * **Use.** The PDCO₂ nightly appends the header line and three first-layer
    probes, at grid indices (0,0), (150,150) and (299,299), to
    `source-profile.dat`. DiffNum compares that file with
    `output/test_Mars-HotC/pdco2/source-profile.ref`. The stand-alone
    runner `test/hot_carbon/run_regression.py` reads the same probes.
    Nothing else reads the file.
* **Change.**
  * `startup_maps` gains a value that writes only the first altitude layer:
    90,002 lines instead of 45,000,002.
  * The nightly PDCO₂ deck uses it.
  * The four lines the check reads stay byte-identical, so no reference
    changes.
  * The full 500-layer map stays available.
* **Files:**
  * `C/Carbon.cpp` (`StartupMap`);
  * `Runtime.cpp`;
  * `MakefileTest/Table` (its `sed` line);
  * `README.md`.
* **What changes:** the nightly's `interpolation.dat` shrinks from 2.5 GB.
  It is a diagnostic, and nothing else reads it.
* **Expected gain:** about 90 s and 2.5 GB per PDCO₂ run.

## 4. Track B: decisions for later

Each item would start with an impact study:

* defaults unchanged;
* payloads and injection totals compared against the current build;
* the effect on the frozen comparisons reported.

None is adopted, and no reference is re-frozen, without your approval.

| # | Change | Expected gain | What it changes |
|---|---|---|---|
| B1 | Cap the Carbon Gauss order at 16, as oxygen stops at 8 | About 3× on the C source phase: the order 32–64 cells take about 70 % | Rates of the about 0.8 % of cells cut by grid steps. The total probably changes little; the study measures it. |
| B2 | Decouple the scan from the order: a fixed coarse scan, or the exact maximum of the piecewise-constant field | Most of the scan's three-quarters of the cost | Majorants for birth positions and collisions, and so the random stream. The current sampled maximum can underestimate (`CheckSourceEnvelope` counts the violations); the exact maximum would not. |
| B3 | Restore the interpolation weights, removing the zeroing line | Smooth integrand; far fewer high-order cells | **Science, not speed.** The values a point receives in all Mars cases, also during particle stepping. For a density with scale height H, the lower-node value at the top of a 2.5 km layer is exp(2.5 km/H) too high: about 20–30 % for H = 10–12 km. Every Mars reference would change. |

B3 deserves a decision on its own merits. It may be a deliberate historical
choice, and its origin should be checked with the authors of the Mars
model before anything is changed.

## 5. Verification gates

| Gate | Applies to | Criterion |
|---|---|---|
| V1 Interpolation equivalence | A2 | Bitwise equal to the verbatim legacy function at every test point |
| V2 Per-cell payload | A1, A2, A3 | Bitwise equal to the A0 payloads in every case, COpDR included |
| V3 Frozen replays | A1–A4 | Empty DiffNum at 4 and 8 ranks |
| V4 Timing | all | Source phase and total, alone on pinned cores, median of 3, against A0 |
| V5 Balance | A3 | V2 at 1, 2, 4 and 8 ranks; `off` reproduces today's path; per-rank busy times reported |
| V6 Map | A4 | The four checked lines equal to today's file |

The results go to `test_output/srcMars/init-acceleration-<date>/`, with the
build identity, logs and payload digests. `STATUS.md` gets an entry for each
step.

## 6. Order and expected outcome

| Step | Size | Depends on | Expected effect |
|---|---|---|---|
| A0 | small | — | Clean baseline; per-cell oracle |
| A1 | small | A0 | COpDR −25–33 %; Hot O −10–25 % |
| A2 | medium | A0 | All cases −25–40 % (to be measured) |
| A3 | medium | A0 (independent of A1 and A2) | C cases −15–25 % at 4 ranks; more at higher counts |
| A4 | small | your agreement | PDCO₂ −90 s, −2.5 GB |
| B1–B3 | study first | your approval | B1 about 3× on C; B3 science |

* **Combined A1–A3:** the C source phase is expected to fall to roughly
  half and COpDR from about 70 min to 30–40 min. These are estimates to be
  confirmed by V4.
* **Track B:** B1 or B2 is the step to the larger gains.
