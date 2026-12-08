# B10 implementation plan — linked legacy exchange and fresh-process restart

**Plan reviewed 2026-12-02 against AMPS `1b0921dc63c470bb1ee6c1d446a6017981744b50`.** The B9 implementation was committed at `161b2ed855419a4bc0d6f434a30507785fc76385`. Its qualification receipt identifies the earlier build by base `b073bf8`, source hashes and executable hash. The change from the B9 commit to the planning base updated test automation, testing rules and documentation. B10 asks whether an interrupted legacy run continues from the same physical state as an uninterrupted one. Issue a separate verdict for integrated and wave-number-resolved storage. The first host in scope is the standalone analytic CPU proton fixture using the native FTE-Dmumu mover, one active propagation branch and the signed B9 exchange. B6 supplies the signed contract, B7 the wave owners and B8 the rate conventions. The owner signed off the B9 implementation. Its powered feedback comparison and refusal-probability bound remain open for both representations. B10.1 can proceed now. Formal B10 closure records the B7–B9 verdicts required for each representation. [Track B roadmap](SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md#65-independent-legacy-validation-and-exit-gates) · [B9 exit criteria](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md#7-exit-record-and-decisions)

## 1. Inventory and design decisions

| Native entry point | Current behavior | B10 change |
|---|---|---|
| `main.cpp`, `component_tests.cpp`, `util/sep_cli.cpp` | The CLI selects the representation and turbulence source. Component-test execution selects `ControlledDiagnostic`. The ordinary save/resume switches require a reduced-shock material run and exclude component-test execution. `NativeTestStateScope` recognizes the explicit-input, process-owned hosts by descriptor ID, currently B6N01 through B9N01. | Register the B10 descriptor in the registry and in this scope's process-owned check. Exercise each role through normal dispatch with one selected case, an explicit fixture and a fresh process. Check successful scope teardown and report emission so the old fixed-line source namespace or snapshot cannot be restored over the stationary owner. Use the existing CLI and the production collective save/load APIs. |
| `util/sep_b9_native_validation.cpp`, `field_line.cpp`, `src/pic/pic_field_line.cpp` | B9 trims the line, installs field, density and flux, registers a geometry owner and binds the source layout. Registration sets `ExternallyManagedGeometry=true` even though the test line is stationary. The B9 fixture expects an empty fresh population and seeds its own particles. | Factor common controlled configuration and stationary geometry binding from fresh-only seeding. Initialize the consumer's required topology and capabilities before restore. The consumer obtains evolving state exclusively from the file. |
| `focused_transport_dmumu.cpp`, `legacy_b9_exchange.cpp`, `turbulence_production_adapter.cpp` | Workers stage proposals on the particle path. The wave driver joins them in stable-ID order, votes and publishes. A process-local pointer selects the B9 cohort and worker queues. Initial descriptors exist on every rank. Only the particle owner updates its pitch index and optical depth. | Give the selected workflow a lifetime spanning normal host steps and restore. Provide capture/validate/prepare/commit operations for owner-authoritative state. Expose a read-only B9 quiescence check. Preserve the B9 activation and four-spectrum ownership guards. |
| `physics_checkpoint.cpp`, `physics_checkpoint_state.h` | Schema 5 carries PIC records, operator RNG, flux, snapshot, clock, turbulence ledger and boundary caches. The fixed-line codec requires identical ownership and vertex positions. Its capability check requires external geometry exactly when the reduced material owner is active. The material path requires prescribed turbulence. Generic pending-wave checks do not inspect the B9 queues. | Add a distinct, versioned **stationary registered legacy** checkpoint variant. Use the existing CRC, atomic file replacement, collective validation, detached replacement and final commit. Preserve existing schema-5 read/write behavior for its admitted modes. |
| `run_fresh_process_checkpoint_tests.py`, `util/sep_checkpoint_native_validation.cpp` | CP05 already orchestrates separate processes. Its material and isolated operator cases cover different hosts. Existing checkpoint admission requires CPU MPI-only compilation, with an additional fixed-line guard for native std::thread workers. | Reuse fresh-process isolation and evidence collection. Qualify restart on the MPI-only binary. Use the weekly OpenMP build to test uninterrupted runs and checkpoint refusal as specified in §5. |

The first deck fixes the mesh, owners within each run, field orientation, stable particle IDs, weight and host step. Disable injection, splitting/merging, shock sources, wave transport, reflection, cascade and material updates. Record actual switch values, sampling/output mode and an empty birth window. An entry guard must reject conflicting operator ownership, arbitrary callbacks that affect continuation, migration, or an incompatible deck. A B7 boundary or B6 historical-source regression uses its corresponding historical operator configuration in a separate run. B9's native wave driver returns after its own publication. Combining all three drivers in one step would change the model.

### Approved design decisions

The project owner approved D1–D6 on 2026-12-02 for the integrated and wave-number-resolved legacy representations. The owner also approved the save-and-continue writer for every positive restart case in §4. Its live state before and after saving must match the continuous cut and the fresh reader’s restored state. All three runs must produce the same post-cut history and final state. B10.1 still supplies the inventory and fixture preflight for B10.2.

| Decision | Approved choice and reason | Alternative considered | Approver / date |
|---|---|---|---|
| D1. Lifetime of a prescribed transfer | Give the opted-in persistent request a stable ID, recipient and host interval. Mark it consumed in the same successful publication as the payment. On refusal retain the pending request for retry. A resident recipient can then be observed on both sides of a restart without charging it twice. | Today B9N01 deletes the prescribed recipient after payment. Keep testing that case. An interval-keyed external issuer would also need persistent state to guarantee exactly one payment. | Project owner, 2026-12-02 |
| D2. Where the live pitch index, residual depth and mesh ID reside | For the fixed-owner gate, keep dynamic state with the B9 owner keyed by stable particle ID. Encode one record **per live particle**, supplied by its current owner, in a versioned section of the same atomic checkpoint as its PIC record. Validate the join on save and detached load. This confines the layout change to the selected workflow. | Dedicated PIC-record slots would carry the state on particle transfer and naturally have one owner. They change particle-record size/offsets and the checkpoint layout fingerprint. In B10.1 trace allocation, copying, serialization of the depth and schema-5 compatibility for this option. Revisit it before admitting migration. | Project owner, 2026-12-02 |
| D3. Lossless `long double` encoding | Use a canonical binary value encoding with explicit class, sign, exponent and significand, fixed field order and byte order. Declare supported radix, precision and exponent range. Verify the exact adjacent values and signed zeros specified in §2. | Native object bytes carry ABI padding. A text codec would need a specified exact grammar and proven round trip on every admitted ABI. The first gate already requires compatible layout. | Project owner, 2026-12-02 |
| D4. Threaded checkpoint scope | Qualify fresh-process restart on the CPU MPI-only build. Use the existing weekly OpenMP build for uninterrupted layout comparisons and explicit checkpoint refusals, including a hybrid binary running with one worker. | Including threaded restart in the first verdict also requires verified quiescence, worker RNG and cached-variate persistence, and successful save/resume triplets for each admitted layout. | Project owner, 2026-12-02 |
| D5. Historical B6 source | Use the stationary registered checkpoint variant with a distinct historical-manager submode. Tag the submode and its required fields, exclude active B9 state there, and require collective refusal of cross-submode loads. This exercises the historical source lifecycle on the same stationary geometry. | Separate checkpoint variants could enforce the same source isolation with separate admission and compatibility tests. | Project owner, 2026-12-02 |
| D6. Changed-rank restart | Require successful triplets on one and two MPI ranks, each retaining its own rank count and owner map. Require atomic collective refusal for both 1→2 and 2→1 loads. | Admitting a layout change requires a stationary-legacy repartitioner for owner records, RNG and ledgers. The existing reduced-material repartitioner uses a different source and label contract. | Project owner, 2026-12-02 |

## 2. What must survive the cut

Cut after the entire successful host interval, worker join, particle attachment, wave publication, and clock advance. Define `n` as the number of committed host steps. Restore returns `n` and the first resumed step is `n+1`. The PIC clock supplies physical seconds. Record the departure and arrival epochs and snapshot identity independently of this counter. A failed vote or an in-flight host interval has no completed checkpoint cut, even if an error path has already drained its queues.

| Authority | Persist or verify at the cut | Acceptance after restore |
|---|---|---|
| Run and geometry | Run purpose, mode, branch sign relative to **B**, line orientation, native proton constants, actual source/mover/coefficient configuration, campaign and source namespace, time step, weight, physical provider, stationary owner identity, stable labels, epoch/generation, all vertex positions and plasma primitives, flux and actual volumes. Fingerprint the supported topology and physical laws. | Validate the requested workflow and staged geometry collectively. Use the source scheduler’s saved namespace and counters on resume and bind them to that geometry before particle publication. Verify `V`, field direction and `v_A=B/√(μ₀ρ)` at particle locations. Use the registered stationary geometry throughout. Moving reduced-core cache reconstruction would introduce a different provider. |
| Particle buffer | Stable ID, species, line/segment and coordinate, Cartesian position, both encoded velocities, weight correction, birth state, operator stream keys, counters, cached random variates and accepted intervals. | Match by ID. Require exactly one local owner globally per live ID, positive weight, native Cartesian map and valid frame. Build a new ID lookup after PIC allocation. Resolve all retained control/observer references by stable keys after restore. List pointers and worker assignments are process-local. Preserve any list order needed by an admitted consumer. |
| B9 orbit and hazard | Per ID, mode-specific branch-frame momentum magnitude `p′`, authoritative pitch-state index, residual optical depth, orbit mesh identity, ordered pitch nodes and link-to-bin map or an exactly reproducible construction. Record branch frame, mesh spacing/version and edge inclusions. Preserve finite-transfer request identity and consumed state when that mode is active. | Restore the exact node at a rounded spectral edge. The residual is dimensionless integrated hazard for the Dmumu stream. The native MFP optical-depth slot belongs to another operator. Validate that each saved index, orbit and encoded velocity agree within the existing B9 readback bound. Distinguish a legal zero awaiting a new exponential draw from an invalid missing field. |
| Legacy wave owner | Integrated magnetic `E±` in J, or all 128 magnetic-J bins per branch plus derived totals/densities and branch indicator. Include the actual integrated and spectral right-boundary cache values and set flags, fixed-volume geometry and accepted shock/driver cache as applicable. | Integrated mode reconstructs densities from its two energies. Resolved mode derives each total from the bins in the specified order. Check every replica against its unique owner. Compare cached incoming conditions independently of the instantaneous last segment. |
| Transaction and diagnostics | Last committed step/generation, B9 receipt (particle J, magnetic J, holding J, tolerance, counts and rate), driver ledger, source scheduler and counters. Specify each field as replicated, owner-local or derived. Distinguish last-step diagnostics from additive history. Include any counters actually used by subsequent host operations. | One global receipt per step. Reconcile owner subtotals once and compare replicated receipts directly. Require empty generic and B9 queues, empty temporary particle lists, no open read/birth window and a completed exchange generation on every rank. Persist or explicitly disable any active sampling/cadence feature before claiming continuation. |

The cap reservoir is owner-local. The last segment's owner captures the
integrated incoming condition in magnetic J and the resolved incoming
condition in magnetic J/m³ per bin. The resolved manager recovers bin J by
multiplying by cap volume. Capture bytes and set flags for each writer rank.
Validate that the last-segment owner is the only rank with a set flag.
Compare the published segment energies and derived densities across
replicas independently of the cached incoming values.

The current writer has binary64 and integer primitives. B9 uses `long double` for mesh coordinates, momentum, residual depth and parts of the receipt. D3 requires a lossless, canonical encoding of sign, class, binary exponent and integer significand at the declared `numeric_limits<long double>::digits` precision. Retain legal signed zeros where they matter. Reject unsupported radix, precision, range and nonfinite physical fields. Round-trip subnormal and adjacent representable values on the supported ABI. Hash canonical values without native padding. A regenerated orbit mesh must reproduce every canonical node and link; otherwise store the mesh once and reference its ID. A double cast can move the next event across a cut.

For particle metadata, serialize the immutable catalog or its verified content hash and **one current dynamic record per live particle ID from its owner**. On load check for missing, duplicate, orphaned and wrong-segment records globally. A replicated descriptor on rank zero can have stale dynamic fields when another rank owns the particle. The format must distinguish global particle identity from the local pointer, rank and array offset.

## 3. Implementation order and deliverables

| Work package | Change | Done when |
|---|---|---|
| B10.1 Trace and freeze | Inventory `amps_time_step()`, actual particle mover, both wave-driver routes, checkpoint capability, source resets before/after reduction, and PIC/host clocks. Capture baseline B6–B9 evidence, both selected ownership modes, build macros, current guard failures and a reviewed fixture/observable manifest. | A trace explains who produces, consumes and clears each source and which state carries across a cut. Record distinct failures for absent B9 state, geometry admission and unsupported builds where reachable. Historical B6 two-rank stale-source and pre-publication ledger evidence stays attributable to its original revision. |
| B10.2 Own continuation state | Using the B10.1 inventory and approved D1–D6, refactor the existing opt-in B9 selection into lifetime-managed state with immutable configuration and owner-local histories. Expose committed generation and pending work. Split fixture creation, owner binding and seeding. Build a resume role that installs compatible runtime services, including the deterministic no-injection selector, before load. | Uninterrupted B9N01, its refusals and exact-layout readbacks retain the reviewed behavior. Fresh and resume paths reach the same FTE-Dmumu and wave callbacks. A resume cannot seed particles, reset evolved waves, replay a source event or overwrite the restored boundary cache. |
| B10.3 Add collective persistence | Extend format and layout dispatch for the stationary registered owner. Bind B9 metadata to the same atomic container as particles and waves. Validate counts, section sizes, version, unique IDs, per-rank agreement, grid, geometry, copies of derived data and eligible resource bounds. Stage **all** allocations, tables and registrations before the collective vote. Commit B9 state with the existing non-failing publication operations. | Legacy schema-5 accepted files follow their original route. Old or foreign images requested as B9 are rejected before mutation. A failed save preserves a previous valid destination. A late rank-local preparation failure preserves particles, cached owners, ledgers, RNG and caller's completed-step output everywhere. |
| B10.4 Qualify host transactions | Implement three fresh native roles and an independent comparator. Trace first post-load reads, the next actual stochastic transition and every post-cut wave publication. Add the historical source-lifetime case and a persistent one-shot request case below. | Both representations satisfy the cut and final state equalities for all three roles in §4 and the independent payment/rate checks. Read decoded physical values from live PIC and wave storage. |
| B10.5 Qualify layouts and negative controls | Run the layout matrix in §5, rebuild isolated mutants from the same source, execute semantic corruption with valid CRC and collect complete subprocess receipts. Record runtime and peak memory. | Each planted defect triggers its named check. Layout evidence includes independent nonzero owners and actual worker participation. All mandatory comparisons have finite operands and sufficient sensitivity. |
| B10.6 Integrate and report | Register the full one-/two-rank MPI-only triplet matrix and source/codec suite in the nightly SEP routine. Extend the existing weekly native-controls job for the OpenMP comparisons and compiled mutants as specified in §§5–6. Record build hashes, controls, measured costs and separate verdicts in STATUS and the roadmap. | The orchestrator checks every required tuple and comparison on clean inputs. Predecessor suites pass on the combined tree. The exit record in §6 identifies open physical or execution gates. |

## 4. Reproducible experiments and oracles

**Primary cut.** Start from the B9 short coupled fixture, 16 segments, interior segment 10, 96 represented proton records, 1 J active magnetic seed, a 5 nT field, a 10¹⁵ m³ cell and wave-frame speed 2×10⁶ m/s. Use the existing B9 number density, particle masses/charges, node weights and declared campaign seed. Use two 100 s steps with a checkpoint after the first. With the 10⁹ m target segment and particles initialized at its center, the maximum along-line speed is bounded by `v′ + v_A < 2.06×10⁶ m/s`. Travel in 200 s is below 4.12×10⁸ m. Freeze actual coordinate and face margins, event counts/visibility and density/volume readbacks during preflight. The previous forward, aligned two-rank B9 trace had 92 then 118 events in both representations. These counts identify an exercised test input. Independent equations and direct native measurements supply the physics checks. [B9 fixture implementation](../../util/sep_b9_native_validation.cpp) · [B9 evidence](../../STATUS.md)

1. **Continuous (C).** A fresh process seeds once, advances both steps without invoking save or load, and records independent, read-only observations of the cut and final states. The observation includes the RNG state and cached variate and consumes no random draws.
2. **Write and continue (W).** A second process starts with the same deck and seed. After step 1, observe the live state immediately before and immediately after the collective save, with no intervening host step. Record the checkpoint size, hash, committed epoch and writer layout. Continue in that process from memory through step 2 and record its trajectory and final state. Write the final observations separately and verify the cut file still has its original digest.
3. **Resume (R).** A third process receives only the immutable deck/startup inputs and the cut file. Observe the restored live state before the first advance. Run step 2 and record its rates, link sequence, bin work and final state. The external comparator requires byte-for-byte equality of the canonical semantic fields defined below, within each fixed-layout triplet: `C.cut = W.pre_save = W.post_save = R.loaded` and `C.final = W.final = R.final`. Require equal post-cut stochastic and publication histories across all three arms. Read the bytes independently from live owners and PIC records at each observation. The writer checks for perturbations caused by saving, even those first visible on the next draw. Each role uses the same executable in a separate directory. The external runner keeps the comparison transcripts out of the reader's inputs. A missing comparison or role, wrong file digest, timeout or unrelated process failure is an infrastructure error. A measured state or trajectory mismatch is FAIL.
4. **Discriminate stale rates.** Replay the first resumed hazard twice with the independent B9 oracle at the *same* ID, momentum, pitch node, mesh and host clock. Vary only the input waves. Define `m = |λ_seed − λ_cut|/λ_cut` for a positive observed link or total hazard (host s⁻¹). Compare the native rate to the cut-wave replay at `1e-13` relative and require exact zero for an inaccessible link. At a fixed node the integrated rate is proportional to branch magnetic energy. The predecessor's 1 J seed evolved to 0.9999881099207599 J at the cut, giving `m = 1.18902e-5`, about 1.19×10⁸ arithmetic allowances. The raw rates at steps 1 and 2 also reflect a change of pitch and cannot isolate the stale-wave effect. For resolved storage, preflight a live particle, node, outgoing link and resonant bin with `m ≥ 1e3 × 1e-13 = 1e-10` on the **quantity the native test reads**. If the native readback is the sum of both outgoing rates, require that margin on the sum as well. Bin 33 changed by 3.18×10⁻⁴ relative to its cut energy in the B9 trace and is a starting point for locating a witness. Freeze the selected ID, node, bin, both predictions and margin for each scored configuration before running the stale-rate mutant. An absent sensitive witness leaves this gate open. [B9 independent rate oracle](../../test/b9/legacy_exchange_oracle.h)
5. **Score the signed ledger.** Let `ΔKᵢ` be the plasma-frame kinetic change per physical proton, computed independently from its two native velocities by the rationalized relation `K = p²c²/(E+mc²)`. At fixed wave-frame momentum, `ΔKᵢ = γ_A v_A p′ᵢ Δμᵢ` per link. The represented work on its resonant bin is `ΔE_B,j = −wᵢ ΔKᵢ/2`. Compare each owner's measured before/after magnetic energy with the sum of its link payments and require `Σᵢ wᵢ ΔKᵢ + 2 Σⱼ ΔE_B,j − H = 0` within the frozen allowance. Here `H` is the signed external holding energy in a frozen arm and zero for closed coupled runs. Freeze the B9 operand-scaled roundoff formula, evaluate it from independently read energies and weights, and require exact integer counts and exact zero for inactive bins/branches where no link contributed. Score every step and each active bin. Report energies in J, rates in host s⁻¹ and noise-free pathwise comparisons. Keep a frozen-wave and an exchange-off control.
6. **Exercise state that can otherwise pass by coincidence.** Include a cut with nonzero residual optical depth and a subsequent event sensitive to resetting it, the exact resolved edge on both pitch sides from B9, an initially inaccessible gap occupant, and both propagation signs with line-orientation coverage. On the primary 16-segment line the native two-rank decomposition assigns segments 0–7 to rank 0 and 8–15 to rank 1. Segment 10 already exercises the non-root owner. Add a separate successful triplet for each representation with active particles in segments 3 and 10, reusing the geometry of B9's peer-refusal fixture. Use feasible exchanges, distinct stable IDs and nonzero committed contributions on **both** owners. Freeze the observed owner map, per-owner IDs, counts, work, active wave values and cut readbacks before mutation scoring. Compare each owner before summing. The deliberate B9 peer veto remains a failure-atomicity test. Retain the fixed B9 energy and occupancy constraints in every arm. [Native segment assignment](../../../src/pic/field_line_parallel.cpp)
7. **Test source lifetime twice.** Give the stationary registered checkpoint variant an explicit historical-manager submode with B9 state absent. Bind the B6 observer only for readback and recreate its observation buffers on resume. In this submode, reuse the signed B6 fixtures and read raw `G±`, reduced source, and ledger at the documented stage on each rank. After a nonzero first interval, use B6’s native removal of the two fixture particles exactly once at the same between-step point in the continuous and writer arms. Save after removal and before the next step. The reader restores an empty population with a consumed generation and supplies zero fresh exposure. Require zero new reduced source and exactly zero corresponding new payment on every replica. In the B9 prescribed path keep the recipient alive across the cut. B9N01 currently deletes the prescribed recipient to exercise an empty interval. Bind the request to an ID and interval with the D1 consumed marker, consume it only at successful publication, and score zero work with the same resident particle on the next step, including a zero receipt and unchanged magnetic energy and velocity. Streaming displacement may continue. A rejected request must leave the marker unconsumed. Keep the B6 historical diagnostic and B9 exchange verdicts distinguishable in the report.

A fresh-process comparison can reproduce a shared physics error. The comparator must also independently read masked/canonical state directly from the native owners and PIC buffer, compute hazard and energy readback, and validate exactly-once counts. Use the checkpoint's full-file CRC to detect corruption. Establish same-layout exact equality of the **semantic** continuation fields at the cut and in the subsequent trajectory, including stochastic keys, counters, accepted interval, next mark/state, owner spectrum and optical depth. For mathematical reductions whose evaluation order changes across MPI layouts, sort owner contributions by stable physical keys for comparison and freeze an operand-based floating-point bound for the native reduction. Do not use a global statistical tolerance for deterministic persistence. Raw images may include layout identity, rank-local generator state, or list ordering; retain file hashes and name every canonicalization. In particular, fixed-layout common-state validation in schema 5 does not compare every legacy segment wave replica. Compare the named physical replica fields explicitly before save and on the detached load image. A CRC-valid non-owner replica perturbation must fail even if global particle and energy totals agree.

## 5. Layouts, refusals and regression matrix

| Run | Required evidence |
|---|---|
| CPU MPI-only, 1 and 2 ranks, one worker | Run all three roles with matching layout per triplet for each representation. Compare the two continuous trajectories in canonical physical coordinates across rank counts. Verify owner uniqueness, wave replicas, rank-local counters, clocks and exact per-ID stochastic histories. Test a changed-rank load separately for its declared refusal. |
| CPU with worker parallelism | Under D4 extend the weekly `sep-legacy-native-controls` runner with uninterrupted B10 comparisons on one/two ranks and one/two OpenMP workers for both representations. Reuse its `openmp` build (`amps-openmp`) and record the same executable hash with each case. Record compiled PIC mover backend and actual worker IDs from populated work units. Exercise the declared save/load refusal on the hybrid build, including one worker, and verify the live state after refusal. A later threaded restart claim requires quiescent capture of every operative worker RNG/seed and cached normal, or evidence a particular resource cannot affect the admitted path, followed by successful triplets in the admitted layouts. The shared RNG includes per-thread engines and `rndLastSeedArray`. [Weekly build and campaign driver](../../test/run_legacy_native_controls.py) |
| Failure atomicity | Reject a save with an open host window, a nonempty B9 queue on just one rank, unjoined moving lists, or a drained but uncommitted failed generation. Try a CRC-damaged file, CRC-valid duplicate/orphan ID, wrong branch/grid or mode, inconsistent derived energy, invalid index or depth, incompatible topology/purpose/ABI, a missing required B9 section and a late allocation/preparation veto on the particle owner. Require the specific reason, common status, original file or pre-load live state hash, unchanged continuation counter, and successful subsequent valid load. |
| Compatibility | Re-run ordinary production refusal for unqualified active legacy physics and the live four-spectrum owner guard. Exercise existing fixed/operator CP05O/OF and reduced-material CP05C/F cases, including material repartition and corrupt-file regressions on their supported configurations. Exercise existing schema-5 golden/previous-writer files if available, otherwise generate a genuine baseline file with the pinned predecessor. Keep schema and layout dispatch explicit. |

Plant each defect in an isolated **implementation** build. Use the unmodified independent observer. Record the exact edit/digest, executable hash, first detecting field and failing status.

| Planted defect | Detecting witness |
|---|---|
| Reset residual optical depth or an RNG counter on load | Exact per-ID cut readback and changed first post-cut event/history in an admitted sensitive case. |
| Advance an operative RNG counter in live memory immediately after serializing the valid cut | The writer's post-save state differs from its pre-save state and the continuous cut, even when the reader restores a correct image. Identify the affected stream and its next use in the writer trajectory. |
| Decode a rounded velocity to choose the edge node, or shift a bin | Orbit-specific node and adjacent-bin work in the resolved edge fixture. |
| Restore the original seed spectrum, or reuse a pre-cut coefficient | Non-degenerate same-node hazard replay and owner-bin readback on the resumed step. |
| Replay a consumed request or retain a non-owner's consumed historical source | Same-recipient zero-drive interval or B6 raw/reduced source audit, with zero expected owner payment. |
| Count replicated work twice or restore rank-zero particle metadata for all owners | Unique-owner ledger and non-root particle's cut state. Exercise both MPI owners with nonzero contributions. |
| Lose the magnetic factor two, apply statistical weight twice, or swap branch signs | Independent absolute particle work, per-branch/bin magnetic J and inactive-branch exact-zero check. Reuse a predecessor mutant only if the linked B10 observable is actually exercised. |
| Publish a prepared particle or wave before the final vote | Inject a late peer veto, compare independent live before/after state on all ranks and verify that a subsequent valid restore succeeds. |

## 6. Deliverables, execution tiers and exit record

Proposed source locations are the existing exchange owner and checkpoint codec, a small descriptor under `srcSEP/util`, a versioned input/oracle under `srcSEP/validation/physics`, and a fresh-process runner under `srcSEP/test`. Reserve a registry ID after collision review. Use a dedicated input role for the linked runner and propose `test-b10-legacy-workflow` for the source target. Expose the representation through the existing native flags `--turbulence-model integrated|wave-number-resolved` with the matching `--turbulence-source self-consistent-integrated|self-consistent-spectral`, `--particle-mover fte-dmumu`, analytical shock configuration and disabled historical coupling. The input protocol supplies role, fixture version/hash, cut step, terminal step, seed and checkpoint path. Verify the applied runtime values from the native host. Example command shapes for the future runner are

```sh
make -C srcSEP test-b6-legacy-reference test-b7-legacy-transport test-b8-legacy-rates test-b9-legacy-exchange
make -C srcSEP test-material-checkpoint-unit test-stage7-checkpoint-unit
# B10 source and native commands
make -C srcSEP test-b10-legacy-workflow
python3 -B srcSEP/test/run_b10_legacy_workflow.py --amps /path/to/amps \
  --build-revision REV --ranks 1 2 --workers 1 --output-dir /fresh/b10
```

Run the combined B6–B9 native witnesses, guards, applicable mutations, CV06–CV12 and affected checkpoint regressions on the final builds. Keep exact CLI/registry checks if modifying startup contracts. Store under `test_output/srcSEP/<fresh-campaign>/` a manifest binding each role to its source revision/overlay, compiler, executable SHA-256, MPI/worker build settings, input and checkpoint hashes, seeds, owner map, decoded SI traces, before/after images, wall time, peak memory, result and exit code. A native PASS from just the writer or reader cannot establish continuation.

**Automatic testing.** In the change that adds each scored case, register the source/codec tests, source-level mutations and the full one-/two-rank MPI-only matrix in the nightly SEP orchestrator. Every positive restart fixture runs continuous/write-and-continue/resume triplets for each required layout and representation. The primary cut takes 12 process launches (three roles × two representations × two layouts). Continuing the writer adds a host step within each writer process. Freeze the expected role and case tuples, including the separate two-owner cases and refusal controls. The results reader must reject missing or duplicate roles, stale build identities, unexpected skips and absent cut, final or trajectory comparisons. Exercise the reader with a missing resume role and a writer missing its final observation. Run the actual orchestrator step from a clean checkout. Record elapsed time including native startup, I/O and MPI launch, plus peak memory. Independent triplets can share an eight-slot allocation. Run compiled native defect builds and the §5 OpenMP cases in the existing weekly native-controls job and check that its result propagates. Existing automated predecessor jobs can supply evidence when they run on the qualified revision/build with the required inputs. Only unscored sizing pilots can stay manual. [SEP testing rules](../../AGENTS.md) · [Nightly SEP orchestrator](../../../tools/sep_test_orchestrator.py) · [Weekly long runner](../../../utility/nightly/runners.long.json)

**Exit per representation.** Record baseline and build identity, actual host and supported layouts, state/codec and refusal verdicts, next-rate and ledger residuals, exact trajectory outcome, predecessor status and nightly coverage. PASS requires evaluated positive and negative criteria. A measured mismatch is FAIL, a broken build/launcher/parser is ERROR, and a missing capability or required predecessor is SKIP with its name. Publish a bounded workflow/restart result while the formal B9 feedback prerequisite remains open. The B11 handoff identifies the admitted operator, host and restart boundary, raw comparison artifacts and outstanding physics limits.

## 7. Implementation evidence

The review freeze is recorded in
[`test/b10/restart_fixture.json`](../../test/b10/restart_fixture.json).
The nominal two-rank preflight read the independent B9 rate at stable ID
90010, segment 10, before the second host interval and recorded both
outgoing bins, the pitch index, and the predictions for seed and cut
magnetic energies. The seed and cut predictions use the same node and
clock. The matrix checks those operands in every coupled triplet with
the original `1e-13` relative rate allowance. The two-owner preflight
also freezes all 16 segment assignments and each active rank's ID
roster, cut energies and signed magnetic work. The nominal observation
and the independent same-node replay serve different checks.

The review adds a CRC-valid schema-6 numeric-format probe alongside the
envelope ABI probe. Missing history, orphan history, negative depth and
incompatible grid each have their own refusal. The writer fault advances
the live particle Dmumu stream after publication. The restored-request
fault drops the consumed bit and must show the altered bit before the
second host interval refuses. The runner retains the available state
comparisons after a failed role and treats a changed checkpoint hash
as ERROR.

On the review build, the 36 nominal triplets, 90 refusals and all three
orchestrator receipt checks passed. The B10-only weekly driver passed
68 checks, including all 36 fault cases and the schema-5 and OpenMP
controls. The operative RNG fault advanced all 96 live Dmumu streams in
each of the four cases. The lost-consumed-marker control exposed the
wrong restored bit in all eight prescribed growth and damping cases,
and the following interval refused before making a second payment.
[Review build and native results](../../../test_output/srcSEP/b10-review-fixes.N6tWcb/native/results.json) ·
[Weekly fault results](../../../test_output/srcSEP/b10-review-fixes.N6tWcb/weekly/summary.json)

Schema 6 carries the B9 branch-frame contract, exact orbit and clock state
and single-use transfer identity. Its B6 submode carries the historical
wave owner, source lifecycle and stationary geometry. The fixed and
reduced-material paths retain their schema-5 codec. Decode validates the
registered geometry, magnetic flux, native phase, and owner-record join
before constructing the replacement population. The last owner veto
precedes the publication of that population and its wave/RNG state.

The source and native nightly steps passed 127 checks on the MPI-only
CPU build. The 36 triplets use 108 processes. The 86 refusal cases
include open host windows, a queue pending only on the active non-root
owner, unjoined mover lists and a drained but uncommitted generation.
The reader also refuses changes to the orbit, grid, branch, topology,
run purpose, ABI and derived wave data, including a CRC-valid change to
only the non-owning replica. The damaged-CRC and CRC-valid incompatible
ABI images both exercise the existing envelope-level error. Each of the
66 load refusal cases recovers
the valid original cut in the same process and compares its decoded
state on every rank. The source test covers exact floating-point
encoding and detects a planted binary64 conversion.
[Nightly verdicts](../../../test_output/srcSEP/b10-remaining-nightly-final/run_all_test.json) ·
[Build identity](../../../test_output/srcSEP/b10-remaining-nightly-final/build-identity.json) ·
[Reader and resumed-state metrics](../../../test_output/srcSEP/b10-remaining-nightly-final/reader-and-metrics.json)

The registered weekly runner passed all 114 checks, including the B7 and
B9 predecessor controls. The eight B10 OpenMP cases exercise actual
workers and check checkpoint refusal on the hybrid build. Eight B10
fault builds passed 28 detection cases. The controls cover writer RNG,
reset optical depth, stale wave rates, replayed prescribed work,
publication before a veto, rounded edge selection, lost non-root
particle history and doubled magnetic payment. The rounded-edge control
observes an incorrect restored node on both pitch sides before the B9
orbit guard fires. The doubled payment produces a `4.39e-5 J` residual
in the independent kinetic and magnetic ledger.
[Weekly verdicts](../../../test_output/srcSEP/b10-remaining-weekly-orchestrated/run_all_test.json) ·
[Build and case details](../../../test_output/srcSEP/b10-remaining-weekly-orchestrated/legacy-native-controls/summary.json)

The 7 December worker fixture assigns occupied segments cyclically to
the actual OpenMP team. The native joined transaction records each stable
particle key and its worker. The fixture checks assignment against the
segment schedule and uses the normal owner reduction to verify complete,
unique coverage and a matching physical history. All eight layouts and
both cross-layout comparisons passed under ordinary launch settings.
The production dynamic scheduler remains covered by the separate B9
OpenMP cases. [Worker-layout report](../../../test_output/srcSEP/track-b-development.7GnZxHBO/b10-openmp/results.json)

Six previous-writer cases restore schema-5 checkpoints from the pinned
`1b0921d` build on one and two ranks. Each comparison requires an
unchanged cut hash and byte-identical final state from the current
operator reader.
[One rank](../../../test_output/srcSEP/b10-remaining-weekly-orchestrated/legacy-native-controls/b10-schema5-n1/summary.json) ·
[Two ranks](../../../test_output/srcSEP/b10-remaining-weekly-orchestrated/legacy-native-controls/b10-schema5-n2/summary.json)

**Accepted restart verdict, 7 December 2026.** Both representations
pass the stationary analytic proton restart test with the original
MPI owner map, on one and two ranks with one worker. The owner approved
recording the 126 native checks and 15 physical layout comparisons.
The OpenMP result verifies uninterrupted trajectories and the typed
checkpoint refusal. B9's powered feedback and refusal-probability
gates remain prerequisites for formal B10 closure.
[Fixed-layout restart report](../../../test_output/srcSEP/track-b-development.7GnZxHBO/b10_legacy_workflow/results.json)

The full prescribed-material compatibility campaign passed 58 process
checks across Parker, FTE-Dmumu and FTE-MFP, including changed MPI rank
count, changing geometry, corrupt files and preparation vetoes. The
Stage 7 CPU MPI fixtures passed all 23 process checks with audited PIC
dependencies. The latest B10-linked build passed the B6–B9 native
regression and the three fresh-process CP05F cases. All 150 B9 CSVs matched the signed
predecessor byte for byte. [Material runner](../../../test_output/srcSEP/b10-material-regression/run_all_test.json) ·
[Stage 7 compatibility](../../../test_output/srcSEP/b10-remaining-stage7-final/summary.json) ·
[B6–B9 and CP05F regressions](../../../test_output/srcSEP/b10-remaining-regressions/run_all_test.json) ·
[B9 trace comparison](../../../test_output/srcSEP/b10-remaining-regressions/b9-trace-comparison.json)
