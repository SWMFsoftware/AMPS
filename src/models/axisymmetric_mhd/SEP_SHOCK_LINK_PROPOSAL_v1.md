# Linking the axisymmetric MHD solver to the SEP particle model: a shock source that runs inside the SEP model and hands over to a ballistic shock

**Proposal for the owner's decision · Draft 1.1 · 27 December 2026**

**Status: written at the owner's request of 26 December 2026. Nothing in it is implemented and nothing in it is authorized. It changes no code, no gate, no row and no earlier document.**

- The parent proposal `AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md` (draft 3.1, SHA-256 `f61e8633e5ffbb66e20f2da64e1d6a9f64e8b03b567ba9b81d270d715e19b88b`) is not changed. Section 2.4 lists where this proposal departs from it.
- Design A (`DESIGN_A_CORONAL_SHOCK_PROPOSAL_v5_1.md`) is not changed. Its §4.7, the shock record and its continuation, is the starting point of sections 3.4 and 3.6 here.
- Stage B of the library is EXPERIMENTAL and not qualified (STATUS). Nothing here changes that.
- Draft 1.1 changes the build only, on the owner's suggestion of 27 December 2026: the build paragraph of section 3.8, the new section 3.9, test LT16 and decision LK-12. Draft 1.0 is of 26 December 2026.
- File and line references were read on 26 December 2026. Those on the particle side come from a read-only survey of `srcSEP/` and `src/models/sep_corona_swcme/`; the ones this proposal rests on were read again in the source.
- Numbers about the computed shock come from the stored tables of the formal run of record, job `amhd-stage-b.kVHLOclh`, read without change (`tracks/surfaces.tsv` of the cases `localized-mid`, `localized-fine` and `localized-finer`). The two scripts that read them, and their outputs, are in `test_output/axisymmetric_mhd/amhd-link-proposal.twO2OUL7/`.

## 1. The idea, and the short answer

**The idea as the owner gave it.**

1. Make the MHD solver an object.
2. Let the SEP model advance that object to obtain the shock.
3. Read the location and the properties of the shock from the object until the shock reaches 20 to 30 solar radii.
4. Then release the object and continue with a ballistic shock.

**Short answer.** The idea is sound, and most of its parts exist already on one side or the other. The particle side already has a shock front in two phases, a coronal history and an outer law, with a hand-over between them at 20 R☉ in its shipped example, and the outer law is ballistic when its drag is zero. The MHD solver is already an object that can be created, advanced, saved and restored. What is missing is the piece between them. Six refinements are proposed.

| | The idea as given | Proposed refinement | Why |
|---|---|---|---|
| R1 | Convert the solver into an object | Keep the solver as it is; it is an object already. Add one object above it for a whole shock run: deck, mesh, problem, solver, tracker and hand-over. This proposal calls it the **shock source**. | Section 2.1 |
| R2 | The SEP model advances the solver | It does, but before the first particle step and in one pass up to the hand-over, not step by step beside the particles | The particle side's front needs the whole coronal history when it is created; the tracker needs later outputs for its speeds; a serial solver would hold every MPI rank at every step (section 3.3) |
| R3 | Read location and properties from the object | The SEP model reads a sealed **shock history** that the object produces, never the object itself. In the first stage it takes the motion of the front from the MHD and computes the jump itself, as it does today. | The measured jump is missing low in the corona, the motion is not (section 2.2); the particle side keeps one ambient (section 3.5) |
| R4 | Until 20 to 30 R☉ | One hand-over time for the whole front, when the nose crosses a declared radius: 20 R☉ as the primary value, 30 R☉ as a sensitivity case. The MHD run goes on past it, so that the continuation is tested against it. | Section 3.6 |
| R5 | Continue with a ballistic shock | Use the outer law the particle side already has, the quadratic-drag law, which is ballistic for zero drag; continue every direction of the front with it | It exists and is tested; position and speed are then continuous in every direction |
| R6 | Deallocate the object | Release the solver once the history is sealed. Keep the history, a few megabytes, in memory and on disk. A restart or a second particle run reads the history and never needs the solver. | Section 3.7 |

The decisions asked of the owner, LK-01 to LK-12, are in section 8.

## 2. What exists today

### 2.1 The MHD library

| Piece | Where | What it does |
|---|---|---|
| Solver object | `include/amps_mhd/meridian_solver.hpp`, class `MeridianSolver` | `Create`, `AdvanceTo(time_s)`, `StepToward`, `Snapshot`, `Restore`. Movable, owns its state. Several can live in one process; the matched columns already run that way (`StepLockstep`). A restored run continues bit for bit. |
| Tracker | `analysis/include/amps_mhd/analysis/meridian_tracker.hpp`, class `MeridianTracker` | `Detect` finds the front in one output: radius, normal, the states on both sides, a status per column. `Complete` adds the speeds and the jump tests; it needs the neighbouring outputs in time (up to three on each side). |
| Recorder | `include/amps_mhd/meridian_series.hpp`, class `MeridianSeriesRecorder` | `Append` after each output, `Publish` at the end: completes the tracks, writes `tracks/surfaces.tsv` and seals the archive on disk. |
| Ideal jump | `analysis/include/amps_mhd/analysis/ideal_jump.hpp`, `SolveFastJump` | The fast-shock jump for an upstream state and a shock speed. |
| Problem | `problems/solar/`, deck `examples/solar-cap-1.in` | The verification wind from 2.5 to 50 R☉ with a smooth drive over a cap. |
| Build | `CMakeLists.txt` | Static libraries, C++17, serial. One process-wide table of face solvers, filled at start and read afterwards. |

Not there:
- an object for a whole run (the application `amhd-run` does that work in its `main`);
- a shock history in memory (the tracks exist only inside the recorder, and only after `Publish`);
- completion of the tracks while the run goes on;
- a hand-over;
- any link to AMPS.

### 2.2 What the solver gives for the shock

The deck of the campaign drives a shock by a pulse of 3,600 s at the inner boundary, at full strength within 25° of the axis and falling to zero at 45°. In the run of record the nose moves as follows (1,024×256; the coarser mesh gives the same radii).

| Time [s] | 600 | 1,800 | 3,000 | 4,200 | 5,400 | 7,200 | 9,000 | 10,800 |
|---|---|---|---|---|---|---|---|---|
| Nose radius [R☉] | 2.7 | 4.3 | 6.7 | 9.7 | 12.6 | 16.9 | 21.0 | 24.9 |
| Speed of the front at the nose [km/s] | 460 | 1,080 | 1,640 | 1,720 | 1,700 | 1,620 | 1,540 | 1,490 |

- The nose crosses 10 R☉ at 4,380 s and 20 R☉ at 8,580 s, on 512×128 and on 1,024×256 alike.
- It does not reach 30 R☉: the run stops at 10,800 s with the nose at 24.9 R☉. At its last speed it would need about 2,400 s more.
- The front is not a sphere. At 10,800 s it is at 24.9 R☉ on the axis, 22.7 R☉ at 35° and 19.0 R☉ at 45°. Along the ray it moves at 1,490, 1,350 and 1,200 km/s there; along its own normal at 1,490, 1,150 and 720 km/s. On the flank the front is strongly inclined to the ray.

**Where the tracker gives the full state of the shock.** A column has the full state (both sides measured, compression, obliquity) only where the tracker's status is `resolved`.

| Mesh | Wall time of the case | Memory | First full state at the nose | Outputs with full state at the nose | At 25° |
|---|---|---|---|---|---|
| 512×128 | 26 min | not measured | 8,340 s, nose at 19.6 R☉ | 38 of 156 | never |
| 1,024×256 | 2.4 h | 0.95 GiB | 3,840 s, nose at 8.8 R☉ | 117 of 162 | from 4,800 s, 11.0 R☉ |
| 2,048×512 | 13.2 h | 2.1 GiB | 2,760 s, nose at 6.2 R☉ | 125 of 164 | from 2,760 s, 6.2 R☉ |

- Wall times are those of the campaign cases, on one processor each, with the archive written every 60 s.
- Before the first full state the tracker still follows the front: it has a radius and a speed in most outputs. What it lacks is the state behind the front. The usual reason is `crosses_layer`: the cells the tracker needs for its fits reach into another layer close to the front.
- The accuracy between the two finest meshes is in STATUS: inside the core of the drive the compression agrees within 1.1% to 1.8% and the front speed within 0.6%; on the flank, at 35° to 45°, the compression differs by up to 3.0%, over the gate of 2%. The flank study showed that the compression implied by the front's own motion agrees to 0.4% there.

**Two conclusions for the link.**
1. The motion of the front is robust: the same on two meshes, available from the first minutes.
2. The measured state behind the front is the weak part: missing below 6 to 20 R☉ depending on the mesh, and less accurate on the flank. That is the region where particle acceleration is strongest.

### 2.3 The particle side

`srcSEP` has four ways to get a shock (`srcSEP/sep.h:152`, `srcSEP/util/sep_background_runtime.cpp:60`).

| Shock model | Shape | Motion | Jump | Selected by |
|---|---|---|---|---|
| Analytic (`shock_analytical_model.cpp`) | Sphere about the origin | Fixed table of speed against radius | Fixed law of compression against radius | default |
| SWCME 1-D (`adapters/swcme1d_adapter.cpp`) | Sphere | Ballistic, drag-based or data-driven | Its own Rankine–Hugoniot solver | `--shock-model swcme1d` |
| Reduced shock front (`adapters/reduced_shock_background_adapter.cpp`) | Cap of fixed width about a direction, or a sphere | A coronal history, then an outer law | Rankine–Hugoniot at each point of the front, from the model's own ambient | `--reduced-shock-event <file>` |
| SWMF | From the coupled MHD | From the coupled MHD | From the coupled MHD | coupled build |

The reduced shock front is the one that fits the idea. It is the class `SEP::CoronaSwcme::ShockFront::Provider` of `src/models/sep_corona_swcme/shock_front/provider.h`.

- **Two phases, with a hand-over.** Up to the hand-over time the front follows a coronal history; after it, `EvaluateQuadraticDrag`. With a drag of zero that law is ballistic: radius = hand-over radius + hand-over speed × elapsed time (`provider.cpp`, `EvaluateQuadraticDrag`). The hand-over is recorded in a `HandoffReceipt` with the mismatch of position and speed. The shipped example hands over at 20 R☉ (`srcSEP/examples/reduced-shock/positive_1au.event`: `handoff.apex_radius_m = 13914000000`, `handoff.outer_model = quadratic-drag`).
- **The coronal history can be data.** The history models are constant speed, a smooth pulse, a fitted quadratic and tabulated knots of time and radius (`HistoryModel::DataDrivenPchip`, schemas v1.3 and v1.4).
- **The jump is computed, not read.** `EvaluateLocalJump(upstream, normal, normal speed, ...)` solves the fast-shock jump at each point of the front from the provider's own ambient (a PFSS and Parker model) and the front's normal speed. It returns a status as well: sub-fast, solved fast shock, and others.
- **It is asked by direction or position and time,** in any order of time: `EvaluateRay(direction, t)`, `EvaluateFrontPoint(position, t)`, `Sphere(t)`, `Prepare(t, generation)`. When it is created it already searches the whole declared time interval for the hand-over and the end.
- **Frame and units.** SI; heliocentric inertial Cartesian frame (`run.coordinate_frame = HCI`); the direction of the front is a unit vector `geometry.direction_hci`; time is elapsed SI seconds from a declared UTC epoch.
- **Parallel runs.** The provider has no MPI. Every rank builds the same provider from the same bytes, and the ranks check that they agree.
- **Restart.** Only the clock and the hand-over are stored; the model rebuilds the rest.

Limits of the reduced shock front today:
- The shape is a cap of fixed width, or a sphere, driven by one radius history. A front given as radius against angle needs a new geometry model.
- With the tabulated history of schema v1.4 the code refuses native particles: "the tabulated cap is available for front diagnostics; native particle source and boundary are unqualified" (`RequireNativeParticleFront`, `reduced_shock_background_adapter.cpp`).
- It has no gas behind the front, and it serves one field line.

The time loop of `srcSEP` has a place where a provider is prepared before each particle step (`srcSEP/main.cpp`, before `amps_time_step()`). `srcSEP` is built by make, with C++17, and takes the models of `src/models/` as objects into one archive (`srcSEP/makefile`).

### 2.4 What earlier decisions say

The idea departs from the following. Each needs the owner's decision before any code.

| Document | What it says | Departure |
|---|---|---|
| Parent proposal, §14 | "Stage 4 may only read sealed files after the solver exits. ... The consumer must neither link the MHD evolution library nor start it" | The SEP model would start the solver |
| Parent proposal, §3.5 | "Exclude ... default AMPS linkage, MPI evolution, live background publication, application readers and event use" | An optional AMPS build would link the solver |
| Parent proposal, Appendix D | "Do not import solver headers into a particle mover" | Kept: see below |
| DECISIONS item 20, term 6 | Serial only, no AMPS linkage, no SEP reader or particles, no event use | AMPS linkage and a reader |
| Design A, §4.7 and DA-11 | The shock record is written offline; reading it from `sep_corona_swcme` needs its own decision | This proposal asks for that decision |
| `src/models/sep_corona_swcme/docs/CROSS_RAY_EVOLUTION_SCOPE.md` | "Do not introduce an MHD runtime"; no AMPS linkage of the library is authorized | An MHD runtime at start-up |
| `srcSEP/AGENTS.md` | Every particle step consumes one immutable background snapshot; no silent fallback or extrapolation | Kept: see below |

What these rules protect, and how the refined design keeps it:

| What the rule protects | How it is kept |
|---|---|
| Every particle run sees the same plasma, byte for byte | The particle side reads only the sealed shock history. A run that computes it and a run that reads it from disk must give identical fronts (test LT5). |
| The particles cannot change the plasma | The coupling is one way. The solver is released before the first particle step. |
| The particle movers know nothing of the solver | One adapter file is the only code of `srcSEP` that includes the header of the shock source. The header shows plain data only. |
| The normal AMPS build is free of the solver | The link is an option that is off unless asked for. A check of the link map shows that the normal build holds no solver symbol. |
| No silent fallback | Where the history has no front, the provider reports no front. Nothing is bridged or extrapolated. |

## 3. The proposed design

### 3.1 Overview

```text
start of the SEP run, one rank                      particle run, all ranks
--------------------------------                    -----------------------------------------
deck -> shock source                                reduced shock front (existing provider)
          mesh, problem, solver, tracker              coronal phase: the shock history
          advanced by the SEP model                   hand-over at the declared radius
          up to the hand-over and a little past       outer phase: drag law, ballistic for zero drag
          -> shock history, sealed and hashed  --->   jump: the provider's own, at each point
          solver released
```

### 3.2 The shock source

A new class in the MHD library, generic, with no knowledge of particles. Its header includes no solver header and shows plain data only.

```cpp
namespace AMPS::MHD {

// One direction of the front at one output.  SI units; components along
// (e_r, e_theta) of the solver frame, whose axis is the axis of the drive.
struct FrontSample {
  double time_s, theta_rad;
  double radius_m;                         // tracked radius of the front
  double normal_r, normal_theta;           // unit normal, toward upstream
  double radial_speed_m_s, normal_speed_m_s;
  int speed_fit;                           // centred or one-sided, and the outputs used
  int level;                               // 0 no front, 1 motion, 2 motion and upstream state, 3 both sides measured
  int reason;                              // the tracker's status where level < 3
  double upstream[8], downstream[8];       // (rho, p, v_r, v_theta, v_phi, B_r, B_theta, B_phi); NaN where absent
  double compression_measured;             // rho_2 / rho_1 of the measured states; NaN below level 3
  double compression_ideal;                // ideal fast jump for the upstream state and the speed; NaN below level 2
  double obliquity_rad;                    // of the upstream field; NaN below level 2
};

class ShockSource {
 public:
  static Result<ShockSource> Create(const ShockSourceConfig& config);  // deck, hand-over radius, overlap
  Status AdvanceTo(double time_s);         // forward only; the SEP model calls it
  double time_s() const;
  bool handover_reached() const;           // the nose has crossed the declared radius
  Result<ShockHistory> Seal();             // completes the tracks, fixes the hand-over, hashes
  void ReleaseSolver();                    // frees mesh, solver and tracker; the history stays
};

}  // namespace AMPS::MHD
```

This is a sketch of the interface, not its final text.

- **States:** created, advancing, hand-over reached, overlap complete, sealed, solver released. A call out of order is refused with a status.
- **Inside** it uses the solver, the tracker and the deck of the library as they are. It adds only the completion of the tracks while the run goes on: an output is final once three later outputs exist, which is 180 s at the stride of the campaign.
- **Long runs.** It can write the solver's restart record at a declared stride, so that an interrupted start-up continues and does not begin again.

### 3.3 Who advances it, and when

The SEP model advances it: an adapter in `srcSEP` calls `AdvanceTo` in a loop, reports progress, and stops when the hand-over and the overlap are complete. It does this once, at the start of the run, before the first particle step.

Advancing it step by step beside the particles is not proposed, for five reasons.

1. **The provider needs the whole coronal history when it is created.** It can be asked for any time in any order, and it searches the whole time interval for the hand-over at creation (section 2.3). A history that grows during the run does not fit it.
2. **The tracker needs later outputs.** The speed of the front at an output is fitted over up to three outputs on each side. For that centred fit a particle step at time t would have to wait for the MHD at t + 180 s in any case.
3. **Parallel runs.** The solver is serial. Beside the particles it would hold every rank at every step. At the start it holds them once; in the replay mode below it holds them not at all.
4. **Restart.** With the history sealed, a particle restart needs no solver state. Today's restart of the provider, the clock and the hand-over, stays as it is.
5. **Nothing is gained.** The coupling is one way, so the result is the same, and the total MHD work is the same.

**Two modes, one path on the particle side.**
- *Live:* rank 0 creates the shock source, advances it, seals the history, releases the solver, and sends the history's bytes and digest to the other ranks.
- *Replay:* the sealed history is read from disk. No solver is linked or started.
- A live run writes its history to disk. If a sealed history exists whose digest of deck, code and options matches, it is used and the solver is not run again. For production runs on many ranks the history is best made once, serially, and replayed.

The interface keeps `AdvanceTo` forward and in pieces, so an interleaved use stays possible later. It would need a new, forward-only kind of front on the particle side, and it is not part of this proposal.

### 3.4 What is read: the shock history

One table, in memory and on disk in the same form, versioned, every quantity with its SI unit. It follows Design A §4.7 and the columns `tracks/surfaces.tsv` already has.

- **Per run:** schema version; clock and epoch; the right-handed triad that maps solver components to the heliocentric inertial frame, with the axis of the drive along the declared direction of the front; digests of the deck, the source and the options; the hand-over record of section 3.6.
- **Per output and direction:** the `FrontSample` of section 3.2.
- **Levels.** Each sample says how much it holds.

| Level | Holds | Available in the run of record |
|---|---|---|
| 1, motion | Radius, normal, speed | Wherever the tracker follows a front that is not folded |
| 2, motion and upstream state | Level 1, the state ahead of the front, the ideal jump for it | Where the upstream fit exists |
| 3, both sides measured | Level 2 and the measured state behind the front | Where the tracker's status is `resolved` (table of section 2.2) |

- **The measured state is never replaced.** The parent proposal says in §13: "Never replace the simulated downstream plasma with a jump reconstruction." The ideal jump is stored beside the measured state, as the tracker does today, and never in its place.
- **Interpolation.** In angle: linear between the two nearest columns, without extrapolation (DECISIONS item 30, definition 6). In time: only within one track that is identified without a break. A gap stays a gap.
- **Support.** A mask of angles and times says where the history may be used. Outside it the provider reports no front.
- **Size.** About 15 MB for 181 outputs on 1,024×256 before any thinning.

### 3.5 Which jump the particles see

Two choices.

| | A. Motion from the MHD, jump from the provider (proposed first) | B. Motion and states from the MHD |
|---|---|---|
| What is handed over | Level 1: radius, normal, speed | Level 3 |
| The jump at the front | `EvaluateLocalJump` with the provider's ambient, as today | The MHD's measured states |
| Available from | The first minutes, on every mesh | 6 to 20 R☉ on the axis, depending on the mesh |
| Ambient | One: the provider's | Two, or the MHD ambient imported into the provider |
| Work on the particle side | A new source of the history; later a new geometry | A second ambient authority, which the documents of `sep_corona_swcme` exclude today |
| Weak point | The front moved in the MHD's wind, and the jump is computed in the provider's ambient. The two must agree where the shock runs. | Coverage and flank accuracy of the measured state |

Choice A is proposed for the first stage. Two checks come with it, reported at every run:
- the provider's compression against the MHD's measured compression wherever level 3 exists;
- the density, speed, field and fast speed of the two ambients along the axis from the first front to the hand-over.

**When the front counts as a shock.** In choice A the provider calls the front a fast shock as soon as it outruns the fast speed of the provider's ambient. The compression in the MHD may not have steepened into a shock by then. The history therefore marks the first output from which the MHD front counts as a shock, and gives the provider no front before it. Two criteria are possible, and the choice is decision LK-11:
- the ideal fast jump exists for the MHD's own upstream state and front speed, in an unbroken run of outputs (level 2);
- the tracker admits the front as a fast shock with both sides measured (level 3). This is stricter, and it moves the first shock on the axis out to 6 to 20 R☉, depending on the mesh.

The second check will not pass with the present deck against a coronal ambient. The wind of `solar-cap-1` is a verification wind that enters at 2.5 R☉ faster than the fast speed; a coronal ambient is slow and strongly magnetized there. Section 7 returns to this.

### 3.6 The hand-over

**One time for the whole front.** The hand-over time is the first output at which the tracked radius on the axis is at or beyond the declared radius. At that time every direction of the supported interval hands over at its own radius and speed. In the run of record, with 20 R☉, this is 8,580 s; the front then reaches from about 15 R☉ at 45° to 20 R☉ on the axis.

**Which radius.** 20 R☉ as the primary value and 30 R☉ as a sensitivity case.

| Hand-over radius on the axis | Angle of the Parker spiral there, which the non-rotating MHD omits | Time in the present deck | Remark |
|---|---|---|---|
| 10 R☉ | 3.3° | 4,380 s | The flank at 45° is then at about 7 R☉ |
| 20 R☉ | 5.9° | 8,580 s | The value of the particle side's shipped example and of Design A §4.7 |
| 30 R☉ | about 9° | about 13,200 s | Beyond the present stop time of 10,800 s; needs a longer run |

- The angles at 10 and 20 R☉ are those of Design A §2.1. The value at 30 R☉ is this proposal's arithmetic with the same formula and the wind speed of the 20 R☉ value.
- A later hand-over keeps the MHD longer, but the MHD is non-rotating, so the error of the angle between field and shock normal grows with radius. The tracker's own gate on that angle is 2°.
- The outer boundary of the campaign is at 50 R☉, and the tracker needs about twelve cells ahead of the front. A hand-over at 30 R☉ fits. Design A ends at 30 R☉ and would not allow it.

**What is fixed before the run:** the radius, the overlap, the law of the continuation and its parameters or the rule that fits them, and the gates of the tests below.

**No look-ahead.** The speed at the hand-over comes from a one-sided fit that uses no output after the hand-over (Design A, V13b). Changing later outputs must leave the hand-over unchanged.

**The continuation.** Each direction continues along its own ray with the provider's quadratic-drag law from its own radius and radial speed at the hand-over, with one drag and one wind speed for the front.
- With zero drag this is the ballistic shock of the idea.
- Position and speed are then continuous at the hand-over in every direction. A continuation that scales the whole front by the radius of the nose is continuous in speed only where the speed along the ray over the radius equals that of the nose. At 8,580 s in the run of record that ratio is within 2% of the nose's out to 35° and 7% above it at 45°.
- The jump after the hand-over is the provider's, from its ambient and the front speed, as today. The compression is not frozen at its hand-over value.
- The acceleration is not continuous for zero drag. In the run of record the nose slows from 1,720 to 1,490 km/s between 4,200 s and 10,800 s. The mismatch is reported in the hand-over receipt.
- At the hand-over of the run of record the directions hand over as follows.

  | Angle from the axis | Radius [R☉] | Speed along the ray [km/s] | Speed along the normal [km/s] |
  |---|---|---|---|
  | 0° | 20.1 | 1,560 | 1,560 |
  | 25° | 19.5 | 1,480 | 1,460 |
  | 35° | 18.3 | 1,430 | 1,190 |
  | 45° | 15.0 | 1,250 | 720 |

**The overlap.** The MHD run continues for a declared time after the hand-over (proposed: 1,800 s). Over it the continuation is compared with the MHD front, direction by direction. That is the measured error of "continue with a ballistic shock", and it decides between zero drag and a fitted drag (decision LK-05).

**A first look, from the stored run of record.** It is not the test: it takes the centred speed at the hand-over, which uses later outputs. A ballistic continuation from 8,580 s is ahead of the MHD front at 10,800 s, 2,220 s later, by 0.4% to 0.5% in radius at 0°, 25°, 35° and 45°. Its speed is by then 4% to 6% too high, because the MHD front slows down and the ballistic one does not. The error in radius grows with the square of the time, so over the hours that follow a drag will matter.

### 3.7 Release, and restart

- After `Seal` the adapter calls `ReleaseSolver`. Mesh, solver, tracker and their arrays are freed: about 1 GiB on 1,024×256.
- The history stays, in memory on every rank and on disk.
- A restart of the particle run reads the history and checks its digest. No solver state is part of a particle checkpoint.
- If the start-up is interrupted, the solver's own restart record continues it.

### 3.8 Parallel runs, and the build

- **Parallel.** One rank computes or reads; the bytes and their SHA-256 go to the others; every rank builds the same provider and the existing agreement check applies. The MHD stays serial.
- **Build.** Off unless the input file asks for it. With it, the AMPS make build compiles the library and links it (section 3.9). Without it the build is unchanged, and the replay mode needs only the reader of the history, which has no solver in it. Both sides are C++17.
- **Where the code lives.** The shock source and the history in the MHD library, as a new library target. One adapter, `srcSEP/adapters/axisymmetric_mhd_adapter.{h,cpp}`, on the pattern of `swcme1d_adapter`. The new source of the coronal history, and later the new geometry, in `src/models/sep_corona_swcme/shock_front/`.

### 3.9 The build inside AMPS

*Added in draft 1.1 on the owner's suggestion of 27 December 2026: the library is compiled and linked by the AMPS make build, selected in the application's `.input` file.*

**What the AMPS build does today** (read in `Makefile`, `ampsConfig.pl`, `Config.pl` and `srcSEP/makefile` on 27 December 2026):

- A line `makefile NAME=value` of the input file is written into `Makefile.local`, which the top `Makefile` includes.
- **`ExternalModules` has no effect today.** 97 of the 249 input files under `input/` set it, and so does `Makefile.def.amps`, but no makefile and no script reads it.
- What selects the model directories is `COMPILE_<NAME>=on` or `off`, for eight fixed directories under `src/models/`, set in the input file by `IncludeModule=` and `ExcludeModule=`. Each is compiled in the copied tree `build/models/<name>`, and its objects are added to `libAMPS.a`.
- `srcSEP` has a third way. Its own makefile runs make for five model libraries under `src/models/` and puts their objects into the application archive.

**Proposed.**

1. The input file selects the library with `makefile ExternalModules=models/axisymmetric_mhd`, added to the list where a file already has one.
2. The library carries one new file, `amps_module.mk`: its production sources, its flags and the include directory for callers.
3. The top `Makefile` gets one generic hook of about ten lines. For each entry of `ExternalModules` whose directory carries such a file, it builds the module, adds the module's include directory to the compile line of the application, and adds the module's objects to `libAMPS.a`. An entry without the file, such as `models/exosphere` in the present input files, is treated exactly as today. Any other model can use the same hook.
4. `Config.pl` drops the old `ExternalModules` line of `Makefile.local` when the application changes, as it already does for `COMPILE_`. As the scripts read today, a `makefile` line of an input file does not replace a value that is already there, so the list of the previous application would stay.
5. The adapter in `srcSEP` is always compiled. Built without the module, it refuses a run that asks for the MHD shock source and says why. There is no silent fallback.

**What is compiled, and how.**

- **Sources.** The 30 production sources: the solver, the problem packs, the analysis, the archive codec with its reader and writer, and the run output; later the shock source and the history. Not `apps/`, `tests/` or `reference/`: the independent references must never be linked with the solver.
- **From the source tree.** The sources are compiled where they are, in `src/models/axisymmetric_mhd`, and not from the copy in `build/`. The macro checker of the AMPS build rewrites `apps/run.cpp` in that copy, so the copy no longer has the digest of the source that the library records. The objects go to `build/models/axisymmetric_mhd/`, so the source directory stays free of build products.
- **Compiler.** The C++ compiler of the AMPS configuration.
- **Flags.** The library's own fixed set, `-std=c++17 -O3 -fno-fast-math -ffp-contract=off`, and not the compile options of the application. An option such as `-ffast-math` given to AMPS must not change the solver's arithmetic.
- **Object names.** Every object carries the prefix `amhd_` and its path. The library's `sha256.cpp` has the same name as a source of `sep_coronal_cme`, whose object is already a member of the SEP application archive; with plain names one would replace the other without a message.

**Checked on 27 December 2026.** A scratch build in `test_output/axisymmetric_mhd/amhd-make-build.vcsX49sQ/`; no file of the library or of AMPS was changed.

- The 30 sources build with plain make and the AMPS compiler (`mpicxx`, GCC 9.4.0) in 19 s on four cores, with no warning.
- Three example decks give the same bytes of solver data as the CMake build: the restart records, the series table and the standard output. Only the recorded path and digest of the executable differ, and the identities derived from them.
- The archive exports 426 strong symbols, all in the namespace `AMPS::MHD`. None is shared with `libAMPS.a` or with the SEP model libraries present on this machine.
- Not checked: a link into the AMPS executable, and any run of AMPS.

**What stays with CMake.** The tests, the references, the receipts and the formal runs. The make build is a second build of the same sources, and test LT16 holds the two to the same bytes of solver data. A row measured on the CMake build is not a row of the AMPS executable; runs through AMPS get their own rows.

**The alternatives.**

- *The `srcSEP` makefile builds it,* as it builds its five model libraries. The top `Makefile` is not touched, but every application that wants the solver repeats the rules.
- *A ninth fixed switch,* `IncludeModule=AXISYMMETRIC_MHD`. It uses the mechanism that works today, but adds one more fixed block to the top `Makefile` and serves no other model.

**Files it touches outside the library:** the top `Makefile`, `Config.pl`, and the adapter in `srcSEP`.

## 4. Stages

Each stage ends with its tests and a report, and the next starts only with the owner's go-ahead.

| Stage | Content | Where | Particles | Needs |
|---|---|---|---|---|
| L0 | The decisions of section 8. Inventory: which history models the particle side admits for native particles today; the exact schema to extend. Gates listed for approval. | paper | none | the owner |
| L1 | The shock source and the shock history, with completion during the run and the live and replay forms | MHD library only | none | LK-01 |
| L2 | The hand-over and the continuation, tested against the overlap | MHD library only | none | LK-04, LK-05 |
| L3 | The adapter. The motion of the nose enters the existing provider as its data-driven history; the cap of fixed width is kept. Runs of `srcSEP` with front diagnostics and no particles. | `srcSEP`, option of the build | none | LK-06, LK-07, LK-12 |
| L4 | A new geometry of the provider: the front as radius against angle about the declared direction, with the continuation of section 3.6 | `sep_corona_swcme`, `srcSEP` | none | its own gates on the particle side |
| L5 | Admission of native particles on such a front: source, boundary, births and losses of connections | `srcSEP` | yes | its own decision; the code refuses it today |
| L6 | A physical corona and drive: Design A, or an ambient made the same on both sides | MHD library | yes | Design A's own decisions |

Stages L1 and L2 touch nothing outside the library. Stage L3 is the first that links to AMPS.

## 5. Verification

The names LT1 to LT16 are working names of this proposal, not entries of a test registry. Every limit is PROPOSED; as in DECISIONS item 20, term 4, the owner approves the gates of a stage before its first output.

| | Test | What it shows | Stage |
|---|---|---|---|
| LT1 | The history made by the shock source against `tracks/surfaces.tsv` of `amhd-run` on the same deck, bit for bit | The object is the application | L1 |
| LT2 | Completion during the run against `Complete` over all outputs | The same speeds and jumps | L1 |
| LT3 | One call of `AdvanceTo` against many | The history does not depend on how the SEP model slices the time | L1 |
| LT4 | Stop, restore from the restart record, continue | Identical history | L1 |
| LT5 | Live against replay: the fronts the provider returns, bit for bit | One path on the particle side | L1, L3 |
| LT6 | Negative tests: cut, stale or altered history; a deck that differs from the digest; a call out of order | Refused with a status | L1 |
| LT7 | Missing data: a gap in the history stays a gap; no value outside the support | No silent bridge | L1, L3 |
| LT8 | Frame: a rotated axis goes there and back; a left-handed triad is refused | Vectors are mapped as declared | L1 |
| LT9 | Hand-over: position and speed continuous in every supported direction; the receipt | The join | L2 |
| LT10 | No look-ahead: outputs after the hand-over are changed, the hand-over is not | The fit does not see the future | L2 |
| LT11 | Continuation against the MHD over the overlap, per direction: radius and speed | The error of the ballistic shock | L2 |
| LT12 | The provider's compression against the measured one where level 3 exists; the two ambients along the axis | The consistency of choice A | L3 |
| LT13 | Intersections of the front with field lines in `srcSEP` against an independent evaluation of the history | The wiring | L3 |
| LT14 | One rank against many; the normal build holds no solver symbol | Parallel runs, and the build | L3 |
| LT15 | Replay with the solver libraries absent; memory before and after the release | The release | L3 |
| LT16 | The make build of section 3.9 against the CMake build on a short deck: the restart records and the series table, byte for byte | The two builds compute the same numbers | L3 |

## 6. Cost

- **The MHD stage** of a run to 10,800 s costs 26 minutes on 512×128 and 2.4 hours on 1,024×256, on one processor, as the cases of the campaign did. A hand-over at 30 R☉ with its overlap needs about 40% more.
- **In a live run on N ranks** the other ranks wait during that time. On 64 ranks, 2.4 hours of waiting is about 150 core-hours. The replay mode avoids it.
- **Memory:** about 1 GiB on one rank during the MHD stage on 1,024×256; about 15 MB for the history afterwards.
- **Work:** stages L1 and L2 are of the size of one earlier work package of the library each. Stage L3 is small once L0 has fixed the schema. Stages L4 and L5 are work on the particle side with its own gates, and are the larger part.

## 7. Risks and limits

1. **The solar part of the library is not qualified.** Five rows of its formal run fail on the flank, and two known-answer tests of the tracker with a solver-made shock have failed for reasons in the test flow (DECISIONS items 42 and 44). The link does not need the rows to pass, but any use for science does.
2. **The measured state is missing low in the corona** (section 2.2). Choice A of section 3.5 avoids the need for it and makes the jump depend on the provider's ambient.
3. **The wind and the drive of the present deck are a verification problem.** The wind enters at 2.5 R☉ faster than the fast speed, and the drive is a prescribed pulse. The shock it gives is a controlled test shock. With it the link can be built and tested, and labelled as such; it is not an event. A shock that forms in a physical corona is Design A, which is accepted as a design and not implemented.
4. **Two ambients.** In choice A the front moves in the MHD's wind and the jump is computed in the provider's ambient. LT12 measures the difference. Until the two agree, the compression the particles see is not the compression of the computed shock.
5. **No rotation, one axis.** The MHD is symmetric about the axis of the drive and does not rotate. The error grows with radius (section 3.6).
6. **The tracker gives no front where the solver leaves ripples behind it** (DECISIONS item 44). The history then has gaps. A hand-over needs an unbroken track on the axis over the fit interval; without one the run reports that no hand-over exists and does not substitute another direction.
7. **The particle side.** Native particles on a tabulated front are refused today; the provider serves one field line and has no gas behind the front.
8. **Authority.** Section 2.4: the idea reverses rules that were set on purpose. They can be changed only by the owner.

## 8. Decisions asked of the owner

| | Question | Recommendation |
|---|---|---|
| LK-01 | May the SEP model start the MHD solver in its own process, as an exception to the parent proposal §14 and §3.5, DECISIONS item 20 term 6 and the rule of `sep_corona_swcme` against an MHD runtime? | Yes, bounded: at start-up only, on one rank, as an option of the build that is off unless asked for, with the sealed shock history as the only thing the particle side reads |
| LK-02 | The solver advanced before the particle run, or step by step beside it? | Before (section 3.3). The interface stays open for the other. |
| LK-03 | What the particles take from the MHD in the first stage: the motion of the front, or its states as well? | The motion; the jump stays the provider's; the measured states are carried in the history and compared (section 3.5) |
| LK-04 | The hand-over radius | 20 R☉ on the axis as the primary value; 30 R☉ as a sensitivity case, which needs a longer MHD run |
| LK-05 | The law after the hand-over: ballistic, or with a fitted drag? | The provider's drag law with the drag as an input and zero as the default, as the idea says. The overlap test LT11 measures both; the choice is made on its result, with gates fixed before. |
| LK-06 | The shape of the front on the particle side: the existing cap first, then the front as radius against angle? | Both, in that order (stages L3 and L4) |
| LK-07 | Which shock model of `srcSEP` receives it | The reduced shock front. The analytic and the SWCME 1-D models are spheres about the origin with one speed. |
| LK-08 | Where the code lives | Section 3.8 |
| LK-09 | Which MHD problem the first link runs | `solar-cap-1`, for building and testing the link only, labelled as a test shock. Events wait for Design A. |
| LK-10 | The order against the open questions of stage B (the wall test of item 44, the five failing rows, the flank) | Stages L1 and L2 do not depend on them and can go first. Any statement about a real event does depend on them. |
| LK-11 | From when the MHD front counts as a shock for the particle side (section 3.5) | The first criterion, the ideal fast jump in the MHD's own upstream state, with the stricter one reported beside it. The gate on their difference is fixed in stage L0. |
| LK-12 | How the library is built into AMPS (section 3.9) | By the AMPS make build, selected in the input file with `ExternalModules`, through one generic hook in the top `Makefile` and with the library's own fixed flags. CMake stays the build of the tests and of the formal runs. |
