# Running the axisymmetric MHD solver inside the SEP particle model: a shock front that grows during the run

**Proposal, revised after the second external review · Draft 4.0 · 31 December 2026**

**Status: a design. Nothing in it is implemented. The owner of the code has accepted its main lines (Section 5). Two external reviews recommended to keep the architecture and to revise the contract; this draft follows the second one. Each stage of the work needs a separate go-ahead.**

- This draft replaces draft 3.0 (`SEP_SHOCK_LINK_PROPOSAL_v3.md`), which is kept unchanged. The review is `SEP_SHOCK_LINK_REVIEW_v3.md`; the answer to each of its points is `SEP_SHOCK_LINK_REVIEW_RESPONSE_v3.md`. Section 14 lists what changed and which statements of draft 3.0 were wrong.
- The text is meant to be read without the earlier documents. Terms are explained in Section 2. File and line numbers refer to commit `b878dca` of the AMPS repository and were read on 31 December 2026.
- The numbers about the computed shock come from the stored results of an earlier formal run. No solver was run for this draft (Section 16).

## 1. Summary

**The aim.** The SEP model follows energetic particles that a shock accelerates near the Sun. Today the motion of that shock is prescribed by a formula or a table. A separate MHD code can compute it. This proposal describes how the SEP model runs the MHD solver as a part of its own simulation, takes the shock front from it while the shock is close to the Sun, and continues with a simple law of motion further out.

**How one run looks.**

1. Before each particle step, the SEP model advances the MHD solver on the same MPI processes.
2. A tracker finds the shock front in the MHD solution. Its position and speed go into a table that only grows, the *shock history*.
3. The particles read the front from that table. They never see the solver.
4. When the front on the axis reaches 20 R☉, the front continues with the drag law the SEP model already has. With zero drag this is a ballistic front.
5. The solver runs on for half an hour of physical time, for comparison only, and is then released.

**What is new compared with what exists.** Both codes have most of the parts. Four things are missing, and they are the core of this design:

- the MHD must stay a fixed time *ahead* of the particles, because the speed of the front at one time is fitted over later outputs too (Section 6.2);
- the SEP model needs a kind of front whose history grows during the run; today it wants the whole history when it is created (Section 6.3);
- a restart of the SEP run must also restore the MHD (Section 6.9);
- there must be a rule for when the front starts, and for what happens when the tracker loses it (Section 6.4).

**Five findings a reader should know first.**

- **The MHD front is usable only from about 5 to 6.6 R☉.** Closer to the Sun the tracker does not follow it without gaps (Section 4.2).
- **The front shape available today on the particle side does not fit the MHD front.** At the hand-over it lies 11% behind at 25° from the axis and 21% behind at 35° (Section 4.4).
- **The field line of the example for this kind of front starts at 20 R☉,** the radius of the hand-over. The MHD part of the front would touch it for less than a minute (Section 4.5).
- **After the hand-over the position stays good for half an hour, but the speed does not.** On the medium mesh the ballistic front is then 0.4% too far out, and its speed is 4 to 5% too high. The rate at which particles are released depends on the speed (Section 6.7).
- **The shape needs one consistent rule in angle.** The rule of draft 3.0 gave the front small folds that grew with a finer mesh, and particles could not have been released beside it. The rule of this draft does not (Section 6.6).

**What is left to decide** is in Section 13.

## 2. The two codes, and the terms

| Term | Meaning here |
|---|---|
| SEP | Solar energetic particles |
| SEP model | The application `srcSEP` of the AMPS particle code. It moves simulation particles along one magnetic field line that is carried by the solar wind. |
| MHD library | `src/models/axisymmetric_mhd`: a stand-alone solver for ideal magnetohydrodynamics, symmetric about one axis, in radius and polar angle. Written for this purpose. Status: experimental. |
| R☉ | Solar radius, 6.957 × 10⁸ m |
| Nose | The point of the front on the axis of symmetry |
| Output | A time at which the MHD solution is examined, every 60 s of physical time |
| Tracker | The part of the MHD library that finds the shock front in an output |
| Ambient | The undisturbed solar wind and magnetic field ahead of the shock |
| Hand-over | The time at which the front stops coming from the MHD |
| Fast speed | The speed of the fast magnetosonic wave along the shock normal |
| Fast Mach number | Speed of the front relative to the plasma ahead of it, along the normal, divided by the fast speed there. A fast shock needs a value above 1. |
| Digest | A SHA-256 checksum |

**The MHD solver in brief.** Second order in space and time, constrained transport for the magnetic field, HLLD fluxes with an option for a more diffusive flux inside strong shocks. The mesh is logarithmic in radius from 2.5 to 50 R☉ and uniform in angle from the axis to the equator. It runs on several MPI processes; the solution does not depend on their number, bit for bit.

**The test problem.** Every number in this document is for the problem `solar-cap-1`. A steady wind enters at 2.5 R☉ with 600 km/s, already faster than the fast speed. From time zero, the inner boundary drives extra speed for 3,600 s, at full strength within 25° of the axis and falling to zero at 45°. This makes a controlled test shock. **It is a verification problem and not a model of any event.**

**The front on the particle side in brief.** The class `ShockFront::Provider` in `src/models/sep_corona_swcme/shock_front/` describes the front as a surface. It has two phases: a coronal history up to a hand-over, and then a drag law. At every point of the front it solves the jump conditions of a fast shock itself, from its own ambient and the normal speed of the front. The shipped example hands over at 20 R☉.

## 3. Scope and limits

**In scope:** the motion of the front, from the first usable output of the MHD to the hand-over and beyond; the tables, interfaces and rules that carry it; the build; restart; the tests.

**Not in scope:**

- Any run for a real event. The present wind and drive are a test problem.
- The plasma behind the front as a medium for particles. The SEP model has none today.
- Any effect of the particles on the plasma. The coupling is one way.
- A physical corona. That is a separate accepted design, not implemented (stage L6).

**The state of the MHD library.** It is experimental and not qualified for solar use.

- In its last formal run of the solar problem 129 of 134 checks passed and 5 failed. The failures concern the flank of the front, where two meshes differ by more than the limit of 2%: up to 3.0% in compression, and up to 5.6% in the normal speed of the front at 45°, in the first outputs examined there. The normal speed matters most for this link. Its cause is known: the slope of the front was fitted over a fixed number of mesh columns, which is a different angle on a different mesh.
- Within the core of the drive the two finest meshes agree within 1.8% in compression and 0.6% in front speed.
- Runs on several processes are development evidence so far; formal runs are serial.
- The link can be built and tested with the library as it is. A statement about the Sun cannot be made with it.

## 4. What the present codes give: facts that shape the design

The numbers of Sections 4.1 to 4.4 were computed for this draft from the stored formal run, on three meshes. *Medium* is the mesh with 1,024 × 256 cells unless another is named.

### 4.1 The motion of the front agrees on three meshes

| Mesh (radius × angle) | Nose reaches 20 R☉ | Speed there | Steps up to then |
|---|---|---|---|
| 512 × 128 | 8,580 s | 1,562 km/s | 3,002 |
| 1,024 × 256 | 8,580 s | 1,563 km/s | 5,981 |
| 2,048 × 512 | 8,580 s | 1,559 km/s | 11,934 |

The tracked position is smooth in time. Seven consecutive positions at the nose scatter about a fitted parabola by 195 km on the medium mesh, where a cell is 14,000 to 41,000 km wide.

### 4.2 Close to the Sun the front has gaps

At the nose the tracker follows the front in these intervals. The other angles out to 35° give much the same picture; at 45° the front appears only at about 3,000 s.

| Mesh | Early pieces, with their radii | Followed without a gap |
|---|---|---|
| 512 × 128 | 360–780 s (2.6–2.8 R☉) | From 2,100 s, 4.8 R☉, to the end of the run at 10,800 s |
| 1,024 × 256 | 300–720 s (2.5–2.8 R☉); 1,680–1,800 s (4.1–4.3 R☉); 2,160–2,280 s (4.9–5.2 R☉) | From 2,640 s, 5.9 R☉, to the end of the run |
| 2,048 × 512 | 300–720 s (2.5–2.8 R☉); 1,620–1,680 s (4.0–4.1 R☉) | From 2,760 s, 6.2 R☉, to 8,760 s, 20.4 R☉; after that one output in three to five is missing |

- **The first piece is no shock.** What the tracker finds there moves at 220 to 630 km/s in a wind of 600 km/s. It does not outrun the fast wave, which moves at about 200 km/s relative to the wind.
- **The reason for most later gaps** is the tracker's status `folded`: another compression close behind the front is joined with it, and the tracker then refuses to name one position.
- **No column is missing** out to 40° from three outputs before the start of the front (Section 6.4) to two outputs after the hand-over, on any of the three meshes.

**A position is not yet a measured shock.** The tracker stores the position first. It then measures the plasma on both sides, and refuses if another compression or the edge of the driven gas lies anywhere within the cells it needs. It gives one answer for both sides together.

| Mesh | Outputs at the nose, from the start of the front to the hand-over | Position known, plasma measurement refused |
|---|---|---|
| 512 × 128 | 106 | 103 |
| 1,024 × 256 | 97 | 17, the first one included |
| 2,048 × 512 | 95 | 0 |

- To use only outputs with a full measurement would throw away good positions. To take every position as a shock would claim more than is known. Section 6.4 therefore keeps the two apart.

**Is it the same front in every output?** The tracker takes the outermost compression anew each time (`analysis/meridian_tracker.cpp:474`) and does not compare outputs. The stored table holds only the compression it took. For this draft the tracker was therefore run again over all stored outputs, and *every* compression it finds was listed. Its 83,046 positions of the front are equal to the stored ones bit for bit.

- **From three outputs before the start of the front to two outputs after the hand-over there is no doubt.** Out to 40° each column has exactly one compression whose low-pressure side faces outward. A parabola through seven positions predicts the next one to 0.10 cells or better out to 35°, and to 0.44 cells out to 40°. The front moves 1.1 to 14.5 cells from one output to the next.
- **Before that there is doubt.** In the gaps the front is still there, but a second compression joins it from behind. On the medium mesh a column can have two until 2,580 s, on the finest two or three until 2,700 s. On the medium mesh two of them lie within one cell of the prediction at 2,460 s. No rule based on distance can then say which one is the front.

### 4.3 The front outruns the fast wave at once, and by far

The front counts as a shock when its fast Mach number in the MHD is above 1. This was evaluated with the steady wind as the plasma ahead of the front. That is justified out to 35°: at three outputs examined (3,000, 4,800 and 8,580 s) the plasma ten cells ahead of the front differs from the steady wind by a relative 10⁻⁹. Density, pressure and radial speed were compared, not the magnetic field. At 45° the difference reaches 10%, and 19% on the finest mesh.

- In every output from 1,680 s on in which the front is tracked out to 35°, the number is above 1. It is 2.5 at 4.1 R☉, 7.7 at 6.3 R☉ and 13 at 20 R☉ on the axis.
- At 45° it is only 1.3 at 5.3 R☉ and about 4 at 15 R☉.
- With the plasma ahead read from the MHD itself (Section 6.4) and the normal of Section 6.6, the smallest number out to 35° between the start and the hand-over is 2.6, 3.9 and 4.1 on the three meshes.
- **So the start of the shock is set by the tracker's gaps and not by the physics of its formation.** It moves with the mesh between 5.1 and 6.6 R☉ (Section 6.4).
- These numbers belong to the test wind. Its fast speed along the axis is 129 km/s at 6.3 R☉ and 73 km/s at 20 R☉, because its magnetic field is weak there. In a corona with a stronger field the same front would have a much smaller Mach number.

### 4.4 The front is neither the cap nor the sphere of the particle side

The particle side has two shapes. One is a *cap*: a part of a sphere whose centre lies on the axis, with a fixed half-width; the example uses 45°. The other is a full sphere about the Sun. The table gives the radius of the front divided by the radius of the nose, at the hand-over.

| Angle from the axis | 0° | 15° | 25° | 30° | 35° | 45° |
|---|---|---|---|---|---|---|
| MHD front, 1,024 × 256 | 1 | 0.992 | 0.970 | 0.949 | 0.911 | 0.750 |
| Cap of 45° half-width | 1 | 0.951 | 0.863 | 0.800 | 0.722 | 0.414 |
| Sphere | 1 | 1 | 1 | 1 | 1 | 1 |

- No other half-width helps: the widest cap gives 0.906 at 25° and 0.819 at 35°.
- Near the axis every shape is right. A field line that meets the front at the nose sees the correct position and speed.
- Away from the axis the front must be given as radius against angle.

### 4.5 Where the field line starts

The SEP model has two shipped cases with the reduced front:

| | `srcSEP/examples/reduced-shock` | `srcSEP/test/event_2013_04_11` |
|---|---|---|
| Field line starts at | 20 R☉ | 1.1 R☉ |
| Front | Cap of 45°, prescribed by a formula; hand-over at 20 R☉ | Sphere, radius given as a table from 2.52 R☉ outward, no drag law |
| Ambient below 2.5 R☉ | Not usable for particles | Usable on open field lines |
| Particles | Off by default; an input option turns them on | On |

- **A link tested with the first case would show almost nothing of the MHD.** The hand-over is the first output *after* the nose has passed 20 R☉. The MHD part of the front is therefore beyond 20 R☉ only for the last 48, 27 and 18 s before the hand-over, on the three meshes.
- The second case shows that a line from low in the corona and a front given as a table already work together with particles, for a sphere.

### 4.6 What the particle side assumes today

| Assumption | Where | Consequence |
|---|---|---|
| The whole coronal history is known at creation. The time of the hand-over and the time of arrival at the end point are computed then, and creation fails without them. | `shock_front/provider.cpp`, `Provider::Create` | A growing history needs a new kind of front |
| Particles may ask for the front at any time within their step, end included | `srcSEP/adapters/reduced_shock_background_adapter.cpp`, `CapturePhysicalStep` | The history must cover the whole step before it begins |
| At the end of a step the view for the *next* step is already built, with the *configured* length of a step | `srcSEP/reduced_shock_geometry.cpp:435` and `:24` | The history must cover one configured step more |
| The interval of the background is renewed only while a step is being prepared | the same adapter, `Prepare` and `PrepareCadencePublication` | At a change of interval the stored one ends *now*; the coverage must be computed from the coming one |
| The identity of the event is a digest of its input | `physicsFingerprint` | A computed front needs an identity made of inputs, and a second, growing digest for its content |
| The front is asked for during start-up, before the time loop and before a restart file is read | `main_lib.cpp:500` and `:1138`; the restart file is read at `main.cpp:1350` | The shock source must exist, or be restored, before the field line is built |
| A front exists at every time. Several calls stop the run where there is none, even without particles | `CurrentShockRadiusM` in `main_lib.cpp`, `reduced_shock_geometry.cpp:40`, `sep.cpp:71` | "No front yet" must be handled before the first coupled run |
| The same holds for the release of particles and for the boundary at the shock: both ask for the front at the exact time of a birth or a move | `reduced_shock_particles.cpp:168`, `reduced_shock_boundary.cpp:96` | A front that appears within a step stops the run today |
| Whether the front is connected to the field line is checked at the ends of a particle's interval and at three times inside it. A change that these times see stops the run; a shorter one passes unseen. | `reduced_shock_boundary.cpp:301` | A short interval with or without a shock must be found from the stored front, and not by sampling |
| The front is a sphere or a part of one, in many places: the intersection with the field line, the search limits, the distance to the shock, the surface from which particles are released, a shortcut near the axis, the reported radius, the triangles of the surface | `sep_reduced_geometry.cpp`, `reduced_shock_geometry.cpp`, `sep_reduced_source.cpp`, `reduced_shock_boundary.cpp`, `main_lib.cpp`, `provider.cpp` | A front of general shape touches all of them |
| Particles are released on a sphere larger by the release distance. The strength of the source comes from the point where the line meets the *shock*, the place and the escape from the point where it meets the *release sphere*. The speed of the release sphere is taken as that of the shock. | `reduced_shock_particles.cpp:170`–`:253`, `util/sep_reduced_particle_options.h:119` | On a general shape the release surface can fold (Section 6.6). If the distance grows with the shock, as in the case of April 2013, the release sphere is in truth faster than the code assumes |
| A cap given as a table (schema v1.4) is refused by `srcSEP` altogether, with particles or without: the particle dispatch assumes a front from the first moment | the same adapter, `RequireNativeParticleFront`; `main.cpp:530` | The refusal must be narrowed to runs with particles; admitting particles is a stage of its own |
| A particle restart needs the same number of processes; one kind of particle source is an exception | `physics_checkpoint.cpp:1096` and `:1451` | The MHD may change its number of processes at a restart, the SEP run in general may not |

## 5. Decisions already taken

The owner accepted the following on 28 and 31 December 2026 (records 65 and 86 of `DECISIONS.md`). They are quoted as accepted.

| | Decision |
|---|---|
| LK-01 | The SEP model may run the MHD solver inside its own run. It is off unless the input file asks for it. The particles read only the shock history. |
| LK-02 | The solver advances step by step beside the particles. |
| LK-03 | At first only the *motion* of the front comes from the MHD. The SEP model computes the strength of the shock as today. The MHD's own values are recorded and compared. |
| LK-04 | Hand-over when the nose reaches 20 R☉; 30 R☉ as a second case. |
| LK-05 | After it, the SEP model's drag law with zero drag. A drag is decided after a comparison with the MHD beyond the hand-over. |
| LK-06 | The shape: first the existing cap, then radius against angle. |
| LK-07 | The reduced shock front of `srcSEP` receives the MHD front. |
| LK-08 | Shock history in the MHD library; a small adapter in `srcSEP`; the new kinds of front in `sep_corona_swcme`. |
| LK-09 | The first link runs the test problem, labelled as a test shock. |
| LK-10 | The work may start before the open problems of the MHD library are solved. Statements about events wait for them. |
| LK-11 | The front counts as a shock when it moves faster than the fast wave ahead of it in the MHD. A stricter test is reported beside it. |
| LK-12 | The AMPS make build compiles and links the library, chosen in the input file. |

**What the reviews said about these.** They asked for no change of the twelve. The first review made three of them more precise, and this draft uses the precise form: LK-11 is tested at outputs only (Section 6.3); the cap of LK-06 is limited to a field line on the axis (Section 6.6); the comparison of LK-05 cannot by itself choose a law for the way to 1 AU (Section 6.7). The second review recommended to accept most of the questions LK-13 to LK-21 that follow from them. The owner is asked to decide them in Section 13.

## 6. The design

### 6.1 The parts

```text
   MHD library                          adapter in srcSEP             particle side
   -----------                          -----------------             -------------
   shock source                         advances the source           growing front
     mesh, problem, solver   ------->   sends new pieces     ------->   coronal part: the table
     tracker                            to all processes                hand-over
     shock history                      saves and restores              outer part: drag law
     state at the hand-over                                             jump at each point: as today
   (released after the hand-over)                                    particles: read only
```

- **Shock source.** A new class above the solver. It owns one MHD run: mesh, problem, solver, tracker, history. Its public header shows plain numbers only, no solver type.
- **Shock history.** A table that is only extended. A part that has been published never changes. Its data types and its file reader can be used without the solver.
- **Adapter.** One source file in `srcSEP`, the only place there that knows the shock source.
- **Growing front.** A new kind of coronal history in `ShockFront::Provider`. It knows nothing about MHD; it takes pieces of a table from anyone.

**The coupling is one way.** Nothing flows from the particles to the solver. The history of a run is the same whether particles are present or not, and a test checks it.

### 6.2 How far the MHD runs ahead

**Why it must.** The speed of the front at an output is the slope of a parabola fitted to the positions at that output, the three before it and the three after it. With outputs every 60 s, a speed is final 180 s of physical time later.

**The clock.** The time of the MHD is the time of the SEP run minus a declared start time of the drive. Output *k* is at 60 *k* seconds of MHD time. Before the start of the drive the shock source certifies that there is no front. It never asks the solver for a negative time.

**The solver is asked for output numbers only, in ascending order, each one once.** Never for a time that the particle step dictates. The solver shortens its last step to land on a requested time; if that time depended on the particle step, the MHD solution would depend on it too. The solver also refuses to go backwards.

**The rule.** Let the particle step go from *t* to *t* + *dt*, in MHD time.

1. The front must be covered up to time *C*, the later of two times. The first is *t* + *dt* plus one *configured* step, because the view for the next step is built at the end of the present one. The second is the end of the background interval that contains *t*. If a new interval begins at *t*, its end counts and not that of the old one. It is computed from the clock of the event before the interval is prepared. *C* is never later than the end of the event.
2. Let *K* be the first output at or after *C*. The solver visits every output up to *K* + 3 in order, and the tracker examines each one.
3. If the hand-over is found on the way, at output *H*, the solver stops at *H* + 2, whatever *K* is. All values are final then (Section 6.7).

So the MHD is 180 to 240 s ahead of *C*. In the shipped example (*dt* = 300 s, background interval 600 s) this is 780 s ahead of the particles.

**At start-up** the same rule applies once, with the start time of the run as *t*, before the SEP model builds its field line. The shock source is created right after MPI has started.

**After the table is complete,** the solver is needed only for the comparison of Section 6.7. Its target is then the last output due by the end of the present step, or the last output of the comparison if that is earlier. If the solver is already there or beyond, it is not advanced. This is also applied in the step that completes the table. The solver is ahead of the comparison at that moment, so the comparison has its own counter (Section 6.9).

**The particle step is not changed.** If the coverage cannot be reached, the run stops with a message.

### 6.3 The growing front

**What a piece holds.** One piece is the time between two neighbouring outputs whose values are both final. At each output, the parabola through the seven outputs around it gives a fitted radius and a fitted speed. The output of the hand-over is the one exception (Section 6.7). Inside the piece the radius is the cubic polynomial in time that has these values at its two ends. Position and speed are therefore continuous from piece to piece, and no later output can change a piece.

**Every piece is certified before it is published.** The speed inside a piece is a quadratic function of time. It can be lower inside than at both ends.

- *An example,* made up by the reviewer: eight positions 60 s apart, reached with the speeds 1,800 km/s once and 900 km/s six times. The fitted speeds at the two middle outputs are 996 and 900 km/s. Between them the speed falls to 744 km/s. If the wind and the fast wave together make 800 km/s, the front is a shock at both outputs and none for 32 of the 60 s between them.
- *The check.* The radius must be finite and positive, and the speed must be positive at both ends and at its lowest point inside, which is known exactly. The coefficients and the lowest speed are stored with the piece. A piece that would move backwards stops the run. Its speed is not cut off, because position and speed would then no longer belong together.
- *This example shows the arithmetic only.* Its first step is so different from the others that the *same front* rule of Section 6.4 would refuse it on the two finer meshes. A milder one passes that rule: 950 km/s once and 820 km/s six times, starting at 6 R☉. The fitted speeds are 834 and 820 km/s, the lowest between them is 797.5 km/s, and the front is no shock for 17.5 s.
- *In the stored run* a lowest point inside is common but shallow. At the nose of the medium mesh 34 of 96 pieces have one, at most 0.24% below the lower end. The deepest one out to 35° is 1.1% below, on the coarsest mesh. No piece there falls below 1,090 km/s, where wind and fast wave together make less than 810 km/s on the axis.

**What is claimed, and where.** The criterion LK-11 is tested at outputs. For the times between, and at the place where the front meets the field line, no claim is made in advance. There the particle side decides at each instant (Section 6.5).

**Why the fitted radius and not the tracked one.** A cubic through the tracked radii passes their small scatter on to the speed in the middle of the piece. The table compares that speed with the mean of the fitted speeds at the two ends, at the nose, for all pieces from the start of the front to the hand-over.

| Mesh | Through tracked radii: typical, largest difference | Through fitted radii |
|---|---|---|
| 512 × 128 | 0.82%, 2.2% | 0.22%, 0.64% |
| 1,024 × 256 | 0.60%, 1.6% | 0.13%, 0.31% |
| 2,048 × 512 | 0.12%, 0.31% | 0.04%, 0.13% |

**Accuracy of the position.** Every second output was left out of the fits, the interpolation was made over 120 s from the others, and the result was compared with the tracked position left out. The largest difference at the nose is 1,194, 1,037 and 134 km on the three meshes. On the medium mesh this is 0.03 cells. This tests the interpolation in time and not the tracked position itself; test T7 does that.

**What today is computed at creation becomes known later.** The front answers with one of these states, and never with a guess:

| Question | Before the first front | While the MHD runs | After the hand-over |
|---|---|---|---|
| Where is the front at time *t*? | There is none, up to the *certified* time; beyond it: *not yet known* | The table; beyond the certified time: *not yet known* | Drag law, for any later time |
| When is the hand-over? | Not yet known | Not yet known | Known |
| When does the front reach the end point, and does it pass the observer? | Not yet known | Not yet known | Computed |

*Not yet known* is an error if a particle asks for a position: the coverage rule of Section 6.2 excludes it.

**What is handed over.** Not only pieces, because before the second final output there is no piece at all, and an empty list would look the same as a source that has not run. The source hands over a numbered *revision*. It holds:

- the certified time: up to here everything is known, *no front* included;
- the first output with a front, if there is one yet;
- the new pieces;
- which angles are usable at each output, and why others are not;
- the state: no front yet, growing, handed over, complete, lost.

The first output with a front belongs to the front. At the time of the hand-over the table and the drag law give the same position and speed. After a loss the table is valid up to its last final output and no further.

**Checks that are made at creation today** are made at the hand-over instead: that the front reaches the end point before the event ends, and that it passes the observer where the input demands it. If a check fails, the run stops then. Until the hand-over, the preparation of the front at each background interval must work without these answers, which it does not today.

**Views stay valid.** A particle step holds a read-only view of one revision. A new revision shares the old pieces; a view already given out does not change.

**Identity.** Three things are kept apart:

| | Made of | Use |
|---|---|---|
| Physics identity | Event file, MHD input, solver options, format of the history | Takes the place of today's event identity. The same for a live run and its replay. |
| Numerical identity | Source revision, compiler, compiler options | If it differs from that of the run being continued, the continued run is a new line of results. It stores the restart it came from, both identities and, if there is one, the record of the reference continuation it reproduced. Equality bit for bit is claimed for that interval only. |
| Running digest | The content, piece by piece, each digest over the previous one and the new record | Compared by all processes; written into the output and every restart |

- The digest is computed over records with a fixed form: format version, units, frame, origin of time, output number, tracked and fitted values, which outputs entered a fit, all flags and reasons, the hand-over and the completion. Missing values have one fixed code. How the outputs were grouped into requests is not part of it, because that depends on the particle step.
- **What the digest can show.** All processes agreeing shows only that they hold the same table. That a continued run computes the *right* table is shown only by comparison with a digest kept from another run.

### 6.4 When the front starts, and when it is lost

**Separate answers.** For every output and angle the source stores these answers, each with its own reason when it is *no* or *not known*:

| | Question | Needed for |
|---|---|---|
| Position | Does the tracker name one radius? | Everything |
| Same front | Is it the compression followed so far, and the only one there? | Everything |
| Fit | Are all outputs of the fit there? | Position and speed that are published |
| Ahead | Is the plasma ahead measured on undisturbed cells? | The criterion LK-11 |
| Normal | Is the slope known? | Off the axis |
| Faster | Is the front faster than the fast wave ahead? | Start and loss |
| Behind | Is the plasma behind measured? | Comparison only |
| Ideal jump | Do the jump conditions have a solution? | Comparison only |

A failure behind the front does not touch the others. If the plasma ahead is disturbed, *faster* is *not known*. For the start and for a loss this has the effect of *no*, but the two are never stored as the same thing.

**Same front.**

- *What is looked at:* all compressions the tracker finds in a column whose low-pressure side faces outward, before it selects one. This includes the ones that lie inside the layer of a stronger one.
- *What a cell is:* distances are measured in the logarithm of the radius and divided by the spacing of the mesh in it, which is the same everywhere.
- *At the start* seven outputs are needed whose positions lie within one cell of their common parabola. There must be only one such path. If there are two, there is no front yet.
- *After that* the new position must lie within one cell of the parabola through the seven before it, and no other compression may lie there. If there is none, or if there are two, the position is missing.
- *Compressions elsewhere* are recorded with their number and distance and do not stop the run.
- *What the answer means:* the motion is continuous. If one compression replaced another within a cell, this rule could not see it, and the records say so.

**Ahead.** This is a separate reading, which the tracker does not have today. It uses two sets of cells outside the compression, counted from its outer edge: four nearer ones after a margin of two, and six farther ones after a gap of one. In each set density, pressure, velocity and field are fitted along the radius and evaluated at the position of the front.

- *The nearer set gives the value.* The farther one is the check.
- *Not known* is the answer if another compression or the band around the edge of the driven gas touches one of the cells, if a set leaves the mesh, if a density or pressure is not positive, or if the two sets differ by more than 1%.
- *On the axis* the values of the columns within 5° are fitted in the same way as the position (Section 6.6), and the components across the axis are zero. If one of these columns is not known, neither is the value on the axis.
- *Tried on the stored outputs* from the start to the hand-over, at all columns out to 35°: all 33,905 readings exist. The tracker refuses its two-sided measurement in 7,464 of these cases. The two sets differ by 0.01% or less in the typical case. They differ by more than 1% in 11 cases, all on the coarsest mesh, beyond 32° and in the first 180 s.
- The tracker's present results do not change.

**Start.** The front starts at the first output for which all of the following hold on the axis:

- it, the three outputs before it and the three after it have a position and are the same front;
- the plasma ahead is measured at this output;
- with the speed fitted over these seven outputs, the front moves faster than the fast wave ahead of it (LK-11).

This needs no more lead time than Section 6.2 gives. In the stored run it gives:

| Mesh | Start | Radius of the nose | Fast Mach number, measured plasma | Plasma behind measured there? |
|---|---|---|---|---|
| 512 × 128 | 2,280 s | 5.1 R☉ | 5.48 | No |
| 1,024 × 256 | 2,820 s | 6.3 R☉ | 7.71 | No |
| 2,048 × 512 | 2,940 s | 6.6 R☉ | 8.08 | Yes |

- Both sets of cells give these Mach numbers to all digits shown.
- **Before the start the particle side reports that there is no front. The particles then meet a strong shock that appears at a finite radius.** The acceleration closer to the Sun is missing from the result, and every output of a coupled run says so.
- Results on different meshes are also compared from a common start, 2,940 s for these three.

**Could it start earlier?** The rule was also applied to all compressions, those included for which the tracker names no position. The gain is small:

| Mesh | Start with the tracker's positions | First start with all compressions that is not lost again |
|---|---|---|
| 512 × 128 | 5.1 R☉ | 5.1 R☉ |
| 1,024 × 256 | 6.3 R☉ | 5.7 R☉ |
| 2,048 × 512 | 6.6 R☉ | 6.5 R☉ |

On the medium mesh there would also be a start at 4.9 R☉, but the second compression comes within one cell five minutes later, and the run would stop. An earlier start needs a tracker that can separate two merging compressions. This is separate work (LK-20). Until then only positions named by the tracker are used.

**Loss.** After the start and before the table is complete, one output without the front on the axis, or with a front that no longer outruns the fast wave or is not known to, stops the coupled run with a message that names the time and the reason. Nothing is bridged, and the tracker's shorter fits are not used. A gap at output *k* takes away the full fits from *k* − 3 to *k* + 3, so the table ends at *k* − 4. A run can be taken up again only from an unchanged, verified restart. Off the axis (Section 6.6) a lost direction is marked.

- On the medium mesh the stored run has no loss from the start to its end at 10,800 s.
- On the finest mesh the first loss is at 8,820 s. The hand-over at 20 R☉, at 8,580 s, needs the outputs up to 8,700 s, so it just succeeds. A hand-over at 30 R☉ would fail.
- Once the table is complete, a loss no longer matters to the particles. The run goes on, and the comparison of Section 6.7 is then incomplete.

### 6.5 What the particles take from the MHD, and what they do not

In the first stage the particle side takes the position and the speed of the front. The strength of the shock comes from the particle side's own jump conditions in its own ambient.

**Why not the MHD's compression.** It is missing at the nose for much of the way, depending on the mesh (Section 4.2), and less accurate on the flank.

**The price: two winds.** The front has moved in the MHD's wind, and its strength is computed in the particle side's wind. The two are different. An illustration with round numbers, for a jump without magnetic field: a front of 1,600 km/s has the Mach number 7.8 and a compression of 3.8 in the test wind at 6.3 R☉. In a wind of 250 km/s with a fast speed of 500 km/s it would have the Mach number 2.7 and a compression of 2.8. The compression the particles see is then not that of the computed shock.

**Where this is allowed.** For controlled tests of the link, and with a separate decision for tests with particles. Any physical interpretation needs one wind for both sides, or an independent justification of the step from one to the other (stage L6).

**What a run reports, therefore, at every output,** on the axis and at the points where the front meets the field line:

- density, speed, field and fast speed in both winds;
- the fast Mach number of the front in both;
- the compression in both, where the MHD has one;
- as evidence that the front is steep: the width of the compression in cells, the change of pressure and velocity across it, and the errors of the jump conditions where both sides are measured. LK-11 asks only for the speed, and a smooth wave can pass it too (test T28).

**Two criteria for a shock.** The MHD decides from when there is a front (Section 6.4). At each point where the front meets the field line, and at each instant, the particle side then evaluates the speed of the front along its normal, minus that of the plasma, minus the fast speed for that normal, in its own wind. The answers are kept apart:

| Answer | Effect |
|---|---|
| Faster than the fast wave, jump solved | Shock |
| Not faster | No shock at this point and instant; no particles are released |
| Plasma ahead not known, or jump not solved | An error. It never counts as "no particles". |

The run reports every output at which the MHD's answer and the particle side's differ. For particles (stage L5) there is one more case: today the run stops if the answer changes within a step of a particle near the front.

**The alternative was considered and dropped.** The link could keep the fast Mach number of the front instead of its speed, and let the position follow. The position decides where and when the front meets the field line, so this would change the connection. The Mach number alone would also leave open the angle of the field and the pressure.

### 6.6 The shape of the front

**The nose.** The first column of cells is not on the axis; it lies at 0.47°, 0.23° and 0.12° on the three meshes. The nose is therefore the value at the axis of the parabola *a* + *b* θ² fitted to all columns within 5°, whose slope at the axis is zero. It is used for the start, the motion and the hand-over. In the stored run it differs from the first column by at most 0.01 cells and gives the same hand-over. The numbers of this document use the first column.

**Stage L3: the existing cap,** moved by the nose. It is right at the nose and wrong away from it (Section 4.4). Runs of this stage are limited to a field line on the axis. The run checks this for as long as the front touches the line, also after the line has moved with the wind, and stops otherwise. These runs test the wiring and not the physics.

**Stage L4: radius against angle.** The front becomes one function *r*(θ, *t*) about the axis of the drive. It is made in this order, and the order is part of the format of the history:

1. *In time:* fitted radius and fitted speed of each column (Section 6.3).
2. *Smoothing in angle:* at each column a parabola is fitted to these values over 5° to each side, with equal weights and mirrored at the axis. Only its *value* at the column is kept.
3. *Slopes:* one cubic spline in angle is laid through the smoothed values, with zero slope at the axis and the slope of the last three columns at the outer end. It gives the slope at every column. Its curvature is continuous.
4. *Between outputs:* the cubic in time of Section 6.3, at every angle.

The same linear operations are applied to radius and speed. The smoothed speed is therefore the rate of change of the smoothed radius, and position, normal and normal speed belong together everywhere.

**Why the slopes come from the smoothed values.** Draft 3.0 took the slope of each local parabola as well. Such a slope is *not* the slope of the curve that the values trace. For a front with a cubic part *x*³ the parabola over a half-width *w* gives the slope 3*w*²/5 at a point where the true slope and that of the values are zero. Refining the mesh does not remove this, and the curve between two columns must bend more and more to fit both. A front given by a formula, similar in shape to the computed one, shows it:

| Largest error out to 35° | 512 × 128 | 1,024 × 256 | 2,048 × 512 |
|---|---|---|---|
| Normal, draft 3.0 | 1.83° | 1.71° | 1.66° |
| Normal, slopes from the smoothed values with three points | 0.194° | 0.145° | 0.125° |
| Normal, this draft | 0.184° | 0.140° | 0.125° |
| Curvature K1 times radius, draft 3.0 | 14 | 26 | 51 |
| Curvature K1 times radius, three points | 0.47 | 0.25 | 0.14 |
| Curvature K1 times radius, this draft | 0.14 | 0.08 | 0.05 |

What is left, about 0.12°, is the effect of the smoothing over 5°. The spline is preferred to three-point slopes because the release of particles needs the curvature (below).

**Which angles are usable.** An angle is usable at an output if every column needed for it has a position at *every* output of the fit in time: all columns within 5° to each side, and one column more for the spline. A gap is never bridged. The front ends at the edge of the unbroken range around the axis. Each output has one range and one spline, made once. A later output with another range does not change it. In the stored run the range out to 35° is complete at every output that is needed.

**The certificate of Section 6.3 also holds between the columns.** Radius and speed there are polynomials in angle and time. Their Bernstein coefficients give a safe lower bound for both, and the piece is refused if one of the two bounds is not positive after a declared number of subdivisions.

**The normal, the normal speed, the area and the curvature are derivatives of this one function.** They are not interpolated from separate tables. With *r*′ and *r*″ the derivatives with respect to θ, *s* = *r*′/*r*, and e_r, e_θ the unit vectors along the radius and the angle:

```text
normal         n   = (e_r - s e_theta) / sqrt(1 + s^2)
normal speed   V_n = (dr/dt at fixed angle) / sqrt(1 + s^2)
area           dA  = r^2 sin(theta) sqrt(1 + s^2) dtheta dphi
curvature      K1  = (r^2 + 2 r'^2 - r r'') / (r^2 + r'^2)^(3/2)      in the plane of the axis
               K2  = (1 - s cot(theta)) / (r sqrt(1 + s^2))           around the axis
```

Both curvatures are 1/*r* for a sphere. The tracker's own normals serve as a check.

**The surface where particles are released** lies a distance *L* outside the front, along the normal. It can fold, even where the field line meets the front only once: where 1 + *L K* becomes zero, neighbouring normals cross and a point of the surface has no longer one foot point.

- *Rule for stage L5.* 1 + *L K* must be positive for both curvatures over the whole usable range, between the columns too. If the front is convex there, both curvatures positive, this is enough. If not, the release surface must also be shown not to overlap itself. Otherwise the step is refused on all processes, before a random number is drawn or a balance is changed.
- *In the stored run* the front of this draft is convex at every output from the start to the hand-over: *K r* is never below 0.65 out to 35°, on any mesh. So it cannot fold at any distance. The front of draft 3.0 did: the example's 10⁸ m left 6% of the arc length at one place, and the 10⁹ m of an existing test gave a negative value.
- *The distance* is a fixed length in stage L5. The SEP model also knows a fraction of the radius of the sphere; for the new front this is refused until it is defined. A distance that grows adds its own rate of growth to the speed of the release surface. The present code does not count this (Section 4.6).

**Two cases that must not be mixed.** *The line misses the front* means that there is no connection. *The line meets an angle that is not usable* is an error.

**The intersection with the field line** is found on this function. The present code solves a quadratic equation for a sphere and cannot be used. A line that only touches the front, and a line that meets it more than once, are reported as such. The other places of Section 4.6 that assume a sphere change as well.

The usable range is expected to end below 45°, where the plasma ahead of the front is already disturbed by 10% or more.

**What this does not claim.** The fit over a fixed angle removes the known cause of the failed check named in Section 3. Whether the flank then converges must be shown by repeating the comparison of the meshes.

### 6.7 The hand-over and what follows

**When.** At the first output at which the tracked radius of the nose is 20 R☉ or more, output *H*. In the stored run this is 8,580 s on all three meshes, at 20.11, 20.06 and 20.04 R☉.

**Three steps, not one.**

| Step | When | What depends on it |
|---|---|---|
| Found | Output *H* exists | The switch to the drag law is known |
| Table complete | Output *H* + 2. The speeds at *H* − 2 and *H* − 1 need the outputs up to there. | The particles |
| Comparison finished | The samples up to 1,800 s after *H* are stored and compared | The release of the solver |

If the comparison is switched off, the outputs *H* + 1 and *H* + 2 are still needed.

**Radius and speed at the hand-over.** From a parabola over output *H* and the *twelve* before it. No later output enters, so nothing after the hand-over can change it. In the stored run, on the medium mesh, radius and speed of the nose differ from the centred fit by 170 km and 2.3 km/s, or 0.15% in speed.

**After it.** The nose, and in stage L4 every angle for itself, continues along its own ray with the drag law from its own radius and speed. Position and speed are continuous. The acceleration is not, and its jump is reported.

**One implementation.** The drag law exists in the SEP model's front (`sep_corona_swcme`). It stays the only one in production. The MHD library delivers the state at the hand-over and the front of the MHD after it. It does not get a drag law of its own. Its tests use the straight line *radius plus speed times time* as a reference, and stage L3 compares the drag law of the SEP model with the same reference.

**The speeds must be smooth in angle.** Small differences of speed between neighbouring columns grow into a wavy front, because nothing smooths it any more. The strength of the shock depends on the normal, so this matters. With its own speed for each column, fitted over seven outputs, the normals within 30° would differ from those with smoothed speeds by 4.3° (typical) and 10° (largest) after one hour, and by 13° and 32° after 24 hours.

**Seven outputs are too few for this one fit.** Drafts 2.0 and 3.0 took *H* and the six before it. A fit that looks only backward is much more sensitive to small errors of the positions than a centred one, and the smoothing over 5° does not remove errors that many columns share. The table shows the largest effects out to 35°.

| Outputs in the fit | Medium against finest mesh, after 1 h | After 24 h | Ballistic front against the MHD's own front after 1,800 s, medium mesh: typical, largest | The same, coarsest mesh |
|---|---|---|---|---|
| 7 | 1.5° | 4.6° | 0.39°, 0.86° | 0.57°, 1.5° |
| 9 | 0.9° | 2.8° | 0.20°, 0.56° | 0.28°, 0.71° |
| 11 | 0.9° | 2.9° | 0.15°, 0.41° | 0.16°, 0.46° |
| 13 | 0.7° | 2.1° | 0.12°, 0.35° | 0.15°, 0.42° |
| 15 | 0.6° | 1.8° | 0.11°, 0.30° | 0.10°, 0.29° |

- The last two columns are the stronger evidence, because the MHD itself is the reference there. The first two show how much the mesh matters. They cannot show that the shape is right, because both fronts rest on the same assumption.
- The speed of the nose changes by less than 0.15% in this table, and the position after 1,800 s stays within 0.45% of the MHD's.
- *Proposed: 13 outputs* (LK-22). The front must then have been followed for 720 s before the hand-over. If it has not, the hand-over is refused and the run stops. The number comes from one test problem. It is fixed in stage L0 with a prescribed front whose errors are known, and not adjusted to later runs.
- A front that keeps its shape and only grows is computed beside it as a test of how much the choice matters. Its normals never turn, but its speeds differ from the computed ones by up to 2.2% within 35°.

**How good is a ballistic front? The position.** The table compares it with the MHD front after the hand-over, on the medium mesh, with the fit over 13 outputs and the smoothing of Section 6.6.

| Angle | Radius at the hand-over | Speed along the ray | Ahead of the MHD front after 600 s | 1,200 s | 1,800 s | 2,220 s |
|---|---|---|---|---|---|---|
| 0° | 20.1 R☉ | 1,562 km/s | 0.05% | 0.19% | 0.39% | 0.55% |
| 25° | 19.5 R☉ | 1,483 km/s | 0.04% | 0.17% | 0.35% | 0.51% |
| 35° | 18.3 R☉ | 1,424 km/s | 0.03% | 0.16% | 0.34% | 0.50% |

**The speed.** A position hides an error of the speed, because it sums it up slowly. The rate at which the SEP model releases particles is proportional to the *inflow*, the speed of the front relative to the wind along the normal. The table holds for the nose, 1,800 s after the hand-over, in the test wind of 600 km/s.

| Mesh | MHD speed at the hand-over, and 1,800 s later | Ballistic speed too high by | Inflow too high by | Arrival at 1 AU if the switch were made 1,800 s later |
|---|---|---|---|---|
| 512 × 128 | 1,566, 1,505 km/s | 4.1% | 6.8% | 58 min later |
| 1,024 × 256 | 1,562, 1,488 km/s | 5.0% | 8.3% | 71 min later |
| 2,048 × 512 | 1,558 km/s, not measurable | – | – | – |

- Both speeds come from the backward fit over 13 outputs. With centred fits over seven the excess is 4.4% and 4.3% in speed, and 7.3% and 7.2% in inflow. Over all angles out to 35° the excess in speed on the medium mesh is 4.0 to 5.0%.
- On the finest mesh 7 of the 30 outputs are missing at the nose, the last one included.
- The last column shows how strongly the arrival depends on the choice of the switch. It is not an error against a measurement. **The ballistic front is not a prediction of the arrival at 1 AU.**
- The stored run ends 37 minutes after the hand-over, so nothing is known beyond that.

**The comparison after the hand-over.** The MHD runs on for 1,800 s, beside the particles, but no longer ahead of them. The comparison is made in every such run, at the 30 outputs after the hand-over, at fixed angles, and also where the front meets the field line. It can be switched off, and then counts as not made.

- **Two fronts, one wind, one time.** At each of these times the continued front and the front of the MHD are both evaluated on the same field line, in the wind of the particle side. The difference then comes from the motion alone and not from the two winds. A time at which only one of them meets the line is recorded as such.
- **The path of the data.** The MHD side stores a *sample* for each output after the hand-over: tracked radii, answers and reasons, fitted values. It is separate from the table of the front, which is closed. The samples are compared while the particle step that contains their time is prepared, because only then the field line of that time is available.
- **The speed of the MHD front** in a sample is fitted over this output and the twelve before it, as at the hand-over. A centred fit at the last output would need three outputs more. An incomplete fit is marked.
- Compared are the position, and with their signs the speed, the normal, the margin over the fast wave, the jump and the release rate per unit of efficiency and magnetic flux. Without particles this is a calculation only. It draws no random numbers and changes no balance.
- **It cannot choose a law for the way to 1 AU.** A drag fitted to this half-hour and judged by the same half-hour would prove nothing. The choice of LK-05 needs a longer independent interval or further drives, and before that a statement of how large the errors in arrival time and release rate may be (Section 13).

**30 R☉ as a second case.** It needs about 13,200 s of physical time instead of 8,580 s, and an MHD input that runs that long. The MHD does not rotate: at 20 R☉ the field of the real wind is inclined by about 6° to the radius, at 30 R☉ by about 9°, and the MHD has 0°. This speaks for the smaller radius.

**Release.** The solver, its mesh and the tracker are freed when the last sample has been stored *and* compared. Without a comparison they are freed after output *H* + 2. The table stays in memory and on disk.

### 6.8 MPI processes

- **All processes of the SEP run call the solver together.** An input parameter says into how many pieces the mesh is cut. Processes beyond that number hold no cells and wait. The solver supports this today.
- **The tracker runs on one process.** Fields are gathered there once per output and the new revision is sent to all. A gather per output is rare: one output spans about 40 MHD steps. The search takes 0.03 s, a step 0.54 s on one process.
- **The table does not depend on the number of processes,** because the MHD solution does not.
- **Every call returns the same status on every process.** A failure stops the run everywhere with the same message.
- **An alternative** is to give the MHD a few processes of its own, which run ahead while the others move particles. The one-way coupling allows it. It is not proposed now: the waiting time is short (Section 10), and it needs a particle model that can leave processes without particles.
- **What is measured in the first coupled runs:** the times of the solver, the gather, the tracker, the waiting and the particles, each for itself. The alternative above is looked at again with these numbers.

### 6.9 Restart

A restart of the SEP run needs, beside the particle file:

| What | Size, medium mesh | Exists |
|---|---|---|
| The restart record of the MHD solver, with its time and the number of its last output | 21 MB | Yes; it can be read on another number of processes |
| The tracked outputs that a later fit still needs, and the state of the *same front* rule | Small | No |
| The table so far, its certified time and revision number, the running digest, the state of the hand-over | Small | No |
| **The comparison:** the number of the last output compared, the samples stored but not yet compared, the results so far, missing outputs with their reasons, and its state: off, waiting, running, incomplete or finished | Small | No |
| Whether the solver has been released | Small | No |
| In a replay: the position in the history file | Small | No |

- **Solver and comparison have separate counters.** The solver is always ahead of the comparison for a while. In the example with a step of 300 s the outputs 144 and 145 are computed in the step that ends at 8,400 s and compared in the step that ends at 8,700 s. A restart between the two would lose them if only the solver's output were stored. The digest of the front could not show this, because the samples are not part of the front. They have a digest of their own.
- **They go into a directory beside the particle file.** The format of the particle file does not change.
- **Writing.** First the particle file, then the directory, then one small closing file. It names the SEP step and holds the digests of all parts. Without it, the restart does not exist.
- **Reading.** Every process checks the closing file and all digests *before* any part of the running state is changed. A missing part, parts of two different steps, or an old position in the history are refused on all processes.
- The shock source is restored first, before the SEP model builds its field line. Start-up asks for the front at the start time of the run, and the particle restart asks for it at the restart time. The restored table holds both.
- Once the solver has been released, its record is not needed.
- **Number of processes.** The MHD may continue on another number. The particle file in general requires the same number (Section 4.6), so a coupled run does too.
- Today a run of `srcSEP` writes one particle file and then ends. This design keeps that; repeated restart files are not part of it.
- **A second way, used as a check:** the MHD can be run again from the start. With the same program its solution is reproducible bit for bit, so the running digest must agree.

### 6.10 Three modes, one path

| Mode | Where the pieces come from | Program without the MHD library | Use |
|---|---|---|---|
| Live | The solver | Refused before anything runs | The aim of this proposal |
| Replay | A stored history file | Possible | Many particle runs with one shock |
| Off | – | Possible | Default. The SEP model behaves as today. |

- What a program *contains* is chosen when it is built (Section 8). What a run *does* is chosen in its input. The two are checked against each other at the start.
- The reader of the history file and its data types can therefore be used without the solver.
- The history file also holds the samples after the hand-over, so a replay makes the same comparison.
- A replay feeds the revisions in the same order and with the same coverage rule as a live run. The particle side cannot tell the two apart, and their results must be equal bit for bit.

### 6.11 What is stored for each output and angle

| Level | Content | Used by the particles in the first stages |
|---|---|---|
| 1 | Tracked and fitted radius, slope, normal, speed, the outputs that entered the fit; the number of compressions in the column, the distance to the prediction and to the next compression | Yes |
| 2 | Level 1, the plasma ahead of the front, its fast Mach number, the ideal compression for it | For the start rule only |
| 3 | Level 2 and the measured plasma behind the front | No; recorded and compared |

- The answers of Section 6.4 are stored at every level, each with its reason.
- Units are SI. Time is in seconds from the start of the drive, with a declared offset to the clock of the SEP run. Directions refer to the axis of the drive; a declared right-handed set of axes maps them to the inertial frame of the SEP run.
- A missing value is stored as missing, with the reason. The ideal compression is stored beside the measured one and never in its place.
- A complete history has about 15 MB on the medium mesh.

## 7. The loop

```text
start:
    read the event and the MHD input; make the identities
    check the mode against what the program contains    Section 6.10
    start MPI                                           as today, main_lib.cpp:268
    new run:  create the shock source at MHD time 0
    restart:  check the closing file, then restore the shock source
    cover the start of the run                          Section 6.2
    build the field line and the first background       as today, main_lib.cpp:500 and 1138
    restart:  read the particle file                    as today, main.cpp:1350

cover (step from t to t + dt):                          all processes; k = last output of the solver
    if the table is not complete:
        C = later of (t + dt + configured step)
                 and (end of the background interval that contains t),
            not later than the end of the event         in the time of the event
        K = first output at or after C                  converted to the time of the drive
        while k < K + 3 and the table is not complete:  complete: at the latest at H + 2
            k = k + 1; advance the solver to output k; track it; apply start, loss and hand-over
            after the hand-over: store the sample k
        hand the new revision to the front              the same bytes on every process
    if the table is complete and the comparison is on:
        while k < smaller of (last output at or before t + dt) and (H + 30):
            k = k + 1; advance the solver to output k; track it; store the sample k

compare (step from t to t + dt):                        q = last output compared; starts at H
    for each stored sample with q < number and time at or before t + dt:
        evaluate both fronts on the field line of the present step at the time of the sample
        store the result; q = number of the sample
    if q = H + 30, or the comparison is off and k = H + 2:
        write the comparison; release the solver

for each particle step from t to t + dt:
    cover (t, dt)
    prepare the ambient and the front at t              as today, main.cpp:1377
    compare (t, dt)                                     before the particles; the field line is that of this step
    move the particles                                  as today, main.cpp:1469
    if this is the step of the restart file:
        write the particle file, the directory of the shock source, the closing file; end
```

**Ends that are no errors, and ends that are:**

| Case | Outcome |
|---|---|
| The drive starts after the end of the run | The run has no front, and says so |
| The run ends before the hand-over | Normal end; the table is not complete; no comparison |
| The run ends within the comparison | Normal end; the comparison is *incomplete* and T12 is not passed |
| The MHD input ends before the outputs that a needed fit requires | An error. Where the input shows it, the run is refused at the start. |

A stop of the solver at output *H* with two speeds still open is a normal state at the end of a step.

A sketch of the interfaces. The final text belongs to stage L1.

```cpp
// Data types and file reader: usable without the solver.  SI units.
enum class Answer { yes, no, not_known };
struct FrontNode {                 // one angle at one output
  int output; double angle_rad;
  double tracked_radius_m;
  double radius_m, radial_speed_m_s;           // fitted; smoothed in angle from stage L4
  double radius_slope_m, speed_slope_m_s;      // of the spline, per radian, stage L4
  unsigned outputs_in_fit;         // one bit for each output of the window
  Answer position, same_front, fit, ahead, normal, faster, behind, ideal_jump;
  int reasons[8];
  int compressions;                // facing outward, in this column
  double prediction_error_cells, next_compression_cells;
  // plasma ahead (nearer and farther cells) and behind, Mach number, compressions
};
struct FrontPiece {                // one angle between two outputs
  int first_output; double angle_rad;
  double coefficient[4];           // radius as a cubic in time
  double least_radius_m, least_speed_m_s;      // at the ends or inside
};
enum class SourceState { no_front_yet, growing, handed_over, complete, lost };
struct FrontRevision {             // what the source hands over
  std::uint64_t number;
  double certified_until_s;        // everything up to here is known, "no front" included
  std::optional<int> first_output;
  std::vector<FrontNode> nodes;    // new ones only
  std::vector<FrontPiece> pieces;  // new ones only; empty before the second final output
  std::optional<HandOver> hand_over;
  SourceState state;
  Digest running;
};
struct FrontSample {               // the MHD front at one output after the hand-over
  int output;
  std::vector<FrontNode> nodes;    // speed from the backward fit
  bool complete;
};

// MHD library.
class ShockSource {
 public:
  static Result<ShockSource> Create(const ShockSourceInput&, std::shared_ptr<ProcessGroup>);
  static Result<ShockSource> Restore(const ShockSourceInput&, const std::string& directory,
                                     std::shared_ptr<ProcessGroup>);
  Status Cover(int output);                  // visits every output up to this one, in order
  int last_output() const;                   // of the solver
  FrontRevision Take();                      // the same on every process
  const std::vector<FrontSample>& Waiting() const;   // stored, not yet compared
  Status Compared(int output);               // acknowledges exactly the next waiting sample
  Status Save(const std::string& directory) const;
  Status ReleaseSolver();                    // refused while a needed sample is missing or waiting
};

// Particle side.  Knows nothing of MHD.
class GrowingFront {
 public:
  Status Append(const FrontRevision&);       // must continue the last one exactly
  std::shared_ptr<const FrontTable> Current() const;   // read-only version
};
```

## 8. The build

- The MHD library has its own makefile, which already builds it inside the AMPS build tree for a test application, with the AMPS compiler and the library's own fixed compiler options. The link uses the same way. An option such as `-ffast-math` given to AMPS cannot reach the solver.
- **Selection.** The input file asks for it with `makefile ExternalModules=models/axisymmetric_mhd`. Today 92 of 253 AMPS input files set this variable, but nothing reads it.
- **Two small changes of AMPS are needed.** One general hook in the top `Makefile`: for each listed module that offers it, build the module, add its include directory and link its libraries. A module that does not offer it is treated as today. And `Config.pl` must drop the old value when the application changes.
- **Without the selection** the SEP model is built as today and contains no solver. A run that asks for the live mode then stops with a message.

## 9. Rules of the earlier design that this one changes

The MHD library was first designed for use from files only. The table says what each old rule protects and how that is kept.

| Old rule | What it protects | How it is kept |
|---|---|---|
| The consumer reads sealed files after the solver has ended and never links the solver | Every particle run sees the same plasma | Published pieces never change; live and replay must agree bit for bit |
| No MHD at run time in the particle side's model | The particle model stays usable alone | The growing front takes pieces from anyone; the solver is known to one adapter file |
| No solver headers in the particle movers | Particles cannot depend on solver details | Unchanged |
| Each particle step uses one unchanging background | Consistency within a step | Unchanged; a view is read-only |
| No silent fallback or extrapolation | Errors are seen | Unchanged; *not yet known*, *no front*, *not usable* and *lost* are separate answers |
| Serial solver, no AMPS link, no event use | Limits of qualification | The first two are lifted stage by stage; event use stays excluded |

## 10. Cost

**Waiting time.** The particles wait while the MHD advances. The time per MHD step was measured on 30 December 2026 on one machine with 18 cores, medium mesh; the other columns multiply it by the number of steps of the stored run.

| MPI processes used by the MHD | One MHD step | To the hand-over, 5,981 steps | With 1,800 s of comparison, 6,941 steps |
|---|---|---|---|
| 1 | 0.543 s | 54 min | 63 min |
| 4 | 0.150 s | 15 min | 17 min |
| 8 | 0.077 s | 7.7 min | 8.9 min |
| 12 | 0.054 s | 5.4 min | 6.2 min |
| 16 | 0.044 s | 4.4 min | 5.1 min |

- More than 16 processes brought no further gain on this machine.
- The gather, the tracker and the restart files come on top. The tracker needs about 5 s for all outputs together. A coupled run has not been timed.
- **The finest mesh, 2,048 × 512,** took 13.2 hours on one process in the formal run, files included. Its time on several processes has not been measured.
- The shipped SEP example covers 36 hours of physical time, and the MHD is active in less than the first three. How the waiting time compares with the time the particles need has not been measured.

**Memory.** The stand-alone program used about 1 GiB on the medium mesh on one process. On several processes the fields of the solver are divided among them, and one process also holds the gathered fields at each output.

## 11. Stages

Each stage ends with its tests and a report. The next begins only when the owner orders it.

| Stage | Content | Where | Particles | Depends on |
|---|---|---|---|---|
| L0 | Close the decisions of Section 13. Fix on paper: the format of the history and of the revision, the time rule, the answers of Section 6.4, the rule for the shape with its width and order of operations, the prescribed fronts and the limits of the tests, and the outline of the particle tests T24 to T27. | Paper | No | The owner |
| L1 | The shock source: advance from output to output, the *same front* rule, the reading of the plasma ahead, start and loss, final speeds, certified pieces, the table with its digests, save and restore, replay | MHD library | No | L0 |
| L2 | The state at the hand-over, and the samples of the MHD front after it. The comparison with a straight line, in the tests only: motion only, no release rate. No drag law. | MHD library | No | L1 |
| L3 | The growing front on the particle side with the drag law it has, first fed from a file and tested alone. Then the build, the adapter, start-up and loop, the state "no front yet" everywhere in `srcSEP`, and the narrowed refusal of Section 4.6. Runs of `srcSEP` with the cap, a field line on the axis that starts well below the hand-over, the front as a diagnostic, and the comparison of Section 6.7 with the release rate per unit of efficiency and flux. | `sep_corona_swcme`, `srcSEP`, top `Makefile`, `Config.pl` | No | L2 |
| L4 | The front as radius against angle: its own intersection, and all the other places of Section 4.6 that assume a sphere | `sep_corona_swcme`, `srcSEP` | No | L3 |
| L5 | Admission of particles on such a front: source, boundary, connections that begin and end while particles are near. The detailed contract of T24 to T27 comes first. | `srcSEP` | Yes | L4, own decision |
| L6 | A physical corona and drive, one wind for both sides | MHD library | Yes | Its own design |

L1 and L2 touch nothing outside the MHD library. L3 is the first stage that changes the SEP model. L4 and L5 are the largest, and L5 is the least certain.

## 12. Tests

All limits are proposals. They are fixed before the first run of the stage they judge. *Equal* means bit for bit.

**The table of the front**

| | Test | Limit | Stage |
|---|---|---|---|
| T1 | The history of the shock source against the stand-alone program with the same input, the same build and the same time steps, one solver alone. Compared one by one: tracked radii, fitted radii and speeds, answers, outputs in each fit, coefficients. At the hand-over the one-sided fit is computed again from the radii. | Equal | L1 |
| T2 | Values completed during the run against values fitted after it, the hand-over as in T1 | Equal | L1 |
| T3 | Particle steps of 60, 300 and 450 s and an uneven sequence; a start of the drive that is no multiple of 60 s; a change of the background interval; a step that contains the completion of the table; a run that ends before the front, before the hand-over and within the comparison; a drive that starts after the end of the run. Compared: the history, the output numbers visited, the output numbers compared with their values and reasons, the final time of the solver. | Equal; every output visited once and in order, and compared once | L1, L2 |
| T4 | 1, 2, 4 and 8 processes; more processes than pieces; an error on the process that tracks; a failed allocation on one process | Equal histories; the same message everywhere | L1 |
| T5 | Save, restore on another number of processes, continue; and run again from the start | Equal histories and digests | L1 |
| T6 | Live against replay. In L5 also the particle records and the balances. | Equal | L1, L3, L5 |
| T7 | A prescribed moving front whose position, normal, speed and plasma ahead are known by formula, put through the tracker, the start rule, the table and the hand-over: see below. A piece that moves backwards as a second case. | Radius within 0.1 cell, speed within 0.5%; normal and plasma ahead: limits fixed in L0. The second is refused. | L1, L2 |
| T7a | The two examples of Section 6.3. The first, 1,800 then 900 km/s, is given directly to the polynomial and its certificate. The second, 950 then 820 km/s, goes through all rules. | Lowest speeds 744.43 and 797.53 km/s; below 800 km/s from 17.82 to 49.38 s and from 24.85 to 42.36 s. The first is refused by the *same front* rule on the two finer meshes, the second is accepted on all three. An error of the tracker in finding the positions is reported apart from these numbers. | L1 |
| T8 | Planted gaps before the start, after it, and off the axis. A second compression outside the front, with no gap at all, farther than one cell and nearer. Two smooth paths at the start. A front that ends while another compression appears within one cell. The plasma disturbed only behind the front, and only ahead of it. | Start delayed; run stopped; direction marked; far compression recorded and not taken; near one: position missing; two paths: no start; the replacement is followed, and the record says that only continuity was tested; *behind* refused with LK-11 still decided; *ahead* refused with LK-11 not known | L1 |
| T9 | A question beyond the certified time, also before the first piece; a changed, cut or foreign history file; a revision that does not continue the last one; calls out of order; a restart without closing file, with parts of two steps, with an old position in the history | Refused, each with its own message, nothing changed | L1, L3 |

**The hand-over and the shape**

| | Test | Limit | Stage |
|---|---|---|---|
| T10 | The shape, on a front known by formula with a cubic part in angle: see below. Continuity of position, normal and speed at the hand-over, at every angle. | Continuity to rounding. Limits for normal, normal speed, area, curvature and inflow: fixed in L0 | L2 for the nose, L4 |
| T11 | All outputs after the hand-over are changed. Then only *H* + 1 and *H* + 2. | The state at the hand-over and the front after it are equal. In the second case exactly the three pieces before the hand-over change. | L2, L3 |
| T12 | The continued front against the MHD over 1,800 s: see below | Radius within 0.5% | L2 for the nose, L3, L4 |
| T13 | Axes: a known vector off the axis and a known signed normal speed, there and back; a left-handed set | Rounding; refused | L1, L3 |
| T14 | The growing front with a table taken from a history that is quadratic in time. Then with one taken from an existing prescribed history, against that history. | The first to rounding; the second within an interpolation error computed beforehand from its derivatives | L3 |
| T15 | Intersection of the front with the field line, on the axis and off it on a curved surface, against an independent calculation. A line that only touches and a line that meets twice. | Within the position tolerance of the SEP model; both reported as what they are | L3, L4 |

*T7 and T10 in detail.* One front is prescribed by formula and fixed in L0: flat near the axis, with a flank near 44° and a cubic part in angle, like the computed one. It moves with a known speed at each angle. It is sampled on the three meshes with the fixed 5°. One column in the reach of the outer spline is masked. Checked are, also *between* the columns and on both sides of the hand-over: the radius and the speed, the signed normal, the normal speed, the area, the curvature, the inflow, and the lower bounds of radius and speed. The same without and with an added small scatter of the radii, and one hour and 24 hours after the hand-over. Planted defect: the slopes of the local parabolas, as in draft 3.0. The curvature must find it.

*How the limits are set.* An error ε of the normal, in radians, changes the inflow divided by the field component along the normal by a fraction of at most

```text
epsilon * ( |w_t| / (w . n)  +  |B_t| / |B . n| )        w = (dr/dt) e_r - u
```

to first order, where *w* is the velocity of the front along its ray relative to the plasma, *B* the field, and the index *t* marks the part along the surface. This is the geometric part of the release rate. The owner states the error of the release rate that may be tolerated (LK-15), and the limit for the normal follows for the geometry of each test. Density, speed and field of the plasma ahead get their own shares. A test in which *w* · n or *B* · n falls below a declared least value is refused and not judged. Close to a limit the exact rate decides and not this formula. All shares are set before any output is looked at that they judge. Until then the limits of T7 and T10 are the errors of the prescribed front with exact radii on the coarsest mesh, plus an allowance for the scatter, fixed in L0.

*T12 in detail.* In L2 the continued front is the straight line of the test. In L3 it is the drag law of the SEP model with zero drag, which must agree with that line to rounding. The reference for both is the tracked position in the MHD at the 30 outputs after the hand-over, on the medium mesh. The measure is the largest relative difference of the radius, over all of them and, in L4, all columns out to 35°. All 30 outputs must be there. If one is missing, the test is not passed but *incomplete*; with the comparison switched off it is *skipped*. The differences in speed, normal, margin over the fast wave, jump and release rate are reported with their signs. They have no limit until the owner has stated the errors that may be tolerated (Section 13). **The 0.5% is an engineering limit for the position and says nothing about the particle source.** The stored runs give up to 0.39% on the medium and on the coarsest mesh, so the limit is no prediction.

**The coupled run without particles**

| | Test | Limit | Stage |
|---|---|---|---|
| T16 | The two winds and the two compressions of Section 6.5, on the axis and at the connection | Reported, no limit in this stage | L3 |
| T17 | A program without the solver, and a program with it whose run has the link switched off, against the present SEP model | Equal results; no solver symbol in the first | L3 |
| T18 | The library built through AMPS against its own build | Equal solver data | L3 |
| T20 | Times of solver, gather, tracker, waiting and particles in a coupled run | Reported | L3 |
| T21 | The clock: a prescribed front whose drive starts at a declared offset meets a fixed point of the field line at the time given by formula, crossing it and not grazing | Position at that time within the position tolerance of the SEP model; time within that tolerance divided by the speed of the crossing | L3 |
| T22 | A coupled run stopped, restarted and finished against the uninterrupted run, on the same number of SEP processes: front, field line, running digest; in L5 also the particles. The stops are named by both clocks, and the test checks that the intended state was reached: see below. | Equal, the waiting samples and the comparison included | L3, L5 |
| T23 | A coupled run in which the front appears after the start of the run; without particles in L3 | The run goes through; no front is reported before the start | L3 |
| T28 | A smooth compressive wave that is no shock | Its width and its missing jump are reported. If it passes LK-11, the report says that LK-11 alone does not show a shock. | L1 |

*The stops of T22.* With a step of 300 s and a background interval of 600 s the solver takes several outputs at once, and some states are never met at the end of a step.

| State to be restored | Step, background | Stop at | Last output of the solver, last compared |
|---|---|---|---|
| Before the first front | 300 s, 600 s | 1,800 s | 38, none |
| Exactly the first output with a front is final | 60 s, 60 s | 2,760 s | 50, none |
| Hand-over found, two speeds open | 300 s, 600 s | 8,100 s | 143, none |
| Table complete, two samples waiting | 300 s, 600 s | 8,400 s | 145, none |
| Within the comparison | 300 s, 600 s | 9,000 s | 150, 150 |
| Solver released | 300 s, 600 s | after 10,380 s | none, 173 |

The numbers hold for the medium mesh, a drive that starts with the run, and the start of the front at output 47. Planted defect: a restart that drops the waiting samples. It must be found at the stop at 8,400 s.

**Particles**

T19 and T22 would also pass in a run that releases no particles. The tests below cannot. Their outline is fixed in L0, their detailed contract before L5. Each is made live and as a replay.

| | Test | Limit | Stage |
|---|---|---|---|
| T19 | The history with particles on and off; the run with particles must have released some | Equal; number above zero | L5 |
| T24 | *A front that appears within a step.* Start at 2,820 s in a step from 2,700 to 3,000 s, field line across the front, constant release rate *Q*, *N* time samples with *N* divisible by five, each standing for 300 *Q*/*N*. Then the hand-over at 8,580 s within the step from 8,400 to 8,700 s. | First step: 3*N*/5 samples, together 180 *Q*; 0 and 300 *Q* are the two likely errors. Second step: 300 *Q*, of it 180 *Q* before and 120 *Q* after the hand-over. None before the start; first moves of the right length; none released twice. The same with a step that ends exactly at the start: nothing is released in it. | L5 |
| T25 | *Release beside a curved front.* The surface, its normal, speed, area and curvature are given by formula. Release rate and compression belong to the point where the line meets the *front*. The release point, its foot point and the escape belong to the *release surface*, the foot point plus the release distance along the normal. Both directions of the magnetic field. | All of these agree with the formula; the rate has the size of the field component along the normal in its denominator, so it does not depend on the direction of the field; lines that touch, meet twice, hit the edge or miss are told apart. A front that has one radius at each angle but whose release surface folds is refused, and so is a point with two possible foot points: on all processes, with random numbers and balances unchanged. | L5 |
| T26 | *Return to the front.* A particle that stays ahead and one that is overtaken. One that is already behind the front when the front appears. A connection that appears and disappears within one step, also for less than a quarter of it. | Without scattering: first contact at the time given by formula. With spatial diffusion: the share of contacts between two positions at distances *d*₀ and *d*₁ ahead of the front is exp(−*d*₀*d*₁/(κΔ*t*)), within the statistical error. Each case ends in exactly one record of the end of a particle, or the step is refused on all processes with particles, random numbers and balances unchanged. Number and energy balance. The same with the stored search table on and off. | L5 |
| T27 | *Planted defects:* no release at all; normal with the wrong sign; radial instead of normal speed on the flank; active time counted twice; a surviving particle deleted; the rate of growth of the release distance left out | Each found by a named check of T24 to T26 | L5 |

- **T7, T15, T21, T24, T25 and T26 are the independent checks.** T1 to T6 show that parts agree with each other; they cannot show that the front is right.
- The release rate of T24 and T25 is the efficiency times the proton density times the inflow times the magnetic flux of the tube, divided by the size of the field component along the normal.
- Each test of a rule gets a planted defect that it must find.

## 13. What is left to decide

The table lists the owner's decisions that close stage L0. The second review gave a recommendation for LK-13 to LK-21; where it asked for more, this is taken into the last column. LK-22 and LK-23 are new.

| | Question | Recommendation |
|---|---|---|
| LK-13 | Is LK-11 tested at outputs only, with *not known* treated as *no* for start and loss (Sections 6.3, 6.4)? | Yes. The two are stored apart. Between outputs the particle side decides at each instant. |
| LK-14 | The *same front* rule: one cell around the prediction, no other compression there (Section 6.4)? | Yes, on the complete list of compressions. The stored run needs 0.10 cells out to 35° and 0.44 out to 40°. |
| LK-15 | Which errors in arrival time and in the release rate may the front after the hand-over have (Section 6.7)? | Leave them open until a physical use is planned, and state them before any drag is chosen. The comparison that reports them is built now. |
| LK-16 | The field line of the first coupled runs? | A controlled open line on the axis that starts near 4 R☉: below the earliest start of the front on the three meshes, 5.1 R☉, and above 2.5 R☉, where the ambient of the example becomes usable. The run must show that the front meets the line before the hand-over. The case of April 2013 later, as a test of its own. |
| LK-17 | The cap in stage L3 only for a line on the axis, checked by the run (Section 6.6)? | Yes. Lines beside the axis wait for L4. |
| LK-18 | The shape: smoothed values, spline slopes, and after the hand-over every angle with its own smoothed speed (Sections 6.6, 6.7)? | Yes; the front that only grows as a comparison. |
| LK-19 | A rebuilt program continues a run: allowed (Section 6.3)? | Yes, as a new line of results. It stores the restart it came from, both program identities and the record of the reference it reproduced, if any. Equality is claimed only over the interval that was reproduced. |
| LK-20 | Improve the tracker first, so that the front starts closer to the Sun (Section 6.4)? | No. Accept the late start for the wiring and name the missing part in every result. The late start is judged again when the reading of the plasma ahead and the use of all compressions are built. The study of Section 6.4 expects little from them alone. |
| LK-21 | The limits of T7, T10 and T14? | Set in L0 from prescribed fronts, before the code of L1 exists, by the method of Section 12. |
| LK-22 | How many outputs enter the fit at the hand-over (Section 6.7)? | 13 instead of 7. |
| LK-23 | The release distance on a front that is no sphere (Section 6.6)? | A fixed length in stage L5, with the check against folding. The fraction of the shock radius is refused there until it is defined. |

## 14. What changed from draft 3.0

The numbers are those of the findings of the second review.

| | Draft 3.0 | This draft |
|---|---|---|
| 1 | Value and slope of each local parabola entered the front | Values only; slopes from one spline through them; the order of operations is part of the format (6.6) |
| 1 | Seven outputs in the fit at the hand-over | Thirteen (6.7) |
| 2 | No condition on the release surface | It must not fold; fixed distance; the fraction refused until defined (6.6, T25) |
| 3 | One counter for solver and comparison; the MHD front after the hand-over had no path to the particle side | Two counters, stored samples, comparison on the field line of the step, release only after the last one is compared (6.7, 6.9, 7) |
| 4 | *Same front* judged from the compression the tracker had selected | From all compressions; two within a cell are a missing position; tried on all stored outputs (4.2, 6.4) |
| 4 | The reading of the plasma ahead described in words | Cells, limits and the way to the axis fixed; tried on all stored outputs (6.4) |
| 5 | T7 used an example that the *same front* rule refuses | One example for the polynomial alone, one that passes the rule and must be found (T7) |

**Statements of draft 3.0 that were wrong:**

- *"The normals of the medium and the finest mesh, both smoothed, differ by at most 0.12°, 1.2° and 3.8°."* These numbers belong to slopes taken from the smoothed values with differences between columns, and were sampled only at columns. The front that draft 3.0 prescribed differs by 1.6°, 1.9° and 5.9°.
- *The same linear operation makes position, normal and speed belong together.* This is true for radius and speed. The slope of the local parabola was a second, different operation.
- *`Compare`: "at or below the last output: no effect".* Read with the solver's counter, this drops the first two of the 30 comparisons.
- *The table with the start of the front* used the steady wind as the plasma ahead. The measured plasma gives the same Mach numbers.

**What this draft does differently from the review:** the review offers three-point slopes as a candidate and a fit with continuous curvature as a second option. This draft takes the second, because the curvature decides about the release surface. The review left the difference of 4.6° between the meshes after 24 hours open; its main cause is the fit over seven outputs. Section 14 of draft 3.0 lists the changes from draft 2.0.

## 15. Risks

1. **The solar part of the MHD library is not qualified.** Nothing computed with the link is a result about the Sun until it is.
2. **Two winds** (Section 6.5). In the first stages the strength of the shock is not that of the MHD.
3. **The front depends on a tracker with gaps.** A new drive or wind can produce gaps where the test problem has none, and the run then stops.
4. **The reading of the plasma ahead is new.** On the stored outputs it works at every column that is needed. With another drive or wind it may refuse more often; the front then starts later or the run stops.
5. **Acceleration below about 5 to 7 R☉ is missing.** This is where real shocks can accelerate particles strongly.
6. **The front after the hand-over is too fast,** by 4 to 5% after half an hour in the test problem, and nothing is known about later times. Release rates out there inherit this error.
7. **No rotation and one axis of symmetry.** The angle between the field and the shock normal has an error that grows with radius.
8. **Particles are refused today** on a cap given as a table. The work of stage L5 is not yet known in detail.
9. **The particle side handles one field line** and has no plasma behind the front.
10. **The hand-over speed is a fit over twelve minutes.** A front that changes its speed quickly at that time gives a poor continuation. The comparison shows it, but only afterwards.
11. **A run can stop hours after its start** because the front misses the end point or the observer. Today this is found at creation.
12. **The front beside the axis has been judged on one test problem.** Another front may be concave somewhere. The release surface can then fold, and the run refuses to release particles there.

## 16. Evidence and sources

| What | Where in the repository |
|---|---|
| Stored formal run, three meshes | `test_output/axisymmetric_mhd/amhd-stage-b.kVHLOclh/`, cases `localized-mid`, `localized-fine`, `localized-finer` |
| Scripts and results that draft 2.0 used: Section 4, and the normals with unsmoothed speeds in 6.7 | `test_output/axisymmetric_mhd/amhd-link-proposal-v2.VM4Ojrw7/` |
| The first review's own calculation and its package | `test_output/axisymmetric_mhd/sep-shock-link-review-v2-20261231/` |
| The check of the first review and the numbers it led to in 4.2, 4.5, 6.3, 6.4 and 6.7 | `test_output/axisymmetric_mhd/amhd-link-review-response.rP3y0hH2/` |
| The second review's own calculation and its package | `test_output/axisymmetric_mhd/sep-shock-link-review-v3-20261231/` |
| The check of the second review; all compressions of the stored run; the shape, the release surface, the fit at the hand-over, the plasma ahead, the replay of the loop | `test_output/axisymmetric_mhd/amhd-link-review-response-v3.x64n3ELp/` |
| Times per step (Section 10) | `PARALLELIZATION_PROPOSAL_v1.md`, Section 6; `DECISIONS.md`, record 80 |
| State of the library | `STATUS.md` |
| The frozen design of the library | `AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md` |
| The design of a physical corona | `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v5_1.md` |
| Solver, tracker | `include/amps_mhd/meridian_solver.hpp`, `analysis/include/amps_mhd/analysis/meridian_tracker.hpp` |
| Front of the particle side | `src/models/sep_corona_swcme/shock_front/`, `srcSEP/adapters/reduced_shock_background_adapter.cpp`, `srcSEP/reduced_shock_geometry.cpp` |

- The directory `test_output/` is not part of the repository. The scripts and their results can be sent with this document.
- In the stored runs of the two coarser meshes the solver was stepped together with a second, comparison calculation. A run for the link has the solver alone, and its time steps can differ slightly.
- The scripts read stored results and judge nothing. Those for Section 4.3 evaluate the fast Mach number with the steady wind of the run as the plasma ahead of the front; those for Section 6.4 read the plasma from the stored output.
- The list of all compressions was made with the library's own tracker, unchanged, on the stored outputs.
- The angles of the wind's field in Section 6.7 are those of the design of a physical corona at 20 R☉; the value at 30 R☉ is this document's arithmetic with the same wind speed.
