# Periodic correction exposure pilot

Launch `--fo-gauss-pilot electron|ion on|off phase0|phase1` in a new directory
per run, with the NORM laboratory-current periodic full-orbit build and
4³ cells per block. Run 128 physical PIC steps on an 8³ mesh, h=1, dt=1/8,
theta=1/2, Bz=1/8 and E=0 at launch. The two signed species occupy the same
three-quarter-cell offsets with represented weight 1/16 each, giving exact
initial neutrality. The electron velocity is cos(2 pi (x/8+phase))/128 in
the x direction. The ion is initially stationary. The prescribed phases are
0 and 1/16 cycle. Compare paired ON/OFF cases at identical phase, rank
layout, initial particles and time levels. Using this deterministic launch
allows signed particle, velocity and field differences to be distinguished
from changed random numbers. No external dataset is used.

Every ON step executes the real correction hook after the physical push and
exchange. Use the strict 1e-10 fractional compatibility and the existing
A/B defaults, with the correction scheduled once per physical step. Record
the volume norm of the pre-event full density request and its error bound.
A real request exceeds that bound. An accepted move must also have a
positive lower bound on the actual objective decrease. Count every event
including refusals or no-ops. The development exposure criterion is exactly
128 scheduled, at least 32 genuine requests, and at least half of those
requests committed. Insufficient activity gives SKIPPED for an efficacy
claim. Missing events, nonfinite inputs and corrupted callbacks are ERROR.

The OFF arm advances the same physical time levels and maintains its charge
history for measurement. The reports contain both Gauss norms and represented
species moments each step. These measurements are development diagnostics.
Application qualification requires independently budgeted transport errors,
disjoint OFF calibration and held-out particles, spatial strata and grid and
timestep comparisons. No physical unsupported-charge ceiling is inferred from
this cold periodic fixture.

For independent spatial and temporal comparisons append two arguments,
`uniform|taper base|half-dt|half-h`. The physical box has side 8 and all
arms end at time 16. The base mesh has 8³ cells, h=1, and dt=1/8. Half-dt
uses 256 steps and schedules correction every two steps. Half-h uses 16³
cells at the base timestep. Compile the fine deck with 8³ cells per block and the coarse deck with 4³, so both keep two physical blocks per axis plus the periodic images. The driver checks the physical widths and cell count before loading. Use marker weight proportional to cell volume.
For the taper multiply the initial density by
`clamp(abs(x−4)−0.5,0,1)` for both species. It produces an empty region
and two partially populated flanks. Run the same deterministic loading with
correction off and on. Score the 128-event exposure card separately on
each trajectory. Record the signed ON/OFF change in the final residual and
species moments for each independent refinement. Unbudgeted changes remain
development measurements.
