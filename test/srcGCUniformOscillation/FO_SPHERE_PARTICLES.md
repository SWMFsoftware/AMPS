# Full-orbit spherical particle boundary

## Switching the physical impact policy

Build the bounded, three-dimensional NORM full-orbit application. To
reproduce the local-weight campaign in a private AMPS build tree with its
usual shared library installed, configure the full-orbit deck and apply
the following changes to the generated working input. These select the same
bounded topology as `input/test/fo-gauss-bounded.input`, the required 4³
cells per block and the unequal-weight transfer control.

```sh
./Config.pl -application=test/fo-application-screen-norm -amps-test=off \
  -spice-path=nospice -spice-kernels=nospice -link-option=./share/lib/libSHARE.a
sed -i -e 's/BlockCells=16,16,8/BlockCells=4,4,4/' \
  -e 's/ParticleWeightMode=SpeciesGlobalParticleWeight/ParticleWeightMode=SpeciesLocalParticleWeight/' \
  -e 's/^\( *define _PIC_BC__PERIODIC_MODE_ \)_PIC_BC__PERIODIC_MODE_ON_/\1_PIC_BC__PERIODIC_MODE_OFF_/' \
  fo-application-screen-norm.input
make -j6 amps
```

Both example
files use ordinary runtime input syntax. A bare file activates the registered
sphere in the bounded SW-1 application. Its flow and particle loading come
from the usual `application-screen.params`. Run each case in a fresh working
directory. The command below uses the linked impact fixture, which supplies
its own particles and fields.

```sh
mpiexec -n 4 /path/to/amps --fo-sphere-particles absorb -i /path/to/AMPS/test/srcGCUniformOscillation/sphere/absorb.in
mpiexec -n 4 /path/to/amps --fo-sphere-particles ambipolar -i /path/to/AMPS/test/srcGCUniformOscillation/sphere/ambipolar.in
```

The positional policy selects the fixture's **independent expected outcomes**.
The executable reads the physical policy from the file. An omitted file
selects ordinary absorption. For SW-1 use `amps -i FILE` with the bounded
full-orbit application packet. A standalone application can use the collective
typed API with the same policy. Call `Select(Policy::Ambipolar)` after MPI
initialization and before allocating centre data. Assign `Interaction` to
the registered sphere's `ParticleSphereInteraction` callback. A wrapper
can sample absorption/reflection and return the library's disposition to the
mover. The normal ECSIM timestep brackets the physical push with
`BeginSweep()` and `EndSweep()`. A driver invoking the mover directly must
bracket its call itself. [Library API](../../src/pic/ecsim/sphere_particle_boundary.h)

## Equations and algorithm

In the stationary body's frame let the incoming marker carry signed charge
$q=w_{\rm block}w_{\rm individual}q_s$. For each physical Cartesian cell
containing a first contact the admission policy stores a signed charge $Q_c$.
On a fresh ambipolar launch all budgets begin at zero. A completed-step
restart restores each signed budget before the first resumed push. In
`absorb` every incident marker is removed. In
`ambipolar` the decisions at contact are:

| Incident marker | Absorption condition | New cell budget on absorption |
|---|---|---|
| Positive | $Q_c<q$ | $Q_c+q$ |
| Negative | $Q_c\ge |q|/2$ | $Q_c+q$ |
| Neutral | Always | $Q_c$ |

This discrete model regulates local collection using represented marker
weights. Unequal weights can leave negative charge in a cell. Impacts in
different cells have independent budgets. For simultaneous mixed-species
arrivals the serial order can change which markers are collected. The
parallel implementation serializes decisions on each owner. It provides no
ordering by continuous impact time across MPI ranks. Changing marker weights
or the mesh can change the modeled collection.

For a single cell and a positive charge magnitude $a$, a sequence
$+a,+a,-2a$ makes both equality cases observable. The first marker brings
the budget to $a$. The second sees that exact budget and reflects. The third
meets the negative-species threshold at equality, is collected in full, and
leaves $-a$. The linked fixture exercises these thresholds with two competing
positive arrivals and an independent contact cell. The numerical model
admits whole markers, so a negative final budget is a legitimate result.

A refused charged marker reflects at the geometric first contact. For outward
unit normal $n$ the outgoing velocity is $v'=v-2(v\cdot n)n$. The host
Lapenta mover has already completed the velocity update. It advances the
remaining drift time with $v'$ and places the surviving marker on the actual
destination owner. An optional insulating surface store independently
deposits each **absorbed** $q$ with the centre charge shape at contact. The
particle admission budget is in units of charge per contact cell. Using the
density stored under the eight CIC weights as the admission budget would
change the threshold. Neither the admission rule nor reflection solves a
surface potential.

The implementation uses the registered sphere, bounded fixed mesh and
single-threaded host MPI full-orbit mover. Only ambipolar mode reserves the
extra centre checkpoint slot. The MPI work window covers blocks touching the
sphere; concurrent launch ranks lock the owner while reading and updating a
contact cell. At the end of every complete sweep owner centres hold the charge
for a restart. Block-local statistical weights are published by their owners
during the sweep so a reflected marker preserves its represented population.
Global-weight runs omit the weight table. This reference MPI implementation
has one exclusive target-rank lock per charged impact; cluster throughput
depends on the surface collection rate and partition.

## Verification contract

Use one and four MPI ranks, 4³ cells per block, two physical blocks per
axis, $h=1$, $\Delta t=1/4$, two opposite unit charges, $E=B=0$ and a sphere
of radius 1.0625. Launch signed markers from known offsets at the poles. The
six prescribed events exercise an initial electron, two simultaneous positive
markers, an independent cell, an exact half-weight acceptance tie, and the
strict positive-species cap. At four ranks the two ions must start on distinct
owners. On a block-local build the two blocks have a factor-of-two weight
contrast. After every push check species absorption counts, surviving count,
direction, speed and represented weight, the cell budget, and the independently
evaluated CIC charge in every cell. The absolute tolerance in these NORM
units is $10^{-12}$. Expected absorption accepts all eight arrivals;
ambipolar collection accepts three positive markers and one negative marker,
and four survive. The exact identity of the winner among equal contenders
does not affect these observables.

Use the same ambipolar file with the extra arguments `write CHECKPOINT`,
`resume CHECKPOINT`, or `whole UNUSED` to test the actual ECSIM step and
completed-step restart. A positive marker arrives at step one, step two is
empty, and step three brings an electron to the same cell. Compare both
signed charge histories in the uninterrupted and split runs. The integrated
free charge must be one positive macrocharge through step two and return to
zero at step three, within $10^{-13}$ of the incident charge. A zeroed
admission budget would reflect the final electron. The earlier prescribed
field test independently checks wrong policy selection. These are deterministic
numerical checks with no observational inputs.
