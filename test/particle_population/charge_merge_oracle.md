# Local verification of the charge-preserving particle merge

This development check exercises the production weight kernel, the shared
population planner and the bounded composite-nodal interpolation operator.
It requires a C++17 compiler, Python 3.8 or later and no observed data. No
particle lists are committed. The tests compare algebra on fixed particle
states, with the field and transport frozen. They make no claim about the
subsequent force error, connected trajectories, performance or release.

## Contract and reference

A group contains 16 positive weights of one species in one Cartesian
cell. Only weights change. Exactly one old weight vanishes, the other 15
must stay positive with both weight ratios bounded by the supplied limit.
Directly check the weight stored as a binary64 correction and reread via
the block base. In normalized lab units, preserve the following sums.

* Number, all three momentum components and kinetic energy. Species mass
  and the factor of one half cancel between the two sides.
* The trace of the pressure tensor using a **single** pre-edit bulk
  velocity. Changing the pressure tensor's individual components or the
  current distribution is still possible.
* Each of the eight leaf-corner charges and each independent nodal charge
  after the transpose of the 2:1 trace. Positive and negative unit charge
  are used in separate checks. No cancellation between species is allowed.

The verification uses exact rational values of the binary64 data. For
each scalar row require an error no larger than 2e-13 of the sum of
absolute contributions from both sides. A zero scale requires exact
agreement. Apply the same check to the actual double-precision deposited
master charges against exact direct deposit. No noise or thermal floor is
added to any limit. This tests conservation to storage precision, not
bitwise equality or the independent cumulative transport limit.

The reference matrix uses the eight monomials 1, x, y, z, xy, xz, yz,
xyz in cell coordinates, plus vx, vy, vz and the squared speed in the
lab frame. This is a change of basis from trilinear shapes with the same
kernel. Integer elimination gives its exact rank independently of the
implementation's floating-point pivot choices. A full-rank group has
four free directions. Requiring 10 fixed survivors would generically be
overdetermined. Rank deficiency is an intentional refusal here, even
though some lower-dimensional groups could admit a different algorithm.

The two endpoints of a feasible direction have positive step lengths a
and b in opposite senses. Drawing the positive endpoint with probability
b/(a+b) leaves every individual weight unchanged in expectation. Check
this property on a fixed full-rank tuple by probing the branch switch,
using the actual stored endpoints. This conditional property alone does
not establish unbiased ensemble histories after transport and reselection.

The geometry is a bounded cube of side six in tick units. Coarse cells
have width two. The middle coarse cell is refined into eight leaves of
width one. On the refined cube boundary each odd coordinate selects a
half-weight interpolation between its two even neighbors. At the center
the odd triple is independent. This geometric reference does not use the
operator's trace table. Compare the transpose deposit against the AMPS
operator on a coarse leaf and every child, including the edges and faces.

Include invalid storage, ratio and singular groups, high bulk velocity
with tiny thermal spread, unequal weights, both charge signs, permutations,
arrival exclusion and the trigger threshold. Require actual accepted edits.
Plant independent changes to position, velocity, weight and a constrained
master. Each must be detected even if total weight is conserved. A missed
criterion is FAIL. A malformed exchange, build or execution failure is
ERROR. Missing required exposure withholds the result.

## Separate diagonal-moment diagnostic

Run a second set of checks with diagonal pressure conservation. Replace
the scalar squared-speed row by three rows vx², vy² and vz². The matrix
then has 14 rows and only two free directions. Require the same moment,
draw, rejection and scatter checks plus each diagonal thermal moment. A
pair of opposite velocities rotated to another axis demonstrates why a
scalar trace check alone cannot detect pressure anisotropy. Preserve
each exact no-feasible-chord prediction separately. A matched refusal
is a rejection test only. Require both actual feasible endpoints on a
coarse and a fine leaf, for both species, in each candidate. Log every
rank and active planner count. Keep the 12-row and 14-row results separate.

In the diagonal run, evaluate the thermal to raw kinetic energy ratio of
each cold drifting tuple with rational arithmetic. Check that an unresolved
tuple returns no weights for either draw. Then translate the velocities
to a smaller drift while preserving their exact differences and repeat the
original rank and endpoint comparisons. A zero velocity group must also
be refused. The scalar method retains the original fixtures unchanged.

## Reproduction

From the AMPS root, choose a fresh output directory for each invocation.

```bash
out=$(mktemp -d test_output/gc_pic/charge-merge-oracle.XXXXXXXX)
g++ -std=c++17 -O3 -ffp-contract=off -Wextra -Werror -Wpedantic -Wall \
    -Isrc/pic test/particle_population/charge_merge_oracle.cpp \
    src/pic/particle_population/population_{amps,dispatch,phase_space,weights}.cpp \
    -o "$out/oracle"
python3 -B test/particle_population/charge_merge_oracle.py "$out/oracle" "$out/scalar"
python3 -B test/particle_population/charge_merge_oracle.py "$out/oracle" "$out/diagonal" --diagonal
```

The Python driver generates dyadic coordinates and velocities with
initial seed 28054. It includes a translation by 2^30 of a small velocity
spread and a non-dyadic storage base of 0.7. The planner uses its own
production random stream at seed 8054 and push 1. No MPI runtime, OpenMP
team, mesh file or external random tape is required. Each folder contains
the input exchange, the response for every call, and a JSON score with
the actual number of feasible groups. Each projected state must agree
with the independently selected endpoint to 1e−11 of the input weight
sum. Identify the selected draw branch on the 53-bit grid, then check
the conditional mean against the same 2e−13 relative tolerance.

The two methods can refuse different groups. The 14-row test scores a
refusal only when exact enumeration of all 120 projected pair directions
also finds no feasible chord. It makes no statement about every possible
direction in the nullspace. The rank test for retaining exactly the first
ten records separately shows that their columns do not span the full
right-hand side for a specified fixture. Other survivor choices require
their own test. The effective sample count, repeated sweeps, force
response and full AMR transport have separate qualification criteria.
