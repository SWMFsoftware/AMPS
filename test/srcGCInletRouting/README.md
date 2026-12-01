# GCV-18(c) prescribed routing and D36 owner verdicts

This test drives the production `PIC::TimeStep()` on an empty bounded
8³ mesh with four cells per block. An ordinary vacuum field step precedes
the prescribed inlet event. The adapter supplies one event through
`ECSIM::Inlet::Configure` and `Submit`, then lets the normal particle
exchange, owner hook and next deposit run. The field observer sees the
accepted marker in the first deposit. Its first push occurs in the next
ordinary timestep. The optional native checkpoint witness uses D37.

The code length unit is one cell. We set \(c\Delta t/h=100\), using the
compiled exact light speed in SI and \(c=1\) in NORM. The incoming
parallel speed obeys \(v_\parallel\Delta t/h=2.5\). The initial field
gives \(|\Omega|\Delta t=4\) with direction \(0.6\hat{x}+0.8\hat{t}\),
where \(\hat{t}\) is the first transverse direction with a distinct
rank owner across the inlet face's block edge. This gives an
independent expected normal displacement of 1.5 cells and transverse
displacement of 2 cells. The electron travels at \(0.025c\).
The injected represented count sets \(\omega_{pe}^2\Delta t^2=0.01\)
for a single marker in one cell. Each rank's blocks have a different
exact power-of-two multiple of that count as their base weight.

In the disagreement controls the owning or injecting rank's endpoint
stencil is changed after the ordinary push. A change of the orthogonal
magnetic component on x layers 1 and 2 leaves the raw layer 0 unchanged.
At the endpoint, the S₂ weights \((1/8,3/4,1/8)\) and derivatives
\((-1/2,0,1/2)/h\) give the intended transverse slope from the three
values \((0,-Gh/3,2Gh)\). The signed defect
\((m v_\parallel/q)\boldsymbol B\cdot(\nabla\times\boldsymbol B)/|B|^3\)
is 0.2 to round-off there, above the D32 cutoff of 0.1. D25 folds the
normal stencil at the inlet face onto layer 0 and keeps its derivative
zero. The nonfinite controls put a NaN in one positive-weight electric
corner at x=1, outside the inlet face stencil. The pre-step therefore
continues to use the unchanged inlet. Restore the modified field
copies in the boundary callback after the owner verdict and before
deposit. The existing production field hooks are read without
changing the C++ physics.

| Case | Required evidence |
|---|---|
| `local` | One local crossing, acceptance, deposit, tracking birth and next push |
| `synchronized` | One sender diagnostic, one remote owner acceptance with the exact represented weight and one first deposit and push |
| `exit` | One immediate domain exit, zero endpoint gathers and zero deposits |
| `missing-route` | Temporarily disable the known route's send-map entry and get the typed routing error before gathering the endpoint |
| `sender-out` | Sender's finite D32 failure is forwarded and owner accepts |
| `owner-out` | Sender's finite success is forwarded and owner excludes once |
| `sender-nan` | Invalid sender diagnostic is forwarded and owner accepts |
| `owner-nan` | Owner's typed InvalidField error occurs before its boundary callback and leaves zero deposits and exclusions |

The checker uses exact counts and event keys. It independently
computes relative torsion from the gathered field and gradient. The
first-deposit velocity current is \(\hat J-J_M+ E_{conv}\mathsf M E^{n+\theta}\).
Compare its three components at each of the marker's eight CIC corners
to \(q_G w W_c \ell_{conv}\overline V/V_G\), using the next push's observed
midpoint velocity and checking that it reads the same deposit generation.
Take the maximum Euclidean current difference over the eight corners
and divide by the maximum Euclidean reference current. The inclusive
limit is \(10^{-10}\). Require a nonzero reference current and a
round-off indicator at most \(10^{-11}\). The indicator uses 100 times
IEEE double unit round-off times the largest corner norm of the sum
of absolute current terms, divided by the reference current. The raw
trace retains the deposited and push-derived current at each corner.
The tracker must
emit one birth and its first point for each accepted marker. Repeating
the owner hook with an empty pending set must leave the tally unchanged.
The native checkpoint witness saves the accepted marker after owner
resolution, counts it, clears live particles, reloads it and verifies
the independently encoded identifier, exact weight and next push.
This checkpoint tests the same particle record layout on a fixed mesh
and keeps the field state in memory.

Use the usual AMPS configuration with `test/gc-inlet-routing-norm` or
`test/gc-inlet-routing-si`. Compile in an isolated build tree. To run
the witness with native restart, additionally set
`define _PIC_GC_MARKER_ID_MODE_ _PIC_MODE_ON_` in a private build input.

```sh
python3 test/srcGCInletRouting/run_routing.py /path/to/amps new-output-dir \
  --case sender-out --ranks 4 --build-identity /path/to/build-identity.txt
```

Use `--case synchronized --restart` for the identifier-enabled
native restart witness. Each fixed case retains its raw rank trace,
runtime logs, binary/build hashes and scored receipt. The fixtures
cover deterministic routing in a uniform box. The sampled flux
ensembles, driven-reservoir contract and integrated body fixtures
belong to separate GCV-18 test cases.

## Linked results, 2026-11-30

The 19-run campaign passed all eight prescribed cases in SI and NORM
at four ranks, the two one-rank local controls, and one D37-enabled
NORM four-rank checkpoint. The 11 accepted runs each recorded one
first deposit and one next push. The maximum \(M1_{inj}\) was
\(3.36\times10^{-16}\) with a maximum round-off indicator of
\(2.29\times10^{-14}\). A separate replay recomputed the current norm
from all 88 corner comparisons. The scorer accepted exactly
\(10^{-10}\) and rejected the next larger binary64 value in two
trace mutations. The checkpoint restored the rank-1 marker with
identifier `9223372036854784515` and weight correction `0x1p-2`.

The source archive, linked binaries, build inputs and logs, raw
traces and scores are in
`test_output/gc_pic/GCV-18/20261130T223835Z-routing-complete.t8zm0h/`.
Two development runs exposed a mesh-resolution mismatch and a
diagnostic allocation set after ECSIM initialization. The final
fixture asserts the actual block size and requires diagnostic
storage before the run. Earlier outputs remain in the GCV-18 output
directory.

The B-10 FD/B0 preflight uses the fixture's declared magnetic vector
and raw marked boundary data. The existing routing suite supplies that
vector to `Inlet::Configure`. Additional boundary-policy and
boundary-field rejection tests, plus the four-rank adjacent-wall route,
run through the [inlet guard runner](../srcGCInletStatistics/README.md#b-9-endpoint-geometry-and-b-10-scope-controls).
