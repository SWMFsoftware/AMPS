# GOCE two-orbit development campaign

This campaign runs 50 archived GOCE epochs with DRIA, diffuse,
Maxwell, CLL and two folded partial CLL wall settings. It uses the
unified schema 2 input, the corrected normal-flux Mersenne Twister
N500 build, and six MPI ranks with one thread each. The candidate
production average uses 2,574 burn moves followed by 3,000 scored
moves. The frozen conditions span 28 October 2013 21:02:20.192835 UTC
to 29 October 00:00:00 UTC. The numerical purpose is development
sensitivity on the known arc. The earlier [window readiness audit](GOCE_PUBLICATION_ROUND4A.md)
records which startup questions remain open.

The [sealed plan](../test_output/srcOrbiter/goce-publication-r4a-300-20261224/plan.json)
keeps the original BDF, gas conditions and wall coefficients.
It changes the iteration request to 4,575 and reserves rank seeds
2016400000–2016401799. The runtime reaches output after move 5,574
under the native sample schedule. The force estimate pools W1–W3
at their equal exposures of 1,000 moves. The plan hashes the
executable, geometry, species table, all 300 condition receipts,
the original state receipts and referenced geophysical inputs.

The original N500 binary resolved the tracked six-wall input.
The new [linked preflight](../test_output/srcOrbiter/goce-publication-r4a-300-20261224/preflight.json)
verified all 300 selections and all 1,800 new rank seeds under six
MPI ranks. It saved a linked resolved input for each wall at 025.
The first log-publishing attempt reached all seven parser checks.
The log collector initially included an AMPS-generated subdirectory.
The successful rerun hashes only the logs and preserves the first
attempt. This fix leaves seeds, inputs and runtime settings intact.

## Execution and data

The first worker began at 21:49 CST on 24 December 2026 with one
DRIA selection using six MPI ranks across CPU IDs 14–17, 32–33.
Two pairs share physical cores in this temporary allocation. Its
runtime is excluded from the physical-core throughput forecast.
A three-lane handoff waits for the existing native job receipts and
locks before launching on physical groups 0–5, 6–11 and 12–17.
The [handoff status](../test_output/srcOrbiter/goce-publication-r4a-300-20261224/handoff-status.json)
records release of each overlapping prerequisite.

Each attempt keeps the exact native command, logs, hashes and force
outputs. The per-case `result.json` records signed gas-on-body force
in the GOCE body GRF, exact UTC, simulated model-particle impact
counts by window and species, signed gas and wall translational power,
time step and particle weights, with hashes of the native records.
The per-window force, species totals, power and mover exposure
undergo native readback. The export waits for all 300 audited cases.
It supplies `case`, `wall`, `utc`, `force_frame`, the three
Cartesian `force_*_N` components, `sample_first_move`,
`sample_last_move`, `total_model_hits`, translational powers and
the audit receipt path. The force is the mean of the three equal
windows. The observations comparison uses this table and joins it
to the original trajectory states separately.

## Commands

Run from the AMPS root. Native phases need local MPI socket access.
A complete reproduction needs the local build and orbit archives.
The sealed campaign path below points to the registered run. Use a
new, independently reserved seed block before planning another
campaign. Recovery reuses the same sealed seeds and keeps the old
attempts.

```bash
root=test_output/srcOrbiter/goce-publication-r4a-300-20261224
driver=srcOrbiter/tool/goce_publication_round4a_campaign.py
/usr/bin/python3 -B "$driver" status "$root"
# Re-audit the complete grid and export a fresh table after completion.
/usr/bin/python3 -B "$driver" export "$root" --output "$root/model-forces-recheck.csv"
# Resume on a released physical lane if a native attempt errored.
/usr/bin/python3 -B "$driver" start "$root" --lane 3 --retry-errors
```

Each case and lane acquire a separate lock. Source and plan digests
are verified before launch and export. Supporting results from the
six wall settings describe the effect of changing prescribed wall
laws at matched simulated conditions. They cannot establish
independent flight accuracy or identify spacecraft material properties.
