# Facet-resolved Orbiter force sampling

Set `run.facet_forces = true` in the runtime input. Put it in the common
`run` block of a schema 2 deck. Use a build with `CalculateDragCoefficient=on`
and the normal spacecraft mover. The sampler works with uniform and
attribute-based material walls. When omitted or set to `false`, it uses no
facet buffers or collectives. Use a fresh output directory for each run.

At each contact, including a later contact by the same particle, the wall
callback sends its existing body momentum transfer rate and gas
translational energy transfer rate to the hit triangle and incident species.
For particle mass \(m\), corrected statistical weight \(w\) and local step
\(\Delta t\), the force contribution is \(mw(v_{\rm in}-v_{\rm out})/\Delta t\).
The gas power contribution is \(mw(|v_{\rm out}|^2-|v_{\rm in}|^2)/(2\Delta t)\).
This accounting uses the same outgoing velocity as the body force. The energy
channel includes translational energy only.

The native face's normal is fixed throughout the run. Projecting its mean
force onto the outward normal gives the mean normal force vector. Subtracting
that projection gives the mean tangent force vector. Apply those operations
before summing over different faces. The negative gas power is the wall power
from this channel. For example, the gas loses translational energy when
a cold wall slows the incident flow.

Each OpenMP thread owns its accumulator. The sampler sums the threads and
then reduces over MPI, after the original body force reductions. Every
record belongs to the window just completed in `force-history.jsonl`.
The numerator is the sum of weighted contributions, divided by the common
window length in iterations. Local species time steps have already entered
each contribution. The iteration count alone does not describe elapsed
physical time.

## Output

Two CSV files live under the configured output data directory, usually
`PT/plots`.

| File | Rows and fields |
|---|---|
| `facet-geometry.csv` | One row per native face. `face_index` is the zero-based in-memory triangle index for this loaded mesh. `mesh_file_id` and `attribute` are the original reader's values. `area_m2`, `nx,ny,nz` and the vertices `x0_m,y0_m,z0_m` through `x2_m,y2_m,z2_m` describe the scaled mesh with the production outward normal. |
| `facet-forces.csv` | One row per output number, sample length, face index and incident species, including rows with zero hits. `geometry_sha256` is the SHA-256 of the exact geometry CSV bytes. `hits` counts simulation contacts. `hit_rate_s-1` is the window mean of \(w/\Delta t\) summed over those contacts. |

The force columns `fx_N,fy_N,fz_N`, `normal_fx_N` through `normal_fz_N`,
and `tangential_fx_N` through `tangential_fz_N` are integrated forces on each
facet, in the Cartesian mesh frame. Divide by its area for traction in Pa.
For drag contributions project the integrated force onto the upstream
velocity unit vector. For along-track acceleration use the inertial flight
direction expressed in the mesh frame and divide by spacecraft mass. Use
native upstream and trajectory data with identified coordinate conventions.

`gas_translational_power_W` and `wall_translational_power_W` have opposite
signs. `abs_fx_N,abs_fy_N,abs_fz_N` and
`abs_gas_translational_power_W` give window-normalized sums of absolute
contributions for floating-point closure bounds. These quantities carry
no estimate of uncertainty. Repeated contacts can introduce correlations.

The geometry ID identifies the vertices, area, normal and tags in the
sampling order. It must agree across the MPI communicator before contact
sampling begins. Compare runs through the geometry ID or explicit
geometry matching. The face index is specific to this loaded mesh.

## Verification

Build `goce-flight` with the existing [configuration](LOG.md). The
linked test below uses the first two-orbit GOCE inflow at consistent
geometry, wall law and seed with the diagnostic enabled and omitted.
It runs uniform DRIA and the numerical mixed DRIA/CLL material control.
A third control enables diagnostics with stationary specular reflection.
Use three MPI ranks per run. See the archived material provenance for
the mixed [control input](MATERIAL_BOUNDARIES.md).

```bash
audit=$(mktemp -d "$PWD/test_output/srcOrbiter/goce-facets-XXXXXXXX")
driver=srcOrbiter/test/goce_facet_forces.py
/usr/bin/python3 -B "$driver" prepare "$audit/runs"
for case in uniform-on uniform-off mixed-on mixed-off specular-on invalid-value invalid-scope; do
    /usr/bin/python3 -B "$driver" run "$audit/runs" "$case" "$PWD/amps" || exit
done
/usr/bin/python3 -B "$driver" verify "$audit/runs"
```

The verifier checks geometry and tags against an independent read of the
BDF. It checks normal and tangent vectors and requires exact hit closure
and roundoff-bounded rate, force and power closure against every populated
and empty native window. It compares enabled and omitted force histories,
allowing the input digest to reflect the diagnostic setting. It also
checks that the omitted path creates neither CSV.

In the specular control the impulse into the stationary wall has zero
tangential component, and the gas conserves translational kinetic energy
at each contact. The verifier checks normal impulse direction and zero
shear on every populated facet and species. It compares the sum of
absolute energy residuals with the contact rate times the upstream mean
kinetic energy per particle. The tolerance is a relative $10^{-12}$
of this reference scale. The measured maximum was $1.17\times10^{-15}$,
with maximum tangential force $6.78\times10^{-21}$ N across four windows
and 1,619 populated facet/species rows.
[Specular and matched-run verification](../test_output/srcOrbiter/goce-phase3-closure-bpZvaQQw/facets/verification.json).

The 18 December 2026 test used GCC 9.4.0 and Open MPI 4.0.3 at base
revision `cf3546d` with the facet sampler. The uniform and mixed controls
had 52,147 and 51,700 final-window hits. The largest Cartesian component
closure errors across all windows and species were \(1.31\times10^{-17}\) N
and \(1.13\times10^{-17}\) N, respectively. Both paths preserved the body-level
signals when facet sampling was enabled. The omitted-input runs reproduced
the archived Phase 2 force histories, component histories and existing
text outputs after accounting for the runtime file's path.
[Linked verification](../test_output/srcOrbiter/goce-phase3-facets-D5W4Q3Il/runs/verification.json)
· [Archived baseline recheck](../test_output/srcOrbiter/goce-phase3-facets-D5W4Q3Il/phase2-baseline-recheck.json).

A separate hybrid build with `-openmp=on` passed the same closure checks
on three MPI ranks and two OpenMP threads per rank. It used the schema 1
uniform DRIA deck at `two-orbits-001` with the seed omitted. The final
window had 51,693 contacts, and the maximum component closure error
across all four windows was \(3.04\times10^{-18}\) N.
[Hybrid verification](../test_output/srcOrbiter/goce-phase3-facets-D5W4Q3Il/hybrid/run/verification.json).

The complete eight-rank `epoch-042` nightly case also passed with
the facet sampler enabled. Run the standard Table case and make a copy
of its deck with `facet_forces = true` in the common `run` block.
Copy the same mesh into the enabled case directory and launch the same
executable with `mpiexec -n 8 <executable> -i flight.in -case epoch-042`.
Compare the two case directories with
`python3 srcOrbiter/test/goce_facet_forces.py verify-flight <standard-case> <enabled-case>`.
The seven physical force records matched exactly, the four nightly
outputs agreed after normalizing the input echo path, and the facet
sums closed to a maximum component difference of $5.20\times10^{-17}$ N.
[Full-flight verification](../test_output/srcOrbiter/goce-phase3-closure-bpZvaQQw/epoch-042-facets/verified-facets.json)
· [Nightly checks](../test_output/srcOrbiter/goce-phase3-closure-bpZvaQQw/nightly-exact.log).

## Summarize and plot a completed sample

Run the analysis from the AMPS root with the same `audit` directory
used above. The default is the final populated force sample. Set
`--output-number` to use an earlier populated sample.

```bash
/usr/bin/python3 -B srcOrbiter/tool/plot_facet_forces.py \
  "$audit/runs/uniform-on/PT/plots" "$audit/figures"
```

The map shows each facet's force projected onto the upstream relative
velocity and divided by that facet's true surface area. The signed drag
contributions in the incidence chart are integrated forces. The bin
angle is between the outward normal and the direction toward the
upstream flow, so 0° is normal incidence and 180° is fully leeward.
These are nominal flow angles. Thermal motion and earlier contacts can
change the actual velocity at an impact. The sampler combines first
and later contacts in each facet total.

Both figures are written as PNG and EPS. The per-facet and incidence
CSV tables preserve the signed normal and tangential contributions.
The JSON receipt records the sampled output, relative direction,
geometry hash and agreement with the native drag record.
