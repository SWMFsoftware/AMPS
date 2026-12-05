# Full-orbit SW-1 kinetic energy on the cell scale

## Question and fixed inputs

Determine where the increasing electron velocity spread in the unseeded wind resides. Use the six AS_WIND_WORK_1 trajectories' physical inputs, layouts, seeds, solver settings and 32-step horizon. Select AS_WIND_CELL_1 to add a read-only observer in State(). Count each marker in its owning physical cell after exchange, using its stored half-step position, integer-time laboratory velocity and actual statistical weight. Include the launch as state zero. Electrons and ions use the full-orbit mover. This is a numerical experiment in Gaussian NORM. No observation data or external plasma parameters enter. [Parent test and limits](FO_WIND_SPECTRAL_WORK.md)

## Quantities and reference

For each species and cell c, record marker count, represented mass M_c, mass-weighted mean velocity u_c and the mass-weighted sums of squared deviations about u_c. Use a fixed orthonormal frame along B₀ and in its transverse plane. For each projection the parallel or two-component perpendicular kinetic energy is the sum of three terms:

    K_box     = ½ M |u|²
    K_between = ½ Σ_c M_c |u_c − u|²
    K_within  = ½ Σ_c Σ_{p in c} m_s w_p |v_p − u_c|²

Here u is the species mean over the whole box. The transverse norm sums two components. The population weights have no sample-size correction. Empty cells carry zero energy. Obtain the box reference energy, momentum, and parallel and perpendicular velocity spreads independently from the driver's Cartesian APP_MOMENTS. Compare the change in total kinetic energy with the existing signed field-work ledger. A within-cell velocity spread can include beams or shear finer than a cell. It measures neither entropy nor irreversible heating.

## Procedure and acceptance

1. Exercise cold counterstreaming cells with unequal represented masses and cells with identical means and known internal spreads through the observer and scorer. Include both field projections, an empty cell and a common boost. A deliberate exchange of within- and between-cell contributions must be detectable even when their sum is unchanged.
2. Require the declared dimensions, one physical owner per cell, ordered states 0–32, finite records, nonnegative component sums and consistent counts and masses. On each state check the species count exactly, mass to 1e−12 relative, normalized momentum to 1e−12 on the mass times velocity scale max(wind speed, species thermal speed), and each directional energy identity to 1e−10 of initial total system energy. With the quiet launch all between-cell energy should be below that energy bound. All limits apply before comparing the estimators.
3. Preserve every parent spectral, signed-current, field residual (1e−12), energy, temperature (5%) and drift (1%) gate. Reproduce the archived six launch identities, verdicts and terminal observables within the parent's 1e−5 percentage-point replay tolerance. Score each case separately. Document the hashes of both reference summaries.
4. Report absolute and launch-relative energies and advective minus local-smoothed differences by species, direction and step. Identify the first state where the contrast in each energy exceeds the two arms' summed energy-resolution bounds. Give step 32 contributions and, when the spread contrast is resolved, the signed within-cell fraction of that contrast. No criterion requires either component to dominate.

Preserve the frozen card, build inputs and executable identification, six packets, logs, run manifests, raw cell records, per-case histories and scored summary. A missed physical operating limit is FAIL, missing or inconsistent evidence is ERROR, and an unavailable run is SKIPPED. Passing energy accounting verifies the diagnostic within this periodic fixture.
