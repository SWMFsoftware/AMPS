# P3 source attribution on recorded full-orbit paths

This is the P3 source-attribution test A5. The inputs are completed `--fo-charge-cloud ... trace` runs with the laboratory-current full-orbit mover. The scorer uses existing physical particle and field diagnostics. It compares the native current to two locally charge-conserving reference deposits on the **same** paths, before drawing any conclusions from different plasma histories.

## Charge, path and time conventions

All reported cell charges are extensive in Gaussian NORM and carry the species sign. The solver uses $c=1$, `theta=1/2` and one global step. A trace must contain the complete rank-owned marker records, stable marker IDs, the species inventories, physical first contacts, current divergence and signed body reservoir. For a relocation run, an additional pre-relocation marker trace separates physical transport from later numerical displacement. The bounded domain has pinned exterior fields. The sphere has unit permittivity and retains absorbed charge where it lands. The boundary is at $0$ and $nh$ on each axis. The padded sphere centre is $(8.125,7.875,8.125)$, and its radius is $1.0625$. The periodic runs use an unwrapped displacement computed from the actual kicked velocity. The scorer requires closed particle accounting. The existing fixed-orbit exit and entry controls exercise the face transport service separately. A disappearing or appearing ID without an event trace cannot be converted to a boundary flux here.

With extensive mobile and retained charge $Q_k$ after push $k$, integrated oriented face transport $F_k$, cell incidence $C$ and a separately computed relocation deposit $\delta_k$, the one-push test is

$$
Q_k-Q_{k-1}+CF_k-\delta_k=0.
$$

For the two-push window use $(Q_k-Q_{k-2})/2+C(F_{k-1}+F_k)/2-(\delta_{k-1}+\delta_k)/2$. Each species must pass. The native current is independently reconstructed from the old marker locations and the midpoint of the measured old and kicked velocities. Its divergence, multiplied by $h^2\Delta t$, also comes directly from the production trace. The native balance retains any relocation contribution because the implicit Maxwell step consumes the original current.

For direct centre CIC, the face transfer is the integral of the two transverse hats while crossing a linear piece of the normal shape. For the second comparator the same integral acts on dual cells around physical nodes. Adjacent physical cells share each extensive nodal charge. At a box wall the one adjacent cell receives the whole normal share. Averaging the two bracketing dual normal faces and applying the transverse shares gives a primal flux whose divergence is the shared dual divergence. The two paired balances are checked with their own endpoint deposits. Mixing the second flux with the first deposit is a fault control. Both diagnostics keep signed mobile charge and the retained charge at each actual contact.

Continue each absorbed particle's kicked drift to its proposed endpoint in scratch to measure the omitted path transfer. The scorer reports this difference and the rest of the discrepancy between the native and compatible current. The latter includes the temporal and spatial sampling differences. Their sum, the compatible residual and the numerical displacement must reconstruct the native residual. The calculation uses no altered electric field and provides no prediction of how the particles would move if contact truncated the implicit current.

## Fixtures and scoring

Use a uniform $32^3$ mesh in the padded bounded cube, $h=1/2$, $\Delta t=1/8$ and four ranks. Compare the archived full 128-push seed-101 sphere pair, then use the same launch packet for a 48-push no-body control. Keep the body and test the axial-continuous loading for cancellation and the independently sampled 64-site unequal loading for sensitivity. The particle generator uses 16 versus 64 sites per physical half-unit tile with one quarter of the represented charge in the higher-count case. Match the elapsed time before comparing the histories. The periodic $16^3$ controls use the same spacing, timestep and seed. Use the off-axis packet at modulation amplitudes 0 and 0.1 so the comparison isolates the imposed density gradient. These are development cases and use no external observational data.

Require a relative error of at most $2\times 10^{-12}$ for the charge/path identities and production witnesses, with a denominator at least the smallest initial marker charge. The two-push reference uses the previous **final** positions, including a numerical move if it occurred. The deliberate lost and repeated charge tests must each fail the matched retained-charge witness at the first actual hit. The native defect and its protected-region norm are measured quantities. Record the cumulative cell maps' signed totals and RMS separately for both species and their sum. Evidence for a mechanism in this fixture does not supply a physical error allowance.

## Replay

Use the [padded pilot build and inputs](FO_GAUSS_PILOT.md) and the ordinary periodic cloud deck with the matching compiler, pool size and trace controls. Preserve packet, binary and raw trace hashes, launcher, rank layout, log and resulting JSON in a fresh campaign directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
score="$PWD/test/srcGCUniformOscillation/oracle/fo_p3_source_attribution.py"
/usr/bin/python3 -B "$score" > shape-controls.json
/usr/bin/python3 -B "$score" /path/to/bounded/trace --padded > attribution.json
/usr/bin/python3 -B "$score" /path/to/periodic/trace > periodic-attribution.json
/usr/bin/python3 -B "$score" /path/to/impact/trace --padded --fault drop-contact
/usr/bin/python3 -B "$score" /path/to/impact/trace --padded --fault repeat-contact
```

Both fault commands must exit 1 with a retained-charge mismatch. A missing trace, unsupported event or corrupt schema returns 2. The reproducible artifacts include per-push species, impact-tail, relocation, source discrepancy and matched protected-region statistics. A passed trace replay qualifies those identities only. Field feedback and application efficacy have separate proposal cards.

For proposal X4, run the same scorer with `--surface-row-audit` and no
trace. The unit mesh fixture compares a planar cut and a staircase
sphere with uniform exterior loading, zero magnetic field and a
prescribed affine electric field. The ordinary midpoint scatter must
close signed field and particle work. The work difference with literal
$8/N_{\rm out}$ current-row scaling must equal the contribution of that
additional row factor. A resolved difference rejects using the factor
with the original gather and electric metric.
