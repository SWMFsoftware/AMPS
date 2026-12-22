# Finite-temperature slab verification

The Phase 3C slab campaign exercises the collisionless Orbiter production path from drifting-reservoir injection through cut-cell transport, wall reflection and force sampling. It uses the existing `plate.mail` rectangular slab from verification case V2, with identical metre coordinates and face connectivity written as NASTRAN cards. All twelve triangles participate, including the slab edges and the thermal flux incident on the rear faces.

## Prespecified test

One case is run for each combination of specular or fully diffuse reflection, oxygen speed ratio 2, 5 or 10, and incidence 0°, 45°, 75° or 85° from the first broad-face inward normal. The incident velocity lies in the plane spanned by that normal and the first triangle edge. Each species in the linked seven-species GOCE executable has a test number density of \(10^{14}\,\mathrm{m}^{-3}\). The gas and wall temperatures are 293 K and 300 K. These are controlled verification inputs. The single-gas V2 reference is evaluated for the atomic-O contribution. The mixture also supplies a total-force check, using each species' own speed ratio in the oracle. Direct single-gas reruns for interpreting V5 and V6 remain separate checks.

The executable uses normal-drift injection, the Mersenne Twister, reference injection number 500, and the regular `ForceFreeCutSurface` mover. Each case has one MPI process, one OpenMP thread, and a distinct seed chosen before launch. The four production force windows are 25, 50, 100 and 200 sample slots. The final 200-slot window is scored. The native output uses the original AMPS projection method. The analytically projected area is reported separately. Scoring \(C_D A\) from the force avoids conflating the wall-force test with the pixel approximation to the projected area.

For each outward unit normal \(\boldsymbol n\), let \(w\) be the inward velocity coordinate of a reservoir molecule. It has mean \(\mu=-\boldsymbol U\cdot\boldsymbol n\) and standard deviation \(\sigma=\sqrt{k_B T_g/m}\). The independent closed form uses

\[
J_1=\mu\Phi(\mu/\sigma)+\sigma\phi(\mu/\sigma),\qquad
J_2=(\mu^2+\sigma^2)\Phi(\mu/\sigma)+\mu\sigma\phi(\mu/\sigma),
\]

where \(J_1\) and \(J_2\) are the first and second moments integrated over \(w>0\) and \(\Phi,\phi\) are the standard normal CDF and PDF. The specular force per unit area is \(-2n_g m J_2\boldsymbol n\). The diffuse force per unit area is \(n_gm[J_1\boldsymbol U_t-(J_2+J_1\sqrt{\pi k_B T_w/(2m)})\boldsymbol n]\), with \(\boldsymbol U_t\) the tangential bulk velocity. Summing the six physical slab faces is exact for this convex collisionless geometry. An outward reflected trajectory clears the slab. The recorded Monte Carlo covariance uses the momentum of each independent hit.

The plan records all reference force vectors, deck and mesh digests, and commands before launch. For both atomic O and the mixture total, all Cartesian components must lie within four native standard errors of their respective reference. The pointwise normal 95% interval for drag must contain its reference, equivalent to the original \(C_D A\) criterion. The other species are diagnostic. Pointwise intervals can miss by chance across a grid of comparisons. Each miss remains visible and is a failed criterion under the current plan. A failed launcher, missing sample or provenance mismatch produces `ERROR`.

## Reproduction and status

Use the existing corrected-injection build receipt or an equivalent audited build. Start from the AMPS root and choose a fresh output directory.

```bash
output=test_output/srcOrbiter/goce-v2-slab-replay
receipt=test_output/srcOrbiter/goce-convergence-normal-mt-builds-20261221/build-N500.json
/usr/bin/python3 -B srcOrbiter/test/goce_drifting_slab.py plan "$output" "$receipt"
/usr/bin/python3 -B srcOrbiter/test/goce_drifting_slab.py run "$output" --jobs 3
```

The 22 December 2026 campaign uses [the frozen input and oracle manifest](../test_output/srcOrbiter/goce-v2-slab-20261222-mpi/plan.json). All 168 analytical species-force vectors agree with a numerical velocity quadrature to a maximum relative vector difference of \(1.03\times10^{-15}\). The earlier output suffix without `-mpi` holds the launcher errors from unavailable local Open MPI sockets. The resubmission at `-mpi` preserves identical physical and statistical inputs.

The first launch requested 375 iterations. AMPS exits at the first output whose zero-based move index strictly exceeds the request, so the jobs continued to an extra 400-slot window. The original test scores the prespecified 200 slots from the saved history. The launcher used during that campaign remains archived as `driver-original.py`. For new runs, the revised request of 373 stops at the 200-slot output. The following command audits completed native cases and leaves the original process logs, windows and result files intact.

```bash
/usr/bin/python3 -B srcOrbiter/test/goce_drifting_slab.py readout \
  test_output/srcOrbiter/goce-v2-slab-20261222-mpi
```

## Startup diagnostic

At the first completed 200-slot native window for specular reflection at \(S_O=2\) and normal incidence, total drag was 1.982% below the oracle (4.796 standard errors). Atomic-O drag was 3.108% below (3.302 standard errors). Diffuse reflection at the same incidence also missed the total-drag interval. The corresponding specular 45° window met both its prescribed atomic-O and total-force criteria. These early checks use stored windows. Final process status is evaluated separately.

The growth in force through the early windows suggests that finite transit time could contribute to the low-speed discrepancy. The same 8,000 m/s characteristic speed fixes the time step across the grid. The [longer diagnostic](../test_output/srcOrbiter/goce-v2-slab-startup-20261222/plan.json) tests this explanation at one fixed normal-incidence specular state with a separate seed. It derives a conservative maximum trajectory length of 5.12956 m from the farthest slab vertex and domain corner, and a conservative lower time step of \(1.20091\times10^{-5}\) s from the native minimum cell diagonal. After 1,574 moves, molecules faster than 271.37 m/s could have reached every face from the boundary. To bound the missing slower contribution, integrate the specular normal-momentum factor over the inbound portion of that velocity ball, bounding its density by the largest value of the analytic drifting Gaussian inside the ball. The resulting bound is 0.0050% of total reference drag and 0.0109% for the atomic-O contribution. The diagnostic adds a 1,000-slot sample after this burn-in. The component and drag acceptance limits remain the same.

```bash
original=test_output/srcOrbiter/goce-v2-slab-20261222-mpi
diagnostic=test_output/srcOrbiter/goce-v2-slab-startup-replay
/usr/bin/python3 -B srcOrbiter/test/goce_slab_startup.py "$original" "$diagnostic"
/usr/bin/python3 -B srcOrbiter/test/goce_drifting_slab.py run "$diagnostic"
```

The remaining slab and geometric work includes independent single-species reproductions, CLL and DRIA slab cases (V4), matched speed-ratio species tests (V5), direct mixture superposition tests (V6), and the V-groove with independently traced trajectories (V7). The GOCE spacecraft comparison uses a separate reference dataset and has separate matching requirements.
