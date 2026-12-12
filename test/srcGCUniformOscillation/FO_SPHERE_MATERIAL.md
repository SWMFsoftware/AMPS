# Sphere material input and Maxwell operator check

The runtime options belong to a registered stationary sphere inside a bounded ECSIM mesh. A material document uses the standard AMPS .in grammar. The controls below use the bounded full-orbit NORM deck, the 8³ rest-frame SW-1 fixture, 16 particle pairs per cell, seed 101 and one physical step. Normalized and SI input use the same dimensionless ratio. No observational data are required.

```text
#begin material: sphere
  relative_permittivity = 1
  particle_boundary = absorb
#end material
```

The first key describes the stationary material in the sphere. In SI, its constitutive law would be **D** = ε₀ εᵣ **E**. The exterior in this model has εᵣ = 1. Maxwell’s interface equation uses the jump in normal **D** for *free* surface charge. The current full-orbit ECSIM matrix and its Gauss diagnostic use the same electric coefficient everywhere. Consequently the supported value is exactly 1. Initialization and matrix assembly refuse any other positive finite value with `ECSIM_SPHERE_MATERIAL_UNSUPPORTED_NONUNITY`. Invalid input, including a nonfinite or nonpositive number, a trailing unit or a misspelled key, is rejected at its file and line. Omitting the key supplies 1. Changing the particle interaction has no effect on this coefficient.

`particle_boundary` selects disposition. The default is `absorb`.
`ambipolar` applies a charge budget to eligible contacts, and `reflect`
returns a specular reflection. `particle_geometry` defaults to
`trajectory`. The `endpoint` option is available for absorption and
reflection in the bounded host full-orbit build. Select the options
before allocating the sphere mesh. The material receipt records the
effective disposition and includes the geometry for the endpoint option.
The separate particle-boundary suite tests the mover and contact ledger.

**Entry points and application use.** Supply `-i sphere.in` or `-input sphere.in` to the bounded SW-1 driver, or include the material block inside a resolved `#begin application: sw1` case with `body = sphere` and use `-i sw1-cases.in -case NAME`. An optional `field_solver: ecsim` sibling controls the spatial filter independently. The bounded charge driver accepts a trailing `-i sphere.in` after its normal action arguments. Other applications can call `SphereMaterial::Configure(SphereMaterial::ReadInputFile(path))` collectively after MPI initialization and before registering the sphere or initializing the field solver. An application that already owns the document can hand its parsed block to `SphereMaterial::ParseBlock`. Omitting the entire block preserves the homogeneous, absorbing baseline.

**Oracle and acceptance.** The independently specified unity run must be identical by bit to the omitted/default run in every marker and both field histories after one production step. Exercise bare files and named cases in the real MPI driver, with the same hash-independent physical inputs. Require exactly one `ECSIM_SPHERE_MATERIAL_V1` receipt from a successful run, reporting dimensionless unity, homogeneous Maxwell and the selected boundary. Positive contrast and the next binary64 above unity must terminate before a step is completed. Reject zero, negative, NaN, infinity, trailing text, unknown keys, duplicate keys and unknown particle policies. A case explicitly assigning a sphere material to `body = none` must terminate during input validation. A wrong value/result is FAIL. An incomplete launch, missing trace or malformed receipt is ERROR. Input-rejection cases must reach the specified error. Compare one- and four-rank read-back. Stored checkpoint identity includes both settings.

```sh
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/fo_sphere_material.py /absolute/path/to/amps /absolute/path/to/new-results
```

The restart check writes and reloads each particle policy at completed step 3. Require both the correct continued trajectory and rejection of the opposite policy before native records are read. Supply an archived pre-material bounded one-rank K1 generation with `--old-checkpoint /path/to/r1-s3/writer/checkpoint` to test backward compatibility of the omitted unity/absorb case. The previous writer's records are the exact oracle at reload. Compare the first continued step against a fresh, uninterrupted run.

The archived continuation uses its original 200-column GMRES cap in
both the uninterrupted and resumed runs. The cap is part of the
native checkpoint identity.

The endpoint geometry check selects the option in a named SW-1 case
on four ranks. It requires the corresponding receipt, exact reload at
the split, and agreement after a continued step. Resuming with the same
absorption disposition and trajectory geometry must refuse the endpoint
checkpoint. [Particle geometry and boundaries](../../src/pic/ecsim/BOUNDARY_AND_AMR_POLICY_DESIGN.md)
