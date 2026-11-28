# IV06 legacy scalar turbulence feedback diagnostic

This Extended software regression retains the selector `IV06` and uses one
branch-integrated wave energy `W = E+` [J]. The frozen control keeps particle
pitches and wave energy fixed. The one-way control applies a prescribed
deposit `Delta W = W expm1(2 gamma mean(mu) dt)` through the linked turbulence
core. Time is in seconds and `gamma` is in inverse seconds. The two-way
control also scatters pitches at fixed momentum with
`D_mumu = D0 (W/W0) (1-mu^2)` [s⁻¹]. The streaming proxy is the dimensionless
sum of particle pitch cosines.

The deposit is debited from a separate scalar reserve. The recorded sum of
wave energy and reserve checks bookkeeping. The recorded `resonant_bin`
is the fixture constant 3. The plots compare the one-way and two-way controls,
and the raw CSV retains their anisotropy, streaming, scattering, and ledgers.
Both linked and aggregate reports carry the label
`retired scalar implementation, not IV06 evidence` alongside the outcome.
The original physics requirement remains open for the four-spectrum model.
The legacy two-branch model is maintained for independent paired comparisons
with its actual particle–wave path.

Use a serial linked srcSEP executable.

```sh
python3 test/run_tests.py --amps /path/to/amps --validation-case IV06 \
  --output-dir test_output/IV06
```

`--all` includes this diagnostic. The required `--routine` campaign consists
of the Routine descriptors.
