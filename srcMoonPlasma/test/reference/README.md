# Fixed-AMR lunar wake references

The 60 s numerical regression has one Table test per field solver,
`test_moon-plasma-native` and `test_moon-plasma-nodal`, and one
reference per solver and MPI rank count. As for the other nightly
tests, the references are in SWMF_data, under the AMPS `output` link:

```text
output/test_moon-plasma-native/verified_series.json.ref_np4
output/test_moon-plasma-native/verified_series.json.ref_np8
output/test_moon-plasma-nodal/verified_series.json.ref_np4
output/test_moon-plasma-nodal/verified_series.json.ref_np8
```

The Table check counts the `wake/PT/thread=*.log` files of the run,
N, and uses `verified_series.json.ref_np<N>`. A run on another number
of ranks has no reference and its result says so.

Each JSON reference contains the input, effective settings and executable hashes, source
revision, residual and work checks, and seven samples with regional moments,
species counts and absorption. The snapshot planes and particle
trajectories are sensitive to individual draws. The checker compares
regional metrics at 10 s and over three successive 20 s windows. The final
instantaneous sample is available for inspection.

The upstream, wake and outer-wake regions are shared with the longer
campaign analyzer. The outlet contains the last 1,698 km of the domain.
The error limits for continuous metrics use the larger of 5% of the
reference magnitude and an absolute floor of 0.003 of the inlet density,
2 km/s of ion speed, 0.03 nT for magnetic RMS or 0.01 mV/m for electric
RMS. The cumulative electron and proton collection counts each have a
1% limit. The true residual and work limits are 1e-10 and 2e-11.
Integer particle inventory is checked exactly. The fractional limits
screen a reduced numerical regression and carry no physical accuracy
claim.

The registered deck uses the outgoing field closure and trajectory
absorption from the 180 s pilot. The one-minute case samples wake
formation during approximately 1.3 domain wind transit times.

Run a case in a new directory and freeze its reference only after all
checks that are independent of the reference pass. The launcher sets
the rank count. `freeze` and `check` take the executed count and
require the run log to show it. For example, from the AMPS root with a
compiled MPI-only lunar plasma executable:

```sh
deck=input/test/moon-plasma-nightly.in
out=test_output/gc_pic/moon-plasma-native-np4-new
python3 -B srcMoonPlasma/tools/run_wake_nightly.py run native ./amps "$deck" "$out" \
  --launcher "mpiexec -n 4" --revision "$(git rev-parse HEAD)"
python3 -B srcMoonPlasma/tools/run_wake_nightly.py freeze native 4 "$deck" "$out" \
  "$out/verified_series.json.ref_np4"
python3 -B srcMoonPlasma/tools/run_wake_nightly.py check native 4 "$deck" "$out" \
  "$out/verified_series.json.ref_np4"
```

Use a new path for each candidate reference, then copy the certified
file to `output/test_moon-plasma-native/`. Keep the exact runtime
deck, stdout, final cell fields and budget data with the reference run.
