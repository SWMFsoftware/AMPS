# FWE26 engine and sharded source qualification

The A4 engine evolves both right-helicity magnetic bins in a single stationary cell with volume 10⁶ m³, magnetic field 5 nT and Alfvén speed 400 km/s. F2's reviewed physical bin edges, initial magnetic joules and observation time are encoded in the binary64 fixture shared with P1. The F2 experiment has fixed material geometry. Its split at T = 13.462819093372742 s is an observation of the running cell, preserving every waiting particle's hazard depth and every firing particle's invariant orbit through 2T.

## Initial phase and measurements

The distribution is Gaussian in the two invariant coordinates C± = E ∓ vA p∥, centred on a plasma-frame speed of 20,000 km/s at pitch cosine 0.4. For independent unit normal draws Z₁ and Z₂ and the central orbit momentum magnitudes p′σ in each wave frame,

```text
ΔC+ = 2 vA ΓA p′− (0.02) Z₁            ΔC− = 2 vA ΓA p′+ (0.02) Z₂
ΔE  = (ΔC+ + ΔC−)/2                    Δp∥ = (ΔC− − ΔC+)/(2 vA)
p⊥² = p⊥₀² + ΔE (2 E₀ + ΔE)/c² − Δp∥ (2 p∥₀ + Δp∥).
```

The right-helicity resonance has positive wave-frame parallel momentum and resonant wavenumber k = ΓA q B / p′∥. An unphysical transverse momentum or a resonance outside either bin prompts a new draw on the same keyed stream. Each replica records its redraws. Each proton represents 4×10⁶/N physical protons and moves up to 1/256 in wave-frame pitch per accepted event. A4 pays the kinetic change to the selected magnetic bin and re-rates the readers of that bin.

At both cuts the raw CSV reports magnetic energy ratios Wσ(t)/Wσ(0), the change in unbiased sample variance of particle energy in J², and the change in mean particle energy in J. The measurement computes kinetic energy as K = c²p²/(E + mc²) and uses centred sums to avoid cancellation from the rest energy. Event, forward-event and depletion counts cover the full path. Every realized depletion stays in the ensemble and gives a planning ERROR at scoring. [Independent scoring equations](FWE26_QUALIFICATION.md)

## Build and execute

Run the complete bounded preflight with `sh srcSEP/test/run_fwe26_preflight.sh ARTIFACT_ROOT`. To reuse its compiled binaries for scheduled qualification, follow the individual commands below from the repository root. Use an absolute campaign directory for `out`. Run each source layout with `layout=strict` and `layout=sanitized`. The link step records compiler identity, flags and hashes of the objects, project sources, headers and executable in `fwe26.build.json`. The first scientific prerequisite below runs all 11 FWE24 tables in that same executable.

```sh
make -j4 -f srcSEP/test/fwe26_cases.mk MODE="$layout" OUT="$out/$layout" "$out/$layout/fwe26"
python3 -B srcSEP/test/run_fwe26_engine.py predecessor "$out/$layout/predecessor" \
  --binary "$out/$layout/fwe26" --layout "$layout"
for count in 1 2 8; do
  python3 -B srcSEP/test/run_fwe26_engine.py bounded "$out/$layout/s$count" \
    --binary "$out/$layout/fwe26" --layout "$layout" --shards "$count"
done
```

The bounded test runs eight N=64 and two N=256 histories at the separate seed 0x4632365052464c54. Eight-way partitioning also exercises empty shards at the larger N. For each population, replica r uses stable particle keys rN+i. A4's replica-seed convention assigns disjoint global ordinals to both populations, and the Gaussian preparation and collision clocks have distinct operator IDs. Run the coverage and byte-identity comparison after both source layouts finish.

```sh
python3 -B srcSEP/test/compare_fwe26_partitions.py "$out" --output "$out/partitions.json"
```

A formal attempt at the approved sample counts requires both published review hashes, the A5.9 continuum qualification directory, and the same-executable FWE24 receipt. For a fresh checkout, use `srcSEP/validation/physics/a5_reference/fwe26-reference.json` for the reference and `srcSEP/validation/physics/a5_reference/f2-qualification` for the two hash-verified continuum parent records. Supply `--seal-only` once to record and review the entire range partition before any draw. At the next scheduled slot, repeat the same command without that flag. The scorer requires NumPy. The source runner permits up to 16 concurrent single-process jobs.

```sh
"${SRCSEP_A5_PYTHON:-/usr/bin/python3}" -B srcSEP/test/run_fwe26_engine.py qualification "$out/$layout/attempt1" \
  --binary "$out/$layout/fwe26" --layout "$layout" --shards 16 --workers 16 \
  --reference "$reference" --sha256 "$reference_sha256" --qualification "$continuum_dir" \
  --predecessor "$out/$layout/predecessor/result.json"
```

An interrupted job resumes by running the same command in the same attempt directory. The runner verifies the manifest, source hashes, binary, independent reference and predecessor before each shard. A completed shard is reused only after its digest and manifest-bound receipt match. Merging requires every declared global replica ID exactly once. The production gate scores 14,043 and 3,928 replicas at N=64 and 256, respectively. Bounded coverage and aggregate scientific qualification have distinct verdicts.

## Linked MPI qualification

Build AMPS using the configured `srcSEP` target. Set `binary` to the absolute path to that executable, `out` to an absolute evidence directory, and `ranks` to 1 or 2. Use the same executable for the prerequisite and the production ensemble. Each MPI rank owns a contiguous portion of a job's replica IDs. A particle's entire interacting cell stays on that rank. For a job with `M` replicas starting at `b`, rank `r` of `P` owns `[b + floor(M r/P), b + floor(M (r+1)/P))`. Each rank records its own CSV and a receipt binding the bytes to the exact program, reference, attempt and input request. A rank with no assigned IDs writes the header and a zero-length receipt.

```sh
python3 -B srcSEP/test/run_fwe26_native_predecessor.py "$out/prerequisite" \
  --binary "$binary" --ranks "$ranks"
for count in 1 2 8; do
  python3 -B srcSEP/test/run_fwe26_native.py bounded "$out/native-$ranks/s$count" \
    --binary "$binary" --ranks "$ranks" --shards "$count" --predecessor "$out/prerequisite/FWE24.json"
done
```

For the reviewed full ensemble, reserve a total of 16 MPI process slots per active layout and run the following command after its bounded partition verification. `--shards` declares the split in advance. `--workers` caps simultaneous MPI launches. All 16 jobs at a population size execute with the same manifest, including the two-rank job's subdivision into disjoint ranges. Each partial linked invocation records `SKIP` as its scientific verdict. Only the complete ordered merge can produce the official FWE26 science result. `publication.json` identifies the final linked MPI report, the original score digest and the linked verdict.

```sh
"${SRCSEP_A5_PYTHON:-/usr/bin/python3}" -B srcSEP/test/run_fwe26_native.py qualification "$out/full-native-$ranks" \
  --binary "$binary" --ranks "$ranks" --shards 16 --workers "$((16/ranks))" \
  --reference "$reference" --sha256 "$reference_sha256" --qualification "$continuum_dir" \
  --predecessor "$out/prerequisite/FWE24.json"
```

The launcher sets Open MPI's `hwloc_base_binding_policy=none` so separate jobs share the allocated CPU set. The scheduler must still limit the total simultaneous rank count. Add `--freeze-only` to verify the reference, all source hashes and the binary and to write the manifest before assigning a launch window. The same command without that option resumes the declared attempt.

### Recovering a sealed native attempt after the checkout changes

If startup reports `existing FWE26 attempt has different inputs or partition`, compare the sealed `input_sha256` entries with the checkout. Recover the original bytes in an isolated tree, using the preserved build stage or matching revision for each differing file. Run the original launcher from that tree with the original executable, layout, predecessor and reference. First use `--freeze-only` with a **new temporary output directory** for each layout. Compare each new `attempt.json` byte for byte with its sealed counterpart. Resume against the original attempt directory only after both comparisons succeed. The usual rank-local hashes, shard verification, linked publications and four-layout score still apply. A missing build input or a manifest difference leaves that attempt pending.

Verify the bounded result over all layouts by passing the parent of `strict/s1` and the parent of `native-1/s1`. Once all four full scores and both MPI publications exist, give their actual attempt directories in the order below. The full comparator checks the original replica bytes, the 16 score operands, and both MPI publications. A passing identity check carries the independently reported scientific status.

```sh
python3 -B srcSEP/test/compare_fwe26_native.py bounded "$source_base" "$native_base" --output "$out/bounded-all.json"
/usr/bin/python3 -B srcSEP/test/compare_fwe26_native.py full "$strict" "$sanitized" "$native_one" "$native_two" \
  --output "$out/full-all.json"
```
