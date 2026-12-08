# FWE30 P1 material chronology

FWE30 is an Extended statistical qualification of the split chronology at
fixed discretization. Each replica contains 64 equal-weight protons in one
perpendicularly expanding cell. The initial wave spectrum has one occupied
right-hand bin per branch. The pitch step is at most 1/256. Two equal host
steps advance the cell to T = 13.462819093372742 s. Each host step applies
the focused material map and WKB compression for half the interval on each
side of the shared-cell collision step. Under the P1 deformation, an
unforced bin evolves as dW/dt = −H W with H T = 0.2.

The scored coordinates are the means of W+(T)/W+(0) and W−(T)/W−(0).
The oracle uses a separate simulator with independent random numbers.
The engine prints mean proton kinetic energy in J for diagnosis. The
reference also records the K10 start-background control. Only the nominal
rows contribute to the independent comparison. The frozen K10 pilot gives
the branch-specific effect limits L+ and L−.

For each branch, the comparison uses the difference between the engine
and reference means and SE = √(s_engine²/R_engine + s_ref²/R_ref).
Agreement requires |difference| ≤ 6 SE. The achieved-power check requires
SE ≤ L/10. An underpowered result is ERROR. A powered difference outside
the six-SE allowance is FAIL. Use 130,442 engine replicas per layout and
2,087,072 independent reference replicas. The score waits for all declared
IDs and all reference receipts.

## Independent reference

Use the verified A5.7 simulator executable and the reviewed pilot and
tree-law evidence. Pass their absolute paths in a durable campaign directory.

```sh
python3 -B srcSEP/test/run_fwe30_reference_ensemble.py "$reference" \
  --binary "$simulator" --pilot "$pilot" --workers 4
```

## Engine layouts

Build the source modes in separate directories.

```sh
make -f srcSEP/test/fwe30_cases.mk MODE=strict OUT="$strict" "$strict/fwe30"
make -f srcSEP/test/fwe30_cases.mk MODE=sanitized OUT="$sanitized" "$sanitized/fwe30"
```

Record the linked executable hash and dependency hashes using the
compiler-generated dependency files. The build record has
`binary_sha256` and `source_sha256`, plus build revision, mode and toolchain
identity. For MPI, use the regular configured AMPS source tree and bind the
generated sources, makefiles and configuration to the executable.
For sanitizer runs in environments where LeakSanitizer cannot attach, use
`ASAN_OPTIONS=detect_leaks=0`. ASan and UBSan remain enabled.
Run the manifest-bound campaign for each of strict, sanitized, native-1
and native-2. Supply the accepted A4 and FWE27–FWE29 receipts in order.

```sh
python3 -B srcSEP/test/run_fwe30_campaign.py "$out/nominal-$layout" \
  --layout "$layout" --binary "$binary" --build-record "$build_record" \
  --pilot "$pilot" --reference "$reference" \
  --predecessor "$a4" --predecessor "$fwe27" --predecessor "$fwe28" \
  --predecessor "$fwe29" --shards 16 --workers "$workers"
```

First use `--bounded` in independent output directories to compare the
same eight disjoint-seed replicas under different partitions. MPI assigns
contiguous replica ranges to ranks. Each rank writes a CSV and request-bound
receipt. A rank can own zero replicas. The launcher verifies the expected
FWE30 report and every rank receipt before merging in global ID order.
At the nominal sizes, keep the exact manifest and inputs when resuming an
interrupted attempt. Only the complete engine score can publish a science
verdict.

The weekly long runner reads a prepared `campaign.json` in its configured
store. Set `runner` and `runner_sha256` to the frozen campaign script in the
source snapshot, `pilot` and `reference` to the durable evidence directories,
`predecessors` to the four parent receipt paths and `layouts` to a map from
each layout to its absolute `binary` and `build_record` paths. The weekly
runner allocates workers within its remaining process and time limits,
reuses completed shards and compares all four final scores and CSV digests.
