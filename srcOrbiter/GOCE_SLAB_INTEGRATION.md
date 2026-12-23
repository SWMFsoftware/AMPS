# Integrated linked slab and groove verification

The read-only integration check recomputes the original Cartesian force and signed drag comparisons directly from the archived AMPS results. It exercises the same input, force accounting and sample-window checks as the linked studies. The check preserves all archived scientific outcomes. `PASS` in the integration receipt means the records agree with their archived classifications, including failed scientific gates.

| Campaign | Archived result independently reproduced |
|---|---:|
| V2 initial slab, original 200 slots | 18 pass, 6 fail |
| V2 follow-up, 18 independently continued runs | Early 200 slots 7 pass, 11 fail. Earlier 1,000 slots 16 pass, 2 fail. Late pair 15 pass, 3 fail and 17 pass, 1 fail |
| V4 direct mixtures | 20 pass, 4 fail |
| V4 pure O | 24 pass |
| V5 dimensional scaling, mixture species | 6 pairwise passes |
| V5 dimensional scaling, pure gases | 6 pairwise passes |
| V6 additivity at a common physical state | 2 total-force passes and 6 species-level passes |
| V7 finite closed grooves | 4 force passes across 32 independent runs and 4 same-seed native controls |

The audit verified all 140 archived native jobs represented in this table. It checked 1,698 original files by SHA-256 before and after readback. For V7 it rechecked the complete final and preceding equal-length windows, two independent-particle inventories, actual mover normals, force and hit partitions, the frozen ray-reference checksum, and native force and component history agreement for all same-seed observer controls. For the four negative checks it made disposable copies of a completed diffuse groove. The audit rejected a modified input digest, a missing final window, an inconsistent later-hit count, and a flipped native surface normal. [Archive and negative-check receipt](../test_output/srcOrbiter/goce-slab-integration-readback-20261222/report.json)

## Signature of historical misses

Five of six V2 misses occurred at oxygen speed ratio 2 after 174 completed startup moves. Every one of these five had negative total-drag residuals, from −4.796 to −2.970 native standard errors. Four also missed a Cartesian force criterion. The remaining V2 miss was a positive atomic-O drag residual of +2.362 standard errors at speed ratio 10. The longer V2 follow-up greatly reduced the number of misses. The interim early-to-late contrast changes both elapsed time and sample length. For the two later windows of equal exposure the largest absolute paired shift is 1.944 empirical standard errors across the six states and both force summaries. These controls support finite startup exposure as a contributor to the low-speed pattern. They leave some individual 1,000-slot misses and the standalone high-speed miss in the record.

The four V4 mixture misses all occurred at oxygen speed ratio 5, with 1,000 scored slots after 1,574 or 2,574 startup moves. They missed a pointwise drag interval only. The signed residuals were −2.021 and −2.157 standard errors for atomic O in DRIA at 45° and 0°, and +2.311 and −2.228 standard errors for total CLL drag at 0° and 75°. The largest conservative incoming-particle startup deficit bound among these four states was 0.002682% of its drag reference. The mixed residual signs, longer startup, absence of Cartesian misses and successful pure-O replication do not establish a shared cause with the low-speed V2 pattern. V6 is a separate additivity result for the matched 45° state. The integration check leaves both sets of historical V2 and V4 outcomes unchanged. [Slab verification and physical scope](GOCE_SLAB_VERIFICATION.md)

The [finite-time and particle-count analysis](GOCE_SLAB_DISCREPANCIES.md)
quantifies the V2 startup effect from the recorded domain and time step.
It checks the original V4 outcomes and 32 additional independent repeats
against the expected count and impulse scatter. It also reports the
unusual concentration of the four original misses at one speed.

## Linked native replay and reproduction

The replay uses the audited original production binaries, exact input decks, same seed and one MPI rank. It covers the V6 direct DRIA mixture and both the instrumented and uninstrumented V7 diffuse 60° pair. All three reproduced the force and force-component histories byte for byte and matched the original global time-step echoes. The V7 observer also reproduced its final and previous later-hit partitions and its terminal inventory. These are practical execution and reproducibility checks using a fresh output directory. Their shared seeds contribute zero independent physical realizations to the original studies. [Replay receipts](../test_output/srcOrbiter/goce-slab-integration-replay-20261222/report.json)

Run from the AMPS source root using the intact archived builds and native outputs. Choose fresh output directories for both checks. The replay command expects three available physical cores and the MPI runtime's usual local-socket access.

```bash
archive=test_output/srcOrbiter
audit=test_output/srcOrbiter/goce-slab-integration-audit-reproduction
replay=test_output/srcOrbiter/goce-slab-integration-native-reproduction
/usr/bin/python3 -B srcOrbiter/test/goce_slab_integration.py "$archive" "$audit"
/usr/bin/python3 -B srcOrbiter/test/goce_slab_replay.py plan "$archive" "$replay" --cpus 10 11 12
/usr/bin/python3 -B srcOrbiter/test/goce_slab_replay.py run "$replay"
```
