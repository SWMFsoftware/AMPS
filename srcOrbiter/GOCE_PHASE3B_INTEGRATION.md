# Phase 3 benchmark provenance handoff

The controlled AMPS–SPARTA slab verification passed its 20 force and
drag screens. The archived GOCE comparison remains **SKIPPED**.
The two verdicts are separate fields in the integration receipt.
[Receipt](../test_output/srcOrbiter/goce-phase3b-integration-final-20261222/evidence.json).

| Evidence | Status | Scope |
|---|---|---|
| `controlled_amps_sparta` | PASS | Audited linked AMPS and SPARTA results for the oxygen CLL slab at \(S=5\) and 45° incidence |
| `archived_goce_sparta` | SKIPPED | Reference integrity verified. Direct archive conditions and the actual SPARTA spacecraft mesh remain unavailable. |

## Frozen controlled verification

The audit checks the SPARTA source archive and executable at revision
`d45cd118e48c77190e32be8163a63e692d91a3e0`, verifies the AMPS oxygen
build and runtime deck, and reconstructs the common geometry and all 16
SPARTA input sets from the native AMPS state. It independently verifies
that the AMPS final force record equals the last native force-history
window. All 48 scored SPARTA output digests are checked against the
pinned receipt. A fresh numerical readback reproduces the 80 sampled
force windows and all 20 screens with byte-identical comparison
records. Neither solver is rerun by this audit.
[Benchmark method and physical settings](GOCE_SPARTA_CONTROL.md)
· [Reconstructed and rescored output](../test_output/srcOrbiter/goce-phase3b-integration-final-20261222/controlled-replay/comparison.json).

## Archived GOCE gate

The audit verifies the three canonical ZIP checksums, the two repository
readmes and the ZIP CRCs. It reads all 19,404 native coefficient nodes
and checks that the two released geometry ZIPs contain identical STL
bytes. Exact mesh predicates reproduce 26 nonconforming triangle pairs.
The archive integrity result therefore passes, and the released surface
remains ineligible for matched force calculations. The lookup table is
preserved. No case was scored against it.

The physical blocker list in the receipt covers the original simulation
surface and scale, signed mesh and force frames, the direct-node grid,
and exact gas and reflection conditions for those nodes. The published
repository does not supply per-node uncertainty. Those inputs still
control the generator's match to a real archived row.
[Author input checklist](GOCE_SPARTA_REFERENCE.md#inputs-to-request-for-the-archived-082-file).

## Advanced wall-law evidence carried forward

| Model | Verified scope | Remaining evidence |
|---|---|---|
| 3D-RAW finite well | At the Figure 14 depths, nine Alodine paired counts support reversal symmetry for escapes within 512 microscopic impacts. The other 47 pairs were skipped for sparse counts. The separate normal-incidence test bounds wall-temperature diffuse replacement on the complete archived trajectories. | Full eventual escape and published beam reproduction remain incomplete. Obtain unrounded fits, exact inputs, normalized exit samples, and the beam estimator and long-history conventions. The calculation supplies no physical residence times. |
| Diffuse–CLL | Deterministic integration favors folding the diffuse term before adding the Rice component for the published normal marginal. Conditioning or folding the signed total after addition fails that shape comparison. The published fitted velocity laws fail the wall-equilibrium moment checks. | Obtain the numerical Figure 8 bins and their values, weights, original sampler and normalization. Beam shape agreement and complete scattering validation require separate evidence. A reciprocal formulation remains open. |

[3D-RAW audit](GOCE_RAW3D_FIGURE14.md)
· [Diffuse–CLL audit](GOCE_DCLL_BEAM.md).

## Reproduce the evidence check

Run from the AMPS root. Use the original workspace artifact locations
referenced by the frozen plan and a fresh output path. A separately built
or newly sampled comparison needs its own reviewed receipt.

```bash
suite=test_output/srcOrbiter/goce-phase3b-round3-CYX5pnzP
build=test_output/srcOrbiter/goce-v5-pure-round2-20261222-builds/build-O_NRLMSIS.json
source=/data/vtenishe/goce/raw/gas-surface-interaction/sparta/sparta-d45cd118e48c77190e32be8163a63e692d91a3e0.tar.gz
audit_parent=$(mktemp -d test_output/srcOrbiter/goce-sparta-audit-XXXXXXXX)
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/audit_goce_sparta_evidence.py \
  /data/vtenishe/goce/raw/aerodynamics-tudelft "$suite/controls-verified" \
  test_output/srcOrbiter/goce-v5-pure-round2-20261222 "$build" \
  "$suite/sparta-build/src/spa_" "$source" "$audit_parent/evidence"
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test_*sparta*.py' -v
```

An overall `PASS` means the control and archive integrity were audited.
The archived comparison still has its own `SKIPPED` status. A missing
or corrupt artifact gives an integrity `ERROR` and process exit 2.
In that case the other evidence branch retains its independently
audited verdict. A numerical gate failure after intact input checking
gives `FAIL` and exit 1.

The integration passed all 19 SPARTA geometry, generator and evidence
fixtures. It also rejected six altered or missing inputs in isolated
copies of the real evidence. The negative cases altered a deck, native
force-block file, result receipt or original geometry ZIP, and removed
a scored log or coefficient archive. The canonical datasets and
previous comparison files were unchanged.
[Unittest log](../test_output/srcOrbiter/goce-phase3b-integration-final-20261222/tests.log)
· [Actual evidence failure checks](../test_output/srcOrbiter/goce-phase3b-integration-final-20261222/negative-fixtures.log).
