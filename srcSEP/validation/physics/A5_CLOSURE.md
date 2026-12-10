# A5 controlled chronology closure

**PASS, 2026-12-10 11:41 UTC.** This record pins the qualified A5 snapshot for A6 to
`53dfd46a6e2e80f3482b9993909b8d5cdcd3caf7` (Git tree `7561070d007bd0b827cf7323e4e0c48266ae9798`). The exit verdict covers the controlled
FWE24–FWE31 chronology scope in [plan §8](A5_CONTINUUM_CHRONOLOGY_PLAN.md#8-exit-gate-of-a5).
Apply D12 to any change to the pinned qualification inputs when integrating A6.

The local annotated tag `srcsep-a5-qualified-20261210` preserves this exact commit and tree after the branch rewrite. The tag object is `a51b5ec2ed038cee654f1569d0d72d9569e4e04c`. To reproduce it in another checkout containing base `b80ad710202ffe020461329070de6c6501cc031b`, transfer the [incremental Git bundle](../../../test_output/srcSEP/b12-review-deck.sF1CZKYw/a5-qualified.bundle) (SHA-256 `1c5da9b0f1c0cf127e44766d74aea9f1fa711527584fe430017b181c7951870f`). Verify the bundle, fetch its tag and compare the peeled commit and tree with the two identities above.

```sh
git bundle verify ./a5-qualified.bundle
git fetch ./a5-qualified.bundle refs/tags/srcsep-a5-qualified-20261210:refs/tags/srcsep-a5-qualified-20261210
git rev-parse 'srcsep-a5-qualified-20261210^{commit}' 'srcsep-a5-qualified-20261210^{tree}'
```

| Full-power test | Four-layout receipt | SHA-256 |
|---|---|---|
| FWE26 | [Strict, ASan/UBSan, MPI-1 and MPI-2](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/fwe26/1e92060d22c61688bdfb95e2a6abf433a1472dfc654eba9d7624d695f5c11d73/four-layout.json) | `2bad02319ef8f6004da14bf4bc1ac9b1a746b023a989ed39df9fb75f1525ded2` |
| FWE30 | [Strict, ASan/UBSan, MPI-1 and MPI-2](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/fwe30/four-layout.json) | `f879687d064fc32581de1d469df883f8a0ec4535e32f23b8470eab098ee2d05b` |

The [evidence reconciliation](A5_QUALIFICATION_RECONCILIATION.md) records the
accepted decisions, all 36 named fault rows, the FWE29 forced ledger and FWE31
rollback evidence. The [machine-readable index](../../../test_output/srcSEP/a5-b9-closure.JXdsWt0u/A5_RECONCILIATION.json) pins the
individual builds, complete scores, fixtures and predecessor comparisons.
Its SHA-256 is `fe842cb6f8af9829805c50b317a1b2fcec3eef9497da66c7de5440d64fd79f5d`. All 92 predecessor comparisons agreed and
the bounded nightly and full weekly FWE27 routes passed. The signed 8 December
decision removed the A5 timing criterion.
