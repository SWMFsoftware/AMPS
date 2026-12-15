# Bastille Day event preparation

The offline preparation reads the pinned Bastille Day archive and produces
a JSON receipt containing the verified file digests, measurement coverage,
arrival-time geometry checks and original radiation exposure masks. The
clock starts on 14 July at 10:03 UTC and reports through 15 July at 15:00 UTC.

Run from the AMPS root.

```sh
mkdir -p test_output/srcSEP
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-event.XXXXXXXX")
python3 -B srcSEP/test/event_2000_07_14/prepare_event.py >"$out/preparation.json"
python3 -B srcSEP/test/event_2000_07_14/test_prepare_event.py
```

The default archive is `/data/vtenishe/sep_validation_data/bastille_day`.
Use `--archive` for another copy with the same manifests. The command
returns exit status 1 for integrity or format errors. With
`--require-ready` an unavailable input returns status 2 and leaves the
reason in the receipt. The archives are read-only.

The observed ACE to SOHO arrival lag of 61–107 s is compatible with the
trial Wind plane at 97.8 s. The local timing check uses GSE positions.
A moving-line deck needs independently supported front-height geometry,
open-field tracing and observer trajectories transformed to the same
inertial model frame. The receipt reports event admission as SKIP. It
records the plasma, HSTOF response, wave-background and transport
dependencies of the comparison in the
[implementation record](../../validation/physics/BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md).
