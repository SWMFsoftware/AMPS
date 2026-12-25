"""Check the S=10 archived SPARTA inlet streams for identical initial states.

Use only serial emitter initialization, leaving the plume and wall inactive.
Different assigned deck seeds can lead to the same subtractive RNG state.
The test detects exact duplicates. It cannot prove statistical independence.
"""

import argparse
from collections import defaultdict
import csv
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import goce_common_force as common
import goce_s10_emitter as probe
import goce_s10_sparta_replay as replay
import goce_slab_seed_spread as source


EMITTER = common.ARCHIVE/"goce-s10-emitter-factorial-20261224"
EMITTER_SHA = "137b27abde5181d53d07e5649d075338f53ffc16310d7dc4df0eb6e2abf2f8f8"
ROSTERS = (
    ("registered", source.SOURCE, source.SOURCE_SHA),
    ("diagnostic", common.ARCHIVE/"goce-publication-r3c-speed-diagnosis-20261224",
     "6404aebabae938be5375b0fe5159e70b1a2e746487706da62f388243d8c9ec6c"),
    ("exploration", common.ARCHIVE/"goce-s10-seed-spread-20261224",
     "399174d4359b26fe8eb162d99c86b0864bdc22de05ce211cafade918fc797e26"),
    ("repeat", replay.REPEAT, replay.REPEAT_SHA))


def key(value):
    # random_knuth.cpp starts the 55-entry array from this reduced
    # integer and a fixed 1. Its subsequent initialization and the
    # emitter's 100 warmup draws are deterministic in this build.
    if not 0 < value < 2147483647:
        raise ValueError("Unexpected SPARTA rank-zero reset value")
    return abs(161803398-value) % 1000000000


def initialize(work, template, seed):
    # Preserve every command through construction of the emit/face fix.
    # A zero-length run performs setup and writes the reset diagnostics
    # at exit. Delete stale header bytes by using a new directory per run.
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        folder = Path(tmp)
        for f in ("gas.species", "surface.sparta"):
            shutil.copyfile(EMITTER/f, folder/f)
        body = template.split("\nrun 800\n")[0]+"\nrun 0\n"
        (folder/"slab.in").write_text(re.sub(r"^seed \d+$", f"seed {seed}", body, flags=re.M))
        env = dict(os.environ, GOCE_PROBE_MODE="0", GOCE_PROBE_FAST="1")
        env.pop("GOCE_PROBE_INITIAL_INTEGER", None)
        subprocess.run([str(EMITTER/"inlet-probe"), "-in", "slab.in"], env=env,
                       cwd=folder, stdout=subprocess.DEVNULL, check=True)
        first = (folder/"inlet.txt").read_text().splitlines()[0]
    scalar, value = re.fullmatch(
        r"# Native scalar (\S+) effective integer (\d+) mode 0 inlet only 1", first).groups()
    if max(1, int(float(scalar)*2147483647)) != int(value):
        raise ValueError("Reset integer differs from instrumented scalar")
    return int(value)


def audit(destination):
    common.check(EMITTER/"plan.json", EMITTER_SHA)
    plan, _ = probe.verified_plan(EMITTER)
    template = (EMITTER/"slab.in").read_text()
    if template.count("\nrun 800\n") != 1:
        raise ValueError("Unexpected SPARTA setup")
    destination.mkdir(parents=True)
    rows, groups = [], defaultdict(list)
    for cohort, base, digest in ROSTERS:
        common.check(base/"plan.json", digest)
        cfg = common.load(base/"plan.json")
        jobs = cfg["control_jobs"] if cohort == "registered" else cfg["jobs"]
        for name, j in jobs.items():
            if cohort == "diagnostic" and j["arm"] != "nominal":
                continue
            common.verify_job(base/name, j, digest)
            expected = re.sub(r"^seed \d+$", f"seed {j['seed']}", template, flags=re.M)
            if (base/name/"slab.in").read_text() != expected:
                raise ValueError("Incompatible deck")
            value = initialize(destination, template, j["seed"])
            rows.append((cohort, j["seed"], value, key(value)))
    # Validate the fast initialization check against actual production
    # emitter values, including all four seeds in the original gate.
    recorded = {row[1]: row[2] for row in rows}
    for item in plan["validation"]:
        path = EMITTER/"validation"/item["name"]/"full_transport/inlet.txt"
        _, _, value, _, _ = probe.checked_tally(path)
        if recorded[item["seed"]] != value:
            raise ValueError("Initialization differs from the full transport replay")
    for i, item in enumerate(plan["roster"], 1):
        path = EMITTER/"native_init/native_order"/f"trial-{i:04d}"
        common.check(path/"inlet.txt", common.load(path/"receipt.json")["inlet.txt"])
        _, _, value, _, _ = probe.checked_tally(path/"inlet.txt")
        rows.append(("factorial", item["deck_seed"], value, key(value)))
    for cohort, seed, _, initial in rows:
        groups[initial].append((cohort, seed))
    with (destination/"streams.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["cohort", "deck_seed", "emitter_reset_integer", "initial_state_key"])
        writer.writerows(rows)
    result = dict(rows=len(rows), unique_initial_states=len(groups),
                  aliases=[v for v in groups.values() if len(v) > 1],
                  csv_sha256=common.digest(destination/"streams.csv"),
                  script_sha256=common.digest(Path(__file__)), probe_plan_sha256=EMITTER_SHA)
    common.save(destination/"audit.json", result)
    print(result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("destination", type=Path)
    audit(cli.parse_args().destination.resolve())
