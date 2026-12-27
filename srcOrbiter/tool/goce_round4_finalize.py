"""Publish the GOCE development comparison after the native campaign audit."""

import argparse
from collections import Counter
from pathlib import Path
import time

import goce_publication_round4a_campaign as campaign
import goce_round4_comparison as comparison


def finalize(root, expected, reduction, readiness, target):
    """Watch terminal receipts and analyze the complete sealed 300-case grid."""
    plan, digest, _ = campaign.verified_plan(root, full=True)
    if digest != expected:
        raise ValueError("The campaign plan changed after finalizer registration")
    observation_inputs = {
        str(p): comparison.observation.sha256(p) for p in
        (reduction/"manifest.json", reduction/"two-orbit-observations.csv", readiness)
    }
    target.mkdir(parents=True)

    def status(phase, counts):
        campaign.atomic_json(target/"status.json", dict(
            phase=phase, campaign_plan_sha256=digest, counts=dict(counts),
            observation_inputs_sha256=observation_inputs, updated_utc=campaign.utc()))

    last = None
    while True:
        counts = Counter()
        for job in plan["jobs"]:
            path = campaign.job_dir(root, job)/"result.json"
            if path.exists():
                value = campaign.read_json(path)
                if value["plan_sha256"] != digest:
                    raise ValueError(f"Unexpected receipt plan for {path}")
                counts[value["status"]] += 1
            else:
                counts["PENDING"] += 1
        if counts != last:
            status("WAITING_FOR_NATIVE_AUDITS", counts)
            last = counts.copy()
        if counts == {"AUDITED": 300}:
            break
        time.sleep(30)

    try:
        status("VERIFYING_NATIVE_RESULTS", counts)
        for source, sha in observation_inputs.items():
            comparison.verify(Path(source), sha)
        table = target/"audited-model-forces.csv"
        campaign.status(root, table)
        sha = comparison.observation.sha256(table)
        comparison.compare(reduction, readiness, table, sha, target/"comparison")
    except Exception:
        status("ERROR", counts)
        raise
    status("DEVELOPMENT_COMPARISON_COMPLETE", counts)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("campaign", type=Path)
    cli.add_argument("reduction", type=Path)
    cli.add_argument("readiness", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--plan-sha256", required=True)
    args = cli.parse_args()
    finalize(args.campaign.resolve(), args.plan_sha256, args.reduction.resolve(),
             args.readiness.resolve(), args.output.resolve())
