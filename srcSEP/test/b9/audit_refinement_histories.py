"""Compare B9 cumulative particle work with the independent host-batched reference."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

from analyze_feedback_refinements import require, sha, stats
from audit_feedback_pilots import reference, waveform_and_intervals

CUTS = (800, 1600, 2400)


def work_history(path, step, mode):
    """Sum signed per-interval work W(t) = sum_{i<t/h} sum_p w_p delta K_p."""
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    waveform_and_intervals(mode, step, rows)
    increments = [float(r['particle_change_total_j']) for r in rows]
    require(all(map(math.isfinite, increments)), str(path))
    return {cut: math.fsum(increments[:cut//step]) for cut in CUTS}


def audit(root, endpoint):
    report = {}
    hashes = {}
    largest_difference = 0.
    for group, summary in endpoint['refinement'].items():
        model, density, reps, step, sign = group.split('-')
        dt = int(step)
        native = 'integrated' if model == 'integrated' else 'wave-number-resolved'
        folder = root/f'{native}-n{density}-r{reps}-dt{step}-{sign}'
        samples = {}
        expected = {}
        for arm in ('frozen', 'live'):
            if arm == 'live' and summary['refused']:
                continue  # Full-window membership cannot depend on acceptance.
            expected[arm] = reference(int(density), 100 if arm == 'frozen' else dt,
                                      model == 'resolved', sign == 'damping',
                                      arm == 'frozen', CUTS)
            require(abs(expected[arm][2400]-summary[arm]['reference_J']) < 1e-8, group)
            samples[arm] = {}
            for seed in range(261210000, 261210008):
                case = folder/str(seed)
                path = case/arm/'report/B11N01/replicate-0/b9-native-rank-0.csv'
                hashes[str(path.relative_to(root))] = sha(path)
                mode = 'feedback-'+sign+('-frozen' if arm == 'frozen' else '')
                history = work_history(path, dt, mode)
                decoded = json.loads((case/'pair.json').read_text())[arm]['work_j']
                difference = abs(history[2400]-decoded)
                largest_difference = max(largest_difference, difference)
                samples[arm][seed] = history
        # Preserve paired fluctuations when comparing live minus frozen.
        # Every cut in a group uses the same eight full-window seeds.
        if 'live' in samples:
            samples['contrast'] = {seed: {c: row[c]-samples['frozen'][seed][c] for c in CUTS}
                                   for seed, row in samples['live'].items()}
            expected['contrast'] = {c: expected['live'][c]-expected['frozen'][c] for c in CUTS}
        report[group] = {arm: {c: stats([x[c] for x in cases.values()], expected[arm][c])
                               for c in CUTS} for arm, cases in samples.items()}
    return dict(groups=report, maximum_trace_vs_decoded_endpoint_J=largest_difference,
                trace_files=len(hashes), traces_sha256=hashlib.sha256(
                    json.dumps(hashes, sort_keys=True).encode()).hexdigest())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('paired_root', 'endpoint_report', 'output'):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    result = audit(args.paired_root, json.loads(args.endpoint_report.read_text()))
    result['endpoint_report_sha256'] = sha(args.endpoint_report)
    with args.output.open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write('\n')
