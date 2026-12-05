"""Compare a pair of single-threaded AMPS PMPI traces on the same MPI layout.

The elapsed time has no pass limit here. The wire contract is the count of
payload bytes for each (call, sender, receiver), including self traffic.
"""
import argparse
import json
from pathlib import Path

import numpy as np


def load(directory, ranks):
    files = {p.name for p in directory.glob("alltoallv-rank-*.tsv")}
    if files != {f"alltoallv-rank-{rank}.tsv" for rank in range(ranks)}:
        raise ValueError(f"incomplete rank inventory in {directory}")
    times, sends, receives = [], [], []
    for rank in range(ranks):
        rows = np.loadtxt(directory / f"alltoallv-rank-{rank}.tsv", ndmin=2)
        # These fixtures use intracommunicators with identical AMPS/world
        # numbering. A different communicator needs its rank map to score it.
        if (not len(rows) or rows.shape[1] != 5 + 2*ranks or not np.isfinite(rows).all()
                or not np.array_equal(rows[:, 0], np.arange(len(rows)))
                or not (rows[:, 1:4] == [rank, ranks, 0]).all()
                or (rows[:, 4:] < 0).any()):
            raise ValueError(f"invalid trace for rank {rank} in {directory}")
        payload = rows[:, 5:].astype(np.int64)
        if not np.array_equal(payload, rows[:, 5:]):
            raise ValueError("non-integral byte count")
        times.append(rows[:, 4])
        sends.append(payload[:, 0::2])
        receives.append(payload[:, 1::2])
    times = np.stack(times, axis=1)
    sends = np.stack(sends, axis=1)
    receives = np.stack(receives, axis=1)
    if not np.array_equal(sends, receives.transpose(0, 2, 1)):
        raise ValueError("per-peer sends disagree with the corresponding receives")
    return times, sends


def compare(original, candidate, ranks):
    base_time, base = load(original, ranks)
    new_time, new = load(candidate, ranks)
    same = np.array_equal(base, new)
    # Count each send once. MPI may resolve self copies locally, so exclude
    # them explicitly before reporting the volume between ranks. Wait times
    # are rank-local elapsed times inside MPI, not whole-step timings.
    result = {"status": "PASS" if same else "FAIL", "ranks": ranks}
    for name, times, trace in (("baseline", base_time, base), ("candidate", new_time, new)):
        off_rank = ~np.eye(ranks, dtype=bool)
        result[name] = {
            "collectives": len(trace), "all_sent_bytes": int(trace.sum()),
            "inter_rank_sent_bytes": int(trace[:, off_rank].sum()),
            "max_rank_collective_seconds": float(times.sum(axis=0).max()),
        }
    if not same and base.shape == new.shape:
        call, sender, receiver = np.argwhere(base != new)[0].tolist()
        result["first_different_send"] = dict(call=call, sender=sender, receiver=receiver,
                                              baseline=int(base[call, sender, receiver]),
                                              candidate=int(new[call, sender, receiver]))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--ranks", type=int, required=True)
    args = parser.parse_args()
    try:
        result = compare(args.baseline, args.candidate, args.ranks)
    except (ValueError, OSError) as exc:
        result = {"status": "ERROR", "reason": str(exc)}
    print(json.dumps(result, indent=2))
    raise SystemExit({"PASS": 0, "FAIL": 1, "ERROR": 2}[result["status"]])
