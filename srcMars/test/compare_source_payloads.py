#!/usr/bin/env python3
"""Compare the per-cell initial sources of two Mars runs bit for bit.

    compare_source_payloads.py OLD_CACHE_DIR NEW_CACHE_DIR RESULT.json
                               [--row-doubles N] [--any-rank-count]

Each directory is a --source-cache directory of one run: one file per MPI
rank, holding a 64-character cache key, the 64-character SHA-256 of the
payload, and the payload, i.e. one row of native doubles per cell in the
core's traversal order: integrated rate, rate bounds, then the bounds of
every background density (srcMars/SourceCache.cpp).

The cache key names the executable, so files of different builds never share
a name. The comparison therefore works on contents:
  * default (same rank count): the multiset of per-rank payloads must be
    equal, i.e. every rank's rows, in order, equal some rank's rows of the
    other run, with the same number of files;
  * --any-rank-count: the multiset of all rows of all ranks must be equal.
    This compares runs at different rank counts (each cell's row must be
    present with identical bits) but not the row order within a rank.
Every stored payload digest is verified first. PASS needs zero differences;
missing or damaged files are ERROR.
"""
import argparse
import hashlib
import json
from pathlib import Path


def read(directory, row_bytes):
    payloads = []
    for path in sorted(Path(directory).glob("*.bin")):
        data = path.read_bytes()
        key, digest, payload = data[:64], data[64:128].decode("ascii"), data[128:]
        if hashlib.sha256(payload).hexdigest() != digest:
            raise ValueError(f"{path}: payload digest mismatch")
        if len(payload) % row_bytes:
            raise ValueError(f"{path}: payload is not a whole number of rows")
        payloads.append((path.name, digest, payload))
    if not payloads:
        raise ValueError(f"{directory}: no cache files")
    return payloads


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("old", type=Path)
    parser.add_argument("new", type=Path)
    parser.add_argument("result", type=Path)
    parser.add_argument("--row-doubles", type=int, default=11,
                        help="doubles per cell row: 3 + 2 x background species (Mars: 11)")
    parser.add_argument("--any-rank-count", action="store_true")
    args = parser.parse_args()
    row_bytes = 8 * args.row_doubles
    result = {"old": str(args.old.resolve()), "new": str(args.new.resolve()),
              "row_doubles": args.row_doubles, "mode": "any-rank-count" if args.any_rank_count else "per-rank"}
    try:
        old, new = read(args.old, row_bytes), read(args.new, row_bytes)
        result["files"] = [len(old), len(new)]
        result["cells"] = [sum(len(p) for _, _, p in old) // row_bytes, sum(len(p) for _, _, p in new) // row_bytes]
        if args.any_rank_count:
            def rows(payloads):
                return sorted(p[i:i + row_bytes] for _, _, p in payloads for i in range(0, len(p), row_bytes))
            a, b = rows(old), rows(new)
            differences = len(a) != len(b) or a != b
            result["differing_rows"] = sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))
        else:
            a, b = sorted(d for _, d, _ in old), sorted(d for _, d, _ in new)
            differences = a != b
            result["old_payload_sha256"], result["new_payload_sha256"] = a, b
        result["status"] = "FAIL" if differences else "PASS"
    except (OSError, ValueError) as error:
        result["status"], result["error"] = "ERROR", str(error)
    args.result.write_text(json.dumps(result, indent=1) + "\n")
    print(result["status"], result.get("cells", ""), result.get("error", ""))
    return {"PASS": 0, "FAIL": 1}.get(result["status"], 2)


if __name__ == "__main__":
    raise SystemExit(main())
