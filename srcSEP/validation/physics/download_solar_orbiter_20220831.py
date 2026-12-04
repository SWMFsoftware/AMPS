#!/usr/bin/env python3
"""Download pinned public Solar Orbiter files and record their byte provenance.

This command preserves the archive bytes. Scientific coverage, quality flags,
instrument response and SPICE time coverage are evaluated independently of the
download inventory. Keep the raw CDF and kernel files outside the AMPS tree.
"""

import argparse
import csv
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import json
from os import link
from pathlib import Path
import subprocess
import sys
from tempfile import NamedTemporaryFile


DEFAULT_CATALOG = Path(__file__).with_name("solar_orbiter_20220831_sources.tsv")


def signature(path, suffix):
    """Reject truncated headers and common HTTP error bodies before publishing."""
    with path.open("rb") as stream:
        header = stream.read(4096)
    checks = {
        ".cdf": lambda: header[:4].hex() in {"cdf30001", "cdf26002", "0000ffff"},
        ".pdf": lambda: header.startswith(b"%PDF-"),
        ".bsp": lambda: header.startswith(b"DAF/SPK"),
        ".bc": lambda: header.startswith(b"DAF/CK"),
        ".tf": lambda: header.lstrip().startswith(b"KPL/FK"),
        ".ti": lambda: header.lstrip().startswith(b"KPL/IK"),
        ".tsc": lambda: header.lstrip().startswith(b"KPL/SCLK"),
        ".tls": lambda: header.lstrip().startswith(b"KPL/LSK"),
        ".tpc": lambda: header.lstrip().startswith(b"KPL/PCK"),
        ".tm": lambda: header.lstrip().startswith(b"KPL/MK"),
        ".html": lambda: b"<html" in header.lower() or b"<!doctype html" in header.lower(),
    }
    return bool(header) and checks[suffix]()


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch(root, entry, prior):
    name = entry["path"]
    target = root / name
    target.parent.mkdir(parents=True, exist_ok=True)
    record = dict(entry)
    # A prior successful manifest binds a path to its exact source and bytes.
    # Download to a temporary sibling so an interruption cannot publish partial data.
    try:
        if target.is_file():
            saved = prior.get(name)
            if saved is None:
                raise ValueError("untracked existing file requires byte-provenance review")
            if saved["url"] != entry["url"] or saved["sha256"] != sha256(target):
                raise ValueError("existing file disagrees with prior provenance")
            if not signature(target, target.suffix):
                raise ValueError("existing file has an unexpected signature")
            return saved
        with NamedTemporaryFile(dir=target.parent, prefix=target.name + ".", suffix=".part") as temporary:
            response = subprocess.run(
                ["curl", "--fail", "--location", "--silent", "--show-error", "--retry", "2",
                 "--connect-timeout", "15", "--speed-time", "90", "--speed-limit", "1024",
                 "--max-time", "1800", "--output", temporary.name,
                 "--write-out", "%{url_effective}", entry["url"]],
                capture_output=True, text=True, check=True,
            )
            candidate = Path(temporary.name)
            if not signature(candidate, target.suffix):
                raise ValueError("unexpected file signature")
            digest = sha256(candidate)
            if name in prior and digest != prior[name]["sha256"]:
                raise ValueError("upstream bytes changed for a pinned file")
            record.update(
                status="downloaded", sha256=digest, bytes=candidate.stat().st_size,
                effective_url=response.stdout,
                retrieved_utc=datetime.now(timezone.utc).isoformat(),
            )
            # An exclusive hard link in the same directory publishes the verified
            # bytes without replacing a file another process has just produced.
            link(candidate, target)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        record.update(status="error", error=getattr(error, "stderr", "").strip() or str(error))
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path)
    parser.add_argument("--catalog", type=Path, default=DEFAULT_CATALOG)
    parser.add_argument("--jobs", type=int, default=5)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    with args.catalog.open(newline="") as stream:
        catalog = list(csv.DictReader(stream, delimiter="\t"))
    paths = [Path(entry["path"]) for entry in catalog]
    if len(paths) != len(set(paths)) or any(path.is_absolute() or ".." in path.parts for path in paths):
        parser.error("catalog must contain unique relative paths inside the output directory")

    root = args.output_directory
    root.mkdir(parents=True, exist_ok=True)
    manifest = root / "DATA_MANIFEST.json"
    previous = json.loads(manifest.read_text())["files"] if manifest.exists() else []
    prior = {row["path"]: row for row in previous if row["status"] == "downloaded"}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(fetch, root, entry, prior) for entry in catalog]
        results = []
        for future in as_completed(futures):
            row = future.result()
            print(f'{row["status"]:10s} {row["path"]}', flush=True)
            results.append(row)
    result_paths = {row["path"] for row in results}
    results.extend(row for row in prior.values() if row["path"] not in result_paths)
    document = {"catalog_sha256": sha256(args.catalog), "files": sorted(results, key=lambda row: row["path"])}
    with NamedTemporaryFile(mode="w", dir=root, prefix="manifest.", delete=False) as temporary:
        json.dump(document, temporary, indent=2)
        temporary.write("\n")
        temporary_path = Path(temporary.name)
    temporary_path.replace(manifest)
    return int(any(row["status"] == "error" for row in results))


if __name__ == "__main__":
    sys.exit(main())
