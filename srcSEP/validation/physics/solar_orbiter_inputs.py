"""Read a reviewed derived-product manifest for Solar Orbiter qualification.

The format accepts product dispositions separately by science use. For example,
qualification of ramp means need not admit the final 30 minutes of MAG spectra.
Hashes identify reviewed evidence. A qualified row also needs its validity,
units, frame, masks, uncertainty and dated review. A matching digest by itself
can never promote an available or rejected product.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path


def digest_file(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def utc_timestamp(label):
    if not isinstance(label, str) or not label.endswith("Z"):
        raise ValueError("derived validity must be in UTC with Z suffix")
    instant = datetime.fromisoformat(label[:-1])
    if instant.tzinfo is not None or "T" not in label:
        raise ValueError("ambiguous UTC timestamp")
    return instant.replace(tzinfo=timezone.utc)


def read_dispositions(path, root, expected_sha256):
    """Verify a separately pinned qualification receipt and its named assets.

    Return dispositions keyed by (quantity, use, window). A missing package
    or unavailable input should be reported by the caller as SKIP. A supplied
    receipt with inconsistent bytes, duplicate keys or incomplete qualified
    metadata is an error. Check all parents before returning the collection.
    """
    path, root = Path(path), Path(root).resolve()
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected_sha256:
        raise ValueError("input disposition manifest hash mismatch")
    doc = json.loads(raw)
    if doc.get("schema") != "so-20220831-inputs-v1" or not isinstance(doc.get("records"), list):
        raise ValueError("invalid event disposition schema")
    result = {}
    checked = {}
    for record in doc["records"]:
        key = tuple(record.get(field) for field in ("quantity", "use", "window"))
        if not all(isinstance(x, str) and x.strip() for x in key) or key in result:
            raise ValueError("invalid or duplicate event input key")
        state = record.get("state")
        if state not in ("available", "qualified", "externally_pending", "rejected"):
            raise ValueError("unknown input disposition")
        if not isinstance(record.get("reason"), str) or not record["reason"].strip():
            raise ValueError("missing disposition basis")
        if state == "qualified":
            for name in ("units", "frame", "masks", "uncertainty", "reviewer", "provenance"):
                if not isinstance(record.get(name), str) or not record[name].strip():
                    raise ValueError(f"qualified input lacks {name}")
            utc_timestamp(record["review_utc"])
            start, end = map(utc_timestamp, record["valid_utc"])
            if start >= end:
                raise ValueError("empty input validity interval")
            required = {"raw_parent", "derivation", "product", "ruling"}
            if not isinstance(record.get("assets"), list):
                raise ValueError("qualified input lacks identified evidence")
            for asset in record["assets"]:
                role = asset["role"]
                if role not in ("raw_parent", "derivation", "product", "ruling"):
                    raise ValueError("unknown input evidence role")
                required.discard(role)
                name = Path(asset["path"])
                resolved = (root/name).resolve()
                if name.is_absolute() or root not in resolved.parents:
                    raise ValueError("input evidence path outside package")
                if resolved not in checked:
                    checked[resolved] = digest_file(resolved)
                if asset["sha256"] != checked[resolved]:
                    raise ValueError(f"input evidence hash mismatch: {name}")
            if required:
                raise ValueError(f"missing input evidence roles: {sorted(required)}")
        result[key] = record
    return result
