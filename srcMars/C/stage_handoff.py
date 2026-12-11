#!/usr/bin/env python3
"""Provision the selected native Hot C tables from an authorized handoff."""
import argparse
import hashlib
import json
import re
from pathlib import Path

MARS = Path(__file__).resolve().parents[1]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("handoff", type=Path)
    args = parser.parse_args()
    # Keep the restricted bytes in the ignored data directory. The manifest
    # above it is sufficient to provision the same files from the handoff.
    target = MARS / "C/data/native"
    target.mkdir(parents=True, exist_ok=True)
    checksums = json.loads((MARS / "C/native_tables.json").read_text())
    verified = {}
    for name, expected in checksums.items():
        contents = (args.handoff / name).read_bytes()
        if hashlib.sha256(contents).hexdigest() != expected:
            parser.error(f"SHA-256 mismatch for {name}")
        verified[Path(name).name] = contents
    registry = json.loads((MARS / "test/hot_carbon/cases.json").read_text())
    forcing = target.parent / "atmospheres"
    forcing.mkdir(exist_ok=True)
    for filename, expected in registry["atmospheres"].values():
        source = (args.handoff / "New_MGITM_HotC" / filename).resolve(strict=True)
        if hashlib.sha256(source.read_bytes()).hexdigest() != expected:
            parser.error(f"SHA-256 mismatch for {source}")
        link = forcing / filename
        if link.exists():
            if link.resolve() != source:
                parser.error(f"{link} points to a different data installation")
        else:
            link.symlink_to(source)
    # Rename only C++ identifiers, leaving the spectral values intact. Each
    # channel owns its mutable extrapolation state and draws from AMPS.
    eid = verified.pop("EIDFrequency.h").decode()
    eid = re.sub(r"double getrnd\(\) const \{[^}]+\}",
                 "double getrnd() const { return rnd(); }", eid, count=1)
    # The native evaluator sums the same 200 float bins at each altitude/SZA
    # knot for every source rate evaluation. Cache those sums after the tail
    # fit finishes, using the original order and precision. Energy draws
    # still use the full native and extrapolated spectra.
    eid = eid.replace("    float total_freq_at(size_t a, size_t s) const {",
                      "    std::array<float, N_ALT*N_SZA> totals_{};\n"
                      "    bool totals_ready_ = false;\n\n"
                      "    float total_freq_at(size_t a, size_t s) const {", 1)
    eid = eid.replace("if (a >= N_ALT || s >= N_SZA) return 0.0f;",
                      "if (a >= N_ALT || s >= N_SZA) return 0.0f;\n"
                      "        if (totals_ready_) return totals_[a*N_SZA+s];", 1)
    eid = eid.replace("void build_extrapolation_model() {",
                      "void build_extrapolation_model() {\n        totals_ready_ = false;", 1)
    eid = eid.replace("            scale_tail_from(last, s, s);\n        }",
                      "            scale_tail_from(last, s, s);\n        }\n"
                      "        for (size_t a=0; a<N_ALT; ++a)\n"
                      "            for (size_t s=0; s<N_SZA; ++s)\n"
                      "                totals_[a*N_SZA+s] = total_freq_at(a,s);\n"
                      "        totals_ready_ = true;", 1)
    # The imported header has an unused non-void debug stub with no return.
    # The Mars replay's real energy limit is computed from occupied bins.
    eid = re.sub(r"    double getMaxEnergy\(\) const \{[^}]+\}\n\n", "", eid, count=1)
    for channel in (1561, 1657):
        directory = target / str(channel)
        directory.mkdir(exist_ok=True)
        stem = f"freq_data_PERMAX_{channel}A"
        for extension in ("h", "cpp"):
            text = verified.pop(f"{stem}.{extension}").replace(b"FreqData", f"FreqData{channel}".encode())
            (directory / f"freq_data.{extension}").write_bytes(text)
        model = eid.replace("FreqData", f"FreqData{channel}").replace("cEID", f"cEID{channel}")
        (directory / "EIDFrequency.h").write_text(model)
    for name, contents in verified.items():
        (target / name).write_bytes(contents)

if __name__ == "__main__":
    main()
