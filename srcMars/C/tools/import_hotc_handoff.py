#!/usr/bin/env python3
"""Convert the 2016 Hot C handoff tables into Mars runtime table files.

This is a one-time data-preparation tool, not a build step. It reads the
authorized handoff extraction, verifies the SHA-256 of every source header,
and writes one text table per library element into OUTPUT (normally
data/input/Mars/MGITM_HotC/tables). mars-hot-carbon.in then names the tables
it uses, with their SHA-256, and srcMars reads them at run time.

Numeric literals are copied verbatim, including any C float suffix, so the
runtime reader (srcMars/C/Tables.cpp) reproduces exactly the values the C++
compiler stored for the original headers. Nothing is interpolated, rounded,
reordered or recomputed.

Table format, version 1 (see srcMars/README.md, "Hot C table files"):

    # key = value                 metadata
    # free text                   comment (no " = ")
    @array NAME TYPE COUNT        TYPE is double or float
    TOKEN TOKEN ...               exactly COUNT C numeric literals

Usage:
    python3 -B srcMars/C/tools/import_hotc_handoff.py HANDOFF OUTPUT
"""
import argparse
import hashlib
import re
import sys
from pathlib import Path

# The handoff files this importer reads, pinned to the delivered bytes. The
# PDCO, PDCO2, CO_PI, CO_data, NewCCO2 and PERMAX 1561A/1657A entries are the
# files behind the frozen Hot C references; the other EID channels were
# pinned as found in HotC_handoff on 11 December 2026.
SOURCES = {
    "srcMars_PDCO/PDCO_freq.h": "58e0205e2c79264180f94f4d626a795cda9f594701483d07be9d88dd22e0bc7c",
    "srcMars_PDCO2/PDCO2_freq.h": "7010c46f4273fe1e7a98101f7674e371834f689d8c63ddb383b4aff764f507bd",
    "srcMars_PICO/CO_PI_freq.h": "7b5f18257060cf69cf5f972550c9f68f285d203a025dd9cedb8f873dcba4bb44",
    "srcMars_PDCO/CO_data.h": "a9f808a60c461ff3702ac6a1812e11eed333314ccd3eacf6e9fbc5562bc88816",
    "srcMars_PDCO/NewCCO2-table_E.h": "d3f2aaa45727170dd84e922342577dbc88851bdb62b06f4ae32b76020893fb63",
    "srcMars_PDCO/NewCCO2-allE-total-smoothed.h": "a704bc1b482baf53740017fe7bd1c479aef7e4453eb8e6dd05c26e5acf2d1f04",
    "srcMars_EIDCO2/freq_data_APHMIN_1279A.h": "ca9d1f3f938f18cbb8454f2b219b0f5af12e0a67dda1aeded4263e2c85ee462d",
    "srcMars_EIDCO2/freq_data_APHMIN_1279A.cpp": "028e845baa28c5e5d3f0cc4311619ec01bd0469cd2ce553ae5225baf57f039e8",
    "srcMars_EIDCO2/freq_data_APHMIN_1329A.h": "b71908d9b554777a9d0983102fa25be817067756e85aee3c076ce363bdc6f2c9",
    "srcMars_EIDCO2/freq_data_APHMIN_1329A.cpp": "c83c14e6ada1b8dd21736128285d97093e58c78db528ce10873b0205c2c0d959",
    "srcMars_EIDCO2/freq_data_APHMIN_1561A.h": "a8dafe42dd24aa3f5f9b3a50a370a3e9d4fd4428f83ad03a5e11f573337ee3af",
    "srcMars_EIDCO2/freq_data_APHMIN_1561A.cpp": "2a7063f370ec9872c583220385c8eecdcf66dccc2aa924de22b67844de42b127",
    "srcMars_EIDCO2/freq_data_APHMIN_1657A.h": "eeadf6bd53a3f5e41db531987b0a5b83773c55b72f58bb57f0bb16144fa8d6e7",
    "srcMars_EIDCO2/freq_data_APHMIN_1657A.cpp": "4ca7d7c1edf71033d36dcdd8043f27c86de2632102b87dba136c9ab56feadac7",
    "srcMars_EIDCO2/freq_data_APHMAX_1279A.h": "19d7706bad9091ec54acbde79e915ff69f77ff45683a090d64cfec66e99aabe1",
    "srcMars_EIDCO2/freq_data_APHMAX_1279A.cpp": "b5a23e265d1d04104970a0d6958938ef0eb845f73621528b875a8542e42b1ef4",
    "srcMars_EIDCO2/freq_data_APHMAX_1329A.h": "cb3859d45f3e8efdcf95611605df7b04487af200dc1e1edb5403939ba3d3b5ab",
    "srcMars_EIDCO2/freq_data_APHMAX_1329A.cpp": "f52561a82e95653413cfdfb2224f996dc1b9c1fa3420ec76a3b6baa4f6a0d386",
    "srcMars_EIDCO2/freq_data_APHMAX_1561A.h": "8a64b3da4afeef6f9fc5a2af951237424591a4b506e7f036e493087dc9e1dad6",
    "srcMars_EIDCO2/freq_data_APHMAX_1561A.cpp": "d34bd8f3eeca49f592007e056e18c7a702caeffac35d2cd78cb9fbb58ca16ccd",
    "srcMars_EIDCO2/freq_data_APHMAX_1657A.h": "046f1ed3d9d46cee2706c2261b77d123744690da1c2ac986e3a3a88583782be6",
    "srcMars_EIDCO2/freq_data_APHMAX_1657A.cpp": "67d74a8fcfe44e1eb41edb9616cd970881a520e3353ae61ef6e7e24f02aa4059",
    "srcMars_EIDCO2/freq_data_PERMIN_1279A.h": "e760be22fafc2d78415b2fbfff320e379407a4d9215b83d9b05a1dbc0d51b756",
    "srcMars_EIDCO2/freq_data_PERMIN_1279A.cpp": "396caea6aa2d0cbf1449cd8217d874493b053492ce035acece3e40cafdc561c0",
    "srcMars_EIDCO2/freq_data_PERMIN_1329A.h": "da62b65380760d333fcfee6868d26cdc813de1f6173e5d0698a45de5378291b6",
    "srcMars_EIDCO2/freq_data_PERMIN_1329A.cpp": "af27667ce58cdb936c7e5ed4e0b1b501e13d190a2a5eee4b8682c0a17356157a",
    "srcMars_EIDCO2/freq_data_PERMIN_1561A.h": "cceb9f67322ee2d106f4c4324e1e5c191c0617a61836cefe068198b07807cdbf",
    "srcMars_EIDCO2/freq_data_PERMIN_1561A.cpp": "b10ba0887375d995e0593da46078aa1a37e120404c8644e1779904bfbf343231",
    "srcMars_EIDCO2/freq_data_PERMIN_1657A.h": "29100a8b70301e226a924d4d063de31f82bbda7c6abc24c0dd5bbdc95a801b6b",
    "srcMars_EIDCO2/freq_data_PERMIN_1657A.cpp": "615e21a124de5761947e87a204150e1df4e7722e4a9c704ca17490eb1fed2b7f",
    "srcMars_EIDCO2/freq_data_PERMAX_1279A.h": "ff61374ad45cce3cfb780c85eec50fbae7fd3421fd8301f69d6401b984037d68",
    "srcMars_EIDCO2/freq_data_PERMAX_1279A.cpp": "edb8ea00841316fe43f68051dbcad6e9659da08c005d9bf566d7c19f917926a3",
    "srcMars_EIDCO2/freq_data_PERMAX_1329A.h": "883b22166b8685c8cdaa9d69fa1a643422791f0fe475d9de89de15330504c462",
    "srcMars_EIDCO2/freq_data_PERMAX_1329A.cpp": "d2ece0a29578f6ba1c3a3fa564dcf5853d3c4e06ee2073e0302bfbf5ff439416",
    "srcMars_EIDCO2/freq_data_PERMAX_1561A.h": "6adf3b1afc7a6ededd9b6d59fd4367b020b7a5e45700bba5eedd06191a5e55ca",
    "srcMars_EIDCO2/freq_data_PERMAX_1561A.cpp": "58baf60609b9e2acb059cc4a9ffaacafc5981bbb1d1496ed917d3b5eae0470ae",
    "srcMars_EIDCO2/freq_data_PERMAX_1657A.h": "417614bcd31e85dac7855c0e75a2e4a8f139cc014cfb163a63736bda301cdc0c",
    "srcMars_EIDCO2/freq_data_PERMAX_1657A.cpp": "d5de095b2504665cc9a262eb56bb13ce8ca9eb5e025cdaf715eca1a75a713d1e",
}
SEASONS = ("APHMIN", "APHMAX", "PERMIN", "PERMAX", "EQUMIN", "EQUMAX")
# Electron-impact tables are delivered for four seasons and four emissions.
EID_CHANNELS = [(season, channel) for season in ("APHMIN", "APHMAX", "PERMIN", "PERMAX")
                for channel in ("1279A", "1329A", "1561A", "1657A")]
LITERAL = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?[fF]?")


def fail(message):
    sys.exit(f"import_hotc_handoff: {message}")


def strip_comments(text):
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    return re.sub(r"//[^\n]*", " ", text)


def initializer(text, name, source):
    """Return the literal tokens of `name`'s brace initializer, in order."""
    code = strip_comments(text)
    match = re.search(r"\b" + re.escape(name) + r"\s*(?:\[[^\]]*\]\s*)*=\s*\{", code)
    if not match:
        fail(f"{source}: no initializer for {name}")
    depth, start = 0, match.end() - 1
    for position in range(start, len(code)):
        if code[position] == "{":
            depth += 1
        elif code[position] == "}":
            depth -= 1
            if depth == 0:
                body = code[start:position + 1]
                break
    else:
        fail(f"{source}: unterminated initializer for {name}")
    tokens = [token for token in re.split(r"[\s,{}]+", body) if token]
    for token in tokens:
        if not LITERAL.fullmatch(token):
            fail(f"{source}: {name} contains a non-literal token {token!r}")
    return tokens


def declared_type(text, name, source):
    code = strip_comments(text)
    match = re.search(r"(double|float)\s*(?:,\s*\d+\s*>)?\s*" + re.escape(name) + r"\b", code)
    if not match:
        fail(f"{source}: cannot find the element type of {name}")
    return match.group(1)


def season_blocks(text, prefix, source):
    """Split a seasonal spectrum header into its #if/#elif case blocks."""
    pattern = re.compile(r"^#(?:if|elif)\s+" + prefix + r"_ACTIVE_CASE\s*==\s*" + prefix +
                         r"_CASE_(\w+)\s*$", re.M)
    marks = list(pattern.finditer(text))
    if [mark.group(1) for mark in marks] != list(SEASONS):
        fail(f"{source}: expected seasonal blocks {SEASONS}")
    blocks = {}
    for index, mark in enumerate(marks):
        end = marks[index + 1].start() if index + 1 < len(marks) else text.index("#endif", mark.end())
        blocks[mark.group(1)] = text[mark.end():end]
    return blocks


class Writer:
    def __init__(self, output):
        self.output = output
        self.written = []

    def write(self, name, kind, meta, arrays):
        lines = ["# AMPS Mars Hot C table", "# format = 1", f"# kind = {kind}", f"# name = {name}"]
        lines += [f"# {key} = {value}" for key, value in meta]
        for array, element, tokens in arrays:
            lines.append(f"@array {array} {element} {len(tokens)}")
            for start in range(0, len(tokens), 8):
                lines.append(" ".join(tokens[start:start + 8]))
        path = self.output / f"{name}.tbl"
        path.write_text("\n".join(lines) + "\n")
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        self.written.append((name, kind, path.name, digest))


def photon_spectra(read, writer):
    for source, prefix, stem, note in (
            ("srcMars_PDCO/PDCO_freq.h", "PDCO", "PDCO", "CO + hv -> C + O"),
            ("srcMars_PDCO2/PDCO2_freq.h", "PDCO2", "PDCO2", "CO2 + hv -> C + O2"),
            ("srcMars_PICO/CO_PI_freq.h", "CO_PI", "CO_PI", "CO + hv -> C + O+ + e")):
        text = read(source)
        length = int(re.search(r"_" + prefix + r"_FREQ_TABLE_LENGTH_\s*=\s*(\d+)", text).group(1))
        for season, block in season_blocks(text, prefix, source).items():
            total = re.search(r"Sum of all \d+ Frequency weights = (\S+) s\^-1", block)
            if not total:
                fail(f"{source}: {season} block has no declared total frequency")
            rows = initializer(block, f"_{prefix}_FREQ_TABLE_DATA_", source)
            if len(rows) != 3 * length:
                fail(f"{source}: {season} has {len(rows)} values, expected {3 * length}")
            writer.write(f"{stem}-{season}", "photon-spectrum", [
                ("reaction", note), ("season", season),
                ("source", f"{source} block {prefix}_CASE_{season}"), ("source_sha256", SOURCES[source]),
                ("total_frequency_s-1", total.group(1)),
                ("units", "wavelength nm; bin-integrated frequency s^-1; total excess energy eV"),
            ], [("wavelength_nm", "double", rows[0::3]),
                ("frequency_s-1", "double", rows[1::3]),
                ("excess_energy_eV", "double", rows[2::3])])


def eid_spectra(read, writer):
    names = ("alt_centers_km", "sza_centers_deg", "e_centers", "delta_e", "excess_e")
    for season, channel in EID_CHANNELS:
        header = f"srcMars_EIDCO2/freq_data_{season}_{channel}.h"
        body = f"srcMars_EIDCO2/freq_data_{season}_{channel}.cpp"
        text, flat = read(header), read(body)
        arrays = [(name, declared_type(text, name, header), initializer(text, name, header)) for name in names]
        arrays.append(("freq_flat", declared_type(flat, "freq_flat", body), initializer(flat, "freq_flat", body)))
        writer.write(f"EIDCO2-{season}-{channel}", "eid-spectrum", [
            ("reaction", "CO2 + e -> C + O + O (electron-impact dissociation)"),
            ("season", season), ("emission", channel),
            ("source", f"{header}, {body}"),
            ("source_sha256", f"{SOURCES[header]}, {SOURCES[body]}"),
            ("layout", "freq_flat[(altitude*18 + sza)*200 + bin]"),
            ("units", "altitude km; SZA deg; energies eV; frequency s^-1 per bin"),
        ], arrays)


def collision_tables(read, writer):
    source = "srcMars_PDCO/CO_data.h"
    text = read(source)
    writer.write("C-O-BopGacesa", "dcs-c-o", [
        ("partner", "O"), ("source", source), ("source_sha256", SOURCES[source]),
        ("layout", "dcs_m2_sr[energy*1801 + angle]"),
        ("units", "as stated in CO_data.h: energy eV, angle deg, tcs m^2, dcs m^2/sr"),
    ], [(target, declared_type(text, name, source), initializer(text, name, source))
        for name, target in (("energy", "energy_eV"), ("angle_deg", "angle_deg"),
                             ("tcs", "tcs_m2"), ("dcs", "dcs_m2_sr"))])

    energy_source, angle_source = "srcMars_PDCO/NewCCO2-table_E.h", "srcMars_PDCO/NewCCO2-allE-total-smoothed.h"
    energies = initializer(read(energy_source), "_NEWCCO2_TABLE_E_DATA_", energy_source)
    rows = initializer(read(angle_source), "_NEWCCO2_allE_DATA_", angle_source)
    width = 1 + len(energies)
    if len(rows) % width:
        fail(f"{angle_source}: row length does not match {len(energies)} energies")
    writer.write("C-CO2-Gacesa", "dcs-c-co2", [
        ("partner", "CO2"), ("source", f"{energy_source}, {angle_source}"),
        ("source_sha256", f"{SOURCES[energy_source]}, {SOURCES[angle_source]}"),
        ("layout", "dcs[angle*41 + energy]"),
        ("units", "energy eV; angle deg; dcs as supplied (no unit stated in the handoff; used without conversion)"),
    ], [("energy_eV", "double", energies),
        ("angle_deg", "double", rows[0::width]),
        ("dcs", "double", [value for start in range(0, len(rows), width) for value in rows[start + 1:start + width]])])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("handoff", type=Path, help="authorized HotC_handoff extraction")
    parser.add_argument("output", type=Path, help="table directory, e.g. data/input/Mars/MGITM_HotC/tables")
    args = parser.parse_args()

    def read(name):
        data = (args.handoff / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != SOURCES[name]:
            fail(f"SHA-256 mismatch for {args.handoff / name}")
        return data.decode()

    args.output.mkdir(parents=True, exist_ok=True)
    writer = Writer(args.output)
    photon_spectra(read, writer)
    eid_spectra(read, writer)
    collision_tables(read, writer)
    for name, kind, filename, digest in writer.written:
        print(f"{name:24s} {kind:16s} {filename:32s} {digest}")


if __name__ == "__main__":
    main()
