"""Inspect native GOCE timestamps and flags without parsing accelerations."""

from bisect import bisect_left
from collections import Counter
from decimal import Decimal
import tarfile
import xml.etree.ElementTree as ET

NS = 1_000_000_000
EGG_KEYS = {
    "EGG_CCD_1i": (), "EGG_GIM_1i": (), "EGG_IAQ_1i": (),
    "EGG_TCT_1i": ("Flag_Origin_GPS",),
    "EGG_CTR_1i": ("DHS", "DSS", "Flag_Acc_Fail", "K2_Status_Flag"),
    "EGG_GGT_1i": ("Qual_Flag",),
}
STR_KEYS = {"STR_VC2_1i": ("Stid", "Cid", "Val_Flag", "Loc_Time", "Bbo_Flag", "Trs_Flag",
                           "Temp_Out_Range_Flag", "Asc_Tc_Flag", "Orb_Cor_Flag", "Seq_Flag",
                           "Est_Conf", "Nr_Of_Locks", "Nr_Of_Stars")}
HEADER_FIELDS = {"L0_Proc_Flag", "L0_Gaps_Flag", "L1b_Proc_Flag", "Product_Err",
                 "L1b_Gap", "PSO_Flag", "Missing_Line"}
PSO_KEYS = ("SST_PRD_2", "SST_PRM_2")


def ns(gps_seconds):
    """Use exact integer GPS nanoseconds for gap and coincidence checks."""
    result = Decimal(gps_seconds) * NS
    if not result.is_finite() or result != result.to_integral_value():
        raise ValueError("Expected a finite GPS time in integer nanoseconds")
    return int(result)


def time_node(node):
    if node is None or node.get("unit") != "s":
        raise ValueError("Missing GPS timestamp or unit")
    return Decimal(node.text)


def egg_provenance(stream, product):
    """Read the nominal processing lineage, stopping before any data records."""
    parts = []
    for line in stream:
        tag = line.strip()
        if tag.startswith(b"<Data_Block") or tag == b"</Earth_Explorer_File>":
            raise ValueError(f"Missing complete Earth Explorer header in {product}")
        if parts or tag == b"<Earth_Explorer_Header>":
            parts.append(line)
        if tag == b"</Earth_Explorer_Header>":
            break
    else:
        raise ValueError(f"Missing complete Earth Explorer header in {product}")
    tree = ET.fromstring(b"".join(parts))
    fixed = tree.find("Fixed_Header")
    variable = tree.find("Variable_Header")
    if (fixed is None or variable is None or fixed.findtext("File_Name") != product
            or fixed.findtext("File_Type") != "EGG_NOM_1b"):
        raise ValueError(f"Header does not identify nominal EGG product {product}")
    # EGG_NOM processing mode and the instrument's operating mode are
    # separate provenance. Keep the literal header text for source review.
    provenance = {
        "file_version": fixed.findtext("File_Version"),
        "reference_document": variable.findtext("MPH/Ref_Doc"),
        "software_version": variable.findtext("MPH/Software_Ver"),
        "operating_mode_header": variable.findtext("SPH/Op_Mode"),
        "source_datasets": [],
    }
    if any(not value for key, value in provenance.items() if key != "source_datasets"):
        raise ValueError(f"Missing processing identifiers in {product}")
    for dsd in variable.findall("SPH/List_of_DSDs/DSD"):
        filename = (dsd.findtext("Filename") or "").strip()
        if filename:
            name = (dsd.findtext("Data_Set_Name") or "").strip()
            if not name:
                raise ValueError(f"Unnamed source dataset {filename} in {product}")
            provenance["source_datasets"].append({"descriptor": name, "product": filename})
    if not provenance["source_datasets"]:
        raise ValueError(f"Missing source dataset references in {product}")
    flags = {}
    for element in tree.iter():
        if element.tag in HEADER_FIELDS:
            flags.setdefault(element.tag, []).append(element.text)
    return provenance, flags


def level1_records(stream, key_fields, header):
    markers = {f"<{key}>".encode(): key for key in key_fields}
    for line in stream:
        tag = line.strip()
        key = markers.get(tag)
        if key is None:
            if any(tag.startswith(f"<{field}".encode()) for field in HEADER_FIELDS):
                element = ET.fromstring(tag)
                header.setdefault(element.tag, []).append(element.text)
            continue
        terminator = b"</" + tag[1:]
        # Retain only the clock and status fields. CCD, IAQ and GIM data
        # values are never retained, parsed or emitted by this reader.
        selected = (("Tt_GPS_Str",) if key in STR_KEYS else ("Tt_GPS",)) + key_fields[key]
        prefixes = tuple(f"<{field}".encode() for field in selected)
        parts = [tag]
        for record_line in stream:
            field = record_line.strip()
            if field.startswith(prefixes):
                parts.append(field)
                if field == b"<Qual_Flag>":
                    for flag_line in stream:
                        part = flag_line.strip()
                        parts.append(part)
                        if part == b"</Qual_Flag>":
                            break
            if field == terminator:
                parts.append(field)
                break
        record = ET.fromstring(b"".join(parts))
        stamp = ns(time_node(record.find(selected[0])))
        values = {}
        for field in key_fields[key]:
            element = record.find(field)
            if element is None:
                raise ValueError(f"Missing {key}/{field}")
            if field == "Qual_Flag":
                values.update({f"Qual_Flag/{child.tag}": " ".join(child.text.split())
                               for child in element})
            else:
                values[field] = " ".join(element.text.split())
        yield key, stamp, values


def orbit_records(stream, reference):
    from goce_snapshot import gps_label_seconds

    section = None
    open_tag = {b"<SST_PRD_2>": "SST_PRD_2", b"<SST_PRM_2>": "SST_PRM_2"}
    close_tags = {b"</SST_PRD_2>", b"</SST_PRM_2>"}
    for line in stream:
        tag = line.strip()
        if tag in open_tag:
            section = open_tag[tag]
        elif tag in close_tags:
            section = None
        elif section == "SST_PRD_2" and tag == b"<Gregorian>":
            parts = [tag]
            for rest in stream:
                parts.append(rest.strip())
                if parts[-1] == b"</Gregorian>":
                    break
            fields = ET.fromstring(b"".join(parts))
            gps = gps_label_seconds(*(int(fields.findtext(name)) for name in
                                    ("Year", "Month", "Day_of_Month", "Hour", "Minute")),
                                    second=fields.findtext("Second"))
            yield section, ns(gps), {}
        elif section == "SST_PRM_2" and tag.startswith(b"<Time_Since_Reference_Epoch "):
            yield section, ns(reference + time_node(ET.fromstring(tag))), {}


def collect(path, kind, inventory, headers):
    from goce_snapshot import rotation_reference

    key_fields = EGG_KEYS if kind == "EGG_NOM_1B" else STR_KEYS
    is_orbit = kind == "SST_PSO_2_"
    names = PSO_KEYS if is_orbit else key_fields
    count = Counter()
    header = {}
    provenance = None
    with tarfile.open(path, "r|gz") as archive:
        suffix = ".DBL" if is_orbit else ".EEF"
        member = archive.next()
        while member is not None and member.name != path.stem + suffix:
            member = archive.next()
        if member is None:
            raise ValueError(f"Native member missing from {path}")
        with archive.extractfile(member) as stream:
            if kind == "EGG_NOM_1B":
                provenance, header = egg_provenance(stream, path.stem)
            records = (orbit_records(stream, rotation_reference(path)) if is_orbit else
                       level1_records(stream, key_fields, header))
            for kind, stamp, flags in records:
                series = inventory.setdefault(kind, {})
                if stamp in series:
                    raise ValueError(f"Duplicate {kind} timestamp {stamp} in {path.name}")
                series[stamp] = flags
                count[kind] += 1
    if set(count) != set(names):
        raise ValueError(f"Native stream missing from {path.name}: {set(names) - set(count)}")
    headers[path.name] = {"record_counts": dict(count), "flags": header}
    if provenance is not None:
        headers[path.name]["processing_provenance"] = provenance


def adjacent(times, target, max_gap, snap=0):
    """Provide the exact or two adjacent epochs, or return no support."""
    pos = bisect_left(times, target)
    for candidate in times[max(0, pos - 1):pos + 1]:
        if abs(candidate - target) <= snap:
            return (candidate,)
    if 0 < pos < len(times) and times[pos] - times[pos - 1] <= max_gap:
        return times[pos - 1], times[pos]
    return ()


def flag_counts(table, timestamps):
    result = {}
    for stamp in timestamps:
        for flag, value in table[stamp].items():
            result.setdefault(flag, Counter())[value] += 1
    return result


def day_summary(inventory, begin, end):
    times = {key: sorted(table) for key, table in inventory.items()}
    segments = {key: t[bisect_left(t, begin):bisect_left(t, end)] for key, t in times.items()}
    no_match = Counter()
    str_exceptions = []
    for sample in segments["EGG_CCD_1i"]:
        for key in ("EGG_GIM_1i", "EGG_IAQ_1i", "EGG_TCT_1i", "EGG_CTR_1i", "EGG_GGT_1i"):
            if sample not in inventory[key]:
                no_match[key] += 1
        if not adjacent(times["SST_PRD_2"], sample, 10 * NS):
            no_match["SST_PRD_2"] += 1
        # Existing Earth rotation derivative uses +/-1 s and the central time.
        if not all(adjacent(times["SST_PRM_2"], sample + offset * NS, NS)
                   for offset in (-1, 0, 1)):
            no_match["SST_PRM_2"] += 1
        # Independent timing support only. A direct match tolerates the
        # independent nanosecond clock rounding of the two native streams.
        str_epochs = adjacent(times["STR_VC2_1i"], sample, 501_000_000, snap=1_000)
        if not str_epochs:
            no_match["STR_VC2_1i"] += 1
            str_exceptions.append({"ccd_gps_ns": sample, "reason": "no adjacent STR support"})
        elif any(inventory["STR_VC2_1i"][t]["Val_Flag"] != "1" for t in str_epochs):
            no_match["STR_VC2_1i_Val_Flag_other_than_1"] += 1
            str_exceptions.append({"ccd_gps_ns": sample, "reason": "STR Val_Flag differs from 1",
                                   "str_gps_ns": str_epochs})
    stream_summary = {}
    cadences = {key: NS + 1_000_000 for key in EGG_KEYS}
    cadences.update({"SST_PRD_2": 10 * NS, "SST_PRM_2": NS, "STR_VC2_1i": 501_000_000})
    for key, group in segments.items():
        gaps = [right - left for left, right in zip(group, group[1:])]
        stream_summary[key] = {
            "epoch_count": len(group), "first_gps_ns": group[0] if group else None,
            "last_gps_ns": group[-1] if group else None,
            "gaps_exceeding_cadence": sum(gap > cadences[key] for gap in gaps),
            "largest_gap_s": max(gaps) / NS if gaps else None,
            "flag_value_counts": flag_counts(inventory[key], group),
        }
    return {
        "streams": stream_summary,
        "ccd_epochs_without_timing_support": {key: no_match[key] for key in (
            "EGG_GIM_1i", "EGG_IAQ_1i", "EGG_TCT_1i", "EGG_CTR_1i", "EGG_GGT_1i",
            *PSO_KEYS, "STR_VC2_1i")},
        "ccd_vc2_timing_or_validity_word_exceptions": str_exceptions,
        "ccd_epochs_with_supported_vc2_flag_other_than_1":
            no_match["STR_VC2_1i_Val_Flag_other_than_1"],
    }
