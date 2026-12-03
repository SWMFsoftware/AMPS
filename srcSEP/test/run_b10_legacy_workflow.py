#!/usr/bin/env python3
"""Compare B10 continuation in three isolated native processes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import struct
import time
import zlib

from run_b6_native_guards import run_case
from run_b6_native_witness import PHYSICS, write_input


MODELS = {"integrated": "self-consistent-integrated",
          "wave-number-resolved": "self-consistent-spectral"}
CASES = (("coupled", 1, 1), ("coupled", -1, -1), ("growth", 1, 1),
         ("damping", -1, 1), ("frozen", 1, 1), ("off", 1, 1), ("gap", 1, 1),
         ("historical", 1, 1))
ROLES = ("continuous", "write", "resume")
SAVE_PROBES = ("save", "open-window", "pending-queue", "moving-list", "failed-batch")
SEMANTIC_PROBES = ("duplicate", "pitch", "depth", "missing", "orphan", "grid",
                   "flux", "branch", "derived", "topology", "purpose", "abi", "numeric-format")
REFUSALS = ("rank", "late", "crc", "submode", *SAVE_PROBES, *SEMANTIC_PROBES)
SOURCE_ROOT = Path(__file__).resolve().parents[1]
FIXTURE = SOURCE_ROOT / "test/b10/restart_fixture.json"
SOURCES = ("physics_checkpoint.cpp", "legacy_b9_exchange.cpp",
           "util/sep_checkpoint_extended.h", "util/sep_b9_legacy_exchange.cpp",
           "util/sep_b9_native_validation.cpp", "util/sep_b6_native_validation.cpp",
           "test/run_b10_legacy_workflow.py", "test/b10/restart_fixture.json")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def cases(model, ranks):
    extra = (("edge", 1, 1),) if model == "wave-number-resolved" else ()
    if ranks == 2:
        extra += (("both-owners", 1, 1),)
    return CASES + extra


def corrupt_checkpoint(image, owner, defect, layout=None):
    """Perturb one writer section while retaining valid envelope CRCs.

    The native reader must reach its physical or ABI admission gate.
    Datum offsets come from the actual writer's independent readback.
    """
    data = bytearray(image)
    if data[:8] != b"AMPSPF1\0" or struct.unpack_from("<Q", data, 72)[0] != 6:
        raise ValueError("not a schema-6 AMPS cut")
    if defect == "abi":
        data[20] = 4 if data[20] == 8 else 8
        struct.pack_into("<I", data, 52, zlib.crc32(data[:52]))
        return data
    rows = []
    at = 64 + 3*8
    for _ in range(struct.unpack_from("<Q", data, 80)[0]):
        length, = struct.unpack_from("<Q", data, at)
        at += 8
        rows.append(bytearray(data[at:at+length]))
        at += length
    original = rows[owner]
    def repack():
        # Preserve the envelope widths and both CRCs. Only the selected
        # writer section's semantic fields are invalid.
        payload = data[64:88] + b"".join(struct.pack("<Q", len(row))+row for row in rows)
        struct.pack_into("<QI", data, 40, len(payload), zlib.crc32(payload))
        struct.pack_into("<I", data, 52, zlib.crc32(data[:52]))
        return data[:64] + payload

    at = 0

    def u():
        nonlocal at
        value, = struct.unpack_from("<Q", original, at)
        at += 8
        return value

    def skip_string():
        nonlocal at
        size = u()
        at += size

    def skip_doubles():
        nonlocal at
        count = u()
        at += count*8

    def skip_extended():
        nonlocal at
        u()  # sign
        if u():  # nonzero
            at += 8 + (digits+7)//8

    at = 3*8
    if u() != 1:
        raise ValueError("the semantic probe requires the B9 exchange submode")
    digits = u()
    if defect == "numeric-format":
        # Schema 6 declares the binary significand width inside the MPI
        # section. A foreign width must be rejected before GetExtended().
        struct.pack_into("<Q", original, at-8, 113 if digits != 113 else 64)
        return repack()
    purpose_at = at+16
    at += 7*8  # exponent bounds, run purpose, step, ranks, mover, clock
    for _ in range(5):
        skip_string()
    at += 16  # source schema and campaign
    skip_string()
    counters = u()
    at += counters*32 + 48  # source counters and background prefix
    skip_string()
    skip_string()
    at += 16  # background epochs
    for _ in range(2):
        skip_doubles()
    at += 8  # timestep initialization
    flux_offset = at+8+4*8  # section length, magic, schema, area and count
    skip_string()  # flux state
    skip_string()  # line owner name
    at += 24      # label, epoch, generation
    frame_at = at+8
    skip_string()  # immutable wave frame
    at += 16       # receipt counters
    for _ in range(5):
        skip_extended()
    count_at = at
    count = u()
    records = []
    depths = []
    meshes = []
    for _ in range(count):
        records.append(at)
        at += 24
        meshes.append(at+8)
        skip_string()
        depths.append(at)
        skip_extended()
        at += 8
    if defect in ("duplicate", "pitch", "depth", "missing", "orphan", "grid") and len(records) < 2:
        raise ValueError("probe needs two authoritatively owned orbits")
    if defect == "duplicate":
        original[records[1]:records[1]+8] = original[records[0]:records[0]+8]
    elif defect == "pitch":
        struct.pack_into("<Q", original, records[0]+16, 1 << 31)
    elif defect == "depth":
        offset = next((item for item in depths if struct.unpack_from("<Q", original, item+8)[0]), None)
        if offset is None:
            raise ValueError("fixture has no positive residual depth")
        struct.pack_into("<Q", original, offset, 1)
    elif defect == "missing":
        original[count_at:at] = struct.pack("<Q", 0)
    elif defect == "orphan":
        identity, = struct.unpack_from("<Q", original, records[-1])
        struct.pack_into("<Q", original, records[-1], identity+(1 << 20))
    elif defect == "grid":
        # Keep the pitch mesh well formed and change its first accessible
        # link's bin selector. The encoded link map uses bin+1, zero for gap.
        at = meshes[0]+24
        skip_extended()
        skip_extended()
        for _ in range(u()):
            skip_extended()
        links = u()
        link = next(at+8*i for i in range(links) if struct.unpack_from("<Q", original, at+8*i)[0])
        bin_key, = struct.unpack_from("<Q", original, link)
        struct.pack_into("<Q", original, link, 1 if bin_key!=1 else 2)
    elif defect == "flux":
        value, = struct.unpack_from("<d", original, flux_offset)
        struct.pack_into("<d", original, flux_offset, 2*value)
    elif defect == "branch":
        direction, = struct.unpack_from("<Q", original, frame_at+8)
        struct.pack_into("<Q", original, frame_at+8, 1-direction)
    elif defect == "purpose":
        struct.pack_into("<Q", original, purpose_at, 0)  # production purpose
    elif defect in ("replica", "derived", "topology"):
        at += 16  # MPI owner, native RNG seed
        skip_string()
        at += 16  # RNG normal flag/value
        for _ in range(2):
            at += 16  # boundary line count, components
            skip_doubles()
            for _ in range(u()):
                skip_doubles()
            skip_string()  # set flags
        at += 24  # shock state and radii
        skip_string()
        at += (3+17)*8  # host state, turbulence ledger and shock counters
        for _ in range(u()):
            at += 32
            skip_string()  # shock entry provenance
        if u()!=1:
            raise ValueError("expected a single stationary line")
        vertices=u()
        first_vertex=at
        if defect == "topology":
            position, = struct.unpack_from("<d", original, first_vertex)
            struct.pack_into("<d", original, first_vertex, position+1)
        else:
            for _ in range(vertices):
                at += 24
                skip_string()
            segments=u()
            if segments<=10 or layout is None:
                raise ValueError("expected the active primary segment and writer datum offsets")
            for _ in range(10):
                at += 8
                skip_string()  # associated wave data
                skip_doubles()
                for _ in range(u()):
                    skip_string()  # native PIC records
            segment_owner=u()
            segment_end=at+8+struct.unpack_from("<Q",original,at)[0]
            segment_data=at+8
            total, density, spectrum, bins=layout
            if defect=="replica" and segment_owner==owner:
                raise ValueError("the replica probe would change the authoritative segment")
            # Density is magnetic J/m^3, branch and bin energies are
            # magnetic J. A replica-only change keeps the authoritative
            # spectrum and all owner-ledger totals identical.
            offsets=[density]
            if defect=="replica":
                offsets += [total] + [spectrum+8*j for j in range(bins)]
            for offset in offsets:
                field=segment_data+offset
                if offset<0 or field+8>segment_end:
                    raise ValueError("wave datum offset lies outside writer segment")
                value, = struct.unpack_from("<d", original, field)
                struct.pack_into("<d", original, field, 2*value)
    else:
        raise ValueError(f"unknown semantic corruption {defect}")
    return repack()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--amps", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--build-revision", required=True)
    parser.add_argument("--ranks", nargs="+", type=int, choices=(1, 2), default=[1, 2])
    parser.add_argument("--workers", nargs="+", type=int, choices=(1, 2), default=[1])
    parser.add_argument("--models", nargs="+", choices=MODELS, default=list(MODELS))
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--timeout-s", type=int, default=240)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--quick", action="store_true", help="run the primary cut plus refusals")
    parser.add_argument("--openmp", action="store_true", help="run uninterrupted and unsupported-build controls")
    parser.add_argument("--expect-defect", choices=("save-rng", "reset-depth", "stale-waves",
                                                   "replay-request", "early-commit", "rounded-edge",
                                                   "other-owner-history", "double-payment",
                                                   "consumed-not-restored"),
                        help="require a compiled fault to reach its designated comparison")
    args = parser.parse_args()
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=False)
    executable = args.amps.resolve(strict=True)
    binary = digest(executable)
    launch_time = time.monotonic()
    fixture = json.loads(FIXTURE.read_text())
    if fixture["schema"] != 1:
        raise ValueError("unknown B10 restart fixture schema")

    def run(root, model, mode, branch, orientation, ranks, workers, role, checkpoint, recovery=None):
        directory = root / role
        directory.mkdir(parents=True)
        request = directory / "request"
        if mode == "historical":
            names = ("b6_legacy_slab_candidate.json", "b6_legacy_fixture.json",
                     "b6_legacy_slab_fixture.json")
            receipt, base, slab = (json.loads((PHYSICS / name).read_text()) for name in names)
            for name in names[1:]:
                if digest(PHYSICS / name) != receipt["inputs_sha256"][name]:
                    raise ValueError(f"stale historical B6 fixture {name}")
            write_input(request, branch, receipt["metrics"], base, slab, "no-replay")
            text = request.read_text().replace("srcsep-b6-native-v2", "srcsep-b10-history-v1", 1)
            request.write_text(text + f"{role} {checkpoint}\n")
        else:
            retry = "" if recovery is None else " "+json.dumps(str(recovery),ensure_ascii=False)
            request.write_text(f"srcsep-b10-native-v1 {mode} {branch} {orientation} {role} "
                               +json.dumps(str(checkpoint),ensure_ascii=False)+retry+"\n")
        report = directory / "report"
        command = [args.mpiexec, "-n", str(ranks), str(executable), "--test", "B10N01",
                   "--test-input", str(request), "--test-output-dir", str(directory / "artifacts"),
                   "--test-output", str(report), "--shock-model", "analytical",
                   "--turbulence-model", model, "--turbulence-source", MODELS[model],
                   "--coupling", "on" if mode == "historical" else "off", "--reflection", "off", "--cascade", "off"]
        results = []
        native = {}

        def score(code, _text):
            row, = json.loads((report / "results.json").read_text())["results"]
            if row["id"] != "B10N01" or (code == 0) != (row["status"] == "PASS"):
                return "ERROR", "unexpected linked registry result"
            native.update(row)
            return row["status"], row["message"]

        env = dict(os.environ, OMP_NUM_THREADS=str(workers))
        env.setdefault("OMPI_MCA_hwloc_base_binding_policy", "none")
        start = time.monotonic()
        run_case(results, directory, env, role, command, score, args.timeout_s)
        row = results[0]
        row.update(role=role, ranks=ranks, workers=workers, request_sha256=digest(request),
                   log=str((directory / row["log"]).relative_to(output)),
                   seconds=time.monotonic()-start, metrics=native.get("metrics", []))
        return row

    def observe(report, label, ranks, *, partial=False):
        observations = []
        for rank in range(ranks):
            paths = list(report.rglob(f"b10-{label}-{rank}.txt"))
            if partial and not paths:
                observations.append(None)
                continue
            if len(paths) != 1:
                raise ValueError(f"expected one {label} observation for rank {rank}, got {len(paths)}")
            observations.append(paths[0].read_bytes())
        return observations

    def particle_rows(report, label, ranks):
        return [{int(row.split()[1]):row.split() for row in payload.splitlines()
                 if row.startswith(b"particle ")} for payload in observe(report,label,ranks)]

    def observed_comparison(left, right):
        # Even a continued role that terminates in a host guard can write
        # authoritative pre-advance state. Record any witnessed difference
        # and keep missing rank observations visible.
        paired = [(a,b) for a,b in zip(left,right) if a is not None and b is not None]
        if any(a!=b for a,b in paired):
            return False
        return True if len(paired)==len(left) else None

    def rate_witness(report, model, mode, branch, orientation):
        # Compare host hazards at the same frozen stable ID, pitch node and
        # pair of outgoing bins. The two predictions use identical geometry
        # and clocks, with only the incident magnetic energy changed.
        paths=list(report.rglob("b10-rate-*.txt"))
        if len(paths)!=1:
            raise ValueError(f"expected one B10 stale-rate witness, got {len(paths)}")
        measured=paths[0].read_text().split()
        expected=fixture["rates"][f"{model}-{mode}-b{branch}-o{orientation}"]
        cut,seed,margin=map(Decimal,measured[5:])
        frozen_cut,frozen_seed,frozen_margin=map(Decimal,expected[5:])
        tolerance=Decimal("1e-13")
        # Subtracting two close rates magnifies their relative errors.
        # Compare the dimensionless margin with a propagated absolute bound.
        return (measured[:5]==expected[:5] and
                abs(cut-frozen_cut)<=tolerance*frozen_cut and
                abs(seed-frozen_seed)<=tolerance*frozen_seed and
                abs(margin-frozen_margin)<=4*tolerance and
                margin>=1000*tolerance)

    def owner_witness(report, model, branch):
        # The two-rank geometry is fixed. Check the full layout on both
        # replicas, then the owner-local ID roster, magnetic bins and net
        # magnetic work in J at the written cut. Seed energy is exactly 1 J.
        reference=fixture["two_owners"]
        active=int(branch<0)
        width=128 if model=="wave-number-resolved" else 1
        for rank, payload in enumerate(observe(report,"cut",2)):
            rows=[row.decode().split() for row in payload.splitlines()]
            owners,=[row[1:] for row in rows if row[0]=="owners"]
            if list(map(int,owners))!=reference["map"]:
                return False
            control=reference[model][str(rank)]
            first,stride,count=control["ids"]
            actual=sorted((int(row[1]),int(row[2])) for row in rows if row[0]=="particle")
            segment=control["segment"]
            if actual!=[(identity,segment) for identity in range(first,first+stride*count,stride)]:
                return False
            wave,=[row for row in rows if row[:2]==["wave",str(segment)]]
            start=2+active*width
            values={str(i):value for i,item in enumerate(wave[start:start+width])
                    if (value:=Decimal(item))!=0}
            expected={i:Decimal(joules) for i,joules in control["bins_j"].items()}
            tolerance=Decimal("1e-13")
            work=sum(values.values())-1
            frozen_work=Decimal(control["work_j"])
            if (values.keys()!=expected.keys() or
                    any(abs(value-expected[i])>tolerance*abs(expected[i]) for i,value in values.items()) or
                    frozen_work==0 or abs(work-frozen_work)>tolerance*abs(frozen_work)):
                return False
        return True

    def physical_history(report, ranks):
        # MPI placement and the process RNG are layout-specific. The keyed
        # mover state is on each particle row and remains in the comparison.
        first, *peers = [data.splitlines() for data in observe(report, "final", ranks)]
        common = [line for line in first if line.startswith((b"clock", b"wave", b"receipt"))]
        if any([line for line in peer if line.startswith((b"clock", b"wave", b"receipt"))] != common
               for peer in peers):
            raise ValueError("replicas disagree on final waves, clock or receipt")
        particles = sorted(line for rank in (first, *peers) for line in rank
                           if line.startswith(b"particle"))
        if len({row.split()[1] for row in particles}) != len(particles):
            raise ValueError("duplicate particle ID in layout comparison")
        events = sorted(line for rank in (first, *peers) for line in rank if line.startswith(b"event"))
        receipt, = [row.split()[1:] for row in common if row.startswith(b"receipt")]
        return [row for row in common if not row.startswith(b"receipt")] + particles + events, receipt

    def equivalent(history, reference):
        fields, receipt = history
        other_fields, other_receipt = reference
        # The two-owner case can sum independently rounded owner subtotals.
        # Particle states, waves, event marks/times and integer counts have
        # identical inputs and still compare exactly.
        return fields == other_fields and receipt[:2] == other_receipt[:2] and all(
            abs(a-b) <= Decimal("1e-13")*max(abs(a), abs(b)) for a, b in
            zip((Decimal(value.decode("ascii")) for value in receipt[2:]),
                (Decimal(value.decode("ascii")) for value in other_receipt[2:])))

    def triplet(task):
        model, mode, branch, orientation, ranks, workers = task
        key = f"{model}-{mode}-b{branch}-o{orientation}-n{ranks}-w{workers}"
        root = output / key
        cut = root / "cut.bin"
        roles = ("openmp", "thread-refusal") if args.openmp else ROLES
        if args.expect_defect=="early-commit":
            roles=("write","late-refusal")
        if args.expect_defect in ("stale-waves","replay-request","double-payment"):
            roles=("continuous",)
        before = time.monotonic()
        runs = []
        check = {"check": key, "case": [model, mode, branch, orientation, ranks, workers],
                 "roles": runs, "status": "ERROR"}
        try:
            for role in roles:
                runs.append(run(root, model, mode, branch, orientation, ranks, workers, role, cut))
                if args.expect_defect in ("stale-waves","replay-request","double-payment"):
                    native=runs[-1]
                    metrics={item["name"]:item["value"] for item in native["metrics"]}
                    if args.expect_defect=="stale-waves":
                        check["rate_witness"]=rate_witness(root/role,model,mode,branch,orientation)
                        caught=metrics.get("rate_error",0)>1e-13 and check["rate_witness"]
                    elif args.expect_defect=="double-payment":
                        caught=metrics.get("kinetic_wave_residual",0)>1e-12
                    else:
                        # A prescribed fixture has no hazard. Its only
                        # possible nonzero step-2 events are repeated pay.
                        receipt,=[row for row in observe(root/role,"final",ranks)[0].splitlines()
                                  if row.startswith(b"receipt")]
                        caught=int(receipt.split()[2])>0
                    evidence={"stale-waves":"independent same-node rate",
                              "replay-request":"nonzero spent-request event count",
                              "double-payment":"independent kinetic and magnetic ledger"}
                    check.update(status="PASS" if native["status"]=="FAIL" and caught else "FAIL",
                                 reason=args.expect_defect+" checked by "+evidence[args.expect_defect])
                    return check
                if role=="write" and cut.is_file():
                    check["checkpoint_sha256"] = digest(cut)
                    check["checkpoint_bytes"] = cut.stat().st_size
                elif not args.openmp and role in ("resume", "late-refusal"):
                    original_hash=check.get("checkpoint_sha256")
                    if original_hash and (not cut.is_file() or digest(cut)!=original_hash):
                        check["checkpoint_changed"]=True
                if args.expect_defect=="rounded-edge" and role=="resume":
                    continuous=particle_rows(root/"continuous","cut",ranks)
                    loaded=particle_rows(root/role,"loaded",ranks)
                    bad_pitches=[(rank,identity,original[11],readback[11],Decimal(original[7].decode()))
                                 for rank,(c,r) in enumerate(zip(continuous,loaded))
                                 for identity,original in c.items()
                                 if (readback:=r.get(identity)) is not None and original[11]!=readback[11]]
                    sign_coverage={velocity>0 for _,_,_,_,velocity in bad_pitches}
                    log=(output/runs[-1]["log"]).read_text(errors="replace")
                    guard="B9 encoded orbit and pitch state disagree" in log
                    detected=sign_coverage=={False,True} and runs[-1]["exit_code"]!=0 and guard
                    check.update(status="PASS" if detected else "FAIL",
                                 reason="wrong restored pitch index observed before the B9 orbit guard",
                                 changed_pitch_indices=[(rank,identity,int(old),int(new))
                                                        for rank,identity,old,new,_ in bad_pitches])
                    if check.get("checkpoint_changed"):
                        check.update(status="ERROR",reason="the writer's checkpoint disappeared or changed")
                    return check
                if args.expect_defect=="early-commit" and role=="late-refusal":
                    # The native refusal now also enforces an unchanged
                    # committed generation. Early publication can fail that
                    # guard before the valid retry, so independently read
                    # both live snapshots even after a native FAIL.
                    refused=root/role
                    changed=observe(refused,"before",ranks)!=observe(refused,"after",ranks)
                    native=runs[-1]
                    veto=(native["status"] in ("PASS","FAIL") and
                          "B10 late owner veto" in native["reason"])
                    check.update(status="PASS" if changed and veto else "FAIL",
                                 reason="late owner veto exposed live publication before the final vote")
                    if check.get("checkpoint_changed"):
                        check.update(status="ERROR",reason="the writer's checkpoint disappeared or changed")
                    return check
                if role=="write" and not cut.is_file():
                    break
            if args.openmp:
                # An unsupported-build refusal must leave all live owners
                # intact. Run matching OpenMP trajectories separately below.
                refused = root / "thread-refusal"
                equal = observe(refused, "before", ranks) == observe(refused, "after", ranks)
                check["comparisons"] = {"refusal_atomic": equal and not cut.exists()}
            else:
                def compared(reference, role, label):
                    expected=observe(root/"continuous",reference,ranks,partial=True)
                    measured=observe(root/role,label,ranks,partial=True)
                    return observed_comparison(expected,measured)

                check["comparisons"] = {
                    "writer_cut": compared("cut","write","cut"),
                    "save_noninvasive": compared("cut","write","after-save"),
                    "reader_cut": compared("cut","resume","loaded"),
                    "writer_final": compared("final","write","final"),
                    "reader_final": compared("final","resume","final"),
                    "checkpoint_unchanged": (cut.is_file() and digest(cut)==check["checkpoint_sha256"]
                                             if "checkpoint_sha256" in check else None),
                }
            comparisons=check["comparisons"]
            if comparisons.get("checkpoint_unchanged") is False:
                check.update(reason="the writer's checkpoint disappeared or changed")
                return check
            if args.expect_defect=="consumed-not-restored":
                # Loss of the marker makes the real host reject an attempt to
                # reuse step 1's request on step 2. Read the persisted live
                # state before that abort and require the exact 1 -> 0 change.
                original=particle_rows(root/"continuous","cut",ranks)
                loaded=particle_rows(root/"resume","loaded",ranks)
                pairs=[(left[identity],right[identity]) for left,right in zip(original,loaded)
                       for identity in left if identity in right]
                resume_log=(output/runs[-1]["log"]).read_text(errors="replace")
                detected=(len(pairs)==1 and pairs[0][0][13]==b"1" and pairs[0][1][13]==b"0"
                          and pairs[0][0][:13]+pairs[0][0][14:]==pairs[0][1][:13]+pairs[0][1][14:]
                          and all(row["status"]=="PASS" for row in runs[:2])
                          and runs[-1]["exit_code"]!=0 and comparisons["reader_cut"] is False
                          and comparisons["checkpoint_unchanged"] is True
                          and "B9 prescribed request belongs to a different host interval" in resume_log)
                check.update(status="PASS" if detected else "FAIL",
                             reason="restored consumed marker and subsequent host interval guard")
                return check
            bad_role=next((row for row in runs if row["status"]=="ERROR"),None) or next(
                (row for row in runs if row["status"]!="PASS"),None)
            if bad_role is not None:
                check.update(status=bad_role["status"],reason=bad_role["reason"])
                return check
            if any(equal is None for equal in comparisons.values()):
                check.update(reason="missing required B10 state comparison")
                return check
            if mode in ("coupled","both-owners") and not args.openmp:
                comparisons["rate_witness"]=all(
                    rate_witness(root/role,model,mode,branch,orientation) for role in roles)
            if mode=="both-owners" and not args.openmp:
                comparisons["owner_witness"]=all(owner_witness(root/role,model,branch)
                                                 for role in ("continuous","write"))
            check["status"] = "PASS" if all(comparisons.values()) else "FAIL"
            if args.expect_defect:
                target = "save_noninvasive" if args.expect_defect=="save-rng" else "reader_cut"
                failed = [name for name, equal in check["comparisons"].items() if not equal]
                collateral = {"writer_final"} if args.expect_defect=="save-rng" else {"reader_final"}
                caught = target in failed and set(failed) <= collateral | {target}
                if args.expect_defect=="save-rng":
                    cut_rows=particle_rows(root/"write","cut",ranks)
                    saved_rows=particle_rows(root/"write","after-save",ranks)
                    # The Dmumu stream is the second of three five-word
                    # records in each particle row. Verify the live draw
                    # state changed by exactly one unsigned increment.
                    advance=0x9e3779b97f4a7c15
                    changed=[(int(saved[identity][20])-int(fields[20])) % (1<<64)
                             for original,saved in zip(cut_rows,saved_rows)
                             for identity,fields in original.items() if identity in saved]
                    caught=(caught and len(changed)==96 and
                            all(delta==advance for delta in changed))
                    check["operative_streams_advanced"]=sum(delta==advance for delta in changed)
                if args.expect_defect=="other-owner-history":
                    cut_obs=observe(root/"continuous","cut",ranks)
                    restored=observe(root/"resume","loaded",ranks)
                    caught=caught and ranks==2 and cut_obs[0]==restored[0] and cut_obs[1]!=restored[1]
                check.update(status="PASS" if caught else "FAIL",
                             reason=f"{args.expect_defect}: failed comparisons {failed}")
        except (OSError, ValueError, KeyError) as error:
            check["reason"] = str(error)
        finally:
            check["seconds"] = time.monotonic()-before
        return check

    def selected_cases(model, ranks):
        if args.openmp:
            return (("worker-cells",1,1),)
        if args.expect_defect=="replay-request":
            return (("growth",1,1),)
        if args.expect_defect=="consumed-not-restored":
            return (("growth",1,1),("damping",-1,1))
        if args.expect_defect=="rounded-edge":
            return (("edge",1,1),)
        if args.expect_defect=="other-owner-history":
            return (("both-owners",1,1),)
        return CASES[:1] if args.quick or args.expect_defect else cases(model,ranks)

    tasks = [(m, *case, n, w) for m in args.models for n in args.ranks for w in args.workers
             for case in selected_cases(m,n)]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(triplet, tasks))

    def refusals(model, ranks):
        # Each group owns one cut file. Keep its refusal attempts ordered
        # while using separate processes and files for the other groups.
        rows = []
        origin = output / f"{model}-coupled-b1-o1-n{ranks}-w1" / "cut.bin"
        if not origin.is_file():
            return []
        probes = (*REFUSALS, "replica") if ranks==2 else REFUSALS
        layout_line, = [row for row in observe(origin.parent/"write", "cut", ranks)[0].splitlines()
                        if row.startswith(b"layout ")]
        layout = tuple(map(int,layout_line.split()[1:]))
        for defect in probes:
            role = defect+"-refusal"
            reader = 3-ranks if defect=="rank" else ranks
            root = output / f"{model}-{role}-n{ranks}"
            image = origin
            if defect == "crc":
                root.mkdir()
                image = root / "corrupt.bin"
                data = bytearray(origin.read_bytes())
                data[-1] ^= 1
                image.write_bytes(data)
            if defect in SEMANTIC_PROBES or defect=="replica":
                root.mkdir()
                image = root / "semantic.bin"
                blob = origin.read_bytes()
                # Mutate matching copies of declared common state for
                # physical admission tests. The replica witness alters
                # only rank 0, which does not own primary segment 10.
                if defect in ("flux","branch","derived","topology","purpose"):
                    owners = range(ranks)
                else:
                    owners = (0 if defect in ("replica","abi") else ranks-1,)
                for owner in owners:
                    blob = corrupt_checkpoint(blob, owner, defect, layout)
                image.write_bytes(blob)
            if defect == "submode":
                image = output / f"{model}-historical-b1-o1-n{ranks}-w1" / "cut.bin"
                if args.quick:
                    continue
            before_hash=digest(image) if image.is_file() else None
            valid_cut = output/f"{model}-coupled-b1-o1-n{reader}-w1"/"cut.bin"
            recovery = None if defect in SAVE_PROBES else valid_cut
            row = run(root, model, "coupled", 1, 1, reader, 1, role, image, recovery)
            try:
                live_equal=observed_comparison(observe(root/role,"before",reader,partial=True),
                                              observe(root/role,"after",reader,partial=True))
                row["refusal_live_unchanged"]=live_equal
                if not image.is_file() or digest(image)!=before_hash:
                    row.update(status="ERROR", reason="the refused checkpoint disappeared or changed")
                elif row["status"]=="PASS" and live_equal is None:
                    row.update(status="ERROR",reason="missing live comparison after refusal")
                elif row["status"] == "PASS" and live_equal is False:
                    row.update(status="FAIL", reason="refusal changed live state")
                if row["status"]=="PASS" and recovery is not None:
                    row["retry_matches_cut"]=observe(root/role,"recovered",reader)==observe(
                        recovery.parent/"write","cut",reader)
                    if not row["retry_matches_cut"]:
                        row.update(status="FAIL",reason="retry changed the restored cut state")
            except (OSError, ValueError) as error:
                row.update(status="ERROR", reason=str(error))
            row["check"] = root.name
            row["input_checkpoint_sha256"]=before_hash
            rows.append(row)
        return rows

    if not args.openmp and not args.expect_defect and set(args.ranks) == {1, 2}:
        groups = [(model, ranks) for model in args.models for ranks in (1, 2)]
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for rows in pool.map(lambda group: refusals(*group), groups):
                results.extend(rows)

    comparisons = {}
    groups = {}
    for row in results if not args.expect_defect else []:
        if "case" not in row or row["status"] != "PASS":
            continue
        model, mode, branch, orientation, ranks, workers = row["case"]
        if mode in ("historical", "both-owners"):
            continue
        key = f"{model}-{mode}-b{branch}-o{orientation}"
        groups.setdefault(key, []).append((row["check"], ranks, workers))
    for key, layouts in groups.items():
        if len(layouts) < 2:
            continue
        role = "openmp" if args.openmp else "continuous"
        try:
            histories = [physical_history(output/name/role, ranks)
                         for name, ranks, _ in layouts]
            comparisons[key] = all(equivalent(history, histories[0]) for history in histories)
        except (OSError, ValueError) as error:
            print(f"ERROR {key} {error}")
            comparisons[key] = False

    (output / "results.json").write_text(json.dumps({
        "schema": "srcsep-b10-workflow-v1", "revision": args.build_revision,
        "executable": str(executable), "executable_sha256": binary,
        "runner_source_sha256": {name: digest(SOURCE_ROOT/name) for name in SOURCES},
        "fixture_sha256": digest(FIXTURE),
        "executable_unchanged": digest(executable) == binary, "elapsed_s": time.monotonic()-launch_time,
        "local_child_peak_rss_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        "results": results, "layout_comparisons": comparisons, "expected_defect": args.expect_defect,
    }, indent=2) + "\n")
    return int(not results or digest(executable) != binary or
               any(row["status"] != "PASS" for row in results) or not all(comparisons.values()))


if __name__ == "__main__":
    raise SystemExit(main())
