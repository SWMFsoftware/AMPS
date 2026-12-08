"""Verify P4 ownership changes and summarize local packing instrumentation."""
import argparse
from itertools import product
import json
from pathlib import Path
import re

import numpy as np

from compare import compare, load


RANKS = 4
INTEGER_FIELDS = (
    "prepare rebuilds allocations frees allocated released live_before "
    "live_after peak exchange_calls inter_rank_bytes layout_hash"
).split()
TIME_FIELDS = "prepare_s heap_s pack_s mpi_s unpack_s".split()
OBSERVABLE_TOLERANCE = 2e-11


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load_profile(path, count):
    result = []
    for rank in range(RANKS):
        profile = path / f"p4-pack-profile-rank-{rank}.tsv"
        with profile.open() as stream:
            require(stream.readline().split() == ["#", *INTEGER_FIELDS, *TIME_FIELDS],
                    f"{profile}: wrong profile schema")
            rows = []
            for line in stream:
                values = line.split()
                integer, times = values[:len(INTEGER_FIELDS)], values[len(INTEGER_FIELDS):]
                require(len(times) == len(TIME_FIELDS), f"{profile}: wrong row width")
                row = dict(zip(INTEGER_FIELDS, map(int, integer)))
                row.update(dict(zip(TIME_FIELDS, map(float, times))))
                require(row["prepare"] == len(rows) + 1 and min(row.values()) >= 0
                        and all(np.isfinite(row[k]) for k in TIME_FIELDS),
                        f"{profile}: invalid profile row")
                require(row["live_before"] + row["allocated"] - row["released"] == row["live_after"]
                        and row["peak"] >= max(row["live_before"], row["live_after"])
                        and 0 <= sum(row[k] for k in TIME_FIELDS[1:]) <= row["prepare_s"],
                        f"{profile}: storage or phase accounting did not close")
                if rows:
                    require(row["live_before"] == rows[-1]["live_after"],
                            f"{profile}: workspace changed between prepares")
                rows.append(row)
        require(len(rows) == count, f"{profile}: incomplete preparation history")
        result.append(rows)
    return result


def same_wire(baseline, cached):
    keys = ("exchange_calls", "inter_rank_bytes", "layout_hash")
    return all(tuple(a[k] for k in keys) == tuple(b[k] for k in keys)
               for a_rank, b_rank in zip(baseline, cached) for a, b in zip(a_rank, b_rank))


def read_phase(path, phase):
    headers, blocks, corners, particles = {}, {}, {}, {}
    for rank in range(RANKS):
        with (path / f"repartition-{phase}-rank-{rank}.tsv").open() as stream:
            tag, owner, generation, builds, dt = stream.readline().split()
            require(tag == "H" and int(owner) == rank and float(dt) == .25,
                    f"{path}: invalid generation receipt")
            headers[rank] = (int(generation), int(builds))
            for line in stream:
                tag, *columns = line.split()
                width = {"B": 3, "C": 10, "P": 12}[tag]
                require(len(columns) == width, f"{path}: invalid {tag} record")
                key_width = 4 if tag == "P" else 3
                key = tuple(map(int, columns[:key_width]))
                table = {"B": blocks, "C": corners, "P": particles}[tag]
                require(key not in table, f"{path}: duplicate ownership for {key}")
                require(np.isfinite([float(value) for value in columns[key_width:]]).all(),
                        f"{path}: non-finite field or marker receipt")
                table[key] = (rank, tuple(columns[key_width:]))
    require(set(blocks) == set(product((0, 16), (0, 16), (0, 8))),
            f"{path}: block inventory")
    require(set(corners) == set(product(range(32), range(32), range(16))),
            f"{path}: corner inventory")
    require(len(particles) == 2*30*32*16 and {key[3] for key in particles} == {0, 1},
            f"{path}: particle inventory")
    for (i, j, k), (rank, _) in corners.items():
        require(rank == blocks[16*(i//16), 16*(j//16), 8*(k//8)][0],
                f"{path}: corner assigned to the wrong block owner")
    for (i, j, k, _), (rank, state) in particles.items():
        require(i not in (15, 16) and rank == corners[i, j, k][0] and
                tuple(map(float, state[2:5])) == (i+.5, j+.5, k+.5),
                f"{path}: marker left its prescribed cell")
    return headers, blocks, corners, particles


def first_step_work(path):
    records=re.findall(r"^ECSIM_COMOVING_WORK 1 (\S+) (\S+)$",
                       (path/"run.log").read_text(),re.M)
    require(len(records) == 1, f"{path}: missing first-step work")
    work=tuple(map(float,records[0]))
    require(np.isfinite(work).all(),f"{path}: invalid first-step work")
    return work


def movement(baseline, cached, stale, control):
    for path in (baseline, cached, control):
        require((path/"exit-status.txt").read_text().strip() == "0", f"{path}: launch failed")
        require("FO_SPARSE_SOLVE_V1 NEW matched" in (path/"run.log").read_text(),
                f"{path}: missing actual-solve RHS check")
    signatures = re.findall(r"Domain Decomposition Signature is (0x[\da-f]+)",
                            (cached/"run.log").read_text())
    require(len(signatures) == 2 and signatures[0] != signatures[1],
            "expected a distinct decomposition signature after one redistribution")
    stale_log = (stale/"run.log").read_text()
    # The negative must show real movement before attempting to use a
    # retired halo. A mesh setup abort and a launcher timeout are errors.
    require((stale/"exit-status.txt").read_text().strip() not in ("0", "124")
            and "FO_P4_STALE_AFTER_REPARTITION " in stale_log
            and "centre halo requires a new mesh plan" in stale_log
            and "FO_SPARSE_SOLVE_V1" not in stale_log, "stale-plan control missed the generation guard")
    before, after = read_phase(cached, 0), read_phase(cached, 1)
    for phase, result in enumerate((before, after)):
        require(read_phase(baseline, phase) == result,
                f"FAIL: retained storage changed records at phase {phase}")
    old_header, old_blocks, old_corners, old_particles = before
    new_header, new_blocks, new_corners, new_particles = after
    # The mesh generation is a rank-local invalidation key. Allocating,
    # moving and retiring AMR objects can each advance it during a single
    # call to the repartitioner. The halo-build count must advance once.
    require(all(old_header[r][1] == 1 and new_header[r][1] == 2
                and new_header[r][0] > old_header[r][0] for r in range(RANKS)),
            "wrong mesh generation or number of halo builds")
    moved_blocks = {key for key in old_blocks if old_blocks[key][0] != new_blocks[key][0]}
    require(moved_blocks, "the repartition fixture did not move any physical blocks")
    require(old_particles.keys() == new_particles.keys() and
            all(row[1] == new_particles[key][1] for key, row in old_particles.items()),
            "FAIL: particle state changed without a push")
    moved_particles = sum(row[0] != new_particles[key][0] for key, row in old_particles.items())
    require(moved_particles > 0, "the repartition fixture did not migrate occupied blocks")
    reference, measured = (np.array([table[key][1] for key in sorted(table)], dtype=float)
                           for table in (old_corners, new_corners))
    scaled = np.max(abs(measured-reference)/np.maximum(1, np.maximum(abs(measured),abs(reference))),axis=0)
    require(float(max(scaled)) <= OBSERVABLE_TOLERANCE,
            "FAIL: repartition changed the physical source above the replay limit")
    profiles = [load_profile(path, 3) for path in (baseline, cached)]
    require(same_wire(*profiles), "FAIL: retained storage changed the preparation wire layout")
    control_profile = load_profile(control, 2)
    require(all([row["rebuilds"] for row in rows] == [1, 0] for rows in control_profile),
            "no-move control unexpectedly rebuilt the halo")
    require(same_wire([[rows[0]] for rows in profiles[1]],
                      [[rows[0]] for rows in control_profile]),
            "FAIL: no-move control started with different preparation traffic")
    require(any(rows[0]["layout_hash"] != rows[1]["layout_hash"] for rows in profiles[1]),
            "the repartition fixture did not change a measured peer schedule")
    for rank in range(RANKS):
        rows = np.loadtxt(control/f"charge-rank-{rank}.tsv",ndmin=2)
        require(rows.shape[1] == 10 and np.isfinite(rows).all(),
                f"invalid no-move owner receipt for rank {rank}")
        beta = 4*np.pi*.25*.5
        for row in rows:
            key = tuple(map(int,row[:3]))
            owner, state = old_corners[key]
            bulk, rhs = np.array(state[:4],dtype=float), np.array(state[4:],dtype=float)
            require(rank == owner and np.array_equal(row[3:7],bulk)
                    and np.max(abs(row[7:]+rhs/beta)) <= OBSERVABLE_TOLERANCE,
                    "FAIL: no-move control disagrees with the pre-repartition owner record")
    # Validate the independently interposed MPI messages, including those
    # outside Prepare. This compares all exact payloads, not just hashes.
    wire = compare(baseline, cached, RANKS)
    require(wire["status"] == "PASS", "FAIL: change in PMPI peer schedule at fixed partition")
    require(first_step_work(baseline) == first_step_work(cached),
            "FAIL: retained storage changed signed work after repartition")
    load(control, RANKS)
    return dict(moved_blocks=len(moved_blocks), moved_particles=moved_particles,
                particle_count=len(old_particles), errors_by_component=scaled.tolist(),
                decomposition_signatures=signatures,
                local_generation_advances=[new_header[r][0]-old_header[r][0] for r in range(RANKS)],
                first_step_work_norm=first_step_work(cached)[0],
                peer_trace=wire, stale_plan="PASS", no_move_control="PASS")


def show_profile(baseline, cached, count, first, dense):
    profiles = [load_profile(arm, count) for arm in (baseline, cached)]
    require(same_wire(*profiles), "FAIL: timed arms used different halo traffic")
    results = {}
    for key, path, profile in zip(("baseline", "cached"), (baseline, cached), profiles):
        for rows in profile:
            require([row["rebuilds"] for row in rows] == [1]+[0]*(count-1),
                    f"{key}: steady comparison unexpectedly rebuilt the plan")
        window = [rows[first:] for rows in profile]
        pooled = [row for rows in window for row in rows]
        if key == "cached":
            require(all(row["allocations"] == row["frees"] == row["allocated"] == row["released"] == 0
                        and row["live_before"] == row["live_after"] == row["peak"] > 0 for row in pooled),
                    "FAIL: cached steady state churned or changed the packing allocation")
        else:
            require(all(row["allocations"] == row["frees"] > 0 and
                        row["live_before"] == row["live_after"] == 0 for row in pooled),
                    "FAIL: baseline did not allocate and free temporary buffers")
        report = dict(
            prepare_count=count, steady_prepares=count-first,
            setup_allocations_by_rank=[rows[0]["allocations"] for rows in profile],
            allocations_per_rank_per_prepare=sorted({row["allocations"] for row in pooled}),
            allocated_bytes_per_rank_per_prepare=sorted({row["allocated"] for row in pooled}),
            retained_bytes_per_rank=[rows[-1]["live_after"] for rows in window],
            max_peak_packing_bytes=max(row["peak"] for row in pooled),
            inter_rank_bytes_per_prepare=sorted({
                sum(rows[i]["inter_rank_bytes"] for rows in window) for i in range(count-first)}),
        )
        # A median of per-preparation rank maxima avoids adding phases from
        # different ranks and mistaking their sum for one step duration.
        for field in TIME_FIELDS:
            report[field+"_median_rank_max"] = float(np.median([
                max(rows[i][field] for rows in window) for i in range(count-first)]))
        if dense:
            data = (path/"stdout.log").read_text()
            times = {int(step):float(time) for step,time in
                     re.findall(r"^APP_PROFILE_STEP_V1 (\d+) (\S+)$", data, re.M)}
            require(times.keys() == set(range(1,count+1)), f"{path}: incomplete whole-step profile")
            report["step_s_median_rank_max"] = float(np.median([
                times[i+1] for i in range(first,count)]))
            report["median_phase_fractions_of_max_step"] = {
                field: float(np.median([
                    max(rows[i][field] for rows in profile)/times[i+1] for i in range(first,count)]))
                for field in TIME_FIELDS
            }
        results[key] = report
    return results


def score(root):
    move = movement(root/"measured-migrate-baseline", root/"measured-migrate-cached",
                    root/"measured-stale-cached", root/"measured-no-migration")
    warm = json.loads((root/"dense-score.json").read_text())
    require(warm["status"] == "PASS", "dense matched physical comparison failed")
    sparse = [root/f"timed-sparse-{arm}" for arm in ("baseline","cached")]
    for path in sparse:
        require((path/"exit-status.txt").read_text().strip() == "0" and
                "FO_SPARSE_SOLVE_V1 NEW matched" in (path/"run.log").read_text(),
                "missing sparse production solve")
    for rank in range(RANKS):
        filename = f"charge-rank-{rank}.tsv"
        require((sparse[0]/filename).read_bytes() == (sparse[1]/filename).read_bytes(),
                f"FAIL: changed sparse owner source at rank {rank}")
    require(first_step_work(sparse[0]) == first_step_work(sparse[1]),
            "FAIL: retained storage changed sparse signed work")
    return dict(status="PASS", cluster_speedup="SKIPPED", ownership=move,
                dense_physics=warm["numerical"],
                dense=show_profile(root/"timed-dense/baseline",root/"timed-dense/cached",32,8,True),
                sparse=show_profile(*sparse,2,1,False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        result=score(args.packet)
    except (OSError,ValueError,KeyError) as exc:
        reason=str(exc)
        result=dict(status="FAIL" if reason.startswith("FAIL:") else "ERROR",
                    cluster_speedup="SKIPPED", reason=reason)
    with args.output.open("x") as out:
        json.dump(result,out,indent=2,allow_nan=False)
        out.write("\n")
    return {"PASS":0,"FAIL":1,"ERROR":2}[result["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
