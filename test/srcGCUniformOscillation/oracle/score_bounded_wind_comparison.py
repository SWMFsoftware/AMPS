#!/usr/bin/env python3
"""Score the compact body-free AMPS / external composite wind comparison.

The external Cartesian plot has binary64 AMReX FABs with explicitly
exported coordinates and fields. We read the physical leaves and compare
the same region definitions on both meshes. The fields are in nT and the
Cartesian chart is shifted to put the proposed body centre at the origin.
"""

import argparse
import json
import re
from pathlib import Path

import numpy as np

BOX = r"\(\(([-\d,]+)\) \(([-\d,]+)\) \(([-\d,]+)\)\)"
GUIDE_NT = np.array([0., 1.5, 0.])
B_TO_NT = 1. / 0.108432391293784


def read_fabs(folder, count, columns, width):
    header = (folder / "Cell_H").read_text()
    boxes = re.findall("^" + BOX + "$", header, re.M)
    offsets = re.findall(r"^FabOnDisk: (Cell_D_[0-9]+) (\d+)$", header, re.M)
    assert boxes and len(boxes) == len(offsets)
    assert header.splitlines()[:4] == ["1", "1", str(count), "0"]
    records = []
    for bounds, (filename, offset) in zip(boxes, offsets):
        low, high, kind = [np.fromstring(x, sep=",", dtype=int) for x in bounds]
        assert np.all(kind == 0)
        shape = high - low + 1
        size = int(np.prod(shape))
        with (folder / filename).open("rb") as stream:
            stream.seek(int(offset))
            descriptor = stream.readline().decode("ascii")
            assert descriptor.startswith("FAB ") and descriptor.endswith(f" {count}\n")
            assert "(8, (8 7 6 5 4 3 2 1))" in descriptor
            assert re.search(BOX, descriptor).groups() == bounds
            data = np.fromfile(stream, dtype="<f8", count=size * count)
        grid = data.reshape((*shape, count), order="F")[..., columns]
        axes = [(np.arange(a, b + 1) + .5) * width - 2 for a, b in zip(low, high)]
        expected = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
        np.testing.assert_allclose(grid[..., :3], expected, atol=1e-12, rtol=0)
        records.append(np.c_[grid.reshape((size, len(columns))), np.full(size, width)])
    return np.concatenate(records)


def read_external(case, step):
    (plot,) = (case / "PC" / "plots").glob(f"3d_var*_n{step:08d}_amrex")
    header = (plot / "Header").read_text().splitlines()
    assert header[0] == "HyperCLaw-V1.1"
    count = int(header[1])
    names = header[2:2 + count]
    columns = [names.index(key) for key in
               ("X", "Y", "Z", "Bx", "By", "Bz", "ppcS0", "ppcS1", "uxS0", "uxS1")]
    assert int(header[count + 2]) == 3
    assert abs(float(header[count + 3]) - step * .1) < 1e-12
    finest = int(header[count + 4])
    assert finest in (0, 1)
    levels = []
    for level in range(finest + 1):
        # The header identifies the Cartesian cell widths at each level.
        spacing = list(map(float, header[10 + count + level].split()))
        assert len(spacing) == 3 and np.allclose(spacing, spacing[0], atol=1e-14, rtol=0)
        width = min((.125, .25), key=lambda h: abs(h - spacing[0]))
        assert abs(width - spacing[0]) < 1e-12
        leaves = read_fabs(plot / f"Level_{level}", count, columns, width)
        radius = np.max(abs(leaves[:, :3]), axis=1)
        if finest and level == 0:
            leaves = leaves[radius >= 1]
        levels.append(leaves)
    return np.concatenate(levels)


def read_amps(case, step, ranks):
    paths = [case / f"cells-{step}-r{rank}.tsv" for rank in range(ranks)]
    assert set(paths) == set(case.glob(f"cells-{step}-r*.tsv"))
    a = np.concatenate([np.loadtxt(path, ndmin=2) for path in paths])
    assert a.shape[1] == 26
    bulk = np.divide(a[:, [4, 12]], a[:, [3, 11]], out=np.zeros((len(a), 2)),
                     where=a[:, [3, 11]] > 0)
    return np.c_[a[:, :3], a[:, 19:22] * B_TO_NT, a[:, [10, 18]], 3000. * bulk, a[:, 25]]


def geometry(data, mixed):
    assert np.isfinite(data).all()
    width = data[:, -1]
    r = np.max(abs(data[:, :3]), axis=1)
    expected = np.where((r >= 1) & mixed, .25, .125)
    np.testing.assert_array_equal(width, expected)
    assert len(data) == (7680 if mixed else 32768)
    assert np.sum(width**3) == 64
    # Snap only for geometry comparison, after the coordinate check.
    ticks = np.rint(16 * data[:, :3]).astype(int)
    np.testing.assert_allclose(data[:, :3], ticks / 16, atol=1e-12, rtol=0)
    assert len(np.unique(ticks, axis=0)) == len(data)
    return ticks[np.lexsort(ticks.T)]


def metrics(data):
    x = data[:, :3]
    width = data[:, -1]
    radius = np.max(abs(x), axis=1)
    primary = abs(x).argmax(axis=1)
    collar = (radius >= .75) & (radius < 1.)
    fluctuation = data[:, 3:6] - GUIDE_NT
    squared = np.sum(fluctuation**2, axis=1)
    regions = {
        "core": radius < .75,
        "inflow": collar & (primary == 0) & (x[:, 0] > 0),
        "exit": collar & (primary == 0) & (x[:, 0] < 0),
        "lateral": collar & (primary != 0),
        "outside": (radius >= 1.25) & (radius < 1.75),
    }
    result = {}
    for label, mask in regions.items():
        ppc = data[mask, 6:8]
        w = width[mask]**3
        result[label] = dict(
            rms_nT=float(np.sqrt(np.average(squared[mask], weights=w))),
            cells=int(np.count_nonzero(mask)),
            markers_per_cell=ppc.mean(axis=0).tolist(),
            volume_mean_ux_km_s=np.average(data[mask, 8:10], weights=w, axis=0).tolist())
    return result


def particle_census(campaign, name, step):
    """Read raw marker positions and weights for the refined external arms."""
    plot = campaign / (name + "-particles-v2") / "PC" / "plots"
    census = []
    for species in (0, 1):
        (path,) = plot.glob(f"3d_particleS{species}*_n{step:08d}_amrex")
        base = path / "particles"
        header = (base / "Header").read_text().splitlines()
        assert header[:10] == ["Version_Two_Dot_Zero_double", "3", "4", "velocity_x",
                               "velocity_y", "velocity_z", "weight", "1", "supid", "1"]
        levels = int(header[12]) + 1
        assert levels == 2
        blocks = list(map(int, header[13:13 + levels]))
        cursor = 13 + levels
        parts = []
        for level, entries in enumerate(blocks):
            by_box = [tuple(map(int, row.split())) for row in header[cursor:cursor + entries]]
            cursor += entries
            for file, count, offset in by_box:
                if not count:
                    continue
                with (base / f"Level_{level}" / f"DATA_{file:05d}").open("rb") as stream:
                    # Each record has three 32-bit integer components and
                    # seven doubles (coordinates, velocities and weight).
                    stream.seek(offset + 12 * count)
                    rows = np.fromfile(stream, dtype="<f8", count=7 * count).reshape(count, 7)
                assert np.all(np.isfinite(rows)) and np.all(rows[:, 6] > 0)
                fine = np.max(abs(rows[:, :3]), axis=1) < 1
                assert np.all(fine == (level == 1))
                parts.append(rows)
        data = np.concatenate(parts)
        assert cursor == len(header) and len(data) == int(header[10])
        centers = (np.floor((data[:, :3] + 2) / .125) + .5) * .125 - 2
        abs_x = abs(centers)
        q = abs_x.max(axis=1)
        fine = q < 1
        inflow = (q >= .75) & fine & (abs_x.argmax(axis=1) == 0) & (centers[:, 0] > 0)
        census.append(dict(total=len(data), coarse_markers_per_cell=int((~fine).sum()) / 3584,
                           fine_markers_per_cell=int(fine.sum()) / 4096,
                           inflow_markers_per_cell=int(inflow.sum()) / 452,
                           mean_coarse_to_fine_weight=float(data[~fine, 6].mean() / data[fine, 6].mean())))
    # Verify that the particle-output replay preserved the exported fields.
    actual = read_external(campaign / name, step)
    replay = read_external(campaign / (name + "-particles-v2"), step)
    sort = lambda a: a[np.lexsort(a[:, :3].T)]
    np.testing.assert_array_equal(sort(actual), sort(replay))
    if step == 0:
        coarse = 64 if name == "fleks-fine" else 8
        assert all(item["coarse_markers_per_cell"]==coarse and item["fine_markers_per_cell"]==8
                   for item in census)
        np.testing.assert_allclose([r["mean_coarse_to_fine_weight"] for r in census],
                                   1 if name == "fleks-fine" else 8, atol=1e-13, rtol=0)
    return census


def run_checks(case, method, steps=50):
    assert (case / "exit.status").read_text().strip() == "0", case
    log = (case / "run.log").read_text()
    if method == "assembled":
        (receipt,) = [s for s in log.splitlines() if s.startswith("ECSIM_NATIVE_CONSTRAINED_AMR_V1 ")]
        settings = dict(item.split("=", 1) for item in receipt.split()[1:])
        assert float(settings["theta"]) == .5
        assert float(settings["dt"]) == .1 * 3000000. / 3396000.
        assert settings["preconditioner"] == "none"
        assert settings["current"] == ("laboratory" if "-lab-" in case.name or
                                       case.name.endswith("-lab") else "bounded-relative")
        expected_leaves = 32**3 if "uniform" in case.name else 7680
        assert int(settings["leaves"]) == expected_leaves
        assert int(settings["rows"]) == (31**3*3 if expected_leaves == 32**3 else 19221)
        limits = ((30, 12) if case.name == "restart-control" else (60, 4))
        assert (int(settings["max_iter_per_call"]), int(settings["max_restarts"])) == limits
        rows = np.array([list(map(float, s.split()[1:]))
                         for s in log.splitlines() if s.startswith("WIND_NATIVE_AMR_SOLVE ")])
        assert rows.shape == (steps, 11) and np.array_equal(rows[:, 0], np.arange(1, steps + 1))
        assert np.isfinite(rows).all() and np.all(rows[:, 5] > 0)
        assert np.max(rows[:, 1]) <= 1e-10 and np.max(abs(rows[:, 3:5])) <= 2e-11
        assert np.all(rows[:, 7] >= rows[:, 2])
        shadow = settings["shadow"] == "1"
        if shadow:
            assert np.max(rows[:, 8]) <= 1e-12
            assert np.max(rows[:, 9]) <= 1e-10
        return dict(residual=float(max(rows[:, 1])), field_work=float(max(abs(rows[:, 3]))),
                    source_work=float(max(abs(rows[:, 4]))), iterations=rows[:, 2].astype(int).tolist(),
                    restarts=int(np.sum(rows[:, 6])), actions=int(np.sum(rows[:, 7])),
                    action_error=float(max(rows[:, 8])), reference_residual=float(max(rows[:, 9])),
                    midpoint_difference=float(max(rows[:, 10])), shadow=shadow, settings=settings)
    if method == "nodal":
        rows = np.array([list(map(float, s.split()[1:]))
                         for s in log.splitlines() if s.startswith("WIND_NODAL_SOLVE ")])
        assert rows.shape == (steps, 6) and np.array_equal(rows[:, 0], np.arange(1, steps + 1))
        assert np.max(rows[:, 1]) <= 1e-10
        assert np.max(np.abs(rows[:, 3:5])) <= 2e-11
        return dict(residual=float(max(rows[:, 1])), field_work=float(max(abs(rows[:, 3]))),
                    source_work=float(max(abs(rows[:, 4]))), iterations=rows[:, 2].astype(int).tolist())
    if method == "native":
        rows = np.array([list(map(float, s.split()[1:]))
                         for s in log.splitlines() if s.startswith("WIND_NATIVE_SOLVE ")])
        assert rows.shape == (steps, 3) and np.array_equal(rows[:, 0], np.arange(1, steps + 1))
        assert np.max(rows[:, 1]) <= 1e-10
        return dict(residual=float(max(rows[:, 1])), iterations=rows[:, 2].astype(int).tolist())
    rows = re.findall(r"After nMatVec, relative error = (\d+) (\S+)", log)
    assert len(rows) == 10 and max(float(r) for _, r in rows) <= 1e-10
    return dict(residual=max(float(r) for _, r in rows),
                iterations=[int(n) for n, _ in rows], monitored_solves=len(rows))


def receipts(case):
    return [line for line in (case / "run.log").read_text().splitlines()
            if line.startswith("WIND_TUPLES ")]


def inflow_weighted_speed(case, step, ranks, method):
    """Species speed along -x in the fine-side collar, in km/s.

    A cell contributes mass times velocity and mass. Taking the ratio
    after summation keeps empty cells from supplying a fictitious sample.
    """
    if method == "external":
        (plot,) = (case / "PC" / "plots").glob(f"3d_var*_n{step:08d}_amrex")
        header = (plot / "Header").read_text().splitlines()
        count = int(header[1])
        names = header[2:2 + count]
        level = int(header[count + 4])
        width = float(header[10 + count + level].split()[0])
        assert abs(width - .125) <= 1e-14
        keys = ("X", "Y", "Z", "rhoS0", "rhoS1", "uxS0", "uxS1")
        raw = read_fabs(plot / f"Level_{level}", count, [names.index(k) for k in keys], .125)
        represented = raw[:, 3:5] * width**3
        momentum = represented * raw[:, 5:7]
    else:
        raw = np.concatenate([np.loadtxt(case / f"cells-{step}-r{i}.tsv", ndmin=2)
                              for i in range(ranks)])
        represented = raw[:, [3, 11]]
        momentum = raw[:, [4, 12]] * 3000.
    xyz = raw[:, :3]
    radius = np.max(abs(xyz), axis=1)
    select = ((radius >= .75) & (radius < 1.) & (abs(xyz).argmax(axis=1) == 0) &
              (xyz[:, 0] > 0))
    assert np.count_nonzero(select) == 452 and np.all(represented[select].sum(axis=0) > 0)
    return (-momentum[select].sum(axis=0) / represented[select].sum(axis=0)).tolist()


def score_native_assembly(root, external_root):
    """Use the archived physical masks and the current solver receipts."""
    cases = [
        ("native-mixed-original", "assembled", True),
        ("native-mixed-fine", "assembled", True),
        ("nodal-mixed-original", "nodal", True),
        ("nodal-mixed-fine", "nodal", True),
        ("fleks-original", "external", True),
        ("fleks-fine", "external", True),
        ("native-uniform-fine", "assembled", False),
        ("nodal-uniform-fine", "nodal", False),
        ("fleks-uniform-fine", "external", False),
    ]
    results, coordinates, fields = {}, {}, {}
    for name, method, mixed in cases:
        case = external_root / name / "replay" if method == "external" else root / name
        check = run_checks(case, method)
        if method == "assembled":
            assert not check["shadow"]
        result = dict(checks=check, checkpoints={})
        for step in (0, 50):
            data = read_external(case, step) if method == "external" else read_amps(case, step, 4)
            coords = geometry(data, mixed)
            np.testing.assert_array_equal(coords, coordinates.setdefault(mixed, coords))
            canonical = data[np.lexsort(data[:, :3].T)]
            fields[name, step] = canonical
            result["checkpoints"][step] = dict(regions=metrics(canonical),
                inflow_bulk_speed_km_s=inflow_weighted_speed(case, step, 4, method))
        results[name] = result
        final = result["checkpoints"][50]
        print(f'{name:25} {final["regions"]["inflow"]["rms_nT"]:.6f} nT  '
              f'{final["inflow_bulk_speed_km_s"]} km/s  residual {check["residual"]:.3g}')

    for label in ("mixed-original", "mixed-fine", "uniform-fine"):
        a, b = f"native-{label}", f"nodal-{label}"
        assert len(receipts(root / a)) == 51 and receipts(root / a) == receipts(root / b)
        np.testing.assert_array_equal(fields[a, 0], fields[b, 0])
        delta = float(np.max(abs(fields[a, 50][:, 3:6] - fields[b, 50][:, 3:6])))
        results[a]["max_final_b_component_difference_nT"] = delta
        print(f"{label:25} identical AMPS tuple receipts, largest B difference {delta:.3g} nT")

    for name in ("cold-r1-original", "cold-r2-original", "cold-r4", "signed-plus", "signed-minus"):
        results[name] = run_checks(root / name, "assembled", 1)
        assert results[name]["shadow"]
    for name in ("paired-relative-original", "paired-relative-fine",
                 "paired-lab-original", "paired-lab-fine", "paired-uniform-lab"):
        results[name] = run_checks(root / name, "assembled")
        assert results[name]["shadow"]
        print(f'{name:25} 50 paired steps, action difference {results[name]["action_error"]:.3g}')
    results["restart-control"] = run_checks(root / "restart-control", "assembled", 2)
    assert results["restart-control"]["shadow"] and results["restart-control"]["restarts"] >= 2
    results["legacy-equal"] = run_checks(root / "legacy-equal", "native", 1)
    for name, reason in (("bad-deck", "ECSIM_NATIVE_AMR_INVALID_INPUT"),
                         ("legacy-mixed", "ECSIM_NATIVE_MIXED_LEVEL_UNSUPPORTED")):
        case = root / name
        log = (case / "run.log").read_text()
        assert int((case / "exit.status").read_text()) not in (0, 124)
        assert log.count(f"message={reason}") == 4 and not re.search(r"^WIND_.*SOLVE ", log, re.M)
        results[name] = dict(refused=reason, ranks=4, solves=0)
    (root / "comparison.json").write_text(json.dumps(results, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--native-assembly", action="store_true")
    parser.add_argument("--external-root", type=Path, help="directory containing separately built external runs")
    args = parser.parse_args()
    root = args.campaign
    if args.native_assembly:
        score_native_assembly(root, args.external_root or root)
        return
    cases = [
        ("nodal-mixed-original", "nodal", True, 4),
        ("nodal-mixed-fine", "nodal", True, 4),
        ("fleks-original", "external", True, 4),
        ("fleks-fine", "external", True, 4),
        ("nodal-lab-mixed-original-single", "nodal", True, 1),
        ("native-lab-mixed-original-single", "native", True, 1),
        ("nodal-uniform-fine", "nodal", False, 4),
        ("native-uniform-fine", "native", False, 4),
        ("fleks-uniform-fine", "external", False, 4),
    ]
    refs, results = {}, {}
    paired = [receipts(root / name) for name in
              ("nodal-mixed-fine", "nodal-uniform-fine", "native-uniform-fine")]
    assert len(paired[0]) == 51 and paired[0] == paired[1] == paired[2]
    print("51 launch and accepted inlet receipts agree among three AMPS fine-weight arms")
    replay = root / "nodal-mixed-fine-final"
    replay_checks = run_checks(replay, "nodal")
    assert receipts(replay) == paired[0]
    initial, baseline = (read_amps(root / "nodal-mixed-fine", step, 4) for step in (0, 50))
    np.testing.assert_array_equal(read_amps(replay, 0, 4), initial)
    final = read_amps(replay, 50, 4)
    np.testing.assert_array_equal(geometry(final, True), geometry(baseline, True))
    replay_error = float(np.max(abs(final[:, 3:6] - baseline[:, 3:6])))
    print(f"Final binary replay passed linked gates. Largest change in B is {replay_error:.3g} nT.")
    lab_pair = [receipts(root / (method + "-lab-mixed-original-single"))
                for method in ("nodal", "native")]
    assert len(lab_pair[0]) == 51 and lab_pair[0] == lab_pair[1]
    print("51 launch and accepted inlet receipts agree in the one-rank laboratory pair")
    for name in ("nodal-cold-v2", "nodal-charge-plus-v2", "nodal-charge-minus-v2",
                 "nodal-lab-mixed-cold-single"):
        run_checks(root / name, "nodal", 1)
    for name in ("native-uniform-cold", "native-lab-mixed-cold-single"):
        run_checks(root / name, "native", 1)

    for name, method, mixed, ranks in cases:
        case = root / name
        checkpoints = {}
        for step in (0, 50):
            data = read_external(case, step) if method == "external" else read_amps(case, step, ranks)
            coords = geometry(data, mixed)
            if mixed not in refs:
                refs[mixed] = coords
            else:
                np.testing.assert_array_equal(coords, refs[mixed])
            if step == 0:
                np.testing.assert_allclose(data[:, 3:6],
                        np.broadcast_to(GUIDE_NT, data[:, 3:6].shape), atol=1e-12, rtol=0)
            checkpoints[step] = metrics(data)
        results[name] = dict(mixed=mixed, ranks=ranks, checks=run_checks(case, method),
                             start=checkpoints[0], final=checkpoints[50])
    results["nodal-mixed-fine"]["final_binary_replay"] = dict(
        max_magnetic_component_difference_nT=replay_error, checks=replay_checks)
    refusal = root / "native-mixed-refusal"
    assert (refusal / "exit.status").read_text().strip() != "0"
    assert "ECSIM_BOUNDED_CORNER_OWNERS_UNSUPPORTED_CONFIGURATION" in (refusal / "run.log").read_text()
    print("Native bounded-relative refined arm refused by the production bounded-corner guard.")
    lab = root / "native-lab-mixed-cold"
    assert (lab / "exit.status").read_text().strip() != "0"
    lab_log = (lab / "run.log").read_text()
    assert "MPI_ERR_TRUNCATE" in lab_log and "WIND_NATIVE_SOLVE" not in lab_log
    print("Native laboratory refined arm aborted in MPI before solving on four ranks.")
    for name in ("fleks-original", "fleks-fine"):
        assert (root / f"{name}-particles-v2" / "exit.status").read_text().strip() == "0"
        census = {step: particle_census(root, name, step) for step in (0, 50)}
        results[name]["raw_particles"] = census
        for step, species in census.items():
            print(f'{name} raw t={step/10:g}s: ' + ", ".join(
                f'coarse/fine/inflow markers per cell {r["coarse_markers_per_cell"]:.3f}/'
                f'{r["fine_markers_per_cell"]:.3f}/{r["inflow_markers_per_cell"]:.3f}'
                for r in species))
    print("Case                               inflow RMS, nT  core RMS, nT  inflow ion ppc  maximum reported residual")
    for name, row in results.items():
        inflow, core = row["final"]["inflow"], row["final"]["core"]
        # The mixed external grid plot projects counts near an interface.
        # Use actual marker positions there. The uniform plot has one level.
        ppc = (row["raw_particles"][50][1]["inflow_markers_per_cell"]
               if "raw_particles" in row else inflow["markers_per_cell"][1])
        print(f'{name:34} {inflow["rms_nT"]:14.5f} {core["rms_nT"]:13.5f}'
              f' {ppc:14.3f} {row["checks"]["residual"]:25.3g}')
    (root / "comparison.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
