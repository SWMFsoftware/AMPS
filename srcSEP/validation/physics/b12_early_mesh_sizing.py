"""Reproduce B12 proposal sizing in J and J/s on two stationary shell meshes."""

import hashlib
import json
from pathlib import Path
import platform

import numpy
import scipy

import b11_legacy_benchmark_reference as legacy
from b12_paired_reference import histories


HERE = Path(__file__).resolve().parent


def sizing():
    shell, plasma = legacy.read_contract()
    contract = json.loads((HERE / "b12_paired_model_fixture.json").read_text())
    cfg = contract["reference"]
    quadrature = json.loads((HERE / "b12_paired_sizing_receipt.json").read_text())
    # The anchor is a fractional magnetic-energy rate at the sizing density.
    # Scale the linear onset to one proton/m³ and the declared magnetic seed.
    continuum = (quadrature["candidate_onset"]["legacy_resolved"]["mean_fractional_energy_rate_per_s"]
                 * shell["initial_magnetic_j"] / quadrature["density_per_m3"])
    options = dict(wave_bins=128, pitch_grid=128, spectral_order=32,
                   host_step=25, method="BDF", rtol=1e-9)
    levels = [(16, .025), (16, .0125), (32, .025), (32, .0125), (64, .00625)]
    cuts = [50, 100]
    onset, early = [], []
    for sign in (1, -1):
        epsilon = sign * shell["anisotropy"]
        # The common-mesh history advances continuously and includes the cut
        # points from both wave grids. The native-matched B reference freezes
        # waves within each 25 s batch and uses 16 midpoint speed panels.
        common = {}
        for storage in ("polarized", "integrated", "resolved"):
            common[storage] = histories(plasma, shell, cfg, epsilon, cfg["pitch_subdivisions"][-1],
                                        storage, contract["candidate_bins"], cuts_s=cuts)
        for storage in ("integrated", "resolved"):
            settings = dict(options, resolved=storage == "resolved", epsilon=epsilon)
            for speed_nodes, width in levels:
                result = legacy.solve(plasma, shell, **settings, frozen=True, density=1, duration=0,
                                      speed_nodes=speed_nodes, pitch_width=width)
                power = result["initial_power_j_per_s"]
                onset.append(dict(storage=storage, epsilon=epsilon, speed_midpoints=speed_nodes,
                                  maximum_pitch_width=width, mesh_sha256=result["pitch_mesh_sha256"],
                                  power_J_per_s=power, continuum_J_per_s=sign * continuum,
                                  relative_bias_percent=100 * (power / (sign * continuum) - 1)))
            settings.update(density=cfg["density_per_m3"], speed_nodes=16, pitch_width=.025)
            live = legacy.solve(plasma, shell, **settings, frozen=False, duration=cuts[-1])
            for i, cut in enumerate(cuts):
                # Evaluate at exact committed times. Held waves eliminate the
                # within-step feedback difference in the frozen-arm comparison.
                frozen = legacy.solve(plasma, shell, **settings, frozen=True, duration=cut)
                live_B = live["work_j"][live["time_s"].index(cut)]
                frozen_B = frozen["work_j"][-1]
                common_B = common[storage]["live_work_j"][i]
                common_A = common["polarized"]["live_work_j"][i]
                common_frozen = common[storage]["frozen_work_j"][i]
                early.append(dict(storage=storage, epsilon=epsilon, cut_s=cut,
                                  common_live_A_J=common_A, common_live_B_J=common_B,
                                  matched_live_B_J=live_B, common_frozen_B_J=common_frozen,
                                  matched_frozen_B_J=frozen_B,
                                  A_minus_B_common_percent=100*(common_A-common_B)/abs(common_B),
                                  B_matched_minus_common_live_percent=100*(live_B-common_B)/abs(common_B),
                                  B_matched_minus_common_frozen_percent=100*(frozen_B-common_frozen)/abs(common_frozen)))
    sources = (Path(__file__).name, "b11_legacy_benchmark_reference.py", "b12_paired_reference.py",
               "b11_legacy_benchmark_fixture.json", "b6_legacy_fixture.json", "b6_legacy_slab_fixture.json",
               "b12_paired_model_fixture.json", "b12_paired_sizing_receipt.json")
    return dict(schema=1, scope="independent reference sizing for review",
                sha256={name: hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in sources},
                libraries=dict(python=platform.python_version(), numpy=numpy.__version__, scipy=scipy.__version__),
                frame="plasma-rest host time", matched_host_step_s=options["host_step"],
                onset_density_per_m3=1, history_density_per_m3=cfg["density_per_m3"],
                onset=onset, early_histories=early)


if __name__ == "__main__":
    print(json.dumps(sizing(), indent=2, allow_nan=False))
