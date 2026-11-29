#!/usr/bin/env python3
"""Build the configured core-test application and run native PIC cases.

This is an extended, exclusive test because AMPS' established native build
workflow selects one repository-wide application.  It obeys the mandatory
preflight: confirm the repository, reject detected concurrent builds/runs,
remove only ``build``, select the application through Config.pl, and compile
with ``MAKEFLAGS=-j16``.
"""

from __future__ import annotations

import fcntl
import hashlib
import json
import os
import re
import shutil
import sys
from pathlib import Path
from typing import Any, Dict, List, Mapping, Tuple


TEST_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(TEST_ROOT))

from lib.runner_support import (  # noqa: E402
    RunnerError, case, command, error_result, load_context, main_guard,
    run_command, write_result)


PBUFFER_BASE_CASES = [
    "PIC-PBUFFER-INIT-001", "PIC-PBUFFER-STATE-001",
    "PIC-PBUFFER-LIST-001", "PIC-PBUFFER-SIGNATURE-001",
]

# Keep exact IDs as literals.  Besides making profile ownership obvious in a
# code review, this lets the independent traceability validator prove that
# every manifest case is declared by a configured registry source without
# executing Python string construction.
PACKED_FIXED_LAYOUT_CASES = [
    "PIC-PBUFFER-LAYOUT-PACKED-FIXED-OFFSETS-001",
    "PIC-PBUFFER-LAYOUT-PACKED-FIXED-CLONE-001",
    "PIC-PBUFFER-LAYOUT-PACKED-FIXED-REUSE-001",
    "PIC-PBUFFER-LAYOUT-PACKED-FIXED-LIST-001",
    "PIC-PBUFFER-LAYOUT-PACKED-FIXED-CAPACITY-001",
    "PIC-PBUFFER-LAYOUT-PACKED-FIXED-INVALID-001",
    "PIC-PBUFFER-LAYOUT-PACKED-FIXED-EXHAUSTION-001",
]
PACKED_INDIVIDUAL_LAYOUT_CASES = [
    "PIC-PBUFFER-LAYOUT-PACKED-INDIVIDUAL-OFFSETS-001",
    "PIC-PBUFFER-LAYOUT-PACKED-INDIVIDUAL-CLONE-001",
    "PIC-PBUFFER-LAYOUT-PACKED-INDIVIDUAL-REUSE-001",
    "PIC-PBUFFER-LAYOUT-PACKED-INDIVIDUAL-LIST-001",
    "PIC-PBUFFER-LAYOUT-PACKED-INDIVIDUAL-CAPACITY-001",
    "PIC-PBUFFER-LAYOUT-PACKED-INDIVIDUAL-INVALID-001",
    "PIC-PBUFFER-LAYOUT-PACKED-INDIVIDUAL-EXHAUSTION-001",
]
ALIGNED_FIXED_LAYOUT_CASES = [
    "PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-OFFSETS-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-CLONE-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-REUSE-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-LIST-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-CAPACITY-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-INVALID-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-EXHAUSTION-001",
]
ALIGNED_INDIVIDUAL_LAYOUT_CASES = [
    "PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-OFFSETS-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-CLONE-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-REUSE-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-LIST-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-CAPACITY-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-INVALID-001",
    "PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-EXHAUSTION-001",
]
PBUFFER_CASES = PBUFFER_BASE_CASES + PACKED_FIXED_LAYOUT_CASES

PHYSICS_CASES = [
    "PHYS-PHOTOCHEM-RATES-001",
    "PHYS-PHOTOCHEM-DECAY-001",
    "PHYS-PHOTOCHEM-KINEMATICS-001",
    "PHYS-PHOTOCHEM-BRANCHING-001",
    "PHYS-COLLISION-CONSERVATION-001",
    "PHYS-COLLISION-ISOTROPY-001",
    "PHYS-DISTRIBUTION-MAXWELLIAN-001",
    "PHYS-IDF-STORAGE-001",
    "PHYS-IDF-ROTATION-001",
    "PHYS-IDF-VIBRATION-001",
    "PHYS-IDF-PARTITION-001",
    "PHYS-IDF-RT-001",
    "PHYS-IDF-RT-RATE-001",
    "PHYS-MOVER-SIMPLE-001",
    "PHYS-MOVER-BORIS-001",
    "PHYS-MOVER-SURFACE-001",
    "PHYS-3D-COLLISION-RELAXATION-001",
    "PHYS-3D-COLLISION-RATE-001",
    "PHYS-3D-PHOTODECAY-001",
    "T4-MOVER-ELECTRIC-CONVERGENCE-001",
    "T4-MOVER-MAGNETIC-CONVERGENCE-001",
    "T4-MOVER-EXB-DRIFT-001",
    "T4-MOVER-RELATIVISTIC-BORIS-001",
    "T4-GYRO-DRIFTS-001",
    "T4-GYRO-VALIDITY-001",
    "T4-BOUNDARY-ABSORB-OUTER-001",
    "T4-BOUNDARY-TANGENT-001",
    "T4-BOUNDARY-START-INSIDE-001",
    "T4-BOUNDARY-BORIS-CHORD-001",
    "T4-BOUNDARY-MOVING-PLANE-001",
    "T4-BOUNDARY-MOVING-SPHERE-001",
    "T4-INJECTION-MAXWELLIAN-FLUX-001",
    "T4-INJECTION-POISSON-001",
    "T4-INJECTION-VOLUME-POSITION-001",
    "T4-INJECTION-FACE-POSITION-001",
    "T4-INJECTION-SPHERE-VOLUME-001",
    "T4-SAMPLING-MOMENTS-001",
    "T4-SAMPLING-WEIGHT-RESCALING-001",
    "T4-SAMPLING-BUFFER-LIFECYCLE-001",
]

# T4/T5 cases are grouped here by physical contract, not merely by source
# file. Alias selection executes one requested group from the baseline native
# profile, while the canonical owner executes their union exactly once.
# Compile-time variants below use separate applications/decks and therefore
# cannot share an executable even when they select only one case.
PERIODIC_CASES = [
    "T4-BOUNDARY-PERIODIC-001",
]

T5_COLLISION_ALGORITHM_CASES = [
    "T5-COLLISION-NTC-001",
    "T5-COLLISION-NTC-SIMPLIFIED-001",
    "T5-COLLISION-MF-001",
    "T5-COLLISION-MF-SIMPLIFIED-001",
    "T5-COLLISION-MF-YINSI-001",
    "T5-COLLISION-EDGE-CELLS-001",
    "T5-COLLISION-ZERO-NTC-001",
    "T5-COLLISION-ZERO-NTC-SIMPLIFIED-001",
    "T5-COLLISION-ZERO-MF-001",
    "T5-COLLISION-ZERO-MF-SIMPLIFIED-001",
    "T5-COLLISION-ZERO-MF-YINSI-001",
    "T5-COLLISION-LIMITING-NTC-001",
    "T5-COLLISION-LIMITING-NTC-SIMPLIFIED-001",
    "T5-COLLISION-LIMITING-MF-001",
    "T5-COLLISION-LIMITING-MF-SIMPLIFIED-001",
    "T5-COLLISION-LIMITING-MF-YINSI-001",
    "T5-COLLISION-ASYMMETRIC-NTC-001",
    "T5-COLLISION-ASYMMETRIC-MF-001",
    "T5-COLLISION-ASYMMETRIC-MF-YINSI-001",
    "T5-COLLISION-WEIGHT-CAPABILITY-001",
]

T5_INDIVIDUAL_WEIGHT_COLLISION_CASES = [
    "T5-COLLISION-INDIVIDUAL-WEIGHT-NTC-001",
    "T5-COLLISION-INDIVIDUAL-WEIGHT-MF-001",
]

T5_IDF_BASE_CASES = [
    "PHYS-IDF-STORAGE-001",
    "PHYS-IDF-ROTATION-001",
    "PHYS-IDF-VIBRATION-001",
    "PHYS-IDF-PARTITION-001",
    "PHYS-IDF-RT-001",
    "PHYS-IDF-RT-RATE-001",
]

T5_IDF_NEW_CASES = [
    "T5-IDF-ROTZ-CONTRACT-001",
    "T5-IDF-CAPABILITY-001",
    "T5-IDF-RT-HOT-COLD-001",
    "T5-IDF-UPDATE-FLAGS-001",
    "T5-IDF-MODE-FAMILIES-001",
]
T5_IDF_CASES = T5_IDF_BASE_CASES + T5_IDF_NEW_CASES

# T6 photochemistry extends the baseline Huebner/PIC profile.  The first five
# cases exercise common kernels and scheduler domains; the sixth drives the
# production whole-mesh traversal with AMPS' no-daughter callback.  A separate
# individual-weight executable replaces only that callback and owns the
# mutually exclusive daughter-insertion case below.
T6_PHOTOCHEM_BASE_CASES = [
    "T6-PHOTOCHEM-RATE-DOMAIN-001",
    "T6-PHOTOCHEM-SCHEDULER-DOMAIN-001",
    "T6-PHOTOCHEM-BRANCH-DISTANCE-001",
    "T6-PHOTOCHEM-GIVEN-PRODUCT-001",
    "T6-PHOTOCHEM-THREE-BODY-ANGULAR-001",
    "T6-PHOTOCHEM-DRIVER-NO-DAUGHTER-001",
]
T6_PHOTOCHEM_DAUGHTER_CASES = [
    "T6-PHOTOCHEM-DRIVER-DAUGHTER-001",
]

# Charge exchange and electron impact require optional production archives and
# the complete Burger daughter-species map, so they are isolated in one clean
# generated profile rather than changing the baseline particle layout.
T6_CHARGE_EXCHANGE_CASES = [
    "T6-CHARGE-EXCHANGE-LINDSAY-001",
    "T6-CHARGE-EXCHANGE-MAHER-001",
    "T6-CHARGE-EXCHANGE-SELECTOR-001",
]
T6_ELECTRON_IMPACT_CASES = [
    "T6-ELECTRON-IMPACT-RATES-001",
    "T6-ELECTRON-IMPACT-YIELDS-001",
    "T6-ELECTRON-IMPACT-PRODUCTS-001",
    "T6-ELECTRON-IMPACT-CONDITIONED-001",
]
T6_REACTION_CASES = T6_CHARGE_EXCHANGE_CASES + T6_ELECTRON_IMPACT_CASES

T9_NATIVE_RESTART_CASES = [
    "PIC-RESTART-NATIVE-ROUNDTRIP-001",
]

# The canonical baseline owner must include every case compiled into its
# executable. Keeping the expansion explicit makes manifest/runner drift a
# schema error instead of silently omitting a newly registered test.
PHYSICS_CASES += (T5_COLLISION_ALGORITHM_CASES + T5_IDF_NEW_CASES +
                  T6_PHOTOCHEM_BASE_CASES)

SPECIES_CASES = [
    "PIC-SPECIES-CONSTANTS-001",
    "PIC-SPECIES-GENERATED-MAPPING-001",
    "PIC-SPECIES-GENERATED-TABLES-001",
    "PIC-SPECIES-LOOKUP-DIAGNOSTICS-001",
]

UNIT_CASES = [
    "PIC-UNITS-GLOBAL-INIT-001",
    "PIC-UNITS-CONVERSION-TABLE-001",
]

WEIGHT_TIME_CASES = [
    "PIC-WEIGHT-MODE-ROUNDTRIP-001",
    "PIC-TIMESTEP-MODE-ROUNDTRIP-001",
    "PIC-WEIGHT-TIMESTEP-SPECIES-COPY-001",
    "PIC-WEIGHT-TIMESTEP-INVALID-VALUE-001",
    "PIC-WEIGHT-TIMESTEP-INVALID-SPECIES-001",
]

LOCAL_WEIGHT_TIME_CASES = [
    "PIC-WEIGHT-LOCAL-ROUNDTRIP-001",
    "PIC-TIMESTEP-LOCAL-ROUNDTRIP-001",
    "PIC-WEIGHT-TIMESTEP-LOCAL-RESCALE-001",
    "PIC-WEIGHT-TIMESTEP-LOCAL-INVALID-VALUE-001",
    "PIC-WEIGHT-TIMESTEP-LOCAL-INVALID-SPECIES-001",
]

SINGLE_GLOBAL_WEIGHT_TIME_CASES = [
    "PIC-WEIGHT-SINGLE-GLOBAL-ROUNDTRIP-001",
    "PIC-TIMESTEP-SINGLE-GLOBAL-ROUNDTRIP-001",
    "PIC-WEIGHT-TIMESTEP-SINGLE-GLOBAL-INVALID-VALUE-001",
    "PIC-WEIGHT-TIMESTEP-SINGLE-GLOBAL-INVALID-SPECIES-001",
]

SPLIT_MERGE_CASES = [
    "PIC-SPLIT-MERGE-EQUAL-WEIGHT-001",
    "PIC-SPLIT-MERGE-VARIABLE-WEIGHT-001",
    "PIC-SPLIT-MERGE-BOUNDARY-001",
    "PIC-SPLIT-EXTENDED-STATE-001",
    "PIC-MERGE-EXTENDED-STATE-001",
    "PIC-WEIGHT-INDIVIDUAL-INVALID-001",
]

ALIGNED_SPLIT_MERGE_CASES = [
    "PIC-SPLIT-MERGE-ALIGNED-EQUAL-WEIGHT-001",
    "PIC-SPLIT-MERGE-ALIGNED-VARIABLE-WEIGHT-001",
    "PIC-SPLIT-MERGE-ALIGNED-BOUNDARY-001",
    "PIC-SPLIT-ALIGNED-EXTENDED-STATE-001",
    "PIC-MERGE-ALIGNED-EXTENDED-STATE-001",
    "PIC-WEIGHT-ALIGNED-INDIVIDUAL-INVALID-001",
]

ADAPTER_CASES = [
    "CONFIG-GENERATOR-001", "CONFIG-INVALID-DECK-001",
    "CONFIG-DUPLICATE-SPECIES-001",
]
NATIVE_CASES = (PBUFFER_CASES + PHYSICS_CASES + SPECIES_CASES + UNIT_CASES +
                WEIGHT_TIME_CASES + T9_NATIVE_RESTART_CASES)

# The manifest aliases the historical family IDs to the combined suite, but
# accepting direct legacy contexts keeps this adapter backward-compatible.
SUITES: Dict[str, Dict[str, Any]] = {
    "CORE-PIC-NATIVE-001": {
        "artifact": "native-core-output.txt",
        "cases": ADAPTER_CASES + NATIVE_CASES,
        "application": "test/core-unit-tests",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_OFF_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
            "_PIC_PHOTOLYTIC_REACTIONS_MODE_":
                "_PIC_PHOTOLYTIC_REACTIONS_MODE_ON_",
            "_PIC__PARTICLE_COLLISION_MODEL__MODE_": "_PIC_MODE_ON_",
            "_PIC__PARTICLE_COLLISION_MODEL_":
                "_PIC__PARTICLE_COLLISION_MODEL__NTC_",
            "_PIC_INTERNAL_DEGREES_OF_FREEDOM_MODEL_":
                "_PIC_INTERNAL_DEGREES_OF_FREEDOM_MODEL__LB_",
            "_PIC_SAMPLE__VELOCITY_TENSOR_MODE_": "_PIC_MODE_ON_",
        },
    },
    "CORE-PIC-PARTICLE-BUFFER-001": {
        "artifact": "native-particle-buffer-output.txt",
        "cases": PBUFFER_BASE_CASES,
    },
    "CORE-PIC-PBUFFER-LAYOUT-001": {
        "artifact": "native-particle-layout-packed-fixed-output.txt",
        "cases": PACKED_FIXED_LAYOUT_CASES,
    },
    "CORE-PIC-PHYSICS-001": {
        "artifact": "native-physics-output.txt",
        "cases": PHYSICS_CASES,
    },
    "CORE-PIC-RESTART-NATIVE-001": {
        "artifact": "native-particle-restart-output.txt",
        "cases": T9_NATIVE_RESTART_CASES,
    },
    "CORE-PIC-MOVER-CHARGED-001": {
        "artifact": "native-t4-charged-mover-output.txt",
        "cases": [
            "T4-MOVER-ELECTRIC-CONVERGENCE-001",
            "T4-MOVER-MAGNETIC-CONVERGENCE-001",
            "T4-MOVER-EXB-DRIFT-001",
        ],
    },
    "CORE-PIC-MOVER-RELATIVISTIC-001": {
        "artifact": "native-t4-relativistic-mover-output.txt",
        "cases": ["T4-MOVER-RELATIVISTIC-BORIS-001"],
    },
    "CORE-PIC-GYRO-001": {
        "artifact": "native-t4-gyro-output.txt",
        "cases": ["T4-GYRO-DRIFTS-001", "T4-GYRO-VALIDITY-001"],
    },
    "CORE-PIC-BOUNDARY-001": {
        "artifact": "native-t4-boundary-output.txt",
        "cases": [
            "PHYS-MOVER-SURFACE-001",
            "T4-BOUNDARY-ABSORB-OUTER-001",
            "T4-BOUNDARY-TANGENT-001",
            "T4-BOUNDARY-START-INSIDE-001",
            "T4-BOUNDARY-BORIS-CHORD-001",
            "T4-BOUNDARY-MOVING-PLANE-001",
            "T4-BOUNDARY-MOVING-SPHERE-001",
        ],
    },
    "CORE-PIC-INJECTION-001": {
        "artifact": "native-t4-injection-output.txt",
        "cases": [
            "T4-INJECTION-MAXWELLIAN-FLUX-001",
            "T4-INJECTION-POISSON-001",
            "T4-INJECTION-VOLUME-POSITION-001",
            "T4-INJECTION-FACE-POSITION-001",
            "T4-INJECTION-SPHERE-VOLUME-001",
        ],
    },
    "CORE-PIC-SAMPLING-001": {
        "artifact": "native-t4-sampling-output.txt",
        "cases": [
            "T4-SAMPLING-MOMENTS-001",
            "T4-SAMPLING-WEIGHT-RESCALING-001",
            "T4-SAMPLING-BUFFER-LIFECYCLE-001",
        ],
    },
    "CORE-PIC-PERIODIC-001": {
        "artifact": "native-t4-periodic-output.txt",
        "cases": PERIODIC_CASES,
        "application": "test/core-unit-tests-periodic",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-periodic.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_OFF_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
            "_PIC_BC__PERIODIC_MODE_": "_PIC_BC__PERIODIC_MODE_ON_",
            "_PIC_PHOTOLYTIC_REACTIONS_MODE_":
                "_PIC_PHOTOLYTIC_REACTIONS_MODE_ON_",
            "_PIC__PARTICLE_COLLISION_MODEL__MODE_": "_PIC_MODE_ON_",
            "_PIC__PARTICLE_COLLISION_MODEL_":
                "_PIC__PARTICLE_COLLISION_MODEL__NTC_",
            "_PIC_INTERNAL_DEGREES_OF_FREEDOM_MODEL_":
                "_PIC_INTERNAL_DEGREES_OF_FREEDOM_MODEL__LB_",
            "_PIC_SAMPLE__VELOCITY_TENSOR_MODE_": "_PIC_MODE_ON_",
        },
    },
    "CORE-PIC-COLLISION-ALGORITHMS-001": {
        "artifact": "native-t5-collision-algorithms-output.txt",
        "cases": T5_COLLISION_ALGORITHM_CASES,
    },
    "CORE-PIC-IDF-001": {
        "artifact": "native-t5-idf-output.txt",
        "cases": T5_IDF_CASES,
    },
    "CORE-PHOTOCHEM-EXECUTION-001": {
        "artifact": "native-t6-photochemistry-output.txt",
        "cases": T6_PHOTOCHEM_BASE_CASES,
    },
    "CORE-PHOTOCHEM-DAUGHTER-001": {
        "artifact": "native-t6-photochemistry-daughter-output.txt",
        "cases": T6_PHOTOCHEM_DAUGHTER_CASES,
        "application": "test/core-unit-tests-photochem-daughter",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-photochem-daughter.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_ON_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
            "_PIC_PHOTOLYTIC_REACTIONS_MODE_":
                "_PIC_PHOTOLYTIC_REACTIONS_MODE_ON_",
            "_AMPS_CORE_TEST_T6_DAUGHTER_PROCESSOR_MODE_":
                "_AMPS_CORE_TEST_T6_DAUGHTER_PROCESSOR_MODE__ON_",
        },
    },
    "CORE-T6-REACTIONS-NATIVE-001": {
        "artifact": "native-t6-reactions-output.txt",
        "cases": T6_REACTION_CASES,
        "application": "test/core-unit-tests-reactions",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-reactions.input",
        "expected_species": [
            "H2O_PLUS", "OH_PLUS", "O_PLUS", "O2_PLUS", "H2_PLUS",
        ],
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_OFF_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
            "_PIC_PHOTOLYTIC_REACTIONS_MODE_":
                "_PIC_PHOTOLYTIC_REACTIONS_MODE_ON_",
            "_AMPS_CORE_TEST_T6_REACTIONS_": "1",
        },
    },
    "CORE-CHARGE-EXCHANGE-001": {
        "artifact": "native-t6-charge-exchange-output.txt",
        "cases": T6_CHARGE_EXCHANGE_CASES,
        "application": "test/core-unit-tests-reactions",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-reactions.input",
        "expected_species": [
            "H2O_PLUS", "OH_PLUS", "O_PLUS", "O2_PLUS", "H2_PLUS",
        ],
        "expected_modes": {
            "_AMPS_CORE_TEST_T6_REACTIONS_": "1",
        },
    },
    "CORE-ELECTRON-IMPACT-001": {
        "artifact": "native-t6-electron-impact-output.txt",
        "cases": T6_ELECTRON_IMPACT_CASES,
        "application": "test/core-unit-tests-reactions",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-reactions.input",
        "expected_species": [
            "H2O_PLUS", "OH_PLUS", "O_PLUS", "O2_PLUS", "H2_PLUS",
        ],
        "expected_modes": {
            "_AMPS_CORE_TEST_T6_REACTIONS_": "1",
        },
    },
    "CORE-PIC-COLLISION-VHS-001": {
        "artifact": "native-t5-vhs-output.txt",
        "cases": ["T5-COLLISION-VHS-001"],
        "application": "test/core-unit-tests-vhs",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-vhs.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_OFF_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
        },
    },
    "CORE-PIC-COLLISION-VSS-001": {
        "artifact": "native-t5-vss-output.txt",
        "cases": ["T5-COLLISION-VSS-001"],
        "application": "test/core-unit-tests-vss",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-vss.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_OFF_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
        },
    },
    "CORE-PIC-IDF-ROTZ-Z2-001": {
        "artifact": "native-t5-idf-rotz2-output.txt",
        "cases": ["T5-IDF-ROTZ-Z2-001"],
        "application": "test/core-unit-tests-rotz2",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-rotz2.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_OFF_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
        },
    },
    "CORE-PIC-IDF-ROTZ-Z10-001": {
        "artifact": "native-t5-idf-rotz10-output.txt",
        "cases": ["T5-IDF-ROTZ-Z10-001"],
        "application": "test/core-unit-tests-rotz10",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-rotz10.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_OFF_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
        },
    },
    "CORE-SPECIES-001": {
        "artifact": "native-species-output.txt",
        "cases": ["CONFIG-DUPLICATE-SPECIES-001"] + SPECIES_CASES,
    },
    "CORE-PIC-WEIGHT-TIME-001": {
        "artifact": "native-weight-time-output.txt",
        "cases": WEIGHT_TIME_CASES,
    },
    "CORE-PIC-WEIGHT-TIME-LOCAL-001": {
        "artifact": "native-weight-time-local-output.txt",
        "cases": LOCAL_WEIGHT_TIME_CASES,
        "application": "test/core-unit-tests-local",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-local.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_LOCAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_OFF_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
        },
    },
    "CORE-PIC-WEIGHT-TIME-SINGLE-GLOBAL-001": {
        "artifact": "native-weight-time-single-global-output.txt",
        "cases": SINGLE_GLOBAL_WEIGHT_TIME_CASES,
        "application": "test/core-unit-tests-single-global",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-single-global.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_": "_SINGLE_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SINGLE_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_OFF_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
        },
    },
    "CORE-PIC-SPLIT-MERGE-001": {
        "artifact": "native-split-merge-packed-individual-output.txt",
        "cases": (PACKED_INDIVIDUAL_LAYOUT_CASES + SPLIT_MERGE_CASES +
                  T5_INDIVIDUAL_WEIGHT_COLLISION_CASES),
        "application": "test/core-unit-tests-individual-weight",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-individual-weight.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_ON_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
            "_PIC_PHOTOLYTIC_REACTIONS_MODE_":
                "_PIC_PHOTOLYTIC_REACTIONS_MODE_ON_",
            "_PIC__PARTICLE_COLLISION_MODEL__MODE_": "_PIC_MODE_ON_",
            "_PIC__PARTICLE_COLLISION_MODEL_":
                "_PIC__PARTICLE_COLLISION_MODEL__NTC_",
            "_PIC_INTERNAL_DEGREES_OF_FREEDOM_MODEL_":
                "_PIC_INTERNAL_DEGREES_OF_FREEDOM_MODEL__LB_",
        },
    },
    "CORE-PIC-COLLISION-INDIVIDUAL-WEIGHT-001": {
        "artifact": "native-t5-collision-individual-weight-output.txt",
        "cases": T5_INDIVIDUAL_WEIGHT_COLLISION_CASES,
        "application": "test/core-unit-tests-individual-weight",
        "configure_options": ["-state-vector=packed", "-align=off"],
        "input_deck": "input/test/core-unit-tests-individual-weight.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_ON_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_PACKED_",
            "_ALIGN_STATE_VECTORS_BASE_": "1",
            "_PIC__PARTICLE_COLLISION_MODEL__MODE_": "_PIC_MODE_ON_",
            "_PIC_INTERNAL_DEGREES_OF_FREEDOM_MODEL_":
                "_PIC_INTERNAL_DEGREES_OF_FREEDOM_MODEL__LB_",
        },
    },
    "CORE-PIC-PBUFFER-LAYOUT-ALIGNED-FIXED-001": {
        "artifact": "native-particle-layout-aligned-fixed-output.txt",
        "cases": ALIGNED_FIXED_LAYOUT_CASES,
        "application": "test/core-unit-tests",
        "configure_options": ["-state-vector=aligned", "-align-base=16"],
        "input_deck": "input/test/core-unit-tests.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_OFF_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_ALIGNED_",
            "_ALIGN_STATE_VECTORS_BASE_": "16",
        },
    },
    "CORE-PIC-PBUFFER-LAYOUT-ALIGNED-INDIVIDUAL-001": {
        "artifact": "native-particle-layout-aligned-individual-output.txt",
        "cases": (ALIGNED_INDIVIDUAL_LAYOUT_CASES +
                  ALIGNED_SPLIT_MERGE_CASES),
        "application": "test/core-unit-tests-individual-weight",
        "configure_options": ["-state-vector=aligned", "-align-base=16"],
        "input_deck": "input/test/core-unit-tests-individual-weight.input",
        "expected_modes": {
            "_SIMULATION_TIME_STEP_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_TIME_STEP_",
            "_SIMULATION_PARTICLE_WEIGHT_MODE_":
                "_SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_",
            "_INDIVIDUAL_PARTICLE_WEIGHT_MODE_":
                "_INDIVIDUAL_PARTICLE_WEIGHT_ON_",
            "_STATE_VECTOR_MODE_": "_STATE_VECTOR_MODE_ALIGNED_",
            "_ALIGN_STATE_VECTORS_BASE_": "16",
        },
    },
}


def sha256(path: Path) -> str:
    """Return a streaming SHA-256 identity for retained evidence."""

    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path: Path, payload: Mapping[str, Any]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(payload, stream, indent=2, sort_keys=True)
        stream.write("\n")
    os.replace(str(temporary), str(path))


def retain_build_identity(repo: Path, artifacts: Path,
                          suite: Mapping[str, Any]) -> Tuple[Path, Path]:
    """Copy the executable/generated configuration and bind each to SHA-256."""

    retained = artifacts / "native-build"
    retained.mkdir(parents=True, exist_ok=True)
    candidates = [
        repo / "amps",
        repo / ".amps.conf",
        repo / "build" / "Makefile.conf",
        repo / "build" / "pic" / "picGlobal.dfn",
        repo / "build" / "pic" / "picSpeciesMacro.dfn",
        repo / "build" / "pic" / "pic.h",
        repo / "build" / "meshAMR" / "meshAMRdef.h",
        repo / str(suite["input_deck"]),
    ]
    records: List[Dict[str, Any]] = []
    application = str(suite["application"])
    retained_executable = retained / (
        "amps-" + application.replace("/", "-").replace("_", "-"))
    for source in candidates:
        if not source.is_file():
            continue
        target = retained_executable if source == repo / "amps" else (
            retained / source.relative_to(repo).as_posix().replace("/", "__"))
        shutil.copy2(str(source), str(target))
        records.append({
            "repository_path": source.relative_to(repo).as_posix(),
            "retained_path": str(target),
            "size_bytes": target.stat().st_size,
            "sha256": sha256(target),
        })
    identity = artifacts / "native-build-identity.json"
    configure_commands = [
        ["./Config.pl", "-application={}".format(application)]]
    if suite.get("configure_options"):
        configure_commands.append(
            ["./Config.pl"] + list(suite["configure_options"]))
    configure_commands.append(["./Config.pl", "-spice-path=nospice"])
    write_json(identity, {
        "schema_version": 1,
        "application": application,
        "spice_path": "nospice",
        "configure_commands": configure_commands,
        "build_command": ["env", "MAKEFLAGS=-j16", "make", "amps"],
        "files": records,
    })
    return retained_executable, identity


def validate_generated_configuration(repo: Path,
                                     suite: Mapping[str, Any]) -> Tuple[bool, str]:
    """Check application identity and effective mutually exclusive modes.

    ``picGlobal.dfn`` intentionally contains defaults followed by generated
    ``#undef``/``#define`` overrides.  Searching for an expected token can
    therefore produce a false PASS when a later override selects a different
    mode.  Replaying those object-macro directives gives the effective value
    seen by the compiler and proves that each single-choice mode ends with the
    value selected by the input deck.
    """

    required = [repo / ".amps.conf", repo / "amps",
                repo / "build" / "pic" / "picGlobal.dfn",
                repo / "build" / "pic" / "pic.h",
                repo / "build" / "meshAMR" / "meshAMRdef.h"]
    missing = [path.relative_to(repo).as_posix() for path in required
               if not path.is_file()]
    if missing:
        return False, "missing generated artifacts: {}".format(", ".join(missing))
    selection = (repo / ".amps.conf").read_text(encoding="utf-8", errors="replace")
    definitions = (repo / "build" / "pic" / "picGlobal.dfn").read_text(
        encoding="utf-8", errors="replace")
    header = (repo / "build" / "pic" / "pic.h").read_text(
        encoding="utf-8", errors="replace")
    effective: Dict[str, str] = {}
    for raw in definitions.splitlines():
        undef = re.match(r"\s*#\s*undef\s+([A-Za-z_][A-Za-z0-9_]*)", raw)
        if undef:
            effective.pop(undef.group(1), None)
            continue
        define = re.match(
            r"\s*#\s*define\s+([A-Za-z_][A-Za-z0-9_]*)\s+([^/\s]+)", raw)
        if define:
            effective[define.group(1)] = define.group(2)

    expected_modes = dict(suite["expected_modes"])
    application = str(suite["application"])
    application_name = application.rsplit("/", 1)[-1]
    input_name = Path(str(suite["input_deck"])).name
    checks = {
        "APPLICATION={}".format(application_name):
            "APPLICATION={}".format(application_name) in selection,
        "InputFileAMPS={}".format(input_name):
            "InputFileAMPS={}".format(input_name) in selection,
        "SPICE=nospice": "SPICE=nospice" in selection,
        "H2O species generated": bool(re.search(
            r"#define\s+_H2O_SPEC_\s+0(?:\s|$)", header)),
    }
    # Optional profiles can require daughters which the baseline intentionally
    # leaves unavailable.  Check for a concrete non-negative generated index;
    # merely finding the fallback negative macro would not prove that product
    # construction can allocate the species exercised by the native case.
    for species in suite.get("expected_species", []):
        pattern = (r"#define\s+_{}\_SPEC_\s+([0-9]+)(?:\s|$)".format(
            re.escape(str(species))))
        checks["{} species generated".format(species)] = bool(
            re.search(pattern, header))
    checks.update({
        "effective {}={}".format(name, value): effective.get(name) == value
        for name, value in expected_modes.items()
    })
    failed = [name for name, passed in checks.items() if not passed]
    if failed:
        return False, "generated configuration checks failed: {}".format(
            ", ".join(failed))
    return True, "selected application and generated physics macros verified"


def active_repo_processes(repo: Path) -> List[str]:
    """Best-effort Linux preflight, supplemented by the portable file lock.

    The /proc scan protects unrelated, non-framework AMPS runs that cannot
    know about our lock.  On systems without /proc, the advisory lock still
    serializes instances of this runner; site schedulers must serialize legacy
    builds that do not participate in that lock.
    """

    proc = Path("/proc")
    if not proc.is_dir():
        return []
    active = []
    own_pid = os.getpid()
    names = {"make", "gmake", "amps", "Config.pl", "ampsConfig.pl"}
    for entry in proc.iterdir():
        if not entry.name.isdigit() or int(entry.name) == own_pid:
            continue
        try:
            cwd = (entry / "cwd").resolve()
            cwd.relative_to(repo)
            raw = (entry / "cmdline").read_bytes().replace(b"\x00", b" ").decode(
                "utf-8", errors="replace").strip()
        except (OSError, ValueError):
            continue
        executable = Path(raw.split()[0]).name if raw else ""
        if (executable in names or executable.startswith("amps") or
                any(token in raw for token in ("Config.pl", "ampsConfig.pl"))):
            active.append("pid={} cwd={} command={}".format(entry.name, cwd, raw))
    return active


def main() -> int:
    context = load_context("Run configured native AMPS core tests")
    suite_id = str(context["test"]["id"])
    if suite_id not in SUITES:
        raise RunnerError("native core runner does not define suite {}".format(suite_id))
    # Selection aliases use the same generated application/profile as their
    # canonical owner while narrowing only the expected case set/artifact.
    # Future T2 matrix owners carry their own explicit application metadata.
    suite = dict(SUITES["CORE-PIC-NATIVE-001"])
    suite.update(SUITES[suite_id])
    requested = list(context["test"].get("selected_cases", suite["cases"]))
    if (not requested or any(not isinstance(value, str) for value in requested) or
            len(set(requested)) != len(requested)):
        raise RunnerError("selected_cases must be a unique nonempty case list")
    unknown = [value for value in requested if value not in suite["cases"]]
    if unknown:
        raise RunnerError("suite {} does not own selected cases {}".format(
            suite_id, unknown))
    repo = Path(context["repo_root"]).resolve()
    work = Path(context["work_dir"])
    artifacts = Path(context["artifact_dir"])
    timeout = int(context["test"].get("timeout_seconds", 1800))
    if not (repo / "Config.pl").is_file() or not (repo / "src").is_dir():
        return write_result(context, "ERROR", "repository preflight failed: {}".format(repo))
    actual_cwd = Path.cwd().resolve()
    if actual_cwd != repo:
        return write_result(
            context, "ERROR",
            "native adapter cwd {} is not repository {}".format(actual_cwd, repo))
    print("[preflight] repository={} cwd={} status=confirmed".format(
        repo, actual_cwd), flush=True)

    # Lock a stable inode inside this checkout rather than a TMPDIR file.
    # Cluster nodes and site profiles can have different local temporary
    # directories while sharing the source tree; locking Config.pl therefore
    # coordinates every instance that can mutate this checkout and naturally
    # leaves independent checkouts unconstrained. The file is opened read-only
    # and its contents/metadata are never changed.
    lock_path = repo / "Config.pl"
    lock_stream = lock_path.open("r")
    try:
        try:
            fcntl.flock(lock_stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            return write_result(context, "ERROR", "another native AMPS test holds {}".format(lock_path))
        active = active_repo_processes(repo)
        if active:
            return write_result(context, "ERROR", "native build/run already active: {}".format(
                "; ".join(active)))
        print("[preflight] active_native_build_or_test_processes=0", flush=True)

        # Exact, validated generated target required by the repository build
        # policy.  No source, configuration, library, or parent path is removed.
        build = (repo / "build").resolve()
        if build != repo / "build":
            raise RunnerError("resolved build target is not repository/build")
        print("[preflight] generated_removal_target={} status=validated".format(
            build), flush=True)
        removed = run_command(["rm", "-rf", "--", "build"], repo, timeout=60)
        if removed.returncode != 0:
            return write_result(context, "ERROR", "could not remove generated build directory")

        # Config.pl is the sole application-selection authority.  In
        # particular, this runner never edits .amps.conf or Makefile.local.
        application = str(suite["application"])
        configured = run_command(
            [str(repo / "Config.pl"), "-application={}".format(application)],
            repo, timeout=timeout)
        if configured.returncode != 0:
            return write_result(context, "FAIL",
                                "Config.pl could not select {}".format(application),
                                cases=[case(identifier, "FAIL", "configuration failed")
                                       for identifier in requested])
        options = list(suite.get("configure_options", []))
        if options:
            configured_options = run_command(
                [str(repo / "Config.pl")] + options, repo, timeout=timeout)
            if configured_options.returncode != 0:
                return write_result(
                    context, "FAIL",
                    "Config.pl could not apply profile options {}".format(
                        " ".join(options)),
                    cases=[case(identifier, "FAIL",
                                "profile configuration failed")
                           for identifier in requested])
        spice = run_command([str(repo / "Config.pl"), "-spice-path=nospice"],
                            repo, timeout=timeout)
        if spice.returncode != 0:
            return write_result(context, "FAIL", "Config.pl could not disable SPICE",
                                cases=[case(identifier, "FAIL", "SPICE configuration failed")
                                       for identifier in requested])

        # Repository policy fixes native rebuild concurrency at -j16.  The
        # profile's build_jobs remains available to dependency-light adapters
        # but intentionally cannot alter this native build gate.
        make_command = command(context, "make") + ["amps"]
        print("[preflight] build_environment=MAKEFLAGS=-j16 command={}".format(
            " ".join(make_command)), flush=True)
        built = run_command(make_command, repo, timeout=timeout,
                            env={"MAKEFLAGS": "-j16"})
        if built.returncode != 0 or not (repo / "amps").is_file():
            return write_result(context, "FAIL", "native core-test application did not build",
                                cases=[case(identifier, "FAIL",
                                            "make exit {}".format(built.returncode))
                                       for identifier in requested])

        artifacts.mkdir(parents=True, exist_ok=True)
        executable, identity = retain_build_identity(repo, artifacts, suite)
        evidence = [str(identity), str(executable)]
        configuration_ok, configuration_message = \
            validate_generated_configuration(repo, suite)
        print("[preflight] generated_profile={} status={}".format(
            configuration_message, "verified" if configuration_ok else "failed"),
              flush=True)
        if not configuration_ok:
            return write_result(
                context, "FAIL", configuration_message,
                cases=[case(identifier, "FAIL", configuration_message)
                       for identifier in requested],
                evidence=evidence)
        observed: Dict[str, Dict[str, Any]] = {}

        rank_flag = str(context["execution"].get("mpi_rank_flag", "-n"))
        # These are process-local numerical/module tests.  The mover fixture
        # constructs a single owner block and is intentionally a one-rank
        # analytic test; multi-rank ownership/ghost tests are separate future
        # suites.  The manifest records this override explicitly so a machine
        # profile requesting four ranks cannot silently change its semantics.
        ranks = str(context["test"].get(
            "mpi_ranks", context["execution"].get("mpi_ranks", 1)))
        native_requested = [identifier for identifier in requested
                            if identifier not in ADAPTER_CASES]
        transcript_chunks: List[str] = []
        # Execute the already-final context sequence exactly, including the
        # adapter-level configuration cases.  Each native case gets a fresh
        # process while sharing one retained build. This is hard isolation for
        # PIC's persistent mesh, spherical-boundary registration, random
        # generator, and other global singletons. Applying --order here would
        # double-transform reverse/shuffle selected_cases from the root runner.
        for identifier in requested:
            if identifier == "CONFIG-GENERATOR-001":
                print("[CASE] RUN  CONFIG-GENERATOR-001 generated application identity and physics macros",
                      flush=True)
                # Verify both the human-readable selection and the generated
                # headers used to build the retained executable. Hash evidence
                # already exists before this case publishes its result.
                passed, message = configuration_ok, configuration_message
                observed[identifier] = case(
                    identifier, "PASS" if passed else "FAIL", message)
                continue

            if identifier == "CONFIG-INVALID-DECK-001":
                print("[CASE] RUN  CONFIG-INVALID-DECK-001 absent input deck rejection",
                      flush=True)
                suffix = 0
                while True:
                    missing = work / (
                        "guaranteed-absent-core-deck-{}-{}.input".format(
                            os.getpid(), suffix))
                    if not missing.exists():
                        break
                    suffix += 1
                invalid = run_command(
                    [str(repo / "ampsConfig.pl"), "-input", str(missing),
                     "-no-compile"], repo, timeout=min(timeout, 120))
                invalid_transcript = artifacts / "invalid-deck-output.txt"
                invalid_transcript.write_text(
                    invalid.stdout or "", encoding="utf-8")
                evidence.append(str(invalid_transcript))
                diagnostic = "Input file must be specified with -input and must exist"
                passed = (invalid.returncode != 0 and
                          diagnostic in (invalid.stdout or ""))
                message = (
                    "missing input rejected before generated-tree mutation"
                    if passed else
                    "expected nonzero exit and missing-input diagnostic; exit={}".format(
                        invalid.returncode))
                observed[identifier] = case(
                    identifier, "PASS" if passed else "FAIL", message)
                continue

            if identifier == "CONFIG-DUPLICATE-SPECIES-001":
                print("[CASE] RUN  CONFIG-DUPLICATE-SPECIES-001 unique compiled names and repeated DUST groups",
                      flush=True)
                source_deck = repo / str(suite["input_deck"])
                invalid_deck = work / "duplicate-species.input"
                dust_deck = work / "repeated-dust-groups.input"
                original = source_deck.read_text(encoding="utf-8")
                duplicate = original.replace(
                    "SpeciesList=H2O,OH,H,O,H2,O2,CO2",
                    "SpeciesList=H2O,OH,H2O,O,H2,O2,CO2", 1)
                repeated_dust = original.replace(
                    "SpeciesList=H2O,OH,H,O,H2,O2,CO2",
                    "SpeciesList=H2O,DUST,DUST,DUST", 1)
                if duplicate == original or repeated_dust == original:
                    observed[identifier] = case(
                        identifier, "FAIL", "could not construct SpeciesList fixtures")
                    continue
                invalid_deck.write_text(duplicate, encoding="utf-8")
                dust_deck.write_text(repeated_dust, encoding="utf-8")
                before = sha256(executable)
                invalid = run_command(
                    [str(repo / "ampsConfig.pl"), "-input", str(invalid_deck),
                     "-validate-species-list-only"], repo,
                    timeout=min(timeout, 120))
                dust = run_command(
                    [str(repo / "ampsConfig.pl"), "-input", str(dust_deck),
                     "-validate-species-list-only"], repo,
                    timeout=min(timeout, 120))
                duplicate_transcript = artifacts / "duplicate-species-output.txt"
                duplicate_transcript.write_text(
                    "===== duplicate ordinary species =====\n{}\n"
                    "===== repeated DUST groups =====\n{}".format(
                        invalid.stdout or "", dust.stdout or ""),
                    encoding="utf-8")
                evidence.append(str(duplicate_transcript))
                diagnostic = "compiled species names must be unique"
                passed = (invalid.returncode != 0 and
                          diagnostic in (invalid.stdout or "") and
                          dust.returncode == 0 and
                          "SpeciesList validation passed" in (dust.stdout or "") and
                          executable.is_file() and sha256(executable) == before)
                message = (
                    "ordinary duplicate rejected, repeated DUST groups accepted, "
                    "and configured executable unchanged"
                    if passed else
                    "expected duplicate rejection, repeated-DUST acceptance, and "
                    "unchanged executable; duplicate_exit={} dust_exit={}".format(
                        invalid.returncode, dust.returncode))
                observed[identifier] = case(
                    identifier, "PASS" if passed else "FAIL", message)
                continue

            run = run_command(command(context, "mpiexec") +
                              [rank_flag, ranks, str(executable),
                               "--case", identifier],
                              work, timeout=timeout)
            transcript_chunks.append(
                "===== {} =====\n{}".format(identifier, run.stdout or ""))
            if identifier.endswith("-EXHAUSTION-001"):
                # The production full-buffer path intentionally calls the
                # generic AMPS fatal handler, which maps to MPI_Abort in this
                # profile.  Each native case already owns a separate mpiexec,
                # so this death test cannot terminate the Python/global test
                # runner.  Require both abnormal termination and the exact
                # pre-abort diagnostic; accepting either alone would turn an
                # unrelated crash or a false-success return into a PASS.
                diagnostic = "The particle buffer is full"
                passed = (run.returncode != 0 and
                          diagnostic in (run.stdout or ""))
                observed[identifier] = case(
                    identifier, "PASS" if passed else "FAIL",
                    "isolated full-buffer fatal path contained"
                    if passed else
                    "expected nonzero exit plus {!r}; exit={}".format(
                        diagnostic, run.returncode))
                continue
            found = re.findall(
                r"^\[([A-Z][A-Z0-9-]+)\]\s+(PASS|FAIL)\s*(.*)$",
                run.stdout or "", flags=re.MULTILINE)
            exact = [entry for entry in found if entry[0] == identifier]
            foreign = [entry[0] for entry in found if entry[0] != identifier]
            if len(exact) == 1 and not foreign:
                _, status, message = exact[0]
                if run.returncode != 0 and status == "PASS":
                    status = "FAIL"
                    message = "PASS record with mpiexec exit {}".format(run.returncode)
                observed[identifier] = case(identifier, status, message or "ok")
            else:
                observed[identifier] = case(
                    identifier, "FAIL",
                    "expected one exact record; observed exact={} foreign={} exit={}".format(
                        len(exact), foreign, run.returncode))

        transcript = artifacts / str(suite["artifact"])
        transcript.write_text("\n".join(transcript_chunks), encoding="utf-8")
        evidence.append(str(transcript))
        missing_results = [identifier for identifier in requested
                           if identifier not in observed]
        for identifier in missing_results:
            observed[identifier] = case(identifier, "FAIL", "case was not executed")
        cases = [observed[identifier] for identifier in requested]
        status = "PASS" if all(item["status"] == "PASS" for item in cases) else "FAIL"
        return write_result(
            context, status,
            "{} selected cases executed from one isolated native build".format(
                len(cases)),
            cases=cases, evidence=evidence,
            metrics={
                "mpi_ranks": int(ranks),
                "native_processes": len(native_requested),
                "case_order": str(context["test"].get("case_order", "normal")),
                "shuffle_seed": int(context["test"].get("shuffle_seed", 0)),
                "executable_sha256": sha256(executable),
            })
    except Exception as error:
        return error_result(context, error)
    finally:
        try:
            fcntl.flock(lock_stream.fileno(), fcntl.LOCK_UN)
        finally:
            lock_stream.close()


if __name__ == "__main__":
    main_guard(main)
