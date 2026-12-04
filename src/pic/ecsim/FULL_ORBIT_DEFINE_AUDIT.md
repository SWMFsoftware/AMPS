# C3 deck compatibility audit for the full-orbit ECSIM proposal

This is the migration inventory at AMPS `4979d02b2945c82255642caefb1880fda6214d2f`. It covers every tracked `*.input` file at that revision, including the two under `srcGeospace/input`. It counts literal `define NAME` lines after removing AMPS `!` comments. Includes are counted at their source file. `defineLocation` is a different directive. The old single-file rule would flag 57 names at 535 sites in 198 of 242 files when applied without regard to section. These are candidate migration sites. The number of linked builds that would fail has not been measured.

| Handler in the source deck | Sites | Distinct names | Distinct files | Existing write destination |
|---|---:|---:|---:|---|
| `#General` | 218 | 42 | 113 | `pic/picGlobal.dfn` |
| `#Mesh` | 12 | 3 | 12 | `meshAMR/meshAMRdef.h` |
| `#block ../exosphere.pl` | 294 | 13 | 170 | `models/exosphere/Exosphere.dfn` |
| Comet handlers (`cg.pl`, `hartley2.pl`, `tempel1.pl`) | 11 | 2 | 9 | Selected application’s `main/Comet.dfn` |

Counts of distinct names and files can overlap between handlers. For a selected deck, resolve its `#include`s and its project source first. Below, each name has a proposed migration action and evidence from the pinned source. **Accept** uses a default reachable by the selected build. **Declare** registers an exact name with the consuming application or callback and the handler where it is supported. A default already reachable there can satisfy this obligation. **Fix deck** means trace the requested behaviour through any generated or external code, then replace the obsolete selector or remove an inert assignment in the owning deck. An unsuccessful source search alone does not authorize deletion. A declaration in one driver grants no access in another. If a particular deck has no relevant consumer, it needs its own fix or a documented compatibility value such as SW-1’s uniform mesh token. [C3 acceptance and rollout](FULL_ORBIT_IMPROVEMENT_PROPOSAL.md#c3-deck-compatibility-and-rollout)

| Exact name | Files | Handler(s) | Action | Source evidence or migration note |
|---|---:|---|---|---|
| `AMPS_APPLICATION_SCREEN` | 1 | General | Declare | [test/srcGCUniformOscillation/main.cpp:1319](../../../test/srcGCUniformOscillation/main.cpp) |
| `AMPS_SW1_PURE_ORBIT` | 1 | General | Declare | [test/srcGCUniformOscillation/main.cpp:119](../../../test/srcGCUniformOscillation/main.cpp) |
| `LINK_BUFFER_TEST` | 3 | General | Declare | [test/srcUnitTests/main.cpp:143](../../../test/srcUnitTests/main.cpp) |
| `LINK_COLLISIONS_TEST` | 2 | General | Declare | [test/srcUnitTests/main.cpp:147](../../../test/srcUnitTests/main.cpp) |
| `LINK_DISTRIBUTION_TEST` | 1 | General | Declare | [test/srcUnitTests/main.cpp:159](../../../test/srcUnitTests/main.cpp) |
| `LINK_IDF_TEST` | 1 | General | Declare | [test/srcUnitTests/main.cpp:151](../../../test/srcUnitTests/main.cpp) |
| `LINK_SPLIT_MERGE_TEST` | 1 | General | Declare | [test/srcUnitTests/main.cpp:155](../../../test/srcUnitTests/main.cpp) |
| `_AMPS_CORE_TEST_T6_DAUGHTER_PROCESSOR_MODE_` | 1 | General | Accept | [test/srcCoreUnitTests/core_test_chemistry.h:29](../../../test/srcCoreUnitTests/core_test_chemistry.h) |
| `_AMPS_CORE_TEST_T6_REACTIONS_` | 1 | General | Declare | The consuming translation unit provides a guarded fallback. [test/srcCoreUnitTests/physics_t6_reactions.cpp:8](../../../test/srcCoreUnitTests/physics_t6_reactions.cpp) |
| `_AMR_MESH_TYPE_` | 3 | General | Accept | Its three sites use #General. Check the effective macro after the mesh header has been included. [src/meshAMR/meshAMRdef.h:160](../../../src/meshAMR/meshAMRdef.h) |
| `_AMR_READ_SAVE_CENTER_NODE_MEASURE__MODE_` | 2 | Mesh | Accept | [src/meshAMR/meshAMRdef.h:133](../../../src/meshAMR/meshAMRdef.h) |
| `_AMR__LOAD_USER_DEFINITION__MODE_` | 1 | Mesh | Accept | [src/meshAMR/meshAMRdef.h:76](../../../src/meshAMR/meshAMRdef.h) |
| `_BACKGROUND_ATMOSPHERE_COLLISION_CROSS_SECTION_` | 9 | General | Declare | [srcExo/BackgroundAtmosphere.cpp:14](../../../srcExo/BackgroundAtmosphere.cpp) |
| `_CCMC_TEST__NO_KAMELEON_CALLS_` | 2 | General | Fix deck | No tracked source consumer found. [Deck occurrence at line 6](../../../input/ccmc-individual_trajectories.input) |
| `_CCMC_TEST__NO_KAMELEON_CALLS__DOMAIN_LIMITS_` | 2 | General | Fix deck | No tracked source consumer found. [Deck occurrence at line 7](../../../input/ccmc-individual_trajectories.input) |
| `_CURRENT_MODE_` | 25 | General | Declare | Register per consuming driver. An unused copy in another driver needs separate disposition. [srcFluidPicCoupler/main_lib.cpp:1878](../../../srcFluidPicCoupler/main_lib.cpp) |
| `_DOMAIN_GEOMETRY_` | 2 | General | Accept | [srcSEP/sep.h:49](../../../srcSEP/sep.h) |
| `_DOMAIN_SIZE_` | 4 | General | Accept | [srcSEP/sep.h:53](../../../srcSEP/sep.h) |
| `_EARTH_INDIVIDUAL_PARTICLE_TIME_STEP_` | 1 | General | Fix deck | No tracked source consumer found. [Deck occurrence at line 74](../../../input/earth-cutoff-rigidity_t96.input) |
| `_EUROPA_MESH_RESOLUTION_MODE_` | 3 | General | Fix deck | No tracked source consumer found. [Deck occurrence at line 89](../../../input/europa-test.input) |
| `_EXOSPHERE_SOURCE__THERMAL_DESORPTION_` | 1 | exosphere.pl | Accept | [src/models/exosphere/Exosphere.dfn:20](../../../src/models/exosphere/Exosphere.dfn) |
| `_EXOSPHERE__ENERGY_DISTRIBUTION_INVERSION_` | 17 | exosphere.pl | Accept | [src/models/exosphere/Exosphere.dfn:80](../../../src/models/exosphere/Exosphere.dfn) |
| `_EXOSPHERE__INJECTION_ANGLE_DISTRIBUTION_` | 17 | exosphere.pl | Accept | [src/models/exosphere/Exosphere.dfn:83](../../../src/models/exosphere/Exosphere.dfn) |
| `_EXOSPHERE__ORBIT_CALCUALTION__MODE_` | 18 | exosphere.pl | Accept | [src/models/exosphere/Exosphere.dfn:73](../../../src/models/exosphere/Exosphere.dfn) |
| `_EXOSPHERE__SOURCE_PROCESSES__CONTROL_POSITIVE_VOLATILE_SURFACE_ABOUNDANCE_` | 18 | exosphere.pl | Accept | [src/models/exosphere/Exosphere.dfn:76](../../../src/models/exosphere/Exosphere.dfn) |
| `_EXOSPHERE__SURFACE_CONTENT_` | 11 | exosphere.pl | Accept | [src/models/exosphere/Exosphere.dfn:58](../../../src/models/exosphere/Exosphere.dfn) |
| `_EXOSPHERE__SURFACE_CONTENT_DENSITY__USER_DEFINED__FUNCTION_` | 11 | exosphere.pl | Accept | [src/models/exosphere/Exosphere.dfn:55](../../../src/models/exosphere/Exosphere.dfn) |
| `_FORCE_LORENTZ_MODE_` | 6 | exosphere.pl | Declare | For each application, verify its specific header or force callback. [srcCCMC/main_lib.cpp:258](../../../srcCCMC/main_lib.cpp) |
| `_GCV01_AMR_MODE_` | 3 | General | Declare | Private to the magnetization-current test driver. [test/srcGCMagnetizationCurrent/main.cpp:148](../../../test/srcGCMagnetizationCurrent/main.cpp) |
| `_HotCarbon_Source_Reaction_` | 9 | General | Declare | [srcMars/Mars.cpp:835](../../../srcMars/Mars.cpp) |
| `_ICES_CREATE_COORDINATE_LIST_` | 3 | exosphere.pl, General | Declare | [srcEnceladus/ForwardModelAMPS.cpp:1547](../../../srcEnceladus/ForwardModelAMPS.cpp) |
| `_INTERNAL_BOUNDARY_SPHERE_ZENITH_ANGLE_MODE_` | 9 | Mesh | Accept | [src/meshAMR/meshAMRdef.h:98](../../../src/meshAMR/meshAMRdef.h) |
| `_MARS_BACKGROUND_ATMOSPHERE_MODEL_` | 9 | General | Declare | [srcExo/BackgroundAtmosphere.cpp:135](../../../srcExo/BackgroundAtmosphere.cpp) |
| `_MARS_ESCAPE_PARTICLES_COUNTING_MODE_` | 13 | General | Declare | [srcMars/Mars.cpp:473](../../../srcMars/Mars.cpp) |
| `_MERCURY_MESH_RESOLUTION_MODE_` | 2 | General | Declare | [srcMercury/main_lib.cpp:351](../../../srcMercury/main_lib.cpp) |
| `_MODEL_APPLICATION_` | 1 | General | Fix deck | No tracked source consumer found. [Deck occurrence at line 157](../../../input/earth-impulse-source-neutron.input) |
| `_MODEL_CASE_` | 1 | General | Accept | [srcSEP/sep.h:69](../../../srcSEP/sep.h) |
| `_NUCLEUS_SHAPE__MODE_` | 7 | cg.pl, hartley2.pl, tempel1.pl | Accept | Use each comet handler’s selected main/Comet.dfn. [srcCG/Comet.dfn:29](../../../srcCG/Comet.dfn) |
| `_OH_GRID_` | 1 | General | Accept | [srcOH/OH.h:11](../../../srcOH/OH.h) |
| `_PARTICLE_SPLITTING_` | 1 | General | Accept | [srcOH/OH.h:19](../../../srcOH/OH.h) |
| `_PIC_COUPLER_MODE__DATAFILE_ARMS_` | 1 | General | Fix deck | No tracked source consumer found. [Deck occurrence at line 83](../../../input/sep3d.input) |
| `_PIC_PROCESS_NODE_ASSSOCIATED_DATA_MODE_` | 3 | General | Fix deck | No tracked source consumer found. [Deck occurrence at line 53](../../../input/fluid-pic-coupler-dynamic_mem_test.input) |
| `_PIC_USER_DEFING_PARTICLE_SAMPLING_` | 25 | exosphere.pl, General | Declare | [src/pic/pic.cpp:1047](../../../src/pic/pic.cpp) |
| `_PIC_USER_DEFING_PARTICLE_SAMPLING__NODE_` | 5 | General | Declare | [src/pic/pic.cpp:1051](../../../src/pic/pic.cpp) |
| `_PIC__RAY_TRACING__FACE_ACCESS_COUNTER_BYTE_LENGTH_` | 2 | General | Fix deck | No tracked source consumer found. [Deck occurrence at line 54](../../../input/cg-end-of-mission-rosina.input) |
| `_PIC__USER_DEFINED__CLEAN_SAMPLING_DATA_` | 8 | exosphere.pl | Declare | [src/pic/pic.cpp:1607](../../../src/pic/pic.cpp) |
| `_PIC__USER_DEFINED__MPI_MODEL_DATA_EXCHANGE_` | 13 | exosphere.pl, General | Declare | [src/pic/pic.cpp:322](../../../src/pic/pic.cpp) |
| `_READ_NEUTRALS_FROM_BINARY_MODE_` | 4 | cg.pl | Accept | [srcCG/Comet.dfn:27](../../../srcCG/Comet.dfn) |
| `_SEP_DIFFUSION_MODEL_` | 7 | General | Fix deck | The header supplies a fallback. No tracked source reading this selector was found. [srcSEP/sep.h:103](../../../srcSEP/sep.h) |
| `_SEP_MODEL_ON_` | 6 | General | Declare | [srcInterface/amps_param_interface.cpp:207](../../../srcInterface/amps_param_interface.cpp) |
| `_SEP_MOVER_` | 15 | General | Fix deck | No tracked source consumer found. [Deck occurrence at line 23](../../../input/test/gcr_focused_transport-ih-mover_he_2019_ajl_drift-box.input) |
| `_SEP_MOVER_DRIFT_` | 6 | General | Fix deck | The Table describes retired runs and a regression script searches for this spelling. Neither selects a production mover. [MakefileTest/Table:1922](../../../MakefileTest/Table) |
| `_SEP_SHOCK_LOCATION_COUPLER_TABLE_` | 5 | General | Declare | [srcSEP/field_line.cpp:394](../../../srcSEP/field_line.cpp) |
| `_TARGET_` | 170 | exosphere.pl | Accept | All 170 occurrences go to the exosphere handler. [src/models/exosphere/Exosphere.dfn:10](../../../src/models/exosphere/Exosphere.dfn) |
| `_TEMP_FIX_VISUALIZATION_` | 2 | General | Declare | [src/pic/pic.cpp:1470](../../../src/pic/pic.cpp) |
| `_TEST_MESH_MODE_` | 30 | General | Declare | Register the uniform legacy value for SW-1. Other drivers use this name to branch on mesh geometry. [test/srcGCUniformOscillation/GCUniformOscillation.dfn:12](../../../test/srcGCUniformOscillation/GCUniformOscillation.dfn) |
| `_THERMALIZED_PARTICLE_REMOVE_CRITERION_` | 9 | General | Declare | [srcMars/BackgroundAtmosphere.cpp:241](../../../srcMars/BackgroundAtmosphere.cpp) |

## Reproduce the inventory

Run the following from the AMPS repository. It reads committed blobs directly, so generated decks and local edits cannot change the counts. It prints each of the 535 sites with its file, line, handler and case-sensitive name. For an ownership decision, inspect the source linked above and verify the configured include paths and effective value at the consuming translation unit before enabling strict validation for that application.

```bash
python3 - <<'PY'
import re
import subprocess
from collections import Counter, defaultdict

revision = "4979d02b2945c82255642caefb1880fda6214d2f"
def git(*args):
    return subprocess.check_output(["git", *args]).decode("utf-8", "replace")

files = [p for p in git("ls-tree", "-r", "--name-only", revision).splitlines()
         if p.endswith(".input")]
defaults = set(re.findall(r"(?m)^[ \t]*#[ \t]*define[ \t]+([A-Za-z_]\w*)",
                          git("show", revision + ":src/pic/picGlobal.dfn")))
by_name = defaultdict(set)
by_handler = Counter()
for path in files:
    handler = ""
    for number, source in enumerate(git("show", revision + ":" + path).splitlines(), 1):
        line = source.split("!", 1)[0].strip()
        section = re.fullmatch(r"#\s*(\w+)(?:\s+(.+))?", line)
        if section:
            key, argument = section.groups()
            key = key.lower()
            if key.startswith("end"):
                handler = ""
            elif key == "block":
                handler = argument.split("/")[-1]
            elif key != "include":
                handler = key
        directive = re.match(r"define\s+([A-Za-z_]\w*)", line, re.I)
        if directive and directive[1] not in defaults:
            name = directive[1]
            by_name[name].add(path)
            by_handler[handler] += 1
            print(f"{path}:{number}\t{handler}\t{name}")
assert (len(files), len(by_name), len(set.union(*by_name.values()))) == (242, 57, 198)
assert by_handler == {"general": 218, "mesh": 12, "exosphere.pl": 294,
                      "cg.pl": 9, "hartley2.pl": 1, "tempel1.pl": 1}
PY
```
