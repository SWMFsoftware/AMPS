# cmake/AmhdTests.cmake -- verification executables and CTest registration.
#
# Groups (CTest labels, proposal E2):
#   meridian        part 2, stage A: meridian mesh, staggered fluxes and (once
#                   the gates of DECISIONS.md item 21 are approved) the
#                   two-dimensional update
#   planar-release  every §9.2, §9.3 and §10 row of the candidate hlld2
#   bounded         fast rows: bounded meshes, unit and refusal tests
#   qualification   historical replay, diagnostic matrix, start-up records,
#                   and the rows of the experimental method hlld2+shock-layer
#                   (no release vote; DECISIONS.md item 19)
#   general         the generic library's unit tests (no solar dependency)
#   solar           part 2, stage B: the verification wind, the cap driver,
#                   matched columns (only with AMHD_SOLAR=ON)
# Each group has a setup test (fresh run token; earlier results archived)
# and a final receipt test that compares the rows of THIS run with the
# independent inventory tests/expected/<group>.txt.  The receipt runs as a
# fixture cleanup, i.e. after every member, and fails on any missing,
# blocked, unsuccessful, stale or rebuilt row.
#
# Rows recorded as FAIL by the owner decision DECISIONS.md item 19 are named
# twice on purpose: in the inventory (class LIMITATION, or FAIL for the
# experimental method) and in --expected-fail of the test that writes them.
# The test then exits 0 only when exactly those rows fail, and the receipt
# checks the same statuses independently.

set(AMHD_RESULTS ${CMAKE_BINARY_DIR}/results)
set(AMHD_EXPECTED ${CMAKE_CURRENT_SOURCE_DIR}/tests/expected)

add_library(amhd_test_support STATIC tests/support/test_support.cpp tests/support/oracle_adapter.cpp)
target_include_directories(amhd_test_support PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/tests)
target_link_libraries(amhd_test_support PUBLIC amhd_analysis amhd_common amhd_reference)
amhd_target_options(amhd_test_support)

foreach(pair "planar-benchmark:planar_benchmark" "piston:piston" "test-column:test_column"
             "test-flux-correction:test_flux_correction")
  string(REPLACE ":" ";" parts ${pair})
  list(GET parts 0 exe)
  list(GET parts 1 src)
  add_executable(amhd-${exe} tests/${src}.cpp)
  target_link_libraries(amhd-${exe} PRIVATE amhd_test_support)
  amhd_target_options(amhd-${exe})
endforeach()

# Diagnostic investigation tool for the §10 start-up defect (no rows, no
# receipt group, no vote; see the header of tests/startup_study.cpp).
add_executable(amhd-startup-study tests/startup_study.cpp)
target_link_libraries(amhd-startup-study PRIVATE amhd_test_support)
amhd_target_options(amhd-startup-study)

# Unit tests contributed against the public headers (no rows of their own;
# wrapped by amhd-receipt --wrap, which writes one row from the exit code).
add_executable(amhd-test-face-kernel tests/test_face_kernel.cpp)
target_link_libraries(amhd-test-face-kernel PRIVATE amhd_solver)
amhd_target_options(amhd-test-face-kernel)
add_executable(amhd-test-uct tests/test_uct.cpp)
target_link_libraries(amhd-test-uct PRIVATE amhd_solver)
amhd_target_options(amhd-test-uct)
# Kernel tests of the meridian mesh and of the staggered fluxes (stage A,
# part 2; rows mesh.* and induction.*).  The oracle is the independent
# quadrature package reference/geometry.
add_executable(amhd-test-meridian-kernel tests/test_meridian_kernel.cpp)
target_link_libraries(amhd-test-meridian-kernel PRIVATE amhd_test_support amhd_solver amhd_reference_geometry)
amhd_target_options(amhd-test-meridian-kernel)
# The two-dimensional update against the planar kernel, a separately coded
# corner reference and exact identities (tests/test_meridian_solver.cpp).
add_executable(amhd-test-meridian-solver tests/test_meridian_solver.cpp)
target_link_libraries(amhd-test-meridian-solver PRIVATE amhd_test_support amhd_solver amhd_common)
amhd_target_options(amhd-test-meridian-solver)
# Evolution tests of the two-dimensional update: balance, torsional wave,
# flux loop, magnetic ring (tests/test_meridian_runs.cpp).  The program is
# told whether this tree has the solar packs enabled; the ring row
# ring.solar_disabled_build compares against a tree where they are not.
add_executable(amhd-test-meridian-runs tests/test_meridian_runs.cpp)
target_link_libraries(amhd-test-meridian-runs PRIVATE amhd_test_support amhd_problems amhd_solver amhd_common)
target_compile_definitions(amhd-test-meridian-runs PRIVATE AMHD_SOLAR_ENABLED=$<BOOL:${AMHD_SOLAR}>)
amhd_target_options(amhd-test-meridian-runs)
add_executable(amhd-test-degeneracy tests/test_degeneracy.cpp)
target_link_libraries(amhd-test-degeneracy PRIVATE amhd_solver)
amhd_target_options(amhd-test-degeneracy)
# The extensible solver design and the generic contract over every
# registered solver (links the planar problems for the shock-tube check).
add_executable(amhd-test-solver-registry tests/test_solver_registry.cpp)
target_link_libraries(amhd-test-solver-registry PRIVATE amhd_problems)
amhd_target_options(amhd-test-solver-registry)
add_executable(amhd-test-config tests/test_config.cpp)
target_link_libraries(amhd-test-config PRIVATE amhd_common)
amhd_target_options(amhd-test-config)

# --- group helpers ----------------------------------------------------------
function(amhd_group group)
  set(dir ${AMHD_RESULTS}/${group}/current)
  add_test(NAME ${group}.begin COMMAND amhd-receipt --begin --group-dir ${dir})
  set_tests_properties(${group}.begin PROPERTIES FIXTURES_SETUP amhd_${group} LABELS ${group})
  add_test(NAME ${group}.receipt
           COMMAND amhd-receipt --check --group-dir ${dir} --expected ${AMHD_EXPECTED}/${group}.txt)
  set_tests_properties(${group}.receipt PROPERTIES FIXTURES_CLEANUP amhd_${group} LABELS ${group})
endfunction()

# amhd_row_test(<group> <name> <timeout_s> <executable> [args...])
# Executables that write rows themselves receive --group-dir/--group/--test-name.
function(amhd_row_test group name timeout exe)
  set(dir ${AMHD_RESULTS}/${group}/current)
  add_test(NAME ${group}.${name}
           COMMAND ${exe} --group-dir ${dir} --group ${group} --test-name ${name} ${ARGN})
  set_tests_properties(${group}.${name} PROPERTIES FIXTURES_REQUIRED amhd_${group}
                       LABELS ${group} TIMEOUT ${timeout})
endfunction()

# amhd_wrapped_test(<group> <name> <timeout_s> <executable> [args...])
function(amhd_wrapped_test group name timeout exe)
  set(dir ${AMHD_RESULTS}/${group}/current)
  add_test(NAME ${group}.${name}
           COMMAND amhd-receipt --wrap ${name} --group-dir ${dir} --group ${group}
                   -- $<TARGET_FILE:${exe}> ${ARGN})
  set_tests_properties(${group}.${name} PROPERTIES FIXTURES_REQUIRED amhd_${group}
                       LABELS ${group} TIMEOUT ${timeout})
endfunction()

foreach(g planar-release bounded qualification general meridian)
  amhd_group(${g})
endforeach()

# --- meridian: part 2, stage A (DECISIONS.md items 20-22) ---------------------
# The inventory tests/expected/meridian.txt lists every stage A row.  Rows
# whose test does not exist yet are MISSING and the receipt of this group
# fails: that is the intended, honest state until stage A is complete.  The
# tests of the two-dimensional solver (solver, balance, torsional, loop,
# ring) were not run or scored before the gates of item 21 were approved
# (term 4 of item 20; approved by the owner on 20 December 2026).
amhd_row_test(meridian kernel 1800 amhd-test-meridian-kernel)
amhd_row_test(meridian solver 1800 amhd-test-meridian-solver)
# Evolution rows, one CTest test per family so that each can be run alone.
# ACCEPTED LIMITATIONS of stage A (DECISIONS.md item 29, 20 December 2026):
# six rows failed in the formal run amhd-stage-a.pc6z8c7c and stay FAIL on
# record.  They are named twice, as for part 1 (item 19): as LIMITATION in
# tests/expected/meridian.txt, and in --expected-fail of the test that
# writes them, which then exits 0 only when exactly these rows fail.
amhd_row_test(meridian balance 3600 amhd-test-meridian-runs --only balance)
amhd_row_test(meridian torsional 21600 amhd-test-meridian-runs --only torsional
              --expected-fail wave.torsional.order,wave.torsional.angular_momentum,wave.fault.no_lever_arm)
amhd_row_test(meridian loop 14400 amhd-test-meridian-runs --only loop
              --expected-fail wave.loop.order.plus,wave.loop.order.minus,wave.fault.wrong_emf_sign)

# --- general: generic library unit tests -------------------------------------
foreach(g general bounded)
  amhd_wrapped_test(${g} face_kernel 300 amhd-test-face-kernel)
  amhd_wrapped_test(${g} degeneracy 300 amhd-test-degeneracy)
  amhd_wrapped_test(${g} solver_registry 300 amhd-test-solver-registry)
  # Constrained-transport coefficients of the face solvers (stage A, part 2).
  amhd_wrapped_test(${g} uct 300 amhd-test-uct)
  amhd_wrapped_test(${g} config 300 amhd-test-config)
  amhd_row_test(${g} column 600 amhd-test-column)
  # Stage-flux correction interface and the built-in shock-layer correction
  # (rows correction.*; includes the negative controls).
  amhd_row_test(${g} flux_correction 3600 amhd-test-flux-correction)
endforeach()
# The independent reference package's unit tests, wrapped so that each writes
# a row and a failure is visible in the general receipt.
foreach(t planar_jump leading_front gas_riemann)
  amhd_wrapped_test(general reference_${t} 300 amhd_reference_test_${t})
endforeach()
add_test(NAME general.receipt_self_test
         COMMAND amhd-receipt --self-test --scratch ${AMHD_RESULTS}/receipt-self-test/current)
set_tests_properties(general.receipt_self_test PROPERTIES LABELS general)
# Every file of the library must be free of the two AMPS placeholder tokens.
add_test(NAME general.no_amps_placeholders
         COMMAND ${CMAKE_COMMAND} -DROOT=${CMAKE_CURRENT_SOURCE_DIR}
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/CheckPlaceholders.cmake)
set_tests_properties(general.no_amps_placeholders PROPERTIES LABELS general)

# --- bounded: frozen §10 bounded meshes --------------------------------------
amhd_row_test(bounded pmhd_hlld2 1800 amhd-planar-benchmark
              --role release --scheme hlld2 --mesh bounded --cases PMHD01,PMHD02,PMHD03,PMHD04)
amhd_row_test(bounded pmhd_historical 1800 amhd-planar-benchmark
              --role historical --mesh bounded --cases PMHD01,PMHD02,PMHD03,PMHD04)
amhd_row_test(bounded piston_uniform 600 amhd-piston --role uniform)

# --- planar-release: every mandatory candidate row ---------------------------
amhd_row_test(planar-release pmhd_bounded 1800 amhd-planar-benchmark
              --role release --scheme hlld2 --mesh bounded --cases PMHD01,PMHD02,PMHD03,PMHD04)
# The two step-start local rows are an accepted limitation (item 19): they
# are scored against the unchanged 0.015 gate and written as FAIL.
amhd_row_test(planar-release pmhd_deep 3600 amhd-planar-benchmark
              --role release --scheme hlld2 --mesh deep --cases PMHD01,PMHD02,PMHD03
              --expected-fail hlld2.PMHD01.deep.local,hlld2.PMHD02.deep.local)
amhd_row_test(planar-release piston_sudden 3600 amhd-piston --role sudden --scheme hlld2)
# §9.3 reference ladder (independent Lagrangian code) as a fixture.
set(AMHD_REF_DIR ${AMHD_RESULTS}/lagrangian-reference)
# level:dt_factor:timeout_s (serial cost grows ~4x per level; ~0.4 h measured
# for 102400 under load, twice that at dt/2; timeouts allow a loaded server).
set(AMHD_REF_RUNS "25600:1:1800" "51200:1:3600" "102400:1:14400" "102400:0.5:28800")
set(_ref_names)
foreach(spec ${AMHD_REF_RUNS})
  string(REPLACE ":" ";" parts ${spec})
  list(GET parts 0 level)
  list(GET parts 1 dtf)
  list(GET parts 2 tmo)
  string(REPLACE "." "p" tag ${dtf})
  set(tname planar-release.lagrangian_reference_${level}_dt${tag})
  add_test(NAME ${tname}
           COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:amhd-lagrangian-piston> -DOUT_DIR=${AMHD_REF_DIR}
                   -DLEVEL=${level} -DDT_FACTOR=${dtf}
                   -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/RunLagrangianReference.cmake)
  set_tests_properties(${tname} PROPERTIES FIXTURES_SETUP amhd_lagrangian_reference
                       LABELS planar-release TIMEOUT ${tmo})
  list(APPEND _ref_names ${tname})
endforeach()
# §9.3 item 1: the reference's sudden start verified analytically before its
# smooth solution is used (writes the marker that the ramp role requires).
# amhd-receipt --wrap execs with execv (no PATH search): absolute shell path.
find_program(AMHD_SH NAMES sh PATHS /bin /usr/bin NO_DEFAULT_PATH)
if(NOT AMHD_SH)
  message(FATAL_ERROR "a POSIX sh is required for the planar-release reference verification")
endif()
add_test(NAME planar-release.lagrangian_sudden_verification
         COMMAND amhd-receipt --wrap lagrangian_sudden_verification
                 --group-dir ${AMHD_RESULTS}/planar-release/current --group planar-release
                 -- ${AMHD_SH} ${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_lagrangian_sudden.sh
                    $<TARGET_FILE:amhd-lagrangian-piston> $<TARGET_FILE:amhd-reference-check-piston>
                    ${AMHD_REF_DIR})
set_tests_properties(planar-release.lagrangian_sudden_verification PROPERTIES
                     FIXTURES_REQUIRED amhd_planar-release FIXTURES_SETUP amhd_lagrangian_reference
                     LABELS planar-release TIMEOUT 1800)
amhd_row_test(planar-release piston_ramp 3600 amhd-piston --role ramp --scheme hlld2
              --reference-dir ${AMHD_REF_DIR})
set_tests_properties(planar-release.piston_ramp PROPERTIES
                     FIXTURES_REQUIRED "amhd_planar-release;amhd_lagrangian_reference")

# --- qualification: historical replay and the diagnostic matrix -------------
amhd_row_test(qualification pmhd_historical_deep 3600 amhd-planar-benchmark
              --role historical --mesh deep --cases PMHD01,PMHD02,PMHD03)
foreach(s hll1 hlld1 hll2 hlld2)
  amhd_row_test(qualification matrix_${s} 7200 amhd-planar-benchmark
                --role matrix --scheme ${s} --cases PMHD01,PMHD02,PMHD03)
endforeach()
amhd_row_test(qualification piston_matrix 7200 amhd-piston --role sudden-matrix)

# --- qualification: the experimental method hlld2+shock-layer ----------------
# hlld2 with the opt-in shock-layer flux correction (DECISIONS.md items 17-19).
# It is not a release candidate: its rows carry no release vote and live in
# this group.  The same four runs and the same frozen gates as hlld2 (row
# prefix "hlld2+shock-layer."), plus the diagnostic matrix.  The two bounded
# convergence-ratio rows are recorded as FAIL (item 19).
set(AMHD_CORRECTED hlld2+shock-layer)
amhd_row_test(qualification matrix_hlld2_shock_layer 7200 amhd-planar-benchmark
              --role matrix --scheme ${AMHD_CORRECTED} --cases PMHD01,PMHD02,PMHD03)
amhd_row_test(qualification pmhd_bounded_shock_layer 1800 amhd-planar-benchmark
              --role release --scheme ${AMHD_CORRECTED} --mesh bounded --cases PMHD01,PMHD02,PMHD03,PMHD04
              --expected-fail hlld2+shock-layer.PMHD01.bounded.convergence,hlld2+shock-layer.PMHD02.bounded.convergence)
amhd_row_test(qualification pmhd_deep_shock_layer 3600 amhd-planar-benchmark
              --role release --scheme ${AMHD_CORRECTED} --mesh deep --cases PMHD01,PMHD02,PMHD03)
amhd_row_test(qualification piston_sudden_shock_layer 3600 amhd-piston --role sudden --scheme ${AMHD_CORRECTED})
# The ramp reads the §9.3 Lagrangian reference written by the planar-release
# group of the SAME build tree.  It does not require that fixture: doing so
# would make `ctest -L qualification` start a new planar-release run and
# archive its results.  Run planar-release first (tests/run_review.sh does).
# Without a verified reference the ramp rows are SKIP and this group's
# receipt fails.  DEPENDS only orders the tests when both are selected.
amhd_row_test(qualification piston_ramp_shock_layer 3600 amhd-piston --role ramp --scheme ${AMHD_CORRECTED}
              --reference-dir ${AMHD_REF_DIR})
set_tests_properties(qualification.piston_ramp_shock_layer PROPERTIES
                     DEPENDS "${_ref_names};planar-release.lagrangian_sudden_verification")

# --- meridian: the magnetic ring (needs AMHD_SH, found above) ------------------
# The ring rows are judged against the result files of the independent
# cylindrical calculation.  Those files are written by the refinement ladder
# of reference/cylindrical (CTest fixture amhd_cyl_ladder), which therefore
# runs first; if the ladder is not built (AMHD_CYLINDRICAL_QUICK_TESTS) the
# files are absent and the ring rows that need them are SKIP, never PASS.
# The digest of the solar-disabled build comes from a second build tree
# (tests/ring_solar_off_digest.sh, fixture amhd_ring_solar_off).
set(_amhd_ring_ref ${CMAKE_BINARY_DIR}/reference/cylindrical/cylindrical_runs)
set(_amhd_ring_off ${CMAKE_BINARY_DIR}/ring-solar-off)
add_test(NAME meridian.ring_solar_off_build
         COMMAND ${AMHD_SH} ${CMAKE_CURRENT_SOURCE_DIR}/tests/ring_solar_off_digest.sh
                 ${CMAKE_COMMAND} ${CMAKE_CURRENT_SOURCE_DIR} ${_amhd_ring_off} ${_amhd_ring_off}.digest
                 "${CMAKE_BUILD_TYPE}" ${CMAKE_CXX_COMPILER})
set_tests_properties(meridian.ring_solar_off_build PROPERTIES
                     FIXTURES_SETUP amhd_ring_solar_off LABELS meridian TIMEOUT 3600)
amhd_row_test(meridian ring 28800 amhd-test-meridian-runs --only ring
              --ring-reference ${_amhd_ring_ref}/ladder_1024.txt
              --ring-reference-coarse ${_amhd_ring_ref}/ladder_512.txt
              --ring-reference-domain ${_amhd_ring_ref}/ladder_512_large.txt
              --ring-digest-expect ${_amhd_ring_off}.digest)
# Whether the ladder is built is read from the test list of its own
# directory.  `if(TEST <name>)` cannot answer this: it sees only the tests of
# the directory that asks, and the ladder tests belong to
# reference/cylindrical.  (Until 20 December 2026 that form was used here, the
# requirement was therefore never set, and `ctest -L meridian` in a fresh
# build tree left the ring rows SKIP; the formal run was not affected because
# tests/run_stage_a.sh runs the label `reference-ladder` first.)
get_property(_amhd_cyl_tests DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/reference/cylindrical PROPERTY TESTS)
if("amhd_reference_cylindrical.ladder_1024" IN_LIST _amhd_cyl_tests)
  set_tests_properties(meridian.ring PROPERTIES
                       FIXTURES_REQUIRED "amhd_meridian;amhd_cyl_ladder;amhd_ring_solar_off")
else()
  set_tests_properties(meridian.ring PROPERTIES FIXTURES_REQUIRED "amhd_meridian;amhd_ring_solar_off")
endif()

# --- solar: part 2, stage B (DECISIONS.md items 20, 30, 31, 35, 38 and 40) -------
# The inventory tests/expected/solar.txt lists 159 stage B rows: the 106 that
# the owner approved before any stage B code existed (item 30), the 17 of
# the shock-front switch, approved before any code of the switch existed
# (item 35), the 11 of the finer comparison of the cap, approved before
# any code of that comparison existed (item 38), and the 25 of the second
# reading of the front, approved before any code of it existed (item 40).
# Of those 25 the eight track.r2.* rows have a test (tracker-second,
# tracker-inclined) and the eleven cap.*.r2 rows are written by the scorer
# of the campaign (cap-campaign).  The other six were the rows incline.*
# of the test incline (item 31, reading af; item 42); they failed, and by
# item 44 the six rows wall.* of the tests wall-512x128 and wall-1024x256
# (item 31, reading ag) took their place in the inventory.  Rows whose
# test does not exist are MISSING and the receipt of this group fails.
# The group exists only with AMHD_SOLAR=ON, because every one of its
# tests needs the solar packs.
#
#   quiet-*    the quiet-state interface of design A, phase DP1a
#              (tests/test_solar_quiet.cpp), one CTest test per family so that
#              each has its own time limit and its own rows file;
#   inputs     initial data, heating and potential moments against the closed
#              forms of the reference R4 (tests/test_solar_inputs.cpp);
#   boundary   inflow, outflow, mirror equator (tests/test_solar_boundary.cpp);
#   cap-inputs-*  the deck of Appendix B1, the driver and the driven boundary
#              (tests/test_solar_cap_inputs.cpp);
#   material   a tagged block and a density contact against exact translation
#              (tests/test_solar_material.cpp);
#   tracker-*  the shock and contact tracker of the analysis library on the
#              manufactured field R3 (tests/test_solar_tracker.cpp);
#   pulse-*    the small pulse on both equilibria against the radial reference
#              R1, and the rows that share its runs (tests/test_solar_pulse.cpp);
#   columns    matched radial columns and lockstep (tests/test_solar_columns.cpp);
#   scope-*    the program amhd-run on the cap deck: run labels, no stage-flux
#              correction, and the build without the solar packs
#              (tests/test_solar_scope.cpp).
if(AMHD_SOLAR)
  amhd_group(solar)
  foreach(t quiet boundary columns)
    add_executable(amhd-test-solar-${t} tests/test_solar_${t}.cpp)
    target_link_libraries(amhd-test-solar-${t} PRIVATE amhd_test_support amhd_problems_solar amhd_solver amhd_common)
    amhd_target_options(amhd-test-solar-${t})
  endforeach()
  foreach(family preserved ledger restart tags donor audit gravity)
    amhd_row_test(solar quiet-${family} 7200 amhd-test-solar-quiet --only ${family})
  endforeach()
  # The input rows against the closed forms of the reference R4.
  add_executable(amhd-test-solar-inputs tests/test_solar_inputs.cpp)
  target_link_libraries(amhd-test-solar-inputs PRIVATE amhd_test_support amhd_problems_solar amhd_solver amhd_common
                        amhd_reference_solar)
  amhd_target_options(amhd-test-solar-inputs)
  amhd_row_test(solar inputs 3600 amhd-test-solar-inputs)
  amhd_row_test(solar boundary 3600 amhd-test-solar-boundary)
  # The cap input rows: the deck of Appendix B1, the driver against the
  # independent reference R2, and what the driven boundary delivers.  The
  # card is read from the proposal file itself.
  add_executable(amhd-test-solar-cap-inputs tests/test_solar_cap_inputs.cpp)
  target_link_libraries(amhd-test-solar-cap-inputs PRIVATE amhd_test_support amhd_solar_deck amhd_problems_solar amhd_solver
                        amhd_common amhd_reference_solar)
  amhd_target_options(amhd-test-solar-cap-inputs)
  foreach(family deck driver voltage)
    amhd_row_test(solar cap-inputs-${family} 3600 amhd-test-solar-cap-inputs --only ${family}
                  --proposal ${CMAKE_CURRENT_SOURCE_DIR}/AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md
                  --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples)
  endforeach()
  amhd_row_test(solar cap-inputs-boundary 28800 amhd-test-solar-cap-inputs --only boundary
                --proposal ${CMAKE_CURRENT_SOURCE_DIR}/AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md
                --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples)
  # The material rows: a tagged block in the quiet wind and a density contact
  # on the Cartesian slab.
  add_executable(amhd-test-solar-material tests/test_solar_material.cpp)
  target_link_libraries(amhd-test-solar-material PRIVATE amhd_test_support amhd_problems_solar amhd_solver amhd_common)
  amhd_target_options(amhd-test-solar-material)
  amhd_row_test(solar material 3600 amhd-test-solar-material)
  # The tracker rows: the read-only tracker of the analysis library against
  # the manufactured surfaces R3.  No solver runs.  The accuracy family takes
  # the cell means of 61 cuts on 512x128 and 1,024x256 (about ten minutes).
  add_executable(amhd-test-solar-tracker tests/test_solar_tracker.cpp)
  target_link_libraries(amhd-test-solar-tracker PRIVATE amhd_test_support amhd_analysis amhd_problems_solar amhd_solver amhd_common
                        amhd_reference_manufactured amhd_reference)
  amhd_target_options(amhd-test-solar-tracker)
  amhd_row_test(solar tracker-accuracy 7200 amhd-test-solar-tracker --only accuracy)
  foreach(family roots admission refused fault)
    amhd_row_test(solar tracker-${family} 3600 amhd-test-solar-tracker --only ${family})
  endforeach()
  # The second reading of the front (DECISIONS.md item 40, part C; item 31,
  # reading ae): a normal fitted over a fixed angle and the compression of the
  # ideal jump, against R3.  `second` is the fixture of the accuracy rows;
  # `inclined` is R3 with a front up to 56 degrees from the radial direction
  # on 512x128, 1,024x256 and 2,048x512 with two smearing widths, 13 cuts each
  # (78 fields, 26 of them on 2,048x512).
  amhd_row_test(solar tracker-second 7200 amhd-test-solar-tracker --only second)
  amhd_row_test(solar tracker-inclined 14400 amhd-test-solar-tracker --only inclined)
  # Part D of DECISIONS.md item 40 (item 31, reading af; approved by the
  # owner as item 42): a plane gas shock inclined to the columns, started
  # from a slab with a jump of 2,673.  Its six rows incline.* failed in the
  # development run of 25 December 2026 and left the inventory by item 44;
  # the record is item 42.  The program is still built, so that the
  # recorded result can be repeated by hand; it is NOT registered as a test.
  add_executable(amhd-test-solar-incline tests/test_solar_incline.cpp)
  target_link_libraries(amhd-test-solar-incline PRIVATE amhd_test_support amhd_solar_deck amhd_meridian_series amhd_analysis
                        amhd_reader)
  amhd_target_options(amhd-test-solar-incline)
  # The replacement of part D (DECISIONS.md item 44; item 31, reading ag): a
  # plane gas shock that leaves the reflecting equatorial plane, run by the
  # solver on 512x128 and 1,024x256 and read by the tracker of the cap run.
  # One CTest test per mesh, so that the two runs are made side by side:
  # about 13,700 and 27,400 steps to 11,160 s (estimated at 75 minutes and
  # 7.5 hours of one core), with time limits of six hours and one day.
  # wall-order runs no solver: it writes the diagnostics wall.order.* from
  # the rows of the other two.  The three are registered before the
  # campaign tests, whose list of predecessors takes every test of the group
  # registered above them; the scorer of the campaign reads the rows wall.*.
  add_executable(amhd-test-solar-wall tests/test_solar_wall.cpp)
  target_link_libraries(amhd-test-solar-wall PRIVATE amhd_test_support amhd_solar_deck amhd_meridian_series amhd_analysis
                        amhd_reader)
  amhd_target_options(amhd-test-solar-wall)
  amhd_row_test(solar wall-512x128 21600 amhd-test-solar-wall --only 512x128
                --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples)
  amhd_row_test(solar wall-1024x256 86400 amhd-test-solar-wall --only 1024x256
                --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples)
  amhd_row_test(solar wall-order 600 amhd-test-solar-wall --only order
                --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples)
  set_tests_properties(solar.wall-order PROPERTIES DEPENDS "solar.wall-512x128;solar.wall-1024x256")
  # The pulse rows against the radial reference R1 and the rows that share
  # their runs.  Each run family is one CTest test: two runs to 10,800 s on
  # each of 256x64, 512x128 and 1,024x256 (about two hours on one core), so
  # the time limit is eight hours.  The diagnostic rows pulse.difference.* are
  # written last, from the files the four run families leave behind.
  add_executable(amhd-test-solar-pulse tests/test_solar_pulse.cpp)
  target_include_directories(amhd-test-solar-pulse PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/reference/radial/tests)
  target_link_libraries(amhd-test-solar-pulse PRIVATE amhd_test_support amhd_problems_solar amhd_solver amhd_common
                        amhd_reference_radial amhd_reference_solar)
  amhd_target_options(amhd-test-solar-pulse)
  amhd_row_test(solar pulse-reference 3600 amhd-test-solar-pulse --only reference)
  amhd_row_test(solar pulse-energy 3600 amhd-test-solar-pulse --only energy)
  foreach(family wind-subtracted wind-plain hydrostatic-subtracted hydrostatic-plain)
    amhd_row_test(solar pulse-${family} 28800 amhd-test-solar-pulse --only ${family})
  endforeach()
  amhd_row_test(solar pulse-difference 600 amhd-test-solar-pulse --only difference)
  set_tests_properties(solar.pulse-difference PROPERTIES DEPENDS
                       "solar.pulse-wind-subtracted;solar.pulse-wind-plain;solar.pulse-hydrostatic-subtracted;solar.pulse-hydrostatic-plain")
  amhd_row_test(solar columns 3600 amhd-test-solar-columns)
  # The scope rows, judged on the program amhd-run as a user runs it
  # (tests/test_solar_scope.cpp).  scope.solar_disabled needs a second build
  # tree with the solar packs off: the fixture amhd_scope_solar_off makes it
  # (tests/scope_solar_off_build.sh builds amhd-run there and lists the
  # targets and tests of that tree).  Without the tree the row is SKIP.
  add_executable(amhd-test-solar-scope tests/test_solar_scope.cpp)
  target_link_libraries(amhd-test-solar-scope PRIVATE amhd_test_support amhd_common)
  amhd_target_options(amhd-test-solar-scope)
  set(_amhd_scope_off ${CMAKE_BINARY_DIR}/scope-solar-off)
  add_test(NAME solar.scope_solar_off_build
           COMMAND ${AMHD_SH} ${CMAKE_CURRENT_SOURCE_DIR}/tests/scope_solar_off_build.sh
                   ${CMAKE_COMMAND} ${CMAKE_CTEST_COMMAND} ${CMAKE_CURRENT_SOURCE_DIR} ${_amhd_scope_off}
                   "${CMAKE_BUILD_TYPE}" ${CMAKE_CXX_COMPILER})
  set_tests_properties(solar.scope_solar_off_build PROPERTIES
                       FIXTURES_SETUP amhd_scope_solar_off LABELS solar TIMEOUT 3600)
  amhd_row_test(solar scope-labels 1800 amhd-test-solar-scope --only labels
                --amhd-run $<TARGET_FILE:amhd-run> --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples)
  amhd_row_test(solar scope-disabled 1800 amhd-test-solar-scope --only disabled
                --amhd-run $<TARGET_FILE:amhd-run> --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples
                --solar-off-build ${_amhd_scope_off})
  set_tests_properties(solar.scope-disabled PROPERTIES FIXTURES_REQUIRED "amhd_solar;amhd_scope_solar_off")

  # The archive rows (tests/test_solar_archive.cpp): the series written by the
  # program amhd-run, read back through the standalone reader and replayed by
  # amhd-inspect; a run stopped and a run killed; a rejected state offered as
  # a cut.  The family `solver` runs the example deck to 1,800 s twice (once
  # as the program, once in the test).
  add_executable(amhd-test-solar-archive tests/test_solar_archive.cpp)
  target_link_libraries(amhd-test-solar-archive PRIVATE amhd_test_support amhd_solar_deck amhd_meridian_series
                        amhd_meridian_output amhd_reader)
  amhd_target_options(amhd-test-solar-archive)
  foreach(family solver epochs fault)
    amhd_row_test(solar archive-${family} 3600 amhd-test-solar-archive --only ${family}
                  --amhd-run $<TARGET_FILE:amhd-run> --amhd-inspect $<TARGET_FILE:amhd-inspect>
                  --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples)
  endforeach()

  # cap.restart.bitwise (tests/test_solar_restart.cpp; DECISIONS item 31,
  # reading x): a lockstep pair restored through the restart payload at a
  # checkpoint, between two outputs inside the pulse and after a rejected
  # attempt, against the uninterrupted pair.
  add_executable(amhd-test-solar-restart tests/test_solar_restart.cpp)
  target_link_libraries(amhd-test-solar-restart PRIVATE amhd_test_support amhd_solar_deck amhd_meridian_output)
  amhd_target_options(amhd-test-solar-restart)
  amhd_row_test(solar cap-restart 3600 amhd-test-solar-restart --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples)

  # The shock-front switch (tests/test_solar_switch.cpp; DECISIONS item 35,
  # item 31 readings aa and ab): the sensor against the test's own formula,
  # the two-wave faces and edges against the solvers hlld and hll, identity
  # and preservation, definition 2 of the Quirk test with its restart and the
  # fault control of definition 3, and the configuration.  One CTest test per
  # family; the families sensor, identity and configuration read the card.
  add_executable(amhd-test-solar-switch tests/test_solar_switch.cpp)
  target_link_libraries(amhd-test-solar-switch PRIVATE amhd_test_support amhd_solar_deck amhd_problems_solar amhd_solver
                        amhd_common)
  amhd_target_options(amhd-test-solar-switch)
  foreach(family sensor identity configuration)
    amhd_row_test(solar switch-${family} 3600 amhd-test-solar-switch --only ${family}
                  --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples)
  endforeach()
  foreach(family faces quirk)
    amhd_row_test(solar switch-${family} 3600 amhd-test-solar-switch --only ${family})
  endforeach()

  # The timing pilot of the cap campaign (tests/test_solar_pilot.cpp; DECISIONS
  # item 20, term 7; item 30; item 31, reading z): 200 accepted lockstep steps
  # of the localized comparison pair on 1,024x256 and one output, and the
  # projection of the cost of the run matrix.  Diagnostics only (cap.pilot.*).
  add_executable(amhd-test-solar-pilot tests/test_solar_pilot.cpp)
  target_link_libraries(amhd-test-solar-pilot PRIVATE amhd_test_support amhd_solar_deck amhd_meridian_series)
  amhd_target_options(amhd-test-solar-pilot)
  amhd_row_test(solar cap-pilot 3600 amhd-test-solar-pilot --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples)
  # A timing measurement: no other test of the same CTest invocation runs
  # beside it (DECISIONS item 31, addition to reading z).
  set_tests_properties(solar.cap-pilot PROPERTIES RUN_SERIAL TRUE)

  # The cap campaign (tests/test_solar_campaign.cpp; DECISIONS item 30, run
  # matrix and stop rule; item 31, reading y; item 35, the two control cases
  # without the switch; item 38, the case on 2,048x512 and its eleven rows).
  # The program writes the decks of the eighteen cases
  # (--write-decks) and scores the archives that amhd-run
  # published for them.  It runs no solver: the campaign itself takes many
  # core-hours and is made by tests/run_cap_campaign.sh into
  # AMHD_CAP_CAMPAIGN_DIR, started by the test solar.cap-campaign-run below.
  # Both tests come after every other test of the group, because their first
  # act is the stop rule: while a predecessor has no PASS row, or the timing
  # pilot is outside its budget, nothing is run, the 36 rows are SKIP and
  # nothing is read.
  set(AMHD_CAP_CAMPAIGN_DIR "${AMHD_RESULTS}/solar/campaign" CACHE PATH
      "Directory of the cap campaign runs that solar.cap-campaign scores")
  add_executable(amhd-test-solar-campaign tests/test_solar_campaign.cpp)
  target_link_libraries(amhd-test-solar-campaign PRIVATE amhd_test_support amhd_solar_deck amhd_analysis amhd_reader
                        amhd_reference_solar amhd_common)
  amhd_target_options(amhd-test-solar-campaign)
  # Every test of the group registered above runs before the campaign.  The
  # two tests of the group's fixture are left out: solar.begin runs first and
  # solar.receipt last because of the fixture, and naming solar.receipt here
  # would close a cycle (the receipt waits for every test that requires the
  # fixture, the campaign tests among them), which CTest refuses.
  get_property(_amhd_all_tests DIRECTORY PROPERTY TESTS)
  set(_amhd_solar_before_campaign "")
  foreach(_amhd_test ${_amhd_all_tests})
    if(_amhd_test MATCHES "^solar\\." AND NOT _amhd_test MATCHES "^solar\\.(begin|receipt)$")
      list(APPEND _amhd_solar_before_campaign ${_amhd_test})
    endif()
  endforeach()
  # The step that makes the campaign.  It applies the stop rule and the budget
  # rule of the timing pilot to the rows of the group; when a rule holds the
  # campaign back it runs nothing and passes, and the scorer writes SKIP rows.
  # The cases run one per processor of AMHD_CAP_CAMPAIGN_CORES (every run is
  # serial), so the time limit is ten days.
  set(AMHD_CAP_CAMPAIGN_CORES "0" CACHE STRING
      "Processor numbers, separated by commas, on which the cap campaign runs its cases (one serial case on each)")
  add_test(NAME solar.cap-campaign-run
           COMMAND amhd-test-solar-campaign --run --group-dir ${AMHD_RESULTS}/solar/current --group solar
                   --campaign ${AMHD_CAP_CAMPAIGN_DIR} --expected ${CMAKE_CURRENT_SOURCE_DIR}/tests/expected/solar.txt
                   --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples --amhd-run $<TARGET_FILE:amhd-run>
                   --script ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_cap_campaign.sh --cores ${AMHD_CAP_CAMPAIGN_CORES})
  set_tests_properties(solar.cap-campaign-run PROPERTIES FIXTURES_REQUIRED amhd_solar LABELS solar TIMEOUT 864000
                       DEPENDS "${_amhd_solar_before_campaign}")
  amhd_row_test(solar cap-campaign 14400 amhd-test-solar-campaign --campaign ${AMHD_CAP_CAMPAIGN_DIR}
                --expected ${CMAKE_CURRENT_SOURCE_DIR}/tests/expected/solar.txt
                --amhd-inspect $<TARGET_FILE:amhd-inspect>)
  set_tests_properties(solar.cap-campaign PROPERTIES DEPENDS "${_amhd_solar_before_campaign};solar.cap-campaign-run")
endif()

# --- analysis: supporting unit checks of the read-only analysis library ----------
# Counted checks without rows, outside every receipt group (like run2d below).
# region_map: the region code, validity and flags of every cell from a tracked
# cut built by hand (tests/test_region_map.cpp; expectations from the rules
# of amps_mhd/analysis/region_map.hpp).
add_executable(amhd-test-region-map tests/test_region_map.cpp)
target_link_libraries(amhd-test-region-map PRIVATE amhd_analysis)
target_include_directories(amhd-test-region-map PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
amhd_target_options(amhd-test-region-map)
add_test(NAME analysis.region_map COMMAND amhd-test-region-map)
set_tests_properties(analysis.region_map PROPERTIES LABELS analysis TIMEOUT 300)
# cap_metrics: the measures of a driven cap (centre angles, the fixed-angle
# stencil, sheath inventories, the scored sample, differences of two samples,
# and the rates and balance of the moving sheath volume) from closed forms
# and hand-computed numbers (tests/test_cap_metrics.cpp; expectations from
# the rules of amps_mhd/analysis/cap_metrics.hpp, written by an engineer who
# did not write the module).
add_executable(amhd-test-cap-metrics tests/test_cap_metrics.cpp)
target_link_libraries(amhd-test-cap-metrics PRIVATE amhd_analysis)
target_include_directories(amhd-test-cap-metrics PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
amhd_target_options(amhd-test-cap-metrics)
add_test(NAME analysis.cap_metrics COMMAND amhd-test-cap-metrics)
set_tests_properties(analysis.cap_metrics PROPERTIES LABELS analysis TIMEOUT 300)

# --- run2d: the two-dimensional path of amhd-run (stage A) ----------------------
# Deck refusals, the manifest entry for the class of the initial data, the
# restart payload `amhd-restart-1` and stop-and-resume of the program
# (tests/test_run_meridian.cpp).  This label is NOT a receipt group: it has no
# inventory under tests/expected, writes no rows, and takes no part in any
# receipt.  The rows proposed for a later approved inventory are the check
# names the program prints.
#
# The label and the test names must not contain `meridian`: `ctest -L` and
# `ctest -R` take regular expressions, so `ctest -L meridian` would select
# such a label together with the receipt group of that name.
add_executable(amhd-test-run-meridian tests/test_run_meridian.cpp)
target_include_directories(amhd-test-run-meridian PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/apps)
target_link_libraries(amhd-test-run-meridian PRIVATE amhd_meridian_output amhd_problems)
# One check expects what amhd-run does with the token `solar-cap-1`, which
# depends on whether the solar packs are built.
target_compile_definitions(amhd-test-run-meridian PRIVATE AMHD_SOLAR_ENABLED=$<BOOL:${AMHD_SOLAR}>)
amhd_target_options(amhd-test-run-meridian)
foreach(family deck manifest restart payload examples)
  add_test(NAME run2d.${family}
           COMMAND amhd-test-run-meridian --amhd-run $<TARGET_FILE:amhd-run>
                   --examples ${CMAKE_CURRENT_SOURCE_DIR}/examples
                   --scratch ${CMAKE_BINARY_DIR}/run2d-scratch --only ${family})
  set_tests_properties(run2d.${family} PROPERTIES LABELS run2d TIMEOUT 600)
endforeach()
