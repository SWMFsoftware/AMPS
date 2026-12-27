# cmake/RunLagrangianReference.cmake -- run one level of the independent
# Lagrangian piston reference (§9.3 items 1-2) for the ramped piston.
# Output: ${OUT_DIR}/ramp_${LEVEL}_dt${DT_FACTOR}.txt.  An existing output is
# never overwritten: it is renamed with a timestamp suffix first.
foreach(v EXE OUT_DIR LEVEL DT_FACTOR)
  if(NOT DEFINED ${v})
    message(FATAL_ERROR "${v} not set")
  endif()
endforeach()
file(MAKE_DIRECTORY "${OUT_DIR}")
set(out "${OUT_DIR}/ramp_${LEVEL}_dt${DT_FACTOR}.txt")
string(TIMESTAMP stamp "%Y%m%dT%H%M%S")
if(EXISTS "${out}")
  file(RENAME "${out}" "${out}.previous-${stamp}")
endif()
# A partial file left by an interrupted run is kept (renamed) for diagnosis;
# it would otherwise make the program refuse to write its output.
if(EXISTS "${out}.partial")
  file(RENAME "${out}.partial" "${out}.interrupted-${stamp}")
endif()
execute_process(COMMAND "${EXE}" --intervals-per-2e9 ${LEVEL} --dt-factor ${DT_FACTOR}
                        --ramp-s 40 --t-end 180 --output "${out}.partial"
                RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "reference run failed with status ${rc}")
endif()
file(RENAME "${out}.partial" "${out}")
message(STATUS "reference written to ${out}")
