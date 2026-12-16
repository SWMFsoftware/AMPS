# Include the configured build's ordinary compiler, preprocessor and linker
# settings. This fragment never reconfigures the checkout or changes its dt.
# Sources are compiled as C++ with $(CC); the executable is linked with the
# application's configured driver $(AMPSLINKER), the same one that links amps.
# The static AMPS archive can pull the Fortran SHARE solver into the fixture,
# so a direct C++ link would lack the Fortran runtime.
include Makefile

.PHONY: native-field-line-fixture native-field-line-fixture-serial
native-field-line-fixture:
	$(CC) $(SEARCH_C) -std=c++17 -O0 -c "$${AMPS_NATIVE_TEST_REPO}/src/test/tests/pic/field_line/native_geometry.cpp" -o "$${AMPS_NATIVE_TEST_OUTPUT}.o"
	$(AMPSLINKER) -o "$${AMPS_NATIVE_TEST_OUTPUT}" "$${AMPS_NATIVE_TEST_OUTPUT}.o" $(WSD)/libAMPS.a $(CPPLIB) $(AMPSLINKLIB) $(EXTRALINKEROPTIONS)

# The adapter executable is deliberately a different target and test identity.
# A successful serial dependency test never supplies an MPI qualification gate.
native-field-line-fixture-serial:
	$(CC) $(SEARCH_C) -std=c++17 -O0 -c "$${AMPS_NATIVE_TEST_REPO}/src/test/tests/pic/field_line/native_geometry.cpp" -o "$${AMPS_NATIVE_TEST_OUTPUT}.o"
	$(CC) $(SEARCH_C) -std=c++17 -O0 -c "$${AMPS_NATIVE_TEST_REPO}/src/test/tests/pic/field_line/serial_mpi_dependency.cpp" -o "$${AMPS_NATIVE_TEST_OUTPUT}.serial_mpi_dependency.o"
	$(AMPSLINKER) -o "$${AMPS_NATIVE_TEST_OUTPUT}" "$${AMPS_NATIVE_TEST_OUTPUT}.o" "$${AMPS_NATIVE_TEST_OUTPUT}.serial_mpi_dependency.o" $(WSD)/libAMPS.a $(CPPLIB) $(AMPSLINKLIB) $(EXTRALINKEROPTIONS)
