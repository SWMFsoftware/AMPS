# Compile the fixture as C++ and link through the application's configured
# driver. The static AMPS archive can pull the Fortran SHARE solver into
# either fixture, so direct C++ linking would lose the MPI/Fortran runtimes.
include Makefile
.PHONY: native-standalone-integration
native-standalone-integration:
	$(CC) $(SEARCH_C) -std=c++17 -O0 -c "$${AMPS_INTEGRATION_REPO}/srcSEP/test/native_standalone_integration.cpp" -o "$${AMPS_INTEGRATION_OUTPUT}.o"
	$(AMPSLINKER) -o "$${AMPS_INTEGRATION_OUTPUT}" "$${AMPS_INTEGRATION_OUTPUT}.o" $(WSD)/libAMPS.a $(CPPLIB) $(AMPSLINKLIB) $(EXTRALINKEROPTIONS)

# The same archive, PIC ABI and real MPI library as the production consumer.
# Only operator fixtures live in this executable; no alternative physics or
# replacement MPI implementation is linked to make a qualification gate pass.
.PHONY: native-checkpoint-operators
native-checkpoint-operators:
	$(CC) $(SEARCH_C) -std=c++17 -O0 -c "$${AMPS_INTEGRATION_REPO}/srcSEP/test/native_checkpoint_operators.cpp" -o "$${AMPS_INTEGRATION_OUTPUT}.o"
	$(AMPSLINKER) -o "$${AMPS_INTEGRATION_OUTPUT}" "$${AMPS_INTEGRATION_OUTPUT}.o" $(WSD)/libAMPS.a $(CPPLIB) $(AMPSLINKLIB) $(EXTRALINKEROPTIONS)
