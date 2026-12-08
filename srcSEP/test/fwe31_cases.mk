# Reuse the same native-kernel source list and strict/ASan compilation flags
# as FWE29. This target links only the FWE31 groups and their shared probes.
include srcSEP/test/fwe29_cases.mk
FWE31_CASES := fwe31_replay fwe31_transitions fwe31_x1 fwe31_exact_cuts fwe31_image fwe29_expansion fwe29_p1 \
 sep_a5_chronology_x1_probe sep_finite_wave_a5_simulator test_fwe31_cases
$(OUT)/fwe31: $(OBJECTS) $(addprefix $(OUT)/,$(addsuffix .o,$(FWE31_CASES)))
	$(CXX) $(LDFLAGS) $^ -o $@

# K9 draws a new exponential at a material cut. Reuse the nominal evaluator,
# transport, and comparator. Only the compiled shared-cell engine is replaced.
$(OUT)/fwe31-k9: $(filter-out $(OUT)/sep_finite_wave_a4_engine.o,$(OBJECTS)) $(addprefix $(OUT)/,$(addsuffix .o,$(FWE31_CASES))) $(OUT)/k9.o
	$(CXX) $(LDFLAGS) $^ -o $@
$(OUT)/k9.o: $(OUT)/k9.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

ifneq ($(strip $(FWE31_MUTATION_DIR)),)
$(FWE31_MUTATION_DIR)/fwe31-control: $(filter-out $(OUT)/sep_finite_wave_a4_engine.o,$(OBJECTS)) $(addprefix $(OUT)/,$(addsuffix .o,$(FWE31_CASES))) $(FWE31_MUTATION_DIR)/altered_engine.o
	$(CXX) $(LDFLAGS) $^ -o $@
$(FWE31_MUTATION_DIR)/altered_engine.o: $(FWE31_MUTATION_DIR)/altered_engine.cpp
	$(CXX) $(CXXFLAGS) -c $< -o $@
endif
