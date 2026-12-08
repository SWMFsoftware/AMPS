# The frozen-background engine needs only these A4 collision objects.
include srcSEP/test/fwe29_cases.mk
FWE26_OBJECTS := fwe26_engine fwe26_shard_main sep_finite_wave_a5_reference sep_finite_wave_a5_reference_checks sep_finite_wave_a4_engine sep_finite_wave_jump sep_finite_wave_harness sep_resonant_collision sep_transport_common
$(OUT)/fwe26: $(addprefix $(OUT)/,$(addsuffix .o,$(FWE26_OBJECTS))) srcSEP/test/fwe26_binary_record.py srcSEP/test/fwe26_cases.mk
	$(CXX) $(LDFLAGS) $(filter %.o,$^) -o $@
	python3 -B srcSEP/test/fwe26_binary_record.py "$@" "$(MODE)" "$(CXX)" "$(CXXFLAGS)" "$(LDFLAGS)" $(filter %.o,$^)
