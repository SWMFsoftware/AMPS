include srcSEP/test/fwe29_cases.mk
FWE30_OBJECTS := $(addprefix $(OUT)/,fwe29_p1.o fwe30_engine.o fwe30_shard_main.o)
$(OUT)/fwe30: $(OBJECTS) $(FWE30_OBJECTS)
	$(CXX) $(LDFLAGS) $^ -o $@
