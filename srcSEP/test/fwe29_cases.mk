# Standalone build of the five FWE29 ledger preparations. Use an out-of-tree
# object directory so strict and instrumented objects never enter the same link.
SRCSEP := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))..
ROOT := $(abspath $(SRCSEP)/..)
VPATH := $(SRCSEP)/test:$(SRCSEP)/util:$(ROOT)/src/models/sep_common
CXXFLAGS := -std=c++11 -Wall -Wextra -Wpedantic -Werror -O2 -g -I$(ROOT) -I$(SRCSEP)/util -MMD -MP
ifeq ($(MODE),sanitized)
CXXFLAGS += -O1 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -fno-pie
LDFLAGS += -fsanitize=address,undefined -no-pie
else ifneq ($(MODE),strict)
$(error MODE must be strict or sanitized)
endif
ifeq ($(strip $(OUT)),)
$(error OUT must point to a build directory)
endif
# These are the production WKB, focused-transport and collision kernels and the
# assembled A5 transaction used by the other A5 fixtures.
COMMON := sep_a5_chronology sep_a5_chronology_geometry sep_a5_material_map \
  sep_focused_transport_core sep_material_tube_kinematics sep_polarized_wkb_transport \
  sep_exact_nonnegative_sum sep_polarized_wave_state sep_finite_wave_a5_migration \
  sep_finite_wave_a4_engine sep_finite_wave_jump sep_finite_wave_harness \
  sep_finite_wave_reference sep_resonant_collision sep_transport_common
OBJECTS := $(addprefix $(OUT)/,$(addsuffix .o,$(COMMON)))
CASES := fwe29_expansion fwe29_supply fwe29_p1 fwe29_l1x sep_a5_chronology_l1x_probe
CASE_OBJECTS := $(addprefix $(OUT)/,$(addsuffix .o,$(CASES) test_fwe29_cases))
.PHONY: all common
all: $(OUT)/fwe29
common: $(OBJECTS)
$(OUT)/fwe29: $(OBJECTS) $(CASE_OBJECTS)
	$(CXX) $(LDFLAGS) $^ -o $@
$(OUT)/%.o: %.cpp
	@mkdir -p $(OUT)
	$(CXX) $(CXXFLAGS) -c $< -o $@
-include $(wildcard $(OUT)/*.d)
