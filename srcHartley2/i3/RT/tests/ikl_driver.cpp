// Prints the AMPS H_LYA_IKL2020 photon rate (resonance_fluorescence.cpp, unchanged) on a velocity grid for the case
// conditions given on the command line: distance_au flux_cm2 v0_km_s v1_km_s dv_km_s. Used by test T8b of
// test_rt_full.py (2026-12-26; this file sits next to it) to compare the Python port in rt_physics_data.ikl2020_rate with the C++ code.
#include <cstdio>
#include <cstdlib>
#include "resonance_fluorescence.h"
namespace RF = AMPS::ResonanceFluorescence;
int main(int argc, char **argv) {
  if (argc != 6) return 2;
  const double au = 1.495978707e11, d = atof(argv[1]) * au, f = atof(argv[2]) * 1e4;
  for (double v = atof(argv[3]); v <= atof(argv[4]) + 1e-9; v += atof(argv[5])) {
    const RF::Conditions c = {v * 1e3, d, f, 0.0, 0.0};
    const RF::Result r = RF::Evaluate(RF::Model::HydrogenLymanAlphaIKL2020, c);
    printf("%.3f %.17e %d\n", v, r.photonRateS1, (int)(r.status == RF::Status::Ok));
  }
  return 0;
}
