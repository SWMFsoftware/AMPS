#include "pic.h"
#include "constants.h"
#include "meshAMRcutcell.h"
#include "cCutBlockSet.h"
#include "meshAMRgeneric.h"
#include "LinearSystemCornerNode.h"
#include "linear_solver_wrapper_c.h"

#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>

// The application and the linked wind regression currently share a single
// mesh, launch, and reservoir adapter. Including it here also keeps both
// clients on the same ECSIM advance and the same analytic surface callback.
// The two local selectors omit guiding-centre test branches and expose the
// existing solver interface to the shared adapter. They do not configure
// production PIC kernels. The compile deck selects the full-orbit kernels.
#define AMPS_SW1_PURE_ORBIT 1
#define GCV05_ECSIM_SOLVER_API 1
#include "test/srcGCUniformOscillation/application_screen.h"
#include "test/srcGCUniformOscillation/fo_sparse_current.h"
#include "test/srcGCUniformOscillation/bounded_wind_comparison.h"

int main(int argc, char** argv) {
  if (argc == 2 && (std::strcmp(argv[1], "--help") == 0 ||
                   std::strcmp(argv[1], "-h") == 0)) {
    std::puts("Usage: amps -i lunar-wind.in");
    return 0;
  }
  PIC::InitMPI();
  // The AMPS runtime receives a relative diagnostic directory from the
  // compile deck. Rank zero creates it before any rank enters the loader.
  int outputReady = 1;
  if (PIC::ThisThread == 0) {
    std::error_code error;
    std::filesystem::create_directories("PT/plots", error);
    if (error) {
      std::fprintf(stderr, "Cannot prepare PT/plots (%s)\n", error.message().c_str());
      outputReady = 0;
    }
  }
  MPI_Bcast(&outputReady, 1, MPI_INT, 0, MPI_GLOBAL_COMMUNICATOR);
  if (!outputReady) {
    MPI_Finalize();
    return 2;
  }
  return BoundedWindComparison::Run(argc, argv, true);
}
