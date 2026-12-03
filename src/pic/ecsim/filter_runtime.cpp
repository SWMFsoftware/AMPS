// Parse the generic AMPS grammar before including pic.h. The standalone
// library and the input owner can also be tested without linking PIC/MPI.
#include "filter_input.h"
#include "../pic.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter {

Settings ReadInputFile(const std::string& path) {
  namespace In=AMPS::Input;
  Settings settings;
  int wire[2]{};
  std::string error;
  if (ThisThread==0) {
    In::Document doc;
    auto status=In::ParseFile(path,&doc);
    // This convenience loader owns the whole filter-only document. An
    // application with a larger document dispatches its already parsed
    // field_solver block to ParseBlock instead of reparsing its file.
    if (status.ok() && doc.root.blocks.size()!=1)
      status=In::Status::Error(path+": expected exactly one field_solver: ecsim block");
    if (status.ok()) status=ParseBlock(doc.root.blocks.front(),settings);
    if (!status.ok()) error=status.message;
    wire[0]=static_cast<int>(settings.kind);
    wire[1]=static_cast<int>(settings.axis);
  }
  // All ranks take the same failure branch before starting the solver.
  // Rank zero reports the precise include path and line even on filesystems
  // shared only by the submitting rank.
  int failed=!error.empty();
  MPI_Bcast(&failed,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if (failed) {
    if (ThisThread==0) { std::fprintf(stderr,"%s\n",error.c_str()); std::fflush(stderr); }
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    exit(__LINE__,__FILE__,"ECSIM spatial filter: invalid runtime input");
  }
  MPI_Bcast(wire,2,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  return {static_cast<Kind>(wire[0]),static_cast<Axis>(wire[1])};
}
}
