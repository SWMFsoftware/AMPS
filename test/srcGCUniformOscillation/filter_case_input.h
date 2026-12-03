// Named SW-1 runtime fixtures. Geometry belongs to the application and is
// installed before mesh->init(); filter type and seam axis belong to ECSIM.
#pragma once
#include "ecsim/filter_input.h"

namespace ApplicationScreen {
namespace SF=PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter;

// Use the same named overlay as the Table sphere-drag and I3 tests. File
// inclusion, case names and inherited settings all follow the AMPS grammar.
// The existing single-block -i FILE interface still uses SF::ReadInputFile.
inline bool ReadFilterCase(const std::string& path,const std::string& name,SF::Settings& filterSelection) {
  namespace In=AMPS::Input;
  int settings[3]{}; // library kind, Cartesian seam normal, sphere present
  int valid=1;
  if (PIC::ThisThread==0) {
    In::Document doc;
    In::Block selected;
    auto status=In::ParseFile(path,&doc);
    if (status.ok()) status=In::RequireNoAssignments(doc.root);
    if (status.ok() && (doc.root.blocks.size()!=1 || doc.root.blocks.front().Label()!="application: sw1"))
      status=In::Status::Error(path+": expected one #begin application: sw1 block");
    if (status.ok()) status=In::ResolveCase(doc.root.blocks.front(),name,&selected);
    if (status.ok() && (selected.assignments.size()!=1 || !selected.Find("body") || selected.blocks.size()!=1))
      status=In::ErrorAt(selected.begin,"SW-1 case requires body = none or sphere and one ECSIM block");
    if (status.ok()) {
      const auto& body=*selected.Find("body");
      if (body.value!="none" && body.value!="sphere")
        status=In::ErrorAt(body.where,"expected body = none or sphere",body.text);
      else settings[2]=body.value=="sphere";
    }
    if (status.ok()) status=SF::ParseBlock(selected.blocks.front(),filterSelection);
    if (!status.ok()) {
      std::fprintf(stderr,"%s\n",status.message.c_str());
      std::fflush(stderr);
      valid=0;
    }
    settings[0]=static_cast<int>(filterSelection.kind);
    settings[1]=static_cast<int>(filterSelection.axis);
  }
  MPI_Bcast(&valid,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if (!valid) exit(__LINE__,__FILE__,"application screen: invalid named filter case");
  MPI_Bcast(settings,3,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  filterSelection={static_cast<SF::Kind>(settings[0]),static_cast<SF::Axis>(settings[1])};
  return settings[2]!=0;
}
}
