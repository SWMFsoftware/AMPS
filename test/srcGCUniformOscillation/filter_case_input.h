// Parse the runtime document before geometry registration. Particle boundary
// and sphere permittivity belong to the material block, filtering to ECSIM.
// A named SW-1 case owns the sphere geometry selection independently of both.
#pragma once
#include "ecsim/amr_policy_input.h"
#include "ecsim/filter_input.h"
#include "ecsim/linear_solver_input.h"
#include "ecsim/sphere_material_input.h"

namespace ApplicationScreen {
namespace SF=PIC::FieldSolver::Electromagnetic::ECSIM::SpatialFilter;
namespace SphereInput=PIC::FieldSolver::Electromagnetic::ECSIM::SphereMaterial;
namespace AMRInput=PIC::FieldSolver::Electromagnetic::ECSIM::AMRPolicies;

inline bool ReadScreenInput(const std::string& path,const std::string& name,
                            SF::Settings& filterSelection,bool& hasFilter,bool& hasMaterial) {
  namespace In=AMPS::Input;
  // Solver options have a separate versioned broadcast. This packet
  // carries filter, material, sphere geometry and AMR selection.
  int wire[]{0,0,0,0,0,0,0,-1,0,0};
  namespace SolverInput=PIC::FieldSolver::Electromagnetic::ECSIM::SolverConfig;
  SolverInput::LinearSolverInput solverOptions;
  bool solverSpecified=false;
  SphereInput::Settings material;
  AMRInput::Settings amr;
  int valid=1;
  if (PIC::ThisThread==0) {
    In::Document doc;
    In::Block selected;
    auto status=In::ParseFile(path,&doc);
    const In::Block* options=&doc.root;
    if (status.ok() && !name.empty()) {
      if (doc.root.blocks.size()!=1 || doc.root.blocks.front().Label()!="application: sw1")
        status=In::Status::Error(path+": expected one #begin application: sw1 block");
      if (status.ok()) status=In::ResolveCase(doc.root.blocks.front(),name,&selected);
      options=&selected;
      if (status.ok() && (selected.assignments.size()!=1 || !selected.Find("body")))
        status=In::ErrorAt(selected.begin,"SW-1 case requires body = none or sphere");
      if (status.ok()) {
        const auto& body=*selected.Find("body");
        if (body.value!="none" && body.value!="sphere")
          status=In::ErrorAt(body.where,"expected body = none or sphere",body.text);
        else wire[2]=body.value=="sphere";
      }
    }
    if (status.ok() && options->blocks.empty()) status=In::Status::Error(path+": expected an ECSIM or sphere material block");
    for (const auto& child:options->blocks) {
      if (!status.ok()) break;
      if (child.Label()=="field_solver: ecsim") {
        status=SF::ParseBlock(child,filterSelection);
        wire[6]=1;
      }
      else if (child.Label()=="linear_solver: ecsim") {
        status=solverSpecified ? In::ErrorAt(child.begin,"duplicate ECSIM linear solver block") :
                                SolverInput::ParseLinearSolverBlock(child,solverOptions);
        solverSpecified=true;
      }
      else if (child.Label()=="material: sphere") {
        status=SphereInput::ParseBlock(child,material);
        wire[3]=1;
      } else if (child.Label()=="amr: ecsim") {
        status=wire[9] ? In::ErrorAt(child.begin,"duplicate ECSIM AMR block") : AMRInput::ParseBlock(child,amr);
        wire[9]=1;
      } else status=In::ErrorAt(child.begin,"unknown SW-1 runtime block '"+child.Label()+"'");
    }
    if (status.ok() && !name.empty() && wire[3] && !wire[2])
      status=In::ErrorAt(selected.begin,"sphere material requires body = sphere in this case");
    if (!status.ok()) {
      std::fprintf(stderr,"%s\n",status.message.c_str());
      std::fflush(stderr);
      valid=0;
    }
    wire[0]=static_cast<int>(filterSelection.kind);
    wire[1]=static_cast<int>(filterSelection.axis);
    wire[4]=static_cast<int>(material.particleBoundary);
    wire[8]=static_cast<int>(material.particleGeometry);
  }
  MPI_Bcast(&valid,1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if (!valid) exit(__LINE__,__FILE__,"application screen: invalid runtime input");
  MPI_Bcast(wire,10,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  if (wire[9]) {
    AMRInput::BroadcastSettings(amr);
    AMRInput::Configure(amr);
  }
  SolverInput::BroadcastLinearSolverInput(solverOptions);
  SolverInput::ApplyLinearSolverInput(solverOptions);
  hasFilter=wire[6]!=0;
  filterSelection={static_cast<SF::Kind>(wire[0]),static_cast<SF::Axis>(wire[1])};
  hasMaterial=wire[3]!=0;
  if (hasMaterial) {
    MPI_Bcast(&material.relativePermittivity,1,MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);
    namespace Boundary=PIC::FieldSolver::Electromagnetic::ECSIM::SphereParticleBoundary;
    material.particleBoundary=static_cast<Boundary::Policy>(wire[4]);
    material.particleGeometry=static_cast<Boundary::GeometryModel>(wire[8]);
#ifndef AMPS_SW1_PURE_ORBIT
    // The ordinary guiding-centre screen uses a tally callback. The
    // full-orbit screen delegates disposition to the sphere library.
    if (material.particleGeometry!=Boundary::GeometryModel::Trajectory ||
        material.particleBoundary==Boundary::Policy::Reflect)
      exit(__LINE__,__FILE__,"application screen: sphere geometry and reflection require the full-orbit build");
#endif
    SphereInput::Configure(material);
  }
  return wire[2]!=0;
}
}
