#pragma once

// Run through PIC::TimeStep and the selected bounded Maxwell dispatch on
// an actual AMPS octree. No particles are created. The analytic source
// is a single Cartesian line segment of represented charge +/-1 followed
// by eight steps with no external current. All units are Gaussian NORM.

#include "ecsim/bounded_composite_nodal.h"

namespace FullOrbitB1Pulse {
using namespace ApplicationScreen;
namespace Boundary=FS::BoundedCompositeNodal;

void SplitCentredBlocks() {
  const double width=blockCells[0]*h;
  for(double z=8.+width/2;z<24.;z+=width)
    for(double y=8.+width/2;y<24.;y+=width)
      for(double x=8.+width/2;x<24.;x+=width) {
        double point[]{x,y,z};
        auto* leaf=PIC::Mesh::mesh->findTreeNode(point);
        Check(leaf && leaf->xmax[0]-leaf->xmin[0]==width &&
              PIC::Mesh::mesh->splitTreeNode(leaf),"B1 AMR patch could not be placed");
      }
  PIC::Mesh::mesh->CreateBottomBranchNodeList(PIC::Mesh::mesh->rootTree);
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==7,"usage: --fo-b1-pulse native|composite uniform|central face|edge|entry +/-1 0.125|0.0625 none|cross|hanging|impulse|lift");
  const std::string method=argv[1],geometry=argv[2],path=argv[3],fault=argv[6];
  const double sign=std::stod(argv[4]),step=std::stod(argv[5]);
  Check((method=="native" || method=="composite") && (geometry=="uniform" || geometry=="central") &&
        (path=="face" || path=="edge" || path=="entry") &&
        (sign==1. || sign==-1.) && (step==.125 || step==.0625) &&
        (fault=="none" || fault=="cross" || fault=="impulse" || fault=="lift" ||
         (fault=="hanging" && geometry=="central" && path=="face")),
        "B1 invalid linked fixture");
  Check(blockCells==Index{2,2,2} && !periodicScreen,
        "B1 requires 2-cubed nonperiodic blocks");
  if(geometry=="central") BeforeScreenOwnership=SplitCentredBlocks;
  FS::AMRPolicies::Settings amr;
  amr.weight=FS::AMRPolicies::Weight::Conservative;
  FS::AMRPolicies::Configure(amr);
  // Use a nonzero affine scalar lift as an additional wall witness. Its
  // curl is zero, so the independent pulse solution remains the same in
  // perturbation variables.
  const Vec boost{.125,-.0625,.03125};
  FullOrbitSparse::Initialize("rest",{8,8,8},4.,step,FullOrbitSparse::DiagnosticDomain::PinnedFace,
      +[](){b0=0.;flow={};electric={.125,-.0625,.03125};SetFields();},1.,0,
      +[](Block*){return 1.;});
  FS::corrCoeff=0.;
  FS::LinearSolverSettings.Preconditioner=FS::LinearSolverPreconditioner::None;
  FS::LinearSolverSettings.MaxIterPerCall=60;
  FS::LinearSolverSettings.MaxRestarts=4;
  FS::setParticle_BC=nullptr;
  PIC::Mover::RequireECSIMFullOrbitMover();
  Boundary::PulseSpecification test{};
  test.start=path=="face" ? Vec{6.25,16.5,16.375} : path=="edge" ?
             Vec{6.5,24.75,22.25} : Vec{0.,16.75,17.125};
  test.finish=path=="face" ? Vec{8.625,17.125,16.625} : path=="edge" ?
              Vec{9.,23.,23.25} : Vec{3.,17.5,17.875};
  test.sign=sign;
  test.coarseCount=8;
  test.fault=fault.c_str();
  Boundary::EnablePrescribedPulse({boost,Vec{},Vec{},Boundary::Current::Laboratory,false},
                                  method=="native",test);
  for(int i=0;i<9;++i) PIC::TimeStep();
  Check(Boundary::LastStep().step==9 && Boundary::LastStep().pushed==0,
        "B1 did not complete nine vacuum steps");
  MPI_Finalize();
  return 0;
}
}
