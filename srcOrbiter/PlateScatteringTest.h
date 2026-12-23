#ifndef AMPS_ORBITER_PLATE_SCATTERING_TEST_H
#define AMPS_ORBITER_PLATE_SCATTERING_TEST_H

#include "Orbiter.h"

#if _ORBITER_PLATE_SCATTERING_TEST_ == _PIC_MODE_ON_
#include <string>
#include "../models/surface/SurfaceBeam.h"

namespace Orbiter::PlateScatteringTest {
  using WallCallback=decltype(PIC::Mover::ProcessTriangleCutFaceIntersection);
  bool ParseOption(const std::string& option,int argc,char **argv,int& index,bool& error);
  void SetRunParameters(double angleDegrees,int sampleCount,int randomSeed);
  Surface::Beam::Incident ResolveBeam(const double *velocity,double angleDegrees);
  void ConfigureBeam();
  void Run(WallCallback productionWall);
}
#endif

#endif
