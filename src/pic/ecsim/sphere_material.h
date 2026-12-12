#pragma once
#include <string>
#include "sphere_particle_boundary.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SphereMaterial {
// Static isotropic relative permittivity *inside* the absorbing sphere:
// eps_r = epsilon_inside / epsilon_0 in SI, or D = eps_r E in Gaussian
// units. Weight, charge sign, and absorption refer to free charge and are
// independent of eps_r. Leaving this API unused gives eps_r=1 everywhere.
//
// An application may parse its material: sphere block with ParseBlock()
// (sphere_material_input.h) or use the material-only collective reader.
// Call Configure collectively after InitMPI and before Init_IC/BuildMatrix.
// The present Maxwell matrix assumes unity throughout the domain. A valid
// positive contrast can be represented as input, but attempting to use it
// with this operator must stop before it can produce a homogeneous answer.
struct Settings {
  double relativePermittivity=1.;
  SphereParticleBoundary::Policy particleBoundary=SphereParticleBoundary::Policy::Absorb;
  SphereParticleBoundary::GeometryModel particleGeometry=SphereParticleBoundary::GeometryModel::Trajectory;
};
Settings ReadInputFile(const std::string& path);
void Configure(const Settings& settings);
double RelativePermittivity();
void RequireMaxwellSupport();
}
