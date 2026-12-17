// External comparison driver, built with SPARTA's serial library and its MPI
// stubs only. No AMPS sampler or duplicate collision formula is linked here.
// See partial_cll_plate.py for the matching input files and units.
#include <mpi.h>
#include "sparta.h"
#include "input.h"
#include "surf.h"
#include "surf_collide_cll.h"
#include "update.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
void sample(SPARTA_NS::SPARTA& solver) {
  // SPARTA owns the species list, SI constants, wall parser and RNG. Keep the
  // beam specification separate so the inputs read back from the solver can
  // be checked against the kT (J), mass (kg) and dimensionless coefficients.
  solver.input->file();
  std::ifstream beam("beam.txt");
  int samples;
  double speed,mass,kT,alpha,eccentricity;
  std::string angle;
  if (!(beam>>samples>>speed>>angle>>mass>>kT>>alpha>>eccentricity) ||
      samples<=0 || !(speed>0 && mass>0 && kT>0) || solver.particle->nspecies!=1 ||
      solver.surf->nsc!=1) throw std::runtime_error("Invalid beam or solver configuration");

  auto* wall=dynamic_cast<SPARTA_NS::SurfCollideCLL*>(solver.surf->sc[0]);
  if (!wall) throw std::runtime_error("Expected SPARTA CPU surf_collide cll");
  wall->init();
  int partial[1]={};
  double coeff[6]={};
  wall->flags_and_coeffs(partial,coeff);
  if (partial[0]!=1 || coeff[1]!=alpha || coeff[2]!=alpha || coeff[5]!=eccentricity ||
      solver.particle->species[0].mass!=mass || std::abs(solver.update->boltz*coeff[0]/kT-1)>1e-14)
    throw std::runtime_error("SPARTA did not resolve the specified mass, kT or angular law");

  // Positive x is the exterior plate normal, +y the incident tangent, +z the
  // binormal. For the separate cosine-flux test, mu_i = cos^2(theta_i) is
  // uniform. Midpoints stratify the incidence without using the wall RNG.
  const bool equilibrium=angle=="cosine";
  const double theta=equilibrium ? 0.0 : std::stod(angle)*std::acos(-1.0)/180.0;
  if (!(theta>=0 && theta<std::acos(0.0))) throw std::runtime_error("Invalid incidence");
  double normal[3]={1,0,0};
  std::ofstream events;
  events.exceptions(std::ios::badbit | std::ios::failbit);
  events.open("wall-events.f64",std::ios::binary);
  static_assert(sizeof(double)==8,"Expected binary64 velocity components");
  for (int i=0;i<samples;++i) {
    SPARTA_NS::Particle::OnePart particle{};
    particle.ispecies=0;
    const double mu=(i+0.5)/samples;
    particle.v[0]=-speed*(equilibrium ? std::sqrt(mu) : std::cos(theta));
    particle.v[1]=speed*(equilibrium ? std::sqrt(1-mu) : std::sin(theta));
    // The public collision entry point calls the CPU kernel once. A negative
    // reaction ID disables chemistry. The numeric wall needs no surface mesh.
    auto* incident=&particle;
    double remaining=0;
    int reaction=0;
    auto* extra=wall->collide(incident,remaining,0,normal,-1,reaction);
    if (extra || incident!=&particle || reaction || !(particle.v[0]>0))
      throw std::runtime_error("Expected exactly one outward particle");
    for (double v:particle.v)
      if (!std::isfinite(v)) throw std::runtime_error("Nonfinite reflected velocity");
    events.write(reinterpret_cast<const char*>(particle.v),3*sizeof(double));
  }
  events.close();
}
}

int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int status=0;
  try {
    SPARTA_NS::SPARTA solver(argc,argv,MPI_COMM_WORLD);
    sample(solver);
  }
  catch (const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    status=1;
  }
  MPI_Finalize();
  return status;
}
