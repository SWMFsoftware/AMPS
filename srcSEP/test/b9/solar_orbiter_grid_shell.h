#ifndef SRCSEP_TEST_SOLAR_ORBITER_GRID_SHELL_H
#define SRCSEP_TEST_SOLAR_ORBITER_GRID_SHELL_H

#include "sep_two_frame_energy_grid.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

// Stationary finite-marker pilot, with the physical phase quadrature supplied
// by the independent Python driver. Each initialized node's count is divided
// between R independent, equally weighted representatives. Paired live and
// frozen arms get identical keyed particles. Only G::Advance may change them.
// This adapter performs no scattering or redistribution of its own.
inline int RunCommonGridShell(const SEP::Turbulence::LegacyRates::Background& plasma) {
  namespace G=SEP::Turbulence::EnergyGrid;
  namespace T=SEP::Transport;
  int n, steps, representatives, frozen;
  std::uint64_t seed;
  long double anchor, volume, dt;
  std::size_t count;
  if (!(std::cin>>n>>anchor>>volume>>dt>>steps>>representatives>>seed>>frozen>>count)
      || steps<1 || representatives<1 || (frozen!=0 && frozen!=1) || !(dt>0))
    throw std::invalid_argument("invalid stationary shell pilot scenario");
  G::Graph g;
  const auto built=G::Build(plasma,volume,n,anchor,anchor,&g);
  if (!built.ok()) throw std::runtime_error(built.message);
  if (count==0 || count>g.nodes.size()) throw std::invalid_argument("invalid shell occupancy");
  G::Batch batch;
  for (auto& branch:batch.waves)
    for (auto& bin:branch)
      if (!(std::cin>>bin) || !(std::isfinite(bin) && bin>=0))
        throw std::invalid_argument("invalid initial magnetic energy in joules");
  // Dense node IDs are emitted in the graph export. Verify integer lattice
  // coordinates on import so an ordering mismatch cannot reassign particles.
  std::size_t previous=0;
  for (std::size_t row=0;row<count;++row) {
    std::size_t id;
    int i,j;
    double total;
    if (!(std::cin>>id>>i>>j>>total) || id>=g.nodes.size() || (row && id<=previous) ||
        i!=g.nodes[id].i || j!=g.nodes[id].j || !(total>0 && std::isfinite(total)))
      throw std::invalid_argument("inconsistent initial phase quadrature");
    previous=id;
    for (int rep=0;rep<representatives;++rep) {
      G::Particle particle(T::KeyedRandomStream(seed,batch.particles.size()+1,9,0));
      particle.weight=total/representatives;
      particle.node=id;
      batch.particles.push_back(particle);
    }
  }
  std::string extra;
  if (std::cin>>extra) throw std::invalid_argument("unexpected trailing pilot input");
  std::cout<<std::setprecision(std::numeric_limits<long double>::max_digits10);
  for (int cut=1;cut<=steps;++cut) {
    const auto before=batch;
    const auto result=G::Advance(g,dt,frozen,&batch);
    if (!result.ok()) {
      // A physically infeasible batch is part of the sample. Verify it left
      // the pre-step particles, hazard depths, RNGs and spectra intact.
      // Errors of another kind are reported to the driver as errors.
      if (batch.waves!=before.waves || batch.events!=before.events ||
          batch.magnetic!=before.magnetic || batch.kineticJ!=before.kineticJ ||
          batch.parallelImpulse!=before.parallelImpulse ||
          batch.expectedMagneticGivenResidence!=before.expectedMagneticGivenResidence)
        throw std::runtime_error("refused shell batch changed a wave or ledger");
      for (std::size_t j=0;j<before.particles.size();++j) {
        const auto& a=before.particles[j];
        const auto& b=batch.particles[j];
        const auto ra=a.stream.SaveState(), rb=b.stream.SaveState();
        if (a.node!=b.node || a.depth!=b.depth || a.due!=b.due || a.weight!=b.weight ||
            ra.keyIdentity!=rb.keyIdentity || ra.integerState!=rb.integerState ||
            ra.hasSpareNormal!=rb.hasSpareNormal || ra.spareNormal!=rb.spareNormal)
          throw std::runtime_error("refused shell batch changed the particle or its random stream");
      }
      if (result.code!=T::StatusCode::OutOfDomain || result.message!="infeasible common-grid magnetic bin")
        throw std::runtime_error(result.message);
      // Replay the *same* candidate against held waves to expose every
      // overdraw. Keep the rejected candidate separate from committed state.
      auto audit=before;
      const auto replay=G::Advance(g,dt,true,&audit);
      if (!replay.ok()) throw std::runtime_error(replay.message);
      unsigned failed=0;
      for (std::size_t side=0;side<2;++side) {
        for (std::size_t k=0;k<audit.waves[side].size();++k) {
          const long double old=before.waves[side][k], requested=audit.magnetic[side][k];
          if (old+requested<0) {
            ++failed;
            std::cout<<"REFUSED "<<cut<<" "<<side<<" "<<k<<" "<<old<<" "<<requested<<"\n";
          }
        }
      }
      if (!failed) throw std::runtime_error("replayed refusal has no overdrawn bin");
      return 0;
    }
    std::cout<<"CUT "<<cut<<" "<<batch.events<<" "<<batch.kineticJ<<" "<<batch.parallelImpulse
             <<" "<<batch.expectedMagneticGivenResidence[0]<<" "<<batch.expectedMagneticGivenResidence[1]<<"\n";
    for (std::size_t side=0;side<2;++side) {
      for (std::size_t k=0;k<batch.waves[side].size();++k) {
        const auto change=batch.magnetic[side][k];
        if (change!=0)
          std::cout<<"BIN "<<side<<" "<<k<<" "<<before.waves[side][k]<<" "<<change<<" "<<batch.waves[side][k]<<"\n";
      }
    }
  }
  return 0;
}
#endif
