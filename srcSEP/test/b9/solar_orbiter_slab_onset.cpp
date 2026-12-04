// Independent preparation enters on stdin. Evaluate the compiled generator
// at each supplied *physical* phase point. No particle draw or finite host
// step enters the derivative: P_sigma = sum_i sum_d r_i,sigma,d delta E_B.
// --history-pilot instead advances those same physical preparations with
// independent random streams and reports finite-time work and publication.
#include "sep_b9_legacy_exchange.h"

#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

namespace E = SEP::Turbulence::LegacyExchange;
namespace R = SEP::Turbulence::LegacyRates;

int main(int argc,char** argv) {
  const bool bySpeed=argc==2 && std::string(argv[1])=="--by-speed";
  const bool bins=argc==2 && std::string(argv[1])=="--history-pilot-bins";
  const bool pilot=bins || (argc==2 && std::string(argv[1])=="--history-pilot");
  if (argc!=1 && !bySpeed && !pilot) return 2;
  R::Background plasma;
  double spacing, fraction, volume;
  std::size_t count;
  if (!(std::cin >> plasma.magneticFieldT >> plasma.massDensityKgPerM3
                 >> plasma.protonMassKg >> plasma.protonChargeC >> plasma.permeability
                 >> plasma.lightSpeedMPerS >> spacing >> fraction >> volume >> count)
      || !(fraction>=0 && fraction<=1) || count==0) return 2;
  std::array<E::FrozenWaves,2> waves;
  for (int k=0;k<2;++k) {
    auto& branch=waves[k];
    branch.resolved=true;
    branch.volumeM3=volume;
    for (std::size_t j=0;j<R::SpectralBins;++j)
      branch.magneticJ[j]=(k==0 ? fraction : 1-fraction) *
          R::SupportedSlabBand(j).shapeIntegralPerM/R::SupportedSlabBand(-1).shapeIntegralPerM;
  }

  // The weak initial generator is linear in the initial population.
  // With --by-speed we accumulate conditional shell powers separately
  // for the external high-dynamic-range speed quadrature. No conditional
  // population is advanced as a finite-reservoir particle trajectory.
  std::size_t speedCount=1;
  if (bySpeed && (!(std::cin>>speedCount) || speedCount==0 || speedCount>count)) return 2;
  E::SlabBatch batch;
  std::uint64_t seed=0;
  unsigned representatives=1;
  bool frozen=true;
  std::vector<long double> cuts;
  if (pilot) {
    unsigned countCuts=0;
    if (!(std::cin>>seed>>representatives>>frozen>>countCuts) || countCuts==0 || representatives==0 ||
        count>std::numeric_limits<std::size_t>::max()/representatives) return 2;
    for (unsigned i=0;i<countCuts;++i) {
      long double next;
      if (!(std::cin>>next) || !(next>(cuts.empty()?0:cuts.back()))) return 2;
      cuts.push_back(next);
    }
    batch.waves=waves;
    batch.particles.reserve(count*representatives);
  }
  std::vector<std::array<long double,2>> power(speedCount, {0,0});
  for (std::size_t i=0;i<count;++i) {
    int branch;
    long double p, pitch;
    double represented;
    int wallSide;
    if (!(std::cin >> branch >> p >> pitch >> represented >> wallSide)) return 2;
    std::size_t speedIndex=0;
    if (bySpeed && (!(std::cin>>speedIndex) || speedIndex>=speedCount)) return 2;
    E::Frame frame;
    if (!E::PrepareFrame(plasma,branch,1,&frame).ok()) return 2;
    if (wallSide) {
      // The initializer explicitly named the accessible wall and allocated
      // its dual-cell mass. Recover its canonical node on this exact p'
      // orbit. This does not classify an existing orbit from velocity.
      if (wallSide!=1 && wallSide!=-1) return 2;
      E::PitchMesh mesh;
      if (!E::BuildPitchMesh(frame,p,spacing,&mesh).ok()) return 2;
      bool found=false;
      for (std::size_t k=1;k<mesh.linkBin.size();++k) {
        if (wallSide*mesh.pitch[k]<=0) continue;
        const int inside=mesh.linkBin[wallSide==1 ? k : k-1];
        const int gap=mesh.linkBin[wallSide==1 ? k-1 : k];
        if (inside>=0 && gap<0) {
          if (found) return 2;
          found=true;
          pitch=mesh.pitch[k];
        }
      }
      if (!found) return 2;
    }
    if (pilot) {
      // Split only the statistical weight. The sum of the represented
      // counts at a quadrature point still uses the original host-time
      // Jacobian. Separate stream IDs generate independent collision
      // histories in the same two wave reservoirs, immutable within a host step.
      for (unsigned j=0;j<representatives;++j) {
        E::SlabParticle particle(SEP::Transport::KeyedRandomStream(seed,
            batch.particles.size()+1,9,0));
        particle.branch=branch;
        particle.momentum=p;
        particle.pitch=pitch;
        particle.weight=represented/representatives;
        batch.particles.push_back(particle);
      }
      continue;
    }
    E::SlabGenerator generator;
    const auto status=E::BuildSlabGenerator(frame,p,pitch,represented,spacing,waves,&generator);
    if (!status.ok()) {
      std::cerr<<"Rejected particle "<<i<<" "<<status.message<<"\n";
      return 2;
    }
    for (const auto& mark:generator.marks)
      power[speedIndex][mark.branch==1 ? 0 : 1]+=mark.magneticJ*mark.link.hostRatePerS;
  }
  if (pilot) {
    // Plasma-time cuts [s] from the qualification deck. Record both
    // signed magnetic requests (ΔE_B = -w ΔK/2) separately from decoded
    // particle work [J] and actual changes in each published branch [J].
    // Frozen waves experience zero change; their signed requests over
    // all intervals still measure work against the external reservoir.
    std::array<long double,2> requested{};
    std::array<long double,2> predictable{};
    std::array<E::WorkByBin,2> binRequests{};
    long double work=0, previous=0;
    std::uint64_t events=0;
    for (long double cut : cuts) {
      E::SlabDebitFailure debit;
      std::array<long double,2> intervalDrift{};
      const auto status=E::AdvanceSlabBatch(plasma,1,spacing,cut-previous,frozen,
                                            &batch,&debit,&intervalDrift);
      if (!status.ok()) {
        // Machine-readable refusal receipt; a failed cut contributes no
        // accepted work. branch=0 and bin=-1 mean that the refusal did
        // not originate at the per-bin publication step.
        const char* cause="other";
        if (status.code==SEP::Transport::StatusCode::OutOfDomain && debit.branch)
          cause="energy_overdraw";
        else if (status.code==SEP::Transport::StatusCode::UnresolvedCoefficient && debit.branch)
          cause="storage_precision";
        std::cout<<std::setprecision(17)<<"REFUSED "<<cut<<" "<<cause<<" "<<static_cast<int>(status.code)
                 <<" "<<debit.branch<<" "<<debit.bin<<" "<<debit.beforeJ<<" "
                 <<debit.requestedChangeJ<<"\n";
        std::cerr<<"cut_s="<<cut<<" status="<<static_cast<int>(status.code)
                 <<" "<<status.message;
        if (debit.branch) {
          std::cerr<<std::setprecision(17)<<" branch="<<debit.branch<<" bin="<<debit.bin
                   <<" before_J="<<debit.beforeJ<<" requested_J="<<debit.requestedChangeJ;
        }
        std::cerr<<"\n";
        return 3;
      }
      for (std::size_t k=0;k<2;++k)
        requested[k]+=std::accumulate(batch.magneticChangeJ[k].begin(),
                                     batch.magneticChangeJ[k].end(),0.0L);
      work+=batch.particleChangeJ;
      events+=batch.events;
      std::cout<<std::setprecision(17)<<cut<<" "<<requested[0]<<" "<<requested[1]
               <<" "<<work<<" "<<events;
      for (std::size_t k=0;k<2;++k) {
        long double changed=0;
        for (std::size_t j=0;j<R::SpectralBins;++j)
          changed+=static_cast<long double>(batch.waves[k].magneticJ[j])-waves[k].magneticJ[j];
        std::cout<<" "<<changed;
      }
      // For an unselected fixed-horizon ensemble the expectation of
      // the marked work equals that of ∫Σ r_m ΔE_B,m dt. Output their
      // independent readbacks for variance sizing. Only realized work
      // enters the physical exchange ledger.
      for (std::size_t k=0;k<2;++k) {
        predictable[k]+=intervalDrift[k];
        std::cout<<" "<<predictable[k];
      }
      std::cout<<"\n";
      if (bins) {
        // Resolve realized magnetic work by the physical recipient. Each
        // mark pays -w Delta K / 2 to exactly one branch and one bin.
        // Read the published binary64 store separately. A frozen spectrum
        // can register a nonzero cumulative request while retaining exactly
        // its initial energy. Emit even empty bins to detect lost recipients.
        for (std::size_t k=0;k<2;++k) for (std::size_t j=0;j<R::SpectralBins;++j) {
          binRequests[k][j]+=batch.magneticChangeJ[k][j];
          std::cout<<"BIN "<<cut<<" "<<(k==0 ? 1 : -1)<<" "<<j<<" "
                   <<waves[k].magneticJ[j]<<" "<<binRequests[k][j]<<" "
                   <<batch.waves[k].magneticJ[j]<<"\n";
        }
      }
      previous=cut;
    }
    return 0;
  }
  for (const auto& pair:power)
    std::cout<<std::setprecision(17)<<pair[0]<<" "<<pair[1]<<"\n";
}
