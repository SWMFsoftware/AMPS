#include "sep_finite_wave_a5_lattice_case.h"
#include "sep_finite_wave_jump_validation.h"


#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <utility>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

namespace F = SEP::Validation::FiniteWaveEnergy;
namespace A = F::A5Lattice;
namespace FF = SEP::Testing::FiniteWaveFixture;
namespace RC = SEP::Transport::ResonantCollision;

// Raw typed readback for A5.2. A reviewed build consumes the stored SI
// doubles from the hashed fixture. The ordinary development build admits
// only its separately named decks. The calling scorer owns the verdict.
A::OrbitReadback A::RunOrbitCase(const std::string& directory,const std::string& name,unsigned faces,
                                  const A5OrbitInput::Deck* deck) {
  const bool edge = deck ? deck->waves.size()==2 : name!="dev-one";
  const bool average = name=="dev-mean" || name=="E1-C1";
  const auto physical = FF::ApprovedOneBinFixture();
  auto spectrum = FF::BuildSpectrum(physical);
  auto source = FF::MakeOrbitSource();
  const double kstar = spectrum.kEdgesPerM.front();
  if (edge) spectrum.kEdgesPerM = {kstar, kstar/0.625, 8*kstar};
  const double speed = spectrum.alfvenSpeedMPerS;
  const long double gamma = 1/std::sqrt(1-std::pow(speed/299792458.0L,2));
  // a = w_tot Gamma u p'/2 [magnetic J per unit pitch] for the entire
  // represented population. The single test probe below has weight one.
  // Its candidate payment is smaller by a factor of one million.
  const long double weight = deck ? deck->weight : physical.particleWeight;
  const long double a = deck ? 32*deck->quantum :
      weight * gamma * speed * physical.waveMomentumKgMPerS / 2;
  const std::size_t bins = edge ? 2 : 1;
  for (auto& w : spectrum.magneticEnergyJ) w.assign(bins, 0);
  auto& waves = spectrum.magneticEnergyJ[1]; // along-B / right helicity
  if (edge) {
    waves[0] = static_cast<double>(a/12);
    waves[1] = static_cast<double>(3*a/16);
  } else waves[0] = static_cast<double>(3*a/16);
  std::array<double,3> cuts{{7,91,307}};
  if (deck) {
    if (deck->light!=299792458 || deck->lower!=0.25 || deck->start!=0.5 || deck->upper!=0.75)
      throw std::invalid_argument("fixture outside the supported A5 orbit geometry");
    source.massKg=deck->mass; source.chargeC=deck->charge;
    source.parallelMomentumKgMPerS=deck->parallel;
    source.perpendicularMomentumKgMPerS=deck->perpendicular;
    spectrum.alfvenSpeedMPerS=deck->alfven; spectrum.volumeM3=deck->volume;
    spectrum.vacuumPermeabilityHPerM=deck->permeability;
    spectrum.meanMagneticFieldT=deck->field;
    spectrum.kEdgesPerM=deck->edges;
    waves=deck->waves;
    cuts=deck->times;
  }
  F::MultiBinOptions options;
  options.lowerWavePitch=0.25; options.upperWavePitch=0.75;
  options.lowerStops=true; options.upperStops=true;
  options.maximumPitchStep=0.5/faces; options.particleWeight=1;
  options.control = average ? F::InterfaceControl::ArithmeticMean : F::InterfaceControl::None;
  std::vector<double> nodes(faces+1);
  for (unsigned i=0; i<=faces; ++i) nodes[i]=0.25+i*options.maximumPitchStep;
  auto lattice = A::Assemble(spectrum, RC::Branch::AlongB, source, options, nodes);
  const std::string prefix = directory+"/"+name+"-"+std::to_string(faces);
  std::ofstream probes(prefix+"-rates.csv"), history(prefix+"-history.csv");
  std::ofstream links(prefix+"-links.csv");
  // Record Q_ij,b actually used by the population ODE. A link can read
  // two energies under C1 but it has exactly one physical payment bin.
  // Writing zero derivatives explicitly lets the oracle detect a spurious
  // cross-bin dependency even when both bins are initially occupied.
  links << std::setprecision(std::numeric_limits<A::Real>::max_digits10)
        << "source,target,payment_bin,power_bin,rate_per_J_s,proton_gain_J\n";
  for (const auto& link : lattice.links)
    for (std::size_t b=0; b<bins; ++b)
      links << link.source << ',' << link.target << ',' << link.paymentBin << ','
            << b << ',' << link.ratePerJ[b] << ',' << link.particleGainJ << '\n';
  probes << std::setprecision(std::numeric_limits<A::Real>::max_digits10)
         << "node,pitch,stopped,at_interface,W0_J,W1_J,minus_bin,plus_bin,minus_per_s,plus_per_s\n";
  for (const auto& p : lattice.probes) {
    probes << p.node << ',' << p.pitch << ',' << p.stopped << ',' << p.atInterface << ','
           << p.energiesJ[0] << ',';
    if (edge) probes << p.energiesJ[1];
    probes << ',';
    if (!p.stopped) probes << p.paymentBin[0];
    probes << ',';
    if (!p.stopped) probes << p.paymentBin[1];
    probes << ',' << p.ratesPerS[0] << ',' << p.ratesPerS[1] << '\n';
  }
  history << std::setprecision(std::numeric_limits<A::Real>::max_digits10)
          << "time_s,stopped,omega_low_pitch,omega_high_pitch,mass,ledger_J\n";
  A::State initial(nodes.size()+bins);
  initial[faces/2]=1;
  std::copy(waves.begin(),waves.end(),initial.begin()+nodes.size());
  auto y = initial;
  const F::A5Reference::ErrorControl tol{1e-12L, 1e-16L, 1e-15L*a, 5};
  std::vector<A::OrbitCut> result;
  A::Real last = 0;
  for (A::Real time : cuts) {
    y = A::Advance(lattice,y,time-last,weight,tol);
    last = time;
    const auto mass = std::accumulate(y.begin(), y.begin()+nodes.size(), 0.0L);
    const auto pitchChange = std::inner_product(nodes.begin(), nodes.end(), y.begin(), 0.0L)-0.5L;
    A::Real work = 0;
    for (std::size_t b=0; b<bins; ++b) {
      const auto w=y[nodes.size()+b];
      if (!(w>0 && std::isfinite(w))) throw std::runtime_error("invalid magnetic energy");
      work += 2*(w-waves[b]);
    }
    // In this single branch w_tot Delta<E> = 2 a Delta<zeta>; beta and
    // the individual transition probabilities need not be symmetric. Only
    // magnetic plus particle energy can cancel to the operand rounding.
    const A::Real residual = work + 2*a*pitchChange;
    if (std::fabs(mass-1)>1e-13L || std::fabs(residual)>1e-13L*a)
      throw std::runtime_error("lattice probability or energy ledger failed");
    history << time << ',' << y[0]+y[faces] << ',' << 32*y.back()/a << ',';
    if (edge) history << 32*y[nodes.size()]/a;
    history << ',' << mass << ',' << residual << '\n';
    A::OrbitCut observation{time,y[0]+y[faces],{}};
    for (std::size_t b=bins; b>0; --b) observation.omega.push_back(32*y[nodes.size()+b-1]/a);
    result.push_back(std::move(observation));
  }
  probes.close(); history.close(); links.close();
  if (!probes || !history || !links) throw std::runtime_error("cannot write lattice comparison inputs");
  return {std::move(lattice),std::move(result)};
}

