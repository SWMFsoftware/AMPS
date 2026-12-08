#include "sep_b7_native_validation.h"

#include "../sep.h"
#include "../transport_common.h"
#include "../turbulence_production_adapter.h"
#include "sep_b7_transport_reference.h"
#include "sep_background_runtime.h"
#include "sep_run_configuration.h"
#include "sep_source_lifecycle.h"
#include "sep_transactional_output.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

void amps_time_step();

namespace SEP { namespace Testing {
namespace {
namespace A = Transport::PICAdapter;
namespace FL = PIC::FieldLine;
namespace W = AlfvenTurbulence_Kolmogorov;
namespace SW = W::WaveNumberResolved;
namespace T = Turbulence;

// The stationary test tube has 128 equal lengths, B0 at the inner face and
// Phi=B0 A0. Its affine A/A0 and v_A/v0 profiles use the B7 plan directly.
constexpr int cells = 128;
constexpr int nativeBins = 128;
constexpr double lengthM = 1.0e6;
constexpr double areaM2 = 1.0e9;
constexpr double fieldT = 5.0e-9;
constexpr double speedMPerS = 50000;
constexpr double roundoffJ = 3e-13;
constexpr double varianceRelative = 3e-13;
constexpr double profileRelative = 0.08;

bool All(bool ok) {
  int local = ok, global = 0;
  MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MIN, MPI_GLOBAL_COMMUNICATOR);
  return global != 0;
}

long NoInjection() { return 0; }

std::size_t Index(int cell, int branch, int bin, int bins) {
  return static_cast<std::size_t>(2*cell*bins+branch*bins+bin);
}

struct Profile {
  int branch;
  int spectralBin;
  double scale;
  double center;
  double width;
};

const std::array<Profile,4> isolatedOperatorProfiles{{
  {0,11,1.25,0.50,0.20},{0,29,0.75,0.43,0.16},
  {1,13,0.40,0.50,0.20},{1,52,0.60,0.57,0.16}
}};

struct FaceProbe {
  int branch;
  int bin;
  int face;
  double minimumBacktraceMargin = 1;
  double minimumSpeedControlJ = 0;
  double maximumFluxErrorJ = 0;
};

struct Input {
  std::string mode;
  int polarity = 0;
  double speedScale = 1;
  double slower = 0, faster = 0;
  double fluxToleranceJ = 0, supportMargin = 0;
  std::array<Profile,4> profiles = isolatedOperatorProfiles;
  std::vector<FaceProbe> probes;
  int applicabilityBin = -1;
  int applicabilitySteps = 0;
  bool applicabilityCascade = false;
};

bool ContainsChannel(const Profile& profile, int branch, int bin, int bins) {
  return profile.branch == branch && (bins == 1 || profile.spectralBin == bin);
}

bool ReadInput(const std::string& path, int bins, Input& input) {
  std::ifstream stream(path);
  std::string schema, mode, leftover;
  if (!(stream >> schema >> mode >> input.polarity) || schema != "srcsep-b7-native-v2" ||
      (input.polarity != 1 && input.polarity != -1)) return false;
  if (mode == "varying" || mode == "varying-speed-slower" || mode == "varying-speed-faster") {
    input.mode = "varying";
    // The runner verifies the hashed fixture and serializes the exact
    // scored probe faces and magnetic-J allowance from its receipt.
    if (!(stream >> input.fluxToleranceJ >> input.supportMargin >> input.slower >> input.faster) ||
        !std::isfinite(input.fluxToleranceJ) || !(input.fluxToleranceJ > 0) ||
        !(input.supportMargin > 0 && input.supportMargin < 1) ||
        !(input.slower > 0 && input.slower < 1 && input.faster > 1 && std::isfinite(input.faster)))
      return false;
    if (mode == "varying-speed-slower") input.speedScale = input.slower;
    if (mode == "varying-speed-faster") input.speedScale = input.faster;
    std::vector<bool> required(2*bins,false);
    for (auto& p : input.profiles) {
      if (!(stream >> p.branch >> p.spectralBin >> p.scale >> p.center >> p.width) ||
          p.branch < 0 || p.branch > 1 || p.spectralBin < 0 || p.spectralBin >= nativeBins ||
          !(p.scale > 0 && std::isfinite(p.scale)) ||
          !(p.width > 0 && p.center-p.width > 0 && p.center+p.width < 1)) return false;
      required[p.branch*bins+(bins == 1 ? 0 : p.spectralBin)] = true;
    }
    const auto count = std::count(required.begin(),required.end(),true);
    for (int i = 0; i < count; ++i) {
      FaceProbe probe{};
      if (!(stream >> probe.branch >> probe.bin >> probe.face) ||
          probe.branch < 0 || probe.branch > 1 || probe.bin < 0 || probe.bin >= bins ||
          probe.face <= 0 || probe.face >= cells || !required[probe.branch*bins+probe.bin])
        return false;
      required[probe.branch*bins+probe.bin] = false;
      input.probes.push_back(probe);
    }
  } else if (mode == "cascade-applicability") {
    // The B11 witness seeds one magnetic joule on one propagation branch.
    // All three host resolutions end at 2400 s. Bin 127 tests the sink;
    // bin 30 separates internal redistribution from the boundary account.
    int enabled = 0;
    if (!(stream >> input.applicabilityBin >> input.applicabilitySteps >> enabled) ||
        (bins==1 ? input.applicabilityBin!=0 :
                   (input.applicabilityBin!=30 && input.applicabilityBin!=127)) ||
        (input.applicabilitySteps!=24 && input.applicabilitySteps!=48 && input.applicabilitySteps!=96) ||
        (enabled!=0 && enabled!=1)) return false;
    input.mode = mode;
    input.applicabilityCascade = enabled==1;
  } else {
    if (mode != "pulse" && mode != "boundary" && mode != "reflection" && mode != "cascade")
      return false;
    input.mode = mode;
  }
  return !(stream >> leftover) && stream.eof();
}

double AnalyticFluxJ(const Input& input, const FaceProbe& probe, int bins, int direction, double tau) {
  // Integrate the initial q=A W along the characteristic from the
  // back-traced point to the fixed face. Reversing the direction reverses
  // the orientation of that interval and hence the signed magnetic J.
  const double x = double(probe.face)/cells;
  const double departure = B7::BackTrace(x,tau,direction,true);
  double fluxJ = 0;
  for (const auto& p : input.profiles)
    if (ContainsChannel(p,probe.branch,probe.bin,bins))
      fluxJ += p.scale*(B7::PulsePrimitive(x,p.center,p.width) -
                       B7::PulsePrimitive(departure,p.center,p.width));
  return fluxJ;
}

void CheckVariableFaceProbes(Input& input, int bins, double tau) {
  // Recheck support and speed sensitivity on the declared faces using
  // the decoded native exposure. There is no native face selection.
  for (auto& probe : input.probes) {
    const int direction = input.polarity*(1-2*probe.branch);
    const double x = double(probe.face)/cells;
    for (double scale : {input.slower,1.0,input.faster}) {
      const double departure = B7::BackTrace(x,tau*scale,direction,true);
      for (const auto& p : input.profiles)
        if (ContainsChannel(p,probe.branch,probe.bin,bins))
          probe.minimumBacktraceMargin = std::min(probe.minimumBacktraceMargin,
                                                  p.width-std::abs(departure-p.center));
    }
    const double nominal = AnalyticFluxJ(input,probe,bins,direction,tau);
    probe.minimumSpeedControlJ = std::min(
        std::abs(AnalyticFluxJ(input,probe,bins,direction,tau*input.slower)-nominal),
        std::abs(AnalyticFluxJ(input,probe,bins,direction,tau*input.faster)-nominal));
  }
}

double InventoryFluxJ(const std::vector<double>& seed, const std::vector<double>& current,
                      int face, int branch, int bin, int bins, int direction) {
  // For these compact pulses the cap flux is zero. Conservation equates
  // the donor-side inventory loss to signed cumulative internal face flux.
  double signedJ = 0;
  for (int i = direction > 0 ? 0 : face; i < (direction > 0 ? face : cells); ++i) {
    const auto k = Index(i,branch,bin,bins);
    signedJ += direction*(seed[k]-current[k]);
  }
  return signedJ;
}

double Area(double x, bool varying) {
  return areaM2*(varying ? 1.0+x/2 : 1.0);
}

double Speed(double x, bool varying) {
  return speedMPerS*(varying ? 1.0+x/4 : 1.0);
}

double Density(double x, bool varying, double speedScale = 1) {
  const double magneticT = fieldT*areaM2/Area(x,varying);
  const double speed = speedScale*Speed(x,varying);
  // For native analytic backgrounds rho=n times the declared composition.
  // Choose n to realize v_A=B/sqrt(mu0 rho), with no bulk velocity.
  return magneticT*magneticT/(VacuumPermeability*speed*speed*
                              PIC::CPLR::SWMF::MeanPlasmaAtomicMass);
}

struct GeometryAudit {
  double maxVolumeError = 0;
  double maxSpeedError = 0;
  double maxVelocity = 0;
};

GeometryAudit StageGeometry(FL::cFieldLine& line, int polarity, bool varying, double speedScale) {
  // This isolated, empty fixture owns the topology before registering the
  // immutable material generation. Replace its original Parker coordinates
  // with a straight line entirely inside the original radial domain.
  line.CutBack(line.GetTotalSegmentNumber()-cells);
  double zero[3]{};
  for (int i = 0; i <= cells; ++i) {
    const double x = static_cast<double>(i)/cells;
    double position[3]{0.8*_AU_+i*lengthM,0,0};
    double field[3]{polarity*fieldT*areaM2/Area(x,varying),0,0};
    auto* vertex = line.GetVertex(i);
    vertex->SetX(position);
    vertex->SetMagneticField(field);
    // The speed negative controls perturb only the density used by the
    // native v_A calculation. The profile, area and oracle stay nominal.
    vertex->SetPlasmaDensity(Density(x,varying,speedScale));
    vertex->SetPlasmaVelocity(zero);
  }
  line.UpdateLength();
  PIC::ParallelFieldLines::StaticDecompositionSegmentNumber(line.GetFirstSegment());
  PIC::ParallelFieldLines::GenerateThreadSegmentTable();
  FieldLine::FluxTubeGeometry::SetMagneticFluxWb(0, fieldT*areaM2, "B7 stationary tube", 0);
  GeometryAudit audit;
  for (int i = 0; i < cells; ++i) {
    auto* cell = line.GetSegment(i);
    const double x = (i+0.5)/cells;
    // Integral of affine A over a cell equals A(midpoint)*length.  The
    // native volume uses linearly interpolated B via Simpson integration.
    // Read the geometry discrepancy separately from truncation in transport.
    const double volume = FieldLine::FluxTubeGeometry::SegmentVolumeM3(cell,0);
    audit.maxVolumeError = std::max(audit.maxVolumeError,
        std::abs(volume/(Area(x,varying)*lengthM)-1));
    double field[3], speed[3];
    line.GetMagneticField(field,i+0.5);
    line.GetPlasmaVelocity(speed,i+0.5);
    double density = 0;
    cell->GetPlasmaDensity(0.5,density);
    const double va = std::abs(field[0])/std::sqrt(
        VacuumPermeability*density*PIC::CPLR::SWMF::MeanPlasmaAtomicMass);
    audit.maxSpeedError = std::max(audit.maxSpeedError,std::abs(va/Speed(x,varying)-1));
    audit.maxVelocity = std::max(audit.maxVelocity,std::abs(speed[0])+std::abs(speed[1])+std::abs(speed[2]));
  }
  return audit;
}

std::vector<double> Seed(const Input& input, int bins) {
  std::vector<double> energy(2*cells*bins, 0);
  if (input.mode == "varying") {
    for (int i = 0; i < cells; ++i)
      for (const auto& p : input.profiles) {
        const int j = bins == 1 ? 0 : p.spectralBin;
        energy[Index(i,p.branch,j,bins)] += B7::PulseCellJ(
            double(i)/cells,double(i+1)/cells,0,1,true,p.scale,p.center,p.width);
      }
  } else if (input.mode == "cascade-applicability") {
    energy[Index(cells/2-1,0,input.applicabilityBin,bins)] = 1;
  } else if (input.mode == "boundary") {
    // Both branches start with a one-hot packet on their outgoing cap.
    // None of the specified incoming flux reaches the opposite boundary.
    for (int branch = 0; branch < 2; ++branch) {
      const int out = (branch == 0) == (input.polarity > 0) ? cells-1 : 0;
      energy[Index(out,branch,bins==1 ? 0 : nativeBins-2,bins)] = branch+1;
    }
  } else {
    for (const auto& p : input.profiles) {
      const int j = bins == 1 ? 0 : p.spectralBin;
      energy[Index(cells/2-1,p.branch,j,bins)] += p.scale;
    }
    if (input.mode == "cascade" && bins > 1) {
      energy[Index(cells/2-1,0,bins-1,bins)] = 0.5;
      energy[Index(cells/2-1,1,bins-2,bins)] = 0.25;
    }
    if (input.mode == "reflection") {
      // The second occupied cell reverses the branch imbalance.  One
      // spectral index is shared so reflection cannot masquerade as a bin move.
      energy[Index(cells/2,0,0,bins)] = 0.5;
      energy[Index(cells/2,1,0,bins)] = 1.5;
    }
  }
  return energy;
}

void PublishSeed(FL::cFieldLine& line, int bins, const std::vector<double>& seed) {
  for (int i = 0; i < cells; ++i) {
    auto* cell = line.GetSegment(i);
    if (cell->Thread != PIC::ThisThread) continue;
    double* branch = cell->GetDatum_ptr(W::CellIntegratedWaveEnergy);
    if (bins == 1) {
      branch[0] = seed[Index(i,0,0,bins)];
      branch[1] = seed[Index(i,1,0,bins)];
    } else {
      std::copy_n(seed.data()+Index(i,0,0,bins),2*bins,cell->GetDatum_ptr(SW::SpectralWaveEnergy));
      // Deliberately poison the nonauthoritative totals.  Import must derive
      // both branches from their bins before applying any legacy operator.
      branch[0] = 0.75;
      branch[1] = 0.125;
    }
    double* density = cell->GetDatum_ptr(W::WaveEnergyDensity);
    density[0] = density[1] = density[2] = 0;
  }
  if (bins > 1)
    FL::Parallel::MPIAllGatherDatumStoredAtEdge(SW::SpectralWaveEnergy);
  FL::Parallel::MPIAllGatherDatumStoredAtEdge(W::CellIntegratedWaveEnergy);
}

struct Readback {
  std::vector<double> energies;
  double replicaError = 0;
  double totalsError = 0;
  double relativeDensityError = 0;
  double helicityError = 0;
  double ownedEnergy = 0;
  bool uniqueOwners = true;
  bool nonnegative = true;
};

Readback Read(FL::cFieldLine& line, int bins, bool checkViews) {
  Readback read;
  read.energies.resize(2*cells*bins);
  std::vector<double> local(read.energies.size(),0), canonical(read.energies.size());
  std::array<int,cells> owned{}, ownerCount{};
  for (int i = 0; i < cells; ++i) {
    auto* cell = line.GetSegment(i);
    const double* branch = cell->GetDatum_ptr(W::CellIntegratedWaveEnergy);
    const double* wave = bins == 1 ? branch : cell->GetDatum_ptr(SW::SpectralWaveEnergy);
    double* values = read.energies.data()+Index(i,0,0,bins);
    std::copy_n(wave,2*bins,values);
    owned[i] = cell->Thread == PIC::ThisThread;
    if (owned[i]) std::copy_n(wave,2*bins,local.data()+Index(i,0,0,bins));
    const double ep = std::accumulate(wave,wave+bins,0.0);
    const double em = std::accumulate(wave+bins,wave+2*bins,0.0);
    if (!checkViews) continue;
    read.totalsError = std::max(read.totalsError,std::max(std::abs(ep-branch[0]),std::abs(em-branch[1])));
    const double volume = FieldLine::FluxTubeGeometry::SegmentVolumeM3(cell,0);
    const double* density = cell->GetDatum_ptr(W::WaveEnergyDensity);
    // W=E_B/V.  Combining the two densities gives magnetic variance
    // delta B^2=2 mu0 (W+ + W-). Check each density and branch helicity.
    for (int b = 0; b < 2; ++b) {
      const double expected = b == 0 ? ep : em;
      const double error = expected == 0 ? std::abs(density[b]*volume)
          : std::abs(density[b]*volume/expected-1);
      read.relativeDensityError = std::max(read.relativeDensityError,error);
    }
    const double expectedHelicity = ep+em == 0 ? 0 : (ep-em)/(ep+em);
    read.helicityError = std::max(read.helicityError,std::abs(density[2]-expectedHelicity));
  }
  MPI_Allreduce(local.data(),canonical.data(),static_cast<int>(local.size()),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(owned.data(),ownerCount.data(),cells,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  read.uniqueOwners = std::all_of(ownerCount.begin(),ownerCount.end(),[](int count) { return count==1; });
  for (std::size_t i = 0; i < canonical.size(); ++i) {
    read.nonnegative = read.nonnegative && std::isfinite(read.energies[i]) && read.energies[i]>=0;
    read.replicaError = std::max(read.replicaError,std::abs(canonical[i]-read.energies[i]));
  }
  read.ownedEnergy = std::accumulate(canonical.begin(),canonical.end(),0.0);
  return read;
}

double Binomial(int trials, int successes, double probability) {
  if (successes < 0 || successes > trials) return 0;
  double combinations = 1;
  for (int i = 0; i < successes; ++i)
    combinations *= double(trials-i)/(i+1);
  return combinations*std::pow(probability,successes)*std::pow(1-probability,trials-successes);
}

std::vector<double> PulseExpected(const std::vector<double>& seed, int bins,
                                  int polarity, int steps) {
  std::vector<double> answer(seed.size(),0);
  for (int branch = 0; branch < 2; ++branch) {
    const int direction = polarity*(1-2*branch);
    for (int j = 0; j < bins; ++j)
      for (int k = 0; k <= steps; ++k)
        answer[Index(cells/2-1+direction*k,branch,j,bins)] =
            seed[Index(cells/2-1,branch,j,bins)]*Binomial(steps,k,0.25);
  }
  return answer;
}

std::vector<double> VariableExpected(const Input& input, int bins, double timeS) {
  std::vector<double> answer(2*cells*bins,0);
  const double tau = timeS*speedMPerS/(cells*lengthM);
  for (int i = 0; i < cells; ++i)
    for (const auto& profile : input.profiles)
      answer[Index(i,profile.branch,bins == 1 ? 0 : profile.spectralBin,bins)] +=
          B7::PulseCellJ(double(i)/cells,double(i+1)/cells,tau,
                         input.polarity*(1-2*profile.branch),true,
                         profile.scale,profile.center,profile.width);
  return answer;
}

std::vector<double> BoundaryExpected(const std::vector<double>& seed, int bins,
                                     int polarity) {
  // 2 Courant units over three internal steps.  A cap injection consists
  // of three equal gifts of magnetic joules, advanced for ages 0, 1 or 2
  // with Bernoulli transport. Outgoing cap energy instead follows the
  // survival fraction (1-C)^3 and flows only outside the domain.
  std::vector<double> answer(seed.size(),0);
  const int cycles = 3;
  const double courant = 2.0/cycles;
  for (int branch = 0; branch < 2; ++branch) {
    const int direction = polarity*(1-2*branch);
    const int in = direction > 0 ? 0 : cells-1;
    const int out = cells-1-in;
    const double inputJ = direction > 0 ? 3 : 6;
    for (int j = 0; j < bins; ++j) {
      answer[Index(out,branch,j,bins)] = seed[Index(out,branch,j,bins)]*std::pow(1-courant,cycles);
      for (int age = 0; age < cycles; ++age)
        for (int travel = 0; travel <= age; ++travel)
          answer[Index(in+direction*travel,branch,j,bins)] +=
              inputJ/cycles*B7::LegacyFraction(j,bins)*Binomial(age,travel,courant);
    }
  }
  return answer;
}

std::vector<double> ReflectionExpected(const std::vector<double>& seed, int bins,
                                       double coefficient, double timeS) {
  std::vector<double> answer(seed.size(),0);
  // For analytic vA(s), the exact imposed gradient vA d_s ln(vA)=v0/4L.
  // This compares the imported centered gradient as well as the exact
  // signed branch exchange, with a budget for midpoint interpolation.
  const double decay = std::exp(-coefficient*speedMPerS*timeS/(4*cells*lengthM));
  for (int i = 0; i < cells; ++i)
    for (int j = 0; j < bins; ++j) {
      const auto p = Index(i,0,j,bins), m = Index(i,1,j,bins);
      const double sum = seed[p]+seed[m], diff = (seed[p]-seed[m])*decay;
      answer[p] = 0.5*(sum+diff);
      answer[m] = 0.5*(sum-diff);
    }
  return answer;
}

std::vector<double> CascadeExpected(const std::vector<double>& seed, int bins,
                                    double scale, double timeS) {
  std::vector<double> answer(seed.size(),0);
  const int cell = cells/2-1;
  const auto from = seed.begin()+Index(cell,0,0,bins);
  const double energy = std::accumulate(from,from+2*bins,0.0);
  const double rho = Density(0,false)*PIC::CPLR::SWMF::MeanPlasmaAtomicMass;
  // The retained one-step integrator uses the pre-step turnover rate
  // nu=C sqrt(E_B/(rho V))/lambda in 1/s, with a fraction a=nu dt/(1+nu dt).
  // Outgoing spectral transfer goes to exactly one successor or the heat
  // account at the last bin. Integrated energy has an immediate sink.
  const double exposure = scale*timeS*std::sqrt(energy/(rho*areaM2*lengthM));
  const double keep = 1.0/(1+exposure);
  for (int branch = 0; branch < 2; ++branch)
    for (int j = 0; j < bins; ++j) {
      const auto i = Index(cell,branch,j,bins);
      answer[i] = keep*seed[i] + (j == 0 ? 0 : (1-keep)*seed[i-1]);
    }
  return answer;
}

double Sum(const std::vector<double>& v) {
  return std::accumulate(v.begin(),v.end(),0.0);
}

void Trace(std::ostream& trace, int step, FL::cFieldLine& line, int bins,
           const Readback& actual, const std::vector<double>& expected) {
  for (int i = 0; i < cells; ++i)
    for (int b = 0; b < 2; ++b)
      for (int j = 0; j < bins; ++j) {
        const auto k = Index(i,b,j,bins);
        trace << step << ',' << i << ',' << line.GetSegment(i)->Thread << ','
              << b << ',' << j << ',' << actual.energies[k] << ',' << expected[k] << '\n';
      }
}

bool RightBoundaryCache(FL::cFieldLine& line, int bins, int step,
                        std::ostream& trace, Result& result) {
  // The no-coupling host run never calls the legacy fixed right-end
  // overwrite routines. Exercise each native writer separately here.
  // The resolved cache stores W_- [J/m^3], whereas the integrated cache
  // stores E_- [J]. Changing the cap volume after capture distinguishes
  // these two invariants. This call has a separate signed energy account
  // from the preceding host's physical incoming and outgoing face fluxes.
  std::vector<double> expected(2*cells*bins,0);
  auto* cap = line.GetSegment(cells-1);
  for (int j=0; j<bins; ++j) {
    expected[Index(cells-1,0,j,bins)] = 0.75*B7::LegacyFraction(j,bins);
    expected[Index(cells-1,1,j,bins)] = 3*B7::LegacyFraction(j,bins);
  }
  PublishSeed(line,bins,expected);
  double projectionError = 0;
  if (bins>1) {
    for (int i=0; i<cells; ++i) {
      auto* segment = line.GetSegment(i);
      if (segment->Thread!=PIC::ThisThread) continue;
      double* branch = segment->GetDatum_ptr(W::CellIntegratedWaveEnergy);
      branch[0] = segment==cap ? 0.75 : 0;
      branch[1] = segment==cap ? 3 : 0;
    }
    SW::InitializeSpectrumFromIntegratedEnergy(W::CellIntegratedWaveEnergy);
    const double* spectrum = cap->GetDatum_ptr(SW::SpectralWaveEnergy);
    for (int j=0; j<2*bins; ++j)
      projectionError = std::max(projectionError,
          std::abs(spectrum[j]-expected[Index(cells-1,0,0,bins)+j]));
    SW::ResetRightBoundarySpectrumInitialCondition();
    SW::CaptureRightBoundarySpectrumInitialCondition();
  } else {
    W::ResetRightBoundaryEminusInitialCondition();
    W::CaptureRightBoundaryEminusInitialCondition(W::CellIntegratedWaveEnergy);
  }
  const double oldVolume = FieldLine::FluxTubeGeometry::SegmentVolumeM3(cap,0);
  FieldLine::FluxTubeGeometry::SetMagneticFluxWb(
      0,1.25*fieldT*areaM2,"B7 standalone right-end cache volume perturbation",1);
  const double newVolume = FieldLine::FluxTubeGeometry::SegmentVolumeM3(cap,0);
  if (cap->Thread==PIC::ThisThread) {
    double* energy = bins>1 ? cap->GetDatum_ptr(SW::SpectralWaveEnergy)
                            : cap->GetDatum_ptr(W::CellIntegratedWaveEnergy);
    for (int j=0; j<bins; ++j) energy[bins+j] *= 0.5;
  }
  if (bins>1) FL::Parallel::MPIAllGatherDatumStoredAtEdge(SW::SpectralWaveEnergy);
  else FL::Parallel::MPIAllGatherDatumStoredAtEdge(W::CellIntegratedWaveEnergy);
  const auto before = Read(line,bins,false);
  if (bins>1) {
    SW::EnforceRightBoundarySpectrumInitialCondition();
    FL::Parallel::MPIAllGatherDatumStoredAtEdge(SW::SpectralWaveEnergy);
    SW::UpdateIntegratedEnergyFromSpectrum(W::CellIntegratedWaveEnergy);
    for (int j=0; j<bins; ++j) expected[Index(cells-1,1,j,bins)] *= 1.25;
  } else {
    W::EnforceRightBoundaryEminusInitialCondition(W::CellIntegratedWaveEnergy);
  }
  FL::Parallel::MPIAllGatherDatumStoredAtEdge(W::CellIntegratedWaveEnergy);
  const auto after = Read(line,bins,false);
  Trace(trace,step,line,bins,after,expected);
  double maximumError = 0;
  for (std::size_t i=0; i<expected.size(); ++i)
    maximumError = std::max(maximumError,std::abs(expected[i]-after.energies[i]));
  const double signedChange = after.ownedEnergy-before.ownedEnergy;
  const double targetChange = bins>1 ? 2.25 : 1.5;
  // Predict the cap receipt from captured data and geometry, independently
  // of the writer's readback. The target is E_cached for integrated storage
  // or E_cached V_after/V_before in each resolved bin. The observed operand
  // is the full inventory change summed once per owner. If the writer skips
  // its overwrite, the observed change is zero while the obligation remains.
  double expectedCapJ = 0;
  for (int j = 0; j < bins; ++j) {
    const auto k = Index(cells-1,1,j,bins);
    expectedCapJ += expected[k] - before.energies[k];
  }
  const double cacheLedgerError = std::abs(signedChange-expectedCapJ);
  result.metrics.emplace_back("native_initializer_projection_error_j",projectionError,roundoffJ,"<=","magnetic J");
  result.metrics.emplace_back("imposed_cache_change_j",signedChange,targetChange,"reported","magnetic J");
  result.metrics.emplace_back("expected_cache_change_j",expectedCapJ,targetChange,"reported","magnetic J");
  result.metrics.emplace_back("imposed_cache_signed_error_j",std::abs(signedChange-targetChange),roundoffJ,"<=","magnetic J");
  result.metrics.emplace_back("imposed_cache_max_bin_error_j",maximumError,roundoffJ,"<=","magnetic J");
  result.metrics.emplace_back("cache_whole_line_ledger_error_j",cacheLedgerError,roundoffJ,"<=","magnetic J");
  return projectionError<=roundoffJ && maximumError<=roundoffJ &&
         std::abs(signedChange-targetChange)<=roundoffJ && cacheLedgerError<=roundoffJ &&
         std::abs(newVolume/oldVolume-1.25)<=varianceRelative &&
         before.uniqueOwners && after.uniqueOwners && after.replicaError==0;
}

Result RunNative() {
  Result result;
  const auto context = GetExecutionContext();
  if (context.inputPath.empty()) {
    result.status = Status::Skip;
    result.message = "requires the explicit process-exclusive B7 bundle";
    return result;
  }
  const int bins = SW::IsActive() ? nativeBins : 1;
  Input input;
  if (!All(ReadInput(context.inputPath,bins,input) && !context.artifactDirectory.empty())) {
    result.message = "invalid B7 request or missing artifact directory";
    return result;
  }
  if (!All(A::CurrentRunPurpose()==A::RunPurpose::ControlledDiagnostic &&
           Background::ConfiguredProvider()==Background::Provider::Analytic &&
           FL::nFieldLine==1 && PIC::nTotalSpecies==1 && W::ActiveFlag &&
           !W::ParticleCouplingMode && PIC::ParticleBuffer::GetAllPartNum()==0 &&
           A::PendingWaveContributionsEmpty() &&
#ifdef _OPENMP
           omp_get_max_threads()==1 &&
#endif
           (PIC::nTotalThreads==1 || PIC::nTotalThreads==2))) {
    result.message = "B7 requires a fresh legacy host with coupling off and an empty, one-line analytic fixture";
    return result;
  }
  auto& line = FL::FieldLinesAll[0];
  if (!All(!line.ExternallyManagedGeometry && line.GetTotalSegmentNumber()>=cells)) {
    result.message = "B7 fixture needs 128 available segments with no existing material owner";
    return result;
  }
  const double epoch = Background::SimulationTimeSeconds();
  const bool varying = input.mode=="varying" || input.mode=="reflection";
  Background::SnapshotStore::Instance().ResetForTests();
  const auto geometry = StageGeometry(line,input.polarity,varying,input.speedScale);
  const auto owner = line.RegisterGeometryOwner("b7-stationary-transport",epoch);
  if (!All(owner.ok())) {
    result.message = "failed to register B7 stationary geometry";
    return result;
  }
  const auto source = SourceLifecycle::InitializeFreshDiagnosticLayout();
  if (!All(source.ok())) {
    result.message = source.ok() ? "B7 source layout rejected by peer" : source.message;
    return result;
  }

  auto configuration = Run::Active().get();
  auto& waves = configuration.turbulence;
  const bool applicability = input.mode=="cascade-applicability";
  // Freeze the analytic wave owner's mass convention independently of
  // the particle mass used for B9 exchange. This pins n and rho together.
  if (applicability && !All(std::abs(PIC::CPLR::SWMF::MeanPlasmaAtomicMass/
                             1.66053906660e-27-1)<1e-12)) {
    result.message = "B11 cascade witness requires the analytic 1 amu wave background";
    return result;
  }
  waves.coupling = T::CouplingPolicy::Disabled;
  waves.advectionEnabled = input.mode=="pulse" || input.mode=="varying" || input.mode=="boundary";
  waves.reflectionEnabled = input.mode=="reflection";
  waves.cascadeEnabled = input.mode=="cascade" || input.applicabilityCascade;
  waves.shockInjectionEnabled = false;
  waves.periodicBoundaries = false;
  waves.cflSafety = 0.8;
  waves.reflectionCoefficient = 1.0;
  waves.cascadeCoefficient = applicability ? 0.8 : 20.0;
  waves.perpendicularCorrelationLengthM = applicability ? 1e7 : 1e5;
  waves.innerBoundary.policy = input.mode=="boundary" ? T::BoundaryPolicy::SpecifiedIncomingEnergy : T::BoundaryPolicy::TransparentOutflow;
  waves.innerBoundary.value = input.mode=="boundary" ? 3 : 0;
  waves.outerBoundary.policy = input.mode=="boundary" ? T::BoundaryPolicy::SpecifiedIncomingFlux : T::BoundaryPolicy::TransparentOutflow;
  waves.outerBoundary.value = input.mode=="boundary" ? 0.15 : 0;
  auto installed = Run::InstallActive(configuration);
  if (installed.ok()) installed = T::SetActiveConfiguration(waves);
  if (!All(installed.ok())) {
    result.message = installed.ok() ? "B7 configuration rejected by peer" : installed.message;
    return result;
  }
  const int steps = applicability ? input.applicabilitySteps : input.mode=="varying" ? 32 : input.mode=="pulse" ? 2 : 1;
  const double dtS = applicability ? 2400.0/steps : input.mode=="varying" ? 10 : input.mode=="pulse" ? 5 :
      input.mode=="cascade" ? 1 : 40;
  AccountAdiabaticCoolingFlag = false;
  PIC::BC::UserDefinedParticleInjectionFunction = NoInjection;
  PIC::ParticleWeightTimeStep::GlobalTimeStep[0] = dtS;
  PIC::ParticleWeightTimeStep::GlobalTimeStepInitialized = true;
  const A::ScopedVelocityGradientFixture zeroGradient(std::array<double,9>{});

  const auto seed = Seed(input,bins);
  const double tau = speedMPerS*steps*dtS/(cells*lengthM);
  CheckVariableFaceProbes(input,bins,tau);
  PublishSeed(line,bins,seed);
  std::ostringstream trace;
  trace << std::setprecision(17) << "step,cell,owner,branch,bin,actual_magnetic_j,expected_magnetic_j\n";
  auto initial = Read(line,bins,false);
  Trace(trace,0,line,bins,initial,seed);
  double viewError = 0, varianceError = 0, helicityError = 0, replicaError = initial.replicaError;
  double relativeL2 = 0, maxCellError = 0, maxFluxErrorJ = 0, energyClosure = 0;
  double boundaryJ = 0, dissipationJ = 0, changesWithNoSourceJ = 0, leakageJ = 0;
  std::uint64_t limiterCount = 0, actualSubsteps = 0;
  bool admissible = initial.uniqueOwners && initial.nonnegative && initial.energies==seed;
  auto cascadePrediction = seed;
  double seedRemainingJ = 1;
  for (int step = 1; step <= steps; ++step) {
    amps_time_step();
    const auto current = Read(line,bins,true);
    const auto audit = T::PICAdapter::LastStepLedger();
    limiterCount += audit.limiterActivations + audit.rejectedUpdates;
    actualSubsteps += audit.coreSubcycles;
    boundaryJ += audit.boundaryExchangeJ;
    dissipationJ += audit.physicalDissipationJ;
    changesWithNoSourceJ += std::abs(audit.shockSourceJ) + std::abs(audit.particleExchangeJ);
    admissible = admissible && current.uniqueOwners && current.nonnegative;
    replicaError = std::max(replicaError,current.replicaError);
    viewError = std::max(viewError,current.totalsError);
    varianceError = std::max(varianceError,current.relativeDensityError);
    helicityError = std::max(helicityError,current.helicityError);
    energyClosure = std::max(energyClosure,std::abs(current.ownedEnergy-initial.ownedEnergy-boundaryJ+dissipationJ));

    std::vector<double> expected;
    if (input.mode=="pulse") expected = PulseExpected(seed,bins,input.polarity,step);
    else if (input.mode=="varying") expected = VariableExpected(input,bins,step*dtS);
    else if (input.mode=="boundary") expected = BoundaryExpected(seed,bins,input.polarity);
    else if (input.mode=="reflection") expected = ReflectionExpected(seed,bins,waves.reflectionCoefficient,dtS);
    else if (applicability) {
      // Use the independent discrete recurrence before comparing the
      // refinement sequence with the continuous sink/Poisson solutions.
      if (input.applicabilityCascade)
        cascadePrediction = CascadeExpected(cascadePrediction,bins,0.8/1e7,dtS);
      expected = cascadePrediction;
      seedRemainingJ = current.energies[Index(cells/2-1,0,input.applicabilityBin,bins)];
      admissible = admissible && boundaryJ==0;
    } else expected = CascadeExpected(seed,bins,waves.cascadeCoefficient/waves.perpendicularCorrelationLengthM,dtS);
    if (step==1 || step==steps) Trace(trace,step,line,bins,current,expected);
    for (int b = 0; b < 2; ++b)
      for (int j = 0; j < bins; ++j) {
        double error = 0, norm = 0, actualEnergy = 0;
        for (int i = 0; i < cells; ++i) {
          const auto k = Index(i,b,j,bins);
          const double diff = current.energies[k]-expected[k];
          // A cascade tail can be representable even when its square
          // underflows. Compute L2 norms without squaring the tail into
          // a structural zero. Exact zero-branch checks still apply.
          error = std::hypot(error,diff);
          norm = std::hypot(norm,expected[k]);
          actualEnergy += current.energies[k];
          maxCellError = std::max(maxCellError,std::abs(diff));
        }
        if (norm > 0) relativeL2 = std::max(relativeL2,error/norm);
        else leakageJ = std::max(leakageJ,actualEnergy);
      }

    if (input.mode=="pulse") {
      for (int b = 0; b < 2; ++b) {
        const int direction = input.polarity*(1-2*b);
        const int face = cells/2-1+(direction>0);
        for (int j = 0; j < bins; ++j) {
          const double signedActual = InventoryFluxJ(seed,current.energies,face,b,j,bins,direction);
          const double signedExpected = InventoryFluxJ(seed,expected,face,b,j,bins,direction);
          maxFluxErrorJ = std::max(maxFluxErrorJ,std::abs(signedActual-signedExpected));
        }
      }
    }
    for (auto& probe : input.probes) {
      const int direction = input.polarity*(1-2*probe.branch);
      const double actual = InventoryFluxJ(seed,current.energies,probe.face,
                                           probe.branch,probe.bin,bins,direction);
      const double exact = AnalyticFluxJ(input,probe,bins,direction,tau*step/steps);
      probe.maximumFluxErrorJ = std::max(probe.maximumFluxErrorJ,std::abs(actual-exact));
      maxFluxErrorJ = std::max(maxFluxErrorJ,probe.maximumFluxErrorJ);
    }

    const double ledgerError = std::abs(current.ownedEnergy-initial.ownedEnergy-
                                        (Sum(expected)-Sum(seed)));
    if (input.mode=="boundary" || input.mode=="cascade" || applicability)
      admissible = admissible && ledgerError<=roundoffJ;
  }

  const double geometryTolerance = varying ? 2e-5 : 1e-12;
  const double cellTolerance = input.mode=="reflection" ? 3e-7 : roundoffJ;
  const double fluxTolerance = input.mode=="varying" ? input.fluxToleranceJ : roundoffJ;
  const std::uint64_t expectedSubsteps = input.mode=="boundary" ? 3 : steps;
  result.metrics = {
    {"max_relative_volume_error",geometry.maxVolumeError,geometryTolerance,"<=","dimensionless"},
    {"max_relative_speed_error",geometry.maxSpeedError,geometryTolerance,"<=","dimensionless"},
    {"max_plasma_speed",geometry.maxVelocity,0,"=","m/s"},
    {"max_owner_replica_j",replicaError,0,"=","magnetic J"},
    {"max_branch_total_view_error",viewError,roundoffJ,"<=","magnetic J"},
    {"max_relative_density_error",varianceError,varianceRelative,"<=","dimensionless"},
    {"max_helicity_error",helicityError,varianceRelative,"<=","dimensionless"},
    {"max_global_signed_ledger_error",energyClosure,roundoffJ,"<=","magnetic J"},
    {"max_abs_cell_error",maxCellError,input.mode=="varying"?0:cellTolerance,
        input.mode=="varying"?"reported":"<=","magnetic J"},
    {"max_relative_profile_L2",relativeL2,input.mode=="varying"?profileRelative:0,
        input.mode=="varying"?"<=":"reported","dimensionless"},
    {"max_signed_face_error",maxFluxErrorJ,fluxTolerance,"<=","magnetic J"},
    {"inactive_bin_leakage_j",leakageJ,0,"=","magnetic J"},
    {"unrequested_source_j",changesWithNoSourceJ,0,"=","magnetic J"},
    {"boundary_j",boundaryJ,0,"reported","magnetic J"},
    {"dissipation_j",dissipationJ,0,"reported","magnetic J"},
    {"substep_count",double(actualSubsteps),double(expectedSubsteps),"=","count"},
    {"limiter_or_rejection_count",double(limiterCount),0,"=","count"}
  };
  if (applicability) {
    result.metrics.emplace_back("seed_remaining_j",seedRemainingJ,0,"reported","magnetic J");
    result.metrics.emplace_back("wave_mass_density_kg_m3",Density(0,false)*
        PIC::CPLR::SWMF::MeanPlasmaAtomicMass,0,"reported","kg/m^3");
  }
  for (const auto& probe : input.probes) {
    const std::string tag = "_b"+std::to_string(probe.branch)+"_k"+std::to_string(probe.bin);
    result.metrics.emplace_back("probe_face"+tag,probe.face,0,"reported","index");
    result.metrics.emplace_back("backtrace_margin"+tag,probe.minimumBacktraceMargin,input.supportMargin,">=","s/L");
    result.metrics.emplace_back("speed_control_flux_shift"+tag,probe.minimumSpeedControlJ,
                                fluxTolerance,">","magnetic J");
    result.metrics.emplace_back("signed_flux_error"+tag,probe.maximumFluxErrorJ,
                                fluxTolerance,"<=","magnetic J");
  }
  for (const auto& metric : result.metrics) {
    if (metric.comparison=="=") admissible = admissible && metric.value==metric.tolerance;
    if (metric.comparison=="<=") admissible = admissible && metric.value<=metric.tolerance;
    if (metric.comparison==">=") admissible = admissible && metric.value>=metric.tolerance;
    if (metric.comparison==">") admissible = admissible && metric.value>metric.tolerance;
  }
  if (input.mode=="boundary")
    admissible = RightBoundaryCache(line,bins,steps+1,trace,result) && admissible;

  const auto payload = trace.str();
  Output::ArtifactMetadata metadata;
  metadata.schemaVersion = "srcsep-b7-native-trace-v1";
  metadata.recordCount = static_cast<std::size_t>(std::count(payload.begin(),payload.end(),'\n')-1);
  metadata.configurationFingerprint = Background::CurrentConfigurationFingerprint();
  const std::string file = "b7-trace-rank-"+std::to_string(PIC::ThisThread)+".csv";
  const auto saved = Output::WriteTransactional(context.artifactDirectory,file,payload,metadata);
  if (!All(saved.status.ok())) {
    result.message = "could not save native B7 owner and replica trace";
    return result;
  }
  result.artifacts.push_back(context.artifactDirectory+"/"+file);
  result.configuration = {"mode="+input.mode,"polarity="+std::to_string(input.polarity),
      "stationary-U=0","legacy-operator-verification","magnetic-storage-J",
      "host-steps="+std::to_string(steps),"host-dt-s="+std::to_string(dtS)};
  if (input.speedScale != 1) result.configuration.push_back("control=speed-scale-"+std::to_string(input.speedScale));
  result.status = All(admissible) ? Status::Pass : Status::Fail;
  result.message = result.status==Status::Pass ? "native B7 owner and analytical transport or operator agree"
                                              : "native B7 oracle or ownership score failed; see metrics and trace";
  return result;
}

} // namespace

Descriptor B7NativeDescriptor() {
  Descriptor d;
  d.id = "B7N01";
  d.name = "Legacy two-wave native stationary transport";
  d.group = "legacy-two-wave-native";
  d.description = "Advance the native host with stationary prescribed tube geometry and score signed transport or isolated legacy reflection/cascade.";
  d.initialization = InitializationLevel::NativeStorage;
  d.runtime = RuntimeClass::Extended;
  d.tags = {"native-process-exclusive"};
  d.seedCapability = SeedCapability::Deterministic;
  d.repeatSupported = false;
  d.seedPolicy = "deterministic stationary tube with no injected particles";
  d.stateIsolation = "one selected callback per fresh process with explicit B7 input";
  d.supportedBuildModes = "analytic CPU field line, one OpenMP worker, one or two MPI ranks, integrated or resolved legacy owner";
  d.callback = RunNative;
  return d;
}

} }
