#include "sep_b7_transport_reference.h"
#include "sep_turbulence_core.h"

#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>

namespace {
namespace T = SEP::Turbulence;
namespace R = SEP::Testing::B7;

// Every dimensional constant in this fixture is in SI. Here L=A0=v0=1 in
// m, m², m/s, and the verification clock is seconds in the stationary tube.
constexpr double duration = 0.125;
constexpr double energyBudget = 3e-12;
constexpr int spectralBins = 2;

bool Check(bool condition, const std::string& name) {
  std::cout << (condition ? "PASS " : "FAIL ") << name << '\n';
  return condition;
}

T::State MakeState(int count, bool spectral, int polarity, bool varying) {
  T::State s;
  auto& c = s.configuration;
  c.source = spectral ? T::Source::SelfConsistentSpectral : T::Source::SelfConsistentIntegrated;
  c.representation = spectral ? T::Representation::Spectral : T::Representation::Integrated;
  c.spectralBins = spectralBins;
  c.shockInjectionEnabled = c.reflectionEnabled = c.cascadeEnabled = false;
  c.coupling = T::CouplingPolicy::Disabled;
  c.innerBoundary.policy = c.outerBoundary.policy = T::BoundaryPolicy::TransparentOutflow;
  c.periodicBoundaries = !varying && count>1;
  s.cells.resize(count);
  for (int i = 0; i < count; ++i) {
    const double x = (i+0.5)/count;
    auto& cell = s.cells[i];
    // A(x)=A0*(1+x/2) integrates exactly to A(mid)*Delta s.
    // c_sigma=sign(B)*sigma*v0*(1+x/4) with U=0.
    cell.lengthM = 1.0/count;
    cell.volumeM3 = cell.lengthM*(varying ? 1+x/2 : 1);
    cell.alfvenSpeedMPerS = varying ? 1+x/4 : 1;
    cell.massDensityKgPerM3 = cell.magneticFieldT = 1;
    cell.magneticPolarityAlongLine = polarity;
    if (spectral) cell.spectralEnergyJ.assign(2*spectralBins,0);
  }
  return s;
}

struct Profile {
  double amplitude;
  double offset;
  double phase;
  double center;
  double width;
};

const std::array<Profile,4> channels{{
  {0.25,1,0.2,0.50,0.20},{0.30,0.8,0.3,0.43,0.16},
  {0.15,0.4,1.5,0.50,0.20},{0.20,0.6,0.7,0.57,0.16}
}};

double FourierCellJ(const Profile& p, int i, int cells,
                    const std::complex<double>& factor) {
  const double waveNumber = 2*std::acos(-1.0);
  const double ds = 1.0/cells;
  // Analytic cell averaging of a sinusoid multiplies the centered value
  // by sinc(k ds/2). Keeping that factor avoids comparing point to cell.
  const double avg = std::sin(waveNumber*ds/2)/(waveNumber*ds/2);
  const auto position = std::polar(1.0,waveNumber*(i+0.5)*ds+p.phase);
  return ds*(p.offset+p.amplitude*avg*std::real(position*factor));
}

double Answer(int cells, int i, int branch, int channel, int polarity, bool varying,
              bool semidiscrete, double time) {
  const double k = 2*std::acos(-1.0);
  const int direction = polarity*(1-2*branch);
  const auto p = channels[2*branch+channel];
  if (varying) return R::PulseCellJ(double(i)/cells,double(i+1)/cells,time,
                                    direction,true,p.offset,p.center,p.width);
  // On the uniform periodic mesh a single Fourier mode is an eigenvector
  // of the semidiscrete upwind operator. Only the temporal comparison uses
  // lambda_h. Spatial comparison uses the exact continuum translation.
  const std::complex<double> lambda = semidiscrete
      ? -double(cells)*(1.0-std::polar(1.0,-direction*k/cells))
      : std::complex<double>(0,-direction*k);
  return FourierCellJ(p,i,cells,std::exp(lambda*time));
}

struct Run {
  bool success = true;
  std::array<double,4> norm{};
  double fluxErrorJ = 0;
  double conservationJ = 0;
  double capFluxJ = 0;
  std::uint64_t substeps = 0;
};

Run Transport(int cells, int steps, bool spectral, int polarity, bool varying, bool semidiscrete) {
  auto state = MakeState(cells,spectral,polarity,varying);
  const int bins = spectral ? spectralBins : 1;
  std::vector<std::array<double,4>> initial(cells);
  // Use distinct phase and amplitude (and distinct compact profiles for
  // variable coefficients) in the two channels of each stored branch.
  auto expected = [&](int i, int branch, int j, double time) {
    const double first = Answer(cells,i,branch,j,polarity,varying,semidiscrete,time);
    return spectral ? first : first+Answer(cells,i,branch,1,polarity,varying,semidiscrete,time);
  };
  for (int i = 0; i < cells; ++i)
    for (int branch = 0; branch < 2; ++branch)
      for (int j = 0; j < bins; ++j) {
        auto& cell = state.cells[i];
        const auto n = bins*branch+j;
        initial[i][n] = expected(i,branch,j,0);
        if (spectral) cell.spectralEnergyJ[n] = initial[i][n];
        else (branch == 0 ? cell.ePlusJ : cell.eMinusJ) = initial[i][n];
      }
  Run run;
  run.success = T::InitializeState(&state).ok();
  if (!run.success) return run;
  for (int i = 0; i < steps; ++i) {
    const auto result = T::Advance(&state,duration/steps);
    run.success = result.status.ok() && result.diagnostics.limiterActivations==0 &&
                  result.diagnostics.rejectedUpdates==0;
    if (!run.success) return run;
    run.substeps += result.diagnostics.advectionSubcycles;
    run.capFluxJ += result.ledger.innerBoundaryJ+result.ledger.outerBoundaryJ;
    for (const auto& cell : state.cells) {
      run.success = run.success && cell.ePlusJ>=0 && cell.eMinusJ>=0 &&
                    std::all_of(cell.spectralEnergyJ.begin(),cell.spectralEnergyJ.end(),
                                      [](double value){return value>=0;});
    }
    if (!run.success) return run;
  }
  for (int branch = 0; branch < 2; ++branch) {
    const int direction = polarity*(1-2*branch);
    const int face = direction > 0 ? cells*9/16 : cells*7/16;
    for (int j = 0; j < bins; ++j) {
      double norm = 0, residual = 0, cumulativeFluxError = 0, branchChange = 0;
      const int n = bins*branch+j;
      for (int i = 0; i < cells; ++i) {
        const auto& cell = state.cells[i];
        const double actual = spectral ? cell.spectralEnergyJ[n]
                                : branch == 0 ? cell.ePlusJ : cell.eMinusJ;
        const double reference = expected(i,branch,j,duration);
        const double error = actual-reference;
        if (varying && i < face) cumulativeFluxError += error;
        residual += error*error;
        norm += reference*reference;
        branchChange += actual-initial[i][n];
      }
      run.norm[n]=std::sqrt(residual/norm);
      run.conservationJ += branchChange;
      // Numerical upwind tails can reach a transparent cap before the
      // compact continuum profile does. Negative-going waves have one
      // outgoing cap on the left, so the channel's whole-line change
      // supplies that cap's signed flux. Positive-going waves have zero
      // incoming left flux. Then F_face=F_left+sum(E_initial-E_final).
      if (varying && direction<0) cumulativeFluxError -= branchChange;
      run.fluxErrorJ=std::max(run.fluxErrorJ,std::abs(cumulativeFluxError));
    }
  }
  run.conservationJ -= run.capFluxJ;
  return run;
}

bool Study(bool spectral, int polarity) {
  const int components = spectral ? 4 : 2;
  std::array<Run,3> uniform{}, varying{}, temporal{};
  bool clean = true;
  const std::string label = (spectral ? "resolved" : "integrated")+
                            std::string(polarity>0 ? "-aligned" : "-reversed");
  for (int level = 0; level < 3; ++level) {
    const int cells = 32<<level;
    // For spatial convergence dt scales as ds², so temporal error is
    // asymptotically smaller than the retained first-order flux error.
    const int steps = 32<<(2*level);
    uniform[level] = Transport(cells,steps,spectral,polarity,false,false);
    // A narrow separated channel needs twice the uniform mesh resolution
    // to reach the asymptotic regime at the same L2 and order thresholds.
    // Keep 32/64/128 for CV10-like uniform transport and use 64/128/256
    // for variable speed/area with the same dt proportional to dx squared.
    varying[level] = Transport(2*cells,4*steps,spectral,polarity,true,false);
    temporal[level] = Transport(64,64<<level,spectral,polarity,false,true);
    for (const auto* result : {&uniform[level],&varying[level],&temporal[level]})
      clean = clean && result->success && std::abs(result->conservationJ)<energyBudget;
    clean = clean && uniform[level].substeps==static_cast<unsigned>(steps) &&
            varying[level].substeps==static_cast<unsigned>(4*steps) &&
            temporal[level].substeps==static_cast<unsigned>(64<<level) &&
            std::abs(uniform[level].capFluxJ)<energyBudget &&
            std::abs(temporal[level].capFluxJ)<energyBudget &&
            varying[level].capFluxJ<=energyBudget;
  }
  for (int n = 0; n < components; ++n) {
    const double coarseOrder = std::log2(temporal[0].norm[n]/temporal[1].norm[n]);
    const double fineOrder = std::log2(temporal[1].norm[n]/temporal[2].norm[n]);
    const double uniformOrder = 0.5*std::log2(uniform[0].norm[n]/uniform[2].norm[n]);
    const double variableOrder = 0.5*std::log2(varying[0].norm[n]/varying[2].norm[n]);
    std::cout << std::setprecision(9) << label << " channel=" << n
              << " temporal_orders=" << coarseOrder << ',' << fineOrder
              << " spatial_orders=" << uniformOrder << ',' << variableOrder
              << " fine_L2=" << uniform[2].norm[n] << ',' << varying[2].norm[n] << '\n';
    clean = clean && coarseOrder>0.99 && coarseOrder<1.02 && fineOrder>0.99 && fineOrder<1.02 &&
        uniformOrder>=0.75 && variableOrder>=0.75 &&
        uniform[2].norm[n]<=0.08 && varying[2].norm[n]<=0.08;
  }
  std::cout << label << " variable signed-face error J="
            << varying[0].fluxErrorJ << ',' << varying[1].fluxErrorJ << ',' << varying[2].fluxErrorJ << '\n';
  clean = clean && varying[0].fluxErrorJ>varying[1].fluxErrorJ &&
          varying[1].fluxErrorJ>varying[2].fluxErrorJ && varying[2].fluxErrorJ<0.005;
  return Check(clean,label+" independent transport and signed-flux refinement");
}

bool Reflection(bool spectral) {
  auto state = MakeState(3,spectral,1,false);
  state.configuration.advectionEnabled = false;
  state.configuration.reflectionEnabled = true;
  state.configuration.reflectionCoefficient = 0.6;
  for (int i = 0; i < 3; ++i) {
    auto& cell = state.cells[i];
    cell.dLnAlfvenSpeeddsPerM = i == 2 ? 0 : 0.25;
    cell.ePlusJ = i == 0 ? 4 : 1;
    cell.eMinusJ = i == 0 ? 1 : 4;
    if (spectral) {
      cell.spectralEnergyJ[1] = cell.ePlusJ;
      cell.spectralEnergyJ[3] = cell.eMinusJ;
    }
  }
  if (!T::InitializeState(&state).ok()) return false;
  const auto advance = T::Advance(&state,5);
  bool clean = advance.status.ok();
  for (int i = 0; i < 3; ++i) {
    const auto& cell = state.cells[i];
    // S constant, D'= -C_R v_A |d ln(v_A)/ds| D. Reflection may
    // change either branch sign but keeps each spectral bin's sum.
    const double d = (i==0 ? 3 : -3)*(i==2 ? 1 : std::exp(-0.6*0.25*5));
    clean = clean && std::abs((cell.ePlusJ-cell.eMinusJ)-d)<energyBudget &&
                     std::abs((cell.ePlusJ+cell.eMinusJ)-5)<energyBudget;
    if (spectral) clean = clean && cell.spectralEnergyJ[0]==0 && cell.spectralEnergyJ[2]==0;
  }
  return Check(clean,spectral?"resolved reflection":"integrated reflection");
}

double SpectralZ(double t) {
  // Seed bin 0 (4 J) and terminal bin 1 (1 J). The reduced 2-bin
  // Poisson chain has S(z)=e^-z[5+4z]. Integrate dt/dz=1/sqrt(S(z))
  // independently and invert by bracketing.
  auto timeAt = [](double z) {
    auto f = [](double u){return 1/std::sqrt(std::exp(-u)*(5+4*u));};
    constexpr int panels = 128;
    const double h = z/panels;
    double sum = f(0)+f(z);
    for (int i = 1; i < panels; ++i)
      sum += (i%2==0 ? 2 : 4)*f(i*h);
    return h*sum/3;
  };
  double lower = 0, upper = std::sqrt(5.0)*t;
  for (int i = 0; i < 50; ++i) {
    const double mid = (lower+upper)/2;
    (timeAt(mid)<t ? lower : upper) = mid;
  }
  return (lower+upper)/2;
}

bool Cascade(bool spectral) {
  constexpr double dtTotal = 0.2;
  const double z = SpectralZ(dtTotal);
  const double integratedAnswer = 5/std::pow(1+std::sqrt(5.0)*dtTotal/2,2);
  std::array<double,3> errors{};
  bool clean = true;
  for (int level = 0; level < 3; ++level) {
    auto state = MakeState(1,spectral,1,false);
    state.configuration.advectionEnabled = false;
    state.configuration.cascadeEnabled = true;
    state.configuration.cascadeCoefficient = state.configuration.perpendicularCorrelationLengthM = 1;
    auto& cell = state.cells[0];
    cell.ePlusJ = 4;
    cell.eMinusJ = 1;
    if (spectral) {
      cell.spectralEnergyJ[0] = 4;
      cell.spectralEnergyJ[3] = 1;
    }
    if (!T::InitializeState(&state).ok()) return false;
    double lossJ = 0;
    const int steps = 32<<level;
    for (int i = 0; i < steps; ++i) {
      const auto result = T::Advance(&state,dtTotal/steps);
      if (!result.status.ok()) return false;
      lossJ += result.ledger.physicalDissipationJ;
      clean = clean && result.diagnostics.limiterActivations==0;
    }
    clean = clean && std::abs(cell.ePlusJ+cell.eMinusJ+lossJ-5)<energyBudget && lossJ>0;
    if (spectral) {
      errors[level] = std::abs(cell.spectralEnergyJ[0]-4*std::exp(-z))+
          std::abs(cell.spectralEnergyJ[1]-4*z*std::exp(-z))+
          std::abs(cell.spectralEnergyJ[3]-std::exp(-z));
      clean = clean && cell.spectralEnergyJ[2]==0;
    } else {
      errors[level] = std::abs(cell.ePlusJ+cell.eMinusJ-integratedAnswer);
      clean = clean && std::abs(cell.ePlusJ/cell.eMinusJ-4)<energyBudget;
    }
  }
  const double order = 0.5*std::log2(errors[0]/errors[2]);
  std::cout << (spectral?"resolved":"integrated") << " cascade first-order=" << order
            << " fine_error_j=" << errors[2] << '\n';
  return Check(clean && order>=0.9 && order<=1.1 && errors[2]<0.02,
               spectral?"resolved cascade and terminal loss":"integrated cascade and immediate sink");
}

bool FixedReservoir(bool spectral) {
  auto s = MakeState(2,spectral,1,false);
  s.configuration.periodicBoundaries = false;
  s.configuration.innerBoundary.policy = T::BoundaryPolicy::FixedReservoir;
  auto& first = s.cells.front();
  first.ePlusJ = 2;
  if (spectral) first.spectralEnergyJ[1] = 2;
  if (!T::InitializeState(&s).ok()) return false;
  const auto result = T::Advance(&s,0.125);
  // The fixed-reservoir inflow samples the cap-adjacent density itself.
  // This datum is distinct from the native capture/restore cache. With
  // C=1/4, +0.5 J enters the tube and moves between its two cells.
  bool keepShape = !spectral || (first.spectralEnergyJ[0]==0 && first.spectralEnergyJ[1]==2 &&
                                s.cells.back().spectralEnergyJ[1]==0.5);
  return Check(result.status.ok() && first.ePlusJ==2 && s.cells.back().ePlusJ==0.5 &&
                 result.ledger.innerBoundaryJ==0.5 && result.ledger.outerBoundaryJ==0 && keepShape,
               spectral?"resolved cap fixed-reservoir flux":"integrated cap fixed-reservoir flux");
}
} // namespace

int main() {
  bool success = true;
  for (bool spectral : {false,true}) {
    for (int polarity : {-1,1}) success = Study(spectral,polarity) && success;
    success = Reflection(spectral) && success;
    success = Cascade(spectral) && success;
    success = FixedReservoir(spectral) && success;
  }
  return success ? 0 : 1;
}
