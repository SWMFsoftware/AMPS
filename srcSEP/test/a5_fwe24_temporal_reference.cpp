// Reference-only refinement. The caller supplies the F2 mesh side and CSV
// path, so a non-nominal pre-score time study can run each resolution once.
#include "../util/sep_finite_wave_a5_fwe24_fixture.h"
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <exception>
#include <iostream>
#include <string>
namespace {
using namespace SEP::Validation::FiniteWaveEnergy::A5Reference;
using namespace SEP::Validation::FiniteWaveEnergy::A5Fixture;
void TemporalStudy(unsigned side, const std::string& output) {
  const auto setup = PrepareChart();
  if (side != 81 && side != 161 && side != 321) throw std::invalid_argument("F2 chart side");
  const auto radius = (side-1)/2;
  const Real step = 0.24L / radius;
  const auto tensor = MakeChartMesh(setup.chart, step, radius);
  const auto& mesh = tensor.mesh;
  const auto initial = InitialGaussian(tensor, step, 0.02L, setup.w);
  const auto n = mesh.nodes.size();
  const auto v0 = PopulationMoments(mesh, initial).varianceEnergyJ2;
  const ErrorControl rk{1e-11L,1e-19L,1e-22L,0.2L};
  std::ofstream out;
  out.exceptions(std::ios::badbit | std::ios::failbit);
  out.open(output);
  out << std::setprecision(std::numeric_limits<Real>::max_digits10)
      << "cut,quantity,coarse,fine,change,coarse_steps,fine_steps,max_fraction,min_accepted_fine_population\n";
  auto coarse = initial, fine = initial;
  std::size_t fineSteps=0;
  Real maxFraction=0;
  auto refine = [&](const std::vector<Real>& grid, Real weight, State& y) {
    // Bisect actual accepted intervals, including steps already restricted
    // by embedded error control. Record minima of the evolving solution at
    // these cuts; production FWE24 does not clip or renormalize the solution.
    fineSteps=0;
    maxFraction=0;
    Real minPopulation = *std::min_element(y.begin(),y.begin()+n);
    for (auto dt : grid) {
      auto half = rk;
      half.maximumStepS = dt/2;
      for (unsigned h=0; h<2; ++h) {
        std::vector<Real> accepted;
        auto next=Integrate(mesh,y,dt/2,weight,half,&accepted);
        if (accepted.size()>1) {
          // An adaptive half can subdivide further for stability. Replay
          // the identical RK5(4) evolution with the public RHS, observing
          // stage zero of each seven-stage attempt. That argument is its
          // *accepted* starting state, also on a retry. Trials which were
          // rejected never contribute to the recorded population minimum.
          std::size_t calls=0;
          const auto replay=IntegrateRates(y,n,dt/2,half,[&](const State& x,State& dx) {
            if (calls++%7 == 0)
              minPopulation=std::min(minPopulation,*std::min_element(x.begin(),x.begin()+n));
            dx=Derivative(mesh,x,weight);
          });
          if (replay!=next || calls%7!=0) throw std::runtime_error("accepted-state replay differs");
        }
        fineSteps += accepted.size();
        for (Real actual : accepted) maxFraction=std::max(maxFraction,actual/dt);
        y.swap(next);
        minPopulation = std::min(minPopulation,*std::min_element(y.begin(),y.begin()+n));
      }
    }
    return minPopulation;
  };
  for (const char* label : {"T","2T"}) {
    std::vector<Real> grid;
    coarse = Integrate(mesh,coarse,setup.t,Weight,rk,&grid);
    const auto minimum = refine(grid,Weight,fine);
    auto quantities = [&](const State& y) {
      return std::array<Real,3>{{y[n]/setup.w[0], y[n+1]/setup.w[1],
                                 PopulationMoments(mesh,y).varianceEnergyJ2 - v0}};
    };
    const auto x = quantities(coarse), y = quantities(fine);
    const char* names[] = {"plus_ratio","minus_ratio","delta_var_j2"};
    for (unsigned i=0; i<3; ++i)
      out << label << ',' << names[i] << ',' << x[i] << ',' << y[i] << ',' << std::abs(x[i]-y[i])
          << ',' << grid.size() << ',' << fineSteps << ',' << maxFraction << ',' << minimum << '\n';
  }
  if (side < 321) {
    // L1 compares the full fixed-wave probability vector, rather than a
    // moment which could hide oppositely signed coordinate discrepancies.
    std::vector<Real> grid;
    coarse = Integrate(mesh,initial,setup.t,0,rk,&grid);
    fine = initial;
    refine(grid,0,fine);
    Real change=0;
    for (std::size_t i=0; i<n; ++i) change += std::abs(coarse[i]-fine[i]);
    out << "T,fixed_L1,0,0," << change << ',' << grid.size() << ',' << fineSteps << ',' << maxFraction << ",0\n";
  }
  out.close();
}
}

int main(int argc, char** argv) {
  if (argc != 3) return 2;
  try {
    TemporalStudy(
        std::stoul(argv[1]), argv[2]);
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
