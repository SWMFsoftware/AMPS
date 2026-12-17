#include "sep_coronal_cme/matched_shock_transport.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
namespace CME = SEP::CoronalCME;

// Constant-area stationary shock. x increases downstream in metres.
// Supply the same diffusivity at all momenta to isolate spatial storage
// and flux errors from log-momentum integration and coefficient fitting.
constexpr double u1 = 1.6e6, u2 = 5.e5, kappaUp = 8.e10, kappaDown = 5.e10;
constexpr double upstreamM = 4.e5, downstreamM = 3.e5;
constexpr double sinkPerS = 5., sourcePerS = 1.e6;
constexpr double logWidth = .025;
constexpr std::size_t bins = 36;

struct Error {
  double shockTrace = 0., upstreamLoss = 0., downstreamLoss = 0., balance = 0.;
};

Error Evaluate(int sideCells, double shockHalfM) {
  // For zero initial density, one backward Euler step of length 1/s
  // exactly solves the numerical resolvent (s-L)g=Q. Compare with the
  // continuum-in-x resolvent below. This avoids a time integration
  // error and makes spurious storage in the shock cell observable.
  CME::PlanarShockGrid grid;
  for (int i = sideCells; i >= 0; --i)
    grid.positionFacesM.push_back(-shockHalfM-(upstreamM-shockHalfM)*i/sideCells);
  for (int i = 0; i <= sideCells; ++i)
    grid.positionFacesM.push_back(shockHalfM+(downstreamM-shockHalfM)*i/sideCells);
  for (std::size_t j = 0; j <= bins; ++j)
    grid.momentumFacesSI.push_back(7.3e-21*std::exp(j*logWidth));

  CME::PlanarShockStep step;
  step.durationS = 1./sinkPerS;
  step.u1MPerS = u1;
  step.u2MPerS = u2;
  step.precursorM = step.transitionM = 100.;
  step.seedProtonsPerS = sourcePerS;

  const auto cells = grid.positionFacesM.size()-1;
  const auto shock = static_cast<std::size_t>(sideCells);
  const auto& faces = grid.positionFacesM;
  CME::ShockTubeMetric metric;
  metric.shockNormalAreaM2 = 1.;
  metric.faceAreaM2.assign(cells+1, 1.);
  metric.smoothDivergencePerS.assign(cells, 0.);
  std::vector<double> centers;
  for (std::size_t i = 0; i < cells; ++i) {
    centers.push_back(i == shock ? 0. : (faces[i]+faces[i+1])/2.);
    metric.beginVolumeM3.push_back(faces[i+1]-faces[i]);
    metric.faceRelativeVelocityMPerS.push_back(i <= shock ? u1 : u2);
  }
  metric.endVolumeM3 = metric.beginVolumeM3;
  metric.faceRelativeVelocityMPerS.push_back(u2);
  for (std::size_t j = 0; j < bins; ++j)
    for (std::size_t i = 0; i < cells; ++i)
      metric.diffusionResistanceSPerM.push_back(
          (centers[i]-(i == 0 ? faces.front() : centers[i-1]))/
          (i <= shock ? kappaUp : kappaDown));
  const auto result = CME::AdvanceTubeShock(grid, step, metric,
                                           std::vector<double>(cells*bins, 0.));
  if (!result.ok()) throw std::runtime_error(result.status.message);

  // On either constant-coefficient side kappa*g'' - u*g' - s*g = 0.
  // Upstream g(-L1)=0 gives a sinh profile. Downstream g'(L2)=0 gives
  // an exponential pair with the growing component fixed by that
  // derivative. The currents below are per unit trace density at x=0.
  const double beta1 = std::hypot(u1, 2.*std::sqrt(kappaUp*sinkPerS))/(2.*kappaUp);
  const double beta2 = std::hypot(u2, 2.*std::sqrt(kappaDown*sinkPerS))/(2.*kappaDown);
  const double plus = u2/(2.*kappaDown)+beta2;
  const double minus = -sinkPerS/(kappaDown*plus);
  const double reflected = -minus/plus*std::exp((minus-plus)*downstreamM);
  const double upstreamCurrent = u1/2.-kappaUp*beta1/std::tanh(beta1*upstreamM);
  const double downstreamCurrent = u2-kappaDown*(minus+reflected*plus)/(1.+reflected);
  const double escape = downstreamCurrent-upstreamCurrent;
  // Current discontinuity plus upward momentum transport balances the
  // source. Keep the shared log-bin convention so only the spatial
  // solve is discretized in this comparison. g_j is integrated over
  // one log momentum bin [protons/m^3]. Each current is in protons/s.
  const double upwardRate = (u1-u2)/(3.*logWidth);
  const double upstreamEdge = kappaUp*beta1*std::exp(-u1*upstreamM/(2.*kappaUp))/
      std::sinh(beta1*upstreamM);
  const double downstreamEdge = u2*(std::exp(minus*downstreamM)+
      reflected*std::exp(plus*downstreamM))/(1.+reflected);
  double incoming = sourcePerS, upstream = 0., downstream = 0.;
  Error error;
  for (std::size_t j = 0; j < bins; ++j) {
    const double trace = incoming/(escape+upwardRate);
    incoming = upwardRate*trace;
    upstream += upstreamEdge*trace*step.durationS;
    downstream += downstreamEdge*trace*step.durationS;
    error.shockTrace = std::max(error.shockTrace,
        std::abs(result.value.numberPerM3[j*cells+shock]/trace-1.));
  }
  const auto& balance = result.value.balance;
  error.upstreamLoss = std::abs(balance.upstreamExit/upstream-1.);
  error.downstreamLoss = std::abs(balance.downstreamExit/downstream-1.);
  error.balance = std::max(balance.energyBalanceRelative, balance.numberBalanceRelative);
  return error;
}
}  // namespace

int main() {
  try {
    std::cout << std::setprecision(10);
    std::vector<Error> errors;
    for (const int cells : {16, 32, 64}) {
      // Shrink the shock storage in the same proportion as the side
      // grid. The artificial storage has no continuum surface volume.
      const double halfWidth = downstreamM/(2.*cells+1.);
      const auto e = Evaluate(cells, halfWidth);
      errors.push_back(e);
      std::cout << "side_cells=" << cells << " shock_half_m=" << halfWidth
                << " trace=" << e.shockTrace << " upstream=" << e.upstreamLoss
                << " downstream=" << e.downstreamLoss << " ledger=" << e.balance << '\n';
    }
    const auto thick = Evaluate(64, 4.e4);
    std::cout << "fixed_shock_half_m=40000 trace=" << thick.shockTrace
              << " upstream=" << thick.upstreamLoss << " downstream=" << thick.downstreamLoss
              << " ledger=" << thick.balance << '\n';
    // An explicitly under-resolved shock can conserve particles and
    // energy while giving a wrong resolvent. The independently known
    // spatial error must detect this control with the same side grid.
    for (std::size_t i = 1; i < errors.size(); ++i)
      if (!(errors[i].shockTrace < .4*errors[i-1].shockTrace &&
            errors[i].upstreamLoss < .4*errors[i-1].upstreamLoss &&
            errors[i].downstreamLoss < .4*errors[i-1].downstreamLoss))
        throw std::runtime_error("shock resolvent failed spatial refinement");
    const auto& last = errors.back();
    if (!(std::max({last.shockTrace, last.upstreamLoss, last.downstreamLoss}) < .002 &&
          thick.shockTrace > .05 && std::max(thick.balance,last.balance) < 1.e-12))
      throw std::runtime_error("resolved and under-resolved shock cases were not distinguished");
    std::cout << "[BDAY-SHOCK-RESOLVENT01] PASS spatial_trace_and_terminal_currents\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
