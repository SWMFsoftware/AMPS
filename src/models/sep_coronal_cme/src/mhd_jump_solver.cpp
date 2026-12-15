#include "sep_coronal_cme/mhd_jump_solver.h"

#include "sep_coronal_cme/constants.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace SEP { namespace CoronalCME { namespace {

bool Finite(double value) { return std::isfinite(value); }

double SafeScale(double a, double b = 0.0) {
  return std::max({std::abs(a), std::abs(b), 1.0e-300});
}

double TangentialFluxResidual(Vec3 first, Vec3 second, double operands) {
  const double difference = Norm(second-first);
  if (!Finite(difference) || !Finite(operands))
    return std::numeric_limits<double>::infinity();
  // Each Cartesian flux evaluation contains a normal projection, a
  // tangential projection and a difference of two products. Near switch-on
  // the net transverse flux can be many orders below either downstream
  // term. Allow the forward roundoff of those transverse flux operands
  // before dividing by the physical net flux. Exclude unrelated normal
  // scales so a tiny transverse stress lost during Cartesian projection
  // remains a failure of representability. Keep the original normalization
  // and caller tolerance on discrepancies beyond this arithmetic allowance.
  const double roundoff = 16.0*std::numeric_limits<double>::epsilon()*operands;
  return std::max(0.0,difference-roundoff)/SafeScale(Norm(first),Norm(second));
}

Vec3 Tangential(Vec3 value, Vec3 normal) {
  return value - Dot(value, normal) * normal;
}

double EnergyFlux(const MhdPrimitiveState& state, Vec3 normal,
                  double shockSpeedMPerS, double gammaAdiabatic) {
  const Vec3 shockVelocity = state.velocityMPerS -
      shockSpeedMPerS * normal;
  const double normalVelocity = Dot(shockVelocity, normal);
  const double normalField = Dot(state.magneticFieldT, normal);
  const double magneticSquared = Dot(state.magneticFieldT,
                                     state.magneticFieldT);
  const double totalSpecificFlux =
      0.5 * state.massDensityKgM3 * Dot(shockVelocity, shockVelocity) +
      gammaAdiabatic / (gammaAdiabatic - 1.0) * state.pressurePa +
      magneticSquared / Constants::kVacuumPermeabilityHPerM;
  return normalVelocity * totalSpecificFlux - normalField *
      Dot(shockVelocity, state.magneticFieldT) /
      Constants::kVacuumPermeabilityHPerM;
}

struct Candidate {
  bool valid = false;
  MhdPrimitiveState downstream;
};

Candidate DownstreamForCompression(
    const MhdPrimitiveState& upstream, Vec3 normal, double shockSpeedMPerS,
    long double compression, long double amplification) {
  Candidate result;
  if (!(compression > 1.0)) return result;
  const double mu0 = Constants::kVacuumPermeabilityHPerM;
  const double labNormal1 = Dot(upstream.velocityMPerS, normal);
  const double normalVelocity1 = labNormal1 - shockSpeedMPerS;
  const Vec3 tangentialVelocity1 = Tangential(upstream.velocityMPerS, normal);
  const double normalField = Dot(upstream.magneticFieldT, normal);
  const Vec3 tangentialField1 = Tangential(upstream.magneticFieldT, normal);
  const double massFlux = upstream.massDensityKgM3 * normalVelocity1;
  if (massFlux == 0.0) return result;
  const long double normalVelocity2 = normalVelocity1 / compression;
  // Keep the amplification solved by the regular branch. Reconstructing it
  // from two almost equal normal speeds breaks weakly oblique switch-on
  // limits, even when the rounded compression itself is very accurate.
  if (!Finite(static_cast<double>(amplification))) return result;
  const Vec3 tangentialField2 = static_cast<double>(amplification)*tangentialField1;
  const Vec3 tangentialVelocity2 = tangentialVelocity1 +
      normalField / (mu0 * massFlux) *
      (tangentialField2 - tangentialField1);
  const double pressure2 = upstream.pressurePa +
      upstream.massDensityKgM3 * normalVelocity1 * normalVelocity1 *
          (1.0 - 1.0 / compression) +
      (Dot(tangentialField1, tangentialField1) -
       Dot(tangentialField2, tangentialField2)) / (2.0 * mu0);
  if (!(Finite(pressure2) && pressure2 > 0.0)) return result;
  result.downstream.massDensityKgM3 =
      compression * upstream.massDensityKgM3;
  result.downstream.pressurePa = pressure2;
  result.downstream.velocityMPerS = tangentialVelocity2 +
      (normalVelocity2 + shockSpeedMPerS) * normal;
  result.downstream.magneticFieldT = tangentialField2 +
      normalField * normal;
  result.valid = true;
  return result;
}

RankineHugoniotResiduals ComputeResiduals(
    const MhdPrimitiveState& upstream,
    const MhdPrimitiveState& downstream, Vec3 normal,
    double shockSpeedMPerS, double gammaAdiabatic) {
  const double mu0 = Constants::kVacuumPermeabilityHPerM;
  const Vec3 velocity1 = upstream.velocityMPerS - shockSpeedMPerS * normal;
  const Vec3 velocity2 = downstream.velocityMPerS - shockSpeedMPerS * normal;
  const double vn1 = Dot(velocity1, normal), vn2 = Dot(velocity2, normal);
  const double bn1 = Dot(upstream.magneticFieldT, normal);
  const double bn2 = Dot(downstream.magneticFieldT, normal);
  const Vec3 vt1 = Tangential(velocity1, normal);
  const Vec3 vt2 = Tangential(velocity2, normal);
  const Vec3 bt1 = Tangential(upstream.magneticFieldT, normal);
  const Vec3 bt2 = Tangential(downstream.magneticFieldT, normal);
  RankineHugoniotResiduals result;
  const double mass1 = upstream.massDensityKgM3 * vn1;
  const double mass2 = downstream.massDensityKgM3 * vn2;
  result.mass = std::abs(mass2 - mass1) / SafeScale(mass1, mass2);
  result.normalMagnetic = std::abs(bn2 - bn1) /
      SafeScale(Norm(upstream.magneticFieldT), Norm(downstream.magneticFieldT));
  const Vec3 electric1 = vn1 * bt1 - bn1 * vt1;
  const Vec3 electric2 = vn2 * bt2 - bn2 * vt2;
  const double electricOperands = std::abs(vn1)*Norm(bt1) +
      std::abs(vn2)*Norm(bt2) + std::abs(bn1)*Norm(vt1) + std::abs(bn2)*Norm(vt2);
  result.tangentialElectric = TangentialFluxResidual(electric1,electric2,electricOperands);
  const double normalMomentum1 = upstream.massDensityKgM3 * vn1 * vn1 +
      upstream.pressurePa + Dot(bt1, bt1) / (2.0 * mu0);
  const double normalMomentum2 = downstream.massDensityKgM3 * vn2 * vn2 +
      downstream.pressurePa + Dot(bt2, bt2) / (2.0 * mu0);
  result.normalMomentum = std::abs(normalMomentum2 - normalMomentum1) /
      SafeScale(normalMomentum1, normalMomentum2);
  const Vec3 tangentialMomentum1 = mass1 * vt1 -
      bn1 / mu0 * bt1;
  const Vec3 tangentialMomentum2 = mass2 * vt2 -
      bn2 / mu0 * bt2;
  const double momentumOperands = std::abs(mass1)*Norm(vt1) +
      std::abs(mass2)*Norm(vt2) + (std::abs(bn1)*Norm(bt1) + std::abs(bn2)*Norm(bt2))/mu0;
  result.tangentialMomentum = TangentialFluxResidual(
      tangentialMomentum1,tangentialMomentum2,momentumOperands);
  const double energy1 = EnergyFlux(upstream, normal,
                                    shockSpeedMPerS, gammaAdiabatic);
  const double energy2 = EnergyFlux(downstream, normal,
                                    shockSpeedMPerS, gammaAdiabatic);
  result.totalEnergy = std::abs(energy2 - energy1) /
      SafeScale(energy1, energy2);
  result.maximum = std::max({result.mass, result.normalMagnetic,
      result.tangentialElectric, result.normalMomentum,
      result.tangentialMomentum, result.totalEnergy});
  return result;
}

bool StrictlyIncreasing(const std::vector<double>& values) {
  for (std::size_t index = 1; index < values.size(); ++index) {
    if (!(Finite(values[index]) && values[index] > values[index - 1]))
      return false;
  }
  return !values.empty() && Finite(values.front());
}

std::size_t LowerInterval(const std::vector<double>& grid, double value) {
  const auto upper = std::upper_bound(grid.begin(), grid.end(), value);
  if (upper == grid.begin()) return 0;
  if (upper == grid.end()) return grid.size() - 2;
  return static_cast<std::size_t>(upper - grid.begin() - 1);
}

}  // namespace

Core::Result<MhdCharacteristicSpeeds> EvaluateMhdCharacteristics(
    const MhdPrimitiveState& state, Vec3 normal, double gammaAdiabatic) {
  normal = Unit(normal);
  if (!(state.massDensityKgM3 > 0.0 && state.pressurePa > 0.0 &&
        gammaAdiabatic > 1.0 && Norm(normal) > 0.0 &&
        Finite(state.velocityMPerS.x) && Finite(state.velocityMPerS.y) &&
        Finite(state.velocityMPerS.z) && Finite(state.magneticFieldT.x) &&
        Finite(state.magneticFieldT.y) && Finite(state.magneticFieldT.z))) {
    return Core::Result<MhdCharacteristicSpeeds>::Failure(
        Core::StatusCode::InvalidState,
        "MHD characteristics require positive rho/p/gamma and finite vectors");
  }
  const double fieldSquared = Dot(state.magneticFieldT, state.magneticFieldT);
  const double normalField = Dot(state.magneticFieldT, normal);
  const double soundSquared = gammaAdiabatic * state.pressurePa /
      state.massDensityKgM3;
  const double alfvenSquared = fieldSquared /
      (Constants::kVacuumPermeabilityHPerM * state.massDensityKgM3);
  const double normalAlfvenSquared = normalField * normalField /
      (Constants::kVacuumPermeabilityHPerM * state.massDensityKgM3);
  const double sum = soundSquared + alfvenSquared;
  const double discriminant = std::max(0.0,
      sum * sum - 4.0 * soundSquared * normalAlfvenSquared);
  MhdCharacteristicSpeeds result;
  result.soundSpeedMPerS = std::sqrt(soundSquared);
  result.alfvenSpeedMPerS = std::sqrt(alfvenSquared);
  result.normalAlfvenSpeedMPerS = std::sqrt(normalAlfvenSquared);
  result.fastSpeedMPerS = std::sqrt(0.5 * (sum + std::sqrt(discriminant)));
  result.slowSpeedMPerS = std::sqrt(std::max(0.0,
      0.5 * (sum - std::sqrt(discriminant))));
  if (fieldSquared > 0.0) {
    result.obliquityRad = std::acos(std::max(0.0, std::min(1.0,
        std::abs(normalField) / std::sqrt(fieldSquared))));
    result.plasmaBeta = 2.0 * Constants::kVacuumPermeabilityHPerM *
        state.pressurePa / fieldSquared;
  } else {
    result.obliquityRad = 0.0;
    result.plasmaBeta = std::numeric_limits<double>::infinity();
  }
  return Core::Result<MhdCharacteristicSpeeds>::Success(result);
}

Core::Result<MhdShockSolution> SolveObliqueFastShock(
    const MhdPrimitiveState& upstream, Vec3 outwardNormal,
    double shockNormalSpeedMPerS, double gammaAdiabatic,
    double residualTolerance) {
  const Vec3 normal = Unit(outwardNormal);
  if (!(Norm(normal) > 0.0 && Finite(shockNormalSpeedMPerS) &&
        gammaAdiabatic > 1.0 && residualTolerance > 0.0)) {
    return Core::Result<MhdShockSolution>::Failure(
        Core::StatusCode::InvalidConfiguration,
        "shock solve requires a normal, gamma>1, and positive tolerance");
  }
  auto upstreamCharacteristics = EvaluateMhdCharacteristics(
      upstream, normal, gammaAdiabatic);
  if (!upstreamCharacteristics.ok()) {
    return Core::Result<MhdShockSolution>::Failure(
        upstreamCharacteristics.status.code,
        upstreamCharacteristics.status.message);
  }
  const double inflow = shockNormalSpeedMPerS -
      Dot(upstream.velocityMPerS, normal);
  if (!(inflow > 0.0)) {
    return Core::Result<MhdShockSolution>::Failure(
        Core::StatusCode::InvalidState,
        "candidate front is an expansion/outflow in the shock frame");
  }
  const double fastMach = inflow /
      upstreamCharacteristics.value.fastSpeedMPerS;
  if (!(fastMach > 1.0)) {
    return Core::Result<MhdShockSolution>::Failure(
        Core::StatusCode::OutOfDomain,
        "candidate front is sub-fast and has no fast-shock downstream state");
  }
  const double maximumCompression = (gammaAdiabatic + 1.0) /
      (gammaAdiabatic - 1.0);
  const double mu0 = Constants::kVacuumPermeabilityHPerM;
  const Vec3 transverseField = Tangential(upstream.magneticFieldT, normal);
  const double normalField = Dot(upstream.magneticFieldT, normal);
  const long double dynamicPressure =
      static_cast<long double>(upstream.massDensityKgM3) * inflow * inflow;
  const long double gas = upstream.pressurePa / dynamicPressure;
  const long double normalMagnetic = static_cast<long double>(normalField) *
      normalField / (mu0 * dynamicPressure);
  const long double transverseMagnetic = Dot(transverseField, transverseField) /
      (mu0 * dynamicPressure);
  const long double enthalpy = gammaAdiabatic / (gammaAdiabatic - 1.0);
  long double compression = 0.0L;
  long double amplification = 1.0L;
  if (transverseField.x == 0.0 && transverseField.y == 0.0 &&
      transverseField.z == 0.0) {
    // Exact parallel (including the gas-dynamic field-null limit). A
    // continuous normal field cancels from the flux jump. The regular
    // gas-dynamic root still has to pass the normal-Alfven ordering below.
    // A switch-on shock at the singular ordering requires a separate
    // prescription for its transverse field and is unsupported here.
    compression = maximumCompression /
        (1.0 + 2.0 * gammaAdiabatic * gas / (gammaAdiabatic - 1.0));
  } else {
    // Let r=rho2/rho1, a=B_n^2/(mu0*rho1*u1^2), t=B_t^2/(mu0*rho1*u1^2)
    // and d=1-a*r. All are dimensionless and u1 is the shock-frame inflow.
    // From the tangential jumps B_t2/B_t1=1+k, k=(r-1)/d.
    // Solve in k so the inverse map r=1+k*(1-a)/(1+a*k) retains the
    // correct field even when r is within roundoff of its pole. Divide
    // the energy jump by r-1 and multiply by d^2. For a=0 this reduces
    // to the perpendicular jump. No small-angle floor is used.
    const auto inverse = [&](long double k) {
      const long double d = (1-normalMagnetic)/(1+normalMagnetic*k);
      return std::make_pair(1+k*d,d);
    };
    const auto energy = [&](long double r,long double d) {
      return d*d*(2*enthalpy-(r+1)-2*enthalpy*gas*r) +
          transverseMagnetic*r*((r-enthalpy)*d -
              (enthalpy-1)*r*(1-normalMagnetic));
    };
    const auto physical = [&](long double k,long double r,long double d) {
      // Normal momentum in units of rho1*u1^2. K^2-1=k*(2+k)
      // remains well conditioned on both sides of the weak-shock regime.
      return d > 0 && r < maximumCompression &&
          gas+k*d/r > 0.5L*transverseMagnetic*k*(2+k);
    };

    // The regular fast branch ends at the first pressure zero, the
    // normal-Alfven pole or the hydrodynamic compression cap. Before the
    // pole P2 is strictly concave in r and P2(1)>0. Thus invalid pressure
    // trials bound the connected interval from above. The inverse map
    // never crosses the pole. Expand k only to the first sign change
    // or invalid state, then refine to a physical sign-changing bracket.
    long double left = 0.0L;
    long double right = 1.0L;
    bool physicalBracket = false;
    if (normalMagnetic < 1.0L && energy(1.0L,1.0L-normalMagnetic) > 0.0L) {
      for (int expansion = 0; expansion < std::numeric_limits<double>::max_exponent;
           ++expansion) {
        const auto trial = inverse(right);
        if (!physical(right,trial.first,trial.second)) break;
        if (energy(trial.first,trial.second) <= 0.0L) {
          physicalBracket = true;
          break;
        }
        left = right;
        right *= 2;
      }
      for (int iteration = 0; iteration < 160; ++iteration) {
        const long double middle = left + (right-left)/2;
        if (!(left < middle && middle < right)) break;
        const auto trial = inverse(middle);
        if (!physical(middle,trial.first,trial.second)) {
          right = middle;
        } else if (energy(trial.first,trial.second) <= 0.0L) {
          physicalBracket = true;
          right = middle;
        } else {
          left = middle;
        }
      }
    }
    if (!physicalBracket) {
      return Core::Result<MhdShockSolution>::Failure(
          Core::StatusCode::NumericalFailure,
          "fast-shock energy root not isolated within its regular physical interval");
    }
    const long double k = left+(right-left)/2;
    compression = inverse(k).first;
    amplification = 1+k;
  }

  // Recover lab-frame primitives and check the original (undivided) fluxes.
  // The physical interval and algebra above supply the candidate only.
  const Candidate root = DownstreamForCompression(
      upstream, normal, shockNormalSpeedMPerS, compression, amplification);
  if (!root.valid) {
    return Core::Result<MhdShockSolution>::Failure(
        Core::StatusCode::NumericalFailure,
        "bracketed shock root did not produce a downstream state");
  }
  auto downstreamCharacteristics = EvaluateMhdCharacteristics(
      root.downstream, normal, gammaAdiabatic);
  if (!downstreamCharacteristics.ok()) {
    return Core::Result<MhdShockSolution>::Failure(
        downstreamCharacteristics.status.code,
        downstreamCharacteristics.status.message);
  }
  const double downstreamInflow = shockNormalSpeedMPerS -
      Dot(root.downstream.velocityMPerS, normal);
  // Resolve the entropy increase above the roundoff of the two logarithms.
  // Subfast and numerically unresolved weak shocks remain separate statuses.
  const double entropy = std::log(root.downstream.pressurePa /
      upstream.pressurePa) - gammaAdiabatic * std::log(compression);
  if (!(compression > 1.0 && compression < maximumCompression &&
        entropy > 8.0 * std::numeric_limits<double>::epsilon() &&
        downstreamInflow > downstreamCharacteristics.value.normalAlfvenSpeedMPerS &&
        downstreamInflow < downstreamCharacteristics.value.fastSpeedMPerS)) {
    return Core::Result<MhdShockSolution>::Failure(
        Core::StatusCode::InvalidState,
        "root fails compression, entropy, or fast-characteristic ordering");
  }
  const RankineHugoniotResiduals residuals = ComputeResiduals(
      upstream, root.downstream, normal, shockNormalSpeedMPerS,
      gammaAdiabatic);
  if (!(Finite(residuals.maximum) && residuals.maximum <= residualTolerance)) {
    return Core::Result<MhdShockSolution>::Failure(
        Core::StatusCode::NumericalFailure,
        "accepted branch exceeds normalized Rankine-Hugoniot tolerance");
  }
  MhdShockSolution result;
  result.downstream = root.downstream;
  result.upstreamCharacteristics = upstreamCharacteristics.value;
  result.downstreamCharacteristics = downstreamCharacteristics.value;
  result.compressionRatio = compression;
  result.upstreamFastMach = fastMach;
  result.upstreamAlfvenMach = upstreamCharacteristics.value.alfvenSpeedMPerS > 0.0
      ? inflow / upstreamCharacteristics.value.alfvenSpeedMPerS
      : std::numeric_limits<double>::infinity();
  result.entropyLogIncrement = entropy;
  result.residuals = residuals;
  result.branch = Norm(Tangential(upstream.magneticFieldT, normal)) < 1.0e-14 *
      std::max(Norm(upstream.magneticFieldT), 1.0e-30)
      ? "regular-parallel-fast" : "regular-oblique-fast";
  return Core::Result<MhdShockSolution>::Success(std::move(result));
}

Core::Result<CriticalMachQuery> QueryCriticalMach(
    const CriticalMachTable& table, double beta, double obliquityRad,
    double gammaAdiabatic, MachConvention requestedConvention,
    bool exactNormalFieldIsZero) {
  if (table.version.empty() || table.checksum.empty() ||
      table.betaGrid.size() < 2 || table.obliquityGridRad.size() < 2 ||
      !StrictlyIncreasing(table.betaGrid) ||
      !StrictlyIncreasing(table.obliquityGridRad) ||
      table.values.size() != table.betaGrid.size() *
          table.obliquityGridRad.size() ||
      std::abs(table.obliquityGridRad.front()) > 1.0e-14 ||
      std::abs(table.obliquityGridRad.back() - 0.5 * Constants::kPi) >
          1.0e-14) {
    return Core::Result<CriticalMachQuery>::Failure(
        Core::StatusCode::DataIntegrityFailure,
        "critical-Mach table is malformed or lacks [0,pi/2] coverage");
  }
  for (double value : table.values) {
    if (!(Finite(value) && value > 0.0)) {
      return Core::Result<CriticalMachQuery>::Failure(
          Core::StatusCode::DataIntegrityFailure,
          "critical-Mach table contains a nonpositive/nonfinite value");
    }
  }
  if (std::abs(table.gammaAdiabatic - gammaAdiabatic) > 1.0e-12 ||
      table.convention != requestedConvention) {
    return Core::Result<CriticalMachQuery>::Failure(
        Core::StatusCode::InvalidConfiguration,
        "critical-Mach EOS or Mach convention does not match the run");
  }
  if (!(Finite(beta) && beta >= 0.0 && Finite(obliquityRad) &&
        obliquityRad >= 0.0 && obliquityRad <= 0.5 * Constants::kPi)) {
    return Core::Result<CriticalMachQuery>::Failure(
        Core::StatusCode::InvalidConfiguration,
        "critical-Mach query has invalid beta or obliquity");
  }
  if (requestedConvention == MachConvention::NormalAlfven &&
      exactNormalFieldIsZero) {
    return Core::Result<CriticalMachQuery>::Success(
        {CriticalQueryValidity::NormalAlfvenInapplicable, 0.0,
         "exact B_n=0 has no finite normal-Alfven Mach query"});
  }
  if (beta < table.betaGrid.front() || beta > table.betaGrid.back()) {
    return Core::Result<CriticalMachQuery>::Success(
        {CriticalQueryValidity::BetaOutsideCoverage, 0.0,
         "upstream beta is outside the versioned table"});
  }
  const std::size_t i = LowerInterval(table.betaGrid, beta);
  const std::size_t j = LowerInterval(table.obliquityGridRad, obliquityRad);
  const double betaWeight = (beta - table.betaGrid[i]) /
      (table.betaGrid[i + 1] - table.betaGrid[i]);
  const double thetaWeight =
      (obliquityRad - table.obliquityGridRad[j]) /
      (table.obliquityGridRad[j + 1] - table.obliquityGridRad[j]);
  const std::size_t columns = table.obliquityGridRad.size();
  const auto at = [&](std::size_t row, std::size_t column) {
    return table.values[row * columns + column];
  };
  const double lower = (1.0 - thetaWeight) * at(i, j) +
      thetaWeight * at(i, j + 1);
  const double upper = (1.0 - thetaWeight) * at(i + 1, j) +
      thetaWeight * at(i + 1, j + 1);
  return Core::Result<CriticalMachQuery>::Success(
      {CriticalQueryValidity::Valid,
       (1.0 - betaWeight) * lower + betaWeight * upper, ""});
}

Core::Result<CriticalityDecision> ApplyCriticalityPolicy(
    double matchingMachNumber, const CriticalMachQuery& query,
    bool sourceRequiresSupercritical, CriticalityMissPolicy policy) {
  if (!(Finite(matchingMachNumber) && matchingMachNumber > 0.0)) {
    return Core::Result<CriticalityDecision>::Failure(
        Core::StatusCode::InvalidConfiguration,
        "criticality classification requires a positive matching Mach number");
  }
  CriticalityDecision result;
  if (query.validity == CriticalQueryValidity::Valid) {
    result.criticalityAvailable = true;
    result.supercritical = matchingMachNumber > query.value;
    result.sourceEligible = !sourceRequiresSupercritical || result.supercritical;
    return Core::Result<CriticalityDecision>::Success(result);
  }
  if (!sourceRequiresSupercritical &&
      policy == CriticalityMissPolicy::DiagnosticOnlyFast) {
    result.sourceEligible = true;
    return Core::Result<CriticalityDecision>::Success(result);
  }
  if (policy == CriticalityMissPolicy::ExcludeSourceBudgeted) {
    result.excludedWithoutRenormalization = true;
    return Core::Result<CriticalityDecision>::Success(result);
  }
  return Core::Result<CriticalityDecision>::Failure(
      Core::StatusCode::OutOfDomain,
      "critical-Mach coverage miss is fatal under the selected policy");
}

Core::Result<CriticalCoverageLedger> PreflightCriticalCoverage(
    const CriticalMachTable& table,
    const std::vector<CriticalCoverageSample>& samples,
    double gammaAdiabatic, MachConvention convention,
    double maximumAreaFraction, double maximumNumberFraction,
    double maximumEnergyFraction) {
  if (!(maximumAreaFraction >= 0.0 && maximumAreaFraction <= 1.0 &&
        maximumNumberFraction >= 0.0 && maximumNumberFraction <= 1.0 &&
        maximumEnergyFraction >= 0.0 && maximumEnergyFraction <= 1.0)) {
    return Core::Result<CriticalCoverageLedger>::Failure(
        Core::StatusCode::InvalidConfiguration,
        "critical-coverage budgets must lie in [0,1]");
  }
  CriticalCoverageLedger result;
  for (const auto& sample : samples) {
    if (!(sample.areaM2 >= 0.0 && sample.incidentNumberRatePerS >= 0.0 &&
          sample.incidentKineticEnergyRateW >= 0.0)) {
      return Core::Result<CriticalCoverageLedger>::Failure(
          Core::StatusCode::InvalidConfiguration,
          "critical-coverage physical measures must be nonnegative");
    }
    result.candidateAreaM2 += sample.areaM2;
    result.candidateNumberRatePerS += sample.incidentNumberRatePerS;
    result.candidateEnergyRateW += sample.incidentKineticEnergyRateW;
    auto query = QueryCriticalMach(table, sample.beta, sample.obliquityRad,
        gammaAdiabatic, convention, sample.exactNormalFieldIsZero);
    if (!query.ok()) {
      return Core::Result<CriticalCoverageLedger>::Failure(
          query.status.code, query.status.message);
    }
    if (query.value.validity != CriticalQueryValidity::Valid) {
      result.unavailableAreaM2 += sample.areaM2;
      result.unavailableNumberRatePerS += sample.incidentNumberRatePerS;
      result.unavailableEnergyRateW += sample.incidentKineticEnergyRateW;
    }
  }
  result.noCandidateSupport = result.candidateAreaM2 == 0.0 &&
      result.candidateNumberRatePerS == 0.0 &&
      result.candidateEnergyRateW == 0.0;
  result.areaFraction = result.candidateAreaM2 > 0.0
      ? result.unavailableAreaM2 / result.candidateAreaM2 : 0.0;
  result.numberFraction = result.candidateNumberRatePerS > 0.0
      ? result.unavailableNumberRatePerS / result.candidateNumberRatePerS : 0.0;
  result.energyFraction = result.candidateEnergyRateW > 0.0
      ? result.unavailableEnergyRateW / result.candidateEnergyRateW : 0.0;
  if (result.areaFraction > maximumAreaFraction ||
      result.numberFraction > maximumNumberFraction ||
      result.energyFraction > maximumEnergyFraction) {
    return Core::Result<CriticalCoverageLedger>::Failure(
        Core::StatusCode::OutOfDomain,
        "complete-history critical-Mach exclusion budget was exceeded");
  }
  return Core::Result<CriticalCoverageLedger>::Success(result);
}

} }  // namespace SEP::CoronalCME
