#ifndef AMPS_ECSIM_PARTICLE_UNITS_H
#define AMPS_ECSIM_PARTICLE_UNITS_H

#include "../units/pic_units_normalization.h"

#ifdef __CUDACC__
#define AMPS_ECSIM_UNITS_HD __host__ __device__
#else
#define AMPS_ECSIM_UNITS_HD
#endif

namespace PIC::FieldSolver::Electromagnetic::ECSIM::Units {

// SI defines c in metres per second. The field equations use centimetres
// per second in SI builds and c=1 in NORM builds.
inline constexpr double LightSpeedSI=299792458.0;
inline constexpr double LightSpeedGaussian=100.0*LightSpeedSI;

// These scalars travel by value into CUDA launch parameters. Device code can
// apply the same conversion without reading PIC::Units::Factors (host state).
struct cParticleUnitFactors {
  double chargeToCode;
  double massToCode;
  double chargeToSolver;
  double massToSolver;
  double momentToSolver;
};

struct cParticleChargeMass {
  double qCode;
  double mCode;
  double qGaussian;
  double mGaussian;
};

#ifdef AMPS_ECSIM_P15_DIAGNOSTICS
enum class UnitUse { ScalarDeposit, AvxDeposit, MassMatrixQom, NetCharge, LegacyMoment, CentreMoment };
// Capture the operands actually consumed by the caller. For a charge-to-mass
// or net-charge row, before/after holds the consumed coefficient twice. For
// a moment row it holds the marker moment before and after conversion.
void ReportUnitUse(UnitUse site,int species,const cParticleChargeMass& units,double before,double after);
#endif

inline cParticleUnitFactors NormalizedParticleUnits(const picunits::Factors& factors) {
  // The same normalized variables enter the mover and the field solver.
  // These are precisely the multipliers used by si2no_q and si2no_m.
  return {factors.Si2NoQ,factors.Si2NoM,factors.Si2NoQ,factors.Si2NoM,1.0};
}

inline constexpr cParticleUnitFactors SIParticleUnits(double cGaussian) {
  // q_G [statC] = q_SI [C] c_G [cm/s]/10, m_G [g] = 10^3 m_SI [kg].
  // With B_G = 10^4 B_SI, q_G B_G/(m_G c_G) = q_SI B_SI/m_SI.
  // mu_G [erg/G] = (10^7/10^4) mu_SI [J/T] = 10^3 mu_SI.
  return {1.0,1.0,0.1*cGaussian,1.0e3,1.0e3};
}

AMPS_ECSIM_UNITS_HD inline cParticleChargeMass ParticleChargeMass(
    double chargeSI,double massSI,const cParticleUnitFactors& factors) {
  return {chargeSI*factors.chargeToCode,massSI*factors.massToCode,
          chargeSI*factors.chargeToSolver,massSI*factors.massToSolver};
}

AMPS_ECSIM_UNITS_HD inline double MuToGaussian(const cParticleUnitFactors& factors) {
  return factors.momentToSolver;
}

}

#undef AMPS_ECSIM_UNITS_HD
#endif
