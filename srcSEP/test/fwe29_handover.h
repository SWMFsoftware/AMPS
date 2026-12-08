// FWE29 items 11 and 12. These assertions consume the actual handover from
// the assembled driver before the final WKB half-step changes its accounts.
#ifndef SRCSEP_TEST_FWE29_HANDOVER_H
#define SRCSEP_TEST_FWE29_HANDOVER_H
#include "sep_a5_chronology.h"
#include <cmath>
#include <cstring>
#include <stdexcept>

namespace Fwe29Handover {
namespace A=SEP::Validation::FiniteWaveEnergy::A5;
namespace E=SEP::Validation::FiniteWaveEnergy::A4;

inline void CheckProjection(const A::WKB::ExternalSpectralAccount& before,
    const A::CollisionProjectionAudit& readback,const A::OuterTransaction& t) {
  const auto& after=readback.account;
  if(before.lastSnapshotIdentity!=t.first.afterIdentity ||
      readback.operation.beforeIdentity!=t.first.afterIdentity ||
      readback.operation.afterIdentity!=t.collisionSnapshotIdentity ||
      after.lastSnapshotIdentity!=t.collisionSnapshotIdentity ||
      after.originSnapshotIdentity!=before.originSnapshotIdentity ||
      t.second.beforeIdentity!=after.lastSnapshotIdentity)
    throw std::runtime_error("FWE29 collision projection broke the account or operation chain");
  // A read of the collision budgets adds zero escaped magnetic J or action
  // J s. Compare all authoritative integer words AND each binary64 display,
  // remainder and bound, including the sign bit of zero.
  for(auto field:{&A::WKB::ExternalSpectralAccount::lowerMagneticExact,
      &A::WKB::ExternalSpectralAccount::upperMagneticExact,
      &A::WKB::ExternalSpectralAccount::lowerActionExact,
      &A::WKB::ExternalSpectralAccount::upperActionExact}) {
    for(unsigned h=0;h<4;++h)
      if((before.*field)[h].words!=(after.*field)[h].words)
        throw std::runtime_error("FWE29 collision projection changed an exact escape account");
  }
  using Account=A::WKB::ExternalSpectralAccount;
  for(auto field:{&Account::lowerMagneticJ,&Account::upperMagneticJ,
      &Account::lowerActionJs,&Account::upperActionJs,&Account::lowerMagneticRoundoffJ,
      &Account::upperMagneticRoundoffJ,&Account::lowerActionRoundoffJs,&Account::upperActionRoundoffJs,
      &Account::lowerMagneticDiagnosticBoundJ,&Account::upperMagneticDiagnosticBoundJ,
      &Account::lowerActionDiagnosticBoundJs,&Account::upperActionDiagnosticBoundJs}) {
    const auto& x=before.*field;
    const auto& y=after.*field;
    if(std::memcmp(x.data(),y.data(),x.size()*sizeof(double))!=0)
      throw std::runtime_error("FWE29 collision projection changed an escape diagnostic");
  }
}

inline void CheckLedgers(const E::Ledger& old,long double u,const E::Ledger& reset) {
  // Eq. 2.5 and Eq. 2.6 use the Alfvén speed at the CLOSED cut.
  // Waves carry total energy 2 W_sigma and momentum 2 W_sigma/(sigma u).
  // Recompute from the actual particle and branch increments independently
  // of the residual fields returned by the engine.
  const long double dK=old.particleEnergyChangeJ,dp=old.particleParallelMomentumChangeKgMPerS;
  const auto& w=old.magneticChangeJ;
  if(!(u>0 && std::abs(dK+2*(w[0]+w[1]))<=old.energyBoundJ &&
      std::abs(dp+2*(w[0]-w[1])/u)<=old.pseudomomentumBoundKgMPerS))
    throw std::runtime_error("FWE29 closed collision energy or momentum balance");
  for(unsigned b=0;b<2;++b) {
    const long double speed=b==0?u:-u;
    if(!(std::abs(w[b]+(dK+speed*dp)/4)<=old.branchBoundJ[b]))
      throw std::runtime_error("FWE29 closed branch partition balance");
  }
  for(auto value:{reset.particleEnergyChangeJ,reset.particleParallelMomentumChangeKgMPerS,
      reset.totalEnergyResidualJ,reset.canonicalPseudomomentumResidualKgMPerS,reset.energyBoundJ,
      reset.pseudomomentumBoundKgMPerS,reset.backgroundParallelReceiptKgMPerS})
    if(value!=0)throw std::runtime_error("FWE29 collision ledger retained a previous substep");
  for(auto field:{&E::Ledger::magneticChangeJ,&E::Ledger::projectedMagneticChangeJ,
      &E::Ledger::branchResidualJ,&E::Ledger::branchBoundJ})
    for(auto value:reset.*field)
      if(value!=0)throw std::runtime_error("FWE29 collision branch retained a previous substep");
}
}
#endif
