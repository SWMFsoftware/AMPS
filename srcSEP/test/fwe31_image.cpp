// The A4 rollback record contains the prepared jump targets and coefficients
// as well as momenta, rates, clock anchors, event indices and keyed streams.
// A5 additionally owns immutable backgrounds, reservoirs, exact escape
// accounts, material validity intervals, migration state and outer receipts.
#include "fwe31_image.h"
#include "../util/sep_finite_wave_cell_record.h"
namespace F=SEP::Validation::FiniteWaveEnergy;
namespace A=F::A5;
namespace {
std::ostringstream Stream() {
  std::ostringstream out;
  out.imbue(std::locale::classic());
  out<<std::hexfloat<<std::setprecision(std::numeric_limits<long double>::max_digits10);
  return out;
}
template<class Range> void Values(std::ostream& out,const Range& values) {
  out<<values.size()<<'[';
  for(const auto& x:values)out<<x<<',';
  out<<']';
}
void Domain(std::ostream& o,const F::A4::RC::DomainContract& d) {
  o<<int(d.authority)<<','<<d.provenance<<','<<d.plasmaCompositionIdentity<<','<<d.thermalStateIdentity<<','
   <<d.maximumDeltaBOverB<<','<<d.maximumKThermalIonGyroradius<<','<<d.thermalIonGyroradiusM<<','
   <<d.maximumAlfvenSpeedOverC<<','<<d.ionInertialLengthM<<','<<d.maximumKIonInertialLength<<','
   <<d.ionCyclotronFrequencyRadPerS<<','<<d.maximumWaveFrequencyOverIonCyclotron<<';';
}
void Snapshot(std::ostream& o,const A::PW::Snapshot& s) {
  // Stored identity alone would miss a mutation to a cell without an
  // accompanying revision. Read both the binding and the numerical data.
  o<<s.identity<<','<<s.backgroundIdentity<<','<<s.configurationFingerprint<<','<<s.initializerProvenance
   <<','<<s.schema<<','<<s.revision<<','<<s.geometryGeneration<<','<<s.epochS<<','<<s.validUntilS
   <<','<<s.vacuumPermeabilityHPerM<<','<<s.structurallyValid<<','<<s.qualifiedForProduction<<','<<s.initialPowerLawIndex<<';';
  for(const auto& b:{s.initialPlus,s.initialMinus})o<<b.known<<','<<b.leftFraction<<','<<b.provenance<<';';
  o<<s.grid.logWidth<<';';Values(o,s.grid.edgesPerM);Values(o,s.grid.centersPerM);
  for(const auto& c:s.cells) {
    o<<c.fieldLine<<','<<c.segment<<','<<c.volumeM3<<','<<c.massDensityKgM3<<','<<c.meanMagneticFieldT
     <<','<<c.alfvenSpeedMPerS<<','<<c.initialRoundoffPlusJ<<','<<c.initialRoundoffMinusJ<<';';
    for(const auto& bins:c.magneticEnergyJ)Values(o,bins);
    Domain(o,c.domain);
  }
}
}
std::string Fwe31CellImage(const F::A4::Cell& cell) {
  auto o=Stream();
  o<<FweCellEvidence::StateRecord(cell)<<cell.hasValidityInterval<<','<<cell.validFromS
   <<','<<cell.validUntilS<<','<<cell.departuresSinceRebase<<';';
  Domain(o,cell.spectrum.domain);
  for(const auto& p:cell.particles){
    o<<p.arrivalNeedsPreparation<<';';
    for(const auto& b:p.branches)o<<b.context.validationStudy<<';';
  }
  return o.str();
}
std::string Fwe31StateImage(const A::ChronologyState& s) {
  auto o=Stream();
  o<<s.step<<';'<<int(s.deck.g4Control)<<','<<s.deck.exactPerpendicularParticleMap<<','<<s.deck.movePositions
   <<','<<s.deck.traceEvents<<','<<s.deck.escapeLibmUlps<<','<<int(s.deck.tube.flow)<<','
   <<s.deck.tube.ratePerS<<','<<s.deck.tube.spectralOnly<<';';
  Values(o,s.deck.tube.faceLabelsM);
  Snapshot(o,*s.origin);Snapshot(o,*s.snapshot);
  for(const auto* r:{&s.lower,&s.upper}){
    o<<r->identity<<','<<r->initialSnapshotIdentity<<','<<r->provenance<<','<<r->configurationFingerprint
     <<','<<r->fieldLine<<','<<int(r->side)<<','<<r->initialEpochS<<';';
    o<<r->grid.logWidth<<';';Values(o,r->grid.edgesPerM);Values(o,r->grid.centersPerM);
    for(const auto& bins:r->magneticDensityJPerM3)Values(o,bins);
  }
  const auto& a=s.account;
  o<<a.originSnapshotIdentity<<','<<a.lastSnapshotIdentity<<';';
  for(const auto* words:{&a.lowerActionExact,&a.upperActionExact,&a.lowerMagneticExact,&a.upperMagneticExact})
    for(const auto& x:*words)Values(o,x.words);
  for(const auto* v:{&a.lowerMagneticJ,&a.upperMagneticJ,&a.lowerActionJs,&a.upperActionJs,
      &a.lowerMagneticRoundoffJ,&a.upperMagneticRoundoffJ,&a.lowerActionRoundoffJs,&a.upperActionRoundoffJs,
      &a.lowerMagneticDiagnosticBoundJ,&a.upperMagneticDiagnosticBoundJ,&a.lowerActionDiagnosticBoundJs,&a.upperActionDiagnosticBoundJs})Values(o,*v);
  for(const auto& cell:s.engines)o<<Fwe31CellImage(cell);
  for(const auto& pos:s.positionM)o<<pos.first<<','<<pos.second<<';';
  for(const auto& l:s.lastLedger)o<<l.particleChangeJ<<','<<l.totalWaveChangeJ<<','<<l.externalJ<<','
    <<l.compressionJ<<','<<l.materialReceiptJ<<','<<l.discardJ<<','<<l.migrationJ<<','<<l.pressureWorkOutJ
    <<','<<l.collisionBoundJ<<','<<l.wkbBoundMagneticJ<<','<<l.residualJ<<','<<l.boundJ
    <<','<<l.absoluteOperandsJ<<','<<l.operandCount<<';';
  return o.str();
}
std::string Fwe31TraceImage(const A::OuterTransaction& t) {
  auto o=Stream();
  for(const auto& e:t.trace){
    o<<e.cell<<','<<e.component<<','<<e.bin<<','<<e.key<<','<<e.eventIndex<<','<<int(e.mark)<<','<<e.timeS<<';';
    for(const auto& bins:e.magneticJ)Values(o,bins);
    for(const auto& r:e.rerated){o<<r.key<<','<<r.totalRatePerS<<';';Values(o,r.ratesPerS);}
    o<<e.firing.key<<','<<e.firing.totalRatePerS<<';';Values(o,e.firing.ratesPerS);
    FweCellEvidence::Encode(o,e.rearmed);
  }
  for(const auto& end:t.endDepth)o<<end.first<<','<<end.second<<';';
  return o.str();
}
