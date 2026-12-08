#include "sep_a5_chronology.h"
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>
#include <set>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {
namespace {
const long double C=299792458.L, U64=std::ldexp(1.L,-53), Uld=std::ldexp(1.L,-64);
using Particle=A4::RC::Particle;
A4::Outcome Bad(const std::string& reason,JumpCode code=JumpCode::InvalidInput) {
  A4::Outcome result;result.status.code=code;result.status.message=reason;return result;
}
A4::Outcome From(const Transport::Status& s) {
  return Bad(s.message,s.code==Transport::StatusCode::UnresolvedCoefficient?JumpCode::Unresolved:JumpCode::InvalidInput);
}
long double Gamma(std::size_t n,long double u) {return n*u/(1-n*u);}
long double Momentum(const Particle& p) {
  return std::hypot(static_cast<long double>(p.parallelMomentumKgMPerS),static_cast<long double>(p.perpendicularMomentumKgMPerS));
}
long double Energy(const Particle& p) {return C*std::hypot(p.massKg*C,Momentum(p));}
long double EnergyChange(const Particle& a,const Particle& b) {
  // (E_b-E_a)(E_b+E_a)=c²[(p_parallel,b²-p_parallel,a²)+(p_perp,b²-p_perp,a²)].
  // Factoring differences at the encoded endpoints avoids subtracting rest energies.
  const long double x=a.parallelMomentumKgMPerS,y=a.perpendicularMomentumKgMPerS;
  const long double X=b.parallelMomentumKgMPerS,Y=b.perpendicularMomentumKgMPerS;
  return C*C*((X-x)*(X+x)+(Y-y)*(Y+y))/(Energy(a)+Energy(b));
}
PW::EvolutionMetadata Metadata(const PW::Snapshot& s,double t,bool material) {
  PW::EvolutionMetadata m;
  m.epochS=m.validUntilS=t;
  m.geometryGeneration=s.geometryGeneration+(material?1:0);
  m.backgroundIdentity=material?"A5 material following "+s.identity:s.backgroundIdentity;
  m.operationProvenance=material?"A5 analytic affine material half step":"A5 projected collision substep";
  return m;
}
WKB::FourBins Density(const PW::Cell& c) {
  auto out=c.magneticEnergyJ;
  for(auto& row:out)for(auto& w:row) w=static_cast<double>(static_cast<long double>(w)/c.volumeM3);
  return out;
}
A4::Outcome FaceFluxes(const PW::Snapshot& s,const WKB::TubeInterval& tube,MaterialReceipt& out) {
  const auto n=s.cells.size();out.signedFaceMagneticJ.resize(n+1);
  const auto left=WKB::EvaluateBoundaryFlux(tube.lower,Density(s.cells.front()),tube.faces.front(),s.vacuumPermeabilityHPerM);
  const auto right=WKB::EvaluateBoundaryFlux(tube.upper,Density(s.cells.back()),tube.faces.back(),s.vacuumPermeabilityHPerM);
  if(!left.status.ok())return From(left.status);
  if(!right.status.ok())return From(right.status);
  out.lowerFlux=left.flux;out.upperFlux=right.flux;
  out.signedFaceMagneticJ.front()=left.flux.outwardMagneticJ;
  for(auto& row:out.signedFaceMagneticJ.front())for(auto& w:row)w=-w;
  out.signedFaceMagneticJ.back()=right.flux.outwardMagneticJ;
  for(std::size_t f=1;f<n;++f) {
    const auto& face=tube.faces[f];
    for(std::size_t a=0;a<4;++a) {
      const double q=face.plasmaSweptVolumeM3-face.gridSweptVolumeM3+(a<2?1:-1)*face.alfvenSweptVolumeM3;
      const auto& c=s.cells[q>=0?f-1:f];
      for(double w:c.magneticEnergyJ[a]) {
        const double density=static_cast<double>(static_cast<long double>(w)/c.volumeM3);
        out.signedFaceMagneticJ[f][a].push_back(q*density);
      }
    }
  }
  return A4::Outcome();
}
long double Sum(const std::vector<double>& values) {
  long double s=0;for(double v:values)s+=v;return s;
}
long double Ulp(long double value) {
  return std::nextafter(value,std::numeric_limits<long double>::infinity())-value;
}
// A bound built from the operands touched by one production wave call.
// The energy residual itself never sets the tolerance. Long-double and
// binary64 sums/casts are budgeted separately (plan §3.6).
A4::Outcome AuditWave(const PW::Snapshot& before,const PW::Snapshot& after,
    const WKB::TubeInterval& tube,const ChronologyDeck& deck,MaterialReceipt& receipt) {
  const std::size_t n=before.cells.size(),bins=before.grid.centersPerM.size();
  const bool spatial=!deck.tube.spectralOnly;
  for(std::size_t a=0;a<4;++a) {
    const auto& l=receipt.wave[a];
    const long double fields=l.magneticBeforeJ+l.magneticAfterJ+l.spatialIncomingMagneticJ+
      l.spatialOutgoingMagneticJ+l.lowerSpectralOutgoingMagneticJ+l.upperSpectralOutgoingMagneticJ+
      std::fabs(l.magneticCompressionWorkJ);
    long double bound=0;
    for(std::size_t i=0;i<n;++i) {
      const auto& cell=tube.cells[i];
      const long double theta=cell.integratedVelocityGradient[0]+cell.integratedVelocityGradient[4]+cell.integratedVelocityGradient[8];
      const long double shift=-cell.integratedVelocityGradient[0]; // b=e_x, uniform v_A(s)
      const auto& original=before.cells[i].magneticEnergyJ[a];
      const auto& final=after.cells[i].magneticEnergyJ[a];
      const long double old=Sum(original),fresh=Sum(final);
      long double adv=0;
      for(std::size_t k=0;k<bins;++k) {
        long double incoming=0,outgoing=0;
        if(spatial) {
          const long double left=receipt.signedFaceMagneticJ[i][a][k],right=receipt.signedFaceMagneticJ[i+1][a][k];
          incoming=std::max(left,0.L)+std::max(-right,0.L);
          outgoing=std::max(-left,0.L)+std::max(right,0.L);
          bound+=U64*(original[k]+incoming)+3*Uld*(original[k]+incoming+outgoing);
        }
        const double transported=static_cast<double>((original[k]-outgoing)+incoming);
        adv+=transported;
        if(theta==0&&shift!=0&&transported>0) {
          const auto& e=before.grid.edgesPerM;
          const long double edge=shift<0?e.front():e.back(),threshold=edge*std::exp(-shift);
          const long double lo=shift<0?e[k]:std::max(threshold,static_cast<long double>(e[k]));
          const long double hi=shift<0?std::min(threshold,static_cast<long double>(e[k+1])):e[k+1];
          if(hi>lo) {
            if(!(deck.escapeLibmUlps>0)||!std::isfinite(deck.escapeLibmUlps))
              return Bad("A5 spectral escape lacks a declared per-deck libm enclosure");
            const long double span=std::log1p((hi-lo)/lo),ex=std::expm1(span);
            const long double piece=transported*(hi-lo)/(static_cast<long double>(e[k+1])-e[k]);
            bound+=piece*(8*Uld+deck.escapeLibmUlps*(Ulp(span)/span+Ulp(ex)/ex));
          }
        }
      }
      const long double escaped=l.lowerSpectralOutgoingMagneticJ+l.upperSpectralOutgoingMagneticJ;
      bound+=U64*fresh+(theta==0?5*Uld*adv:Gamma(3,Uld)*(fresh+adv+escaped));
      bound+=Gamma(bins-1,Uld)*(old+adv+2*fresh+escaped);
    }
    bound+=(U64+Gamma(6,Uld))*fields;
    if(spatial)bound+=(Gamma(n-1,U64)+Gamma(2*bins-1,U64)+Gamma(6,U64))*fields;
    else bound+=4*Uld*fields+U64*std::fabs(l.energyRoundoffResidualJ);
    // Reconstruct the identity from separate public work, escape and cap
    // fields. Direct readback also checks the stage's independently rounded residual.
    const long double residual=static_cast<long double>(l.magneticAfterJ)-l.magneticBeforeJ-l.magneticCompressionWorkJ+
       l.lowerSpectralOutgoingMagneticJ+l.upperSpectralOutgoingMagneticJ+l.spatialOutgoingMagneticJ-l.spatialIncomingMagneticJ;
    if(!std::isfinite(bound)||!(std::fabs(residual)<=bound && std::fabs(l.energyRoundoffResidualJ)<=bound))
      return Bad("A5 WKB magnetic ledger exceeds independent operand bound",JumpCode::Unresolved);
    receipt.componentBoundsMagneticJ[a]=bound;
  }
  return A4::Outcome();
}
A4::Outcome Material(ChronologyState& state,double end,double cut,double through,MaterialReceipt& receipt,RebaseInputProbe probe=nullptr) {
  const auto before=state.snapshot;const double begin=before->epochS,dt=end-begin;
  if(state.account.lastSnapshotIdentity!=before->identity)return Bad("broken A5 material account binding");
  receipt.beforeIdentity=before->identity;
  auto geom=PrepareGeometry(state.deck.tube,*state.origin,*before,end);
  if(!geom.status.ok())return From(geom.status);
  receipt.geometry=geom.geometry;
  geom.tube.lower=state.lower;geom.tube.upper=state.upper;
  std::map<std::uint64_t,A4::ParticleUpdate> mapped;
  std::vector<MappedPosition> moves;
  receipt.materialReceiptJ.assign(state.engines.size(),0);
  for(std::size_t i=0;i<state.engines.size();++i)for(const auto& p:state.engines[i].particles) {
    MaterialMapResult result;
    if(state.deck.exactPerpendicularParticleMap) {
      // The controlled G4 comparator selects exact P: p_parallel'=p_parallel,
      // p_perp'=exp(-H dt)p_perp. It has no spatial migration.
      result.particle=p.particle;result.particle.perpendicularMomentumKgMPerS*=std::exp(-state.deck.tube.ratePerS*dt);
    } else {
      result=MapMaterialHalfStep(p.particle,state.deck.tube.flow,state.deck.tube.ratePerS,begin,dt,C);
      if(!result.status.ok())return From(result.status);
    }
    mapped.emplace(p.input.key,A4::ParticleUpdate{p.input.key,result.particle.parallelMomentumKgMPerS,
                                                  result.particle.perpendicularMomentumKgMPerS});
    receipt.materialReceiptJ[i]-=p.input.weight*EnergyChange(p.particle,result.particle);
    if(state.deck.movePositions) {
      auto pos=state.positionM.find(p.input.key);
      if(pos==state.positionM.end())return Bad("A5 moving particle has no staged coordinate");
      moves.push_back({p.input.key,i,pos->second,pos->second+result.displacementM});
    }
  }
  if(state.deck.movePositions) {
    auto status=TransferMappedParticles(&state.engines,state.deck.tube.faceLabelsM,moves,cut,&receipt.migration);
    if(!status.status.ok())return status;
    for(const auto& m:moves)state.positionM[m.key]=m.newCoordinateM;
  }
  const auto target=Metadata(*before,end,true);
  if(state.deck.tube.spectralOnly) {
    // Only P with one homogeneous cell uses this route. Its spatial and
    // spectral-boundary transports vanish by the fixture definition.
    auto updated=before->cells;auto& c=updated.front();const auto& g=geom.tube.cells.front();
    const double va=g.finalMagneticFieldT[0]/std::sqrt(before->vacuumPermeabilityHPerM*g.finalMassDensityKgM3);
    const auto stage=WKB::PrepareSpectralWork(before->grid,c.magneticEnergyJ,c.alfvenSpeedMPerS,va,
          (state.deck.g4Control==G4Control::DoubleCompression?4:2)*state.deck.tube.ratePerS*dt,0,0);
    if(!stage.status.ok())return From(stage.status);
    for(const auto& l:stage.ledger)if(l.lowerSpectralOutgoingMagneticJ!=0||l.upperSpectralOutgoingMagneticJ!=0)
      return Bad("A5 spectral-only P produced unbooked escape");
    c.volumeM3=g.finalVolumeM3;c.massDensityKgM3=g.finalMassDensityKgM3;c.meanMagneticFieldT=g.finalMagneticFieldT[0];
    c.alfvenSpeedMPerS=va;c.magneticEnergyJ=stage.magneticEnergyAfterJ;
    const auto cand=PW::PrepareEvolutionCandidate(*before,updated,target);
    if(!cand.status.ok())return From(cand.status);
    state.snapshot=cand.snapshot;state.account.lastSnapshotIdentity=cand.snapshot->identity;receipt.wave=stage.ledger;
  } else {
    WKB::Interval interval;interval.durationS=dt;interval.tubes={geom.tube};interval.target=target;
    interval.externalBefore=state.account;interval.geometryMode=WKB::GeometryMode::MaterialTube;
    interval.zeroExteriorSpectralIncoming=true;
    const auto stage=WKB::PrepareInterval(*before,interval);
    if(!stage.status.ok())return From(stage.status);
    auto flux=FaceFluxes(*before,geom.tube,receipt);if(!flux.status.ok())return flux;
    state.snapshot=stage.candidate.snapshot;state.account=stage.externalAfter;receipt.wave=stage.ledger;
  }
  auto wave=AuditWave(*before,*state.snapshot,geom.tube,state.deck,receipt);
  if(!wave.status.ok())return wave;
  receipt.afterIdentity=state.snapshot->identity;
  receipt.rebase.resize(state.engines.size());
  for(std::size_t i=0;i<state.engines.size();++i) {
    auto view=PW::CollisionView(*state.snapshot,i);if(!view.status.ok())return From(view.status);
    std::vector<A4::ParticleUpdate> updates;
    for(const auto& p:state.engines[i].particles)updates.push_back(mapped.at(p.input.key));
    const bool first=cut<through;
    if(first && (state.deck.g4Control==G4Control::K10 || state.deck.g4Control==G4Control::K15)) {
      // K10 is the exact planning hybrid: keep compressed bins and mapped
      // momenta but use the beginning-of-step B,V,u for C. K15 changes
      // just u, so its Lorentz orbit is built at the preceding cut speed.
      view.spectrum.alfvenSpeedMPerS=before->cells[i].alfvenSpeedMPerS;
      if(state.deck.g4Control==G4Control::K10) {
        view.spectrum.meanMagneticFieldT=before->cells[i].meanMagneticFieldT;
        view.spectrum.volumeM3=before->cells[i].volumeM3;
      }
    }
    const bool stale=state.deck.g4Control==G4Control::K8 && !(state.step==0 && first);
    const auto previous=stale?state.engines[i].particles:std::vector<A4::ParticleState>();
    if(probe) {
      // The validation-only replacement is a mapped material state, so
      // its actual work belongs to the same material receipt as the
      // unperturbed map. Use the stable relativistic energy difference;
      // the collision ledger must never absorb this external work.
      const auto original=updates;
      probe(view.spectrum,updates);
      for(std::size_t m=0;m<updates.size();++m) {
        const auto& marker=state.engines[i].particles.at(m);
        auto previous=marker.particle;
        previous.parallelMomentumKgMPerS=original.at(m).parallelMomentumKgMPerS;
        previous.perpendicularMomentumKgMPerS=original.at(m).perpendicularMomentumKgMPerS;
        auto next=previous;
        next.parallelMomentumKgMPerS=updates[m].parallelMomentumKgMPerS;
        next.perpendicularMomentumKgMPerS=updates[m].perpendicularMomentumKgMPerS;
        receipt.materialReceiptJ[i]-=marker.input.weight*EnergyChange(previous,next);
      }
    }
    auto rebased=A4::Rebase(&state.engines[i],view.spectrum,cut,through,updates,cut,&receipt.rebase[i]);
    if(rebased.status.ok() && stale) {
      // Targets and wave payments follow the new orbit, while the clocks
      // and mark weights incorrectly keep their preceding-cut values.
      for (std::size_t j=0;j<previous.size();++j) {
        auto& current=state.engines[i].particles[j];
        current.ratesPerS=previous[j].ratesPerS;
        current.totalRatePerS=previous[j].totalRatePerS;
        current.clock=previous[j].clock;
      }
    }
    if(!rebased.status.ok())return rebased;
  }
  return A4::Outcome();
}
A4::Outcome Project(const A4::Cell& cell,WKB::FourBins* values) {
  for(std::size_t a=0;a<4;++a) {
    (*values)[a].resize(cell.budgets[a].size());
    for(std::size_t j=0;j<cell.budgets[a].size();++j) {
      auto status=ProjectSharedBudget(cell.budgets[a][j],&(*values)[a][j]);
      if(!status.ok()){A4::Outcome result;result.status=status;return result;}
    }
  }
  return A4::Outcome();
}
const A4::ParticleState* Find(const A4::Cell& cell,std::uint64_t key) {
  auto i=std::lower_bound(cell.particles.begin(),cell.particles.end(),key,
    [](const A4::ParticleState& p,std::uint64_t x){return p.input.key<x;});
  return i!=cell.particles.end()&&i->input.key==key?&*i:nullptr;
}
// Retain each signed operand (including both budget limbs) while summing
// the independent per-cell identity. Grouped terms are solely readbacks.
void Add(long double term,long double& group,OuterLedger& l) {
  group+=term;l.residualJ+=term;l.absoluteOperandsJ+=std::fabs(term);++l.operandCount;
}
A4::Outcome CloseLedger(OuterTransaction& tr) {
  auto& s=tr.candidate;s.lastLedger.assign(s.engines.size(),OuterLedger());
  for(std::size_t i=0;i<s.engines.size();++i) {
    auto& l=s.lastLedger[i];const auto& old=tr.before.engines[i];const auto& next=s.engines[i];
    for(const auto& p:old.particles) {
      const auto* match=Find(next,p.input.key);
      const long double term=p.input.weight*(match?EnergyChange(p.particle,match->particle):-Energy(p.particle));
      Add(term,l.particleChangeJ,l);
      if(!match)l.boundJ+=8*U64*std::fabs(term);
    }
    for(const auto& p:next.particles)if(!Find(old,p.input.key)) {
      const auto term=p.input.weight*Energy(p.particle);Add(term,l.particleChangeJ,l);l.boundJ+=8*U64*std::fabs(term);
    }
    for(std::size_t a=0;a<4;++a)for(std::size_t k=0;k<old.budgets[a].size();++k) {
      const auto& b0=old.budgets[a][k];const auto& b1=next.budgets[a][k];
      Add(2*(b1.hiJ-b0.hiJ),l.totalWaveChangeJ,l);Add(2*(b1.loJ-b0.loJ),l.totalWaveChangeJ,l);
    }
    for(const auto* receipt:{&tr.first,&tr.second}) {
      if(receipt->rebase.empty())continue; // K14 has no preceding material half.
      const auto& rb=receipt->rebase[i];
      for(const auto& bins:rb.discarded)for(auto& d:bins) {
        Add(2*d.magneticJ,l.discardJ,l);l.boundJ+=2*d.priorErrorBoundJ;
      }
      for(const auto& m:receipt->migration) {
        if(m.sourceCell==i||m.destinationCell==i)Add(m.CellAccountJ(i),l.migrationJ,l);
      }
      Add(receipt->materialReceiptJ[i],l.materialReceiptJ,l);
      for(std::size_t a=0;a<4;++a) {
        const auto& w=receipt->wave[a];
        if(s.engines.size()==1) {
          Add(2.L*w.lowerSpectralOutgoingMagneticJ,l.externalJ,l);Add(2.L*w.upperSpectralOutgoingMagneticJ,l.externalJ,l);
          Add(w.totalBackgroundCompressionReceiptJ,l.compressionJ,l);l.pressureWorkOutJ+=w.pressureWorkBoundaryOutJ;
        }
        if(!receipt->signedFaceMagneticJ.empty()) {
          for(double v:receipt->signedFaceMagneticJ[i][a])Add(-2.L*v,l.externalJ,l);
          for(double v:receipt->signedFaceMagneticJ[i+1][a])Add(2.L*v,l.externalJ,l);
        }
        l.wkbBoundMagneticJ+=receipt->componentBoundsMagneticJ[a];
      }
    }
    // All events of this collision interval were closed by the FINAL
    // Rebase. The first Rebase closes the *previous* ledger at the cut.
    l.collisionBoundJ=tr.second.rebase[i].closedSubstep.energyBoundJ;
    l.boundJ+=l.collisionBoundJ+2*l.wkbBoundMagneticJ+Gamma(l.operandCount,Uld)*l.absoluteOperandsJ;
    if(!std::isfinite(l.boundJ)||!std::isfinite(l.residualJ)||std::fabs(l.residualJ)>l.boundJ)
      return Bad("A5 outer total-energy ledger exceeds the per-cell operand bound",JumpCode::Unresolved);
  }
  return A4::Outcome();
}
A4::Outcome Reject(OuterTransaction& t,A4::Outcome err){t.phase=OuterPhase::Rejected;return err;}
A4::Outcome Observe(OuterTransaction* tr,std::size_t selected,std::uint64_t key,const A4::Outcome& event) {
  if(tr->candidate.deck.traceEvents) {
    EventTrace row;row.cell=selected;row.key=key;row.timeS=event.timeS;row.mark=event.mark;
    row.bin=event.transfer.exchange.bin;
    row.component=2*static_cast<std::size_t>(event.transfer.exchange.branch)+static_cast<std::size_t>(event.transfer.exchange.helicity);
    const auto& cell=tr->candidate.engines[selected];
    auto proj=Project(cell,&row.magneticJ);if(!proj.status.ok())return Reject(*tr,proj);
    const auto* firing=Find(cell,key);row.firing={key,firing->ratesPerS,firing->totalRatePerS};
    row.rearmed=firing->clock;row.eventIndex=firing->eventIndex-1;
    for(auto reader:event.reratedKeys) {
      const auto* p=Find(cell,reader);
      if(!p)return Reject(*tr,Bad("A5 post-event reader is absent"));
      row.rerated.push_back({reader,p->ratesPerS,p->totalRatePerS});
    }
    tr->trace.push_back(std::move(row));
  }
  return event;
}
}
A4::Outcome InitializeChronology(const ChronologyDeck& d,const std::shared_ptr<const PW::Snapshot>& origin,
    const std::shared_ptr<const PW::Snapshot>& start,std::uint64_t seed,
    const std::vector<std::vector<A4::ParticleInput>>& inputs,const std::map<std::uint64_t,double>& positions,
    ChronologyState* out,const InitialChronologyImage* saved) {
  if(!out||!origin||!start||LDBL_MANT_DIG!=64||origin->epochS!=0||origin->revision!=1||
     origin->cells.empty()||inputs.size()!=origin->cells.size()||origin->cells.size()!=start->cells.size()||
     origin->grid.edgesPerM!=start->grid.edgesPerM||origin->configurationFingerprint!=start->configurationFingerprint||
     d.tube.faceLabelsM.size()!=inputs.size()+1||
     (inputs.size()>1&&(inputs.size()!=2||d.tube.flow!=MaterialFlow::Static))||
     (d.movePositions&&(inputs.size()!=2||d.tube.flow!=MaterialFlow::Static))||
     (d.g4Control!=G4Control::Nominal&&(!d.exactPerpendicularParticleMap||!d.tube.spectralOnly||inputs.size()!=1))||
     (d.exactPerpendicularParticleMap&&(d.movePositions||d.tube.flow!=MaterialFlow::PerpendicularExpansion)))
    return Bad("invalid A5 chronology initialization, flow, layout or arithmetic format");
  auto valid=PW::ValidateSnapshot(*start);if(!valid.ok())return From(valid);
  ChronologyState s;s.deck=d;s.origin=origin;s.snapshot=start;s.engines.resize(inputs.size());s.positionM=positions;
  const auto line=origin->cells.front().fieldLine;
  auto low=WKB::CaptureInitialReservoir(*origin,line,WKB::Side::Lower);
  auto high=WKB::CaptureInitialReservoir(*origin,line,WKB::Side::Upper);
  auto acc=WKB::BeginExternalAccount(*origin);
  if(!low.status.ok())return From(low.status);
  if(!high.status.ok())return From(high.status);
  if(!acc.status.ok())return From(acc.status);
  s.lower=low.reservoir;s.upper=high.reservoir;s.account=acc.account;
  // A second initialization image is the explicit, zero-elapsed-time
  // fixture seeding transaction. Fixed reservoirs still belong to revision 1.
  if(saved) {
    if((!saved->budgets.empty()&&saved->budgets.size()!=inputs.size())||
       saved->account.originSnapshotIdentity!=origin->identity||saved->account.lastSnapshotIdentity!=start->identity)
      return Bad("A5 material image has mismatched budgets or historical external account");
    s.account=saved->account;
  } else {
    if(start->epochS!=0||(start->identity!=origin->identity&&start->revision!=2))
      return Bad("A5 evolved start lacks a trusted historical external account");
    s.account.lastSnapshotIdentity=start->identity;
  }
  std::size_t keyCount=0;
  for(std::size_t i=0;i<inputs.size();++i) {
    if(!std::isfinite(d.tube.faceLabelsM[i])||!std::isfinite(d.tube.faceLabelsM[i+1])||
       !(d.tube.faceLabelsM[i+1]>d.tube.faceLabelsM[i]))return Bad("invalid A5 face labels");
    auto view=PW::CollisionView(*start,i);if(!view.status.ok())return From(view.status);
    A4::Config cfg;cfg.spectrum=view.spectrum;cfg.seed=seed;
    if(saved&&!saved->budgets.empty())cfg.budgets=saved->budgets[i];
    auto init=A4::Initialize(cfg,inputs[i],&s.engines[i]);if(!init.status.ok())return init;
    s.engines[i].hasValidityInterval=true;s.engines[i].validFromS=s.engines[i].validUntilS=start->epochS;
    for(const auto& p:inputs[i]) {
      ++keyCount;
      if(d.movePositions) {
        auto pos=positions.find(p.key);
        if(pos==positions.end()||!(pos->second>=d.tube.faceLabelsM[i]&&pos->second<d.tube.faceLabelsM[i+1]))
          return Bad("A5 migration key has no in-cell initial position");
      }
    }
  }
  if(positions.size()!=(d.movePositions?keyCount:0))return Bad("unmatched A5 initial position");
  auto keys=ValidateMigrationCells(s.engines);if(!keys.status.ok())return keys;
  *out=std::move(s);return A4::Outcome();
}
A4::Outcome StartOuter(const ChronologyState& state,double dt,OuterTransaction* result) {
  if(!result||!state.snapshot||!state.origin||!std::isfinite(dt)||!(dt>0))return Bad("invalid A5 outer interval");
  const double t=state.snapshot->epochS;
  OuterTransaction tr;tr.before=state;tr.candidate=state;tr.endS=t+dt;tr.middleS=t+dt/2;
  if(!std::isfinite(tr.endS)||!(t<tr.middleS&&tr.middleS<tr.endS))return Bad("unresolved A5 half-step endpoints",JumpCode::Unresolved);
  A4::Outcome status;
  if(state.deck.g4Control==G4Control::K14) {
    // Lie control C(dt) M(dt). Expose the unchanged start image to C
    // with a fresh half-open validity window; the single full M follows.
    tr.middleS=t;
    auto& cell=tr.candidate.engines.front();
    std::vector<A4::ParticleUpdate> updates;
    for(const auto& p:cell.particles) updates.push_back({p.input.key,
       p.particle.parallelMomentumKgMPerS,p.particle.perpendicularMomentumKgMPerS});
    A4::RebaseReceipt unused;
    status=A4::Rebase(&cell,cell.spectrum,t,tr.endS,updates,t,&unused);
  } else status=Material(tr.candidate,tr.middleS,t,tr.endS,tr.first);
  if(!status.status.ok()) {tr.phase=OuterPhase::Rejected;*result=std::move(tr);return status;}
  tr.phase=OuterPhase::Collision;*result=std::move(tr);return A4::Outcome();
}
A4::Outcome AdvanceCollision(OuterTransaction* tr) {
  if(!tr||tr->phase!=OuterPhase::Collision)return Bad("A5 collision requested outside a suspended substep");
  auto& s=tr->candidate;long double earliest=tr->endS;std::uint64_t key=0;std::size_t selected=s.engines.size();
  // No exchange is shared across cells during C. Merging their next
  // deadlines produces chronological traces; exact ties use the stable key.
  for(std::size_t i=0;i<s.engines.size();++i)for(const auto& p:s.engines[i].particles) {
    if(p.clock.armed&&!p.clock.paused&&p.clock.deadlineS<tr->endS&&
       (p.clock.deadlineS<earliest||(p.clock.deadlineS==earliest&&p.input.key<key))) {
      earliest=p.clock.deadlineS;key=p.input.key;selected=i;
    }
  }
  if(selected==s.engines.size()) {
    for(auto& cell:s.engines) {
      auto stop=A4::AdvanceBefore(&cell,tr->endS);
      if(!stop.status.ok())return Reject(*tr,stop);
      if(stop.jumped)return Reject(*tr,Bad("A5 event ordering disagrees with active deadlines"));
      if(s.deck.traceEvents)for(const auto& p:cell.particles)
        tr->endDepth[p.input.key]=p.clock.armed?A4::ResidualDepth(p.clock,tr->endS):0;
    }
    tr->phase=OuterPhase::CollisionComplete;return A4::Outcome();
  }
  auto& cell=s.engines[selected];auto event=A4::AdvanceBefore(&cell,tr->endS);
  if(!event.status.ok())return Reject(*tr,event);
  if(!event.jumped||event.timeS!=earliest||event.particleKey!=key)return Reject(*tr,Bad("A5 unexpected firing key or event time"));
  return Observe(tr,selected,key,event);
}
A4::Outcome ForceCollision(OuterTransaction* tr,std::size_t cell,std::uint64_t key,A4::Mark mark) {
  if(!tr||tr->phase!=OuterPhase::Collision||cell>=tr->candidate.engines.size())
    return Bad("forced A5 mark outside a suspended collision interval");
  auto event=A4::Force(&tr->candidate.engines[cell],key,mark);
  if(!event.status.ok())return Reject(*tr,event);
  return Observe(tr,cell,key,event);
}
A4::Outcome FinishOuter(OuterTransaction* tr,ChronologyState* state,CollisionProjectionAudit* projection) {
  return FinishOuterWithRebaseProbe(tr,state,projection,nullptr);
}
A4::Outcome FinishOuterWithRebaseProbe(OuterTransaction* tr,ChronologyState* state,
    CollisionProjectionAudit* projection,RebaseInputProbe probe) {
  if(!tr||!state||!state->snapshot||tr->phase!=OuterPhase::CollisionComplete||
     state->step!=tr->before.step||state->snapshot!=tr->before.snapshot)return Bad("invalid or stale A5 outer commit");
  auto& s=tr->candidate;const auto mid=s.snapshot;
  if(s.account.lastSnapshotIdentity!=mid->identity)return Reject(*tr,Bad("broken pre-collision A5 account binding"));
  auto cells=mid->cells;
  for(std::size_t i=0;i<cells.size();++i) {
    auto proj=Project(s.engines[i],&cells[i].magneticEnergyJ);if(!proj.status.ok())return Reject(*tr,proj);
  }
  auto image=PW::PrepareEvolutionCandidate(*mid,cells,Metadata(*mid,tr->middleS,false));
  if(!image.status.ok())return Reject(*tr,From(image.status));
  s.snapshot=image.snapshot;tr->collisionSnapshotIdentity=image.snapshot->identity;
  s.account.lastSnapshotIdentity=image.snapshot->identity; // energy/action limbs are unchanged
  if(projection) {
    projection->operation=image.operation;
    projection->account=s.account;
  }
  auto done=Material(s,tr->endS,tr->endS,tr->endS,tr->second,probe);
  if(!done.status.ok())return Reject(*tr,done);
  done=CloseLedger(*tr);if(!done.status.ok())return Reject(*tr,done);
  ++s.step;*state=s;tr->phase=OuterPhase::Committed;return A4::Outcome();
}
A4::Outcome OuterStep(ChronologyState* state,double dt) {
  return OuterStep(state,dt,nullptr);
}
A4::Outcome OuterStep(ChronologyState* state,double dt,CutObserver* observer) {
  if(!state)return Bad("missing A5 outer state");
  if(observer && (!state->snapshot || state->engines.size()!=1))
    return Bad("cut observer requires one homogeneous cell");
  OuterTransaction tr;auto done=StartOuter(*state,dt,&tr);
  if(!done.status.ok())return done;
  if(observer && tr.middleS>state->snapshot->epochS)
    observer->MaterialCut(tr.candidate.engines.front(),tr.candidate.snapshot->cells.front(),
        state->snapshot->cells.front().magneticEnergyJ,tr.middleS-state->snapshot->epochS);
  while(done.status.ok()&&tr.phase==OuterPhase::Collision) {
    done=AdvanceCollision(&tr);
    if(done.status.ok()&&done.jumped&&observer)observer->Mark(done.mark);
  }
  if(!done.status.ok())return done;
  WKB::FourBins projected;
  if(observer) {
    done=Project(tr.candidate.engines.front(),&projected);
    if(!done.status.ok())return done;
  }
  done=FinishOuter(&tr,state);
  if(done.status.ok()&&observer)
    observer->MaterialCut(state->engines.front(),state->snapshot->cells.front(),projected,tr.endS-tr.middleS);
  return done;
}
} } } }
