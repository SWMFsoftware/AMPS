#include "sep_finite_wave_a5_migration.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <utility>

namespace SEP { namespace Validation { namespace FiniteWaveEnergy { namespace A5 {
namespace {
A4::Outcome Refuse(const char* message, std::uint64_t key=0) {
  A4::Outcome result;
  result.status.code=JumpCode::InvalidInput;
  result.status.message=message;
  result.particleKey=key;
  return result;
}
using Residents=std::vector<A4::ParticleState>;
Residents::iterator InsertionPoint(Residents& residents,std::uint64_t key) {
  return std::lower_bound(residents.begin(),residents.end(),key,
      [](const A4::ParticleState& p,std::uint64_t value){ return p.input.key<value; });
}

// Readers store vector *indices*. Removing a key shifts the indices of
// all later residents left; inserting into key order shifts them right.
// Surviving particles continue to reference the same local budgets. The
// arriving key never inherits an entry in either cell's dependency index.
void RemoveReader(A4::Cell& cell,std::size_t index) {
  for (auto& array:cell.readers) for (auto& readers:array) {
    readers.erase(std::remove(readers.begin(),readers.end(),index),readers.end());
    for (auto& reader:readers) if (reader>index) --reader;
  }
}
void MakeReaderSlot(A4::Cell& cell,std::size_t index) {
  for (auto& array:cell.readers) for (auto& readers:array)
    for (auto& reader:readers) if (reader>=index) ++reader;
}

// Only the collision clock retains its *source* rate Q. It is necessary for
// tau(t_c)=tau_anchor-Q(t_c-t_anchor) before destination Rebase computes
// t_dead=t_c+tau(t_c)/Q_dest. Cached rates, orbits, marks and target energies
// depend on the former background and cannot travel with the particle.
void InvalidatePreparedState(A4::ParticleState& particle) {
  for (std::size_t b=0;b<particle.branches.size();++b) {
    const bool stopped=particle.branches[b].activity==A4::BranchActivity::Stopped;
    particle.branches[b]=A4::BranchState();
    if (stopped) particle.branches[b].activity=A4::BranchActivity::Stopped;
    else if (particle.input.enabled[b]) particle.branches[b].activity=A4::BranchActivity::Inactive;
  }
  particle.ratesPerS={};
  particle.totalRatePerS=0;
  particle.prematureMark=A4::Mark::Drawn;
  particle.staleRateOrbits={};
  particle.staleRatePitches={};
  particle.arrivalNeedsPreparation=true;
}

// Transfer a single key on a private pair of cell candidates, after old
// and new owners have been identified from the material coordinates.
A4::Outcome MigrateParticle(std::vector<A4::Cell>& cells,std::size_t from,std::size_t to,
                            std::uint64_t key,long double timeS,std::vector<MigrationReceipt>& receipts) {
  auto& source=cells[from];
  auto& destination=cells[to];
  if (source.particles.size()<2)
    return Refuse("migration would leave an empty A5 cell",key);
  if (source.departuresSinceRebase==std::numeric_limits<std::size_t>::max())
    return Refuse("migration departure counter exhausted",key);
  auto old=InsertionPoint(source.particles,key);
  if (old==source.particles.end() || old->input.key!=key)
    return Refuse("migration key is absent from its declared source",key);
  const auto slot=InsertionPoint(destination.particles,key);
  if (slot!=destination.particles.end() && slot->input.key==key)
    return Refuse("destination already owns the migrating key",key);
  // E includes the rest energy because a change of cell ownership changes
  // the resident particle count. Both signed cell ledgers use this identical
  // binary64 wE, so their migration contribution cancels exactly globally.
  constexpr double c=299792458.0;
  const auto& p=old->particle;
  const double momentum=std::hypot(p.parallelMomentumKgMPerS,p.perpendicularMomentumKgMPerS);
  const double energyJ=old->input.weight*(c*std::hypot(p.massKg*c,momentum));
  const auto& clock=old->clock;
  const long double tau=!clock.armed || clock.due || clock.deadlineS==timeS
      ? 0 : A4::ResidualDepth(clock,timeS);
  if (!(energyJ>0) || !std::isfinite(energyJ) || !std::isfinite(tau) || tau<0)
    return Refuse("migration energy or source residual depth is unrepresentable",key);
  RemoveReader(source,static_cast<std::size_t>(old-source.particles.begin()));
  MakeReaderSlot(destination,static_cast<std::size_t>(slot-destination.particles.begin()));
  A4::ParticleState moved=std::move(*old);
  source.particles.erase(old);
  ++source.departuresSinceRebase;
  InvalidatePreparedState(moved);
  destination.particles.insert(slot,std::move(moved));
  receipts.push_back({key,from,to,energyJ,tau});
  return A4::Outcome();
}
} // namespace

A4::Outcome ValidateMigrationCells(const std::vector<A4::Cell>& cells) {
  if (cells.empty()) return Refuse("A5 migration requires populated cells");
  std::set<std::uint64_t> keys;
  for (const auto& cell:cells) {
    if (!cell.initialized || cell.particles.empty() || cell.seed!=cells.front().seed ||
        cell.spectrum.domain.authority!=A4::RC::DomainAuthority::ValidationStudy)
      return Refuse("A5 cells must be initialized, populated studies with one common seed");
    for (std::size_t i=0;i<cell.particles.size();++i) {
      const auto key=cell.particles[i].input.key;
      if ((i>0 && cell.particles[i-1].input.key>=key) || !keys.insert(key).second)
        return Refuse("particle ownership is duplicated or out of key order",key);
    }
  }
  return A4::Outcome();
}

A4::Outcome TransferMappedParticles(std::vector<A4::Cell>* cells,const std::vector<double>& faces,
                                    const std::vector<MappedPosition>& mapped,long double cutTimeS,
                                    std::vector<MigrationReceipt>* receipts) {
  if (!cells || !receipts || cells->empty() || !std::isfinite(cutTimeS) || faces.size()!=cells->size()+1)
    return Refuse("invalid migration cells, face count, cut or output");
  const auto owners=ValidateMigrationCells(*cells);
  if (!owners.status.ok()) return owners;
  for (std::size_t j=0;j<faces.size();++j)
    if (!std::isfinite(faces[j]) || (j>0 && faces[j-1]>=faces[j]))
      return Refuse("material faces must be finite and strictly increasing");
  std::size_t residents=0;
  for (const auto& cell:*cells) {
    if (cell.nowS!=cutTimeS) return Refuse("all migration clocks must be at the material cut");
    residents+=cell.particles.size();
  }
  if (mapped.size()!=residents) return Refuse("a material half-step requires one map per resident");

  auto ordered=mapped;
  std::sort(ordered.begin(),ordered.end(),[](const MappedPosition& a,const MappedPosition& b){return a.key<b.key;});
  std::vector<MigrationReceipt> transfers;
  // The same transaction covers *all* keys. Even an outer-cap rejection
  // after one successful candidate transfer cannot publish an earlier move.
  auto candidate=*cells;
  for (std::size_t i=0;i<ordered.size();++i) {
    const auto& m=ordered[i];
    if (i>0 && m.key==ordered[i-1].key) return Refuse("duplicate material map key",m.key);
    if (m.sourceCell>=cells->size() || !(faces[m.sourceCell]<=m.oldCoordinateM && m.oldCoordinateM<faces[m.sourceCell+1]))
      return Refuse("old material coordinate is outside its source cell",m.key);
    const auto& residentsAtStart=(*cells)[m.sourceCell].particles;
    const auto old=std::lower_bound(residentsAtStart.begin(),residentsAtStart.end(),m.key,
        [](const A4::ParticleState& p,std::uint64_t key){return p.input.key<key;});
    if (old==residentsAtStart.end() || old->input.key!=m.key)
      return Refuse("material map belongs to a different resident",m.key);
    if (!(faces.front()<=m.newCoordinateM && m.newCoordinateM<faces.back()))
      return Refuse("mapped coordinate reaches or passes an exterior cap",m.key);
    const auto upper=std::upper_bound(faces.begin(),faces.end(),m.newCoordinateM);
    const auto destination=static_cast<std::size_t>(upper-faces.begin()-1);
    if (destination==m.sourceCell) continue;
    if (destination+1<m.sourceCell || m.sourceCell+1<destination)
      return Refuse("X1 material map crossed more than one shared face",m.key);
    const auto moved=MigrateParticle(candidate,m.sourceCell,destination,m.key,cutTimeS,transfers);
    if (!moved.status.ok()) return moved;
  }
  if (!transfers.empty()) *cells=std::move(candidate);
  *receipts=std::move(transfers);
  A4::Outcome result;
  result.timeS=cutTimeS;
  return result;
}
}}}} // namespace SEP::Validation::FiniteWaveEnergy::A5
