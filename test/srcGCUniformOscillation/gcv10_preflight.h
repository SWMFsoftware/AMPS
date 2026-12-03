// Optional, read-only GCV-10 development records for the periodic C2 driver.
// Included inside GCV05 after its periodic-grid and marker pairing helpers.
#ifndef AMPS_GCV10_PREFLIGHT_TRACE_H
#define AMPS_GCV10_PREFLIGHT_TRACE_H

namespace EnergyTrace {
namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace Observe=FS::BoundaryDiagnostics;
namespace PB=PIC::ParticleBuffer;
using Block=cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
using Corner=PIC::Mesh::cDataCornerNode;

FILE *file=nullptr;
int step=0;
std::uint64_t solvedDeposit=0;
std::mutex markerLock;

#include "gcv10_solve_trace.h"

void Vector(const double *v) {
  std::fprintf(file," %a %a %a",v[0],v[1],v[2]);
}

template<typename Visitor>
void ForOwnedSamples(Visitor visit) {
  for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
    auto *block=PIC::DomainBlockDecomposition::BlockTable[n];
    if (!block->block || block->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(block)) continue;
    for (int k=0;k<_BLOCK_CELLS_Z_;++k) for (int j=0;j<_BLOCK_CELLS_Y_;++j)
      for (int i=0;i<_BLOCK_CELLS_X_;++i)
        visit(block,GlobalCornerIndex(block,i,j,k),i,j,k);
  }
}

const double *Electric(Corner *node,int offset) {
  return reinterpret_cast<const double*>(node->GetAssociatedDataBufferPointer()+
      PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+offset);
}

void State(int n) {
  ForOwnedSamples([&](Block *block,int id,int i,int j,int k) {
    auto *corner=block->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
    auto *centre=block->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
    const auto *b=reinterpret_cast<const double*>(centre->GetAssociatedDataBufferPointer()+
        PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::CurrentBOffset);
    std::fprintf(file,"F %d %d",n,id);
    Vector(Electric(corner,FS::CurrentEOffset));
    Vector(b);
#ifdef AMPS_GCV22_FIXTURE
    // The periodic field update swaps B buffers. Retain both levels so a
    // same-layout comparison can distinguish a stale buffer from a drift
    // in the field values themselves.
    const auto *previous=reinterpret_cast<const double*>(centre->GetAssociatedDataBufferPointer()+
        PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::PrevBOffset);
    Vector(previous);
#endif
    std::fputc('\n',file);
#ifdef AMPS_GCV10_DBDT_WITNESS
    if (n==0) {
      const auto* prior=reinterpret_cast<const double*>(centre->GetAssociatedDataBufferPointer()+
          PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+FS::PrevBOffset);
      std::fprintf(file,"H %d",id);
      Vector(prior);
      std::fputc('\n',file);
    }
#endif
  });
}

void Solve(Observe::Stage stage,std::uint64_t deposit) {
  LinearStage(stage,deposit);
  if (stage!=Observe::Stage::AfterSolve) return;
  solvedDeposit=deposit;
  // Gather physical IDs for row and column pointers, including periodic
  // block replicas. The modulo mapping is of corner coordinates only.
  std::map<const Corner*,int> ids;
  auto mapBlock=[&](Block *block,int gx,int gy,int gz) {
    if (!block->block) return;
    for (int k=-gz;k<=_BLOCK_CELLS_Z_+gz;++k)
      for (int j=-gy;j<=_BLOCK_CELLS_Y_+gy;++j)
        for (int i=-gx;i<=_BLOCK_CELLS_X_+gx;++i) {
        auto *corner=block->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
        if (corner==nullptr) continue;
        const auto id=GlobalCornerIndex(block,i,j,k);
        if (ids.emplace(corner,id).first->second!=id)
          Fatal(__LINE__,"energy trace a corner pointer has multiple periodic IDs");
      }
  };
  // Remote matrix columns can use an allocated boundary-layer replica
  // absent from the local calculation table. Map the corners of every
  // allocated leaf, but keep scientific field rows owner-only.
#ifdef AMPS_GCV22_FIXTURE
  const bool useReplicas=true;
#else
  const bool useReplicas=PIC::nTotalThreads>1;
#endif
  if (useReplicas) {
    for (auto *block=PIC::Mesh::mesh->BranchBottomNodeList;block;block=block->nextBranchBottomNode)
      mapBlock(block,_GHOST_CELLS_X_,_GHOST_CELLS_Y_,_GHOST_CELLS_Z_);
  }
  else {
    for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n)
      mapBlock(PIC::DomainBlockDecomposition::BlockTable[n],0,0,0);
  }
  auto idOf=[&](const Corner *corner) {
    const auto id=ids.find(corner);
    if (id==ids.end()) Fatal(__LINE__,"energy trace could not map a solver corner");
    return id->second;
  };
  const auto &residual=FS::Solver->ControlResidual;
  if (residual.size()!=static_cast<size_t>(FS::Solver->MatrixRowTableLength))
    Fatal(__LINE__,"energy trace missing the production residual");
  RecordLinearSolve(deposit,idOf);
  for (int i=0;i<FS::Solver->MatrixRowTableLength;++i) {
    const auto *row=FS::Solver->MatrixRowTable[i];
    const int corner=idOf(row->CornerNode);
    std::fprintf(file,"A %d %d %d %a %a\n",step,corner,row->iVar,row->Rhs,residual[i]);
    if (step==0) {
      for (int j=0;j<row->nNonZeroElements;++j) {
        const auto &element=row->Elements[j];
        std::fprintf(file,"M %d %d %d %d %a %a\n",corner,row->iVar,
            idOf(element.CornerNode),row->ElementDataTable[j].iVar,
            element.MatrixElementParameterTable[0],row->ElementDataTable[j].MatrixElementValue);
      }
    }
  }
  ForOwnedSamples([&](Block *block,int id,int i,int j,int k) {
    auto *corner=block->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
    const auto *current=Electric(corner,0);
    const auto *magnetization=reinterpret_cast<const double*>(corner->GetAssociatedDataBufferPointer()+
        FS::Magnetization::CornerCurrentOffset);
    std::fprintf(file,"K %d %d",step,id);
    Vector(Electric(corner,FS::OffsetE_DepositSnapshot));
    Vector(Electric(corner,FS::OffsetE_HalfTimeStep));
    Vector(current+FS::JxOffsetIndex);
    Vector(magnetization);
    for (int index=0;index<243;++index)
      std::fprintf(file," %a",current[FS::MassMatrixOffsetIndex+index]);
    std::fputc('\n',file);
#ifdef AMPS_GCV22_FIXTURE
    // This is the real centre moment used by the adjoint magnetization
    // deposit J_M=c C_1^T M. Record all active moment components.
    auto *centre=block->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
    const auto *moment=FS::Magnetization::MomentSlot(centre);
    std::fprintf(file,"Q %d %d",step,id);
    for (int component=0;component<FS::Magnetization::MomentComponents;++component)
      std::fprintf(file," %a",moment[component]);
    std::fputc('\n',file);
#endif
#ifdef AMPS_GCV10_DBDT_WITNESS
    std::fprintf(file,"J %d %d",step,id);
    Vector(magnetization+3);
    Vector(magnetization+6);
    std::fputc('\n',file);
#endif
  });
}

void MarkerState(char code,int id,int species,const double *x,PB::byte *data,const Block *block) {
  const bool el=species==iElectron;
  double v[3];
  PB::GetV(v,data);
  const double w=block->block->GetLocalParticleWeight(species)*PB::GetIndividualStatWeightCorrection(data);
  std::fprintf(file,"%c %d %d %d %a",code,step,id,species,w);
  Vector(x);
  Vector(v);
  std::fprintf(file," %a %a",el ? PB::GetVParallel(data) : 0.0,el ? PB::GetMagneticMoment(data) : 0.0);
}

void Push(std::uint64_t deposit,Observe::PushKind kind,long int ptr,int species,
    const double *x,const double *midpoint,const Block *block) {
  // Reuse the quiet lattice's before/after marker pairing. Record the
  // actual mover midpoint before the mover updates the particle state.
  double dist;
  const int id=FindMarkerRecord(species,x,dist);
  if (id<0 || deposit==0 || deposit!=solvedDeposit ||
      (kind==Observe::PushKind::GuidingCenter)!=(species==iElectron))
    Fatal(__LINE__,"energy trace could not match the production push");
  std::lock_guard<std::mutex> lock(markerLock);
  MarkerState('P',id,species,x,PB::GetParticleDataPointer(ptr),block);
  Vector(midpoint);
  std::fputc('\n',file);
#ifdef AMPS_GCV10_DBDT_WITNESS
  if (kind==Observe::PushKind::GuidingCenter) {
    const auto* data=PB::GetParticleDataPointer(ptr);
    double rate[3],velocity[3];
    PIC::GYROKINETIC::Dbdt::ReadPreparedDirectionRate(data,rate);
    PIC::GYROKINETIC::Dbdt::ReadCommittedGCVelocity(data,velocity);
    std::fprintf(file,"D %d %d",step,id);
    Vector(rate);
    Vector(velocity);
    std::fputc('\n',file);
  }
#endif
}

void EndMarker(int id,int species,const double *x,PB::byte *data,const Block *block) {
  MarkerState('N',id,species,x,data,block);
  std::fputc('\n',file);
#if defined(AMPS_GCV10_WAVE) && defined(AMPS_GCV10_DBDT_WITNESS)
  if (P.case_label=="W-db" && species==iElectron) {
    // D34 publishes V_gc^lag = V_t - V_pol(X*) after the push. The N
    // record above retains V_t, allowing a separate commit-stage check.
    double committed[3];
    PIC::GYROKINETIC::Dbdt::ReadCommittedGCVelocity(data,committed);
    std::fprintf(file,"T %d %d",step,id);
    Vector(committed);
    std::fputc('\n',file);
  }
#endif
}

void Open() {
  bool accepted=P.case_label=="C2" || P.case_label=="U";
#if defined(AMPS_GCV10_WAVE) && !defined(AMPS_GCV22_FIXTURE)
  const bool wave=P.case_label=="W" || P.case_label=="W-db";
  accepted=accepted || wave;
#elif !defined(AMPS_GCV22_FIXTURE)
  const bool wave=false;
#endif
  if (!accepted || FS::theta!=0.5 || FS::Magnetization::CornerCurrentOffset<0)
    Fatal(__LINE__,"energy trace requires an enabled theta=1/2 S2 fixture");
  char name[64];
#ifdef AMPS_GCV22_FIXTURE
  // The solver writes only its owned rows and the mover writes only its
  // starting rank's markers. Separate streams avoid an MPI file race.
  std::snprintf(name,sizeof name,"gcv22-rank-%03d.trace",PIC::ThisThread);
#else
  if (PIC::nTotalThreads==1) std::snprintf(name,sizeof name,"gcv10_preflight.trace");
  else if (wave) std::snprintf(name,sizeof name,"gcv10-rank-%03d.trace",PIC::ThisThread);
  else Fatal(__LINE__,"C2 and U energy preflight use one rank");
#endif
  file=std::fopen(name,"w");
  if (!file) Fatal(__LINE__,"could not create gcv10_preflight.trace");
  std::fprintf(file,"# GCV10_PREFLIGHT 1\n");
  OpenLinearTrace();
  Observe::ObserveField=Solve;
  Observe::ObservePush=Push;
}

void Close() {
  Observe::ObserveField=nullptr;
  Observe::ObservePush=nullptr;
  CloseLinearTrace();
  std::fprintf(file,"# GCV10_COMPLETED %d\n",P.n_steps);
  std::fclose(file);
}
}

#endif
