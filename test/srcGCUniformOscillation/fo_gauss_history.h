#pragma once
#include "ecsim/gauss_correction.h"
#include <cstdint>
#include <fstream>

// Read-only diagnostic for the NORM, periodic, body-free, full-orbit taper
// pilot. The PRE/POST pair separates a physical field and particle update
// from a numerical electron relocation at fixed E and old charge. All
// serialized scalar arrays use the unique x-fastest physical lattice.
namespace FullOrbitGaussHistory {
using namespace ApplicationScreen;
namespace GC=FS::GaussCorrection;
namespace PG=FS::PeriodicGauss;
inline bool enabled=false;
inline std::ofstream pre,post,ex;
inline constexpr std::uint64_t witnessStep=99;
inline constexpr auto binary=std::ios::binary|std::ios::out|std::ios::trunc;

template<class T> void Write(std::ostream& stream,const T& value) {
  stream.write(reinterpret_cast<const char*>(&value),sizeof(value));
}
inline void WriteField(std::ostream& stream,const std::vector<double>& data){
  stream.write(reinterpret_cast<const char*>(data.data()),sizeof(double)*data.size());
}
inline void WriteFrame(std::ostream& stream,std::uint64_t step,const GC::RequestAudit& frame){
  Write(stream,step);
  for(const auto* field:{&frame.divE,&frame.oldPlasma,&frame.newPlasma,&frame.fullRequest})
    WriteField(stream,*field);
  for(int active:frame.active) Write(stream,std::uint8_t(active!=0));
  Check(bool(stream),"pilot history: failed to write physical centre state");
}
inline void WritePre(std::uint64_t step,const GC::RequestAudit& frame){
  if(!PIC::ThisThread) WriteFrame(pre,step,frame);
}
inline void Open(){
  if(!PIC::ThisThread){
    pre.open("gauss-history-pre.bin",binary);
    post.open("gauss-history-post.bin",binary);
    ex.open("gauss-history-ex.bin",binary);
    Check(pre && post && ex,"pilot history: cannot open centre or field streams");
  }
  GC::observeRequest=WritePre;
}
inline void Close(){
  GC::observeRequest=nullptr;
  if(!PIC::ThisThread){
    pre.close();post.close();ex.close();
    Check(pre && post && ex,"pilot history: failed to close centre or field streams");
  }
}
// The pre-direction witness includes owner particles from both species. This
// separate per-rank stream preserves the physical state of the spectators as
// well as the signed represented charges of the potentially movable species.
// x and v are in the grid rest frame, before this event's relocation. Record
// scalar fields explicitly to keep alignment independent of struct padding.
inline void AllMarkers(){
  std::ofstream out("gauss-99-all-r"+std::to_string(PIC::ThisThread)+".bin",binary);
  Write(out,witnessStep);
  std::uint64_t count=0;
  Write(out,count);
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index&){
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    for(long p=block->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)){
      auto* data=PB::GetParticleDataPointer(p);
      const std::int32_t sp=PB::GetI(data);
      const double weight=block->block->GetLocalParticleWeight(sp)*PB::GetIndividualStatWeightCorrection(data);
      Write(out,sp);
      Vec x;PB::GetX(x.data(),data);
      for(double val:x) Write(out,val);
      auto* v=PB::GetV(data);
      for(int d=0;d<3;++d) Write(out,v[d]);
      Write(out,weight);Write(out,weight*FS::Units::ParticleChargeMass(sp).qGaussian);
      ++count;
    }
  });
  out.seekp(sizeof(witnessStep));
  Write(out,count);
  out.close();
  Check(bool(out),"pilot history: incomplete owner marker witness");
}
inline void WritePost(std::uint64_t step,const GC::Settings& cfg){
  const int count=CellCount();
  GC::Field div(count),old(count),now(count),b(count),exLocal(count);
  std::vector<int> mask(count);
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index& cell){
    const int id=CellID(cell);
    const auto* data=Centre(block,i,j,k);
    // Moments has just invoked ComputeDivE on the actual current E buffer.
    // Read both real charge slots; a refusal leaves new charge unchanged,
    // while a commit has already called the production re-deposit.
    div[id]=data[FS::divEIndex];old[id]=data[FS::netChargeOldIndex];now[id]=data[FS::netChargeNewIndex];
    b[id]=cfg.eta*(div[id]/(4*pi)-(1-cfg.gamma)*old[id]-cfg.gamma*now[id])/cfg.gamma;
    exLocal[id]=Corner(block,i,j,k)[FS::CurrentEOffset/sizeof(double)];
    // Active support can change after a commit. Rebuild the actual periodic
    // centre-CIC rows at these positions. Only the configured movable species
    // participates. The physical marker-owner traversal excludes halo copies.
    // The pilot has no body mask or pinned boundary cells.
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    for(long p=block->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)){
      auto* particle=PB::GetParticleDataPointer(p);
      const int sp=PB::GetI(particle);
      if(sp!=cfg.movableSpecies) continue;
      const double q=FS::Units::ParticleChargeMass(sp).qGaussian*block->block->GetLocalParticleWeight(sp)*
                     PB::GetIndividualStatWeightCorrection(particle);
      Vec x;PB::GetX(x.data(),particle);
      PG::Row row{};
      const auto status=PG::BuildRow(x,{0,0,0},{h,h,h},cells,q,row);
      Check(status!=PG::RowStatus::InvalidInput,"pilot history: invalid post-relocation marker");
      if(status==PG::RowStatus::InitialKnot) continue;
      for(int j=0;j<8;++j){
        const auto& g=row.gradient[j];
        if(g[0]!=0. || g[1]!=0. || g[2]!=0.) mask[row.centre[j]]=1;
      }
    }
  });
  for(auto* f:{&div,&old,&now,&b,&exLocal})
    MPI_Allreduce(MPI_IN_PLACE,f->data(),count,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,mask.data(),count,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if(!PIC::ThisThread){
    WriteFrame(post,step,{div,old,now,b,mask});
    Write(ex,step);WriteField(ex,exLocal);
    Check(bool(ex),"pilot history: incomplete corner Ex field");
  }
}
}
