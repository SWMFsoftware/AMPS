#pragma once
#include <cstdint>
#include <cstring>
#include <fstream>

// Passive trajectory input for a single frozen, correction-off periodic
// pilot. A private marker field travels through the normal AMPS exchange.
// It is allocated only in this fixture when its endpoint trace is requested.
namespace FullOrbitGaussTaperPaths {
using namespace ApplicationScreen;
inline std::ofstream trace;
inline long idOffset=-1;
inline constexpr int columns=8;

inline void Reserve() {
  PB::RequestDataStorage(idOffset,sizeof(std::uint64_t),alignof(std::uint64_t));
}

inline void Tag(long marker,const Index& cell,int sp) {
  if(idOffset<0) return;
  const std::uint64_t key=2*CellID(cell)+int(sp==species[1]);
  std::memcpy(PB::GetParticleDataPointer(marker)+idOffset,&key,sizeof key);
}

inline void Open() {
  const int side=cells[0];
  Check(idOffset>=0 && PIC::nTotalThreads==4 && cells==Index{side,side,side} &&
      ((h==.5 && (dt==.125 || dt==.0625)) || (h==.25 && dt==.125)) &&
      !PIC::Mover::GetRegisteredInternalSphere(),
      "taper trajectories: requires the frozen body-free four-rank fixture");
  PIC::Mover::RequireECSIMFullOrbitMover();
  if(!PIC::ThisThread) {
    trace.open("taper-endpoints.bin",std::ios::out|std::ios::binary|std::ios::trunc);
    Check(bool(trace),"taper trajectories: cannot open endpoint output");
  }
}

inline void Capture(std::uint64_t completedPushes) {
  if(idOffset<0) return;
  const int markerSlots=2*CellCount();
  std::vector<double> markers(columns*markerSlots),charge(CellCount());
  std::vector<int> seen(markerSlots);
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& c) {
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    for(long p=b->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
      auto* record=PB::GetParticleDataPointer(p);
      std::uint64_t key;
      std::memcpy(&key,record+idOffset,sizeof key);
      const int sp=PB::GetI(record);
      Check(key<markerSlots && (sp==species[0] || sp==species[1]) &&
          int(key%2)==int(sp==species[1]),"taper trajectories: invalid exported marker ID");
      ++seen[key];
      auto* row=markers.data()+columns*key;
      row[0]=PIC::ThisThread+1; // zero denotes a launch hole, not rank zero
      row[1]=FS::Units::ParticleChargeMass(sp).qGaussian*b->block->GetLocalParticleWeight(sp)*
          PB::GetIndividualStatWeightCorrection(record);
      std::copy_n(PB::GetX(record),3,row+2);
      std::copy_n(PB::GetV(record),3,row+5);
    }
    // Read the actual charge cache after its standard production scatter
    // and exchange. Convert density to extensive charge for incidence
    // with a signed, already time-integrated trajectory face transfer.
    charge[CellID(c)]=h*h*h*Centre(b,i,j,k)[FS::netChargeNewIndex];
  });
  MPI_Allreduce(MPI_IN_PLACE,seen.data(),seen.size(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  // The Q1 pilot loads each marker at i+3/4 of its initial x cell.
  // The same physical one-unit empty gap applies on both mesh levels.
  for(int key=0;key<markerSlots;++key) {
    const double x=((key/2)%cells[0]+.75)*h;
    Check(seen[key]==int(std::abs(x-4.)>.5),"taper trajectories: marker missing or duplicated after exchange");
  }
  MPI_Reduce(!PIC::ThisThread ? MPI_IN_PLACE : markers.data(),markers.data(),markers.size(),
      MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(!PIC::ThisThread ? MPI_IN_PLACE : charge.data(),charge.data(),charge.size(),
      MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  if(!PIC::ThisThread) {
    trace.write(reinterpret_cast<const char*>(&completedPushes),sizeof(completedPushes));
    trace.write(reinterpret_cast<const char*>(markers.data()),markers.size()*sizeof(double));
    trace.write(reinterpret_cast<const char*>(charge.data()),charge.size()*sizeof(double));
    Check(bool(trace),"taper trajectories: incomplete endpoint or charge output");
  }
}

inline void Close() {
  if(!PIC::ThisThread) {
    trace.close();
    Check(bool(trace),"taper trajectories: failed to close endpoint output");
    std::printf("FO_GAUSS_TAPER_PATHS_V1 version=1 slots=%d columns=%d cells=%d\n",
        2*CellCount(),columns,CellCount());
  }
}
}
