#pragma once

#include "ecsim/gc_inlet.h"
#include <algorithm>
#include <cstring>

// Native restart layout witness, compiled only into a dedicated test
// executable. The same-size unrelated storage field is placed before or
// after the optional GC fields by the application, in separate processes.
namespace GCRestartLayoutProbe {
namespace Inlet=PIC::FieldSolver::Electromagnetic::ECSIM::Inlet;
using State=std::array<double,12>;
using Particles=std::map<std::uint64_t,State>;

inline std::string Action() {
  const char* value=std::getenv("AMPS_GC_RESTART_ACTION");
  return value ? value : "";
}

inline void ReserveSameSizeField(bool beforeParser) {
  if (Action().empty()) return;
  const char* position=std::getenv("AMPS_GC_RESTART_PADDING");
  if (!position || (std::strcmp(position,"before") && std::strcmp(position,"after")))
    Stop("GC restart probe: specify padding before or after the GC fields");
  if (beforeParser==(std::strcmp(position,"before")==0)) {
    long unrelated;
    PB::RequestDataStorage(unrelated,sizeof(std::uint64_t),alignof(std::uint64_t));
  }
  if (!beforeParser) Inlet::SetIdentifierRanges(nx*nx*nx*2,4,8);
}

inline Particles Capture(bool initializeIdentifiers) {
  Particles particles;
  ForBlocks([&](Block* block) {
    for (int cell=0;cell<patchSize*patchSize*patchSize;++cell) {
      for (long ptr=block->block->FirstCellParticleTable[cell];ptr!=-1;ptr=PB::GetNext(ptr)) {
        auto* data=PB::GetParticleDataPointer(ptr);
        const int species=PB::GetI(data);
        const double* x=PB::GetX(data);
        State state{};
        std::copy_n(x,3,state.begin());
        std::copy_n(PB::GetV(data),3,state.begin()+3);
        state[6]=species;
        state[7]=PB::GetVParallel(data);
        state[8]=PB::GetVNormal(data);
        state[9]=PB::GetMagneticMoment(data);
        state[10]=PB::GetIndividualStatWeightCorrection(data);
        state[11]=block->block->GetLocalParticleWeight(species);
        if (initializeIdentifiers) {
          int globalCell=0,ordinal=0;
          for (int d=2;d>=0;--d) {
            const double u=(x[d]-Run.lower)/h;
            const auto index=static_cast<int>(std::floor(u));
            if (index<0 || index>=nx) Stop("GC restart probe: marker outside the prescribed grid");
            globalCell=nx*globalCell+index;
            ordinal=2*ordinal+static_cast<int>(u-index>=0.5);
          }
          Inlet::SetIdentifier(data,Inlet::MakeIdentifier(Inlet::Origin::Initial,
              species*nx*nx*nx+globalCell,0,ordinal));
        }
        const auto identifier=Inlet::Identifier(data);
        if (!identifier || !particles.emplace(identifier,state).second)
          Stop("GC restart probe: missing or duplicate marker identifier");
      }
    }
  });
  return particles;
}

inline void Clear() {
  ForBlocks([](Block* block) {
    for (int cell=0;cell<patchSize*patchSize*patchSize;++cell) {
      long& head=block->block->FirstCellParticleTable[cell];
      while (head!=-1) PB::DeleteParticle(head,head);
    }
  });
}

inline bool RunProbe() {
  const auto action=Action();
  if (action.empty()) return false;
  constexpr char filename[]="gc-layout.restart";
  constexpr long globalCount=2*nx*nx*nx*8;
  std::printf("GC restart probe: rank=%d record_bytes=%ld layout_extension=%016llx\n",PIC::ThisThread,
      PB::ParticleDataLength,static_cast<unsigned long long>(Inlet::ParticleLayoutTag()));
  if (action=="count") {
    if (PIC::Restart::GetRestartFileParticleNumber(filename)!=globalCount) Stop("GC restart probe: wrong count");
  }
  else if (action=="read") {
    PIC::Restart::ReadParticleData(filename);
    if (Capture(false).empty()) Stop("GC restart probe: empty restored rank");
  }
  else if (action=="write") {
    PrepareParticles();
    const auto initial=Capture(true);
    PIC::Restart::SaveParticleData(filename);
    if (PIC::Restart::GetRestartFileParticleNumber(filename)!=globalCount) Stop("GC restart probe: wrong count");
    Clear();
    PIC::Restart::ReadParticleData(filename);
    const auto restored=Capture(false);
    if (initial.size()!=restored.size()) Stop("GC restart probe: wrong restored rank count");
    for (const auto& marker:initial) {
      const auto found=restored.find(marker.first);
      if (found==restored.end() || std::memcmp(marker.second.data(),found->second.data(),sizeof(State))!=0)
        Stop("GC restart probe: restored ID or physical state differs");
    }
  }
  else Stop("GC restart probe: unknown action");
  std::printf("GC restart probe: completed %s rank=%d\n",action.c_str(),PIC::ThisThread);
  return true;
}
}
