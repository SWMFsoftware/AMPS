#pragma once
#include "standalone_restart.h"
#include <cstdio>

// Historical FLUID particle-restart extension, in the writer's native
// ABI: long cycle, int previous magnetic byte offset, int current offset.
// Keep this record separate from the versioned standalone checkpoint.
// The two applications share precisely this layout. An invalid selector
// must never become an unchecked pointer offset in the next field gather.
namespace PIC::FieldSolver::Electromagnetic::ECSIM::CoupledRestart {
inline bool Write(FILE* f,long step,int previous,int current) {
  return step>=0 && StandaloneRestart::ValidMagneticSlots(previous,current) &&
      std::fwrite(&step,sizeof step,1,f)==1 && std::fwrite(&previous,sizeof previous,1,f)==1 &&
      std::fwrite(&current,sizeof current,1,f)==1;
}
inline bool Read(FILE* f,long& step,int& previous,int& current) {
  long level;
  int oldSlot,newSlot;
  if (std::fread(&level,sizeof level,1,f)!=1 || std::fread(&oldSlot,sizeof oldSlot,1,f)!=1 ||
      std::fread(&newSlot,sizeof newSlot,1,f)!=1 || level<0 ||
      !StandaloneRestart::ValidMagneticSlots(oldSlot,newSlot)) return false;
  step=level;
  previous=oldSlot;
  current=newSlot;
  return true;
}
// The FLUID launch flag remains meaningful for the application throughout
// initialization. The solver's deposit/build/output are one-time actions.
inline bool NeedsSetup(bool done,long cycle,bool resumed) { return !done && (cycle==0 || resumed); }
}
