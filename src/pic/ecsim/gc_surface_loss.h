#ifndef AMPS_ECSIM_GC_SURFACE_LOSS_H
#define AMPS_ECSIM_GC_SURFACE_LOSS_H

#include <array>
#include <cstdint>
#include <map>
#include <utility>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::SurfaceLoss {

enum class Stage { Predictor, Transport, InletPreStep, Count };

// Integrated macro-particle losses, positive energy and signed charge and
// momentum. Code units (SI or normalized), in the simulation frame.
struct Budget {
  double charge=0.0;
  double energy=0.0;
  std::array<double,3> momentum{};
  std::uint64_t absorbed=0;

  void Add(const Budget& b) {
    charge+=b.charge;
    energy+=b.energy;
    for (int d=0;d<3;++d) momentum[d]+=b.momentum[d];
    absorbed+=b.absorbed;
  }
};

struct Report {
  std::array<Budget,static_cast<unsigned>(Stage::Count)> stages{};
  std::map<std::pair<int,long>,Budget> elements; // (species, surface element)
};

struct Contact {
  long particle; // valid for this call only
  int species;
  Stage stage;
  std::array<double,3> start,end,velocity,point;
  bool absorbed=false;
  long element=-1;
  Budget budget;
};

// The observer copies the record during the call. It may run on several
// mover threads. Install it between steps and synchronize writes in it.
using Observer=void (*)(const Contact&);
extern Observer ObserveContact;
void Record(const Contact&);
void BeginStep();
void PrintStepIfRequested();
// Rank-local reports. Read from the serial step driver after mover threads join.
const Report& StepReport();
const Report& CumulativeReport();

}

#endif
