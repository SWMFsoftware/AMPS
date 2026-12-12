#pragma once

#include <string>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::AMRPolicies {
enum class Weight { BuildDefault, Legacy, Conservative };
enum class Exchange { Collective, Neighbors };
enum class Population { None, InterfacePresplit };

struct Settings {
  Weight weight=Weight::BuildDefault;
  Exchange exchange=Exchange::Collective;
  Population population=Population::None;
  int baseParticlesPerCell=0;
  int collarCells=2;
};

// Call collectively after PIC::InitMPI and before the first particle sweep.
// Applications with a runtime document can use ParseBlock and then Configure.
void Configure(const Settings& settings);
void ConfigureFromFile(const std::string& path);
void BroadcastSettings(Settings& settings);
bool Configured();
bool PresplitEnabled();
void CheckBeforeStep();

// The normal ECSIM step calls this on its owner lists, after exchange and
// before the next response assembly. It also supports applications that
// explicitly drive those same stages. Returns this rank's added markers.
long AfterExchange();
}
