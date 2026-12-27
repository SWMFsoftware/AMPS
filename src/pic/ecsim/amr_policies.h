#pragma once

#include <string>
#include "../particle_population/population_types.h"

namespace PIC::FieldSolver::Electromagnetic::ECSIM::AMRPolicies {
enum class Weight { BuildDefault, Legacy, Conservative };
enum class Exchange { Collective, Neighbors };
enum class Population { None, InterfacePresplit, Adaptive };

struct Settings {
  Weight weight=Weight::BuildDefault;
  Exchange exchange=Exchange::Collective;
  Population population=Population::None;
  int baseParticlesPerCell=0;
  int collarCells=2;
  ParticlePopulation::Policy adaptive{};
};

// Call collectively after PIC::InitMPI and before the first particle sweep.
// Applications with a runtime document can use ParseBlock and then Configure.
void Configure(const Settings& settings);
void ConfigureFromFile(const std::string& path);
void BroadcastSettings(Settings& settings);
bool Configured();
bool PresplitEnabled();
void CheckBeforeStep();

// Optional read-only witness of the generation used for the next deposit.
// The bounded wind driver registers it only for a disabled population
// policy. The observer may inspect lists but cannot change their order,
// sample the application RNG, move markers or alter the field state.
inline void (*observeBeforeControl)()=nullptr;

// A fixed, body-free wind experiment is the sole client allowed to attach
// this owner-list transaction. Normal Configure() still rejects adaptive
// decks. A baseline also consumes one generation per physical push, so a
// cached response cannot silently skip the census on a zero-removal step.
// Return only after collective admission, mutation (if any) and verification.
using WindOperation=void(*)(std::uint64_t);
void ConfigureWindExperiment(const Settings&,WindOperation);
bool WindExperimentEnabled();
std::uint64_t PopulationGeneration();

// The normal ECSIM step calls this on its owner lists, after exchange and
// before the next response assembly. It also supports applications that
// explicitly drive those same stages. Returns this rank's added markers.
long AfterExchange();
}
