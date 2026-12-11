#pragma once
// Hot C model library.
//
// Every Hot C reaction model is compiled into the executable. The runtime
// input selects one per case with `reaction = NAME`, and names the data each
// model needs (spectrum and collision tables) in `#begin table` blocks; see
// srcMars/README.md. Nothing about the choice is fixed at build time.
#include <string>

class cAtmospherePoint; // AtmospherePoint.h

namespace newMars::Carbon {
// Source reactions. The string names are the values of `reaction` in the
// runtime input; Reactions() lists them with the data each one requires.
enum class Reaction {
    Off,
    PhotodissociationCO,   // co-photodissociation:              CO + hv -> C + O
    PhotodissociationCO2,  // co2-photodissociation:             CO2 + hv -> C + O2
    PhotoionizationCO,     // co-dissociative-photoionization:   CO + hv -> C + O+ + e
    RecombinationCOp,      // cop-electron-recombination:        CO+ + e -> C + O
    ElectronImpactCO2      // co2-electron-impact-dissociation:  CO2 + e -> C + O + O
};

// What the runtime input must provide for a reaction model.
struct ReactionInfo {
    Reaction id;
    const char* name;       // Value of `reaction`.
    const char* tableKind;  // Kind of the `spectrum` table, or nullptr when none is used.
    bool rateModel;         // True when the case selects `rate_model` (recombination).
};
const ReactionInfo* FindReaction(const std::string& name);
std::string ReactionNames(); // "co-photodissociation, ..." for error messages.

// Table kinds of the two collision partners with tabulated cross sections.
constexpr const char* CollisionTableKindO = "dcs-c-o";
constexpr const char* CollisionTableKindCO2 = "dcs-c-co2";

#if _C_SPEC_ >= 0
void Prepare();     // Load the selected source tables; before callbacks are registered.
void Initialize();  // Load collision tables and build samplers; after the atmosphere.
void StartupMap();  // Optional historical PDCO2 diagnostic map (startup_maps = on).
double Rate(double* x); // C atoms m^-3 s^-1 at body-centred x in m.
// The same rate, sharing the position's coordinates and field values with
// other lookups at that point (bitwise equal to Rate(point.x)).
double Rate(cAtmospherePoint& point);
// The background registry index, or -1 when the source uses another model.
int PhotonParentSpecies();
// Evaluate a photon source at x using a parent density already in m^-3.
double PhotonRateFromParentDensity(const double* x,double density);
double RecombinationRate(double* x);
double RecombinationRate(cAtmospherePoint& point);
void Velocity(double* x, double* velocity);
double MaximumSpeed(); // Legacy source limit for local time steps, in m/s.
int ReferenceInjectionParticleNumber(); // Normalization used in the frozen handoff runs.
double CrossSection(int partner, double energy);
double Majorant(int partner);
double ScatteringAngle(int partner, double energy);
// One line per selected library element, printed by rank 0 at startup.
std::string Describe();
#endif
}
