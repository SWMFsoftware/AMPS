#pragma once

namespace newMars::Carbon {
enum class Case { Off, PDCO, PDCO2, PICO, COpDR, EID1561, EID1657 };
// Each EID channel has separate native float arrays and extrapolation state.
// The interface uses altitude in km and SZA in degrees, matching the tables.
// Frequencies are in s^-1 and both energy functions return joules.
struct EIDChannel {
    double (*maximumEnergy)();
    void (*initialize)(bool);
    double (*frequency)(double, double);
    double (*energy)(double, double);
};
#if _C_SPEC_ >= 0
extern const EIDChannel EID1561, EID1657;
void Prepare();
void Initialize();
void StartupMap();
double Rate(double* x); // C atoms m^-3 s^-1 at body-centred x in m.
double RecombinationRate(double* x);
void Velocity(double* x, double* velocity);
double MaximumSpeed(); // Legacy source limit for local time steps, in m/s.
int ReferenceInjectionParticleNumber(); // Normalization used in the frozen handoff runs.
double CrossSection(int partner, double energy);
double Majorant(int partner);
double ScatteringAngle(int partner, double energy);
#endif
}
