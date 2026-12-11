#pragma once
#include <string>
#include "C/Carbon.h"
#include "C/Tables.h"
#include "RateCoefficient.h"

namespace newMars {
// One resolved input per executable invocation. Legacy single-species replay
// uses native atmosphere coordinates and the compiled surface radius. The
// settings are written before seeding, then read by the AMPS callbacks.
struct ReplaySettings {
    bool oxygen = false;
    Carbon::Reaction carbon = Carbon::Reaction::Off; // Selected Hot C reaction model.
    bool startupMaps = false;
    int startupMapLayers = 500;       // Altitude layers of the PDCO2 startup map (startup_maps).
    bool sourceBalance = true;        // source_balance: cyclic (true) or off.
    bool diagnostics = false;
    int steps = 0;                    // PIC iterations. Zero uses the compiled deck.
    int seed = -1;                    // Legacy rnd_seed() sentinel, or an explicit rank seed.
    double latitude = -24.0;          // Planetocentric subsolar latitude, degrees.
    double longitude = 0.0;          // Native east longitude, degrees.
    double partnerTemperature = 179.0; // Neutral collision bath temperature in K.
    double ionopause = 350000.0;      // Legacy O loss cutoff and shadow padding, in m.
    double distance = 1.381497;       // Heliocentric distance in AU.
    double photoMin = 3.7e6;          // Solar-minimum photoionization lifetime at 1 AU, in s.
    double photoMax = 1.7e6;          // Solar-maximum photoionization lifetime at 1 AU, in s.
    // alpha(Te) of the active recombination source (O2+ for O, CO+ for
    // COpDR), selected with rate_model in the runtime input.
    RateCoefficient::Law recombination;
    std::string atmosphere;           // Production and collision forcing.
    std::string diagnostic;           // Optional, separate PDCO2 startup-map forcing.
    // Hot C library tables selected by the case (files SHA-256 verified):
    Carbon::TableSource spectrum;     // Photon or electron-impact spectrum, if the reaction uses one.
    Carbon::TableSource collisionO;   // C-O cross sections (kind dcs-c-o).
    Carbon::TableSource collisionCO2; // C-CO2 cross sections (kind dcs-c-co2).
    std::string sourceCacheDirectory; // Optional scratch directory for initialized cell data.
    std::string inputDigest;          // Canonical selected input, including the asset hashes.
    std::string executablePath;      // Used to invalidate startup data when the build changes.
};

const ReplaySettings& Settings();
// Return true after validating an input-only invocation.
bool LoadSettings(int argc, char** argv);
bool Active(int species);
inline bool CarbonActive() { return Settings().carbon != Carbon::Reaction::Off; }
}
