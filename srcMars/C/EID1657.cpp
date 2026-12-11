#include "pic.h"
#include "rnd.h"
#include "Carbon.h"

#if _C_SPEC_ >= 0
// Stage the pinned table and channel-specific symbols before compiling C.
#include "data/native/1657/EIDFrequency.h"
#include "data/native/1657/freq_data.cpp"

namespace newMars::Carbon {
namespace {
cEID1657 model;

// Look for the largest populated energy before extrapolation, because
// the legacy step limiter uses the native maximum before recoil partition.
double MaximumEnergy() {
    double maximum = 0.0;
    for (std::size_t i = 0; i < FreqData1657::freq_flat.size(); ++i) {
        if (FreqData1657::freq_flat[i] > 0.0f) {
            const auto energy = FreqData1657::excess_e[i % FreqData1657::excess_e.size()];
            maximum = std::max(maximum, static_cast<double>(energy));
        }
    }
    if (maximum <= 0) exit(__LINE__, __FILE__, "No positive EID excess energy");
    return maximum * 1.602176634e-19;
}

// Initialize on every rank. The caller enables the legacy output file on
// rank zero only because each rank has the same derived frequency table.
void Initialize(bool diagnostics) {
    model.build_extrapolation_model();
    if (diagnostics) model.write_total_freq_0_1000km();
}
}

const EIDChannel EID1657{
    MaximumEnergy, Initialize,
    [](double altitude, double sza) -> double { return model.total_frequency(altitude, sza); },
    [](double altitude, double sza) { return model.GetExcessEnergy(altitude, sza); }
};
}
#endif
