// Gate T1: a runtime Hot C table equals, bit for bit, the array the compiler
// built from the original handoff header.
//
// check_tables.py compiles this file once per table, with macros naming the
// handoff header and the arrays to compare (the handoff is never copied or
// patched), and links it with the production reader srcMars/C/Tables.cpp.
//   ./table_bitwise TABLE_FILE     prints "PASS <n> values" or the first mismatch
#include "Tables.h"

#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace {
using newMars::Carbon::LoadTable;
using newMars::Carbon::Table;
using newMars::Carbon::TableSource;

long compared = 0;

template <typename T>
bool Same(const char* name, const T* compiled, const std::vector<T>& loaded, std::size_t count) {
    if (loaded.size() != count) {
        std::printf("FAIL %s: %zu runtime values, %zu compiled\n", name, loaded.size(), count);
        return false;
    }
    for (std::size_t i = 0; i < count; ++i, ++compared)
        if (std::memcmp(&compiled[i], &loaded[i], sizeof(T))) {
            std::printf("FAIL %s[%zu]: compiled %.17g, runtime %.17g\n", name, i,
                        static_cast<double>(compiled[i]), static_cast<double>(loaded[i]));
            return false;
        }
    return true;
}
}

#if defined(CHECK_PHOTON)
// The sampler class would pull in AMPS headers; only its row type is needed.
#define PHOTODISSOCIATIONFREQUENCY_H_
struct cPhotodissociationFrequency { double Wavelength, Frequency, ExcessEnergy; };
#include HANDOFF_HEADER
#define KIND "photon-spectrum"
bool Check(const Table& table) {
    std::vector<double> wavelength, frequency, excess;
    for (const auto& row : PHOTON_DATA) {
        wavelength.push_back(row.Wavelength);
        frequency.push_back(row.Frequency);
        excess.push_back(row.ExcessEnergy);
    }
    const std::size_t n = PHOTON_LENGTH;
    bool ok = Same("wavelength_nm", wavelength.data(), table.Doubles("wavelength_nm"), n) &&
              Same("frequency_s-1", frequency.data(), table.Doubles("frequency_s-1"), n) &&
              Same("excess_energy_eV", excess.data(), table.Doubles("excess_energy_eV"), n);
#ifdef PHOTON_TOTAL
    // The literal total formerly compiled into Carbon.cpp for this season.
    const double total = PHOTON_TOTAL, declared = table.Number("total_frequency_s-1");
    ok = ok && Same("total_frequency_s-1", &total, std::vector<double>{declared}, 1);
#endif
    return ok;
}
#elif defined(CHECK_EID)
#include HANDOFF_SOURCE // defines FreqData::freq_flat and includes the axes
#define KIND "eid-spectrum"
bool Check(const Table& table) {
    using namespace FreqData;
    return Same("alt_centers_km", alt_centers_km.data(), table.Doubles("alt_centers_km"), alt_centers_km.size()) &&
           Same("sza_centers_deg", sza_centers_deg.data(), table.Doubles("sza_centers_deg"), sza_centers_deg.size()) &&
           Same("e_centers", e_centers.data(), table.Floats("e_centers"), e_centers.size()) &&
           Same("delta_e", delta_e.data(), table.Floats("delta_e"), delta_e.size()) &&
           Same("excess_e", excess_e.data(), table.Floats("excess_e"), excess_e.size()) &&
           Same("freq_flat", freq_flat.data(), table.Floats("freq_flat"), freq_flat.size());
}
#elif defined(CHECK_CO)
#include "CO_data.h"
#define KIND "dcs-c-o"
bool Check(const Table& table) {
    return Same("energy_eV", COData::energy, table.Doubles("energy_eV"), 77) &&
           Same("angle_deg", COData::angle_deg, table.Doubles("angle_deg"), 1801) &&
           Same("tcs_m2", COData::tcs, table.Doubles("tcs_m2"), 77) &&
           Same("dcs_m2_sr", &COData::dcs[0][0], table.Doubles("dcs_m2_sr"), 77*1801);
}
#elif defined(CHECK_CO2)
// The C-CO2 class would pull in AMPS headers; only its row types are needed.
#define DIFFERENTIALCROSSSECTION_CCO2_E_H_
struct cDiffCrossSectionAngularProfileCCO2 { double ScatteringAngle; double DifferentialCrossSection[41]; };
struct cDiffCrossSectionEnergyTableCCO2 { double CollisionEnergyData; };
#include "NewCCO2-table_E.h"
#include "NewCCO2-allE-total-smoothed.h"
#define KIND "dcs-c-co2"
bool Check(const Table& table) {
    std::vector<double> energy, angle, dcs;
    for (const auto& row : _NEWCCO2_TABLE_E_DATA_) energy.push_back(row.CollisionEnergyData);
    for (const auto& row : _NEWCCO2_allE_DATA_) {
        angle.push_back(row.ScatteringAngle);
        dcs.insert(dcs.end(), row.DifferentialCrossSection, row.DifferentialCrossSection + 41);
    }
    return Same("energy_eV", energy.data(), table.Doubles("energy_eV"), energy.size()) &&
           Same("angle_deg", angle.data(), table.Doubles("angle_deg"), angle.size()) &&
           Same("dcs", dcs.data(), table.Doubles("dcs"), dcs.size());
}
#else
#error "Define CHECK_PHOTON, CHECK_EID, CHECK_CO or CHECK_CO2"
#endif

int main(int argc, char** argv) {
    if (argc != 2) {
        std::fprintf(stderr, "usage: %s TABLE_FILE\n", argv[0]);
        return 2;
    }
    try {
        TableSource source;
        source.name = argv[1];
        source.kind = KIND;
        source.path = argv[1];
        if (!Check(LoadTable(source))) return 1;
    } catch (const std::exception& error) {
        std::printf("ERROR %s\n", error.what());
        return 2;
    }
    std::printf("PASS %ld values bitwise equal\n", compared);
    return 0;
}
