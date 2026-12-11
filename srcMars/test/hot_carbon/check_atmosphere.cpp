// Compare the actual M-GITM reader's axes and CO2 buffer with every native
// data row. The two published file layouts differ by an SZA column.
#include "m-gitm.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

static_assert(_MARS__RADIUS_ == EXPECTED_MARS_RADIUS_M, "unexpected configured Mars radius");

int main(int argc, char** argv) {
  if (argc != 3 || (std::string(argv[1]) != "HotC" && std::string(argv[1]) != "PERMAX2")) {
    std::cerr << "Usage: check_atmosphere {HotC|PERMAX2} file\n";
    return 2;
  }
  const bool has_sza = std::string(argv[1]) == "PERMAX2";
  std::ifstream native(argv[2]);
  std::string line;
  const char* data_marker = has_sza ? "#Start" : "#START";
  while (std::getline(native, line) && line.find(data_marker) != 0) {}
  if (!native) {
    std::cerr << argv[2] << " has no #START record\n";
    return 2;
  }

  cDataSetMGITM field;
  field.PlanetRadius = _MARS__RADIUS_;
  field.OutsideDomainInterpolationMode = _MTGCM_INTERPOLATION_MODE_VERTICAL_CONSTANT_;
  field.ReadDataFile(has_sza ? cDataSetMGITM::HotO_CO2_Column : _nCO2_MGITM_, argv[2], has_sza);
  if (field.nLongitudePoints != 72 || field.nLatitudePoints != 36 || field.nAltitudePoints != 81) {
    std::cerr << argv[2] << " expected a 72 by 36 by 81 longitude/latitude/altitude grid\n";
    return 1;
  }

  int rows = 0;
  for (int k = 0; k < field.nAltitudePoints; ++k) {
    for (int j = 0; j < field.nLatitudePoints; ++j) {
      for (int i = 0; i < field.nLongitudePoints; ++i) {
        ++rows;
        double lon_deg, lat_deg, sza_deg, alt_km, temperatures[3], co2_m3;
        std::getline(native, line);
        std::istringstream columns(line);
        if (!(columns >> lon_deg >> lat_deg) || (has_sza && !(columns >> sza_deg)) ||
            !(columns >> alt_km >> temperatures[0] >> temperatures[1] >> temperatures[2] >> co2_m3)) {
          std::cerr << argv[2] << " invalid data row " << rows << '\n';
          return 2;
        }
        // The reader stores angles in radians, altitudes in metres and native
        // density in m^-3. The angular allowance covers conversion roundoff.
        const double lon = field.lonMin + i * field.dLon;
        const double lat = field.latMin + j * field.dLat;
        if (!(std::abs(lon_deg * Pi / 180.0 - lon) <= 1e-12) ||
            !(std::abs(lat_deg * Pi / 180.0 - lat) <= 1e-12) ||
            alt_km * 1000.0 != field.minAltitude + k * field.dAltitude ||
            co2_m3 != field.DataBuffer[k][j][i]) {
          std::cerr << argv[2] << " reader disagrees with native row " << rows << '\n';
          return 1;
        }
      }
    }
  }
  if (native >> line) {
    std::cerr << argv[2] << " contains additional data after row " << rows << '\n';
    return 1;
  }
  std::cout << "PASS " << argv[2] << " " << rows << " native rows verified, Mars radius "
            << static_cast<long>(_MARS__RADIUS_) << " m\n";
  return 0;
}
