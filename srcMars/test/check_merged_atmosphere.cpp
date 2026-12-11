// Verify field and axis wiring in the production reader without running a mesh.
#include "m-gitm.h"

#include <array>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

// Encode the longitude-cell index in the scalar field so reflected samples
// cannot accidentally agree. Probe near 0/360 and on either side of 90 deg
// in both hemispheres. The independent oracle uses the requested angles.
bool CheckLongitudeSeam(double originDegrees) {
    cDataSetMTGCM grid;
    grid.PlanetRadius=_MARS__RADIUS_;
    grid.nAltitudePoints=2;
    grid.nLatitudePoints=2;
    grid.nLongitudePoints=72;
    grid.minAltitude=100000;
    grid.dAltitude=2500;
    grid.latMin=-Pi/4;
    grid.dLat=Pi/2;
    grid.lonMin=originDegrees*Pi/180;
    grid.dLon=5*Pi/180;
    double columns[72];
    for (int i=0; i<72; ++i) columns[i]=i;
    double* latitudeRows[]={columns,columns};
    double** altitudeLayers[]={latitudeRows,latitudeRows};
    grid.DataBuffer=altitudeLayers;
    const double r=grid.PlanetRadius+101000;
    for (double longitude : {-91.,-89.,-1.,1.,89.,91.}) {
        const double angle=longitude*Pi/180;
        double point[]={r*cos(angle),r*sin(angle),0};
        const double wrapped=longitude<0 ? longitude+360 : longitude;
        const int index=std::max(0,std::min(70,static_cast<int>((wrapped-originDegrees)/5)));
        if (grid.Interpolate(point)!=index) {
            std::cerr<<"Wrong native longitude bin at "<<longitude<<" deg, grid origin "
                     <<originDegrees<<" deg\n";
            return false;
        }
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc==2 && std::string(argv[1])=="--seam") {
        if (!CheckLongitudeSeam(0) || !CheckLongitudeSeam(2.5)) return 1;
        std::cout<<"PASS longitude seams for 0 and 2.5 degree origins\n";
        return 0;
    }
    if (argc!=3 || (std::string(argv[1])!="PERMAX2" && std::string(argv[1])!="HotC")) {
        std::cerr<<"Usage: check_merged_atmosphere {PERMAX2|HotC} FILE\n";
        return 2;
    }
    const bool hotC=std::string(argv[1])=="HotC";
    // Use the native header columns as the independent reference. The source
    // and collision callbacks use logical IDs even where Te/Ti order differs.
    const std::array<int, 13> logical{_Tn_MGITM_,_Te_MGITM_,_Ti_MGITM_,_nCO2_MGITM_,
         _nO_MGITM_,_nN2_MGITM_,_nCO_MGITM_,_nO2P_MGITM_,_Ne_MGITM_,
         _UN_MGITM_,_VN_MGITM_,_WN_MGITM_,_nCOP_MGITM_};
    const std::array<int, 13> native=hotC ? std::array<int, 13>{3,4,5,6,7,8,9,11,13,14,15,16,12}
                                         : std::array<int, 13>{4,6,5,7,8,9,10,11,12,13,14,15,-1};
    std::array<cDataSetMGITM, logical.size()> fields;
    const std::size_t count=hotC ? fields.size() : fields.size()-1;
    std::vector<cDataSetMGITM::Field> inputFields;
    for (std::size_t field=0; field<count; ++field) {
        auto& grid=fields[field];
        grid.PlanetRadius=_MARS__RADIUS_;
        grid.OutsideDomainInterpolationMode=_MTGCM_INTERPOLATION_MODE_VERTICAL_CONSTANT_;
        inputFields.push_back({logical[field],&grid});
    }
    cDataSetMGITM::ReadFields(argv[2],hotC,inputFields);
    for (std::size_t field=0; field<count; ++field) {
        const auto& grid=fields[field];
        if (grid.nLongitudePoints!=72 || grid.nLatitudePoints!=36 || grid.nAltitudePoints!=81) {
            std::cerr<<argv[2]<<": incorrect native dimensions\n";
            return 1;
        }
    }

    std::ifstream input(argv[2]);
    std::string line;
    // Both layouts have eight header lines including their data marker.
    for (int header=0; header<8; ++header) std::getline(input,line);
    int row=0;
    const auto& grid=fields.front();
    for (int k=0; k<81; ++k) for (int j=0; j<36; ++j) for (int i=0; i<72; ++i) {
        ++row;
        std::array<double,17> columns{};
        std::getline(input,line);
        std::istringstream values(line);
        const int nColumns=hotC ? 17 : 16;
        for (int column=0; column<nColumns; ++column) if (!(values>>columns[column])) {
            std::cerr<<argv[2]<<": invalid data at row "<<row<<"\n";
            return 1;
        }
        // Angular roundoff comes from converting degree grid coordinates to
        // radians. The altitudes and the values stored by the reader are exact.
        if (std::abs(columns[0]*Pi/180-(grid.lonMin+i*grid.dLon))>1e-12 ||
            std::abs(columns[1]*Pi/180-(grid.latMin+j*grid.dLat))>1e-12 ||
            columns[hotC?2:3]*1.0e3!=grid.minAltitude+k*grid.dAltitude) {
            std::cerr<<argv[2]<<": grid coordinate mismatch at row "<<row<<"\n";
            return 1;
        }
        for (std::size_t field=0; field<count; ++field) {
            if (columns[native[field]]!=fields[field].DataBuffer[k][j][i]) {
                std::cerr<<argv[2]<<": column "<<native[field]+1<<" mismatch at row "<<row<<"\n";
                return 1;
            }
        }
    }
    if (input>>line) {
        std::cerr<<argv[2]<<": extra data after row "<<row<<"\n";
        return 1;
    }
    std::cout<<"PASS "<<argv[2]<<": "<<row<<" rows and "<<count<<" fields\n";
}
