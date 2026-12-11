/*
 * m-gitm.h
 *
 *  Created on: May 10, 2013
 *      Author: vtenishe
 */
//$Id: m-gitm.h,v 1.1 2016/09/11 20:25:35 yunilee Exp $


#ifndef _M_GITM_H_
#define _M_GITM_H_

#include "MTGCM.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <limits>

//the order of data variables in the M-GITM output file
#define _Tn_MGITM_    4
#define _Ti_MGITM_    5
#define _Te_MGITM_    6
#define _nCO2_MGITM_  7
#define _nO_MGITM_    8
#define _nN2_MGITM_   9
#define _nCO_MGITM_   10
#define _nO2P_MGITM_  11
#define _Ne_MGITM_    12
#define _UN_MGITM_    13
#define _VN_MGITM_    14
#define _WN_MGITM_    15
#define _nCOP_MGITM_  16 // logical CO+ field, Hot C native column 13

class cDataSetMGITM : public cDataSetMTGCM {
    // Own the native samples and the legacy [altitude][latitude][longitude]
    // pointer view. The pointers are bound only after all rows have been read.
    std::vector<double> values;
    std::vector<double*> rows;
    std::vector<double**> layers;

    static int NativeColumn(int variable,bool hotCarbon) {
        // Logical IDs follow PERMAX2. The Hot C layout omits SZA, reverses
        // Te/Ti, and includes the C and CO+ density columns.
        static constexpr int hotCarbonColumns[] = {
            0, 1, -1, 2, 3, 5, 4, 6, 7, 8, 9, 11, 13, 14, 15, 16, 12
        };
        if (variable<0 || variable>_nCOP_MGITM_ || (!hotCarbon && variable==_nCOP_MGITM_))
            exit(__LINE__,__FILE__,"M-GITM field is unavailable");
        return hotCarbon ? hotCarbonColumns[variable] : variable;
    }

    static long HeaderCount(const std::string& line) {
        // The native dimension lines end with a colon followed by a count.
        // Return zero when that count cannot describe a usable grid axis.
        const auto colon=line.rfind(':');
        if (colon==std::string::npos) return 0;
        const char* start=line.c_str()+colon+1;
        char* end;
        errno=0;
        const long count=std::strtol(start,&end,10);
        return errno!=ERANGE && end!=start && count>1 ? count : 0;
    }

public:
    struct Field {
        int variable;
        cDataSetMGITM* grid;
    };

    int VariableID=-1;
    cDataSetMGITM()=default;
    cDataSetMGITM(const cDataSetMGITM&)=delete;
    cDataSetMGITM& operator=(const cDataSetMGITM&)=delete;

    void ReadDataFile(int variable,const char* filename,bool hotCarbon=false) {
        // Standalone users keep the single-field API and use the same
        // column mapping and parser as the complete atmosphere load.
        ReadFields(filename,hotCarbon,{{variable,this}});
    }

    static void ReadFields(const char* filename,bool hotCarbon,const std::vector<Field>& fields) {
        if (!filename || std::strlen(filename)>=_MTGCM_READER_STRING_LENGTH_)
            exit(__LINE__,__FILE__,"Invalid M-GITM data file name");

        std::ifstream input(filename);
        if (!input) exit(__LINE__,__FILE__,"Cannot open M-GITM data file");
        std::string header[8];
        for (auto& line:header)
            if (!std::getline(input,line)) exit(__LINE__,__FILE__,"Incomplete M-GITM header");

        const size_t longitudeCount=HeaderCount(header[hotCarbon?2:3]);
        const size_t altitudeCount=HeaderCount(header[4]);
        const size_t declaredLatitudeCount=hotCarbon ? HeaderCount(header[3]) : 0;
        const auto largest=std::numeric_limits<size_t>::max();
        if (!longitudeCount || !altitudeCount || (hotCarbon && !declaredLatitudeCount) ||
            altitudeCount>largest/longitudeCount)
            exit(__LINE__,__FILE__,"Invalid M-GITM grid dimensions");
        const size_t columnsPerLatitude=longitudeCount*altitudeCount;
        if (declaredLatitudeCount>largest/columnsPerLatitude)
            exit(__LINE__,__FILE__,"M-GITM grid dimensions overflow");
        const size_t expected=columnsPerLatitude*declaredLatitudeCount;
        for (const auto& [variable,grid]:fields) {
            grid->VariableID=NativeColumn(variable,hotCarbon);
            if (grid->VariableID<0 || grid->PlanetRadius<0.0 ||
                grid->OutsideDomainInterpolationMode==_MTGCM_INTERPOLATION_MODE_UNDEFINED_)
                exit(__LINE__,__FILE__,"Invalid M-GITM field configuration");
            std::strcpy(grid->DataFileName,filename);
            // A second read replaces this field's owned values. Pointer
            // layers are rebuilt after the new grid size is verified.
            grid->values.clear();
        }

        double lonMin=HUGE_VAL,lonMax=-HUGE_VAL,latMin=HUGE_VAL,latMax=-HUGE_VAL;
        double altMin=HUGE_VAL,altMax=-HUGE_VAL;
        size_t rowCount=0;
        std::string line;
        const int columnCount=hotCarbon ? 17 : 16;
        const int altitudeColumn=hotCarbon ? 2 : 3;
        // Native rows are altitude, latitude, then longitude order. Tokenize
        // each row once, using the same strtod and unit conversions for both
        // formats. PERMAX2 omits the latitude count, so derive it from rows.
        while (std::getline(input,line)) {
            const auto first=line.find_first_not_of(" \t\r");
            if (first==std::string::npos || line[first]=='!') continue;
            const char* token=line.c_str()+first;
            double column[17];
            for (int i=0;i<columnCount;++i) {
                char* end;
                column[i]=std::strtod(token,&end);
                // Finite native values are also required for the dark-side
                // source shortcut to preserve the finite zero-rate result.
                if (end==token || !std::isfinite(column[i]))
                    exit(__LINE__,__FILE__,"Invalid numeric field in M-GITM row");
                token=end;
            }

            const double lon=column[0]/180.0*Pi;
            const double lat=column[1]/180.0*Pi;
            const double altitude=column[altitudeColumn]*1.0E3;
            lonMin=std::min(lonMin,lon); lonMax=std::max(lonMax,lon);
            latMin=std::min(latMin,lat); latMax=std::max(latMax,lat);
            altMin=std::min(altMin,altitude); altMax=std::max(altMax,altitude);
            for (const auto& field:fields) field.grid->values.push_back(column[field.grid->VariableID]);
            ++rowCount;
        }
        const size_t latitudeCount=rowCount/columnsPerLatitude;
        if (input.bad() || latitudeCount<=1 || rowCount%columnsPerLatitude || (expected && expected!=rowCount))
            exit(__LINE__,__FILE__,"M-GITM row count disagrees with grid dimensions");

        for (const auto& field:fields) {
            auto& grid=*field.grid;
            grid.nLongitudePoints=longitudeCount;
            grid.nLatitudePoints=latitudeCount;
            grid.nAltitudePoints=altitudeCount;
            grid.lonMin=lonMin; grid.lonMax=lonMax;
            grid.latMin=latMin; grid.latMax=latMax;
            grid.minAltitude=altMin; grid.maxAltitude=altMax;
            grid.dLon=(lonMax-lonMin)/(longitudeCount-1);
            grid.dLat=(latMax-latMin)/(latitudeCount-1);
            grid.dAltitude=(altMax-altMin)/(altitudeCount-1);
            // Restore the reader's indexed field view over contiguous
            // samples without copying the parsed values a second time.
            grid.rows.resize(altitudeCount*latitudeCount);
            grid.layers.resize(altitudeCount);
            for (size_t row=0;row<grid.rows.size();++row) grid.rows[row]=grid.values.data()+row*longitudeCount;
            for (size_t layer=0;layer<grid.layers.size();++layer) grid.layers[layer]=grid.rows.data()+layer*latitudeCount;
            grid.DataBuffer=grid.layers.data();
            grid.PrepareUpperScaleHeights();
        }
    }
};

#endif /* M_GITM_H_ */
