#include "Mars.h"
#include "input/amps_input_digest.h"

#include <algorithm>
#include <cfenv>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <sys/utsname.h>
#include <unistd.h>

namespace newMars::SourceCache {
namespace {
namespace fs=std::filesystem;
using AMPS::InputDigest::Sha256Hex;

// Each MPI rank owns its own buffer. The volume-source callback advances
// this cursor as the core visits its local cells. No cache state is shared
// across ranks or kept active during particle stepping.
enum class Mode { Off, Read, Write };
Mode mode=Mode::Off;
fs::path cacheFile;
std::string key;
std::vector<double> cellData;
size_t cursor=0;
int species=-1, backgroundCount=0;
size_t rowSize=0, cellCount=0;
// Set when SourceBalance supplied the rows of a rank that missed the cache.
// Finish then publishes them, as RecordCell would have done.
bool publish=false;

template<class T> void Append(std::string& identity,const T& value) {
    // Hash the exact native representation. Host and executable identity
    // in the key restrict reuse to the corresponding numerical environment.
    identity.append(reinterpret_cast<const char*>(&value),sizeof(value));
}

std::string FileDigest(const fs::path& file) {
    std::ifstream input(file,std::ios::binary);
    if (!input) return {};
    std::ostringstream bytes;
    bytes<<input.rdbuf();
    return !input.bad() && bytes ? Sha256Hex(bytes.str()) : std::string{};
}

std::string PayloadDigest(const double* data,size_t size) {
    if (!size) return Sha256Hex({});
    return Sha256Hex(std::string(reinterpret_cast<const char*>(data),size*sizeof(double)));
}

std::string InputFieldsDigest() {
    // The canonical input already pins the native files. Hash the grids in
    // use on this rank as well, so a replaced file cannot label different
    // numerical values with the same cache key.
    std::string identity;
    for (const cDataSetMGITM* grid : {&Te,&Tn,&Ti,&O2p,&E,&O,&CO2,&CO,&N2,&Un,&Vn,&Wn,&COp}) {
        if (!grid->DataBuffer) continue;
        for (auto dimension : {grid->nLongitudePoints,grid->nLatitudePoints,grid->nAltitudePoints})
            Append(identity,dimension);
        for (double axis : {grid->PlanetRadius,grid->minAltitude,grid->dAltitude,
                            grid->lonMin,grid->dLon,grid->latMin,grid->dLat})
            Append(identity,axis);
        Append(identity,grid->OutsideDomainInterpolationMode);
        const size_t size=grid->nAltitudePoints*grid->nLatitudePoints*grid->nLongitudePoints;
        identity+=PayloadDigest(grid->DataBuffer[0][0],size);
    }
    return Sha256Hex(identity);
}

std::string CacheKey(size_t& cellCount) {
    // The MPI launcher can supply only the executable basename. Prefer the
    // running executable on Linux, and verify the explicit path on other hosts.
    auto buildDigest=FileDigest("/proc/self/exe");
    if (buildDigest.empty()) buildDigest=FileDigest(Settings().executablePath);
    const auto meshDigest=FileDigest("mesh.msh");
    utsname host;
    if (buildDigest.empty() || meshDigest.empty() || uname(&host)!=0) return {};
    std::string identity="Mars initial cell sources v1\n"+Settings().inputDigest+buildDigest+meshDigest+
                         InputFieldsDigest();
    for (const char* value : {host.sysname,host.nodename,host.release,host.version,host.machine}) {
        identity+=value;
        identity+='\n';
    }
    Append(identity,std::fegetround());
    Append(identity,PIC::nTotalThreads);
    Append(identity,PIC::ThisThread);
    Append(identity,species);
    Append(identity,backgroundCount);

    // The core visits these blocks in list order and cells in k,j,i order.
    // Verify their ownership and order before accepting a positional payload.
    size_t blockCount=0;
    for (auto* node=PIC::Mesh::mesh->ParallelNodesDistributionList[PIC::ThisThread];
         node; node=node->nextNodeThisThread) {
        for (int axis=0;axis<DIM;++axis) {
            Append(identity,node->xmin[axis]);
            Append(identity,node->xmax[axis]);
        }
        ++blockCount;
    }
    cellCount=blockCount*_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;
    return Sha256Hex(identity);
}

bool ReadCache() {
    // The file has two fixed-length hex digests followed by the native
    // double payload. Validate the entire entry before restoring any cell.
    // A missing, truncated or damaged entry falls through to integration.
    std::error_code error;
    const size_t bytes=cellData.size()*sizeof(double);
    const size_t header=2*key.size();
    if (fs::file_size(cacheFile,error)!=header+bytes || error) return false;
    std::ifstream input(cacheFile,std::ios::binary);
    std::string storedKey(key.size(),'\0'),storedDigest(key.size(),'\0');
    input.read(storedKey.data(),storedKey.size());
    input.read(storedDigest.data(),storedDigest.size());
    if (bytes) input.read(reinterpret_cast<char*>(cellData.data()),bytes);
    return input && storedKey==key && input.peek()==EOF &&
           storedDigest==PayloadDigest(cellData.data(),cellData.size());
}

bool WriteCache() {
    // Concurrent attempts get separate temporary files. Only publish a
    // complete file, and leave any existing entry in place on write failure.
    std::string temporary=cacheFile.string()+".XXXXXX";
    const int descriptor=mkstemp(temporary.data());
    if (descriptor<0) return false;
    close(descriptor);
    std::ofstream output(temporary,std::ios::binary);
    output<<key<<PayloadDigest(cellData.data(),cellData.size());
    if (!cellData.empty())
        output.write(reinterpret_cast<const char*>(cellData.data()),cellData.size()*sizeof(double));
    output.close();
    std::error_code error;
    if (output) {
        fs::rename(temporary,cacheFile,error);
        if (!error) return true;
    }
    fs::remove(temporary,error);
    return false;
}

// The cache contains the integrated rate and source and neutral bounds for
// the selected species. The core applies its usual rate-buffer assignment
// from the restored callback result. Particle and RNG state stay separate.
double* CellField(PIC::Mesh::cDataCenterNode* cell,int offset) {
    return reinterpret_cast<double*>(cell->GetAssociatedDataBufferPointer()+offset);
}

double* NextRow() {
    // A mismatch here indicates the application's traversal changed after
    // the key was calculated. Stop before using or publishing incomplete
    // rows. An ordinary stale or damaged file is handled by ReadCache.
    if (cursor>=cellData.size())
        exit(__LINE__,__FILE__,"Mars source cache cell count disagrees with the initialization traversal");
    double* row=cellData.data()+cursor;
    cursor+=rowSize;
    return row;
}
}

void Prepare() {
    const auto& settings=Settings();
    // The row layout and the local cell count are needed by SourceBalance
    // as well, with or without a cache directory.
    cursor=0;
    publish=false;
    species=settings.oxygen ? _O_SPEC_ : _C_SPEC_;
    backgroundCount=PIC::MolecularCollisions::BackgroundAtmosphere::GetTotalNumberBackgroundSpecies();
    rowSize=3+2*backgroundCount;
    if (rowSize!=static_cast<size_t>(CellSourceRowSize()))
        exit(__LINE__,__FILE__,"Mars source cache row disagrees with the cell source row");
    size_t blockCount=0;
    for (auto* node=PIC::Mesh::mesh->ParallelNodesDistributionList[PIC::ThisThread];
         node; node=node->nextNodeThisThread) ++blockCount;
    cellCount=blockCount*_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;
    if (settings.sourceCacheDirectory.empty()) return;
    size_t keyedCellCount=0;
    key=CacheKey(keyedCellCount);
    // An empty key (no executable or mesh digest) leaves the count unset.
    if (!key.empty() && keyedCellCount!=cellCount)
        exit(__LINE__,__FILE__,"Mars source cache key covers a different cell count");
    std::error_code error;
    fs::create_directories(settings.sourceCacheDirectory,error);
    if (key.empty() || error) {
        std::cerr << "Mars source cache unavailable on rank " << PIC::ThisThread << std::endl;
        return;
    }
    cacheFile=fs::path(settings.sourceCacheDirectory)/(key+".bin");
    cellData.resize(cellCount*rowSize);
    // Keep one entry per build, input and local mesh layout. It is safe
    // for different ranks to hit or miss independently because the core
    // reduces their rates after initialization.
    mode=ReadCache() ? Mode::Read : Mode::Write;
    std::cout << "Mars source cache " << (mode==Mode::Read ? "hit" : "miss")
              << " on rank " << PIC::ThisThread << " (" << cellCount << " cells)" << std::endl;
}

int ActiveSpecies() { return species; }
size_t LocalCellCount() { return cellCount; }
bool Restoring() { return mode==Mode::Read; }

void Provide(std::vector<double>&& rows) {
    // Rows computed elsewhere for this rank's cells, in traversal order.
    // A rank that missed its cache entry publishes them at Finish; a rank
    // without a cache directory only restores them.
    if (rows.size()!=cellCount*rowSize)
        exit(__LINE__,__FILE__,"Mars balanced source rows disagree with the local cell count");
    publish=mode==Mode::Write;
    cellData=std::move(rows);
    cursor=0;
    mode=Mode::Read;
}

bool RestoreCell(PIC::Mesh::cDataCenterNode* cell,bool* injectionFlag,double* rate) {
    if (mode!=Mode::Read) return false;
    const double* row=NextRow();
    for (int i=0;i<PIC::nTotalSpecies;++i) {
        // The runtime configuration allows one active species. Mirror the
        // normal callback's false flag and zero rate for every inactive one.
        injectionFlag[i]=i==species;
        rate[i]=i==species ? row[0] : 0.0;
    }
    CellField(cell,maxLocalCellOxigenProductionRateOffset)[species]=row[1];
    CellField(cell,minLocalCellOxigenProductionRateOffset)[species]=row[2];
    std::copy_n(row+3,backgroundCount,CellField(cell,maxLocalBackdroundDensityOffset));
    std::copy_n(row+3+backgroundCount,backgroundCount,CellField(cell,minLocalBackdroundDensityOffset));
    return true;
}

void RecordCell(PIC::Mesh::cDataCenterNode* cell,const double* rate) {
    if (mode!=Mode::Write) return;
    double* row=NextRow();
    // Row layout is rate in s^-1, then the two local source bounds in
    // m^-3 s^-1, followed by neutral maxima and minima in registry order.
    // Neutral densities are in m^-3.
    row[0]=rate[species];
    row[1]=CellField(cell,maxLocalCellOxigenProductionRateOffset)[species];
    row[2]=CellField(cell,minLocalCellOxigenProductionRateOffset)[species];
    std::copy_n(CellField(cell,maxLocalBackdroundDensityOffset),backgroundCount,row+3);
    std::copy_n(CellField(cell,minLocalBackdroundDensityOffset),backgroundCount,row+3+backgroundCount);
}

void Finish() {
    if (mode==Mode::Off) return;
    if (cursor!=cellData.size())
        exit(__LINE__,__FILE__,"Mars source cache did not visit every initialized cell");
    if ((mode==Mode::Write || publish) && !WriteCache())
        std::cerr << "Could not write Mars source cache for rank " << PIC::ThisThread << std::endl;
    publish=false;
    // A cache is useful only during this initialization pass. Release its
    // payload so production stepping keeps the normal per-cell buffers.
    mode=Mode::Off;
    std::vector<double>().swap(cellData);
}
}
