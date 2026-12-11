//==========================================================================
// Cost-balanced initial cell sources (runtime key source_balance).
//==========================================================================
// AMPS integrates the volume source of each cell on the rank that owns the
// cell (PIC::VolumeParticleInjection::InitTotalInjectionRate). The partition
// balances cell counts, but the cost of one cell ranges over about four
// orders of magnitude: cells cut by steps of the atmosphere grid or by the
// shadow edge reach Gauss order 32-64. The other ranks then wait for the
// slowest one.
//
// Run() spreads that work before the core's pass:
//  1. every rank lists its cells in the core's traversal order (local block
//     list, then k, j, i), each as its centre (cell->GetX) and size in m;
//  2. the lists are cut into chunks of cellsPerChunk cells; chunk g of the
//     global chunk sequence (rank 0's chunks, then rank 1's, ...) goes to
//     rank g mod P, and one MPI_Alltoallv delivers the tasks;
//  3. every rank integrates its tasks with IntegrateCellSource and a second
//     MPI_Alltoallv returns the rows to the owners;
//  4. SourceCache::Provide hands each owner its rows. The core's pass then
//     restores them through the source-cache path, as on a cache hit.
//
// Identity of the results: a row is a pure function of the species, the
// cell centre and size (shipped as the owner's own doubles) and the loaded
// data, so it does not depend on the rank that computes it, provided that
// every rank uses the same executable and the same libm results. Ranks
// therefore compare a numerics fingerprint first; if any differs (mixed
// nodes), every rank integrates its own cells as before. The assignment is
// deterministic for a given rank count.
//
// Failure behaviour: count mismatches or message sizes beyond the MPI int
// range stop the run with a message before any row is used.
#include "Mars.h"
#include "input/amps_input_digest.h"

#include <climits>
#include <cmath>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

namespace newMars::SourceBalance {
namespace {
// Cells per work unit. Expensive cells cluster in space, so the units are
// small and dealt out in turn. 32 cells keep the bookkeeping negligible
// (about 60,000 units for the 1.85 million cells of the Hot C mesh).
constexpr size_t cellsPerChunk=32;
// A task is the cell centre (3) and the cell size (3), both in m.
constexpr int taskSize=6;
// True after Run() distributed the cells in this run (for ReportTime).
bool balanced=false;

std::string NumericsFingerprint() {
    // The libm functions used by the sources, evaluated at fixed arguments
    // read through volatile so that the compiler cannot fold them, plus the
    // processor model and feature flags of the first CPU.
    std::string identity;
    const double arguments[]={0.1,0.7,1.3,2.9,-0.45,0.999,123.456,4.2e-3};
    for (double argument : arguments) {
        volatile double a=argument;
        const double fraction=std::fmod(a,1.0);
        const double values[]={std::exp(a),std::log(std::fabs(a)),std::sqrt(std::fabs(a)),std::sin(a),
                               std::cos(a),std::asin(fraction),std::acos(fraction),std::atan2(a,0.3),
                               std::pow(std::fabs(a),0.55),std::pow(std::fabs(a),2.0)};
        identity.append(reinterpret_cast<const char*>(values),sizeof(values));
    }
    std::ifstream cpu("/proc/cpuinfo");
    std::string line;
    while (std::getline(cpu,line) && !line.empty())
        if (line.rfind("model name",0)==0 || line.rfind("flags",0)==0) identity+=line+"\n";
    return AMPS::InputDigest::Sha256Hex(identity);
}

bool SameNumericsOnAllRanks() {
    const std::string own=NumericsFingerprint();
    const int length=static_cast<int>(own.size());
    std::vector<char> all(static_cast<size_t>(length)*PIC::nTotalThreads);
    MPI_Allgather(own.data(),length,MPI_CHAR,all.data(),length,MPI_CHAR,MPI_GLOBAL_COMMUNICATOR);
    for (int rank=0;rank<PIC::nTotalThreads;++rank)
        if (std::memcmp(all.data()+static_cast<size_t>(rank)*length,own.data(),length)!=0) return false;
    return true;
}

int CheckedCount(size_t value) {
    if (value>static_cast<size_t>(INT_MAX))
        exit(__LINE__,__FILE__,"Mars source balance message exceeds the MPI count range");
    return static_cast<int>(value);
}
}

void Run() {
    const int size=PIC::nTotalThreads, rank=PIC::ThisThread;
    if (!Settings().sourceBalance || size<2) return;
    const int species=SourceCache::ActiveSpecies();
    if (species<0 || !Active(species)) return;

    // Skip the work only when every rank restores its rows from the cache.
    int restoring=SourceCache::Restoring() ? 1 : 0, allRestoring=0;
    MPI_Allreduce(&restoring,&allRestoring,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    if (allRestoring) return;

    // The check is collective and every rank reaches the same verdict.
    if (!SameNumericsOnAllRanks()) {
        if (rank==0) std::cout << "Mars source balance: ranks differ in numerics; each rank integrates its own cells" << std::endl;
        return;
    }

    // 1. Local tasks in the traversal order of InitTotalInjectionRate.
    const size_t cells=SourceCache::LocalCellCount();
    std::vector<double> tasks;
    tasks.reserve(cells*taskSize);
    for (auto* node=PIC::Mesh::mesh->ParallelNodesDistributionList[rank];node;node=node->nextNodeThisThread) {
        // Same expressions as SpeciesProductionRateCaluclation.
        const double dx[3]={(node->xmax[0]-node->xmin[0])/_BLOCK_CELLS_X_,
                            (node->xmax[1]-node->xmin[1])/_BLOCK_CELLS_Y_,
                            (node->xmax[2]-node->xmin[2])/_BLOCK_CELLS_Z_};
        for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
            double x[3];
            node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k))->GetX(x);
            tasks.insert(tasks.end(),{x[0],x[1],x[2],dx[0],dx[1],dx[2]});
        }
    }
    if (tasks.size()!=cells*taskSize)
        exit(__LINE__,__FILE__,"Mars source balance: cell list disagrees with the source cache count");

    // 2. Cyclic assignment of the global chunk sequence.
    const size_t chunks=(cells+cellsPerChunk-1)/cellsPerChunk;
    long long ownChunks=static_cast<long long>(chunks), firstChunk=0;
    MPI_Exscan(&ownChunks,&firstChunk,1,MPI_LONG_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (rank==0) firstChunk=0; // MPI_Exscan leaves rank 0's result undefined.
    const auto worker=[&](size_t chunk) { return static_cast<int>((firstChunk+static_cast<long long>(chunk))%size); };
    const auto chunkCells=[&](size_t chunk) { return std::min(cellsPerChunk,cells-chunk*cellsPerChunk); };

    std::vector<size_t> sendCells(size,0);
    for (size_t chunk=0;chunk<chunks;++chunk) sendCells[worker(chunk)]+=chunkCells(chunk);
    std::vector<size_t> sendOffset(size,0);
    for (int w=1;w<size;++w) sendOffset[w]=sendOffset[w-1]+sendCells[w-1];

    std::vector<double> sendTasks(tasks.size());
    {
        std::vector<size_t> fill=sendOffset;
        for (size_t chunk=0;chunk<chunks;++chunk) {
            const size_t n=chunkCells(chunk);
            std::memcpy(sendTasks.data()+fill[worker(chunk)]*taskSize,tasks.data()+chunk*cellsPerChunk*taskSize,
                        n*taskSize*sizeof(double));
            fill[worker(chunk)]+=n;
        }
    }

    std::vector<int> sendCount(size),recvCount(size);
    for (int w=0;w<size;++w) sendCount[w]=CheckedCount(sendCells[w]);
    MPI_Alltoall(sendCount.data(),1,MPI_INT,recvCount.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);

    std::vector<int> sendTaskCount(size),sendTaskDispl(size),recvTaskCount(size),recvTaskDispl(size);
    size_t received=0;
    for (int w=0;w<size;++w) {
        sendTaskCount[w]=CheckedCount(sendCells[w]*taskSize);
        sendTaskDispl[w]=CheckedCount(sendOffset[w]*taskSize);
        recvTaskCount[w]=CheckedCount(static_cast<size_t>(recvCount[w])*taskSize);
        recvTaskDispl[w]=CheckedCount(received*taskSize);
        received+=recvCount[w];
    }
    std::vector<double> work(received*taskSize);
    MPI_Alltoallv(sendTasks.data(),sendTaskCount.data(),sendTaskDispl.data(),MPI_DOUBLE,
                  work.data(),recvTaskCount.data(),recvTaskDispl.data(),MPI_DOUBLE,MPI_GLOBAL_COMMUNICATOR);
    std::vector<double>().swap(sendTasks);

    // 3. Integrate the received cells.
    const size_t rowSize=CellSourceRowSize();
    std::vector<double> results(received*rowSize);
    const double start=MPI_Wtime();
    for (size_t cell=0;cell<received;++cell)
        IntegrateCellSource(species,work.data()+cell*taskSize,work.data()+cell*taskSize+3,results.data()+cell*rowSize);
    const double busy=MPI_Wtime()-start;

    std::vector<int> sendRowCount(size),sendRowDispl(size),recvRowCount(size),recvRowDispl(size);
    for (int w=0;w<size;++w) {
        sendRowCount[w]=CheckedCount(static_cast<size_t>(recvCount[w])*rowSize);
        sendRowDispl[w]=CheckedCount(static_cast<size_t>(recvTaskDispl[w]/taskSize)*rowSize);
        recvRowCount[w]=CheckedCount(sendCells[w]*rowSize);
        recvRowDispl[w]=CheckedCount(sendOffset[w]*rowSize);
    }
    std::vector<double> returned(cells*rowSize);
    MPI_Alltoallv(results.data(),sendRowCount.data(),sendRowDispl.data(),MPI_DOUBLE,
                  returned.data(),recvRowCount.data(),recvRowDispl.data(),MPI_DOUBLE,MPI_GLOBAL_COMMUNICATOR);

    // 4. Back to traversal order: the rows from worker w arrive in the order
    // of this rank's chunks assigned to w.
    std::vector<double> rows(cells*rowSize);
    {
        std::vector<size_t> take=sendOffset;
        for (size_t chunk=0;chunk<chunks;++chunk) {
            const size_t n=chunkCells(chunk);
            std::memcpy(rows.data()+chunk*cellsPerChunk*rowSize,returned.data()+take[worker(chunk)]*rowSize,
                        n*rowSize*sizeof(double));
            take[worker(chunk)]+=n;
        }
    }
    SourceCache::Provide(std::move(rows));
    balanced=true;

    double busyMin=0.0,busyMax=0.0,busySum=0.0;
    MPI_Reduce(&busy,&busyMin,1,MPI_DOUBLE,MPI_MIN,0,MPI_GLOBAL_COMMUNICATOR);
    MPI_Reduce(&busy,&busyMax,1,MPI_DOUBLE,MPI_MAX,0,MPI_GLOBAL_COMMUNICATOR);
    MPI_Reduce(&busy,&busySum,1,MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
    if (rank==0)
        std::cout << "Mars source balance: cyclic chunks of " << cellsPerChunk << " cells on " << size
                  << " ranks; busy time per rank min/mean/max " << busyMin << "/" << busySum/size
                  << "/" << busyMax << " s" << std::endl;
}

void ReportTime(double seconds) {
    // Wall time of this rank from the source-cache preparation to the end of
    // the core's initialization, summarized by rank 0.
    double low=0.0,high=0.0;
    MPI_Reduce(&seconds,&low,1,MPI_DOUBLE,MPI_MIN,0,MPI_GLOBAL_COMMUNICATOR);
    MPI_Reduce(&seconds,&high,1,MPI_DOUBLE,MPI_MAX,0,MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0)
        std::cout << "Mars source initialization: " << low << " to " << high << " s per rank ("
                  << (balanced ? "cells balanced across ranks" : "cells integrated by their owners") << ")" << std::endl;
}
}
