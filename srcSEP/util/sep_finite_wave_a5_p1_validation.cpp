#include "sep_finite_wave_a5_p1_validation.h"
#include "../test/fwe30_engine.h"
#include "src/general/input/amps_input_digest.h"
#include "pic.h"

#include <algorithm>
#include <array>
#include <fstream>
#include <iterator>
#include <sstream>
#include <stdexcept>

namespace SEP { namespace Testing {
namespace {
void Require(bool condition, const char* reason) {
  if (!condition) throw std::runtime_error(reason);
}

std::string Read(const std::string& path) {
  std::ifstream input(path,std::ios::binary);
  Require(bool(input),"FWE30 cannot open declared input");
  std::string data((std::istreambuf_iterator<char>(input)),{});
  Require(!input.bad(),"FWE30 cannot read declared input");
  return data;
}

Result Run() {
  Result result;
  result.id="FWE30";
  result.hasSeed=true;
  result.seed=TestSeed(Fwe30::DefaultSeed,30);
  int rank=0,ranks=1;
  MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR,&rank);
  MPI_Comm_size(MPI_GLOBAL_COMMUNICATOR,&ranks);
  const auto context=GetExecutionContext();
  std::uint64_t seed=0;
  unsigned begin=0,end=0;
  std::string request,error;
  try {
    request=Read(context.inputPath);
    std::istringstream input(request);
    std::string version,manifest,binding,binary;
    unsigned requestedRanks=0;
    Require(bool(std::getline(input,version)) && version=="FWE30-shard-v1" &&
            bool(std::getline(input,manifest)) && bool(std::getline(input,binding)) &&
            bool(std::getline(input,binary)) &&
            bool(input>>seed>>requestedRanks>>begin>>end), "invalid FWE30 request");
    std::string extra;
    Require(!(input>>extra),"extra FWE30 request data");
    Require((ranks==1 || ranks==2) && requestedRanks==static_cast<unsigned>(ranks) &&
            (seed==result.seed || seed==Fwe30::BoundedSeed) && begin<=end &&
            end<=(seed==Fwe30::BoundedSeed?8:Fwe30::Replicas),"invalid FWE30 layout, seed or range");
    Require(AMPS::InputDigest::Sha256Hex(Read(manifest))==binding &&
            AMPS::InputDigest::Sha256Hex(Read("/proc/self/exe"))==binary,"FWE30 frozen input changed");
  } catch (const std::exception& e) {
    error=e.what();
  }
  // All ranks agree on the identical frozen handoff before any RNG is used.
  // Each rank owns entire interacting cells, so physical rates and random
  // keys never depend on MPI layout or communication timing.
  const std::string hash=AMPS::InputDigest::Sha256Hex(request);
  std::array<char,64> rootHash={{}};
  if (rank==0) std::copy(hash.begin(),hash.end(),rootHash.begin());
  MPI_Bcast(rootHash.data(),rootHash.size(),MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
  int valid=error.empty() && hash==std::string(rootHash.data(),rootHash.size()), all=0;
  MPI_Allreduce(&valid,&all,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  if (!all) {
    result.status=Status::Error;
    result.message=error.empty()?"FWE30 request verification failed on another rank":error;
    return result;
  }
  try {
    const unsigned first=begin+(end-begin)*rank/ranks;
    const unsigned last=begin+(end-begin)*(rank+1)/ranks;
    const std::string base=context.artifactDirectory+"/FWE30-shard";
    std::ostringstream data;
    Fwe30::WriteShard(data,seed,first,last);
    const std::string rows=data.str();
    std::ofstream csv(base+".csv"), receipt(base+".receipt");
    csv.exceptions(std::ios::failbit|std::ios::badbit);
    receipt.exceptions(std::ios::failbit|std::ios::badbit);
    csv<<rows;
    csv.close();
    // The receipt binds the rank and exact physical row bytes to the
    // host request. The campaign independently checks complete coverage.
    receipt<<rank<<' '<<first<<' '<<last<<' '
           <<AMPS::InputDigest::Sha256Hex(rows)<<' '<<hash<<'\n';
    receipt.close();
    result.status=Status::Skip;
    result.seed=seed;
    result.message="FWE30 shard complete. Ensemble score requires all global replicas.";
    result.artifacts={base+".csv",base+".receipt"};
  } catch (const std::exception& e) {
    result.status=Status::Error;
    result.message=e.what();
  }
  return result;
}
}

Descriptor FiniteWave30Descriptor() {
  Descriptor d;
  d.id="FWE30";
  d.group="FWE";
  d.name="P1 material chronology at scale";
  d.description="Write nominal P1 histories for the independent fixed-K ensemble comparison.";
  d.initialization=InitializationLevel::None;
  d.runtime=RuntimeClass::Extended;
  d.supportedBuildModes="native MPI qualification shards";
  d.seedCapability=SeedCapability::Context;
  d.repeatSupported=false;
  d.seedPolicy="TestSeed(20261130,30); a disjoint seed is reserved for bounded coverage";
  d.stateIsolation="one private A5 chronology per global replica";
  d.tags={"finite-wave-energy","controlled-verification","scheduled-qualification"};
  d.callback=Run;
  return d;
}
} }
