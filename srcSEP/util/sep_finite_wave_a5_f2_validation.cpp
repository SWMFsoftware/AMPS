// FWE26 splits independent physical realizations, never the particles of a
// single cell. The MPI rank therefore cannot enter a particle key or hazard.
#include "sep_finite_wave_a5_f2_validation.h"
#include "../test/fwe26_engine.h"
#include "src/general/input/amps_input_digest.h"
#include "pic.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unistd.h>

namespace SEP { namespace Testing { namespace {
using Fields=std::map<std::string,std::string>;
const std::uint64_t BoundedSeed=UINT64_C(0x4632365052464c54);
const std::string NoReference(64,'0');

std::string Bytes(const std::string& path) {
  std::ifstream file(path,std::ios::binary);
  if(!file)throw std::runtime_error("cannot open FWE26 input "+path);
  std::string bytes((std::istreambuf_iterator<char>(file)),{});
  if(file.bad())throw std::runtime_error("cannot read FWE26 input "+path);
  return bytes;
}
std::string Hash(const std::string& path){return AMPS::InputDigest::Sha256Hex(Bytes(path));}
void Require(bool ok,const std::string& why){if(!ok)throw std::runtime_error(why);}
void CheckHash(const std::string& path,const std::string& expected){
  Require(expected.size()==64 && Hash(path)==expected,"FWE26 SHA-256 mismatch: "+path);
}
// The Python launcher validates the complete frozen JSON schema, dependencies,
// FWE24 predecessor and selected job, then emits a versioned native handoff.
// Strict unsigned parsing preserves every seed bit and excludes wrapped ranges.
std::uint64_t Unsigned(const std::string& s) {
  Require(!s.empty()&&s.find_first_not_of("0123456789")==std::string::npos,"invalid FWE26 unsigned integer "+s);
  return std::stoull(s);
}
Fields Decode(const std::string& bytes,std::string& protocol) {
  std::istringstream in(bytes);
  std::string line;
  Require(bool(std::getline(in,protocol)),"empty FWE26 request");
  Fields result;
  while(std::getline(in,line)){
    const auto tab=line.find('\t');
    Require(tab!=std::string::npos && tab>0 && tab+1<line.size() && line.find('\t',tab+1)==std::string::npos,
            "invalid FWE26 request field");
    Require(result.emplace(line.substr(0,tab),line.substr(tab+1)).second,"duplicate FWE26 request field");
  }
  return result;
}
void CheckKeys(const Fields& fields,const std::set<std::string>& required){
  std::set<std::string> keys;for(const auto& pair:fields)keys.insert(pair.first);
  Require(keys==required,"missing or unexpected FWE26 request fields");
}
void FreshFile(const std::string& path){
  Require(access(path.c_str(),F_OK)!=0,"refusing to overwrite an existing FWE26 record: "+path);
}
void Save(const std::string& path,const std::string& bytes) {
  FreshFile(path);
  const std::string temporary=path+".partial";
  FreshFile(temporary);
  std::ofstream file;
  file.exceptions(std::ios::failbit|std::ios::badbit);
  file.open(temporary,std::ios::binary);
  file<<bytes;
  file.close();
  Require(std::rename(temporary.c_str(),path.c_str())==0,"cannot publish FWE26 file: "+path);
}

void RunShard(Result& result,const Fields& request,const std::string& requestHash,
              const std::string& directory,int rank,int ranks) {
  const auto n=Unsigned(request.at("population"));
  const auto begin=Unsigned(request.at("begin")),end=Unsigned(request.at("end"));
  const bool bounded=request.at("mode")=="bounded";
  const auto seed=Unsigned(request.at("seed"));
  const unsigned allowed=n==64?14043:3928;
  Require((n==64||n==256)&&end>=begin&&end<=allowed,"FWE26 range exceeds the prescribed population");
  Require(!bounded || (end<=(n==64?8u:2u) && seed==BoundedSeed),"FWE26 bounded mode requires the disjoint diagnostic stream and range");
  Require(bounded || (request.at("mode")=="qualification"&&seed==result.seed),"FWE26 qualification seed or mode mismatch");
  // A rank owns [begin + floor(M*r/P), begin + floor(M*(r+1)/P)).
  // Small shards can leave a rank with zero paths. Its header-only CSV
  // documents that rank's honest participation in the same frozen partition.
  const unsigned first=static_cast<unsigned>(begin+(end-begin)*rank/ranks);
  const unsigned last=static_cast<unsigned>(begin+(end-begin)*(rank+1)/ranks);
  const std::string path=directory+"/FWE26-shard.csv";
  const std::string receipt=directory+"/FWE26-shard-receipt.tsv";
  FreshFile(path);FreshFile(receipt);
  std::ostringstream rows;
  WriteFwe26Shard(rows,static_cast<unsigned>(n),seed,first,last);
  const std::string data=rows.str();
  Save(path,data);
  // The merger checks the identity of the job, rank, contiguous global IDs and
  // exact physical bytes. Do not compute or expose partial means, variance or
  // statistical verdicts while any scheduled realization is outstanding.
  std::ostringstream metadata;
  metadata<<"FWE26-native-shard-receipt-v1\n"<<"request_sha256\t"<<requestHash
          <<"\nmanifest_sha256\t"<<request.at("manifest_sha256")<<"\nreference_sha256\t"<<request.at("reference_sha256")
          <<"\nexecutable_sha256\t"<<request.at("executable_sha256")<<"\nattempt\t"<<request.at("attempt")
          <<"\nmode\t"<<request.at("mode")<<"\nseed\t"<<seed<<"\npopulation\t"<<n
          <<"\nrank\t"<<rank<<"\nranks\t"<<ranks<<"\nbegin\t"<<first<<"\nend\t"<<last
          <<"\ncsv_sha256\t"<<AMPS::InputDigest::Sha256Hex(data)<<"\n";
  Save(receipt,metadata.str());
  result.artifacts={path,receipt};result.seed=seed;
  result.configuration.push_back("FWE26_shard=complete");
  result.metrics.push_back({"completed_rank_replicas",double(last-first),double(last-first),"==","replicas"});
  result.status=Status::Skip;
  result.message=bounded?"Bounded shard completed; retained for partition replay only.":"Qualification shard completed; scientific verdict requires the complete ordered ensemble.";
}

// Read the full-coverage scorer's serialized operands. Verify the original
// signed JSON independently by digest, then apply the 16 declared physics
// tests again. The six-SE envelope combines *independent* engine and
// simulator sampling errors; a realized underpowered envelope is ERROR.
void PublishScore(Result& r,const Fields& f,const std::string& directory) {
  Require(f.at("mode")=="qualification"&&Unsigned(f.at("seed"))==r.seed,"FWE26 score seed/mode mismatch");
  CheckHash(f.at("score"),f.at("score_sha256"));CheckHash(f.at("decoded"),f.at("decoded_sha256"));
  std::istringstream input(Bytes(f.at("decoded")));
  std::string protocol,manifest,reference,binary,layout,status,data;
  std::uint64_t seed=0;
  Require(bool(input>>protocol>>manifest>>reference>>binary>>layout>>seed>>status>>data)&&protocol=="FWE26-decoded-v1",
          "invalid FWE26 full score schema");
  Require(manifest==f.at("manifest_sha256")&&reference==f.at("reference_sha256")&&binary==f.at("executable_sha256")
          &&layout=="native-"+f.at("ranks")&&seed==r.seed&&data.size()==64,"FWE26 full score provenance mismatch");
  Require(status=="PASS"||status=="FAIL"||status=="ERROR","invalid full score status");
  std::set<std::string> seen;
  unsigned n;
  bool underpowered=false,disagree=false;
  while(input>>n) {
    std::string time,observable;
    double measured,oracle,se1,se2,halfWidth,mde;
    Require(bool(input>>time>>observable>>measured>>oracle>>se1>>se2>>halfWidth>>mde),
            "incomplete FWE26 score row");
    Require((n==64||n==256)&&(time=="T"||time=="2T")
            &&(observable=="plus"||observable=="minus"||observable=="dvar"||observable=="N_var_plus"),
            "unexpected FWE26 score coordinate");
    const std::string name=std::to_string(n)+":"+time+":"+observable;
    Require(seen.insert(name).second,"duplicated FWE26 coordinate");
    Require(std::isfinite(measured)&&std::isfinite(oracle)&&std::isfinite(se1)&&std::isfinite(se2)
            &&std::isfinite(halfWidth)&&std::isfinite(mde)&&se1>=0&&se2>=0&&halfWidth>0&&mde>0,
            "invalid FWE26 statistical operands");
    const double computed=6*std::hypot(se1,se2);
    Require(std::fabs(halfWidth-computed)<=8*std::numeric_limits<double>::epsilon()*computed,
            "FWE26 combined standard errors disagree with their operands");
    const bool precise=halfWidth<=mde/(1+2.326/6);
    const double delta=std::fabs(measured-oracle);
    const std::string units=(observable=="dvar"||observable=="N_var_plus")?"J^2":"1";
    r.metrics.push_back({name+":absolute_difference",delta,halfWidth,"<=",units});
    r.metrics.push_back({name+":six_SE",halfWidth,mde/(1+2.326/6),"<=",units});
    if(!precise)underpowered=true;
    if(delta>halfWidth)disagree=true;
  }
  Require(input.eof()&&seen.size()==16,"incomplete FWE26 full score");
  // The complete scorer may additionally report a depletion (a broken
  // planning assumption), even if the 16 numerical rows happen to agree.
  if(status=="ERROR"||underpowered)r.status=Status::Error;
  else if(disagree)r.status=Status::Fail;
  else r.status=Status::Pass;
  Require((r.status==Status::Pass&&status=="PASS")||(r.status==Status::Fail&&status=="FAIL")
          ||(r.status==Status::Error&&status=="ERROR"),"FWE26 reconstructed and frozen score verdicts differ");
  const std::string target=directory+"/FWE26-score.json";
  Save(target,Bytes(f.at("score")));r.artifacts.push_back(target);
  r.configuration.push_back("FWE26_data_sha256="+data);
  r.configuration.push_back("FWE26_score_sha256="+f.at("score_sha256"));
  r.message="Full finite-process comparison and achieved precision for both populations at T and 2T.";
}

Result Run() {
  Result r;r.id="FWE26";r.hasSeed=true;r.seed=TestSeed(20261129,26);
  int rank=0,ranks=1;
  MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR,&rank);MPI_Comm_size(MPI_GLOBAL_COMMUNICATOR,&ranks);
  const auto context=GetExecutionContext();
  std::string protocol,digest,error;Fields f;
  try {
    Require(!context.inputPath.empty(),"FWE26 requires the frozen qualification request via --test-input");
    Require(!context.artifactDirectory.empty(),"FWE26 requires a rank-local output directory");
    const auto bytes=Bytes(context.inputPath);
    digest=AMPS::InputDigest::Sha256Hex(bytes);f=Decode(bytes,protocol);
    auto keys=std::set<std::string>{"mode","seed","ranks","attempt","manifest","manifest_sha256","reference","reference_sha256","executable_sha256"};
    if(protocol=="FWE26-shard-v1")keys.insert({"population","begin","end"});
    else if(protocol=="FWE26-score-v1")keys.insert({"score","score_sha256","decoded","decoded_sha256"});
    else throw std::runtime_error("unknown FWE26 native protocol");
    CheckKeys(f,keys);
    Require((ranks==1||ranks==2)&&Unsigned(f.at("ranks"))==static_cast<unsigned>(ranks),"FWE26 MPI layout differs from its manifest");
    CheckHash("/proc/self/exe",f.at("executable_sha256"));
    CheckHash(f.at("manifest"),f.at("manifest_sha256"));
    if(f.at("mode")=="bounded" && f.at("reference")=="-")
      Require(f.at("reference_sha256")==NoReference,"invalid bounded FWE26 reference identity");
    else CheckHash(f.at("reference"),f.at("reference_sha256"));
  }catch(const std::exception& e){error=e.what();}
  // No rank may begin generating samples if another failed to verify its
  // inputs. Check that the actual on-disk handoffs agree, including ranges.
  std::array<char,64> expected={};
  if(rank==0 && digest.size()==expected.size())std::copy(digest.begin(),digest.end(),expected.begin());
  MPI_Bcast(expected.data(),64,MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
  if(error.empty() && digest!=std::string(expected.data(),expected.size()))error="FWE26 request differs between ranks";
  int local=error.empty()?1:0,all=0;MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  if(!all){r.status=Status::Error;r.message=error.empty()?"another rank could not verify FWE26 inputs":error;return r;}
  try {
    r.configuration={"FWE26_mode="+f.at("mode"),"FWE26_manifest_sha256="+f.at("manifest_sha256")};
    if(protocol=="FWE26-shard-v1")RunShard(r,f,digest,context.artifactDirectory,rank,ranks);
    else PublishScore(r,f,context.artifactDirectory);
  } catch(const std::exception& e){r.status=Status::Error;r.message=e.what();}
  return r;
}
}
Descriptor FiniteWave26Descriptor() {
  Descriptor d;d.id="FWE26";d.group="FWE";d.name="Two-branch finite-process agreement with the F2 reference";
  d.description="Score the shared-cell wave means, energy diffusion and finite-population wave variance after complete ordered qualification coverage.";
  d.initialization=InitializationLevel::None;d.runtime=RuntimeClass::Extended;
  d.supportedBuildModes="standalone and native MPI qualification shards with a shared fixed-order statistical score";
  d.seedCapability=SeedCapability::Context;d.repeatSupported=false;
  d.seedPolicy="TestSeed(20261129,26) at the reviewed ensemble sizes; disjoint bounded partition stream";
  d.stateIsolation="one private F2 A4 cell per global replica";
  d.tags={"finite-wave-energy","controlled-verification","finite-process","scheduled-qualification"};
  d.callback=Run;return d;
}
} }
