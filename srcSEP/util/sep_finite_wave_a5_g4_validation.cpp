#include "sep_finite_wave_a5_g4_validation.h"
#include "sep_finite_wave_a5_csv_digest.h"
#include "../test/sep_a5_g4_qualification.h"

#include <limits>
#include <algorithm>
#include <cerrno>
#include <sys/stat.h>
#include <stdexcept>

namespace SEP { namespace Testing {
namespace {
void MakeControlDirectory(const std::string& path) {
  if (::mkdir(path.c_str(),0777)==0) return;
  struct stat info;
  if (errno!=EEXIST || ::stat(path.c_str(),&info)!=0 || !S_ISDIR(info.st_mode))
    throw std::ios_base::failure("cannot create FWE27 control directory: "+path);
}

const char* G4SourceRoot() {
#ifdef SRCSEP_FWE_A5_SOURCE_DIR
  return SRCSEP_FWE_A5_SOURCE_DIR;
#else
  return "srcSEP";
#endif
}

Result RunExactChronology() {
  namespace A5 = Validation::FiniteWaveEnergy::A5;
  Result r;
  r.id = "FWE27";
  r.hasSeed = true;
  r.seed = TestSeed(20261129, 27);
  const std::string root = G4SourceRoot();
  try {
    const auto& directory = GetExecutionContext().artifactDirectory;
    if (directory.empty()) throw std::ios_base::failure("missing rank-local FWE27 artifact directory");
    const auto result = A5::RunG4Qualification(root, directory, r.seed, A5::G4Control::Nominal);
    const auto& s = result.statistics;
    r.artifacts = s.artifacts;
    // These modes deliberately violate the split chronology. Require a
    // rejected exact-law class in *each* of the four preparations. A
    // failing rate identity alone cannot satisfy the statistical control.
    const std::set<std::string> tables{"FWE27-G4-K2.csv","FWE27-G4-K4.csv","FWE27-G4-2-K2.csv",
                                       "FWE27-G4-2-K4.csv","FWE27-cut-audits.csv"};
    std::set<std::string> expected=tables;
    const std::string controlRoot=directory+"/controls";
    MakeControlDirectory(controlRoot);
    unsigned detected=0;
    for (const auto& item : std::vector<std::pair<std::string,A5::G4Control>>{
           {"K8",A5::G4Control::K8}, {"K10",A5::G4Control::K10}, {"K14",A5::G4Control::K14}}) {
      const auto target=controlRoot+"/"+item.first;
      MakeControlDirectory(target);
      const auto fault=A5::RunG4Qualification(root,target,r.seed,item.second);
      if (std::all_of(fault.statistics.failedClasses.begin(),fault.statistics.failedClasses.end(),
                      [](unsigned failures){return failures>0;}) &&
          (item.second!=A5::G4Control::K8 || !fault.ratesPass)) ++detected;
      r.artifacts.insert(r.artifacts.end(),fault.statistics.artifacts.begin(),fault.statistics.artifacts.end());
      for (const auto& table : tables) expected.insert("controls/"+item.first+"/"+table);
    }
    // K15 isolates the stale wave-speed orbit. Doubling the compression
    // exponent isolates the WKB magnetic-work factor. Both require their
    // specific detector and a passing paired nominal path in all four arms.
    for (const auto& item : std::vector<std::pair<std::string,A5::G4Control>>{
           {"K15",A5::G4Control::K15}, {"double-compression",A5::G4Control::DoubleCompression}}) {
      const auto target=controlRoot+"/"+item.first;
      MakeControlDirectory(target);
      if (A5::G4CutProbe(root,target,item.second,r.seed)) ++detected;
      const std::string name="FWE27-cut-control.csv";
      r.artifacts.push_back(target+"/"+name);
      expected.insert("controls/"+item.first+"/"+name);
    }
    r.configuration={"G4/G4-2; plasma seconds and absolute magnetic joules",
                     "scientific_csv_sha256="+ScientificCsvDigest(r.artifacts,expected,directory)};
    r.metrics = {{"replicas", double(result.paths), 262144, "==", "paths"},
                 {"fault_controls_detected", double(detected), 5, "==", "controls"},
                 {"joint_class_checks", double(s.passedClasses), 82, "==", "checks"},
                 {"truncated_moment_checks", double(s.passedMoments), 8, "==", "checks"},
                 {"maximum_class_deviation", s.maxClassZ, 6, "<=", "standard errors"},
                 {"maximum_moment_deviation", s.maxMomentZ, 6, "<=", "standard errors"},
                 {"maximum_relative_cut_rate_error", result.maximumRateRelative,
                  128*std::numeric_limits<double>::epsilon(), "<=", "relative"},
                 {"maximum_compression_bound_fraction", result.maximumCompressionBoundFraction, 1, "<=", "1"}};
    const bool passed = result.Passed() && detected==5;
    r.status = passed ? Status::Pass : Status::Fail;
    r.message = passed ? "Both G4 preparations meet the nominal criteria and all five controls are detected."
                                : "An exact-law statistic, cut identity or required fault detector failed; see the scientific CSVs.";
  } catch (const std::ios_base::failure& e) {
    r.status = Status::Error;
    r.message = e.what();
  } catch (const std::exception& e) {
    r.status = Status::Fail;
    r.message = e.what();
  }
  return r;
}

Result RunBoundedChronology() {
  namespace A5 = Validation::FiniteWaveEnergy::A5;
  Result result;
  result.id = "A5G4N01";
  result.hasSeed = true;
  result.seed = TestSeed(20261129, 27);
  try {
    const auto& directory = GetExecutionContext().artifactDirectory;
    if (directory.empty()) throw std::ios_base::failure("missing rank-local A5G4N01 artifact directory");
    // Only replica zero is taken from each reviewed single-/two-particle
    // preparation at K=2 and K=4. The controls keep the clock keys fixed
    // while changing either the rerated hazard (1/s) or the magnetic
    // compression integral (joules). The ensemble is a separate verdict.
    const std::vector<std::pair<std::string,A5::G4Control>> controls{
        {"K15", A5::G4Control::K15}, {"double-compression", A5::G4Control::DoubleCompression}};
    std::set<std::string> expected;
    int detected = 0;
    for (const auto& control : controls) {
      const auto path = directory + "/" + control.first;
      MakeControlDirectory(path);
      if (A5::G4CutProbe(G4SourceRoot(), path, control.second, result.seed)) ++detected;
      const auto table = control.first + "/FWE27-cut-control.csv";
      result.artifacts.push_back(directory + "/" + table);
      expected.insert(table);
    }
    result.configuration.push_back("scientific_csv_sha256=" +
        ScientificCsvDigest(result.artifacts, expected, directory));
    result.metrics = {{"fault_controls_detected", double(detected), 2, "==", "controls"}};
    result.status = detected == 2 ? Status::Pass : Status::Fail;
    result.message = "Paired rate and compression controls on four deterministic G4 preparations.";
  } catch (const std::ios_base::failure& error) {
    result.status = Status::Error;
    result.message = error.what();
  } catch (const std::exception& error) {
    result.status = Status::Fail;
    result.message = error.what();
  }
  return result;
}
}

Descriptor FiniteWave27Descriptor() {
  Descriptor d;
  d.id = "FWE27";
  d.name = "Exact law of the coupled chronology";
  d.group = "FWE";
  d.description = "Compare shared-wave event classes and truncated magnetic work with independent tree laws and verify re-rating and compression at each cut.";
  d.initialization = InitializationLevel::None;
  d.runtime = RuntimeClass::Extended;
  d.supportedBuildModes = "standalone C++11 and linked AMPS MPI callbacks";
  d.seedCapability = SeedCapability::Context;
  d.repeatSupported = true;
  d.seedPolicy = "TestSeed(20261129,27) with deterministic replica and particle keys";
  d.stateIsolation = "rank-local private G4/G4-2 state and independent probability tables";
  d.tags = {"finite-wave-energy", "controlled-verification", "chronology", "stochastic"};
  d.callback = RunExactChronology;
  return d;
}

Descriptor A5G4NightlyDescriptor() {
  Descriptor d;
  d.id = "A5G4N01";
  d.name = "Bounded G4 chronology controls";
  d.group = "FWE";
  d.description = "Check rate and compression controls on keyed deterministic G4 paths.";
  d.initialization = InitializationLevel::None;
  d.runtime = RuntimeClass::Routine;
  d.supportedBuildModes = "linked AMPS MPI callbacks";
  d.seedCapability = SeedCapability::Context;
  d.seedPolicy = "TestSeed(20261129,27), replica zero in each G4 preparation";
  d.stateIsolation = "rank-local private G4/G4-2 state and validated reference files";
  d.tags = {"finite-wave-energy", "controlled-verification", "chronology", "nightly"};
  d.callback = RunBoundedChronology;
  return d;
}
} }
