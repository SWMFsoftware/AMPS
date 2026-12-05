#include "sep_finite_wave_a5_reference_validation.h"
#include "sep_finite_wave_a5_reference_checks.h"
#include "sep_finite_wave_a5_csv_digest.h"

#include <stdexcept>

namespace SEP { namespace Testing {
namespace {

Result RunContinuumReference() {
  Result result;
  result.id = "FWE24";
  const auto& directory = GetExecutionContext().artifactDirectory;
#ifdef SRCSEP_FWE_A5_SOURCE_DIR
  const std::string root = SRCSEP_FWE_A5_SOURCE_DIR;
#else
  const std::string root = "srcSEP";
#endif
  try {
    if (directory.empty()) throw std::ios_base::failure("missing rank-local FWE24 output directory");
    // In R1 a fixed wave energy conducts probability along one pitch orbit
    // with absorbing endpoints. F2 solves the chart population and the wave
    // work together: a face flux transfers probability between adjacent
    // cells and debits magnetic energy by half the represented particle
    // energy gain. Every MPI rank runs the same independent reference code.
    // The standalone target links that code without any production kernels.
    result.artifacts = Validation::FiniteWaveEnergy::A5Reference::RunFWE24Checks(root, directory);

    // Directory names differ by rank, replicate and build. Hash only the
    // scientific outputs in canonical filename order. The comparison can
    // detect a changed cell, sign, tolerance or mesh on a non-owning rank.
    std::set<std::string> expected{"FWE24-invariants.csv"};
    for (unsigned faces : {8u,16u,32u,64u,128u,256u,512u})
      expected.insert("FWE24-R1-" + std::to_string(faces) + ".csv");
    for (unsigned side : {81u,161u,321u})
      expected.insert("FWE24-F2-" + std::to_string(side) + ".csv");
    result.configuration = {"plasma-frame seconds; SI particle and magnetic energies",
                            "scientific_csv_sha256=" + ScientificCsvDigest(result.artifacts, expected)};
    result.metrics = {{"scientific_receipts", double(result.artifacts.size()), double(expected.size()), "==", "files"}};
    result.status = Status::Pass;
    result.message = "The R1 and F2 continuum references meet the frozen orbit, flux, measure and wall criteria.";
  } catch (const std::ios_base::failure& error) {
    result.status = Status::Error;
    result.message = error.what();
  } catch (const std::runtime_error& error) {
    result.status = Status::Fail;
    result.message = error.what();
  }
  return result;
}
}

Descriptor FiniteWave24Descriptor() {
  Descriptor descriptor;
  descriptor.id = "FWE24";
  descriptor.name = "Independent conservative continuum reference";
  descriptor.group = "FWE";
  descriptor.description = "Verify the stopped proton orbit and two-branch finite-volume chart against independent continuum, rate and invariant references.";
  descriptor.initialization = InitializationLevel::None;
  descriptor.runtime = RuntimeClass::Routine;
  descriptor.supportedBuildModes = "standalone C++11 and linked AMPS MPI callbacks";
  descriptor.seedCapability = SeedCapability::Deterministic;
  descriptor.repeatSupported = true;
  descriptor.seedPolicy = "fixed deterministic face probes and quadrature";
  descriptor.stateIsolation = "rank-local independent continuum reference and per-mesh CSV receipts";
  descriptor.tags = {"finite-wave-energy", "controlled-verification", "continuum"};
  descriptor.callback = RunContinuumReference;
  return descriptor;
}
}}
