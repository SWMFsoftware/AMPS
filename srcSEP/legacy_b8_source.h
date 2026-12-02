#ifndef SRCSEP_LEGACY_B8_SOURCE_H
#define SRCSEP_LEGACY_B8_SOURCE_H

#include "transport_common.h"
#include "util/sep_b8_legacy_rates.h"

namespace SEP { namespace Turbulence { namespace PICAdapter {

// This capability is accessible only to a fresh, controlled native
// diagnostic. The production selector and B6 historical mode never set it.
// The verifier binds a known linear-pitch quadrature to native particle IDs,
// weights and velocities before a host step begins.
struct B8CertifiedOrbit {
  std::uint64_t identity = 0;
  double parallelMPerS = 0.0;
  double normalMPerS = 0.0;
  double representedCount = 0.0;
  int stationaryCell = -1;  // -1 permits a crossing in the exposure-only test
};

struct B8SourceDiagnostic {
  LegacyRates::Background plasma;
  int branch = 1;     // propagation relative to B
  int lineToField = 1;
  bool exposureOnly = false;
  std::vector<B8CertifiedOrbit> certifiedOrbits;

  // The native fixture can explicitly schedule an externally maintained
  // history using previously qualified queue rates, after removing the
  // cohort. An ordinary empty-source step never consumes these rates.
  std::vector<LegacyRates::RateResult> frozenRates;

  std::vector<LegacyRates::PanelMoments> moments;
  std::vector<LegacyRates::RateResult> rates;
  std::vector<Transport::PICAdapter::CouplingRecord> localRecords;
  double appliedMagneticJ = 0.0;
};

Transport::Status SetB8SourceDiagnostic(B8SourceDiagnostic* fixture);
bool B8SourceDiagnosticActive();
Transport::Status AdvanceB8Source(
    double dtS, const std::vector<Transport::PICAdapter::CouplingRecord>& records);

} } }
#endif
