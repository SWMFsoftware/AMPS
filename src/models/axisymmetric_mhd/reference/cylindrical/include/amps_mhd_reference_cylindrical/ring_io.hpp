// amps_mhd_reference_cylindrical/ring_io.hpp
//
// Result file of the cylindrical magnetic-ring-1 reference (schema
// "amhd-ring-reference-1"), its strict reader, and the comparison of two
// result files (refinement, temporal and domain differences per norm).
//
// File layout (plain text, ASCII):
//   # key=value                 metadata, one per line; the first is the schema
//   iR<TAB>iz<TAB>R_lo_m...     exact column header (14 columns)
//   <rows>                      one row per bin, iR outer, iz inner
// Doubles are printed with %.17g, which round-trips IEEE binary64 exactly.
// The writer refuses to replace an existing file unless told to, writes
// FILE.partial and renames it on success.

#ifndef AMPS_MHD_REFERENCE_CYLINDRICAL_RING_IO_HPP
#define AMPS_MHD_REFERENCE_CYLINDRICAL_RING_IO_HPP

#include <array>
#include <string>
#include <vector>

#include "amps_mhd_reference_cylindrical/ring_problem.hpp"

namespace AMPS::MHD::Reference::Cylindrical {

inline constexpr const char* kRingSchema = "amhd-ring-reference-1";
inline constexpr const char* kRingConvergenceSchema = "amhd-ring-reference-convergence-1";

struct MetadataEntry {
  std::string key;
  std::string value;
};

/// Column names of the bin table, in order.
std::vector<std::string> RingFileColumns();

/// Metadata key of the perturbation norm of quantity q, e.g. "norm_dp_Pa_m3".
std::string RingNormKey(int q);

/// Full metadata of a run: every physical and numerical parameter, the method
/// description, flank transports, norms and self-check results, followed by
/// `build_identity` (source digest, compiler, command line).
std::vector<MetadataEntry> DescribeRingRun(
    const RingConfig& config, const RingResult& result,
    const std::vector<MetadataEntry>& build_identity);

/// Write a result file.  Throws ReferenceError(kIo) if the file exists and
/// `overwrite` is false, or on any write error (the partial file is removed).
void WriteRingFile(const std::string& path,
                   const std::vector<MetadataEntry>& metadata,
                   const RingResult& result, bool overwrite);

/// Parsed result file.
struct RingFile {
  std::string path;
  std::vector<MetadataEntry> metadata;
  std::vector<RingBin> bins;

  bool Has(const std::string& key) const;
  /// Throws ReferenceError(kIo) if the key is missing / not numeric.
  const std::string& Get(const std::string& key) const;
  double GetDouble(const std::string& key) const;
  long long GetInt(const std::string& key) const;
};

/// Strict reader: checks the schema line, the exact header, 14 tab-separated
/// fields per row, full numeric parsing, the row count bins_r * bins_z and the
/// (iR, iz) ordering.  Throws ReferenceError(kIo).
RingFile ReadRingFile(const std::string& path);

/// How two runs of the same physical problem differ.
enum class RingPairKind {
  kSameSetup,    ///< same mesh, steps and domain
  kRefinement,   ///< different cells_per_r0, same domain
  kTemporal,     ///< same mesh and domain, different number of steps
  kDomain,       ///< same mesh spacing and time step, different domain
  kMixed         ///< more than one of the above
};
const char* ToString(RingPairKind kind);

/// Differences of file `a` relative to the reference file `b`.
struct RingPairComparison {
  RingPairKind kind = RingPairKind::kMixed;
  /// N_q = sum over bins of |q_b|.
  std::array<double, kRingQuantities> norm{};
  /// sum over bins of |q_a - q_b|.
  std::array<double, kRingQuantities> abs_difference{};
  /// abs_difference / norm.
  std::array<double, kRingQuantities> rel_difference{};
  /// Flank energies [J] of both files and |a - b| / |b|; index 0 inner, 1 outer.
  std::array<double, 2> flank_energy_a{}, flank_energy_b{}, flank_energy_rel{};
  double max_rel_difference = 0.0;  ///< over the bin quantities
};

/// Compare two result files.  Throws ReferenceError(kInvalidInput) unless both
/// describe the same physical problem, window, bins and flanks.
RingPairComparison CompareRingFiles(const RingFile& a, const RingFile& b);

}  // namespace AMPS::MHD::Reference::Cylindrical

#endif  // AMPS_MHD_REFERENCE_CYLINDRICAL_RING_IO_HPP
