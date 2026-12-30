// amps_mhd/meridian_output.hpp
//
// Run output of the meridian solver that is carried in sealed bundles of the
// portable archive layer (archive/, proposal draft 3.1 Appendix C): the
// RESTART PAYLOAD of Appendix C5.  Part 2, stage A (DECISIONS.md items 20-22).
//
// STATUS: stage A, EXPERIMENTAL.
//
// What this header is, and what it is not
// ---------------------------------------
// It is glue between three existing pieces, none of which it changes:
//   * the in-memory restart record MeridianRestart and its byte format
//     (amps_mhd/meridian_restart.hpp); the bytes are opaque here,
//   * the transactional writer of sealed bundles (archive: BundleWriter),
//   * the read-only reader of sealed bundles (archive: Bundle).
// It does NOT write a series `amhd-series-1`.  That schema requires, in every
// cut, the records `region`, `valid` and `flags`, which the stage A solver
// does not produce; no value is invented for them, so no series is written
// (see MANUAL, stage A, "not implemented").
//
// The restart payload `amhd-restart-1`
// ------------------------------------
// One sealed bundle (archive/README.md, "Sealed bundle") per restart record:
//
//   <directory>/
//     config.txt    kind config  the resolved deck of the run, byte for byte
//                                (ParsedConfig::canonical_text())
//     record.bin    kind array   u8, shape (N), unit 1: the N bytes returned
//                                by EncodeRestart(record), unchanged.  Their
//                                layout, version and content (the identity of
//                                the run and its complete accepted
//                                generation) are defined only in
//                                amps_mhd/meridian_restart.hpp; they end with
//                                their own SHA-256.
//     index.tsv     inventory of the two records (written by the bundle writer)
//     restart.txt   root metadata, closed key set (below)
//     SEALED        identity of the bundle: SHA-256 of restart.txt
//
// Keys of restart.txt (closed set; an unknown or a missing key is refused):
//   schema             amhd-restart-1
//   index_digest       SHA-256 of index.tsv (bundle rule)
//   config_digest      SHA-256 of config.txt: the configuration identity
//   executable_sha256  SHA-256 of the executable that wrote the record: the
//                      source identity available at run time
//   record_digest      RestartDigestHex(record.bin): the generation identity
//   geometry_digest    GeometryDigestHex of the recorded face coordinates
//   field_digest       FieldDigestHex of the recorded accepted state
//   time_s             clock of the accepted state [s]
//                      (MeridianSolution::time_s), the binary64 value printed
//                      with 17 significant digits (round trip exact)
//   generation         generation of the accepted state (accepted steps)
//   output_cursor      number of outputs of the run reached when the record
//                      was taken.  A record taken AT an output has the clock
//                      of output number `output_cursor` (0: the start time).
//   outputs_total      number of outputs of the complete run
//   next_knot_s        the next time [s] on which the integrator must land
//                      (the time of output number output_cursor + 1), or the
//                      token `none` when output_cursor equals outputs_total
//   resumable          `true` or `false`: whether a run may be continued from
//                      the record.  `true` for a record taken at an output
//                      (and for the initial state).  `false` for the record
//                      amhd-run keeps of a run whose evolution was refused:
//                      the last accepted state with the reason of the
//                      rejected candidate, kept as evidence.  Its clock lies
//                      at or after output `output_cursor`; it can coincide
//                      with that output (a refusal on the first step after
//                      it), so the clock alone does not tell the two kinds
//                      apart.  A resume from `false` is always refused.
//   partition          the partition identity of C5: how the run that led to
//                      the record was cut.  `serial-one-process`: not at all.
//                      `decomposed-whole-mesh`: the solver had several pieces
//                      (amps_mhd/meridian_layout.hpp), in the run that wrote
//                      the record or in one that it continues (DECISIONS.md
//                      items 65, 79 and 80).  The writer is told which; amhd-run
//                      keeps account.  In both the record is the whole domain in
//                      the same layout, so a run with any layout can be
//                      continued from either; the token says that the last
//                      digits of the ledger accumulators may be those of a
//                      sum over pieces.  Any other token is refused
//                      (unsupported).
//
// The problems of stage A are pure functions of time and hold no persistent
// state or boundary phase beyond the clock.
//
// What "bit for bit" covers
// -------------------------
// A run resumed from a resumable record repeats the uninterrupted run bit for
// bit when it executes the same instructions on the same numbers.  The checks
// of CheckRestartPayload establish the same executable file, deck, mesh and
// schedule.  They do NOT cover the shared libraries the executable loads at
// run time: amhd-run links the C mathematical library and the C++ runtime
// dynamically.  A resume on a host (or after a system update) whose shared
// mathematical library returns other last bits for the same arguments passes
// every check here and need not be bitwise identical.  The tests compare
// runs made on one host in one session.
//
// Units and conventions: SI; times in seconds since the start of the run
// (start time 0); array order as in amps_mhd/meridian_mesh.hpp (angular index
// fastest).
//
// Failure behaviour
// -----------------
// Every function returns Result<T> or Status and never throws except through
// std::bad_alloc.  Error classes:
//   invalid_input        an argument that cannot be written (inconsistent
//                        cursor, malformed digest, target that exists)
//   io_failure           the operating system refused an operation
//   corrupt              stored bytes are damaged or the payload contradicts
//                        itself (hash, digest, key set, record set)
//   generation_conflict  a well-formed payload that is not the requested one
//                        (identity differs from the expected digest) or does
//                        not belong to the resuming run (other deck, mesh or
//                        output schedule)
//   unsupported          another schema token, another partition, or a
//                        resume from a record marked not resumable
// Errors of the archive writer and reader keep their own class and detail.
// Nothing is repaired, defaulted or guessed.  No global mutable state.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

// ---------------------------------------------------------------------------
// Names fixed by the payload format
// ---------------------------------------------------------------------------
inline constexpr const char* kRestartPayloadSchema = "amhd-restart-1";
inline constexpr const char* kRestartPayloadRootName = "restart.txt";
inline constexpr const char* kRestartPayloadConfigPath = "config.txt";
inline constexpr const char* kRestartPayloadRecordPath = "record.bin";
// Value of `next_knot_s` when the run is complete (no further knot exists).
inline constexpr const char* kRestartPayloadNoKnot = "none";
// The two values of `partition` (C5, "partition identities"): a solver in one
// piece, and a solver in several.
inline constexpr const char* kRestartPayloadPartition = "serial-one-process";
inline constexpr const char* kRestartPayloadDecomposed = "decomposed-whole-mesh";
// The two values of `resumable`.
inline constexpr const char* kRestartPayloadResumable = "true";
inline constexpr const char* kRestartPayloadNotResumable = "false";

// ---------------------------------------------------------------------------
// Digests (C5: "geometry and field digests")
// ---------------------------------------------------------------------------
// Both are lowercase hexadecimal SHA-256 values of an explicit byte string.
// Integers are unsigned 64-bit little-endian; numbers are IEEE-754 binary64,
// little-endian, bit for bit (so -0 and +0 differ, and nothing is rounded).
//
// Geometry digest: the bytes
//   "amhd-geometry-digest-1\n"
//   u64 geometry kind (1 spherical, 0 Cartesian slab)
//   u64 count of radial faces,  then every radial face coordinate [m]
//   u64 count of angular faces, then every angular face coordinate [rad]
std::string GeometryDigestHex(bool spherical, const std::vector<double>& r_face_m,
                              const std::vector<double>& theta_face_rad);
// Field digest of an accepted state: the bytes
//   "amhd-field-digest-1\n"
//   u64 generation, f64 clock [s]
//   then, each as u64 count followed by its values, the arrays
//   mass [kg], pr, ptheta [kg m/s], lz [kg m^2/s], etot [J],
//   tag_mass[0] .. tag_mass[kMeridianMaxTags - 1] [kg] (unused tags have
//   count 0), flux_r, flux_theta, flux_phi [Wb].
std::string FieldDigestHex(const MeridianSolution& solution);

// ---------------------------------------------------------------------------
// Position of a record in the output schedule of its run
// ---------------------------------------------------------------------------
struct RestartCursor {
  std::uint64_t output_cursor = 0;  // outputs reached so far, 0 .. outputs_total
  std::uint64_t outputs_total = 0;  // outputs of the complete run, >= 1
  // The next knot exists exactly when output_cursor < outputs_total.
  bool has_next_knot = false;
  double next_knot_s = 0.0;         // [s]; later than the record's clock; used only if has_next_knot
  // Whether a run may be continued from the record (root key `resumable`).
  // true: taken at an output of the schedule, or the initial state.  false:
  // the last accepted state of a run whose evolution was refused.
  bool resumable = true;
};

// ---------------------------------------------------------------------------
// Writing
// ---------------------------------------------------------------------------
// Writes `record` as a sealed bundle `directory` through the production
// bundle writer and returns the bundle identity (to be recorded out of band:
// the reader below requires it).  `directory` must not exist and its parent
// must; nothing is ever replaced.  The bundle appears under its name only
// when it is complete (temporary sibling directory, then a rename without
// replacement); a failure leaves nothing behind.
//   resolved_config    canonical resolved deck of the run (strict key=value
//                      lines, LF terminated)
//   executable_sha256  64 lowercase hex characters
//   cursor             see RestartCursor; refused if inconsistent with
//                      itself or with the record's clock
//   partition          one of the two values above
// On several processes MeridianSolver::Snapshot gives the record to the root
// alone, and the root alone calls this.  The empty record of the other
// processes is refused (Code::invalid_input).
Result<std::string> WriteRestartPayload(const std::string& directory, const MeridianRestart& record,
                                        const std::string& resolved_config,
                                        const std::string& executable_sha256, const RestartCursor& cursor,
                                        const std::string& partition = kRestartPayloadPartition);

// ---------------------------------------------------------------------------
// Reading
// ---------------------------------------------------------------------------
struct RestartPayload {
  std::string identity;           // SHA-256 of restart.txt
  std::string config_digest;      // of `resolved_config`
  std::string executable_sha256;  // of the writer
  std::string record_digest;      // RestartDigestHex of the record bytes
  std::string geometry_digest;
  std::string field_digest;
  RestartCursor cursor;
  std::string partition;          // of the writer: one of the two values above
  std::string resolved_config;    // config.txt, byte for byte
  MeridianRestart record;         // decoded record.bin
};

// Opens `directory` with the read-only reader against the out-of-band
// identity `expected_identity`, hash-checks both records, decodes the restart
// record and verifies that the payload agrees with itself: closed key and
// record sets; config_digest against config.txt; record_digest, generation,
// clock, geometry digest and field digest against the decoded record; the
// cursor rules; `resumable` one of its two values.  A `partition` other than
// the two values above is Code::unsupported.  The file system is not modified.
Result<RestartPayload> ReadRestartPayload(const std::string& directory, const std::string& expected_identity);

// ---------------------------------------------------------------------------
// Does a payload belong to the run that wants to resume from it?
// ---------------------------------------------------------------------------
// What the resuming run is: its executable and what it derived from ITS deck.
struct RestartExpectation {
  std::string executable_sha256;          // of the resuming executable
  std::string resolved_config;            // canonical resolved deck
  bool spherical = true;                  // geometry kind of its mesh
  std::vector<double> r_face_m;           // faces of its mesh [m]
  std::vector<double> theta_face_rad;     // [rad]
  double start_s = 0.0;                   // start time of the run [s]
  std::vector<double> output_times_s;     // its output schedule [s], ascending
};
// Code::unsupported when the record is marked not resumable (checked first:
// it does not depend on the resuming run).
// Code::generation_conflict unless
//   * the record was written by the same executable file (C5: "Reject altered
//     source history"; a bitwise continuation cannot be promised by other
//     code).  The shared libraries that file loads are not compared: see
//     "What bit for bit covers" above;
//   * the resolved deck equals the payload's config.txt byte for byte (the
//     detail names the first key, in ascending order, that differs);
//   * the geometry digest of the expected faces equals the payload's;
//   * the output schedule has `outputs_total` entries, the record's clock is
//     exactly the time of output `output_cursor` (the start time for cursor
//     0), and the next knot is exactly the time of the following output.
// Code::corrupt for a cursor that breaks its own rules (RestartCursor).
// It does not look at the solver: MeridianSolver::Restore compares the
// record's own identity block afterwards.
Status CheckRestartPayload(const RestartPayload& payload, const RestartExpectation& expected);

}  // namespace AMPS::MHD
