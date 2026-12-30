// src/meridian_output.cpp -- the restart payload `amhd-restart-1` (format,
// units and failure behaviour: amps_mhd/meridian_output.hpp).
//
// The bundle is written by the production writer of the archive layer and
// read by its read-only reader; the restart bytes are produced and decoded by
// amps_mhd/meridian_restart.hpp.  Nothing of those three is reimplemented
// here: this file only decides what goes into the bundle and checks that what
// comes out agrees with itself and with the run that wants to use it.
#include "amps_mhd/meridian_output.hpp"

#include <cmath>
#include <cstring>
#include <limits>
#include <map>

#include "amps_mhd/meridian_restart.hpp"
#include "amps_mhd/reader.hpp"
#include "amps_mhd/schema.hpp"
#include "amps_mhd/sha256.hpp"
#include "amps_mhd/writer.hpp"

namespace AMPS::MHD {
namespace {

// The digests below hash the eight bytes of each number.  A host with another
// floating-point format would produce other bytes for the same value.
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559,
              "the payload digests assume IEEE-754 binary64");

// Domain-separation lines of the two digests (the first bytes hashed), so
// that a geometry digest can never equal a field digest of the same bytes.
constexpr char kGeometryDigestDomain[] = "amhd-geometry-digest-1\n";
constexpr char kFieldDigestDomain[] = "amhd-field-digest-1\n";

// Unit string of a pure number in an inventory row (archive/README.md).
constexpr char kUnitPureNumber[] = "1";

// The closed key set of restart.txt, in ascending bytewise order.
const std::vector<std::string>& RootKeys() {
  static const std::vector<std::string> keys = {
      "config_digest",   "executable_sha256", "field_digest",  "generation",    "geometry_digest",
      "index_digest",    "next_knot_s",       "output_cursor", "outputs_total", "partition",
      "record_digest",   "resumable",         "schema",        "time_s"};
  return keys;
}

// SHA-256 of an explicit little-endian byte string (see the header).
class ByteHasher {
 public:
  void Text(const char* text) { hash_.Update(text, std::strlen(text)); }
  void U64(std::uint64_t value) {
    unsigned char bytes[8];
    for (int k = 0; k < 8; ++k) bytes[k] = static_cast<unsigned char>(value >> (8 * k));
    hash_.Update(bytes, sizeof bytes);
  }
  void F64(double value) {
    std::uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof bits);
    U64(bits);
  }
  // Count, then the values.
  void Array(const std::vector<double>& values) {
    U64(values.size());
    for (double v : values) F64(v);
  }
  std::string Hex() { return DigestHex(hash_.Finish()); }

 private:
  Sha256 hash_;
};

bool SameBits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

// `%.17g` of a finite number (the canonical text of the archive codec).
std::string Number(double value) {
  const Result<std::string> text = Archive::FormatF64(value);
  return text.ok() ? text.value() : std::string("(not finite)");
}

// The cursor rules of RestartCursor against the clock of its record.
// `code` is the class of a violation: invalid_input when writing (the
// caller's argument is unusable), corrupt when reading (the stored payload
// contradicts itself).
Status CheckCursor(const RestartCursor& cursor, double clock_s, Code code, const char* operation) {
  const auto bad = [&](const std::string& detail) { return MakeError(code, operation, detail); };
  if (cursor.outputs_total < 1) return bad("outputs_total must be at least 1");
  if (cursor.output_cursor > cursor.outputs_total) return bad("output_cursor exceeds outputs_total");
  if (cursor.has_next_knot != (cursor.output_cursor < cursor.outputs_total))
    return bad("a next knot exists exactly when output_cursor is below outputs_total");
  if (!std::isfinite(clock_s)) return bad("the clock of the record is not finite");
  if (cursor.has_next_knot && (!std::isfinite(cursor.next_knot_s) || !(cursor.next_knot_s > clock_s)))
    return bad("the next knot must be finite and later than the clock of the record");
  return Status::Ok();
}

// Keys and values of a canonical resolved deck (`key=value` lines).  A line
// without '=' is kept whole as a key, so that it still shows up as a
// difference.
std::map<std::string, std::string> DeckEntries(const std::string& text) {
  std::map<std::string, std::string> entries;
  std::size_t begin = 0;
  while (begin < text.size()) {
    std::size_t end = text.find('\n', begin);
    if (end == std::string::npos) end = text.size();
    const std::string line = text.substr(begin, end - begin);
    const std::size_t eq = line.find('=');
    if (!line.empty()) {
      if (eq == std::string::npos) entries[line] = std::string();
      else entries[line.substr(0, eq)] = line.substr(eq + 1);
    }
    begin = end + 1;
  }
  return entries;
}

// The first difference between two resolved decks, in ascending key order.
std::string FirstDeckDifference(const std::string& recorded, const std::string& current) {
  const std::map<std::string, std::string> a = DeckEntries(recorded), b = DeckEntries(current);
  const std::string absent = "(absent)";
  for (const auto& entry : a) {
    const auto other = b.find(entry.first);
    if (other == b.end())
      return "key '" + entry.first + "' is '" + entry.second + "' in the restart and " + absent + " in this deck";
    if (other->second != entry.second)
      return "key '" + entry.first + "' is '" + entry.second + "' in the restart and '" + other->second +
             "' in this deck";
  }
  for (const auto& entry : b)
    if (a.count(entry.first) == 0)
      return "key '" + entry.first + "' is " + absent + " in the restart and '" + entry.second + "' in this deck";
  return "the two texts differ in form only (same keys and values)";
}

}  // namespace

// ---------------------------------------------------------------------------
// Digests
// ---------------------------------------------------------------------------
std::string GeometryDigestHex(bool spherical, const std::vector<double>& r_face_m,
                              const std::vector<double>& theta_face_rad) {
  ByteHasher h;
  h.Text(kGeometryDigestDomain);
  h.U64(spherical ? 1 : 0);
  h.Array(r_face_m);
  h.Array(theta_face_rad);
  return h.Hex();
}

std::string FieldDigestHex(const MeridianSolution& u) {
  ByteHasher h;
  h.Text(kFieldDigestDomain);
  h.U64(u.generation);
  h.F64(u.time_s);
  h.Array(u.mass);
  h.Array(u.pr);
  h.Array(u.ptheta);
  h.Array(u.lz);
  h.Array(u.etot);
  for (int q = 0; q < kMeridianMaxTags; ++q) h.Array(u.tag_mass[q]);
  h.Array(u.fluxes.flux_r);
  h.Array(u.fluxes.flux_theta);
  h.Array(u.fluxes.flux_phi);
  return h.Hex();
}

// ---------------------------------------------------------------------------
// Writing
// ---------------------------------------------------------------------------
Result<std::string> WriteRestartPayload(const std::string& directory, const MeridianRestart& record,
                                        const std::string& resolved_config,
                                        const std::string& executable_sha256, const RestartCursor& cursor,
                                        const std::string& partition) {
  const char* op = "WriteRestartPayload";
  // Everything is validated before the first file is created.
  if (record.r_face_m.empty() || record.solution.mass.empty())
    return MakeError(Code::invalid_input, op, "the record is empty: on several processes the root process alone has it");
  if (partition != kRestartPayloadPartition && partition != kRestartPayloadDecomposed)
    return MakeError(Code::invalid_input, op, "unknown partition '" + partition + "'");
  const Status rules = CheckCursor(cursor, record.solution.time_s, Code::invalid_input, op);
  if (!rules.ok()) return rules.error();
  if (!Archive::IsDigestHex(executable_sha256))
    return MakeError(Code::invalid_input, op, "executable_sha256 is not 64 lowercase hex characters");
  if (record.solution.generation != record.counters.steps)
    return MakeError(Code::invalid_input, op, "the record is not an accepted generation (generation differs from the step count)");

  const std::vector<std::uint8_t> bytes = EncodeRestart(record);

  // Root metadata without `schema` and `index_digest`, which the bundle
  // writer adds itself.
  Archive::Metadata root;
  Status s = root.SetDigest("config_digest", Sha256Hex(resolved_config));
  if (s.ok()) s = root.SetDigest("executable_sha256", executable_sha256);
  if (s.ok()) s = root.SetDigest("record_digest", RestartDigestHex(bytes));
  if (s.ok()) s = root.SetDigest("geometry_digest", GeometryDigestHex(record.spherical, record.r_face_m, record.theta_face_rad));
  if (s.ok()) s = root.SetDigest("field_digest", FieldDigestHex(record.solution));
  if (s.ok()) s = root.SetF64("time_s", record.solution.time_s);
  if (s.ok()) s = root.SetU64("generation", record.solution.generation);
  if (s.ok()) s = root.SetU64("output_cursor", cursor.output_cursor);
  if (s.ok()) s = root.SetU64("outputs_total", cursor.outputs_total);
  if (s.ok()) {
    if (cursor.has_next_knot) s = root.SetF64("next_knot_s", cursor.next_knot_s);
    else s = root.Set("next_knot_s", kRestartPayloadNoKnot);
  }
  if (s.ok()) s = root.SetIdentifier("resumable", cursor.resumable ? kRestartPayloadResumable : kRestartPayloadNotResumable);
  if (s.ok()) s = root.SetIdentifier("partition", partition);
  if (!s.ok()) return MakeError(Code::invalid_input, op, "root metadata: " + s.error().detail);

  Result<Archive::BundleWriter> writer =
      Archive::BundleWriter::Create(directory, kRestartPayloadSchema, kRestartPayloadRootName);
  if (!writer.ok()) return writer.error();
  // On an early return below the writer's destructor abandons the
  // transaction, which removes its temporary directory.
  s = writer.value().AddText(kRestartPayloadConfigPath, Archive::Kind::config, resolved_config);
  if (!s.ok()) return s.error();
  s = writer.value().AddArray(
      kRestartPayloadRecordPath,
      Archive::ArrayRef::U8(kRestartPayloadRecordPath, {static_cast<std::uint64_t>(bytes.size())}, kUnitPureNumber, bytes));
  if (!s.ok()) return s.error();
  return writer.value().Publish(root);
}

// ---------------------------------------------------------------------------
// Reading
// ---------------------------------------------------------------------------
Result<RestartPayload> ReadRestartPayload(const std::string& directory, const std::string& expected_identity) {
  const char* op = "ReadRestartPayload";
  const auto corrupt = [&](const std::string& detail) {
    return MakeError(Code::corrupt, op, "restart payload '" + directory + "': " + detail);
  };

  // Seal, identity, schema, inventory and tree are verified by the reader.
  Result<Archive::Bundle> opened =
      Archive::Bundle::Open(directory, kRestartPayloadRootName, expected_identity, kRestartPayloadSchema);
  if (!opened.ok()) return opened.error();
  const Archive::Bundle& bundle = opened.value();

  // Closed key set and closed record set.
  const Archive::Metadata& root = bundle.root();
  const Status keys = root.RequireExactKeys(RootKeys());
  if (!keys.ok()) return corrupt("root metadata: " + keys.error().detail);
  const Archive::IndexRow* config_row = bundle.Find(kRestartPayloadConfigPath);
  const Archive::IndexRow* record_row = bundle.Find(kRestartPayloadRecordPath);
  if (bundle.index().size() != 2 || config_row == nullptr || record_row == nullptr)
    return corrupt("the bundle must hold exactly the records config.txt and record.bin");
  if (config_row->kind != Archive::Kind::config) return corrupt("config.txt is not a config record");
  if (record_row->kind != Archive::Kind::array || record_row->dtype != Archive::DType::u8 ||
      record_row->shape.size() != 1 || record_row->unit != kUnitPureNumber)
    return corrupt("record.bin is not a one-dimensional u8 array of unit 1");

  RestartPayload out;
  out.identity = bundle.identity();
  // Scalars of the root.  A value of the wrong form is a damaged payload.
  const auto digest = [&](const char* key, std::string* value) -> Status {
    const Result<std::string> got = root.GetDigest(key);
    if (!got.ok()) return corrupt("root metadata: " + got.error().detail);
    *value = got.value();
    return Status::Ok();
  };
  const auto count = [&](const char* key, std::uint64_t* value) -> Status {
    const Result<std::uint64_t> got = root.GetU64(key);
    if (!got.ok()) return corrupt("root metadata: " + got.error().detail);
    *value = got.value();
    return Status::Ok();
  };
  std::uint64_t generation = 0;
  Status s = digest("config_digest", &out.config_digest);
  if (s.ok()) s = digest("executable_sha256", &out.executable_sha256);
  if (s.ok()) s = digest("record_digest", &out.record_digest);
  if (s.ok()) s = digest("geometry_digest", &out.geometry_digest);
  if (s.ok()) s = digest("field_digest", &out.field_digest);
  if (s.ok()) s = count("generation", &generation);
  if (s.ok()) s = count("output_cursor", &out.cursor.output_cursor);
  if (s.ok()) s = count("outputs_total", &out.cursor.outputs_total);
  if (!s.ok()) return s.error();
  const Result<double> time_s = root.GetF64("time_s");
  if (!time_s.ok()) return corrupt("root metadata: " + time_s.error().detail);
  const Result<std::string> knot = root.GetText("next_knot_s");
  if (!knot.ok()) return corrupt("root metadata: " + knot.error().detail);
  if (knot.value() == kRestartPayloadNoKnot) {
    out.cursor.has_next_knot = false;
  } else {
    const Result<double> value = Archive::ParseF64(knot.value());
    if (!value.ok()) return corrupt("root metadata: key 'next_knot_s' is neither a canonical number nor 'none'");
    out.cursor.has_next_knot = true;
    out.cursor.next_knot_s = value.value();
  }
  const Result<std::string> resumable = root.GetIdentifier("resumable");
  if (!resumable.ok()) return corrupt("root metadata: " + resumable.error().detail);
  if (resumable.value() != kRestartPayloadResumable && resumable.value() != kRestartPayloadNotResumable)
    return corrupt("root metadata: key 'resumable' is neither 'true' nor 'false'");
  out.cursor.resumable = resumable.value() == kRestartPayloadResumable;
  // The record of another kind of run is well formed but cannot be read here.
  const Result<std::string> partition = root.GetIdentifier("partition");
  if (!partition.ok()) return corrupt("root metadata: " + partition.error().detail);
  if (partition.value() != kRestartPayloadPartition && partition.value() != kRestartPayloadDecomposed)
    return MakeError(Code::unsupported, op,
                     "restart payload '" + directory + "': partition '" + partition.value() +
                         "' is not supported; only records of the whole mesh, written by a serial run of one process (" +
                         kRestartPayloadPartition + ") or by a run in several pieces (" + kRestartPayloadDecomposed + "), are read");
  out.partition = partition.value();

  // The two records: each is hash-checked by the reader before it is returned.
  Result<Archive::TextPtr> config = bundle.ReadText(kRestartPayloadConfigPath);
  if (!config.ok()) return config.error();
  out.resolved_config = *config.value();
  Result<Archive::ArrayPtr> array = bundle.ReadArray(kRestartPayloadRecordPath);
  if (!array.ok()) return array.error();
  const std::vector<std::uint8_t>* bytes = array.value()->u8();
  if (bytes == nullptr) return corrupt("record.bin was not decoded as u8");
  // The restart bytes carry their own digest; DecodeRestart checks it first.
  Result<MeridianRestart> record = DecodeRestart(*bytes);
  if (!record.ok()) return corrupt("record.bin: " + record.error().detail);
  out.record = std::move(record).value();

  // The payload must agree with itself.
  if (Sha256Hex(out.resolved_config) != out.config_digest) return corrupt("config_digest does not match config.txt");
  if (RestartDigestHex(*bytes) != out.record_digest) return corrupt("record_digest does not match record.bin");
  if (generation != out.record.solution.generation) return corrupt("generation differs from the record");
  if (!SameBits(time_s.value(), out.record.solution.time_s)) return corrupt("time_s differs from the clock of the record");
  if (GeometryDigestHex(out.record.spherical, out.record.r_face_m, out.record.theta_face_rad) != out.geometry_digest)
    return corrupt("geometry_digest does not match the recorded face coordinates");
  if (FieldDigestHex(out.record.solution) != out.field_digest)
    return corrupt("field_digest does not match the recorded accepted state");
  const Status rules = CheckCursor(out.cursor, out.record.solution.time_s, Code::corrupt, op);
  if (!rules.ok()) return corrupt(rules.error().detail);
  return out;
}

// ---------------------------------------------------------------------------
// Belonging to the resuming run
// ---------------------------------------------------------------------------
Status CheckRestartPayload(const RestartPayload& payload, const RestartExpectation& expected) {
  const auto differs = [](const std::string& detail) {
    return MakeError(Code::generation_conflict, "CheckRestartPayload",
                     "the restart does not belong to this run: " + detail);
  };
  // A record that its writer marked as evidence only.  This comes first: it
  // is a property of the record, whatever run asks for it, and the schedule
  // test below cannot stand in for it (a refusal on the first step after an
  // output leaves a record whose clock IS that output time).
  if (!payload.cursor.resumable)
    return MakeError(Code::unsupported, "CheckRestartPayload",
                     "the restart is marked not resumable: it is the last accepted state of a run whose evolution "
                     "was refused, kept as evidence; no run is continued from it");
  // C5: "Reject altered source history and changed physical parameters."
  // The executable hash is the source identity a run has; every key of the
  // deck is part of the run, so the whole resolved deck is compared, not a
  // chosen subset.
  if (payload.executable_sha256 != expected.executable_sha256)
    return differs("it was written by another executable (SHA-256 " + payload.executable_sha256 + ", this one " +
                   expected.executable_sha256 + ")");
  if (payload.resolved_config != expected.resolved_config)
    return differs("the resolved deck differs: " + FirstDeckDifference(payload.resolved_config, expected.resolved_config));
  if (GeometryDigestHex(expected.spherical, expected.r_face_m, expected.theta_face_rad) != payload.geometry_digest)
    return differs("the mesh built from this deck has other face coordinates than the recorded ones");
  // The record must sit on the output schedule of this deck.  The cursor
  // rules are checked again here because the indices below rely on them and
  // a payload need not come from ReadRestartPayload.
  const std::vector<double>& times = expected.output_times_s;
  const RestartCursor& cursor = payload.cursor;
  const Status rules = CheckCursor(cursor, payload.record.solution.time_s, Code::corrupt, "CheckRestartPayload");
  if (!rules.ok()) return rules.error();
  if (times.size() != cursor.outputs_total)
    return differs("the deck schedules " + std::to_string(times.size()) + " outputs, the restart " +
                   std::to_string(cursor.outputs_total));
  // The time at which output number `output_cursor` was taken; "output 0" is
  // the initial state.
  const double due_s = cursor.output_cursor == 0 ? expected.start_s : times[cursor.output_cursor - 1];
  if (!SameBits(due_s, payload.record.solution.time_s))
    return differs("the clock of the record, " + Number(payload.record.solution.time_s) + " s, is not the time of output " +
                   std::to_string(cursor.output_cursor) + ", " + Number(due_s) + " s");
  if (cursor.has_next_knot && !SameBits(times[cursor.output_cursor], cursor.next_knot_s))
    return differs("the next knot of the record, " + Number(cursor.next_knot_s) + " s, is not the time of output " +
                   std::to_string(cursor.output_cursor + 1) + ", " + Number(times[cursor.output_cursor]) + " s");
  return Status::Ok();
}

}  // namespace AMPS::MHD
