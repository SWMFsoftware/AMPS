// amps_mhd/meridian_restart.hpp
//
// Bytes of a durable restart of the meridian solver (proposal draft 3.1,
// Appendix C5; part 2, stages A and B).  STATUS: EXPERIMENTAL.
//
// The in-memory record is MeridianRestart (amps_mhd/meridian_solver.hpp):
// the identity of the run, the complete accepted generation, the unrounded
// clock, the ledger accumulators with their compensation words, the scale
// of the constrained-transport drift and the rejection history; since stage
// B also the stored-energy convention with its potential moments, the
// identity of the quiet state, the raw and sector ledgers, the per-side
// boundary totals, the heating integral and the accumulators of the boundary
// audit.  This header turns it into a self-checking byte string and back.  Nothing is rounded: every binary64 number is stored as its
// eight bytes, so a restored run continues bit for bit.
//
// Layout (all integers little-endian, numbers IEEE-754 binary64 little-endian)
//   magic        8 bytes  "AMHDRST3", or "AMHDRST4" for a run with the
//                         shock-front switch (below).  Earlier layouts are
//                         refused as a wrong magic: "AMHDRST1" had no drift
//                         scale and no drift counter; "AMHDRST2", the stage A
//                         layout, had none of the stage B fields.
//   byte order   4 bytes  0x01 0x02 0x03 0x04  (refused on a host that would
//                         read the numbers differently)
//   body         length-prefixed fields in the fixed order of the encoder
//                (strings and arrays carry a 64-bit length)
//   switch block ("AMHDRST4" only) after the last field of the body: the
//                switch as an integer (MeridianShockSwitch), its threshold,
//                and the counters shock_cells and shock_faces
//   digest      32 bytes  SHA-256 of every preceding byte
//
// Which layout is written (DECISIONS.md item 31, reading aa).  A record whose
// switch is `none`, whose threshold has the bits of +0 and whose two switch
// counters are zero is written as "AMHDRST3": the bytes of a run without the
// switch are those written before the switch existed.  Any other record is
// written as "AMHDRST4".  The reader accepts both and gives the four fields
// their zero values for "AMHDRST3".  An "AMHDRST4" record whose block is all
// zero is refused (Code::corrupt), so that every record has one encoding.
//
// Failure behaviour: DecodeRestart returns Code::corrupt for a wrong magic or
// byte order, a truncated or over-long record, an implausible length, or a
// digest that does not match; nothing is repaired or guessed.  The content
// rules (identity, sizes, admissible state) are checked by
// MeridianSolver::Restore.  WriteRestartFile and ReadRestartFile return
// Code::io_failure for file-system errors; the writer replaces the target
// only after the complete record has been written to a temporary file in the
// same directory.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

std::vector<std::uint8_t> EncodeRestart(const MeridianRestart& record);
Result<MeridianRestart> DecodeRestart(const std::vector<std::uint8_t>& bytes);

// SHA-256 (hex) of the encoded record without its trailing digest: the
// identity of the generation for manifests.
std::string RestartDigestHex(const std::vector<std::uint8_t>& bytes);

Status WriteRestartFile(const std::string& path, const MeridianRestart& record);
Result<MeridianRestart> ReadRestartFile(const std::string& path);

}  // namespace AMPS::MHD
