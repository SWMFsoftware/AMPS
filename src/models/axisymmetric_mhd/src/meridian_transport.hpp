// src/meridian_transport.hpp -- what crosses the seams between the pieces of a
// meridian mesh.  Private to the library (it is not installed with the
// headers of include/amps_mhd).
//
// What it is
// ----------
// The two-dimensional solver works on pieces of its mesh
// (PARALLELIZATION_PROPOSAL_v1.md, Section 4; DECISIONS.md items 67, 71, 75
// and 79).
// A piece computes on its own cells, faces and edges.  Whatever one piece
// needs from another passes through a MeridianPieceTransport, and the
// solver's driver calls it at fixed points:
//
//   at creation, once for the initial and once for the quiet state
//     flux function at the corners   -> Exchange(flux_function)
//     reference mass flux            -> Exchange(reference_flux)
//   in every evaluation of the spatial operator
//     phase A (recovery)             -> Agree                 "agreement 1"
//     ghost cells, radial pass       -> Exchange(cells_radial)
//     ghost cells, angular pass      -> Exchange(cells_angular)
//     phase B (slopes, marks)
//     phase C (faces)                -> Exchange(faces), or quiet_faces
//     phase D (edge voltages)        -> Exchange(voltages)
//     phase E (rates, step bound)    -> Agree with the bound  "agreement 2"
//
// Two transports exist.  MeridianLocalTransport serves pieces that all live in
// this process: an exchange is a copy.  MeridianMessageTransport serves a
// solver whose pieces live in several processes, one in each: an exchange is a
// message to each neighbour, sent through a ProcessGroup
// (amps_mhd/process_group.hpp).  Neither includes an MPI header.
//
// Who knows what
// --------------
// A piece knows the meaning of its arrays.  For every exchange it lists the
// RUNS of bytes that hold what it sends across a side, and the runs that take
// what it receives there (MeridianSeamPiece).  The two lists of a seam have
// the same lengths in the same order.  A transport copies the bytes of one
// list into the other.  It knows which piece lies beyond which side, and
// nothing about cells, faces or physics.  Between processes the same lists are
// packed into messages.
//
// Rules a transport must keep (Section 3 of the proposal)
// ---------------------------------------------------------
// * Exchange copies values; it computes nothing.  After it returns, every
//   piece holds on each of its seams the values that the piece beyond the
//   seam computed, bit for bit.
// * Every exchange has two passes: all radial seams, then all angular seams.
//   What the first pass brought to a piece is in its place before the second
//   pass reads what that piece sends.  The edge at which four pieces meet
//   needs this: its owner is the piece inside and below it, no seam joins that
//   piece to the one outside and above, and the value gets there in two steps,
//   outward and then upward.  The voltages and the flux function of the start
//   have such an edge; in the other exchanges the passes do not depend on each
//   other.
// * Every piece takes part in every exchange of an evaluation, also after it
//   has failed, so that no piece waits for data that never come.  What a
//   failed piece sends is meaningless; the agreement that follows discards
//   the evaluation on every piece.
// * Agree returns the same Status on every process: Ok when every piece gave
//   Ok, otherwise the failure that the program with one piece reports first
//   (same code, same index, same text).
// * The bound that Agree carries becomes the same number on every process: the
//   smallest of the pieces' values.  A minimum is exact, so the result does
//   not depend on the number of pieces.
// * A process without a piece (there may be more processes than pieces) calls
//   everything that the others call; it gives success and no bound.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include "amps_mhd/meridian_layout.hpp"
#include "amps_mhd/process_group.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

// The data that an exchange carries (Section 4.4 of the proposal).
// "Outward" means from the owner of the seam's faces and edges, the piece
// with the lower index, to the piece beyond: toward larger radius across a
// radial seam, toward larger angle across an angular one.
enum class MeridianExchange {
  flux_function,   // creation, outward: the flux function at the corners on the seam
  reference_flux,  // creation, outward: the reference mass flux of the seam's faces
  cells_radial,    // X1 across radial seams, both ways: the primitives of two rows of
                   //   cells; nothing across angular seams
  cells_angular,   // X1 across angular seams, both ways: the primitives of two
                   //   columns of cells, in the ghost rows as well; nothing
                   //   across radial seams.  It follows cells_radial and the
                   //   ghost cells of the radial boundaries, so that the corners
                   //   take part
  quiet_faces,     // X2 of the quiet pass; outward: the fluxes of the seam's faces;
                   //   both ways: the edge data of two rows of conical faces
                   //   across a radial seam, of two columns of radial faces
                   //   across an angular one
  faces,           // X2, the same, with the effective fluxes and the bounding speeds
  voltages         // X3, outward: the voltages of the edges on the seam
};
constexpr MeridianExchange kMeridianExchanges[] = {
    MeridianExchange::flux_function, MeridianExchange::reference_flux, MeridianExchange::cells_radial, MeridianExchange::cells_angular,
    MeridianExchange::quiet_faces,   MeridianExchange::faces,          MeridianExchange::voltages};

// The sides of a piece that can be a seam: toward smaller and larger radius,
// toward smaller and larger angle.
enum class MeridianSeam { inner, outer, lower, upper };

// Consecutive bytes in one array of a piece.
struct MeridianSeamRun {
  unsigned char* data = nullptr;
  std::size_t bytes = 0;
};

// What a piece shows to a transport.
class MeridianSeamPiece {
 public:
  virtual ~MeridianSeamPiece() = default;
  // Appends to `runs` the places of what the exchange `what` takes from this
  // piece across `side` (outgoing), or brings to it from there (incoming).
  // The list may be empty.  Its lengths depend on the sizes of the piece and
  // on `what`, never on the state.
  virtual void SeamRuns(MeridianExchange what, MeridianSeam side, bool outgoing, std::vector<MeridianSeamRun>* runs) = 0;
};

// The outcome of the loops that a piece ran since the last agreement.  A
// failure carries its place in the program with one piece: the number of the
// loop that failed, in the order in which that program runs its loops, and
// the position inside the loop, counted over the whole mesh.
struct MeridianOutcome {
  Status status;
  int loop = 0;
  std::int64_t position = 0;
  // Whether this failure comes before `o` in the program with one piece.
  bool Before(const MeridianOutcome& o) const { return loop != o.loop ? loop < o.loop : position < o.position; }
};

class MeridianPieceTransport {
 public:
  virtual ~MeridianPieceTransport() = default;

  // Introduces the pieces of this process, in the order of their numbers in
  // `layout`, after their arrays have been sized.  Refuses pieces whose lists
  // of runs do not fit each other across a seam (an error of the program).
  virtual Status Attach(const MeridianLayout& layout, const std::vector<MeridianSeamPiece*>& pieces) = 0;

  // Brings `what` across every seam (see the rules above).
  virtual void Exchange(MeridianExchange what) = 0;

  // The outcome for the whole mesh, from the earliest failure of this process
  // (or its success).  `bound`, unless null, holds this process's smallest
  // value (infinity without a piece) and receives the smallest of all; after a
  // failure it means nothing.
  virtual Status Agree(const MeridianOutcome& mine, double* bound) = 0;
};

// All pieces in this process: an exchange is a copy, and what this process
// found is what the mesh found.  A mesh in one piece is the case without a
// seam.
class MeridianLocalTransport final : public MeridianPieceTransport {
 public:
  Status Attach(const MeridianLayout& layout, const std::vector<MeridianSeamPiece*>& pieces) override {
    const char* op = "MeridianLocalTransport::Attach";
    seams_.clear();
    if (static_cast<int>(pieces.size()) != layout.pieces())
      return MakeError(Code::invalid_input, op, "the number of pieces is not the one of the layout");
    const auto at = [&](int a, int b) { return pieces[static_cast<std::size_t>(layout.piece(a, b))]; };
    // In the order of the two passes: the radial seams, then the angular ones.
    for (int a = 0; a + 1 < layout.pr(); ++a)
      for (int b = 0; b < layout.ptheta(); ++b) seams_.push_back({at(a, b), at(a + 1, b), MeridianSeam::outer, MeridianSeam::inner});
    for (int a = 0; a < layout.pr(); ++a)
      for (int b = 0; b + 1 < layout.ptheta(); ++b) seams_.push_back({at(a, b), at(a, b + 1), MeridianSeam::upper, MeridianSeam::lower});
    for (MeridianExchange what : kMeridianExchanges)
      for (const Seam& s : seams_)
        for (bool outward : {true, false}) {
          List(what, s, outward);
          bool fit = from_.size() == to_.size();
          for (std::size_t n = 0; fit && n < from_.size(); ++n) fit = from_[n].bytes == to_[n].bytes;
          if (!fit) return MakeError(Code::invalid_input, op, "the two sides of a seam do not describe the same data");
        }
    return Status::Ok();
  }

  void Exchange(MeridianExchange what) override {
    // A copy is complete when it returns, so the order of the list is the
    // order of the passes.
    for (const Seam& s : seams_)
      for (bool outward : {true, false}) {
        List(what, s, outward);
        for (std::size_t n = 0; n < from_.size(); ++n) std::memcpy(to_[n].data, from_[n].data, from_[n].bytes);
      }
  }

  Status Agree(const MeridianOutcome& mine, double*) override { return mine.status; }

 private:
  // A seam: the piece with the lower indices and the one beyond it, and the
  // side of each that lies on the seam.
  struct Seam {
    MeridianSeamPiece* low;
    MeridianSeamPiece* high;
    MeridianSeam low_side;
    MeridianSeam high_side;
  };
  // The runs of one direction: out of the lower piece into the higher one
  // (outward), or back.
  void List(MeridianExchange what, const Seam& s, bool outward) {
    from_.clear();
    to_.clear();
    MeridianSeamPiece* source = outward ? s.low : s.high;
    MeridianSeamPiece* target = outward ? s.high : s.low;
    source->SeamRuns(what, outward ? s.low_side : s.high_side, true, &from_);
    target->SeamRuns(what, outward ? s.high_side : s.low_side, false, &to_);
  }

  std::vector<Seam> seams_;
  std::vector<MeridianSeamRun> from_, to_;  // kept between calls for their storage
};

inline std::unique_ptr<MeridianPieceTransport> MakeLocalTransport() {
  return std::unique_ptr<MeridianPieceTransport>(new MeridianLocalTransport());
}

// Piece n of the layout lives in process n of a group; the processes beyond
// the last piece hold none.
class MeridianMessageTransport final : public MeridianPieceTransport {
 public:
  explicit MeridianMessageTransport(std::shared_ptr<ProcessGroup> group) : group_(std::move(group)) {}

  // Collective.  The two processes at a seam compare their lists of runs.
  Status Attach(const MeridianLayout& layout, const std::vector<MeridianSeamPiece*>& pieces) override {
    const char* op = "MeridianMessageTransport::Attach";
    for (Pass& pass : passes_) pass.clear();
    piece_ = nullptr;
    const int me = group_->rank();
    const bool has_one = me < layout.pieces();
    bool good = layout.pieces() <= group_->size() && pieces.size() == (has_one ? 1u : 0u);
    if (good && has_one) {
      piece_ = pieces.front();
      const int a = layout.radial_part(me), b = layout.angular_part(me);
      if (a > 0) passes_[0].push_back(Side(MeridianSeam::inner, layout.piece(a - 1, b)));
      if (a + 1 < layout.pr()) passes_[0].push_back(Side(MeridianSeam::outer, layout.piece(a + 1, b)));
      if (b > 0) passes_[1].push_back(Side(MeridianSeam::lower, layout.piece(a, b - 1)));
      if (b + 1 < layout.ptheta()) passes_[1].push_back(Side(MeridianSeam::upper, layout.piece(a, b + 1)));
    }
    // The answer whether to go on must be the same everywhere before the first
    // message is awaited.
    if (!AllGood(good)) return MakeError(Code::invalid_input, op, "the pieces are not one for each process of the layout");
    // What this piece sends must be what the piece beyond expects, and the
    // other way round: the number of runs, their bytes and their lengths.
    std::vector<Side*> sides;
    for (Pass& pass : passes_)
      for (Side& s : pass) sides.push_back(&s);
    std::vector<Table> mine_out(sides.size()), mine_in(sides.size()), theirs_out(sides.size()), theirs_in(sides.size());
    std::vector<ProcessMessage> messages;
    for (std::size_t n = 0; n < sides.size(); ++n) {
      mine_out[n] = Describe(sides[n]->seam, true);
      mine_in[n] = Describe(sides[n]->seam, false);
      messages.push_back({sides[n]->partner, kTableOut, mine_out[n].data(), sizeof(Table), theirs_out[n].data(), sizeof(Table)});
      messages.push_back({sides[n]->partner, kTableIn, mine_in[n].data(), sizeof(Table), theirs_in[n].data(), sizeof(Table)});
    }
    group_->Swap(messages);
    for (std::size_t n = 0; n < sides.size(); ++n) good = good && mine_out[n] == theirs_in[n] && mine_in[n] == theirs_out[n];
    if (!AllGood(good)) return MakeError(Code::invalid_input, op, "the two sides of a seam do not describe the same data");
    return Status::Ok();
  }

  // Two passes; the messages of the second are packed after those of the first
  // have been put in their places.
  void Exchange(MeridianExchange what) override {
    if (piece_ == nullptr) return;
    for (Pass& pass : passes_) {
      messages_.clear();
      for (Side& s : pass) {
        runs_.clear();
        piece_->SeamRuns(what, s.seam, true, &runs_);
        s.out.clear();
        for (const MeridianSeamRun& r : runs_) s.out.insert(s.out.end(), r.data, r.data + r.bytes);
        runs_.clear();
        piece_->SeamRuns(what, s.seam, false, &runs_);
        s.in.resize(Bytes(runs_));
        messages_.push_back({s.partner, static_cast<int>(what), s.out.data(), s.out.size(), s.in.data(), s.in.size()});
      }
      if (messages_.empty()) continue;
      group_->Swap(messages_);
      for (Side& s : pass) {
        runs_.clear();
        piece_->SeamRuns(what, s.seam, false, &runs_);
        const unsigned char* from = s.in.data();
        for (const MeridianSeamRun& r : runs_) {
          std::memcpy(r.data, from, r.bytes);
          from += r.bytes;
        }
      }
    }
  }

  // One reduction of two numbers while nothing fails.  After a failure: the
  // smallest position among the processes that failed in the first failing
  // loop, the lowest process at that position, and its error to all.
  Status Agree(const MeridianOutcome& mine, double* bound) override {
    constexpr double kNoLoop = std::numeric_limits<double>::infinity();
    const bool failed = !mine.status.ok();
    double v[2] = {failed ? static_cast<double>(mine.loop) : kNoLoop, bound != nullptr ? *bound : 0.0};
    group_->Least(v, 2);
    if (bound != nullptr) *bound = v[1];
    if (v[0] == kNoLoop) return Status::Ok();
    constexpr std::int64_t kNone = std::numeric_limits<std::int64_t>::max();
    const bool in_loop = failed && static_cast<double>(mine.loop) == v[0];
    std::int64_t position = in_loop ? mine.position : kNone;
    group_->Least(&position, 1);
    std::int64_t speaker = in_loop && mine.position == position ? group_->rank() : kNone;
    group_->Least(&speaker, 1);
    return BroadcastStatus(group_.get(), static_cast<int>(speaker), mine.status);
  }

 private:
  // A side of this process's piece that is a seam, and the process beyond it.
  struct Side {
    Side(MeridianSeam s, int p) : seam(s), partner(p) {}
    MeridianSeam seam;
    int partner;
    std::vector<unsigned char> out, in;  // the packed messages, kept between calls for their storage
  };
  using Pass = std::vector<Side>;
  // Of every exchange, in the order of kMeridianExchanges: the number of runs,
  // their bytes, and a mark of the sequence of their lengths.
  static constexpr std::size_t kExchanges = sizeof(kMeridianExchanges) / sizeof(kMeridianExchanges[0]);
  using Table = std::array<std::uint64_t, 3 * kExchanges>;
  // Labels beyond those of the exchanges, which are the numbers of the enum.
  static constexpr int kTableOut = 100, kTableIn = 101;

  Table Describe(MeridianSeam seam, bool outgoing) {
    Table t{};
    std::size_t at = 0;
    for (MeridianExchange what : kMeridianExchanges) {
      runs_.clear();
      piece_->SeamRuns(what, seam, outgoing, &runs_);
      std::uint64_t mark = 14695981039346656037u;  // FNV-1a over the lengths
      for (const MeridianSeamRun& r : runs_) mark = (mark ^ static_cast<std::uint64_t>(r.bytes)) * 1099511628211u;
      t[at++] = runs_.size();
      t[at++] = Bytes(runs_);
      t[at++] = mark;
    }
    return t;
  }
  static std::size_t Bytes(const std::vector<MeridianSeamRun>& runs) {
    std::size_t bytes = 0;
    for (const MeridianSeamRun& r : runs) bytes += r.bytes;
    return bytes;
  }
  // Whether every process says yes.
  bool AllGood(bool mine) {
    std::int64_t v = mine ? 1 : 0;
    group_->Least(&v, 1);
    return v == 1;
  }

  std::shared_ptr<ProcessGroup> group_;
  MeridianSeamPiece* piece_ = nullptr;  // null in a process without a piece
  Pass passes_[2];                      // the radial seams, then the angular ones
  std::vector<MeridianSeamRun> runs_;   // kept between calls for their storage
  std::vector<ProcessMessage> messages_;
};

inline std::unique_ptr<MeridianPieceTransport> MakeMessageTransport(std::shared_ptr<ProcessGroup> group) {
  return std::unique_ptr<MeridianPieceTransport>(new MeridianMessageTransport(std::move(group)));
}

}  // namespace AMPS::MHD
