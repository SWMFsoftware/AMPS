// src/meridian_transport.hpp -- what crosses the seams between the pieces of a
// meridian mesh.  Private to the library (it is not installed with the
// headers of include/amps_mhd).
//
// What it is
// ----------
// The two-dimensional solver works on pieces of its mesh
// (PARALLELIZATION_PROPOSAL_v1.md, Section 4; DECISIONS.md items 67, 71, 75).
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
//     phase E (rates, step bound)    -> Agree, AgreeMinimum   "agreement 2"
//
// The solver includes no MPI header and knows nothing of processes: it sees
// this interface.
//
// Who knows what
// --------------
// A piece knows the meaning of its arrays.  For every exchange it lists the
// RUNS of bytes that hold what it sends across a side, and the runs that take
// what it receives there (MeridianSeamPiece).  The two lists of a seam have
// the same lengths in the same order.  A transport copies the bytes of one
// list into the other.  It knows which piece lies beyond which side, and
// nothing about cells, faces or physics.  A transport for pieces in several
// processes (step MP3 of the proposal) packs the same lists into messages.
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
// * AgreeMinimum returns the same number on every process: the smallest of
//   the pieces' values.  A minimum is exact, so the result does not depend on
//   the number of pieces.
#pragma once

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <vector>

#include "amps_mhd/meridian_layout.hpp"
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
  // (or its success).
  virtual Status Agree(const MeridianOutcome& mine) = 0;

  // The smallest value over the processes, from this process's value.
  virtual double AgreeMinimum(double mine) = 0;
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

  Status Agree(const MeridianOutcome& mine) override { return mine.status; }
  double AgreeMinimum(double mine) override { return mine; }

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

}  // namespace AMPS::MHD
