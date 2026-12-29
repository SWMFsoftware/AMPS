// src/meridian_transport.hpp -- what crosses the seams between the pieces of a
// meridian mesh.  Private to the library (it is not installed with the
// headers of include/amps_mhd).
//
// What it is
// ----------
// The two-dimensional solver works on pieces of its mesh
// (PARALLELIZATION_PROPOSAL_v1.md, Section 4; DECISIONS.md item 67).  A piece
// computes on its own cells, faces and edges.  Whatever one piece needs from
// another passes through a MeridianPieceTransport, and the solver's driver calls
// it at fixed points of one evaluation of the spatial operator:
//
//     phase A (recovery)             -> Agree                 "agreement 1"
//     ghost cells, radial pass       -> Exchange(cells_radial)
//     ghost cells, angular pass      -> Exchange(cells_angular)
//     phase B (slopes, marks)
//     phase C (faces)                -> Exchange(faces)
//     phase D (edge voltages)        -> Exchange(voltages)
//     phase E (rates, step bound)    -> Agree, AgreeMinimum   "agreement 2"
//
// The solver includes no MPI header and knows nothing of processes: it sees
// this interface.  A transport for pieces that live in one process, and one
// for pieces on the processes of an MPI communicator, are steps MP2 and MP3
// of the proposal.
//
// State of the interface
// ----------------------
// Step MP1 fixes the points of call and what each call means.  The only
// transport is the one of a mesh in one piece (MakeOnePieceTransport): it
// has no seam, so an exchange moves nothing and an agreement returns what it
// was given.  How a transport reaches the arrays of its pieces is defined
// with the first transport that has a seam (step MP2); nothing of that is
// declared here before it can be exercised.
//
// Rules a transport must keep (Section 3 of the proposal)
// ---------------------------------------------------------
// * Exchange copies values; it computes nothing.  After it returns, every
//   piece holds on each of its seams the values that the piece beyond the
//   seam computed, bit for bit.
// * Every piece takes part in every exchange of an evaluation, also after it
//   has failed, so that no piece waits for data that never come.
// * Agree returns the same Status on every piece: Ok when every piece gave
//   Ok, otherwise the failure that the program with one piece reports first
//   (same code, same index, same text).
// * AgreeMinimum returns the same number on every piece: the smallest of the
//   pieces' values.  A minimum is exact, so the result does not depend on the
//   number of pieces.
#pragma once

#include <memory>

#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

// The data that an exchange carries (Section 4.4 of the proposal).
enum class MeridianExchange {
  cells_radial,   // X1, first pass: the primitives of two rows of cells to each radial neighbour
  cells_angular,  // X1, second pass: two columns to each angular neighbour, the ghost rows included
  faces,          // X2: the results of the faces on a seam, and the edge data of the faces next to it
  voltages        // X3: the voltages of the edges on a seam
};

class MeridianPieceTransport {
 public:
  virtual ~MeridianPieceTransport() = default;

  // Number of pieces of the mesh.
  virtual int pieces() const = 0;

  // Brings `what` across every seam (see the rules above).
  virtual void Exchange(MeridianExchange what) = 0;

  // The outcome of a phase for the whole mesh, from this piece's outcome.
  virtual Status Agree(const Status& mine) = 0;

  // The smallest value over the pieces, from this piece's value.
  virtual double AgreeMinimum(double mine) = 0;
};

// The transport of a mesh in one piece.
class MeridianOnePieceTransport final : public MeridianPieceTransport {
 public:
  int pieces() const override { return 1; }
  void Exchange(MeridianExchange) override {}
  Status Agree(const Status& mine) override { return mine; }
  double AgreeMinimum(double mine) override { return mine; }
};

inline std::unique_ptr<MeridianPieceTransport> MakeOnePieceTransport() {
  return std::unique_ptr<MeridianPieceTransport>(new MeridianOnePieceTransport());
}

}  // namespace AMPS::MHD
