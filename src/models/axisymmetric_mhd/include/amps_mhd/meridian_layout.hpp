// amps_mhd/meridian_layout.hpp -- how a meridian mesh is cut into pieces, and
// which piece owns a cell, a face or an edge.
//
// STATUS: EXPERIMENTAL (PARALLELIZATION_PROPOSAL_v1.md, Sections 4.2 and 4.3;
// DECISIONS.md item 71).  A solver on several pieces is development evidence;
// formal runs use one piece.
//
// What a layout is
// ----------------
// A process grid of `pr` by `ptheta` cuts the radial index range of the mesh
// into `pr` consecutive parts and the angular range into `ptheta` parts.  A
// PIECE is one rectangle [i0, i1) x [j0, j1) of cells.  Pieces are numbered
// like cells, the angular part running fastest:
//     piece = part_r * ptheta + part_theta.
// With the grid P x 1 the pieces are radial slabs, and their storage one after
// the other is the storage of the mesh.
//
// The cuts depend on nr, ntheta, pr and ptheta alone,
//     cut(n, parts, a) = floor(a n / parts),   a = 0 .. parts,
// so every process, and every later restart, finds the same ones.  Two parts
// differ by at most one row or column.  A part of a direction that is cut has
// at least kMeridianMinimumCut cells: twice the depth of the ghost layers, so
// that what a piece sends to one neighbour and to the other are different
// cells.
//
// Ownership (the frozen rule: "the lowest global index of its incident
// physical cells").  Every cell, face and edge has ONE owner, which computes
// it; the pieces on both sides of a seam hold the owner's value.
//   cell (i, j)              the piece that contains it;
//   radial face (i_f, j)     the piece of the cell (i_f - 1, j) below it, and
//                            for i_f = 0 the piece at the inner boundary;
//   conical face (i, j_f)    the piece of the cell (i, j_f - 1), and for
//                            j_f = 0 the piece at the lower boundary;
//   edge (i_f, j_f)          both rules together.
// A piece therefore owns the faces and edges on its outer and upper seams and
// receives those on its inner and lower seams.
//
// All indices are those of the mesh (amps_mhd/meridian_mesh.hpp).  As there,
// no accessor checks its arguments.
#pragma once

#include <cstdint>
#include <string>

#include "amps_mhd/status.hpp"

namespace AMPS::MHD {

// Smallest number of cells of a piece in a direction that is cut.
constexpr int kMeridianMinimumCut = 4;

class MeridianLayout {
 public:
  // The layout that does not cut: one piece, for a mesh of any size.
  MeridianLayout() = default;

  // The grid pr x ptheta on a mesh of nr x ntheta cells.
  // Code::invalid_input when a number is not positive, or when a direction is
  // cut so finely that a part has fewer than kMeridianMinimumCut cells.
  static Result<MeridianLayout> Create(int nr, int ntheta, int pr, int ptheta) {
    const char* op = "MeridianLayout::Create";
    if (nr < 1 || ntheta < 1) return MakeError(Code::invalid_input, op, "the mesh has no cells");
    if (pr < 1 || ptheta < 1) return MakeError(Code::invalid_input, op, "a process grid needs at least one part in each direction");
    if ((pr > 1 && nr / pr < kMeridianMinimumCut) || (ptheta > 1 && ntheta / ptheta < kMeridianMinimumCut))
      return MakeError(Code::invalid_input, op,
                       "the mesh is cut too finely: a part of a direction that is cut needs at least " +
                           std::to_string(kMeridianMinimumCut) + " cells");
    MeridianLayout l;
    l.nr_ = nr;
    l.ntheta_ = ntheta;
    l.pr_ = pr;
    l.ptheta_ = ptheta;
    return l;
  }

  int pr() const { return pr_; }
  int ptheta() const { return ptheta_; }
  int pieces() const { return pr_ * ptheta_; }
  // Cells of the mesh the layout was made for (0 for the layout that does not
  // cut, which fits every mesh).
  int nr() const { return nr_; }
  int ntheta() const { return ntheta_; }

  // First radial (angular) index of a part; part = pr() (ptheta()) gives the
  // end of the last one.
  int radial_cut(int part) const { return Cut(nr_, pr_, part); }
  int angular_cut(int part) const { return Cut(ntheta_, ptheta_, part); }

  int piece(int part_r, int part_theta) const { return part_r * ptheta_ + part_theta; }
  int radial_part(int piece) const { return piece / ptheta_; }
  int angular_part(int piece) const { return piece % ptheta_; }

  // ---- the owner, as a piece number ------------------------------------------
  int owner_of_cell(int i, int j) const { return piece(Part(nr_, pr_, i), Part(ntheta_, ptheta_, j)); }
  int owner_of_radial_face(int i_face, int j) const { return owner_of_cell(Below(i_face), j); }
  int owner_of_conical_face(int i, int j_face) const { return owner_of_cell(i, Below(j_face)); }
  int owner_of_edge(int i_face, int j_face) const { return owner_of_cell(Below(i_face), Below(j_face)); }

  bool operator==(const MeridianLayout& o) const {
    return pr_ == o.pr_ && ptheta_ == o.ptheta_ && (pieces() == 1 || (nr_ == o.nr_ && ntheta_ == o.ntheta_));
  }
  bool operator!=(const MeridianLayout& o) const { return !(*this == o); }

 private:
  static int Cut(int n, int parts, int a) { return static_cast<int>(static_cast<std::int64_t>(a) * n / parts); }
  // The part that contains the index m:  the largest a with floor(a n/parts) <= m.
  static int Part(int n, int parts, int m) {
    if (parts == 1) return 0;
    return static_cast<int>(((static_cast<std::int64_t>(m) + 1) * parts - 1) / n);
  }
  // The cell below a face: the owner's side.
  static int Below(int face) { return face > 0 ? face - 1 : 0; }

  int nr_ = 0, ntheta_ = 0;
  int pr_ = 1, ptheta_ = 1;
};

}  // namespace AMPS::MHD
