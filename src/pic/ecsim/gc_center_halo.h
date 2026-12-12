#ifndef AMPS_ECSIM_GC_CENTER_HALO_H
#define AMPS_ECSIM_GC_CENTER_HALO_H

#include "../pic.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <map>
#include <type_traits>
#include <unordered_map>
#include <vector>

namespace PIC::FieldSolver::Electromagnetic::ECSIM {

// One-cell halo of the centre objects an S2 stencil can address from owned
// physical blocks. For a physical centre c, let H(c) be the distinct centre
// objects that represent c, including copies whose indices wrap at a periodic
// face, edge or corner. After deposition the owner receives
//
//   M_c = sum_{a in H(c)} M_a,    M_a = sum_{p depositing to a} -mu_G w_p b_p S2_a(X_p) / V_c.
//
// The forward pass overwrites each replica with M_c. A pointer shared by
// multiple local blocks contributes once, but distinct objects on a single
// rank may send separate partials to the same owner. Folded exterior slots
// at bounded faces are absent from H(c); the caller deposits the folded
// weights directly into the real slots. Ghost centres beyond the one-cell
// stencil reach are outside the exchange.
//
// Construct collectively after mesh allocation and UpdateBlockTable. The
// communicator must have the AMPS rank numbering. Rebuild when the mesh
// or block ownership changes. Use Clear before every deposition cycle and
// ReduceAndForward once after all block-local accumulators have been flushed.
template<bool CornerLattice=false>
class UniformFieldHalo {
  using Block = cTreeNodeAMR<Mesh::cDataBlockAMR>;

 public:
  explicit UniformFieldHalo(MPI_Comm communicator = MPI_GLOBAL_COMMUNICATOR,
                                   bool with_support_mask = false, bool with_mass_momentum = false)
      : communicator_(communicator), mesh_version_(Mesh::mesh->nMeshModificationCounter),
        with_support_mask_(with_support_mask), with_four_values_(with_support_mask || with_mass_momentum) {
    int relation = MPI_UNEQUAL;
    MPI_Comm_compare(communicator_, MPI_GLOBAL_COMMUNICATOR, &relation);
    if (relation != MPI_IDENT && relation != MPI_CONGRUENT) {
      Fail("centre halo communicator must use AMPS rank numbering");
    }
    if (DomainBlockDecomposition::LastMeshModificationID != mesh_version_) {
      Fail("centre halo requires the current local block table");
    }

    InitGrid();
    if constexpr (CornerLattice) {
      if (periodic_) Fail("bounded corner halo requires a non-periodic mesh");
    }

    std::map<Key, Center*> owners;
    std::unordered_map<Center*, Key> represented;
    physical_blocks_ = OwnedBlocks();
    for (Block* node : physical_blocks_) {
      const Key origin = BlockOrigin(node);
      const Key end = OwnerEnd(origin);
      for (int k = 0; k < end[2]; ++k)
        for (int j = 0; j < end[1]; ++j)
          for (int i = 0; i < end[0]; ++i) {
            const Key key{origin[0] + i, origin[1] + j, origin[2] + k};
            Center* cell = RequireCenter(node, i, j, k);
            if (!owners.emplace(key, cell).second || !represented.emplace(cell, key).second) {
              Fail("centre halo has duplicate physical owners");
            }
            objects_.push_back(cell);
          }
    }

    std::vector<std::vector<Replica>> by_rank(nTotalThreads);
    for (Block* node : physical_blocks_) {
      const Key origin = BlockOrigin(node);
      const Key end = OwnerEnd(origin);
      for (int k = -1; k <= end[2]; ++k)
        for (int j = -1; j <= end[1]; ++j)
          for (int i = -1; i <= end[0]; ++i) {
            if (i >= 0 && i < end[0] && j >= 0 && j < end[1]
                && k >= 0 && k < end[2]) continue;
            Key key{origin[0] + i, origin[1] + j, origin[2] + k};
            if (!Canonicalize(key)) continue;
            Center* cell = RequireCenter(node, i, j, k);
            const auto [position, inserted] = represented.emplace(cell, key);
            if (!inserted) {
              if (position->second != key) Fail("centre halo alias has different physical keys");
              continue;
            }
            objects_.push_back(cell);
            by_rank[OwnerRank(key)].push_back({key, cell});
          }
    }

    std::vector<int> outgoing_counts(nTotalThreads), incoming_counts(nTotalThreads);
    std::vector<int> outgoing_keys;
    for (int rank = 0; rank < nTotalThreads; ++rank) {
      outgoing_counts[rank] = MpiCount(by_rank[rank].size(), 1);
      for (const auto& replica : by_rank[rank]) {
        outgoing_keys.insert(outgoing_keys.end(), replica.key.begin(), replica.key.end());
        outgoing_centres_.push_back(replica.cell);
      }
    }
    MPI_Alltoall(outgoing_counts.data(), 1, MPI_INT, incoming_counts.data(), 1, MPI_INT, communicator_);

    const Layout outgoing_key_layout(outgoing_counts, 3), incoming_key_layout(incoming_counts, 3);
    std::vector<int> incoming_keys(incoming_key_layout.total);
    Exchange(outgoing_keys, outgoing_key_layout, incoming_keys, incoming_key_layout, MPI_INT);
    for (std::size_t i = 0; i < incoming_keys.size(); i += 3) {
      const Key key{incoming_keys[i], incoming_keys[i + 1], incoming_keys[i + 2]};
      const auto owner = owners.find(key);
      if (owner == owners.end()) Fail("centre halo requested a centre absent on its physical owner");
      incoming_owners_.push_back(owner->second);
    }

    for (int vectors = 1; vectors <= 2; ++vectors) {
      outgoing_layout_[vectors - 1] = Layout(outgoing_counts, 3 * vectors);
      incoming_layout_[vectors - 1] = Layout(incoming_counts, 3 * vectors);
      // The sparse bulk smoother publishes (chi*u_x,chi*u_y,chi*u_z,chi).
      // Its stride-two relay needs two such records per centre. Construct
      // these larger MPI counts only for callers that actually use them.
      // The strict positive-mass estimator also requests a single quartet
      // for (mass, px, py, pz), but its velocity relay still uses six slots.
      if (vectors==1 ? with_four_values_ : with_support_mask_) {
        // counts[] is measured in sites, while MPI counts are doubles.
        // One support value per vector keeps numerator and denominator at
        // the same stencil time. Stride two relays the left AND right
        // (three velocity components, one occupancy) through a one-cell
        // ghost layer before the next directional convolution.
        outgoing_layout_[vectors + 1] = Layout(outgoing_counts, 4 * vectors);
        incoming_layout_[vectors + 1] = Layout(incoming_counts, 4 * vectors);
      }
    }
  }

  const std::vector<Block*>& PhysicalBlocks() const {
    CheckMeshVersion();
    return physical_blocks_;
  }

  // Indices refer to the physical lattice, independent of the MPI layout.
  std::array<int,3> Origin(const Block* node) const {return BlockOrigin(node);}
  const std::array<int,3>& CellCounts() const {return domain_cells_;}

  std::array<int,3> OwnerEnd(const std::array<int,3>& origin) const {
    auto end=block_cells_;
    if constexpr (CornerLattice)
      // The positive-side cell owns each lower corner. At an outer high
      // face, add its terminal corner to the final block on that axis.
      for (int d=0;d<3;++d) end[d]+=(origin[d]+end[d]==domain_cells_[d]);
    return end;
  }

  void Clear(std::size_t byte_offset, int components) const {
    CheckSlot(byte_offset, components);
    for (Center* cell : objects_) std::fill_n(Slot(cell, byte_offset), components, 0.0);
  }

  void ReduceAndForward(std::size_t byte_offset, int components) const {
    CheckSlot(byte_offset, components);
    ExchangeValues(components, true, [=](Center* cell) { return Slot(cell, byte_offset); });
  }

  // Packing storage belongs to one caller, not to a process-global pool. A
  // mesh plan can therefore be read by independent exchange contexts without
  // aliasing their buffers. Finish both blocking collectives before reusing
  // the same workspace. Only numerical values live here; peer indices and
  // centre pointers belong exclusively to the mesh plan.
  class Workspace {
    friend class UniformFieldHalo;
    std::vector<double> partial_, owner_values_;
    Workspace(int replicas, int owners) : partial_(replicas), owner_values_(owners) {}
   public:
    std::size_t CapacityBytes() const {
      return (partial_.capacity() + owner_values_.capacity()) * sizeof(double);
    }
  };

  // The stride-two relay is the widest message for this plan: two triples
  // for strict flow, or two (chi*u,chi) records when tracking occupancy.
  // Allocate the full extent once. Each MPI call still uses the current
  // field's original counts and offsets, also when a rank has zero peers.
  Workspace MakeWorkspace() const {
    const int widest = with_support_mask_ ? 3 : 1;
    return Workspace(outgoing_layout_[widest].total, incoming_layout_[widest].total);
  }

  // The same ownership plan can carry independent transient fields. The slot
  // accessor returns contiguous doubles for one actual centre object; two
  // references to the same object must address the same local partial. For
  // an owner-computed field use add_partials=false: summing old ghost values
  // on each smoothing pass would amplify even a constant field at MPI seams.
  // No other centre state, particle or field-history buffer travels on MPI.
  template<class Access>
  void ExchangeValues(int components, bool add_partials, Access slot) const {
    // A one-off caller such as the GC magnetization deposit obtains only
    // the storage for its selected field. The comoving smoother supplies a
    // persistent workspace to the overload below for its successive passes.
    const int layout = LayoutIndex(components);
    Workspace work(outgoing_layout_[layout].total, incoming_layout_[layout].total);
    ExchangeValues(components, add_partials, work, slot);
  }

  template<class Access>
  void ExchangeValues(int components, bool add_partials, Workspace& work, Access slot) const {
    CheckMeshVersion();
    // Reverse/add is for additive particle moments (sum over all markers
    // contributing to the same physical node). Forward/copy is for the
    // owner-evaluated field. Copy both F(chi*u) and F(chi) before the next
    // pass; adding either again here would bias U=F(chi*u)/F(chi) at a
    // rank boundary. The packing layout contains only these named doubles.
    const int layout = LayoutIndex(components);
    const Layout& outgoing = outgoing_layout_[layout];
    const Layout& incoming = incoming_layout_[layout];
    auto& partial = work.partial_;
    auto& owner_values = work.owner_values_;
    if (partial.size() < static_cast<std::size_t>(outgoing.total) ||
        owner_values.size() < static_cast<std::size_t>(incoming.total))
      Fail("centre halo workspace is too small for the requested exchange");
    // All selected send slots are packed before use, and MPI overwrites the
    // selected receive slots. Clearing capacity between passes is unnecessary:
    // neither the collectives nor the unpack loops address the unused tail.

    // Pack every replica before modifying any owners. An owner's local
    // partial stays in its slot and is therefore not sent to itself.
    if (add_partials) {
      for (std::size_t i = 0; i < outgoing_centres_.size(); ++i)
        std::copy_n(slot(outgoing_centres_[i]), components, partial.data() + i * components);
      Exchange(partial, outgoing, owner_values, incoming, MPI_DOUBLE);
      for (std::size_t i = 0; i < incoming_owners_.size(); ++i) {
        auto* owner = slot(incoming_owners_[i]);
        for (int component = 0; component < components; ++component)
          owner[component] += owner_values[i * components + component];
      }
    }

    // Fill all messages with completed sums, even when an owner has several
    // replicas within a single peer rank. The reverse layout preserves the
    // order of the centre requests across both passes.
    for (std::size_t i = 0; i < incoming_owners_.size(); ++i) {
      std::copy_n(slot(incoming_owners_[i]), components, owner_values.data() + i * components);
    }
    Exchange(owner_values, incoming, partial, outgoing, MPI_DOUBLE);
    for (std::size_t i = 0; i < outgoing_centres_.size(); ++i) {
      std::copy_n(partial.data() + i * components, components, slot(outgoing_centres_[i]));
    }
  }

 private:
  int LayoutIndex(int components) const {
    switch (components) {
      case 3: return 0;
      case 6: return 1;
      case 4: if (with_four_values_) return 2; break;
      case 8: if (with_support_mask_) return 3; break;
      default: Fail("unsupported centre halo scratch record width");
    }
    Fail("support-mask halo layout was not requested");
  }

  using Key = std::array<int, 3>;
  using Center = std::conditional_t<CornerLattice,Mesh::cDataCornerNode,Mesh::cDataCenterNode>;
  static constexpr Key block_cells_{_BLOCK_CELLS_X_, _BLOCK_CELLS_Y_, _BLOCK_CELLS_Z_};
  static constexpr bool periodic_ = _PIC_BC__PERIODIC_MODE_ == _PIC_BC__PERIODIC_MODE_ON_;

  struct Replica {
    Key key;
    Center* cell;
  };

  [[noreturn]] static void Fail(const char* message) {
    exit(__LINE__, __FILE__, message);
    std::abort();
  }

  static int MpiCount(std::size_t points, int components) {
    if (points > static_cast<std::size_t>(std::numeric_limits<int>::max() / components)) {
      Fail("centre halo exceeds MPI_Alltoallv integer count range");
    }
    return static_cast<int>(points) * components;
  }

  struct Layout {
    std::vector<int> counts, offsets;
    int total = 0;

    Layout() = default;

    Layout(const std::vector<int>& point_counts, int components)
        : counts(point_counts.size()), offsets(point_counts.size()) {
      std::size_t points = 0;
      for (std::size_t i = 0; i < point_counts.size(); ++i) {
        offsets[i] = MpiCount(points, components);
        counts[i] = MpiCount(point_counts[i], components);
        points += point_counts[i];
      }
      total = MpiCount(points, components);
    }
  };

  template<class T>
  void Exchange(const std::vector<T>& send, const Layout& send_layout,
                std::vector<T>& recv, const Layout& recv_layout, MPI_Datatype datatype) const {
    T dummy_send{}, dummy_recv{};
    MPI_Alltoallv(send.empty() ? &dummy_send : send.data(), send_layout.counts.data(),
                  send_layout.offsets.data(), datatype, recv.empty() ? &dummy_recv : recv.data(),
                  recv_layout.counts.data(), recv_layout.offsets.data(), datatype, communicator_);
  }

  static Center* RequireCenter(Block* node, int i, int j, int k) {
    Center* cell;
    if constexpr (CornerLattice) cell=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
    else cell=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
    if (cell == nullptr) Fail("field halo is missing an in-domain stencil node");
    return cell;
  }

  // Snap block edges and the physical span to the integral mesh lattice.
  // The bound permits subtraction error at translated coordinates, while
  // rejecting placements indistinguishable from a misaligned block edge.
  int GridIndex(double coordinate, int dimension) const {
    const double index = (coordinate - lower_[dimension]) / width_[dimension];
    const double rounded = std::round(index);
    const double error = 32 * std::numeric_limits<double>::epsilon()
                         * (std::abs(coordinate) + std::abs(lower_[dimension]) + width_[dimension])
                         / width_[dimension];
    if (!std::isfinite(index) || error >= 0.125 || std::abs(index - rounded) > error
        || rounded <= std::numeric_limits<int>::min() || rounded >= std::numeric_limits<int>::max()) {
      Fail("centre halo requires a resolvable uniform physical mesh lattice");
    }
    return static_cast<int>(rounded);
  }

  void InitGrid() {
    if (_MESH_DIMENSION_ != 3 || _GHOST_CELLS_X_ < 1 || _GHOST_CELLS_Y_ < 1 || _GHOST_CELLS_Z_ < 1) {
      Fail("centre halo requires a 3D mesh with a centre ghost layer");
    }

    double middle[3];
    for (int d = 0; d < 3; ++d) {
      lower_[d] = periodic_ ? PIC::BC::ExternalBoundary::Periodic::xminOriginal[d] : Mesh::mesh->rootTree->xmin[d];
      upper_[d] = periodic_ ? PIC::BC::ExternalBoundary::Periodic::xmaxOriginal[d] : Mesh::mesh->rootTree->xmax[d];
      middle[d] = lower_[d] + 0.5 * (upper_[d] - lower_[d]);
    }
    Block* reference = Mesh::mesh->findTreeNode(middle);
    if (reference == nullptr) Fail("centre halo cannot locate a physical reference block");
    for (int d = 0; d < 3; ++d) {
      // AMR bisects the root block on every refinement level. Compute h
      // from the root span to avoid propagating a single leaf edge's
      // cancellation error across the physical grid.
      const double root_span = Mesh::mesh->rootTree->xmax[d] - Mesh::mesh->rootTree->xmin[d];
      width_[d] = std::ldexp(root_span, -reference->RefinmentLevel) / block_cells_[d];
      if (!(width_[d] > 0.0) || !std::isfinite(width_[d])) Fail("centre halo has an invalid cell width");
      domain_cells_[d] = GridIndex(upper_[d], d);
      if (domain_cells_[d] <= 0 || domain_cells_[d] % block_cells_[d] != 0) {
        Fail("centre halo physical faces are not aligned to complete blocks");
      }
    }
  }

  Key BlockOrigin(const Block* node) const {
    Key origin;
    for (int d = 0; d < 3; ++d) {
      origin[d] = GridIndex(node->xmin[d], d);
      const int end = GridIndex(node->xmax[d], d);
      if (origin[d] < 0 || end > domain_cells_[d] || end - origin[d] != block_cells_[d]) {
        Fail("centre halo requires equal-width physical blocks");
      }
    }
    return origin;
  }

  bool InPhysicalDomain(const Block* node) const {
    for (int d = 0; d < 3; ++d) {
      const double middle = node->xmin[d] + 0.5 * (node->xmax[d] - node->xmin[d]);
      if (middle <= lower_[d] || middle >= upper_[d]) return false;
    }
    return true;
  }

  std::vector<Block*> OwnedBlocks() const {
    std::vector<Block*> blocks;
    for (unsigned int i = 0; i < DomainBlockDecomposition::nLocalBlocks; ++i) {
      Block* node = DomainBlockDecomposition::BlockTable[i];
      if (!InPhysicalDomain(node)) continue;
      if (node->Thread != ThisThread || node->block == nullptr) {
        Fail("centre halo local physical block has no owned storage");
      }
      blocks.push_back(node);
    }
    return blocks;
  }

  bool Canonicalize(Key& key) const {
    for (int d = 0; d < 3; ++d) {
      if (key[d] >= 0 && key[d] < domain_cells_[d]+int(CornerLattice)) continue;
      if (!periodic_) return false;
      key[d] = key[d] < 0 ? key[d] + domain_cells_[d] : key[d] - domain_cells_[d];
    }
    return true;
  }

  int OwnerRank(const Key& key) const {
    double x[3];
    for (int d = 0; d < 3; ++d) {
      const int cell=CornerLattice ? std::min(key[d],domain_cells_[d]-1) : key[d];
      x[d] = lower_[d] + (cell + 0.5) * width_[d];
    }
    Block* node = Mesh::mesh->findTreeNode(x);
    if (node == nullptr || !InPhysicalDomain(node) || node->Thread < 0 || node->Thread >= nTotalThreads) {
      Fail("centre halo cannot locate a physical owner rank");
    }
    return node->Thread;
  }

  void CheckMeshVersion() const {
    if (mesh_version_ != Mesh::mesh->nMeshModificationCounter) Fail("centre halo requires a new mesh plan");
  }

  void CheckSlot(std::size_t offset, int components) const {
    CheckMeshVersion();
    if (components != 3 && components != 6) Fail("centre halo requires 3 or 6 doubles");
    if (objects_.empty()) return;
    const std::size_t length = objects_.front()->AssociatedDataLength();
    if (offset > length || static_cast<std::size_t>(components) * sizeof(double) > length - offset) {
      Fail("centre halo magnetization slot exceeds the associated data buffer");
    }
    if (reinterpret_cast<std::uintptr_t>(objects_.front()->GetAssociatedDataBufferPointer() + offset)
        % alignof(double) != 0) {
      Fail("centre halo magnetization slot is not aligned for doubles");
    }
  }

  static double* Slot(Center* cell, std::size_t offset) {
    return reinterpret_cast<double*>(cell->GetAssociatedDataBufferPointer() + offset);
  }

  MPI_Comm communicator_;
  long mesh_version_;
  bool with_support_mask_;
  // Strict comoving preparations also reduce (mass, momentum[3]); their
  // largest stride relay still has six values. GC-only plans keep triples.
  bool with_four_values_;
  std::array<double, 3> lower_, upper_, width_;
  Key domain_cells_;
  std::vector<Block*> physical_blocks_;
  std::vector<Center*> objects_, outgoing_centres_, incoming_owners_;
  std::array<Layout, 4> outgoing_layout_, incoming_layout_;
};

using CenterMagnetizationHalo=UniformFieldHalo<false>;
using BoundedCornerHalo=UniformFieldHalo<true>;

}  // namespace PIC::FieldSolver::Electromagnetic::ECSIM

#endif
