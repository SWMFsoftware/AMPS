#pragma once
#include <unordered_map>

namespace FullOrbitTransport {
using namespace ApplicationScreen;

// This small periodic diagnostic is called between two complete PIC steps.
// Cached Ampère support entries contain pointers, not global lattice IDs.
// Build the inverse map by visiting every allocated leaf including exterior
// periodic images and resident subdomain replicas. Centres and lower corners
// share an integer lattice index; CellID wraps it onto the physical torus.
inline void AuditHalo() {
  std::unordered_map<const void*,int> corner,center;
  auto collect=[&](auto&& visit,Block* node)->void {
    if (!node) return;
    if (node->lastBranchFlag()!=_BOTTOM_BRANCH_TREE_) {
      for (auto* child:node->downNode) visit(visit,child);
      return;
    }
    if (!node->block) return;
    const auto origin=BlockOrigin(node);
    for (int k=-ghostCells[2];k<=blockCells[2]+ghostCells[2];++k)
      for (int j=-ghostCells[1];j<=blockCells[1]+ghostCells[1];++j)
        for (int i=-ghostCells[0];i<=blockCells[0]+ghostCells[0];++i) {
      const int id=CellID({origin[0]+i,origin[1]+j,origin[2]+k});
      if (auto* c=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))) corner[c]=id;
      if (i<blockCells[0]+ghostCells[0] && j<blockCells[1]+ghostCells[1] && k<blockCells[2]+ghostCells[2])
        if (auto* c=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k))) center[c]=id;
    }
  };
  collect(collect,PIC::Mesh::mesh->rootTree);
  std::vector<double> owner(6*CellCount());
  ForOwnedCells([&](Block* node,int i,int j,int k,const Index& x) {
    auto* row=owner.data()+6*CellID(x);
    std::copy_n(Corner(node,i,j,k)+FS::CurrentEOffset/sizeof(double),3,row);
    std::copy_n(Centre(node,i,j,k)+FS::CurrentBOffset/sizeof(double),3,row+3);
  });
  MPI_Allreduce(MPI_IN_PLACE,owner.data(),owner.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  double error[3]{};
  auto* system=FS::Solver;
  for (int j=0;j<system->MatrixRowTableLength;++j) {
    auto* row=system->MatrixRowTable[j];
    double rhsError=0;
    auto check=[&](const FS::RhsEntry& entry,bool magnetic) {
      if (!entry.coeff) return;
      if (!magnetic && entry.quantity!=FS::RhsEntry::Quantity::E) return;
      const void* ptr=magnetic ? static_cast<const void*>(entry.center) : static_cast<const void*>(entry.corner);
      const auto& table=magnetic ? center : corner;
      const auto pos=table.find(ptr);
      Check(pos!=table.end(),"halo audit: RHS pointer lacks physical coordinates");
      const double expected=owner[6*pos->second+(magnetic ? 3 : 0)+entry.component];
      const double delta=FS::SampleRhsScalar(entry)-expected;
      error[magnetic ? 1 : 0]=std::max(error[magnetic ? 1 : 0],std::abs(delta));
      rhsError+=entry.coeff*delta;
    };
    for (const auto& e:row->support_center_vector) check(e,true);
    for (const auto& e:row->support_corner_vector) check(e,false);
    error[2]=std::max(error[2],std::abs(rhsError));
  }
  MPI_Allreduce(MPI_IN_PLACE,error,3,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  if (!PIC::ThisThread) std::printf("FO_TRANSPORT_HALO_V1 %.17g %.17g %.17g\n",error[0],error[1],error[2]);
}
}
