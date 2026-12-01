// Linked periodic ECSIM witness. Included from the existing GCV-02 driver.
// Only initialization writes field data. The ECSIM solve updates B and E
// and carries out both periodic-image and subdomain-boundary exchanges.
template<class Visitor>
void ForAllocatedLeaf(Block* node, const Visitor& visit) {
  if (node->lastBranchFlag()==_BOTTOM_BRANCH_TREE_) {
    if (node->block) visit(node, Origin(node));
    return;
  }
  for (auto* child : node->downNode) if (child) ForAllocatedLeaf(child, visit);
}

using Corner = PIC::Mesh::cDataCornerNode;

double* Electric(Corner* corner, int offset) {
  return reinterpret_cast<double*>(corner->GetAssociatedDataBufferPointer()
      + PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset + offset);
}

void InitializeRefreshFixture() {
  // Periodic triangular spatial profile in x. B_z(x) is divergence free,
  // E_y(x) drives a nonzero Faraday update, and E_x and E_z vanish.
  // Values and positions are dyadic in NORM. Seed all accessible copies
  // exactly once so a later mismatch is caused by the field update path.
  constexpr int profile[side]{0,1,2,3,4,3,2,1};
  ForAllocatedLeaf(PIC::Mesh::mesh->rootTree, [&](Block* node, const Index& origin) {
    for (int k=-1;k<=block_side;++k)
      for (int j=-1;j<=block_side;++j)
        for (int i=-1;i<=block_side;++i) {
          const double wave=profile[((origin[0]+i)%side+side)%side]/128.0;
          auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
          if (center) {
            const double value[3]{0.0,0.0,1.0+wave};
            for (const int offset : {Solver::CurrentBOffset,Solver::PrevBOffset})
              std::copy_n(value,3,Magnetic(center,offset));
          }
          auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
          if (corner) {
            const double value[3]{0.0,wave,0.0};
            for (const int offset : {Solver::CurrentEOffset,Solver::OffsetE_HalfTimeStep})
              std::copy_n(value,3,Electric(corner,offset));
          }
        }
  });
}

void WriteVector(FILE* output,const double* v,int n=3) {
  for (int i=0;i<n;++i) std::fprintf(output," %a",v[i]);
}

void RecordRefreshFixture(FILE* output,int step) {
  ForAllocatedLeaf(PIC::Mesh::mesh->rootTree,[&](Block* node,const Index& origin) {
    for (int k=0;k<block_side;++k)
      for (int j=0;j<block_side;++j)
        for (int i=0;i<block_side;++i) {
          auto* center=Cell(node,i,j,k);
          auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
          if (!corner) Fail("field refresh witness missing a lower corner");
          std::fprintf(output,"F %d %d %d %d %d %d %d %d %d",step,node->Thread,Physical(node),
              origin[0],origin[1],origin[2],i,j,k);
          WriteVector(output,Magnetic(center,Solver::PrevBOffset));
          WriteVector(output,Magnetic(center,Solver::CurrentBOffset));
          WriteVector(output,Electric(corner,Solver::OffsetE_HalfTimeStep));
          WriteVector(output,Electric(corner,Solver::CurrentEOffset));
          WriteVector(output,Electric(corner,Solver::OffsetE_DepositSnapshot));
          std::fputc('\n',output);

          // The complete 27-centre stencil is inside this block. A marker
          // whose predictor lands here will use this production B/grad B
          // gather before its particle record changes MPI owner.
          if (std::min({i,j,k})<1 || std::max({i,j,k})>block_side-2) continue;
          double x[3]{origin[0]+i+0.25,origin[1]+j+0.25,origin[2]+k+0.25};
          double b[3],grad[3][3];
          std::fprintf(output,"G %d %d %d %d %d %d %d %d %d",step,node->Thread,Physical(node),
              origin[0],origin[1],origin[2],i,j,k);
          for (const int offset : {Solver::PrevBOffset,Solver::CurrentBOffset}) {
            Solver::GetGCMagneticFieldAndGradient(b,grad,x,node,offset);
            WriteVector(output,b);
            for (const auto& row : grad) WriteVector(output,row);
          }
          std::fputc('\n',output);
        }
  });
}

// These values are specific to the reading rank and the raw (unwrapped)
// coordinate, so copying a whole node across either exchange would change
// them. Only the field slices are expected to move. The vacuum fixture has
// no particle terms that depend on the slightly perturbed centre measures.
double Sentinel(Index origin,int i,int j,int k) {
  return 1+PIC::ThisThread*4096+(origin[0]+i+4)+16*(origin[1]+j+4)+256*(origin[2]+k+4);
}

void CheckSentinels(bool initialize) {
  ForAllocatedLeaf(PIC::Mesh::mesh->rootTree,[&](Block* node,const Index& origin) {
    for (int k=0;k<block_side;++k)
      for (int j=0;j<block_side;++j)
        for (int i=0;i<block_side;++i) {
          auto* center=Cell(node,i,j,k);
          auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
          const double witness=Sentinel(origin,i,j,k);
          auto* scratch=Values(center);
          auto* aux=reinterpret_cast<double*>(corner->GetAssociatedDataBufferPointer()+corner_sentinel_offset);
          const double measure=1.0+std::ldexp(witness,-30);
          if (initialize) {
            std::fill_n(scratch,6,witness);
            *aux=-witness;
            center->Measure=measure;
          }
          else if (*aux!=-witness || center->Measure!=measure ||
              !std::all_of(scratch,scratch+6,[&](double value) {return value==witness;})) {
            Fail("FieldOnlyPayloadSentinelChanged");
          }
        }
  });
}

#ifdef AMPS_GC_PERIODIC_MARKER_WITNESS
#include "periodic_marker_witness.h"
#endif

void RunRefreshFixture(FILE* output) {
#ifdef AMPS_GC_PERIODIC_MARKER_WITNESS
  if (const char* scenario=std::getenv("AMPS_GC_PERIODIC_MARKER_WITNESS")) {
    PeriodicMarkerWitness::Run(output,scenario);
    return;
  }
#endif
  if (!periodic || si) Fail("field refresh witness requires the periodic NORM build");
  InitializeRefreshFixture();
  CheckSentinels(true);
  RecordRefreshFixture(output,0);
  const bool negative=std::getenv("AMPS_CHECK_FULL_VECTOR_NEGATIVE")!=nullptr;
  for (int step=1;step<=3;++step) {
    Solver::UpdateJMassMatrix();
    Solver::TimeStep();
    if (negative) PIC::Parallel::UpdateGhostBlockData();
    CheckSentinels(false);
    RecordRefreshFixture(output,step);
  }
}
