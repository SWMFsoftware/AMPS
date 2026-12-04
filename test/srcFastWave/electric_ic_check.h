#pragma once

#include <array>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace FastWaveIC {
namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace Periodic=PIC::BC::ExternalBoundary::Periodic;
using Block=cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>;
using Corner=PIC::Mesh::cDataCornerNode;
constexpr int nx=_BLOCK_CELLS_X_,ny=_BLOCK_CELLS_Y_,nz=_BLOCK_CELLS_Z_,count=nx*ny*nz;

// Only allocated lower corners of a physical block are periodic solver
// unknowns. The exchange maps exactly the same half-open indices from a
// real block to its image. High faces and other allocated ghost slots can
// be aliases or unrelated storage; including them would test a different
// exchange contract. Every rank has the same AMPS tree and block-pair map.
struct Witness {
  std::unordered_map<Block*,int> base;
  struct Sample { Corner* node; int key; bool remote; };
  std::vector<Sample> owners,images;
  std::unordered_set<Corner*> owner_buffers,image_buffers,remote_buffers;

  void number_leaves(Block* b) {
    if (b->lastBranchFlag()!=_BOTTOM_BRANCH_TREE_) {
      for (auto* child:b->downNode) if (child) number_leaves(child);
    } else if (!b->IsGhostNodeFlag && b->IsUsedInCalculationFlag) {
      const int first=int(base.size())*count;
      base.emplace(b,first);
    }
  }

  void collect(Block* local,Block* real,bool image) {
    if (local->Thread!=PIC::ThisThread) return;
    if (!local->block) exit(__LINE__,__FILE__,"fast-wave IC: missing local block");
    const int first=base.at(real);
    const bool remote=local->Thread!=real->Thread;
    for (int k=0;k<nz;++k) for (int j=0;j<ny;++j) for (int i=0;i<nx;++i) {
      auto* n=local->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
      if (!n) {
        if (!image) exit(__LINE__,__FILE__,"fast-wave IC: missing physical corner");
        continue;
      }
      const int key=first+i+nx*(j+ny*k);
      (image?images:owners).push_back({n,key,remote});
      (image?image_buffers:owner_buffers).insert(n);
      if (remote) remote_buffers.insert(n);
    }
  }

  static double& field(Corner* n,int slot) {
    const int component[]={FS::ExOffsetIndex,FS::EyOffsetIndex,FS::EzOffsetIndex};
    char* p=n->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
    return reinterpret_cast<double*>(p+(slot<3 ? FS::CurrentEOffset : FS::OffsetE_HalfTimeStep))[component[slot%3]];
  }

  void prefill() {
    if (_PIC_BC__PERIODIC_MODE_!=_PIC_BC__PERIODIC_MODE_ON_ || PIC::CPLR::FLUID::IsRestart)
      exit(__LINE__,__FILE__,"fast-wave IC: expected a periodic non-restart launch");
    number_leaves(PIC::Mesh::mesh->rootTree);
    for (const auto& b:base) collect(b.first,b.first,false);
    for (int p=0;p<Periodic::BlockPairTableLength;++p) {
      const auto& pair=Periodic::BlockPairTable[p];
      collect(pair.GhostBlock,pair.RealBlock,true);
    }
    // Use one poison per component and time level, and write once per
    // distinct buffer. The old triple-Ex initialization leaves 22 and 23.
    auto buffers=owner_buffers;
    buffers.insert(image_buffers.begin(),image_buffers.end());
    for (Corner* n:buffers) for (int s=0;s<6;++s) field(n,s)=(s<3 ? 11 : 21)+s%3;
  }

  void verify() const {
    // For physical key g and electric slot s the two independent targets
    // are E_owner[g,s]=0 and E_image[g,s]=E_owner[g,s]. An image can copy
    // a poisoned value correctly, so both equalities must be checked.
    // The unique-owner visit count makes the MPI sum an unambiguous lookup
    // across ranks. Exact comparison is appropriate for a copied zero.
    const int size=int(base.size())*count;
    std::vector<int> visits(size);
    std::vector<double> reference(6*size);
    long bad[12]{};
    for (const auto& sample:owners) {
      ++visits[sample.key];
      for (int s=0;s<6;++s) {
        const double value=field(sample.node,s);
        reference[6*sample.key+s]=value;
        if (value!=0.) ++bad[s];
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,visits.data(),size,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,reference.data(),6*size,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (size==0 || std::any_of(visits.begin(),visits.end(),[](int v){return v!=1;}))
      exit(__LINE__,__FILE__,"fast-wave IC: expected one owner per unknown");
    for (const auto& image:images) for (int s=0;s<6;++s)
      if (field(image.node,s)!=reference[6*image.key+s]) ++bad[6+s];
    MPI_Allreduce(MPI_IN_PLACE,bad,12,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    long aliases=0;
    for (auto* p:image_buffers) if (owner_buffers.count(p)) ++aliases;
    long stats[]={long(owners.size()),long(images.size()),long(image_buffers.size()),aliases,long(remote_buffers.size())};
    MPI_Allreduce(MPI_IN_PLACE,stats,5,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if (!PIC::ThisThread) {
      std::printf("FO_FASTWAVE_IC_V1 owners=%ld image_mappings=%ld distinct_image_buffers=%ld aliases_to_owners=%ld distinct_remote_buffers=%ld owner_errors=",stats[0],stats[1],stats[2],stats[3],stats[4]);
      for (int s=0;s<6;++s) std::printf("%s%ld",s?",":"",bad[s]);
      std::printf(" image_errors=");
      for (int s=0;s<6;++s) std::printf("%s%ld",s?",":"",bad[6+s]);
      std::puts(""); std::fflush(stdout);
    }
    if (!stats[2] || (PIC::nTotalThreads>1 && !stats[4]))
      exit(__LINE__,__FILE__,"fast-wave IC: missing required periodic mappings");
    if (std::any_of(bad,bad+12,[](long n){return n!=0;}))
      exit(__LINE__,__FILE__,"fast-wave IC: incorrect electric field before the first solve");
  }
};
}
