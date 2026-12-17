// Verify the production mixed-level velocity filter's geometry detection
// and trilinear ghost extension before launching the linked MPI wind.
#include <mpi.h>
#include <iostream>
#include <memory>
#include <stdexcept>

// The standalone geometry control converts AMPS's diagnostic overload
// into an exception. It does not enter the MPI timestep or source path.
[[noreturn]] inline void exit(int,const char*,const char* message) {
  throw std::runtime_error(message);
}
#define MPI_GLOBAL_COMMUNICATOR MPI_COMM_WORLD
namespace PIC { inline int ThisThread=0; }

#include "compatible_field_gather.h"
#include "composite_nodal.h"

namespace N=PIC::FieldSolver::Electromagnetic::ECSIM::CompositeNodal;
namespace P=LinkedCochainParticleWork;
using Vec=N::Vector;
using N::Values;
using Catalogue=std::vector<N::Leaf>;

void Check(bool valid,const char* message) {
  if(!valid) throw std::runtime_error(message);
}
#include "composite_nodal_drift.h"

Catalogue Leaves(int end,int start,int patchWidth,bool hole=false) {
  Catalogue result;
  for(int k=0;k<end;k+=2) for(int j=0;j<end;j+=2) for(int i=0;i<end;i+=2) {
    const N::Point lower{i,j,k};
    const bool refined=(!hole || lower!=N::Point{start+2,start+2,start+2}) &&
        std::all_of(lower.begin(),lower.end(),[&](int q){return q>=start && q<start+patchWidth;});
    if(refined) {
      for(unsigned corner=0;corner<8;++corner)
        result.push_back({N::Corner({lower,1},corner),1});
    } else result.push_back({lower,2});
  }
  return result;
}

int main() {
  // Compare the old half-box chart with the detected geometry on a
  // nonuniform input. The arithmetic order of all 15 directional sweeps
  // must be unchanged for the original domain.
  const auto original=Leaves(16,4,8);
  const N::Operator mesh(original,.125,2);
  const Vec exterior{.25,-.125,.0625};
  Values velocity(mesh.volume.size());
  for(std::size_t i=0;i<velocity.size();++i) velocity[i]=double(i%17)/32;
  auto legacy=velocity;
  MixedVelocity(mesh,original,16,exterior,MixedVelocity::Patch{4,8}).Apply(legacy);
  MixedVelocity(mesh,original,16,exterior).Apply(velocity);
  Check(legacy==velocity,"original velocity filter arithmetic changed");
  std::cout<<"PASS original half-box chart\n";

  // Keep the patch and mesh spacing fixed while doubling the exterior.
  // Constant flow must be preserved on every master, and affine ghosts
  // at the fine boundary use exactly the coarse trilinear extension.
  const auto enlarged=Leaves(32,12,8);
  const N::Operator doubled(enlarged,.125,2);
  MixedVelocity filter(doubled,enlarged,32,exterior);
  const auto affine=[](const N::Point& p) {
    return Vec{p[0]/32.+p[1]/16.,p[2]/16.-p[0]/32.,p[1]/16.};
  };
  for(const auto& p:doubled.nodes) {
    if(p[0]%2==0 && p[1]%2==0 && p[2]%2==0)
      filter.coarse.value[filter.coarse.Key(p)]=affine(p);
  }
  const N::Point ghost{11,15,13};
  Check(filter.FromCoarse(ghost)==affine(ghost),"affine fine ghost mismatch");
  Values constant(doubled.volume.size());
  for(std::size_t i=0;i<constant.size();++i) constant[i]=exterior[i%3];
  auto expected=constant;
  filter.Apply(constant);
  Check(expected==constant,"increased clearance changed a uniform flow");
  Check(filter.fine.first==12 && filter.fine.cells==8,"wrong translated fine chart");
  std::cout<<"PASS doubled box with fixed patch\n";

  for(const Catalogue& invalid:{Leaves(32,10,8),Leaves(32,12,8,true)}) {
    bool refused=false;
    try {
      const N::Operator chart(invalid,.125,2);
      MixedVelocity reject(chart,invalid,32,exterior);
    } catch(const std::runtime_error& error) {
      refused=std::string(error.what())=="ECSIM_COMPOSITE_NODAL_DRIFT_REQUIRES_CENTRAL_2_TO_1_PATCH";
    }
    Check(refused,"unsupported refinement was accepted");
  }
  std::cout<<"PASS shifted and incomplete patch refusals\n";
}
