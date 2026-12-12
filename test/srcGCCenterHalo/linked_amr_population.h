#pragma once

namespace LinkedAMRPopulation {
namespace PB=PIC::ParticleBuffer;
namespace Policy=PIC::FieldSolver::Electromagnetic::ECSIM::AMRPolicies;

// Fixed 8^3 cube with the low octant refined dyadically. The sources are
// coarse face layers 1 and 2, a coarse cell beyond the collar, a fine
// cell, and a coarse corner. The last point catches a face-only collar.
// Every populated cell has one unit-weight marker of the same species
// and velocity. The owned-cell observation uses the public particle lists.
inline void Run(const char* path,bool mixed) {
  for(int s=0;s<PIC::nTotalSpecies;++s) PIC::GYROKINETIC::SetGuidingCenterSpecies(s,false);
  Policy::ConfigureFromFile(path);
  constexpr int sites=5, moments=19;
  const std::array<std::array<double,3>,sites> locations{{
    {4.375,1.375,1.375},{5.375,1.375,1.375},{6.375,1.375,1.375},
    {1.375,1.375,1.375},{4.375,4.375,4.375}}};
  double velocity[]{.25,.125,0.};
  const int active=Policy::PresplitEnabled() && mixed ? 1 : 0;
  const int selected[]{active,active,0,0,active};
  const int species=0;
  std::array<long*,sites> heads{};
  PIC::FieldSolver::Electromagnetic::ECSIM::DoDivECorrection=false;
  for(int a=0;a<sites;++a) {
    auto x=locations[a];
    auto* owner=PIC::Mesh::mesh->findTreeNode(x.data());
    if (!owner) Fail("AMR population fixture could not locate launch");
    const double h=(owner->xmax[0]-owner->xmin[0])/4.;
    if (h!=(mixed && a==3 ? .5 : 1.)) Fail("AMR population launch requires its frozen coarse/fine geometry");
    if (owner->Thread!=PIC::ThisThread) continue;
    owner->block->SetLocalParticleWeight(2.,species);
    int i,j,k;
    if (PIC::Mesh::mesh->FindCellIndex(x.data(),i,j,k,owner,false)<0) Fail("AMR population missing launch cell");
    heads[a]=&owner->block->FirstCellParticleTable[i+4*(j+4*k)];
    long marker=PB::GetNewParticle(*heads[a]);
    auto* data=PB::GetParticleDataPointer(marker);
    PB::SetI(species,data);
    PB::SetX(x.data(),data);
    PB::SetV(velocity,data);
    PB::SetIndividualStatWeightCorrection(1.,data);
  }

  auto observe=[&] {
    std::array<double,sites*moments> result{};
    for(int a=0;a<sites;++a) if (heads[a]) {
      const auto& start=locations[a];
      auto* site=result.data()+a*moments;
      const double h=mixed && a==3 ? .5 : 1.;
      for(long p=*heads[a];p!=-1;p=PB::GetNext(p)) {
        auto* data=PB::GetParticleDataPointer(p);
        double x[3],v[3];
        PB::GetX(x,data);
        PB::GetV(v,data);
        if (PB::GetI(data)!=species || x[1]!=start[1] || x[2]!=start[2])
          Fail("AMR population changed species or transverse coordinates");
        const double number=2*PB::GetIndividualStatWeightCorrection(data);
        site[0]+=1;
        site[1]+=number;
        site[2]+=number*x[0];
        site[3]+=number*(x[0]-start[0])*(x[0]-start[0]);
        for(int d=0;d<3;++d) site[4+d]+=number*v[d];
        site[7]+=.5*number*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
        // Between knots, each of the eight tensor-corner weights is
        // independently conserved. Also score the two one-dimensional
        // centre weights in the direction that is actually displaced.
        double t[3];
        for(int d=0;d<3;++d) t[d]=x[d]/h-std::floor(start[d]/h);
        for(unsigned node=0;node<8;++node) {
          double shape=1.;
          for(int d=0;d<3;++d) shape*=node&(1u<<d) ? t[d] : 1-t[d];
          site[8+node]+=number*shape;
        }
        const double right=x[0]/h-.5-std::floor(start[0]/h-.5);
        site[16]+=number*right;
        site[17]+=number*(1-right);
        site[18]+=number*t[0]*t[0]; // a shape product can change under splitting
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,result.data(),result.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    return result;
  };
  const auto initial=observe();
  for(int step=0;step<4;++step) {
    Policy::AfterExchange();
    const auto current=observe();
    for (int a=0;a<sites;++a) {
      const int expected=selected[a] ? 1<<std::min(3,step+1) : 1;
      const int offset=a*moments;
      if (current[offset]!=expected) Fail("AMR population count differs from frozen geometry and target");
      for(int j=1;j<18;++j) if(j!=3 && current[offset+j]!=initial[offset+j])
        Fail("AMR population violated an exact dyadic moment or CIC weight");
      if ((current[offset+3]>0)!=bool(selected[a]) ||
          (current[offset+18]>initial[offset+18])!=bool(selected[a]))
        Fail("AMR population failed to separate children or altered an excluded cell");
      if (step==0 && selected[a] && (current[offset+3]!=1./128 || current[offset+18]-initial[offset+18]!=1./128))
        Fail("AMR population split distance or response variance differs from the analytic value");
    }
  }
  if(!PIC::ThisThread) std::printf("FO_AMR_POPULATION_VALIDATED mixed=%d selected=%d steps=4\n",mixed,3*active);
}
}
