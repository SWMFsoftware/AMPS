#pragma once
#include "ecsim/gauss_relocation.h"

// Prescribed geometry and ownership card. Endpoints are manufactured to
// straddle a particle bin by 1/256 on each side, below the 1/64 cell limit.
// The AMPS mesh partitions these cells itself. Each marker has an exact,
// unique parallel velocity encoding its ID, independent of allocator order
// and MPI layout. Frozen spectators and the weak form of the correction
// are independently exercised by the Gauss projection card.
namespace FullOrbitGaussRelocation {
using namespace ApplicationScreen;
namespace GR=FS::GaussRelocation;
using Domain=FullOrbitSparse::DiagnosticDomain;
struct Expected { Vec x; int id; };
}
#include "fo_gauss_relocation_solve.h"
#include "fo_gauss_relocation_admission.h"
#include "fo_sphere_reflection.h"
namespace FullOrbitGaussRelocation {

inline int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==4,"usage: --fo-gauss-relocation MODE electron|ion (see FO_GAUSS_RELOCATION.md)");
  const std::string mode=argv[2],name=argv[3];
  const bool boundedSolve=mode=="face-solve" || mode=="sphere-solve" || mode=="frozen";
  const bool admission=AdmissionFixture(mode),reflection=FullOrbitSphereReflection::Select(mode);
  Check((reflection || admission || boundedSolve || mode=="periodic" || mode=="face" || mode=="sphere") && periodicScreen==(mode=="periodic") &&
        (name=="electron" || name=="ion"),"Gauss relocation: unknown configuration");
  if(FullOrbitSphereReflection::VaryingWeights(mode)) FS::SphereParticleBoundary::Select(FS::SphereParticleBoundary::Policy::Ambipolar);
  FullOrbitSparse::Initialize("rest",periodicScreen ? Index{8,8,8}:Index{16,16,16},1.,reflection ? 32. : .25,
    periodicScreen ? Domain::Periodic : (admission || mode=="face" || mode=="face-solve") ? Domain::PinnedFace : Domain::PinnedFaceAndSphere,
    mode=="reflect-kick" ? +[](){b0=0.;electric[1]=25./262144.;SetFields();} :
    reflection ? +[](){b0=0.;SetFields();}:SetFields,reflection ? 1.:1./16);
  int s=species[name=="electron" ? 0:1];
  if (reflection) return FullOrbitSphereReflection::Run(mode,s);
  const auto units=FS::Units::ParticleChargeMass(s);
  GR::Sphere body{sphereCenter,sphereRadius};
  const GR::Sphere* sphere=mode=="sphere" ? &body : nullptr;

  // This second build deliberately selects block-local weights. Offset
  // neighbours receive different bases in a cyclic sequence of powers of
  // two. Thus copying an individual correction directly changes q*w, which
  // the post-exchange density, current and matrix checks all detect.
  if (_SIMULATION_PARTICLE_WEIGHT_MODE_==_SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_) {
    for (int n=0;n<PIC::DomainBlockDecomposition::nLocalBlocks;++n) {
      auto* b=PIC::DomainBlockDecomposition::BlockTable[n];
      if (!b->block) continue;
      int label=0;
      for (int d=0;d<3;++d) label+=int(std::llround(b->xmin[d]/blockCells[d]));
      for (int sp:species) b->block->SetLocalParticleWeight(std::ldexp(1.,(label%3+3)%3),sp);
    }
  }
  if (admission) return CheckAdmission(mode,s);
  if (boundedSolve) return SolveBounded(mode,s);
  GR::Layout layout;
  layout.Initialize(PIC::nTotalSpecies);
  std::vector<GR::Request> moves;
  std::vector<Expected> expected;
  int protectedCount=0;
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index& c) {
    for (int axis=0;axis<3;++axis) {
      if (!periodicScreen && (std::min({c[0],c[1],c[2]})<1 || c[0]>=cells[0]-2 || c[1]>=cells[1]-2 || c[2]>=cells[2]-2)) continue;
      Vec x{c[0]+.75,c[1]+.75,c[2]+.75};
      x[axis]=c[axis]+1.-1./256;
      Vec end=x; end[axis]+=1./128;
      if (sphere && (layout.ProtectedMarker(x,*sphere) || layout.ProtectedMarker(end,*sphere))) {++protectedCount;continue;}
      const int id=3*CellID(c)+axis;
      Vec velocity{0.,0.,(id+1.)/65536};
      double correction=2./block->block->GetLocalParticleWeight(s);
      long ptr=PB::InitiateParticle(x.data(),velocity.data(),&correction,&s,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
      moves.push_back({ptr,block,i+blockCells[0]*(j+blockCells[1]*k),end});
      if (periodicScreen && end[axis]>=cells[axis]) end[axis]-=cells[axis];
      expected.push_back({end,id});
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,&protectedCount,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(!sphere || protectedCount>0,"Gauss relocation: empty protected control");

  // Give just the last participant an impossible destination. Other ranks
  // still own valid proposed crossings. Check every live coordinate and
  // list after the rejected collective; no rank has entered Commit.
  Check(!moves.empty(),"Gauss relocation: rank without fixture moves");
  auto bad=moves;
  if (PIC::ThisThread==PIC::nTotalThreads-1) bad.front().endpoint[0]=3.*cells[0];
  const auto denied=GR::Preflight(layout,bad,sphere);
  Check(denied.status==(periodicScreen ? GR::Status::Unroutable : GR::Status::Outside) && denied.routes.empty(),
        "Gauss relocation: invalid destination reason or partial preflight");
  for (const auto& m:moves) {
    Vec x; PB::GetX(x.data(),PB::GetParticleDataPointer(m.particle));
    int i,j,k;
    Check(PIC::Mesh::mesh->FindCellIndex(x.data(),i,j,k,m.origin,false)>=0 &&
      i+blockCells[0]*(j+blockCells[1]*k)==m.originalCell,"Gauss relocation: refused owner changed");
    bool matched=false;
    for (long p=m.origin->block->FirstCellParticleTable[m.originalCell];p>=0;p=PB::GetNext(p)) if (p==m.particle) matched=true;
    const int axis=(int(PB::GetV(m.particle)[2]*65536)-1)%3;
    Vec original=m.endpoint; original[axis]-=1./128;
    Check(matched && x==original,"Gauss relocation: atomic refusal did not preserve marker");
  }

  // Independent closed geometry controls for the registered physical body.
  // Use an actual live test marker for each attempted transaction, then
  // remove only that fixture marker before building the transport oracle.
  if (sphere) {
    for (int control=0;control<3;++control) {
      Vec x=sphereCenter;
      x[0]-=1./256;
      x[1]+=sphereRadius+(control==0 ? 0. : control==1 ? -1./1048576 : .25);
      Vec end=x;end[0]+=1./128;
      auto* node=PIC::Mesh::mesh->findTreeNode(x.data());
      std::vector<GR::Request> single;
      if (node->Thread==PIC::ThisThread) {
        Vec v{}; int i,j,k; double w=1.;
        Check(PIC::Mesh::mesh->FindCellIndex(x.data(),i,j,k,node,false)>=0,"Gauss relocation: sphere launch lost");
        long p=PB::InitiateParticle(x.data(),v.data(),&w,&s,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
        single.push_back({p,node,i+blockCells[0]*(j+blockCells[1]*k),end});
        Check(DistanceSquared(x.data())>sphereRadius*sphereRadius && DistanceSquared(end.data())>sphereRadius*sphereRadius,
              "Gauss relocation: geometry endpoints must be exterior");
      }
      const auto refused=GR::Preflight(layout,single,sphere);
      Check(refused.status==(control<2 ? GR::Status::TouchesBody : GR::Status::ProtectedSupport),
            "Gauss relocation: missing chord/tangent/protected-cell refusal");
      // Retaining impact charge permits exterior support here, while the
      // solid geometry must still veto both the tangent and the chord.
      auto retained=GR::Preflight(layout,single,sphere,false);
      Check(retained.status==(control<2 ? GR::Status::TouchesBody : GR::Status::Ready),
            "Gauss relocation: reservoir lost body geometry or froze exterior support");
      if (control==2) GR::Commit(retained);
      if (!single.empty()) {
        // This short tangential move stays inside the same owner and bin.
        Vec actual;PB::GetX(actual.data(),single[0].particle);
        Check(actual==(control==2 ? end:x),"Gauss relocation: wrong reservoir endpoint");
        PB::DeleteParticle(single[0].particle,node->block->FirstCellParticleTable[single[0].originalCell]);
      }
    }
  }

  auto tx=GR::Preflight(layout,moves,sphere);
  Check(tx.status==GR::Status::Ready,"Gauss relocation: unexpected positive-control preflight refusal");
  // Count the final physical owner rather than only the owner of the image.
  int routes[5]{}; // same rank, another rank, local wrap, remote wrap, unequal base
  for (const auto& r:tx.routes) {
    const bool remote=r.physicalBlock->Thread!=PIC::ThisThread;
    ++routes[remote];
    if (r.wrapped) ++routes[2+remote];
    routes[4]+=r.correction!=PB::GetIndividualStatWeightCorrection(r.move.particle);
  }
  MPI_Allreduce(MPI_IN_PLACE,routes,5,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  Check(routes[0]>0 && (PIC::nTotalThreads==1 || routes[1]>0) &&
    (!periodicScreen || (routes[2]+routes[3]>0 && (PIC::nTotalThreads==1 || routes[3]>0))) &&
    (_SIMULATION_PARTICLE_WEIGHT_MODE_!=_SPECIES_DEPENDENT_LOCAL_PARTICLE_WEIGHT_ || routes[4]>0),
    "Gauss relocation: intended MPI, wrap or unequal-weight route missing");

  if (PIC::nTotalThreads>1) {
    // Reuse a valid, sub-cap crossing and perturb only the sender's
    // authoritative send-map entry during preflight. Thus a missing route
    // is tested without manufacturing a long displacement or touching
    // live state. Restore the MPI contract before any exchange is entered.
    int peer=-1;
    for (const auto& r:tx.routes) if (r.sendBlock->Thread!=PIC::ThisThread) {peer=r.sendBlock->Thread;break;}
    int sender=peer>=0 ? PIC::ThisThread : PIC::nTotalThreads;
    MPI_Allreduce(MPI_IN_PLACE,&sender,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    Check(sender<PIC::nTotalThreads,"Gauss relocation: missing remote send-list control");
    if (sender==PIC::ThisThread) PIC::Mesh::mesh->ParallelSendRecvMap[sender][peer]=false;
    const auto missing=GR::Preflight(layout,moves,sphere);
    if (sender==PIC::ThisThread) PIC::Mesh::mesh->ParallelSendRecvMap[sender][peer]=true;
    Check(missing.status==GR::Status::Unroutable && missing.routes.empty(),
          "Gauss relocation: sender with disabled rank-pair route admitted");
  }
  GR::Commit(tx);
  // Input ID and destination are independent of the production exchange's
  // route. For sparse population verification, the maximum possible ID
  // supplies a global ledger with an expected multiplicity of zero or one.
  const size_t slots=3*CellCount();
  std::vector<int> before(slots),seen(slots);
  std::vector<double> dest(3*slots),rho(CellCount()),jz(CellCount()),masszz(CellCount());
  for (const auto& e:expected) {
    before[e.id]=1;
    for (int d=0;d<3;++d) dest[3*e.id+d]=e.x[d];
    // Compare all centres and corners against tensor-product hats. Both the
    // translated and untranslated paths must publish exactly one particle.
    for (int centring=0;centring<=1;++centring) {
      Index base; Vec f;
      for (int d=0;d<3;++d) {double u=e.x[d]-.5*centring;base[d]=int(std::floor(u));f[d]=u-base[d];}
      for (int t=0;t<8;++t) {
        Index c=base; double shape=1.;
        for (int d=0;d<3;++d) {const int off=(t>>d)&1;c[d]+=off;shape*=off ? f[d] : 1.-f[d];}
        const int bin=CellID(c);
        if (centring) rho[bin]+=2*units.qGaussian*shape;
        else {
          jz[bin]+=2*units.qGaussian*(e.id+1.)/65536*shape;
          // A uniform parallel test E gives delta v_z=q*dt*E/(2m).
          // Sum each M_zz row over its columns to apply E_z=1 everywhere.
          masszz[bin]+=2*units.qGaussian*units.qGaussian*dt/(2*units.mGaussian)*shape;
        }
      }
    }
  }
  MPI_Allreduce(MPI_IN_PLACE,before.data(),slots,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  for (auto* f:{&dest,&rho,&jz,&masszz}) MPI_Allreduce(MPI_IN_PLACE,f->data(),f->size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  FS::ComputeNetCharge(false);
  FS::UpdateJMassMatrix();
  // First-call assembly initializes the production row-to-storage lookup.
  // Reading its static zero-initialized indices earlier would score the
  // same M_xx entry 27 times instead of the 27 M_zz coefficients.
  FS::BuildMatrix();
  Check(FS::initMassMatrixOffsetTable,"Gauss relocation: matrix offset table unavailable");
  double err[3]{};
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& cell) {
    const int id=CellID(cell),bin=i+blockCells[0]*(j+blockCells[1]*k);
    long prev=-1;
    for (long p=b->block->FirstCellParticleTable[bin];p>=0;p=PB::GetNext(p)) {
      Vec x,v; PB::GetX(x.data(),p); PB::GetV(v.data(),p);
      const int tag=int(v[2]*65536)-1;
      Check(tag>=0 && tag<int(slots) && v==Vec{0,0,(tag+1.)/65536} && PB::GetI(p)==s &&
            prev==PB::GetPrev(p),"Gauss relocation: particle links, identity, species or velocity changed");
      ++seen[tag]; prev=p;
      for (int d=0;d<3;++d) Check(x[d]==dest[3*tag+d] && int(std::floor(x[d]))==cell[d],
        "Gauss relocation: marker is in the wrong cell or was translated twice");
      Check(b->block->GetLocalParticleWeight(s)*PB::GetIndividualStatWeightCorrection(p)==2.,
            "Gauss relocation: changed represented weight");
    }
    const double* f=Corner(b,i,j,k);
    double matrixSum=0;
    for (int a=0;a<27;++a) matrixSum+=f[FS::MassMatrixOffsetIndex+FS::MassMatrixOffsetTable[2][54+a]];
    const double liveRho=Centre(b,i,j,k)[FS::netChargeNewIndex];
    Check(std::isfinite(liveRho) && std::isfinite(f[FS::JzOffsetIndex]) && std::isfinite(matrixSum),
          "Gauss relocation: nonfinite live density, current or matrix row");
    err[0]=std::max(err[0],std::abs(liveRho-rho[id]));
    err[1]=std::max(err[1],std::abs(f[FS::JzOffsetIndex]-jz[id]));
    err[2]=std::max(err[2],std::abs(matrixSum-masszz[id]));
  });
  MPI_Allreduce(MPI_IN_PLACE,seen.data(),slots,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,err,3,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(before==seen && sphereHits[0]==0 && sphereHits[1]==0,"Gauss relocation: missing marker, duplicate or numerical impact");
  long long physicalHits[2]{};
  if (sphere) {
    // Ordinary mover control starts just outside the north pole with v||B.
    // E=0 and the magnetic force has no parallel component. The displacement
    // over dt=1/4 is -1/128, crossing the surface from +1/256 outside it.
    Vec x=sphereCenter,v{0.,0.,-1./32};x[2]+=sphereRadius+1./256;
    auto* node=PIC::Mesh::mesh->findTreeNode(x.data());
    if (node->Thread==PIC::ThisThread) {
      double weight=1.;
      PB::InitiateParticle(x.data(),v.data(),&weight,&s,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,node);
    }
    PIC::Mover::MoveParticles();
    MPI_Allreduce(sphereHits,physicalHits,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    Check(physicalHits[0]+physicalHits[1]==1 && physicalHits[name=="electron" ? 0:1]==1,
          "Gauss relocation: physical mover did not absorb exactly the intended particle");
  }
  if (!PIC::ThisThread) std::printf("FO_GAUSS_RELOCATION %s %s ranks=%d local=%d remote=%d localWrap=%d remoteWrap=%d reweighted=%d protected=%d physicalHits=%lld rho=%.17g j=%.17g M=%.17g\n",
    mode.c_str(),name.c_str(),PIC::nTotalThreads,routes[0],routes[1],routes[2],routes[3],routes[4],protectedCount,physicalHits[0]+physicalHits[1],err[0],err[1],err[2]);
  for (double e:err) Check(std::isfinite(e) && e<=2.e-11,"Gauss relocation: density/current/mass exceeds frozen fixture bound");
  MPI_Finalize();
  return 0;
}
} // namespace FullOrbitGaussRelocation
