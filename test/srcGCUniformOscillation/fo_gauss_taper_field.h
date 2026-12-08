#pragma once
#include "fo_field_projection.h"
#include <cstdint>
#include <fstream>

// Field-only sensitivity of the frozen charge-taper fixture. Its ordinary
// ECSIM solve, particle mover, exchange, and charge history stay active.
namespace FullOrbitGaussTaperField {
using namespace ApplicationScreen;

enum class Mode { Inactive, Native, Projected };
inline Mode mode=Mode::Inactive;
inline std::ofstream trace;
inline constexpr double cadence=.125;
inline int stride=0;
inline constexpr int scalarColumns=4, vectorColumns=12;
using Field=std::vector<double>;

inline bool Same(const Field& left,const Field& right) {
  return left.size()==right.size() &&
      std::memcmp(left.data(),right.data(),left.size()*sizeof(double))==0;
}

inline Field OwnerCorner(int offset) {
  Field owner(3*CellCount());
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x) {
    std::copy_n(Corner(b,i,j,k)+offset/sizeof(double),3,owner.begin()+3*CellID(x));
  });
  MPI_Allreduce(MPI_IN_PLACE,owner.data(),owner.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  return owner;
}

inline Field OwnerCentre() {
  // Attach these to cell keys, x-fastest: old/new charge density, measured
  // physical Gaussian divergence, current/previous magnetic vectors.
  Field owner(9*CellCount());
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x) {
    const auto* c=Centre(b,i,j,k);
    auto* row=owner.data()+9*CellID(x);
    row[0]=c[FS::netChargeOldIndex];
    row[1]=c[FS::netChargeNewIndex];
    row[2]=c[FS::divEIndex];
    std::copy_n(c+FS::CurrentBOffset/sizeof(double),3,row+3);
    std::copy_n(c+FS::PrevBOffset/sizeof(double),3,row+6);
  });
  MPI_Allreduce(MPI_IN_PLACE,owner.data(),owner.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  return owner;
}

inline Field LocalParticles() {
  // Preserve the order and identity of actual owner records across the
  // instantaneous field edit. The independent tagged endpoint stream
  // separately checks ownership and trajectories between timesteps.
  Field records;
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index&) {
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    for(long p=b->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
      auto* record=PB::GetParticleDataPointer(p);
      records.push_back(double(p));
      records.push_back(double(PB::GetI(record)));
      records.push_back(PB::GetIndividualStatWeightCorrection(record));
      const auto* x=PB::GetX(record);
      const auto* v=PB::GetV(record);
      records.insert(records.end(),x,x+3);
      records.insert(records.end(),v,v+3);
    }
  });
  return records;
}

inline void Publish(const Field& owner) {
  // The canonical owner field has already been collected on every rank.
  // Resolve every allocated corner replica by its integer coordinate on
  // the same torus. Assign the final value once per visited alias rather
  // than adding delta repeatedly when multiple block indices alias it.
  for(auto* b=PIC::Mesh::mesh->BranchBottomNodeList;b;b=b->nextBranchBottomNode) {
    if(!b->block) continue;
    const Index origin=BlockOrigin(b);
    for(int k=-ghostCells[2];k<=blockCells[2]+ghostCells[2];++k)
    for(int j=-ghostCells[1];j<=blockCells[1]+ghostCells[1];++j)
    for(int i=-ghostCells[0];i<=blockCells[0]+ghostCells[0];++i) {
      if(!b->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k))) continue;
      const int id=CellID({origin[0]+i,origin[1]+j,origin[2]+k});
      std::copy_n(owner.data()+3*id,3,Corner(b,i,j,k)+FS::CurrentEOffset/sizeof(double));
    }
  }
}

inline void Open() {
  if(mode==Mode::Inactive) return;
  const int side=cells[0];
  const bool meshAndTime=(side==16 && h==.5 && (dt==cadence || dt==cadence/2)) ||
      (side==32 && h==.25 && dt==cadence);
  Check(PIC::nTotalThreads==4 && periodicScreen && cells==Index{side,side,side} && meshAndTime &&
      FS::E_conv==1. && FS::B_conv==1. && FS::length_conv==1. &&
      !PIC::Mover::GetRegisteredInternalSphere() && !FS::DoDivECorrection &&
      !FS::GaussCorrection::Enabled(),"field projection: requires frozen periodic full-orbit OFF taper");
  stride=static_cast<int>(cadence/dt);
  Check(stride*dt==cadence,"field projection: cadence is not a whole number of pushes");
  if(!PIC::ThisThread) {
    trace.open("taper-field-projection.bin",std::ios::out|std::ios::binary|std::ios::trunc);
    Check(bool(trace),"field projection: cannot open field trace");
  }
  const FullOrbitFieldProjection::Lattice lattice(side,true);
  Field null(CellCount());
  const auto noop=lattice.solve(null);
  Check(noop.iterations==0 && !std::any_of(noop.increment.begin(),noop.increment.end(),[](double x){return x!=0.;}),
      "field projection: zero-input control moved the field");
  for(int k=0;k<side;++k) for(int j=0;j<side;++j) for(int i=0;i<side;++i)
    null[CellID({i,j,k})]=((i+j)%2==0) ? .75 : -.25;
  const auto checkerboard=lattice.solve(null);
  Check(checkerboard.iterations==0 && checkerboard.remaining==null &&
      !std::any_of(checkerboard.increment.begin(),checkerboard.increment.end(),[](double x){return x!=0.;}),
      "field projection: constant/checkerboard control changed the field");
  if(!PIC::ThisThread) {
    std::puts("FO_GAUSS_FIELD_NULL_CONTROLS zero=pass constant_checkerboard=pass");
    std::printf("FO_GAUSS_FIELD_CADENCE cells=%d h=%.17g dt=%.17g cadence=%.17g stride=%d\n",
        side,h,dt,cadence,stride);
  }
}

inline void Capture(std::uint64_t completed) {
  if(mode==Mode::Inactive) return;
  // This is the integer field E^n and both position charges bracketing its
  // time after the ordinary particle exchange and charge-history roll.
  // With h factored into D, the half-level Gauss residual is in E units.
  const bool projectedArm=mode==Mode::Projected;
  // Preserve the number and physical times of the interventions when the
  // particle/field timestep changes. Keep the initial zero as a no-op.
  const bool project=projectedArm && completed!=0 && completed%stride==0;
  static const FullOrbitFieldProjection::Lattice lattice(cells[0],true);
  FS::ComputeDivE();
  const auto pre=OwnerCentre(), preE=OwnerCorner(FS::CurrentEOffset);
  const auto midpoint=OwnerCorner(FS::OffsetE_HalfTimeStep);
  Field g(CellCount());
  double beforeError=0., scale=1.;
  const auto expectedD=lattice.divergence(preE);
  for(int c=0;c<CellCount();++c) {
    g[c]=expectedD[c]-2*pi*h*(pre[9*c]+pre[9*c+1]);
    beforeError=std::max(beforeError,std::abs(expectedD[c]-h*pre[9*c+2]));
    scale=std::max({scale,std::abs(g[c]),std::abs(expectedD[c])});
  }
  for(double e:preE) scale=std::max(scale,std::abs(e));
  const double tolerance=2.e-13*scale;
  Check(beforeError<=tolerance,"field projection: owner stencil disagrees before field change");

  auto postE=preE;
  auto post=pre;
  double stale=0.,certificate=0.,postError=0.;
  long double impulse=0.;
  int iterations=0;
  if(project) {
    const auto oldParticles=LocalParticles();
    // Zero-start CGLS solves D deltaE=-g in range D^T, the longitudinal
    // subspace for this periodic operator. Equal weights h^3 make this
    // the minimum discrete electric-energy-norm increment.
    const auto correction=lattice.solve(g);
    iterations=correction.iterations;
    certificate=correction.normalNorm;
    for(std::size_t j=0;j<postE.size();++j) {
      postE[j]+=correction.increment[j];
      const long double delta=static_cast<long double>(postE[j])-preE[j];
      impulse+=delta*(2*static_cast<long double>(preE[j])+delta);
    }
    impulse*=h*h*h/(8*pi);
    if(completed==static_cast<std::uint64_t>(stride)) {
      // Positive control for the stale-replica check. Measure the actual
      // production divergence on temporarily stale copies before the
      // replica publish. No field solve or particle move runs in this state.
      ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x) {
        std::copy_n(postE.data()+3*CellID(x),3,Corner(b,i,j,k)+FS::CurrentEOffset/sizeof(double));
      });
      FS::ComputeDivE();
      const auto staleCentre=OwnerCentre();
      const auto expected=lattice.divergence(postE);
      for(int c=0;c<CellCount();++c)
        stale=std::max(stale,std::abs(h*staleCentre[9*c+2]-expected[c]));
      Check(stale>100*tolerance,"field projection: stale-copy control was not resolved");
    }
    Publish(postE);
    FS::ComputeDivE();
    post=OwnerCentre();
    Check(Same(postE,OwnerCorner(FS::CurrentEOffset)) &&
        Same(midpoint,OwnerCorner(FS::OffsetE_HalfTimeStep)) &&
        Same(oldParticles,LocalParticles()),
        "field projection: failed publish or changed owner midpoint/particles");
    for(int c=0;c<CellCount();++c) {
      const int j=9*c;
      Check(std::memcmp(pre.data()+j,post.data()+j,2*sizeof(double))==0 &&
          std::memcmp(pre.data()+j+3,post.data()+j+3,6*sizeof(double))==0,
          "field projection: changed stored charge or magnetic history");
      const double actual=h*post[j+2]-2*pi*h*(post[j]+post[j+1]);
      postError=std::max(postError,std::abs(actual-correction.remaining[c]));
    }
    Check(postError<=tolerance,"field projection: failed production divergence after publish");
  }
  if(PIC::ThisThread) return;
  trace.write(reinterpret_cast<const char*>(&completed),sizeof(completed));
  for(int c=0;c<CellCount();++c) {
    const int j=9*c, k=3*c;
    const std::array<double,scalarColumns> charge{pre[j],pre[j+1],pre[j+2],post[j+2]};
    const std::array<const double*,4> fields{preE.data()+k,postE.data()+k,pre.data()+j+3,midpoint.data()+k};
    trace.write(reinterpret_cast<const char*>(charge.data()),sizeof(charge));
    for(const auto* e:fields) trace.write(reinterpret_cast<const char*>(e),3*sizeof(double));
  }
  Check(bool(trace),"field projection: incomplete field or charge trace");
  std::printf("FO_GAUSS_FIELD_PROJECTION step=%llu mode=%s pre_error=%.17g post_error=%.17g "
      "iterations=%d normal=%.17g stale=%.17g impulse=%.21Lg event=%d time=%.17g\n",
      static_cast<unsigned long long>(completed),projectedArm ? "projected" : "native",
      beforeError,postError,iterations,certificate,stale,impulse,int(project),completed*dt);
}

inline void Close() {
  if(mode==Mode::Inactive || PIC::ThisThread) return;
  trace.close();
  Check(bool(trace),"field projection: failed to close trace");
}
}
