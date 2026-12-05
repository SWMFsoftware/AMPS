#pragma once

// Read-only Gauss operator test for the normal full-orbit mesh and charge
// reduction.  A "probe" here is a temporary displacement in a prescribed
// fixture.  No correction is installed in the timestep.  All lengths are in
// NORM length units.  See FO_GAUSS_DEPOSIT.md for the case contract.
namespace FullOrbitGauss {
using namespace ApplicationScreen;
using Field = std::vector<double>;

struct Marker {
  long ptr;
  Vec launch, direction;
  double representedCharge;
};

struct Tap {
  Index centre;
  double weight;
  Vec gradient;
  double mixedDerivative; // d^3 S/(dx dy dz), constant on an open CIC piece
};

// Evaluate the reference directly in physical coordinates. The linked
// ComputeNetCharge uses its own InitStencil, weights, boundary exchange and
// volume normalization. They share neither this row nor our cache/indices.
std::array<Tap,8> AnalyticCIC(const Vec& x) {
  Index base;
  Vec fraction;
  for (int d=0;d<3;++d) {
    const double u=x[d]/h-.5;
    base[d]=int(std::floor(u));
    fraction[d]=u-base[d];
  }
  std::array<Tap,8> row;
  for (int j=0;j<8;++j) {
    Tap& tap=row[j];
    Vec weight,slope;
    for (int d=0;d<3;++d) {
      const int high=(j>>d)&1;
      tap.centre[d]=base[d]+high;
      Check(periodicScreen || (tap.centre[d]>=0 && tap.centre[d]<cells[d]),
            "Gauss fixture sampled outside physical centre support");
      weight[d]=high ? fraction[d] : 1-fraction[d];
      slope[d]=(high ? 1. : -1.)/h;
    }
    tap.weight=weight[0]*weight[1]*weight[2];
    for (int d=0;d<3;++d)
      tap.gradient[d]=slope[d]*weight[(d+1)%3]*weight[(d+2)%3];
    tap.mixedDerivative=slope[0]*slope[1]*slope[2];
  }
  return row;
}

// For a closed sphere, the closest point of an affine segment occurs at the
// projection of the centre clamped to [0,1]. Testing endpoints alone misses
// a shallow chord. The virtual displacement must never invoke the physical
// absorption callback. These fixtures keep every accepted probe in its launch
// cell and in its original open centre-CIC piece.
bool Allowed(const Vec& start,const Vec& end) {
  if (!absorbingBody) return true;
  Vec delta,toward;
  for (int d=0;d<3;++d) {
    delta[d]=end[d]-start[d];
    toward[d]=sphereCenter[d]-start[d];
  }
  const double norm=Dot(delta,delta);
  const double t=norm==0 ? 0 : std::clamp(Dot(delta,toward)/norm,0.,1.);
  Vec closest;
  for (int d=0;d<3;++d) closest[d]=start[d]+t*delta[d];
  return DistanceSquared(closest.data())>sphereRadius*sphereRadius;
}

bool TryProbe(long ptr,const Vec& launch,Vec end) {
  if (!Allowed(launch,end)) return false;
  for (int d=0;d<3;++d)
    Check(std::floor(end[d]/h)==std::floor(launch[d]/h) &&
          std::floor(end[d]/h-.5)==std::floor(launch[d]/h-.5),
          "Gauss fixture crossed its cell or an unmodelled centre-CIC knot");
  PB::SetX(end.data(),PB::GetParticleDataPointer(ptr));
  return true;
}

Field DepositAt(const std::vector<Marker>& markers,double t) {
  for (const auto& p:markers) {
    Vec end;
    for (int d=0;d<3;++d) end[d]=p.launch[d]+t*p.direction[d];
    Check(TryProbe(p.ptr,p.launch,end),"Gauss fixture attempted a refused displacement");
  }
  FS::ComputeNetCharge(false);
  Field rho(CellCount());
  ForOwnedCells([&](Block* block,int i,int j,int k,const Index& index) {
    rho[CellID(index)]=Centre(block,i,j,k)[FS::netChargeNewIndex];
  });
  MPI_Allreduce(MPI_IN_PLACE,rho.data(),CellCount(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  return rho;
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  Check(argc==4,"usage: --fo-gauss-deposit sheet|oblique|face|sphere electron|ion");
  const std::string mode=argv[2],name=argv[3];
  const bool sheet=mode=="sheet",face=mode=="face",sphere=mode=="sphere";
  Check((sheet || face || sphere || mode=="oblique") && (name=="electron" || name=="ion")
        && periodicScreen==(sheet || mode=="oblique"),"Gauss fixture/deck mismatch");
  using Domain=FullOrbitSparse::DiagnosticDomain;
  const auto domain=sphere ? Domain::PinnedFaceAndSphere : face ? Domain::PinnedFace : Domain::Periodic;
  FullOrbitSparse::Initialize("rest",{32,32,16},1.,.25,domain);
  const int active=species[name=="electron" ? 0 : 1];
  Check(!FS::DoDivECorrection && FS::E_conv==1 && FS::B_conv==1,"Gauss fixture requires NORM and correction OFF");
  // delta lambda=1/64 for the sheet. For a 3-D matrix column, lambda
  // is a Kronecker impulse at one active centre with amplitude h^2/16.
  // The constrained outermost/body centres have lambda=0 in this fixture.
  const Index seed=face ? Index{1,15,7} : sphere ? Index{9,7,4} : Index{15,15,7};
  int chordCount=0;
  std::vector<int> owners(CellCount()),multiplicity(CellCount());
  std::vector<Marker> markers;
  double constraintError=0;
  ForOwnedCells([&](Block* block,int,int,int,const Index& cell) {
    const int id=CellID(cell);
    owners[id]=PIC::ThisThread+1;
    multiplicity[id]=1;
    for (int d=0;d<3;++d)
      Check((block->xmax[d]-block->xmin[d])/blockCells[d]==h,"Gauss fixture mesh width mismatch");
    auto add=[&](Vec x,bool chord) {
      for (int s:species) {
        // SetGlobalParticleWeight retains the minimum requested by any
        // initializer. Set the *represented* weight with the marker
        // correction, and verify exactly what ComputeNetCharge will read.
        const double represented=s==active ? 1. : .5;
        const double baseWeight=block->block->GetLocalParticleWeight(s);
        Check(std::isfinite(baseWeight) && baseWeight>0,"Gauss fixture has invalid base weight");
        double weight=represented/baseWeight;
        Vec velocity{};
        const long p=PB::InitiateParticle(x.data(),velocity.data(),&weight,&s,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,block);
        const double readWeight=baseWeight*PB::GetIndividualStatWeightCorrection(PB::GetParticleDataPointer(p));
        Check(readWeight==represented,"Gauss fixture failed to create the prescribed represented charge");
        const double Q=FS::Units::ParticleChargeMass(s).qGaussian*readWeight;
        Vec displacement{},constantGradient{};
        for (const auto& tap:AnalyticCIC(x)) {
          const double lambda=sheet ? tap.centre[0]/64. : (tap.centre==seed ? 1./16 : 0.);
          for (int d=0;d<3;++d) {
            constantGradient[d]+=tap.gradient[d];
            if (s==active && !chord)
              displacement[d]+=std::copysign(1.,Q)*lambda*tap.gradient[d];
          }
        }
        for (double v:constantGradient) constraintError=std::max(constraintError,std::abs(v));
        if (chord && s==active) {
          Vec end=x,after;
          end[0]+=3./16;
          Check(DistanceSquared(x.data())>sphereRadius*sphereRadius && DistanceSquared(end.data())>sphereRadius*sphereRadius
                && !TryProbe(p,x,end),"Gauss fixture admitted a two-exterior-endpoint chord");
          PB::GetX(after.data(),PB::GetParticleDataPointer(p));
          Check(after==x,"Gauss geometry refusal moved a marker");
          ++chordCount;
        }
        markers.push_back({p,x,displacement,Q});
      }
    };
    if (sheet && cell[0]==0) add({.75,cell[1]+.75,cell[2]+.75},false);
    if (!sheet && cell==seed)
      for (int a:{-1,1}) for (int b:{-1,1}) for (int c:{-1,1})
        add({cell[0]+.5+a*.25,cell[1]+.5+b*(3./16),cell[2]+.5+c*.125},false);
    if (sphere) {
      Vec x{sphereCenter[0]-3./32,sphereCenter[1]+sphereRadius-1./512,sphereCenter[2]};
      if (cell==Index{int(x[0]),int(x[1]),int(x[2])}) add(x,true);
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,owners.data(),CellCount(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,multiplicity.data(),CellCount(),MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&chordCount,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&constraintError,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  Check(chordCount==int(sphere) && std::all_of(multiplicity.begin(),multiplicity.end(),[](int n){return n==1;}),
        "Gauss observer lacks unique owners or sphere crossing control");

  // Signed shape derivatives are assembled independently from both species'
  // real q*w, including the frozen background. Along X+t*dX the cubic
  // coefficient equals S_xyz*dX_x*dX_y*dX_z. Even powers cancel exactly
  // in [rho(+t)-rho(-t)]/(2t), leaving G lambda + t^2*cubic.
  Field initial(CellCount()),tangent(CellCount()),cubic(CellCount());
  double absoluteCharge=0;
  for (const auto& p:markers) {
    absoluteCharge+=std::abs(p.representedCharge);
    for (const auto& tap:AnalyticCIC(p.launch)) {
      const int id=CellID(tap.centre);
      const double density=p.representedCharge/(h*h*h);
      initial[id]+=density*tap.weight;
      tangent[id]+=density*Dot(tap.gradient,p.direction);
      cubic[id]+=density*tap.mixedDerivative*p.direction[0]*p.direction[1]*p.direction[2];
    }
  }
  for (Field* f:{&initial,&tangent,&cubic})
    MPI_Allreduce(MPI_IN_PLACE,f->data(),CellCount(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(MPI_IN_PLACE,&absoluteCharge,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);

  const Field baseline=DepositAt(markers,0.);
  double initialError=0,exactSheetError=0,scale=1,layerError=0,modelError=0,maximumCubic=0,totalDefect=0;
  int responseCells=0,layerCells=0;
  std::vector<bool> responseOwners(PIC::nTotalThreads);
  std::vector<int> layer(CellCount());
  for (int z=0;z<cells[2];++z) for (int y=0;y<cells[1];++y) for (int x=0;x<cells[0];++x) {
    const int id=CellID({x,y,z});
    initialError=std::max(initialError,std::abs(initial[id]-baseline[id]));
    scale=std::max(scale,std::abs(initial[id]));
    maximumCubic=std::max(maximumCubic,std::abs(cubic[id]));
    if (sheet) {
      const double expected=(name=="electron" ? -.5 : .5)*(x==0 ? .75 : x==1 ? .25 : 0.);
      exactSheetError=std::max(exactSheetError,std::abs(baseline[id]-expected));
    }
    if (tangent[id]!=0.) {
      ++responseCells;
      responseOwners[owners[id]-1]=true;
      const Vec position{x+.5,y+.5,z+.5};
      const double r=std::sqrt(DistanceSquared(position.data()));
      layer[id]=(face && x==0) || (sphere && r>sphereRadius && r<=sphereRadius+h);
      layerCells+=layer[id];
    }
  }
  std::array<double,3> tangentErrors{};
  FILE* record=nullptr;
  if (!PIC::ThisThread) {
    record=std::fopen("gauss-deposit.tsv","wx");
    Check(record!=nullptr,"Gauss fixture cannot create new centre report");
    std::fprintf(record,"t\tcentre_id\tinitial\tplus\tminus\tlinear\tcubic\towner\tlayer\n");
  }
  int level=0;
  Field preceding;
  double wrongSignDistance=0,extrapolatedError=0;
  for (double t:{1.,.5,.25}) {
    const auto plus=DepositAt(markers,t), minus=DepositAt(markers,-t);
    Field derivativeNow(CellCount());
    long double changePlus=0,changeMinus=0;
    for (int id=0;id<CellCount();++id) {
      Check(std::isfinite(plus[id]) && std::isfinite(minus[id]) && std::isfinite(baseline[id]),"nonfinite production charge");
      const double derivative=(plus[id]-minus[id])/(2*t);
      derivativeNow[id]=derivative;
      // The two Richardson values independently cancel the cubic path
      // contribution without consulting its analytic coefficient.
      if (level)
        extrapolatedError=std::max(extrapolatedError,std::abs((4*derivative-preceding[id])/3-tangent[id]));
      const double err=std::abs(derivative-(tangent[id]+t*t*cubic[id]));
      tangentErrors[level]=std::max(tangentErrors[level],std::abs(derivative-tangent[id]));
      modelError=std::max(modelError,err);
      if (layer[id]) layerError=std::max(layerError,err);
      changePlus+=plus[id]-baseline[id]; changeMinus+=minus[id]-baseline[id];
      if (sheet && t==1) {
        const int x=id%cells[0];
        const double jump=(x==0 ? -1. : x==1 ? 1. : 0.)/64.;
        exactSheetError=std::max(exactSheetError,std::abs(plus[id]-baseline[id]-jump));
        wrongSignDistance=std::max(wrongSignDistance,std::abs(minus[id]-baseline[id]-jump));
      }
      if (record && (initial[id] || tangent[id] || plus[id] || minus[id]))
        std::fprintf(record,"%.2f\t%d\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%d\t%d\n",
                     t,id,baseline[id],plus[id],minus[id],tangent[id],cubic[id],owners[id]-1,layer[id]);
    }
    totalDefect=std::max(totalDefect,double(std::max(std::abs(changePlus),std::abs(changeMinus)))/absoluteCharge);
    preceding.swap(derivativeNow);
    ++level;
  }
  if (record) Check(std::fclose(record)==0,"Gauss fixture centre report close failed");
  const auto restored=DepositAt(markers,0.);
  long long hits=sphereHits[0]+sphereHits[1];
  MPI_Allreduce(MPI_IN_PLACE,&hits,1,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  for (const auto& m:markers) {
    Vec x,v;
    auto* record=PB::GetParticleDataPointer(m.ptr);
    PB::GetX(x.data(),record);
    PB::GetV(v.data(),record);
    Check(x==m.launch && v==Vec{},"Gauss probes did not restore the particle state");
  }
  const double tol=512*std::numeric_limits<double>::epsilon()*scale;
  const int ownerCount=std::count(responseOwners.begin(),responseOwners.end(),true);
  bool pass=initialError<=tol && modelError<=tol && constraintError<=tol && totalDefect<=tol &&
            exactSheetError<=tol && baseline==restored && absoluteCharge>0 &&
            (!sheet || wrongSignDistance>.03) && (sheet || (responseCells==27 && maximumCubic>100*tol)) &&
            (mode!="oblique" || PIC::nTotalThreads==1 || ownerCount>1) &&
            (!(face || sphere) || layerCells>0) && hits==0 && extrapolatedError<=tol;
  for (int l=0;l<3;++l) pass=pass && std::abs(tangentErrors[l]-std::ldexp(maximumCubic,-2*l))<=tol;
  if (!PIC::ThisThread)
    std::printf("FO_GAUSS_DEPOSIT_V1 %s %s %d %s owners=%d response=%d layer=%d chord=%d initial=%.17g sheet=%.17g wrongSign=%.17g differential=%.17g layerError=%.17g total=%.17g extrapolated=%.17g t1=%.17g tHalf=%.17g tQuarter=%.17g tolerance=%.17g\n",
                mode.c_str(),name.c_str(),PIC::nTotalThreads,pass?"PASS":"FAIL",ownerCount,responseCells,layerCells,chordCount,
                initialError,exactSheetError,wrongSignDistance,modelError,layerError,totalDefect,extrapolatedError,tangentErrors[0],tangentErrors[1],tangentErrors[2],tol);
  MPI_Finalize();
  return pass ? 0 : 1;
}
}
