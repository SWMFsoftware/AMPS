#pragma once
#include "ecsim/gauss_correction.h"
#include "ecsim/bounded_full_orbit_fields.h"
#include "ecsim/standalone_restart.h"

// Operation-only physical impact experiment. Advance the actual configured
// mover in prescribed fields. B is parallel to the launch velocity; E=0.
// The straight path intersects the north/south pole at a known point. The
// analytically expected eight centre hats therefore require no fitted path,
// field solve or copy of the production segment/sphere intersection routine.
namespace FullOrbitBodyCharge {
using namespace ApplicationScreen;
namespace Store=FS::InsulatingBodyCharge;
using Field=std::vector<double>;

// Manufactured fixed-field shadow for the *correction* response to an impact.
// Two stationary half-weight markers at x_contact +/- 1/16 are just outside
// the tangent plane of the sphere. Their charge CIC is affine across this
// short x interval, so their sum exactly cancels a unit opposite charge at
// contact in all eight cells. In the reference arm a stationary witness
// carries that unit Q at X_contact for the snapshot after the physical hit.
// No such marker is present in the retained-charge or missing-charge arms.
inline int CorrectionControl(int a,const std::string& policy) {
  namespace Corr=FS::GaussCorrection;
  const bool store=policy=="corr-store" || policy=="corr-remote",reference=policy=="corr-reference";
  const bool remote=policy=="corr-remote",protectedMask=policy=="corr-protected";
  Check(store || reference || protectedMask || policy=="corr-omit","unknown correction impact case");
  // The production guard requires either retained charge or a protected mask
  // around a real absorber. Keep the guard active in the planted omission
  // arm. Remove just this recorded hit in the disposable test state below.
  if(!protectedMask) Store::Register();
  const Index mesh{2*blockCells[0],2*blockCells[1],2*blockCells[2]};
  sphereCenter={mesh[0]*.5+.125,mesh[1]*.5-.125,mesh[2]*.5+.125};
  FullOrbitSparse::Initialize("rest",mesh,1.,.25,FullOrbitSparse::DiagnosticDomain::PinnedFaceAndSphere);
  if(!protectedMask) Store::InitializeFresh();
  constexpr double quantity=1.;
  const int impacted=species[a],movable=species[1-a];
  auto add=[&](Vec x,Vec v,double represented,int sp) -> long {
    auto* b=PIC::Mesh::mesh->findTreeNode(x.data());
    if(b->Thread!=PIC::ThisThread) return -1L;
    double w=represented/b->block->GetLocalParticleWeight(sp);
    return PB::InitiateParticle(x.data(),v.data(),&w,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,b);
  };
  Vec contact=sphereCenter; contact[2]+=sphereRadius;
  for(double shift:{-1./16,1./16}) {
    Vec x=contact; x[0]+=shift;
    Check(DistanceSquared(x.data())>sphereRadius*sphereRadius,"tangent charge must be outside");
    add(x,{},.5,movable);
  }
  Vec far{1.75,1.75,1.75};
  add(far,{},quantity,movable);
  const long spectator=add(far,{},quantity,impacted);
  const long incident=add(contact,{0,0,-1./8},quantity,impacted);
  Corr::Settings cfg;
  cfg.movableSpecies=movable;cfg.cadence=dt;
  cfg.protectSphere=protectedMask;cfg.sphereCentre=sphereCenter;cfg.sphereRadius=sphereRadius;
  Corr::Configure(cfg);
  // Hold old charge at the operation's analytic zero. The same marker is
  // then restored to its launch point for the real Lapenta step. The later
  // zero/nonzero request isolates deletion from charge transported to contact.
  Corr::InitializeHistory();
  if(incident>=0) {
    Vec launch=contact;launch[2]+=1./64;
    PB::SetX(launch.data(),PB::GetParticleDataPointer(incident));
  }
  PIC::Mover::MoveParticles();PIC::Parallel::ExchangeParticleData();
  if(!protectedMask) {
    Store::CompleteStep();
    if(!store) {
      // Remove the actual signed transfer only in this planted-fault or
      // shadow experiment. First prove there was a real charge to omit.
      double transferred=0.;
      Store::ForCentres(true,[&](PIC::Mesh::cDataCenterNode* c,size_t){transferred+=Store::Density(c,false);});
      MPI_Allreduce(MPI_IN_PLACE,&transferred,1,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      Check(std::abs(transferred-FS::Units::ParticleChargeMass(impacted).qGaussian)<2e-11,"missing physical transfer before fault injection");
      Store::ForCentres(false,[](PIC::Mesh::cDataCenterNode* c,size_t){Store::Slots(c)[1]=0.;});
    }
  }
  if(reference) add(contact,{},quantity,impacted);
  if(remote && spectator>=0) {
    Vec moved=far;moved[0]+=1./128;
    PB::SetX(moved.data(),PB::GetParticleDataPointer(spectator));
  }
  Corr::AdvanceHistory();
  auto receipt=Corr::CorrectSnapshot();
  double nearMove=0.,farMove=0.;
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index&){
    const int bin=i+blockCells[0]*(j+blockCells[1]*k);
    for(long p=b->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
      auto* data=PB::GetParticleDataPointer(p);
      if(PB::GetI(data)!=movable) continue;
      auto* x=PB::GetX(data);
      if(x[0]<2.) for(int d=0;d<3;++d) farMove=std::max(farMove,std::abs(x[d]-far[d]));
      else {
        const double dx=std::abs(std::abs(x[0]-contact[0])-1./16);
        nearMove=std::max({nearMove,dx,std::abs(x[1]-contact[1]),std::abs(x[2]-contact[2])});
      }
    }
  });
  double displacement[]={nearMove,farMove};
  MPI_Allreduce(MPI_IN_PLACE,displacement,2,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  long long hits[2];
  MPI_Allreduce(sphereHits,hits,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  const bool neutral=(store && !remote)||reference;
  const double tol=2.e-11;
  const bool pass=hits[a]==1 && hits[1-a]==0 && displacement[0]<=tol &&
    (remote ? receipt.status=="applied" && displacement[1]>100*tol :
     displacement[1]==0 && (neutral || protectedMask ? receipt.status=="no-request" : receipt.status=="incompatible")) &&
    (neutral ? receipt.fullRequestNorm<=tol : receipt.fullRequestNorm>100*tol);
  if(!PIC::ThisThread) std::printf("FO_BODY_CORRECTION_V1 %s %s ranks=%d hits=%lld outcome=%s fullRequest=%.17g nearMove=%.17g farMove=%.17g %s\n",
    a?"ion":"electron",policy.c_str(),PIC::nTotalThreads,hits[a],receipt.status.c_str(),receipt.fullRequestNorm,
    displacement[0],displacement[1],pass?"PASS":"FAIL");
  MPI_Finalize();return pass ? 0 : 1;
}

// Continuous and split particle-bearing ECSIM trajectories for the persistent
// reservoir. The isolated sphere is insulating and initially uncharged. Three
// real particles have straight-line impact times halfway through steps 1, 3
// and 5 in the zero-self-field limit. Their small represented weight keeps
// this event order resolvable despite self-consistent field evolution; the
// actual hit counts check the order independently on each step.
inline int RestartControl(int a,const std::string& action,const std::string& directory) {
  namespace Restart=FS::StandaloneRestart;
  const bool resume=action=="restart-resume" || action=="restart-wrong-material";
  const bool writer=action=="restart-save";
  Check(resume || writer || action=="restart-whole","unknown body restart action");
  if(resume) Restart::BeginResume();
  Store::Register();
  const Index mesh{2*blockCells[0],2*blockCells[1],2*blockCells[2]};
  sphereCenter={mesh[0]*.5+.125,mesh[1]*.5-.125,mesh[2]*.5+.125};
  FullOrbitSparse::Initialize("rest",mesh,1.,.25,FullOrbitSparse::DiagnosticDomain::PinnedFaceAndSphere);
  FS::BoundedFullOrbitFields::Enable();
  RestartTrace::RegisterCounters();
  const double weight=1./512;
  auto bits=[](double v){std::uint64_t u;std::memcpy(&u,&v,sizeof u);return u;};
  // The manifest binds the material, layout, geometry and incident beam to
  // both checkpoint members; an equal-length incompatible material must refuse.
  auto identity=PIC::PersistentFormat::LayoutIdentity({0x424F4459U,1,static_cast<unsigned>(a),
       static_cast<unsigned>(Store::SlotsOffset()),bits(sphereCenter[0]),bits(sphereCenter[1]),
       bits(sphereCenter[2]),bits(sphereRadius),bits(weight),bits(b0),bits(dt),static_cast<unsigned>(action=="restart-wrong-material")});
  int first=0;
  if(resume) {
    first=Restart::Restore(directory,identity); Check(first==3,"reservoir test requires odd split 3");
    Store::InitializeRestored();
  } else {
    Store::InitializeFresh();
    for(int m=0;m<3;++m) {
      const int hitAt=1+2*m,sign=m==1 ? -1 : 1;
      Vec x=sphereCenter;
      const double transverse=m==2 ? .75 : 0.;
      x[0]+=transverse;
      x[2]+=sign*(std::sqrt(sphereRadius*sphereRadius-transverse*transverse)+(hitAt-.5)*dt/8.);
      Vec v{0.,0.,-sign*.125};
      int sp=species[m==1 ? 1-a : a];
      auto* start=PIC::Mesh::mesh->findTreeNode(x.data());
      if(start->Thread==PIC::ThisThread) {
        double w=weight/start->block->GetLocalParticleWeight(sp);
        PB::InitiateParticle(x.data(),v.data(),&w,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,start);
      }
    }
    FS::ComputeNetCharge(false);FS::UpdateOldNetCharge();
  }
  const int last=writer ? 3 : 6;
  for(int t=first;t<=last;++t) {
    if(t>first){PIC::TimeStep(); FS::ComputeNetCharge(true);}
    FS::ComputeDivE();
    FILE* out=std::fopen(("body-state-"+std::to_string(t)+"-"+std::to_string(PIC::ThisThread)+".dat").c_str(),"wx");
    Check(out,"cannot create reservoir restart receipt");
    long double charge[2]{};
    ForOwnedCells([&](Block* b,int i,int j,int k,const Index& ijk){
      auto* c=b->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      const auto* row=Centre(b,i,j,k);
      const double old=Store::Density(c,true),now=Store::Density(c,false);
      const double oldTotal=old+row[FS::netChargeOldIndex],newTotal=now+row[FS::netChargeNewIndex];
      const double rGamma=row[FS::divEIndex]-4*pi*(.49*oldTotal+.51*newTotal);
      const double rHalf=row[FS::divEIndex]-2*pi*(oldTotal+newTotal);
      std::fprintf(out,"%d %.17g %.17g %.17g %.17g\n",CellID(ijk),old,now,rGamma,rHalf);
      charge[0]+=old;charge[1]+=now;
    });
    Check(std::fclose(out)==0,"cannot close reservoir restart receipt");
    MPI_Allreduce(MPI_IN_PLACE,charge,2,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(sphereHits,RestartTrace::savedHits,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    const long expectedHits=(t>=1)+(t>=3)+(t>=5);
    Check(RestartTrace::savedHits[a]==(t>=1)+(t>=5) && RestartTrace::savedHits[1-a]==(t>=3),"unexpected physical impact order");
    auto net=[&](int completed){return weight*((completed>=1)+(completed>=5)-(completed>=3))*FS::Units::ParticleChargeMass(species[a]).qGaussian;};
    const double tol=256*std::numeric_limits<double>::epsilon()*weight;
    Check(std::abs(charge[1]-net(t))<=tol && std::abs(charge[0]-net(t-1))<=tol,"reservoir restart signed charge mismatch");
    if(!PIC::ThisThread) std::printf("FO_BODY_STEP t=%d hits=%ld old=%.17Lg new=%.17Lg\n",t,expectedHits,charge[0],charge[1]);
  }
  if(writer) Restart::Save(directory,identity);
  if(!PIC::ThisThread) std::printf("FO_BODY_RESTART_V1 %s %s ranks=%d first=%d last=%d\n",a?"ion":"electron",action.c_str(),PIC::nTotalThreads,first,last);
  MPI_Finalize();return 0; // an independent continuous-versus-restarted profile comparison scores equivalence
}

inline long double midpointCurrentFlux=0.;
inline int midpointCurrentSamples=0;

// Sample after E^{n+theta} and the advanced E have been published, while
// Jhat and M still hold the *consumed* response. After the particle push
// these rows are overwritten by the next step's deposit. On each face node
// reconstruct J_i = Jhat_i + sum_j M_ij E_j^{n+theta} (Gaussian units);
// integrate its outward normal component using the nodal trapezoid rule.
// The opposite face of the box has the opposite sign and common edges
// contribute to each of their faces. Here all neighbouring E nodes used
// by a face lie inside the physical domain.
inline void ObserveMidpointCurrent(bool beforeExchange) {
  if(beforeExchange) return;
  Field e(3*CellCount());
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x){
    const double* half=Corner(b,i,j,k)+FS::OffsetE_HalfTimeStep/sizeof(double);
    for(int d=0;d<3;++d) e[3*CellID(x)+d]=FS::E_conv*half[d];
  });
  MPI_Allreduce(MPI_IN_PLACE,e.data(),e.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  midpointCurrentFlux=0.;
  const int lo=std::lround(2./h),hi=std::lround(6./h);
  const int shift[3]{0,-1,1};
  ForOwnedCells([&](Block* b,int i,int j,int k,const Index& x){
    if(!std::all_of(x.begin(),x.end(),[&](int t){return t>=lo && t<=hi;})) return;
    const auto* row=Corner(b,i,j,k);
    const auto* mass=row+FS::MassMatrixOffsetIndex;
    for(int d=0;d<3;++d) {
      if(x[d]!=lo && x[d]!=hi) continue;
      long double normalCurrent=row[FS::JxOffsetIndex+d];
      for(int z=0;z<3;++z) for(int y=0;y<3;++y) for(int jx=0;jx<3;++jx) {
        const int offset=jx+3*y+9*z;
        const Index neighbour{x[0]+shift[jx],x[1]+shift[y],x[2]+shift[z]};
        for(int v=0;v<3;++v)
          normalCurrent+=static_cast<long double>(mass[FS::MassMatrixOffsetTable[d][27*v+offset]])*e[3*CellID(neighbour)+v];
      }
      double area=h*h*(x[d]==lo ? -1. : 1.);
      for(int t=0;t<3;++t) if(t!=d && (x[t]==lo || x[t]==hi)) area*=.5;
      midpointCurrentFlux+=area*normalCurrent;
    }
  });
  MPI_Allreduce(MPI_IN_PLACE,&midpointCurrentFlux,1,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  ++midpointCurrentSamples;
}

// Integrate Maxwell's flux law in the interior control volume [2,6]^3.
// The sphere is fully enclosed and the initial two particles are exactly
// collocated with equal and opposite charge. One leaves its signed charge on
// the sphere, the other crosses the flux surface. Their endpoint charge is
// therefore specified independently of the production reservoir algorithm.
inline int MaxwellControl(int incidentSign,const std::string& variant) {
  const bool fine=variant=="maxwell-fine",halfStep=variant=="maxwell-halfdt";
  Check(fine || halfStep || variant=="maxwell-base","unknown closed-volume field fixture");
  const int n=fine ? 16 : 8;
  sphereCenter={4.125,3.875,4.125};
  Store::Register();
  FullOrbitSparse::Initialize("rest",{n,n,n},fine ? .5 : 1.,halfStep ? .125 : .25,
                            FullOrbitSparse::DiagnosticDomain::PinnedFaceAndSphere);
  FS::BoundedFullOrbitFields::Enable();
  FS::BoundedFullOrbitFields::observeAdvanceExchange=ObserveMidpointCurrent;
  Store::InitializeFresh();
  constexpr double represented=1./16384.;
  Vec launch=sphereCenter;launch[2]+=sphereRadius+3./128.;
  auto* start=PIC::Mesh::mesh->findTreeNode(launch.data());
  if(start->Thread==PIC::ThisThread) for(int sign=0;sign<2;++sign) {
    int sp=species[sign];
    Vec v{0.,0.,sign==incidentSign ? -.25 : .25};
    double w=represented/start->block->GetLocalParticleWeight(sp);
    PB::InitiateParticle(launch.data(),v.data(),&w,&sp,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,start);
  }
  const long double Q=represented*FS::Units::ParticleChargeMass(species[incidentSign]).qGaussian;
  const long double volume=h*h*h;
  const int lo=std::lround(2./h),hi=std::lround(6./h),last=std::lround(6./dt);
  const auto eps=std::numeric_limits<double>::epsilon();
  FS::ComputeNetCharge(false);FS::UpdateOldNetCharge();
  long double lastQ=0.,peakDefect=0.,endDefect=0.,maxDivergenceError=0.;
  long double integratedCurrent=0.,peakAmpereRemainder=0.;
  bool pass=true;
  for(int step=0;step<=last;++step) {
    if(step) {PIC::TimeStep();FS::ComputeNetCharge(true);}
    FS::ComputeDivE();
    Field E(3*CellCount());
    long double integratedDivergence=0.,absDivergence=0.,stored[2]{},particleCharge=0.;
    int live[2]{};
    ForOwnedCells([&](Block* b,int i,int j,int k,const Index& ix){
      auto* c=b->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      const double* data=Centre(b,i,j,k);
      const auto* e=Corner(b,i,j,k)+FS::CurrentEOffset/sizeof(double);
      std::copy_n(e,3,&E[3*CellID(ix)]); // one canonical owner for each needed corner
      const bool inside=std::all_of(ix.begin(),ix.end(),[&](int d){return d>=lo && d<hi;});
      if(inside){
        const long double q=data[FS::divEIndex]*volume/(4.*pi);
        integratedDivergence+=q;absDivergence+=std::abs(q);
        stored[0]+=volume*(data[FS::netChargeOldIndex]+Store::Density(c,true));
        stored[1]+=volume*(data[FS::netChargeNewIndex]+Store::Density(c,false));
      }
      const int bin=i+blockCells[0]*(j+blockCells[1]*k);
      for(long p=b->block->FirstCellParticleTable[bin];p!=-1;p=PB::GetNext(p)) {
        auto* particle=PB::GetParticleDataPointer(p);
        const int sp=PB::GetI(particle),side=(sp==species[1]);
        ++live[side];
        const double* x=PB::GetX(particle);
        // Sum the tensor-product CIC measure inside the cube directly from
        // the live position. This independent integral uses no charge array
        // or production gather, even for a marker straddling the flux plane.
        long double fraction=1.;
        for(int d=0;d<3;++d) {
          long double fraction1D=0.;
          for(int index=lo;index<hi;++index)
            fraction1D+=std::max(0.,1.-std::abs(x[d]/h-(index+.5)));
          fraction*=fraction1D;
        }
        particleCharge+=represented*FS::Units::ParticleChargeMass(sp).qGaussian*fraction;
      }
    });
    long double sums[]{integratedDivergence,absDivergence,stored[0],stored[1],particleCharge};
    MPI_Allreduce(MPI_IN_PLACE,E.data(),E.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,sums,5,MPI_LONG_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(MPI_IN_PLACE,live,2,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    long long hits[2]{};
    MPI_Allreduce(sphereHits,hits,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    // The flux integral of a bilinear face field is h² times its four-corner
    // mean. Traverse the six faces only, independently of production div E.
    long double flux=0.,absFlux=0.;
    for(int d=0;d<3;++d) for(int side:{-1,1})
      for(int a=lo;a<hi;++a) for(int b=lo;b<hi;++b)
        for(int da:{0,1}) for(int db:{0,1}) {
          Index ix{};ix[d]=(side<0 ? lo : hi);
          ix[(d+1)%3]=a+da;ix[(d+2)%3]=b+db;
          const long double q=side*h*h*E[3*CellID(ix)+d]/(16.*pi);
          flux+=q;absFlux+=std::abs(q);
        }
    const long double now=sums[4]+Q*(step>0);
    const long double half=.5L*(now+lastQ),gamma=.51L*now+.49L*lastQ;
    const long double quadratureError=std::abs(sums[0]-flux);
    maxDivergenceError=std::max(maxDivergenceError,quadratureError/std::abs(Q));
    const long double chargeTolerance=512*eps*std::abs(Q);
    pass=pass && hits[incidentSign]==(step>0) && hits[1-incidentSign]==0 &&
      live[incidentSign]==(step==0) && live[1-incidentSign]==1 &&
      quadratureError<=512*eps*(sums[1]+absFlux+std::abs(Q)) &&
      std::abs(sums[2]-lastQ)<=chargeTolerance && std::abs(sums[3]-now)<=chargeTolerance;
    if(step==0) pass=pass && std::abs(flux)+std::abs(now)<=chargeTolerance;
    if(step==last) pass=pass && std::abs(now-Q)+std::abs(lastQ-Q)<=chargeTolerance;
    endDefect=(flux-half)/std::abs(Q);
    peakDefect=std::max(peakDefect,std::abs(endDefect));
    // With zero launch E, the curl-free integral Maxwell relation gives
    // Q_E = -integral dt * outwardCurrent. This uses the actual implicit
    // current, so its discrepancy with Q_half is distinguished from the
    // field-solver/discrete-curl remainder Q_E+integral dt*outwardCurrent.
    if(step) integratedCurrent+=dt*midpointCurrentFlux;
    pass=pass && midpointCurrentSamples==step && std::isfinite(integratedCurrent);
    const auto ampere=(flux+integratedCurrent)/std::abs(Q);
    peakAmpereRemainder=std::max(peakAmpereRemainder,std::abs(ampere));
    if(!PIC::ThisThread) std::printf("FO_BODY_FLUX t=%.17g flux=%.17Lg independentHalf=%.17Lg independentGamma=%.17Lg errorOverAbsQ=%.17Lg outwardCurrent=%.17Lg integratedOutwardCurrent=%.17Lg ampereRemainderOverAbsQ=%.17Lg\n",
      step*dt,flux,half,gamma,endDefect,midpointCurrentFlux,integratedCurrent,ampere);
    lastQ=now;
  }
  if(!PIC::ThisThread) std::printf("FO_BODY_MAXWELL_V1 %s %s ranks=%d representedQ=%.17Lg finalErrorOverAbsQ=%.17Lg peakErrorOverAbsQ=%.17Lg maxQuadratureErrorOverAbsQ=%.17Lg peakAmpereRemainderOverAbsQ=%.17Lg %s\n",
    incidentSign?"ion":"electron",variant.c_str(),PIC::nTotalThreads,Q,endDefect,peakDefect,maxDivergenceError,peakAmpereRemainder,pass?"PASS":"FAIL");
  MPI_Finalize();return pass ? 0 : 1;
}

int Run(int argc,char** argv) {
  PIC::InitMPI();
  FS::SphereMaterial::Settings material;
  if (argc>=4 && (std::string(argv[argc-2])=="-i" || std::string(argv[argc-2])=="-input")) {
    material=FS::SphereMaterial::ReadInputFile(argv[argc-1]);
    argc-=2;
  }
  FS::SphereMaterial::Configure(material);
  Check((argc==4 || argc==5) && !periodicScreen,"usage: bounded --fo-body-charge electron|ion store|omit [-i material.in]");
  const std::string selected=argv[2],policy=argv[3];
  Check(selected=="ion" || selected=="electron","unknown particle sign");
  if (policy.compare(0,8,"maxwell-")==0 && argc==4) return MaxwellControl(selected=="ion" ? 1 : 0,policy);
  if (argc==5) return RestartControl(selected=="ion" ? 1 : 0,policy,argv[4]);
  if (policy.compare(0,5,"corr-")==0) return CorrectionControl(selected=="ion" ? 1 : 0,policy);
  Check(policy=="store" || policy=="omit","unknown body-charge case");
  const bool store=policy=="store";
  if (store) Store::Register();
  const Index mesh{2*blockCells[0],2*blockCells[1],2*blockCells[2]};
  sphereCenter={mesh[0]*.5+.125,mesh[1]*.5-.125,mesh[2]*.5+.125};
  FullOrbitSparse::Initialize("rest",mesh,1.,.25,FullOrbitSparse::DiagnosticDomain::PinnedFaceAndSphere);
  if (store) Store::InitializeFresh();
  Check(!FS::DoDivECorrection,"body impact test requires both corrections off");
  const int a=selected=="electron" ? 0 : 1, spec=species[a];
  const double Q=FS::Units::ParticleChargeMass(spec).qGaussian;
  Field expected(CellCount());
  double maxShape=0,maxHistory=0,maxBalance=0,largestMissing=0;
  int seamOwners=0;
  // Two disjoint contacts, separated by an empty step. This exposes a replay
  // of old ghost contributions, a sign error and a premature slot rotation.
  for (int event=0;event<3;++event) {
    const bool hit=event!=1;
    const double side=event==2 ? -1. : 1.;
    Vec contact=sphereCenter;
    contact[2]+=side*sphereRadius;
    Vec launch=contact,v{};
    launch[2]+=side/64.; v[2]=-side/8.;
    const auto prev=expected;
    Field contactRho(CellCount());
    long ptr=-1;
    if (hit) {
      auto* start=PIC::Mesh::mesh->findTreeNode(launch.data());
      if (start->Thread==PIC::ThisThread) {
        double w=1./start->block->GetLocalParticleWeight(spec);
        int speciesID=spec;
        ptr=PB::InitiateParticle(launch.data(),v.data(),&w,&speciesID,nullptr,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,start);
        // At the point of transfer measure the plasma side with its real charge
        // deposit. This temporary sampling remains in the same particle bin.
        PB::SetX(contact.data(),PB::GetParticleDataPointer(ptr));
      }
      FS::ComputeNetCharge(false);
      ForOwnedCells([&](Block* node,int i,int j,int k,const Index& index){
        contactRho[CellID(index)]=Centre(node,i,j,k)[FS::netChargeNewIndex];
      });
      MPI_Allreduce(MPI_IN_PLACE,contactRho.data(),CellCount(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
      if (ptr>=0) PB::SetX(launch.data(),PB::GetParticleDataPointer(ptr));
      // Independently evaluate S_i as a product of 1D hats at each centre.
      // This also includes every supported body-interior centre.
      int supportedHere=0;
      ForOwnedCells([&](Block*,int,int,int,const Index& index){
        double w=1.;
        for (int d=0;d<3;++d) w*=std::max(0.,1.-std::abs(index[d]+.5-contact[d]));
        const auto key=CellID(index);
        expected[key]+=Q*w;
        supportedHere|=w>0;
        maxShape=std::max(maxShape,std::abs(Q*w-contactRho[key]));
      });
      MPI_Allreduce(&supportedHere,&seamOwners,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    }
    PIC::Mover::MoveParticles();
    PIC::Parallel::ExchangeParticleData();
    if (store) Store::CompleteStep();
    FS::ComputeNetCharge(false);
    ForOwnedCells([&](Block* node,int i,int j,int k,const Index& index){
      const auto key=CellID(index);
      auto* c=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      const double before=store ? Store::Density(c,true) : 0.,after=store ? Store::Density(c,false) : 0.;
      const double plasma=Centre(node,i,j,k)[FS::netChargeNewIndex];
      maxShape=std::max(maxShape,std::abs(plasma));
      if (store) {
        maxHistory=std::max({maxHistory,std::abs(before-prev[key]),std::abs(after-expected[key])});
      }
      // At fixed old charge and E the signed jump of R_gamma is
      // -4*pi*gamma*(delta rho_plasma+delta rho_body). The omit arm must
      // exhibit precisely the missing contact charge, with the physical sign.
      for (double gamma:{.5,.51}) {
        const double jump=-4*pi*gamma*(plasma-contactRho[key]+after-before);
        const double exact=store ? 0. : 4*pi*gamma*(expected[key]-prev[key]);
        maxBalance=std::max(maxBalance,std::abs(jump-exact));
        largestMissing=std::max(largestMissing,std::abs(jump));
      }
    });
  }
  long long hits[2];
  MPI_Allreduce(sphereHits,hits,2,MPI_LONG_LONG_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  double metric[]={maxShape,maxHistory,maxBalance,largestMissing};
  MPI_Allreduce(MPI_IN_PLACE,metric,4,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
  const double bound=256*std::numeric_limits<double>::epsilon()*std::max(1.,4*pi*std::abs(Q));
  const bool pass=hits[a]==2 && hits[1-a]==0 && (PIC::nTotalThreads==1 || seamOwners>=2) &&
      metric[0]<=bound && metric[1]<=bound && metric[2]<=bound && (store || metric[3]>100*bound);
  if (!PIC::ThisThread) std::printf("FO_INSULATING_BODY_V1 %s %s ranks=%d hits=%lld owners=%d shape=%.17g history=%.17g jumpError=%.17g maxJump=%.17g bound=%.17g %s\n",
     selected.c_str(),policy.c_str(),PIC::nTotalThreads,hits[a],seamOwners,metric[0],metric[1],metric[2],metric[3],bound,pass?"PASS":"FAIL");
  MPI_Finalize();
  return pass ? 0 : 1;
}
}
