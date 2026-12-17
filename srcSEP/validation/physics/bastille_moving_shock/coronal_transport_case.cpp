// Verify the shared smooth solver and the native PFSS/Parker ambient adapter.
// The deck is the prescribed Bastille analytic control, not a reconstruction.
#include "sep_coronal_transport.h"
#include "sep_material_sheath.h"
#include "sep_coronal_cme/constants.h"
#include "curved_spacecraft_observer.h"

#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
namespace RS=SEP::ReducedShock;
namespace CME=SEP::CoronalCME;
namespace K=CME::Constants;

void Check(bool test,const char* why) {
  if(!test)throw std::runtime_error(why);
}
template<class T> T Get(SEP::Core::Result<T> result) {
  if(!result.ok())throw std::runtime_error(result.status.message);
  return std::move(result.value);
}
bool Close(double a,double b,double tolerance) {
  return std::abs(a-b)<=tolerance*std::max(std::abs(a),std::abs(b));
}

void Benchmarks() {
  using Grid=CME::PlanarShockGrid;
  // Unit test for zero-gradient preservation on a moving material cell.
  // No volume change and negligibly small diffusion leave its particle
  // number and energy unchanged. No special cell at x=0 is required.
  const Grid grid{{1.,2.},{1e-21,2e-21,4e-21,8e-21}};
  CME::ShockTubeMetric m;
  m.beginVolumeM3={4};m.endVolumeM3={4};
  m.faceAreaM2={3,3};m.faceRelativeVelocityMPerS={0,0};
  m.smoothDivergencePerS={0};
  m.diffusionResistanceSPerM={1e30,1e30,1e30};
  const auto translation=Get(CME::AdvanceSmoothTube(grid,2,m,{0,0,9}));
  Check(translation.numberPerM3==std::vector<double>{0,0,9},
        "uniform material translation changed concentration");
  // In the absorbing slab, each end contributes A/R times the unknown
  // endpoint concentration. Solve the resulting scalar BE balance by hand.
  m.diffusionResistanceSPerM={1.5,1.5,1.5};
  m.absorbingEndResistanceSPerM={3,3,3};
  const auto ends=Get(CME::AdvanceSmoothTube(grid,2,m,{0,0,9}));
  const double density=36./(4+2*(3/1.5+3/3.));
  Check(Close(ends.numberPerM3[2],density,1e-14)&&
        Close(ends.balance.upstreamExit,2*2*density,1e-14)&&
        Close(ends.balance.downstreamExit,2*density,1e-14),
        "wrong solar/exterior escape amount");
  // Material expansion by eight shifts all momenta by a factor of 1/2.
  // The input occupies one log bin, so the exact remap occupies its
  // adjacent lower bin at 1/8 the density. Check independent inventories.
  m.diffusionResistanceSPerM={1e30,1e30,1e30};
  m.absorbingEndResistanceSPerM.clear();
  m.endVolumeM3={32};m.smoothDivergencePerS={std::log(8.)/2};
  const auto expansion=Get(CME::AdvanceSmoothTube(grid,2,m,{0,0,9}));
  Check(Close(expansion.numberPerM3[1],9./8,1e-14)&&
        expansion.numberPerM3[0]<1e-13&&expansion.numberPerM3[2]<1e-13&&
        expansion.balance.smoothWorkJ<0&&expansion.balance.shockWorkJ==0&&
        expansion.balance.seeds==0&&expansion.balance.numberBalanceRelative<1e-14&&
        expansion.balance.energyBalanceRelative<1e-14,"wrong smooth adiabatic expansion");
  const auto rezone=Get(CME::RemapShockTubeVolumes(
      {0,32},{0,6,14,32},expansion.numberPerM3));
  for(std::size_t j=0;j<3;++j)
    Check(Close(6*rezone[3*j]+8*rezone[3*j+1]+18*rezone[3*j+2],
        32*expansion.numberPerM3[j],1e-14),"rezone changed momentum-bin inventory");
}

void Replay(const char* deck) {
  std::string error;
  if(!RS::Configure(deck,&error)||!RS::Prepare(0,&error))throw std::runtime_error(error);
  const auto identity=RS::EventIdentity();
  const auto span=Get(RS::CapturePhysicalStep(0,30,identity));
  const RS::GeometryControls geometry{1.,5.,1e9,20000};
  constexpr double au=149597870700.;  // IAU astronomical unit [m].
  constexpr double solar=1.10*K::kSolarRadiusM, outerRadius=1.2*au;
  auto trace=Get(RS::TraceCoronalTube(span,{au,0,0},solar,outerRadius,
                                    0,geometry,.04,.9,2000));
  const auto radius=[](const RS::Position& r) { return std::hypot(r[0],r[1],r[2]); };
  const auto inner=Get(span.PrimitiveAt(trace.front(),0));
  const auto outer=Get(span.PrimitiveAt(trace.back(),0));
  Check(inner.coronalOpen&&outer.parkerExterior&&
      std::abs(radius(trace.front())-solar)<=1&&
      std::abs(radius(trace.back())-outerRadius)<=1,"trace missed its prescribed caps or the source surface");
  // Thin terminal cells left by tracing to the cap can be shorter than
  // the step's advective displacement. Merge those faces before placing
  // any inventory. The advance itself must refuse crossed material faces.
  while(radius(trace[1])-solar<5e6)trace.erase(trace.begin()+1);
  while(outerRadius-radius(trace[trace.size()-2])<50e6)trace.erase(trace.end()-2);
  // Verify the actual rotation of the exterior: the observer is internal
  // and at least one traced chord adjacent to it is nonradial.
  const auto anchor=std::find(trace.cbegin(),trace.cend(),RS::Position{au,0,0});
  Check(anchor!=trace.cend()&&anchor!=trace.cbegin()&&anchor+1<trace.cend()&&std::abs((anchor+1)->at(1))>1e3,
      "observer anchor or Parker curvature missing");
  const auto vertices=trace.size();
  const auto surfaces=Get(RS::ConnectLine(span,trace,0,1000));
  Check(surfaces.size()==1&&!surfaces[0].front.acceptedShock,"fixture is not a smooth pre-fast run");
  const auto connected=Get(RS::InspectCoronalConnection(span,trace,0,1000,geometry));
  Check(connected.kind==RS::CoronalConnectionKind::Subfast&&connected.hits.size()==1,
      "subfast material connection lost its physical classification");
  const auto missed=Get(RS::InspectCoronalConnection(span,
      {{au,0,0},{1.01*au,0,0}},0,1000,geometry));
  Check(missed.kind==RS::CoronalConnectionKind::NoIntersection&&missed.hits.empty()&&
      !RS::InspectCoronalConnection(span,trace,31,1000,geometry).ok(),
      "missing coverage or detached line became a connected patch");

  const std::vector<double> momentum{1e-21,2e-21,4e-21,8e-21};
  std::vector<double> initial(3*(vertices-1));
  // Positive number in every cell and one momentum bin. Set the
  // prescribed fixture's diffusivity explicitly; it is not event data.
  std::fill(initial.begin()+2*(vertices-1),initial.end(),1e-7);
  const RS::ParallelDiffusion diffusion=[](const RS::Position&,const RS::AmbientSample&,
                                           std::size_t bin) {
    return SEP::Core::Result<double>::Success(1.e13*(bin+1));
  };
  const auto run=Get(RS::AdvanceSmoothCoronalTube(span,trace,geometry,1.,momentum,
                                               initial,diffusion,RS::OuterTubeEnd::Absorbing));
  const auto& b=run.particles.balance;
  Check(b.numberBalanceRelative<1e-12&&b.energyBalanceRelative<1e-12&&
      b.upstreamExit>0&&b.downstreamExit>0&&b.smoothWorkJ<0&&b.shockWorkJ==0&&b.seeds==0,
      "coronal advance energy, number or boundary ledger failure");
  Check(radius(run.arrival.facesM.front())>radius(trace.front())&&
      run.arrival.arcM.back()>radius(run.arrival.facesM.back())-radius(run.arrival.facesM.front()),
      "missing advection or curved arclength");
  // Exercise the observer on the actual accepted moving Parker mesh. A
  // manufactured detector rides its internal anchor, so it stays exactly
  // on the tube even at a moving cell face. A constant test intensity has
  // an analytic exposure integral without relying on the transport output.
  const auto index=static_cast<std::size_t>(anchor-trace.cbegin());
  const Bastille::CurvedSpacecraftStep observer(run.departure.facesM,run.arrival.facesM,
      run.departure.facesM[index],run.arrival.facesM[index],1e5);
  const std::vector<double> constant(vertices-1,4.);
  const auto exposure=observer.Integrate(0,1,30,constant,constant,1);
  Check(exposure.Complete()&&std::abs(exposure.coveredSeconds-30.)<1e-10&&
        std::abs(exposure.lowerFluence[0]-120.)<1e-10&&exposure.upperFluence[0]==0.,
        "curved observer did not preserve the exposure on a moving material line");
  std::cout<<"[BDAY-ABCD-D304] PASS material mesh observer fluence="
           <<exposure.lowerFluence[0]<<" duration_s="<<exposure.coveredSeconds<<'\n';
  // Negative control for missing transport support. Check a nonpositive
  // kappa is rejected without mutating the accepted geometry or inventory.
  const auto starts=trace;
  const auto input=initial;
  const auto refused=RS::AdvanceSmoothCoronalTube(span,trace,geometry,1.,momentum,initial,
      [](const auto&,const auto&,std::size_t){return SEP::Core::Result<double>::Success(0.);},
      RS::OuterTubeEnd::Absorbing);
  Check(!refused.ok()&&trace==starts&&initial==input,"invalid diffusion reached accepted state");

  // Repeat the production call with explicit zero upper gradient. Pure
  // material motion gives no advective flux through that cap.
  const auto reflect=Get(RS::AdvanceSmoothCoronalTube(span,trace,geometry,1.,momentum,
      initial,diffusion,RS::OuterTubeEnd::ZeroGradient));
  Check(reflect.particles.balance.downstreamExit==0,"zero-gradient material end leaked");
  const auto fixed=Get(RS::AdvanceSmoothCoronalTube(span,trace,geometry,1.,momentum,
      initial,diffusion,RS::OuterTubeEnd::Absorbing,{solar,outerRadius}));
  const auto& f=fixed.particles.balance;
  // At a fixed sphere the positive wind supplies no incoming SEPs, but
  // the exterior end can lose particles by convection as well as diffusion.
  // Work in the clipped solar cell comes from div(U), independently of
  // volume growth from newly entering wind.
  Check(std::abs(radius(fixed.arrival.facesM.front())-solar)<=1&&
      std::abs(radius(fixed.arrival.facesM.back())-outerRadius)<=1&&
      fixed.metric.faceRelativeVelocityMPerS.front()>0&&
      fixed.metric.faceRelativeVelocityMPerS.back()>0&&
      f.downstreamExit>0&&f.upstreamExit>0&&
      f.numberBalanceRelative<1e-12&&f.energyBalanceRelative<1e-12&&
      std::abs(fixed.metric.smoothDivergencePerS.front()-
               std::log(fixed.arrival.volumeM3.front()/fixed.departure.volumeM3.front())/30)>1e-6,
      "fixed cap failed or charged swept volume as adiabatic work");
  std::cout<<std::setprecision(17)
           <<"[BDAY-C402] PASS vertices="<<vertices<<" number_error="<<b.numberBalanceRelative
           <<" energy_error="<<b.energyBalanceRelative<<" solar_exit="<<b.upstreamExit
           <<" outer_exit="<<b.downstreamExit<<" smooth_work_J="<<b.smoothWorkJ
           <<" arc_end_m="<<run.arrival.arcM.back()
           <<" fixed_solar_exit="<<f.upstreamExit<<" fixed_outer_exit="<<f.downstreamExit
           <<" fixed_number_error="<<f.numberBalanceRelative<<'\n';
}

void SheathReplay() {
  // Use the actual regular RH jump from the already configured analytic
  // deck. Stay near 1 AU where the analytic front is an accepted fast shock.
  constexpr double birthTime=100000, age=30;
  const auto span=Get(RS::CapturePhysicalStep(birthTime,birthTime+age,RS::EventIdentity()));
  const auto x=Get(span.LeadingPointOnRay({1,0,0},birthTime));
  const auto f=Get(span.FrontAt(x,birthTime));
  const auto connected=Get(RS::InspectCoronalConnection(span,
      {{x[0]-1e8,x[1],x[2]},{x[0]+1e8,x[1],x[2]}},birthTime,1000,
      {1.,5.,1e9,20000}));
  Check(connected.kind==RS::CoronalConnectionKind::Fast&&connected.hits.size()==1,
        "accepted jump was lost from the named material line");
  const double a=1.2,b=1.05,J=a*b*b,gamma=5./3,volume=1e18,flux=1.;
  const RS::SheathExpansion expansion{(a-1)/age,(b-1)/age,birthTime+age,gamma,1e-8,
      "manufactured-affine-expansion"};
  const auto parcel=Get(RS::MaterialSheathParcel::Admit(f,expansion,volume,flux));
  // Supply separate synthetic front and contact constraints. At the chosen
  // offset they enclose the analytic parcel for this short control. They
  // do not derive a contact depth from a spacecraft observation.
  RS::SheathSupport support{span.EventIdentity(),"manufactured-contact",birthTime,x,
      {x[0]-2e8,x[1],x[2]},2e8,1e9,2e11};
  const auto born=Get(parcel.Evaluate(support));
  support.epochS=birthTime+age;
  support.frontM=Get(span.LeadingPointOnRay({1,0,0},support.epochS));
  support.contactM={support.frontM[0]-2e8,x[1],x[2]};
  const auto grown=Get(parcel.Evaluate(support));
  // Equatorial apex on the +X axis. The normal face stretches in its
  // other two dimensions, so B_x must scale as b^-2 even though B_y
  // and B_z scale as (a b)^-1. A scalar dilution would fail this check.
  Check(Close(f.outwardNormal[0],1.,1e-13)&&
        Close(grown.magneticFieldT[0]*b*b,born.magneticFieldT[0],1e-13)&&
        Close(grown.magneticFieldT[1]*a*b,born.magneticFieldT[1],1e-13)&&
        Close(grown.magneticFieldT[2]*a*b,born.magneticFieldT[2],1e-13)&&
        Close(grown.jacobian,J,1e-13)&&
        Close(grown.volumeM3*grown.massDensityKgM3,volume*born.massDensityKgM3,1e-13)&&
        Close(grown.protonDensityPerM3*J,born.protonDensityPerM3,1e-13)&&
        Close(grown.volumeM3,J*volume,1e-13)&&
        Close(grown.pressurePa*std::pow(J,gamma),born.pressurePa,1e-13)&&
        Close(grown.divergencePerS,((a-1)/a+2*(b-1)/b)/age,1e-13)&&
        Close(grown.perpendicularAreaM2*std::hypot(grown.magneticFieldT[0],
             grown.magneticFieldT[1],grown.magneticFieldT[2]),flux,1e-13),
        "anisotropic parcel motion violates an ideal material invariant");
  auto broken=f;
  broken.downstreamMassDensityKgM3*=1.1;
  auto folding=expansion;
  folding.normalRatePerS=-2./age;
  auto outside=support;
  outside.contactM=grown.centerM;
  auto late=support;
  late.epochS+=1.;
  auto foreign=support;
  foreign.eventIdentity="another-front";
  Check(!RS::MaterialSheathParcel::Admit(broken,expansion,volume,flux).ok()&&
        !RS::MaterialSheathParcel::Admit(f,folding,volume,flux).ok()&&
        !parcel.Evaluate(outside).ok()&&!parcel.Evaluate(late).ok()&&
        !parcel.Evaluate(foreign).ok()&&!span.RequirePhysicalDownstream().ok(),
        "invalid material expansion or unavailable downstream authority was admitted");
  std::cout<<std::setprecision(17)<<"[BDAY-ABCD-A301] PASS J="<<grown.jacobian
      <<" divergence_s_inv="<<grown.divergencePerS<<" relative_mass_error="
      <<std::abs(grown.volumeM3*grown.massDensityKgM3/(volume*born.massDensityKgM3)-1.)<<'\n';
}

// Deterministic finite-volume restart fixture. The test owns on-disk
// serialization while production owns the remap, geometry and evolution.
// Epoch is elapsed SI seconds in the conditional deck's HCI realization.
struct RezoneHistory {
  double epoch=0;
  std::size_t remaps=0;
  double initialNumber=0,initialEnergy=0,solarLoss=0,outerLoss=0,momentumLoss=0;
  double energyLoss=0,smoothWork=0,maxVolumeError=0,maxNumberError=0;
  std::vector<RS::Position> faces;
  std::vector<double> density;
};

void Save(const std::filesystem::path& destination,const RezoneHistory& state,
    const std::string& identity) {
  const auto tmp=destination.string()+".tmp";
  std::ofstream out(tmp);
  out<<std::setprecision(std::numeric_limits<double>::max_digits10)
     <<"coronal-rezone-fixture-v1 "<<identity<<'\n'
     <<state.epoch<<' '<<state.remaps<<' '<<state.initialNumber<<' '<<state.initialEnergy<<' '
     <<state.solarLoss<<' '<<state.outerLoss<<' '<<state.momentumLoss<<' '
     <<state.energyLoss<<' '<<state.smoothWork<<' '<<state.maxVolumeError<<' '
     <<state.maxNumberError<<'\n'<<state.faces.size()<<' '<<state.density.size()<<'\n';
  for(const auto& x:state.faces)out<<x[0]<<' '<<x[1]<<' '<<x[2]<<'\n';
  for(double g:state.density)out<<g<<'\n';
  out.close();
  Check(static_cast<bool>(out),"coronal rezone fixture checkpoint write failed");
  std::filesystem::rename(tmp,destination);
}

RezoneHistory Load(const std::filesystem::path& path,const std::string& identity) {
  std::ifstream in(path);
  RezoneHistory state;
  std::string format,savedIdentity,trailing;
  std::size_t faces=0,values=0;
  Check(static_cast<bool>(in>>format>>savedIdentity>>state.epoch>>state.remaps
      >>state.initialNumber>>state.initialEnergy>>state.solarLoss>>state.outerLoss
      >>state.momentumLoss>>state.energyLoss>>state.smoothWork>>state.maxVolumeError
      >>state.maxNumberError>>faces>>values)&&
      format=="coronal-rezone-fixture-v1"&&savedIdentity==identity&&
      faces>=3&&faces<=2000&&values==3*(faces-1),
      "foreign or malformed coronal rezone checkpoint");
  state.faces.resize(faces);
  state.density.resize(values);
  for(auto& x:state.faces)Check(static_cast<bool>(in>>x[0]>>x[1]>>x[2]),"missing coronal restart faces");
  for(auto& g:state.density)Check(static_cast<bool>(in>>g),"missing coronal restart density");
  Check(!(in>>trailing),"trailing data in coronal rezone checkpoint");
  return state;
}

std::array<long double,2> Inventory(const std::vector<double>& volume,
    const std::vector<double>& density,const std::vector<double>& momentum) {
  // Independently sum the per-bin kinetic energy and particle inventories
  // [J, protons]. K=(pc)^2/(sqrt((pc)^2+(mc^2)^2)+mc^2) avoids cancellation.
  const long double c=K::kSpeedOfLightMPerS;
  const long double rest=K::kProtonMassKg*c*c;
  long double count=0,energy=0;
  for(std::size_t j=0;j+1<momentum.size();++j) {
    const auto pc2=c*c*static_cast<long double>(momentum[j])*momentum[j+1];
    const auto kinetic=pc2/(std::sqrt(rest*rest+pc2)+rest);
    for(std::size_t i=0;i<volume.size();++i) {
      const auto n=static_cast<long double>(volume[i])*density[j*volume.size()+i];
      count+=n;
      energy+=n*kinetic;
    }
  }
  return {count,energy};
}

void RezoneReplay(const char* deck,const std::filesystem::path& directory,bool restart,int rank) {
  std::string error;
  if(!RS::Configure(deck,&error)||!RS::Prepare(0,&error))throw std::runtime_error(error);
  const auto identity=RS::EventIdentity();
  constexpr double dt=30,stop=180,checkpoint=90;  // Covered pre-fast time [s].
  const auto original=Get(RS::CapturePhysicalStep(0,dt,identity));
  const RS::GeometryControls controls{1.,15.,1e9,20000};
  constexpr double au=149597870700.;
  constexpr RS::FixedCoronalCaps caps{1.10*K::kSolarRadiusM,1.2*au};
  const auto radius=[](const RS::Position& x) { return std::hypot(x[0],x[1],x[2]); };
  auto reference=Get(RS::TraceCoronalTube(original,{au,0,0},caps.solarRadiusM,
      caps.outerRadiusM,0,controls,.06,.9,2000));
  const auto guard=original.SpeedBoundMPerS()*dt+controls.positionToleranceM;
  while(radius(reference[1])-caps.solarRadiusM<2*guard)reference.erase(reference.begin()+1);
  // Keep the last interior reference face a little over one guarded
  // displacement from the cap so several remaps occur in this short test.
  while(caps.outerRadiusM-radius(reference[reference.size()-2])<2*guard)
    reference.erase(reference.end()-2);
  reference.insert(reference.end()-1,Get(RS::TraceSunwardToRadius(original,reference.back(),
                    caps.outerRadiusM-1.35*guard,0,controls,.9)));
  RS::FixedCoronalRezone policy{{},.01};
  for(const auto& x:reference)policy.referenceFaceRadiiM.push_back(radius(x));
  policy.referenceFaceRadiiM.front()=caps.solarRadiusM;
  policy.referenceFaceRadiiM.back()=caps.outerRadiusM;
  const std::vector<double> momentum{1e-21,2e-21,4e-21,8e-21};
  const RS::ParallelDiffusion diffusion=[](const auto&,const auto&,std::size_t j) {
    return SEP::Core::Result<double>::Success(1e13*(j+1));
  };
  RezoneHistory state;
  if(restart) {
    state=Load(directory/"restart.txt",identity);
    Check(state.epoch==checkpoint,"rezone checkpoint has wrong epoch");
  } else {
    state.faces=reference;
    // The first rezone must also change the number of cells. Remove one
    // original face before assigning densities so that old and accepted
    // momentum-major strides differ and an off-by-one remap is observable.
    state.faces.erase(state.faces.begin()+state.faces.size()/3);
    // Manufacture a positive inventory and a face close enough to the
    // outer boundary for the original fixed-cap advance to refuse it.
    state.faces[state.faces.size()-2]=Get(RS::TraceSunwardToRadius(original,reference.back(),
                         caps.outerRadiusM-1e6,0,controls,.9));
    const auto cells=state.faces.size()-1;
    for(std::size_t j=0;j<3;++j)
      for(std::size_t i=0;i<cells;++i)
        state.density.push_back((j+1)*(i+1)*1e-8);
    const auto rejected=RS::AdvanceSmoothCoronalTube(original,state.faces,controls,1.,momentum,
        state.density,diffusion,RS::OuterTubeEnd::Absorbing,caps);
    Check(!rejected.ok()&&rejected.status.message.find("fixed-radius cap")!=std::string::npos,
        "unrezoned swept face was not rejected");
    // Insist on an independent inventory at the original geometry. This
    // trial measures departure volumes and publishes no physical step.
    const auto shortView=Get(RS::CapturePhysicalStep(0,.1,identity));
    const auto shortStep=Get(RS::AdvanceSmoothCoronalTube(shortView,state.faces,controls,1.,momentum,
        state.density,diffusion,RS::OuterTubeEnd::Absorbing,caps));
    const auto start=Inventory(shortStep.departure.volumeM3,state.density,momentum);
    state.initialNumber=static_cast<double>(start[0]);
    state.initialEnergy=static_cast<double>(start[1]);
    // A too-tight explicit chord-error policy must fail before transport.
    const RS::FixedCoronalRezone tooStrict{policy.referenceFaceRadiiM,1e-16};
    const auto refused=RS::AdvanceSmoothCoronalTube(original,state.faces,controls,1.,momentum,
        state.density,diffusion,RS::OuterTubeEnd::Absorbing,caps,&tooStrict);
    Check(!refused.ok()&&refused.status.message.find("chord-volume change")!=std::string::npos&&
        Inventory(shortStep.departure.volumeM3,state.density,momentum)==start,
        "failed rezone did not preserve the previous inventory");
  }
  std::array<long double,2> current{};
  for(;state.epoch<stop;) {
    const auto next=state.epoch+dt;
    const auto span=Get(RS::CapturePhysicalStep(state.epoch,next,identity));
    const auto step=Get(RS::AdvanceSmoothCoronalTube(span,state.faces,controls,1.,momentum,
        state.density,diffusion,RS::OuterTubeEnd::Absorbing,caps,&policy));
    if(state.epoch==checkpoint) {
      const RS::PassiveCoronalState saved{identity,state.epoch,1.,state.faces,momentum,state.density};
      auto stale=saved;
      stale.epochS+=1.;
      Check(!RS::StagePassiveCoronalStep(span,stale,controls,diffusion,
           RS::OuterTubeEnd::Absorbing,caps,&policy).ok(),"stale passive checkpoint admitted");
      // One rank refuses after coefficients are evaluated. Other ranks
      // finish their detached trials. Collective veto must preserve the
      // actual checkpoint on every rank. Retry the same physical interval.
      const auto trialDiffusion=[&](const auto& x,const auto& bg,std::size_t bin) {
        return rank==0?SEP::Core::Result<double>::Success(-1.):diffusion(x,bg,bin);
      };
      const auto trial=RS::StagePassiveCoronalStep(span,saved,controls,trialDiffusion,
          RS::OuterTubeEnd::Absorbing,caps,&policy);
      const int success=trial.ok()?1:0;
      int agree=0;
      MPI_Allreduce(&success,&agree,1,MPI_INT,MPI_MIN,MPI_COMM_WORLD);
      Check(agree==0&&saved.densityPerM3==state.density&&saved.facesM==state.faces&&
            saved.epochS==state.epoch,"collective rejection changed the saved branch");
      const auto retry=Get(RS::StagePassiveCoronalStep(span,saved,controls,diffusion,
          RS::OuterTubeEnd::Absorbing,caps,&policy));
      Check(retry.arrival.epochS==next&&retry.arrival.facesM==step.arrival.facesM&&
            retry.arrival.densityPerM3==step.particles.numberPerM3&&
            retry.balance.smoothWorkJ==step.particles.balance.smoothWorkJ&&
            retry.balance.seeds==0.&&retry.balance.shockWorkJ==0.,
            "passive retry diverged from the independent direct evolution");
      std::cout<<"[BDAY-ABCD-A401] PASS stale checkpoint refused, MPI veto preserved prefix and retry replayed once\n";
    }
    state.epoch=next;
    if(step.rezone) {
      Check(step.rezone->epochS==next-dt,"rezone elapsed a physical step");
      Check(step.rezone->oldCells==state.faces.size()-1&&
          step.rezone->newCells==step.departure.volumeM3.size()&&
          step.rezonedDepartureDensityPerM3.size()==3*step.rezone->newCells&&
          (next!=dt||step.rezone->oldCells!=step.rezone->newCells),
          "rezone did not publish its accepted departure geometry and densities");
      ++state.remaps;
      state.maxVolumeError=std::max(state.maxVolumeError,step.rezone->maximumCellVolumeChangeRelative);
      state.maxNumberError=std::max(state.maxNumberError,step.rezone->numberBalanceRelative);
    }
    const auto& b=step.particles.balance;
    state.solarLoss+=b.upstreamExit;
    state.outerLoss+=b.downstreamExit;
    state.momentumLoss+=b.momentumExit+b.smoothLowerExit+b.smoothUpperExit;
    state.energyLoss+=b.upstreamEnergyJ+b.downstreamEnergyJ+b.momentumExitEnergyJ+b.smoothExitEnergyJ;
    state.smoothWork+=b.smoothWorkJ;
    state.faces=step.arrival.facesM;
    state.density=step.particles.numberPerM3;
    current=Inventory(step.arrival.volumeM3,state.density,momentum);
    Check(std::abs(radius(state.faces.front())-caps.solarRadiusM)<=controls.positionToleranceM&&
        std::abs(radius(state.faces.back())-caps.outerRadiusM)<=controls.positionToleranceM&&
        b.numberBalanceRelative<1e-12&&b.energyBalanceRelative<1e-12&&
        b.seeds==0&&b.shockWorkJ==0,"rezoned advance lost a cap or its physical ledger");
    if(rank==0&&!restart&&state.epoch==checkpoint)Save(directory/"restart.txt",state,identity);
  }
  const auto numberError=std::abs(current[0]+state.solarLoss+state.outerLoss+state.momentumLoss-
      state.initialNumber)/state.initialNumber;
  const auto energyError=std::abs(current[1]+state.energyLoss-state.smoothWork-
      state.initialEnergy)/state.initialEnergy;
  Check(state.remaps>=3&&state.solarLoss>0&&state.outerLoss>0&&state.smoothWork<0&&
      numberError<1e-12&&energyError<1e-12&&state.maxNumberError<1e-12&&
      state.maxVolumeError<policy.maximumCellVolumeChangeRelative,"repeated rezone ledger mismatch");
  if(rank==0)Save(directory/(restart?"final-resumed.txt":"final-whole.txt"),state,identity);
  std::cout<<std::setprecision(17)<<"[BDAY-C404] PASS steps="<<stop/dt<<" remaps="<<state.remaps
           <<" maximum_volume_change="<<state.maxVolumeError<<" maximum_remap_number_error="
           <<state.maxNumberError<<" number_error="<<numberError<<" energy_error="<<energyError<<'\n';
}
}

int main(int argc,char** argv) {
  MPI_Init(&argc,&argv);
  int rank=0;MPI_Comm_rank(MPI_COMM_WORLD,&rank);
  try {
    Check(argc==2||argc==4,"usage: coronal-transport CONDITIONAL_EVENT [--rezone|--resume OUTPUT_DIR]");
    if(argc==4) {
      const std::string mode=argv[2];
      Check(mode=="--rezone"||mode=="--resume","unknown coronal transport check");
      RezoneReplay(argv[1],argv[3],mode=="--resume",rank);
    } else {
      Benchmarks();
      std::cout<<"[BDAY-C401] PASS smooth material volume, adiabatic work and signed end losses\n";
      Replay(argv[1]);
      SheathReplay();
    }
    MPI_Finalize();
    return 0;
  } catch(const std::exception& error) {
    std::cerr<<"coronal transport rank "<<rank<<": "<<error.what()<<'\n';
    MPI_Abort(MPI_COMM_WORLD,1);
    return 1;
  }
}
