#include "sep_a5_split_probe.h"
#include "a5_shared_orbit_input.h"
#include "sep_a5_chronology_geometry.h"
#include "../util/sep_finite_wave_a5_lattice.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
namespace F = SEP::Validation::FiniteWaveEnergy;
namespace A = F::A5;
namespace L = F::A5Lattice;
namespace W = A::PW;
namespace K = A::WKB;
namespace RC = SEP::Transport::ResonantCollision;
using Image = std::shared_ptr<const W::Snapshot>;
using Deck = A5OrbitInput::Deck;

void Require(bool condition,const std::string& message) {
  if (!condition) throw std::runtime_error(message);
}
void Require(const SEP::Transport::Status& s) { Require(s.ok(),s.message); }

Image Origin(const Deck& d) {
  W::Initialization in;
  in.grid.centersPerM = {std::sqrt(d.edges[0]*d.edges[1])};
  in.grid.logWidth = std::log(d.edges[1]/d.edges[0]);
  in.plus.known=in.minus.known=true;
  in.plus.leftFraction=0; // the positive-pitch, along-B orbit selects right helicity.
  in.plus.provenance=in.minus.provenance="S1 right-polarized branch";
  in.geometryGeneration=1;
  in.initializerProvenance=in.configurationFingerprint=in.backgroundIdentity="S1 static material tube";
  in.vacuumPermeabilityHPerM=d.permeability;
  W::InitialCell c;
  c.meanMagneticFieldT=d.field; c.volumeM3=d.volume;
  c.massDensityKgM3=std::pow(d.field/d.alfven,2)/d.permeability;
  c.ePlusJ=d.waves[0];
  c.domain.authority=RC::DomainAuthority::ValidationStudy;
  c.domain.provenance="S1 fixed, homogeneous, single proton orbit";
  in.cells={c};
  const auto made=W::PrepareInitialization(in);
  Require(made.status); return made.snapshot;
}

W::EvolutionMetadata Metadata(const Image& previous,double time) {
  W::EvolutionMetadata m;
  m.epochS=m.validUntilS=time;
  m.backgroundIdentity=previous->backgroundIdentity;
  m.geometryGeneration=previous->geometryGeneration;
  m.operationProvenance="S1 homogeneous one-cell split";
  return m;
}

// Reservoirs and the escaped-wave account are captured once from W0, before
// the open unsplit pre-roll. Only pass the actually evolved interior to the
// donor. Resetting the reservoir from the interior changes the continuum limit.
struct Donor {
  Image origin,current;
  K::InitialReservoir lower,upper;
  K::ExternalSpectralAccount account;
  A::TubeDeck tube;
  explicit Donor(const Image& first):origin(first),current(first) {
    const auto lo=K::CaptureInitialReservoir(*first,0,K::Side::Lower);
    const auto hi=K::CaptureInitialReservoir(*first,0,K::Side::Upper);
    const auto ext=K::BeginExternalAccount(*first);
    Require(lo.status); Require(hi.status); Require(ext.status);
    lower=lo.reservoir; upper=hi.reservoir; account=ext.account;
    tube.faceLabelsM={0.,2.e8};
  }
  void SetEnergy(long double energy,double epoch) {
    auto updated=current->cells;
    updated[0].magneticEnergyJ[1][0]=static_cast<double>(energy);
    const auto result=W::PrepareEvolutionCandidate(*current,updated,Metadata(current,epoch));
    Require(result.status);
    current=result.snapshot;
    account.lastSnapshotIdentity=current->identity;
  }
  double Advance(long double& energy,double dt) {
    SetEnergy(energy,current->epochS);
    const double end=current->epochS+dt;
    auto geo=A::PrepareGeometry(tube,*origin,*current,end);
    Require(geo.status); geo.tube.lower=lower; geo.tube.upper=upper;
    K::Interval interval;
    interval.durationS=dt; interval.target=Metadata(current,end);
    interval.externalBefore=account; interval.tubes={geo.tube};
    interval.geometryMode=K::GeometryMode::MaterialTube; interval.zeroExteriorSpectralIncoming=true;
    const auto stage=K::PrepareInterval(*current,interval);
    Require(stage.status);
    current=stage.candidate.snapshot;
    account=stage.externalAfter;
    energy=current->cells[0].magneticEnergyJ[1][0];
    Require(stage.maximumSpatialDonorFraction>0 && stage.maximumSpatialDonorFraction<=1,
            "invalid reported donor CFL fraction");
    return stage.maximumSpatialDonorFraction;
  }
};

L::Lattice Lattice(const Deck& d,const Image& origin) {
  auto view=W::CollisionView(*origin,0);
  Require(view.status);
  // The grid initialization uses center/width for WKB geometry. The collision
  // setup uses the exact same stored edge doubles as W1's FWE25 lattice.
  view.spectrum.kEdgesPerM=d.edges;
  RC::Particle p;
  p.massKg=d.mass; p.chargeC=d.charge;
  p.parallelMomentumKgMPerS=d.parallel; p.perpendicularMomentumKgMPerS=d.perpendicular;
  F::MultiBinOptions opts;
  opts.lowerWavePitch=d.lower; opts.upperWavePitch=d.upper;
  opts.lowerStops=opts.upperStops=true; opts.particleWeight=1; opts.maximumPitchStep=1./32;
  std::vector<double> z;
  for (double x=d.lower;x<=d.upper;x+=opts.maximumPitchStep) z.push_back(x);
  return L::Assemble(view.spectrum,RC::Branch::AlongB,p,opts,z);
}
}

std::vector<A5SplitRow> RunA5SplitProbe(const std::string& deck,const std::string& initial,
                                       const std::string& csv) {
  const auto d=A5OrbitInput::Read(deck);
  Require(d.edges.size()==2 && d.waves.size()==1 && d.waves[0]==4*d.quantum,"S1 requires the W1 reservoir");
  const auto origin=Origin(d);
  const auto lattice=Lattice(d,origin);
  std::ifstream input(initial);
  L::State y0(lattice.nodes+1);
  for (auto& x:y0) Require(static_cast<bool>(input>>x) && std::isfinite(x) && x>=0,"invalid S1 start");
  std::string extra;
  Require(!(input>>extra) && std::fabs(std::accumulate(y0.begin(),y0.end()-1,0.L)-1)<1e-13L,
          "invalid S1 initial count");
  y0.back()*=d.quantum;
  std::ofstream out(csv);
  out << std::setprecision(std::numeric_limits<long double>::max_digits10)
      << "scheme,steps,omega,stopped,max_stage_cfl,donor_calls\n";
  const F::A5Reference::ErrorControl tol{1e-13L,1e-17L,d.quantum*1e-16L,1};
  const long double rate=d.alfven/2e8;
  std::vector<A5SplitRow> rows;
  for (const std::string scheme:{"Strang-exact","Strang-donor","Lie-exact","Lie-donor"}) {
    const bool strang=scheme.find("Strang")==0, donor=scheme.find("donor")!=std::string::npos;
    for (int steps:{8,16,32,64,128}) {
      auto y=y0;
      Donor stage(origin);
      stage.SetEnergy(y.back(),d.times[0]);
      const double dt=d.times[1]/steps,dtBoundary=strang?dt/2:dt;
      unsigned donorCalls=0;
      double cfl=0;
      const auto supply=[&]() {
        if (donor) {
          cfl=std::max(cfl,stage.Advance(y.back(),dtBoundary));
          ++donorCalls;
        } else {
          // Exact solution of dW/dt = (v_A/L)(W_res-W) in joules.
          y.back()+=-std::expm1(-rate*dtBoundary)*(d.waves[0]-y.back());
        }
      };
      for (int i=0;i<steps;++i) {
        if (strang) supply();
        // One production-rate master equation for the collision law and
        // absorbing stops; magnetic work is -N/2 times each proton's gain.
        y=L::Advance(lattice,y,dt,d.weight,tol);
        supply();
      }
      const A5SplitRow row{scheme,steps,y.back()/d.quantum,y.front()+y[lattice.nodes-1],cfl,donorCalls};
      rows.push_back(row);
      out<<scheme<<','<<steps<<','<<row.omega<<','<<row.stopped
         <<','<<cfl<<','<<donorCalls<<'\n';
    }
  }
  out.close();
  Require(static_cast<bool>(out),"failed to write S1 refinement CSV");
  return rows;
}
