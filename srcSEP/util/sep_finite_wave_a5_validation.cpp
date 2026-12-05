#include "sep_finite_wave_a5_validation.h"
#include "sep_finite_wave_a5_assets.h"
#include "sep_finite_wave_a5_lattice_case.h"
#include "src/general/input/amps_input_digest.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <sstream>

namespace SEP { namespace Testing {
namespace {
namespace L=Validation::FiniteWaveEnergy::A5Lattice;
namespace R=Validation::FiniteWaveEnergy::A5Reference;
using L::Real;
using Input=A5OrbitInput::Deck;
constexpr Real RateAllowance=128*std::numeric_limits<double>::epsilon();

struct Limit {
  unsigned level,cut;
  int quantity; // -1 = stopped mass; 0 and 1 in order of increasing pitch.
  double lattice,continuum,temporal,spatial,order;
};
using Limits=std::map<std::string,std::vector<Limit>>;

void Require(bool condition,const std::string& reason) {
  if (!condition) throw std::runtime_error(reason);
}

Limits ReadLimits(const std::string& root) {
  // Hash *before* parsing. These fingerprints pin the SI inputs, each
  // independent numerical source and the small numeric-only table
  // rendered from the accepted JSON. Native ranks need no Python or SciPy.
  for (const auto& asset:FWE25Assets::Files) {
    std::ifstream in(root+"/"+asset.name,std::ios::binary);
    const std::string bytes((std::istreambuf_iterator<char>(in)),{});
    Require(in.is_open() && !in.bad() && AMPS::InputDigest::Sha256Hex(bytes)==asset.sha256,
            std::string("missing or stale FWE25 asset ")+asset.name);
  }
  std::ifstream in(root+"/validation/physics/a5_reference/FWE25.limits");
  std::string schema,label;
  in>>schema;
  Require(schema=="A5-FWE25-v1","invalid FWE25 numeric table");
  Limits result;
  Limit l{};
  while (in>>label) {
    Require(bool(in>>l.level>>l.cut>>l.quantity>>l.lattice>>l.continuum>>l.temporal>>l.spatial>>l.order),
            "incomplete FWE25 limit row");
    result[label].push_back(l);
  }
  for (auto name:{"W1","E1","E1-C1"})
    Require(result.at(name).size()==24,"incorrect FWE25 observable membership");
  return result;
}

struct Metrics {
  std::size_t rates=0,links=0,histories=0,badRate=0,badHistory=0,badOrder=0,badC1=0;
  Real maxRate=0, maxLink=0;
};

struct Analytic {
  R::Orbit orbit;
  R::State normalization;
  Real h,speedOfLight;
  bool mixedEdge;

  Analytic(const Input& d,unsigned level,bool c1)
      :orbit(R::MakeOrbit(d.parallel,d.perpendicular,d.mass,d.light,d.alfven)),
       h(1/Real(level)),speedOfLight(d.light),mixedEdge(c1) {
    for (std::size_t b=0;b<d.waves.size();++b)
      normalization.push_back(std::acos(-1.L)*d.permeability*d.charge*d.charge/
                              (d.volume*(Real(d.edges[b+1])-d.edges[b])));
  }
  std::size_t DebitBin(Real z,int sign) const {
    // The midpoint of the directed pitch link is strictly inside the
    // traversed bin. For positive pitch, k decreases as zeta increases.
    return normalization.size()==2 && (z+sign*h/2)<0.625L ? 1 : 0;
  }
  Real Coefficient(Real z,int sign,std::size_t b) const {
    // q_s = sum_b Q_{s,b} W_b. The closed form follows A2/A3 directly:
    // J=Gamma^2 (E'+u p' z) p'/c^2, D_b/W_b=A_b(1-z²)/(zJ), and
    // q_s=D_s(1+s h beta/2)/h² where beta=-2z/(1-z²)-1/z.
    const Real share=mixedEdge && z==0.625L ? 0.5L : (b==DebitBin(z,sign)?1.L:0.L);
    const Real j=orbit.gamma*orbit.gamma*(orbit.waveEnergyJ+orbit.waveSpeed*orbit.waveMomentum*z)*
                 orbit.waveMomentum/(speedOfLight*speedOfLight);
    const Real beta=-2*z/(1-z*z)-1/z;
    return share*normalization[b]*(1-z*z)/(z*j)*(1+sign*h*beta/2)/(h*h);
  }
};

Real Error(Real actual,Real expected) {
  if (!std::isfinite(actual) || !std::isfinite(expected)) return std::numeric_limits<Real>::infinity();
  // Mathematical zero allows exactly zero, including an absorbing stop
  // and a power bin a particular directed rate never reads.
  if (expected==0) return actual==0?0:std::numeric_limits<Real>::infinity();
  return std::abs((actual-expected)/expected);
}

void AuditRates(const L::Lattice& lattice,const Input& d,const Analytic& formula,
                const std::string& name,unsigned level,std::ostream& out,Metrics& m) {
  // Calibration independently specifies which magnetic energy is doubled.
  // Checking q against the energy reported by the implementation alone
  // would accept a missing probe whose readback was repeated in its place.
  const std::size_t bins=d.waves.size(),variants=1+bins+(bins>1?1:0);
  Require(lattice.nodes==level/2+1 && lattice.probes.size()==lattice.nodes*variants,
          "incorrect FWE25 pitch-mesh or power-probe membership");
  for (std::size_t n=0;n<lattice.probes.size();++n) {
    const auto& p=lattice.probes[n];
    const auto node=n/variants,variant=n%variants;
    const bool stopped=(node==0 || node+1==lattice.nodes);
    const Real z=Real(d.lower)+node*formula.h;
    if (p.node!=node || p.stopped!=stopped || p.pitch!=z ||
        p.atInterface!=(bins==2 && z==0.625L)) ++m.badRate;
    Require(p.energiesJ.size()==bins,"incorrect FWE25 probe energy-vector length");
    for(std::size_t b=0;b<bins;++b) {
      const Real expected=d.waves[b]*((variant==b+1 || variant>bins)?2:1);
      if(p.energiesJ[b]!=expected) ++m.badRate;
    }
    for (unsigned dir=0;dir<2;++dir) {
      const int sign=dir?1:-1;
      Real ref=0;
      if (!stopped)
        for(std::size_t b=0;b<d.waves.size();++b) ref+=p.energiesJ[b]*formula.Coefficient(z,sign,b);
      const Real e=Error(p.ratesPerS[dir],ref);
      if (e>RateAllowance || (!stopped && p.paymentBin[dir]!=formula.DebitBin(z,sign))) ++m.badRate;
      m.maxRate=std::max(m.maxRate,e); ++m.rates;
    }
  }
  for (const auto& link:lattice.links) {
    const int sign=link.target>link.source?1:-1;
    const Real z=Real(d.lower)+link.source*formula.h;
    const auto paid=formula.DebitBin(z,sign);
    const Real work=formula.orbit.gamma*formula.orbit.waveSpeed*formula.orbit.waveMomentum*sign*formula.h;
    for (std::size_t b=0;b<d.waves.size();++b) {
      const Real ref=formula.Coefficient(z,sign,b);
      const Real e=Error(link.ratePerJ[b],ref);
      if(e>RateAllowance || link.paymentBin!=paid || Error(link.particleGainJ,work)>RateAllowance) ++m.badRate;
      out<<name<<','<<level<<','<<link.source<<','<<link.target<<','<<b<<','<<link.paymentBin
         <<','<<paid<<','<<link.ratePerJ[b]<<','<<ref<<','<<e<<','<<link.particleGainJ<<','<<work<<'\n';
      m.maxLink=std::max(m.maxLink,e); ++m.links;
    }
  }
}

void AuditHistory(const L::OrbitReadback& produced,const Input& d,const std::string& name,
                  unsigned level,const std::vector<Limit>& limits,std::map<std::pair<unsigned,int>,Real>& prev,
                  std::ostream& out,Metrics& m) {
  for(const auto& l:limits) if(l.level==level) {
    const auto& cut=produced.cuts.at(l.cut-1);
    Require(cut.timeS==d.times.at(l.cut-1),"incorrect physical time in FWE25 readback");
    const Real measured=l.quantity<0?cut.stopped:cut.omega.at(static_cast<std::size_t>(l.quantity));
    const Real difference=measured-l.continuum;
    const auto key=std::make_pair(l.cut,l.quantity);
    const bool c1=name=="E1-C1";
    if (!std::isfinite(measured) || std::abs(measured-l.lattice)>l.temporal ||
        (!c1 && std::abs(difference)>l.spatial)) ++m.badHistory;
    Real order=0;
    if(level>32) {
      order=std::log2(std::abs(prev.at(key)/difference));
      if(!c1 && (!std::isfinite(order) || std::abs(order-l.order)>0.01L)) ++m.badOrder;
    }
    // C1 applies an arithmetic mean at the interface. Its lower-pitch
    // bin remains many spatial-error bounds from the correct continuum
    // even on the finest mesh. The sensitivity requirement concerns t2,t3.
    if(c1 && level==256 && l.quantity==0 &&
       (!(std::abs(difference)>10*l.spatial) || !(order<1.99L))) ++m.badC1;
    prev[key]=difference;
    out<<name<<','<<level<<','<<l.cut<<','<<l.quantity<<','<<measured<<','<<l.lattice<<','
       <<l.temporal<<','<<l.continuum<<','<<difference<<','<<l.spatial<<','<<order<<','<<l.order<<'\n';
    ++m.histories;
  }
}

Result Run() {
  Result result;
  result.id="FWE25";
#ifdef SRCSEP_FWE_A5_SOURCE_DIR
  const std::string root=SRCSEP_FWE_A5_SOURCE_DIR;
#else
  const std::string root="srcSEP";
#endif
  const std::string source=root+"/validation/physics/a5_reference/";
  const auto dir=GetExecutionContext().artifactDirectory;
  Limits limits;
  std::map<std::string,Input> decks;
  try {
    Require(!dir.empty(),"FWE25 needs a rank-local artifact directory");
    limits=ReadLimits(root);
    for(auto name:{"W1","E1"}) decks.emplace(name,A5OrbitInput::Read(source+name+".inputs"));
  } catch(const std::exception& ex) {result.status=Status::Error;result.message=ex.what();return result;}
  try {
    std::ofstream nodes(dir+"/FWE25-node-rates.csv"),history(dir+"/FWE25-history.csv");
    nodes.exceptions(std::ios::failbit|std::ios::badbit);history.exceptions(std::ios::failbit|std::ios::badbit);
    nodes<<std::setprecision(std::numeric_limits<Real>::max_digits10)
         <<"fixture,inverse_h,node,target,power_bin,kernel_paid,reference_paid,kernel_per_J_s,reference_per_J_s,error,kernel_work_J,reference_work_J\n";
    history<<std::setprecision(std::numeric_limits<Real>::max_digits10)
           <<"fixture,inverse_h,cut,quantity,kernel,lattice,temporal_limit,continuum,signed_error,spatial_limit,order,reference_order\n";
    Metrics m;
    for(std::string label:{"W1","E1","E1-C1"}) {
      const auto& deck=decks.at(label=="W1"?"W1":"E1");
      std::map<std::pair<unsigned,int>,Real> previous;
      for(unsigned h:{32u,64u,128u,256u}) {
        const auto produced=L::RunOrbitCase(dir,label,h/2,&deck);
        AuditRates(produced.lattice,deck,Analytic(deck,h,label=="E1-C1"),label,h,nodes,m);
        AuditHistory(produced,deck,label,h,limits.at(label),previous,history,m);
      }
    }
    nodes.close();history.close();
    result.configuration={"reference_sha256=3cb511ff4a00ed98cca5031706805e8796ff3abc6f7471bfc64d8e70afcd5036",
                          "review_sha256=bb7e3756c2dfea14ee39f722e26aab0b71d49818b70d823a37cf517c350c3e17",
                          "plasma-frame seconds; magnetic joules; deterministic A3 rates"};
    result.metrics={{"signed_rate_count",double(m.rates),4880,"==","rates"},
                    {"directed_coefficient_count",double(m.links),2360,"==","coefficients"},
                    {"history_coordinate_count",double(m.histories),72,"==","coordinates"},
                    {"maximum_signed_rate_error",double(m.maxRate),double(RateAllowance),"<=","relative"},
                    {"maximum_generator_error",double(m.maxLink),double(RateAllowance),"<=","relative"},
                    {"rate_or_payment_violations",double(m.badRate),0,"==","checks"},
                    {"history_violations",double(m.badHistory),0,"==","checks"},
                    {"order_violations",double(m.badOrder),0,"==","checks"},
                    {"C1_violations",double(m.badC1),0,"==","checks"}};
    result.artifacts={dir+"/FWE25-node-rates.csv",dir+"/FWE25-history.csv"};
    const bool pass=m.rates==4880 && m.links==2360 && m.histories==72 &&
                    !m.badRate && !m.badHistory && !m.badOrder && !m.badC1;
    result.status=pass?Status::Pass:Status::Fail;
    result.message=pass?"Signed A3 lattice rates, W1/E1 continuum and arithmetic-mean control agree with reviewed limits.":
                        "FWE25 numerical criterion failed; inspect the node and temporal histories.";
  } catch(const std::ios_base::failure& ex) {result.status=Status::Error;result.message=ex.what();}
    catch(const std::exception& ex) {result.status=Status::Fail;result.message=ex.what();}
  return result;
}
}

Descriptor FiniteWave25Descriptor() {
  Descriptor d;
  d.id="FWE25";d.group="FWE";d.name="Continuum limit of the one-branch shared-bin generator";
  d.description="Verify production A3 rates, magnetic work, continuum limits and the arithmetic-mean control on W1 and E1.";
  d.initialization=InitializationLevel::None;d.runtime=RuntimeClass::Routine;
  d.supportedBuildModes="standalone C++11 and linked AMPS MPI callbacks";
  d.seedCapability=SeedCapability::Deterministic;d.repeatSupported=true;
  d.seedPolicy="deterministic lattice integration; no random draws";
  d.stateIsolation="private SI orbit and magnetic bins; rank-local evidence";
  d.tags={"finite-wave-energy","controlled-verification","continuum"};d.callback=Run;
  return d;
}
}}
