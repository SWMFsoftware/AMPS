#include "sep_two_frame_energy_grid.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace SEP { namespace Turbulence { namespace EnergyGrid {
namespace {
using Transport::Status;
using Transport::StatusCode;
using Real=long double;
constexpr Real Low=.20L, High=.85L, Pi=3.141592653589793238462643383279502884L;
Status Invalid(const char* message) {return Status::Error(StatusCode::InvalidArgument,message);}
Status Unresolved(const char* message) {return Status::Error(StatusCode::UnresolvedCoefficient,message);}
bool Positive(Real x) {return x>0 && std::isfinite(x);}
struct Row {int first,last; std::size_t offset;};
}

Status Build(const LegacyRates::Background& plasma,double volume,int n,Real plus,Real minus,Graph* output) {
  if (!output || n<2 || n>8192 || !Positive(volume) || !(plus>=Low && plus<=High && minus>=Low && minus<=High) ||
      !Positive(plasma.magneticFieldT) || !Positive(plasma.protonMassKg) || !Positive(plasma.protonChargeC) ||
      !Positive(plasma.massDensityKgPerM3) || !Positive(plasma.permeability) || !Positive(plasma.lightSpeedMPerS))
    return Invalid("finite energy lattice requires an in-box anchor, positive SI plasma and 2..8192 cells");
  Graph g;
  g.resolution=n; g.width=(High-Low)/n; g.v0=2e6L; g.protonMass=plasma.protonMassKg;
  g.alfven=plasma.magneticFieldT/std::sqrt(Real(plasma.permeability)*plasma.massDensityKgPerM3);
  const Real c=plasma.lightSpeedMPerS, beta=g.alfven/c;
  if (!(beta>0 && beta<1)) return Invalid("energy grid needs subluminal waves");
  g.gammaA=1/std::sqrt((1-beta)*(1+beta));
  const Real ga2=g.gammaA*g.gammaA, rel=2*ga2-1, d=2*ga2*g.alfven/g.v0;
  const Real off=2*std::pow(g.gammaA*g.alfven/g.v0,2), s=std::pow(g.v0/c,2);
  const auto slope=[&](Real y){return d*std::sqrt(y*(2+s*y));};
  const auto center=[&](Real y){return rel*y+off;};
  if (!(Positive(slope(High)) && std::isfinite(center(High))))
    return Unresolved("unrepresentable transformed energy range");
  if (std::abs(minus-center(plus))>slope(plus)) return Invalid("anchor outside physical pitch range");
  // For each fixed y, the Lorentz transform gives z=center(y)+slope(y)*x,
  // |x|<=1. Keep only these physical nodes; valid j are contiguous. Branch
  // + changes j at fixed i, branch − changes i at fixed j. A regular anchored
  // lattice never introduces arbitrarily short links after a branch switch.
  const int imin=static_cast<int>(std::ceil((Low-plus)/g.width));
  const int imax=static_cast<int>(std::floor((High-plus)/g.width));
  const int jmin=static_cast<int>(std::ceil((Low-minus)/g.width));
  const int jmax=static_cast<int>(std::floor((High-minus)/g.width));
  std::vector<Row> rows;
  bool found=false;
  for (int i=imin;i<=imax;++i) {
    const Real y=plus+i*g.width;
    // Clip the real-valued interval before converting to integer indices.
    // Far-out Lorentz images then produce empty rows without an out-of-range
    // floating-to-integer conversion. jmin, jmax are already bounded by n.
    const Real firstInBox=std::min(Real(jmax+1),std::max(Real(jmin),(center(y)-slope(y)-minus)/g.width));
    const Real lastInBox=std::max(Real(jmin-1),std::min(Real(jmax),(center(y)+slope(y)-minus)/g.width));
    const int first=static_cast<int>(std::ceil(firstInBox)), last=static_cast<int>(std::floor(lastInBox));
    rows.push_back({first,last,g.nodes.size()});
    for (int j=first;j<=last;++j) {
      const Real z=minus+j*g.width;
      if (i==0 && j==0) {g.anchor=g.nodes.size(); found=true;}
      // The physical host Jacobian in (y,z) is proportional to γ_pl.
      // Its constant h² and dimensional normalization cancel in the rates.
      const Real measure=(1+s*(y+z)/2)/g.gammaA;
      if (!Positive(measure)) return Invalid("unresolved common phase volume");
      g.nodes.push_back({i,j,y,z,measure,i==imin || i==imax || j==jmin || j==jmax});
    }
  }
  if (!found) return Unresolved("exact initial node outside representable graph");
  g.incident.resize(g.nodes.size());
  std::vector<Real> exitPerJ(g.nodes.size());
  const Real omega=plasma.protonChargeC*Real(plasma.magneticFieldT)/plasma.protonMassKg;
  const Real threshold=2*ga2*g.gammaA*g.alfven*omega/(g.v0*g.v0);
  const Real prefactor=Pi*omega/(2*plasma.massDensityKgPerM3*g.alfven*g.alfven*ga2*volume*
                                 g.width*g.width*g.width);
  const Real deltaK=g.protonMass*g.v0*g.v0*g.width/(2*g.gammaA);
  if (!Positive(prefactor) || !Positive(threshold) || !Positive(deltaK) || !Positive(deltaK/g.alfven))
    return Unresolved("unrepresentable physical rate or impulse scale");
  const auto band=LegacyRates::SupportedSlabBand(-1);
  const auto edges=LegacyRates::SpectralEdgesPerM();
  std::array<LegacyRates::SlabBand,LegacyRates::SpectralBins> bins{};
  for (std::size_t k=0;k<bins.size();++k) bins[k]=LegacyRates::SupportedSlabBand(static_cast<int>(k));
  for (std::size_t left=0;left<g.nodes.size();++left) {
    const auto& node=g.nodes[left];
    for (int sigma : {1,-1}) {
      const int i=node.i+(sigma<0), j=node.j+(sigma>0);
      if (i>imax) continue;
      const auto& row=rows[i-imin];
      if (j<row.first || j>row.last) continue;
      const auto right=row.offset+static_cast<std::size_t>(j-row.first);
      const Real fixed=sigma>0 ? node.plus : node.minus;
      const Real l=sigma>0 ? node.minus : node.plus;
      const Real r=sigma>0 ? g.nodes[right].minus : g.nodes[right].plus;
      const Real mid=center(fixed), span=slope(fixed);
      const bool positive=(l+r)/2>=mid;
      const Real near=threshold/band.highPerM, far=std::min(span,threshold/band.lowPerM);
      const Real lower=mid+(positive ? near : -far), upper=mid+(positive ? far : -near);
      if (l<lower || r>upper) continue; // never connect an active node across a gap or |x|=1
      // Use a linear derivative on [l,r]. If its neighbor would be outside
      // the physical support, continue that same derivative over the terminal
      // strip up to the real wall; do not create a link through the wall.
      const Real a=l-lower<g.width ? lower : l, b=upper-r<g.width ? upper : r;
      const Real k1=threshold/std::abs(a-mid), k2=threshold/std::abs(b-mid);
      // Physical jump support excludes the terminal quadrature extensions.
      // Only bins intersecting the open interval between node centers can
      // place a zero-diffusion barrier in the actual particle displacement.
      const Real kl=threshold/std::abs(l-mid), kr=threshold/std::abs(r-mid);
      const int crossedFirst=static_cast<int>(std::upper_bound(edges.begin(),edges.end(),
          std::min(kl,kr))-edges.begin())-1;
      const int crossedLast=static_cast<int>(std::lower_bound(edges.begin(),edges.end(),
          std::max(kl,kr))-edges.begin())-1;
      if (crossedFirst<0 || crossedLast>=static_cast<int>(bins.size()) || crossedLast<crossedFirst)
        return Unresolved("unclassified physical wave interval");
      const auto first=std::max<std::ptrdiff_t>(0,std::upper_bound(edges.begin(),edges.end(),
          std::min(k1,k2))-edges.begin()-1);
      const auto end=std::min<std::ptrdiff_t>(bins.size(),std::lower_bound(edges.begin(),edges.end(),
          std::max(k1,k2))-edges.begin());
      for (auto k=first;k<end;++k) {
        const auto& owner=bins[k];
        if (!(owner.shapeIntegralPerM>0)) continue;
        const Real inner=threshold/owner.highPerM, outer=threshold/owner.lowPerM;
        const Real lo=std::max(a,mid+(positive ? inner : -outer));
        const Real hi=std::min(b,mid+(positive ? outer : -inner));
        if (hi<=lo) continue;
        // Parallel partial conductances preserve physical spectral ownership
        // on a link intersecting several bins. κ_j W_j = πΩ/(2ρv_A²γ_A²Vh³)
        // × W_j / ∫_j S dk × ∫ (1−x²) k S(k) (dY_other/dx)² dY_other.
        // J*g=γ′ cancels the primed cyclotron factor 1/γ′. Two-point Gauss
        // integration on each smooth piece is independent of particle clocks.
        const Real half=(hi-lo)/2, midpoint=lo+half;
        Real integral=0;
        for (int q : {-1,1}) {
          const Real y=midpoint+q*half/std::sqrt(3.L), x=(y-mid)/span;
          const Real kRes=threshold/std::abs(y-mid);
          integral+=half*(1-x)*(1+x)*kRes*LegacyRates::PhysicalSlabShape(kRes)*span*span;
        }
        const Real coeff=prefactor*integral/owner.shapeIntegralPerM;
        if (!Positive(coeff)) return Unresolved("nonpositive or nonfinite partial conductance");
        const std::size_t index=g.links.size();
        g.links.push_back({left,right,sigma,static_cast<int>(k),crossedFirst,crossedLast,
                           coeff,-deltaK/2,sigma*deltaK/g.alfven});
        g.incident[left].push_back(index); g.incident[right].push_back(index);
        // Directed upward summation gives a conservative finite exit-rate
        // certificate for W_j<=1 J. For any other snapshot multiply by its
        // largest bin energy. Self-loops or negative Markov rates are absent.
        for (auto id : {left,right}) {
          const Real rate=std::nextafter(coeff/g.nodes[id].measure,std::numeric_limits<Real>::infinity());
          exitPerJ[id]=std::nextafter(exitPerJ[id]+rate,std::numeric_limits<Real>::infinity());
        }
      }
    }
  }
  g.unitRateCeiling=*std::max_element(exitPerJ.begin(),exitPerJ.end());
  if (!std::isfinite(g.unitRateCeiling)) return Unresolved("no finite exit-rate bound");
  *output=std::move(g);
  return Status::Ok();
}

Status Advance(const Graph& g,Real dt,bool frozen,Batch* state) {
  if (!state || !(dt>=0 && std::isfinite(dt)) || g.nodes.empty() || g.nodes.size()!=g.incident.size() ||
      !(g.unitRateCeiling>=0 && std::isfinite(g.unitRateCeiling)) || !Positive(g.alfven) || !Positive(g.gammaA))
    return Invalid("invalid stationary graph batch");
  Real largest=0;
  for (const auto& branch:state->waves) for (std::size_t j=0;j<branch.size();++j) {
    if (!(branch[j]>=0 && std::isfinite(branch[j])) ||
        (branch[j]>0 && LegacyRates::SupportedSlabBand(static_cast<int>(j)).shapeIntegralPerM==0))
      return Invalid("energy grid needs nonnegative finite bins on the declared support");
    largest=std::max(largest,Real(branch[j]));
  }
  for (const auto& link:g.links) {
    const auto& branch=state->waves[link.branch>0 ? 0 : 1];
    if (branch[link.bin]==0) continue;
    for (int j=link.firstTraversed;j<=link.lastTraversed;++j)
      if (branch[j]==0) return Status::Error(StatusCode::UnsupportedConfiguration,
          "common-energy link traverses an empty magnetic bin");
  }
  // With frozen W_j all rates live on one finite graph. Its supremum is
  // bounded by max(W_j)*max_i Σκ_ij/J_i. The jump count on a finite
  // interval is dominated by a Poisson variable with this finite rate.
  // No branch transition changes the state's available geometry or h.
  const Real limit=largest==0 || g.unitRateCeiling==0 ? 0 :
      std::nextafter(largest*g.unitRateCeiling,std::numeric_limits<Real>::infinity());
  if (!std::isfinite(limit)) return Unresolved("no finite snapshot rate bound");
  Batch staged=*state;
  staged.magnetic={}; staged.events=0; staged.kineticJ=0; staged.parallelImpulse=0; staged.rateBoundPerS=limit;
  staged.expectedMagneticGivenResidence={};
  Real paidImpulse=0, absoluteWork=0, absoluteImpulse=0, roundoff=0;
  for (auto& particle:staged.particles) {
    if (particle.node>=g.nodes.size() || !Positive(particle.weight) ||
        !(particle.depth>=0 && std::isfinite(particle.depth)) || (particle.due && particle.depth!=0))
      return Invalid("invalid retained energy-grid particle");
    const Node& before=g.nodes[particle.node];
    Real remaining=dt;
    while (remaining>0) {
      const auto& here=g.nodes[particle.node];
      if (here.boxFace) return Status::Error(StatusCode::OutOfDomain,"trajectory touched artificial energy box");
      Real total=0;
      const auto rate=[&](const Link& link) {
        return link.conductancePerJ/here.measure*state->waves[link.branch>0 ? 0 : 1][link.bin];
      };
      const auto& incident=g.incident[particle.node];
      // Given state i and held wave spectrum W, the instantaneous expected
      // magnetic power is Σ_j r_ij(W) (−w ΔK_ij/2) [J/s] on each branch.
      // Integrating this on the actual path is the counting-process
      // compensator. Its expectation equals realized work for unselected
      // fixed-time histories; it does not replace a realized bin payment.
      std::array<Real,2> power{};
      for (auto id:incident) {
        const auto& link=g.links[id];
        const auto hazard=rate(link);
        total+=hazard;
        const int direction=particle.node==link.left ? 1 : -1;
        power[link.branch>0 ? 0 : 1]+=hazard*direction*particle.weight*link.magneticJ;
      }
      if (!(total>=0 && total<=limit)) return Unresolved("node exceeds finite snapshot rate certificate");
      if (total==0) break; // true shared gap or dormant waves: no draws
      if (!particle.due && particle.depth==0) particle.depth=-std::log(Real(particle.stream.UniformOpen01()));
      const Real exposure=total*remaining;
      if (!std::isfinite(exposure) || !(exposure>0)) return Unresolved("unrepresentable grid exposure");
      const Real residence=particle.depth>=exposure ? remaining : particle.depth/total;
      for (std::size_t side=0;side<2;++side)
        staged.expectedMagneticGivenResidence[side]+=residence*power[side];
      if (particle.depth>=exposure) {
        particle.depth-=exposure;
        particle.due=particle.depth==0;
        break; // exact endpoint is owned by the following host interval
      }
      const Real wait=residence;
      if (!particle.due && (!(wait>0) || !(remaining-wait<remaining) || wait>=remaining))
        return Unresolved("unresolved energy-grid residence time");
      const Real target=particle.stream.UniformOpen01()*total;
      Real cumulative=0;
      const Link* mark=nullptr;
      for (auto id:incident) {
        const auto& link=g.links[id];
        cumulative+=rate(link);
        if (target<cumulative) {mark=&link; break;}
      }
      if (!mark) return Unresolved("unresolvable energy-grid mark");
      const int dir=mark->left==particle.node ? 1 : -1;
      particle.node=dir>0 ? mark->right : mark->left;
      if (g.nodes[particle.node].boxFace)
        return Status::Error(StatusCode::OutOfDomain,"trajectory entered artificial energy box");
      // One marked spectral link pays −w ΔK_pl/2 in magnetic joules.
      // The impulse sign is defined along B. A change of firing branch
      // changes that sign even for equal energy gains of the particle.
      const Real payment=dir*particle.weight*mark->magneticJ;
      const Real impulse=dir*particle.weight*mark->impulse;
      staged.magnetic[mark->branch>0 ? 0 : 1][mark->bin]+=payment;
      paidImpulse+=impulse; absoluteImpulse+=std::abs(impulse); absoluteWork+=2*std::abs(payment);
      if (staged.events==std::numeric_limits<std::uint64_t>::max()) return Unresolved("grid event counter overflow");
      ++staged.events;
      remaining-=wait; particle.depth=0; particle.due=false;
    }
    // Decode the net physical changes from the committed endpoints,
    // independent of the mark log. E_pl=(E'_+ + E'_−)/(2γ_A) and
    // p_pl,parallel=(E'_−−E'_+)/(2γ_A v_A); rest energies cancel.
    const Node& after=g.nodes[particle.node];
    const Real factor=particle.weight*g.protonMass*g.v0*g.v0/(2*g.gammaA);
    const Real dy=after.plus-before.plus, dz=after.minus-before.minus;
    staged.kineticJ+=factor*(dy+dz);
    staged.parallelImpulse+=factor*(dz-dy)/g.alfven;
    roundoff+=factor*(after.plus+before.plus+after.minus+before.minus);
  }
  Real requested=0, published=0, encodingAllowance=0;
  for (std::size_t side=0;side<staged.waves.size();++side) {
    for (std::size_t j=0;j<staged.waves[side].size();++j) {
      const Real change=staged.magnetic[side][j];
      requested+=change;
      if (!std::isfinite(change)) return Unresolved("nonfinite grid bin receipt");
      if (frozen || change==0) continue;
      const Real old=state->waves[side][j], next=old+change;
      if (next<0) return Status::Error(StatusCode::OutOfDomain,"infeasible common-grid magnetic bin");
      if (!(next<=std::numeric_limits<double>::max())) return Unresolved("unencodable common-grid magnetic bin");
      const double encoded=static_cast<double>(next);
      if (encoded==old || (encoded==0 && next!=0)) return Unresolved("unresolved common-grid magnetic payment");
      staged.waves[side][j]=encoded;
      published+=Real(encoded)-old;
      encodingAllowance+=2*std::numeric_limits<double>::epsilon()*(old+encoded);
    }
  }
  const Real eps=std::numeric_limits<Real>::epsilon();
  // Bound endpoint decoding, signed mark sums, and binary64 bin writes
  // separately. A frozen spectrum keeps its readback and reports the
  // uncommitted magnetic requests as work with its external reservoir.
  const Real nsum=Real(staged.events)+Real(staged.particles.size())+2*LegacyRates::SpectralBins+16;
  if (nsum*eps>=.01L) return Unresolved("grid ledger accumulation is unresolved");
  const Real workLimit=8*eps*(roundoff+nsum*absoluteWork);
  const Real impulseLimit=8*eps*(roundoff/g.alfven+nsum*absoluteImpulse);
  if (!std::isfinite(staged.expectedMagneticGivenResidence[0]) || !std::isfinite(staged.expectedMagneticGivenResidence[1]) ||
      !std::isfinite(workLimit+impulseLimit+staged.kineticJ+staged.parallelImpulse+paidImpulse+requested+published) ||
      std::abs(staged.kineticJ+2*requested)>workLimit || std::abs(staged.parallelImpulse-paidImpulse)>impulseLimit ||
      (!frozen && std::abs(staged.kineticJ+2*published)>workLimit+encodingAllowance))
    return Unresolved("common-grid phase and bin ledgers disagree");
  *state=std::move(staged);
  return Status::Ok();
}
} } }
