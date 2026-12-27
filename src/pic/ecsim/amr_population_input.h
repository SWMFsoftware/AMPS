#pragma once

#include "amr_policies.h"
#include "../particle_population/population_policy.h"
#include "../../general/input/amps_input.h"
#include "../../general/input/amps_input_digest.h"
#include <charconv>
#include <cstring>
#include <locale>
#include <type_traits>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::AMRPolicies {
namespace PopulationInput {
using namespace PIC::ParticlePopulation;
namespace In=AMPS::Input;

// Resolve the mode first so key validity is independent of file order.
// Presence matters. For example split_limit=0.8 in a merge-only deck is
// still a configuration error even though 0.8 is the default.
inline In::Status Read(const In::Block& block,Settings& settings) {
  auto& p=settings.adaptive;
  p.baseParticlesPerCell=settings.baseParticlesPerCell;
  p.collarCells=settings.collarCells;
  auto choice=[&](const char* name,auto& value,std::initializer_list<const char*> labels,bool required=false) {
    const auto* a=block.Find(name);
    if(!a) return !required;
    int index=0;
    for(const char* label:labels) {
      if(*label && a->value==label) {
        value=static_cast<std::decay_t<decltype(value)>>(index);
        return true;
      }
      ++index;
    }
    return false;
  };
  if(!choice("population_backend",p.backend,{"amps","phase-space"}) ||
     !choice("population_action",p.action,{"merge-only","split-only","both"},true) ||
     !choice("population_species",p.species,{"ions","electrons","both"},true) ||
     !choice("population_scope",p.scope,{"downstream-coarse","downstream-lateral-coarse","coarse","all"},true) ||
     !choice("target_policy",p.targetPolicy,{"level","constant-volume","interface"}) ||
     !choice("amps_merge_locality",p.locality,{"local","legacy"}) ||
     !choice("split_method",p.splitMethod,{"spatial","velocity"}) ||
     !choice("merge_method",p.mergeMethod,{"","accurate","fast","charge","charge-diagonal"}) ||
     !choice("merge_light",p.mergeLight,{"off","on"}))
    return In::ErrorAt(block.begin,"invalid adaptive option or missing population_action, population_species or population_scope");
  if(settings.weight!=Weight::Conservative)
    return In::ErrorAt(block.begin,"adaptive requires weight_transport = conservative");
  const bool port=p.backend==Backend::PhaseSpace;
  const bool fast=p.mergeMethod==MergeMethod::Fast;
  const bool grouped=fast || ChargeConstrained(p.mergeMethod);
  for(const auto& a:block.assignments) {
    const auto& k=a.key;
    if(k=="particle_population" || k=="weight_transport" || k=="weight_exchange" ||
       k=="base_particles_per_cell" || k=="population_backend" || k=="population_action" ||
       k=="population_species" || k=="population_scope" || k=="target_policy") continue;
    auto number=[&](auto& x) {
      // GCC 9 lacks floating point from_chars. Use the classic locale and
      // require a complete finite token, including the exponent if present.
      if constexpr(std::is_floating_point_v<std::decay_t<decltype(x)>>) {
        std::istringstream in(a.value);
        in.imbue(std::locale::classic());
        return bool(in>>std::noskipws>>x) && in.eof() && std::isfinite(x);
      } else {
      const char* end=a.value.data()+a.value.size();
      const auto r=std::from_chars(a.value.data(),end,x);
      return r.ec==std::errc{} && r.ptr==end;
      }
    };
    bool valid=false;
    if(k=="amps_merge_locality") valid=!port && p.merging();
    else if(k=="level_ratio") valid=p.targetPolicy==TargetPolicy::Level && number(p.levelRatio);
    else if(k=="min_per_axis") valid=p.targetPolicy==TargetPolicy::ConstantVolume && number(p.minPerAxis);
    else if(k=="collar_cells") valid=p.targetPolicy==TargetPolicy::Interface;
    else if(k=="split_limit") valid=p.splitting() && number(p.splitLimit);
    else if(k=="merge_limit") valid=p.merging() && number(p.mergeLimit);
    else if(k=="split_method") valid=port && p.splitting();
    else if(k=="max_weight_ratio") valid=port && p.splitting() && number(p.maxWeightRatio);
    else if(k=="split_density_floor_cm3") valid=p.splitting() && number(p.splitDensityFloorCm3);
    else if(k=="merge_method") valid=port && p.merging();
    else if(k=="merge_old") valid=grouped && number(p.mergeOld);
    else if(k=="merge_new") valid=grouped && number(p.mergeNew);
    else if(k=="merge_tries") valid=grouped && number(p.mergeTries);
    else if(k=="merge_ratio_max") valid=grouped && number(p.mergeRatioMax);
    else if(k=="merge_light") valid=fast;
    else if(k=="light_ratio_max") valid=fast && p.mergeLight && number(p.lightRatioMax);
    if(!valid) return In::ErrorAt(a.where,"unknown, invalid or unused adaptive setting '"+k+"'",a.text);
  }
  const auto error=ValidatePolicy(p);
  return error.empty()?In::Status::OK():In::ErrorAt(block.begin,error);
}
}

// Serialize explicit integer words. Never send a C++ object's padding or
// ABI-dependent enum layout. Encode binary64 without decimal conversion.
// V2 extends the old five-field contract. The V1 nonadaptive log remains
// byte-compatible. Also serialize the mirrored legacy base and collar to
// diagnose typed clients with inconsistent values on otherwise idle ranks.
using PopulationWord=std::uint64_t;
using PopulationWire=std::array<PopulationWord,29>;
inline PopulationWire EncodePopulation(const Settings& s) {
  using W=PopulationWord;
  auto bits=[](double x) {
    static_assert(sizeof(double)==sizeof(W) && std::numeric_limits<double>::is_iec559);
    W w; std::memcpy(&w,&x,sizeof(w)); return w;
  };
  const auto& p=s.adaptive;
  return {2,W(s.weight),W(s.exchange),W(s.population),W(s.baseParticlesPerCell),W(s.collarCells),
          W(p.backend),W(p.action),W(p.species),W(p.scope),W(p.locality),W(p.targetPolicy),
          W(p.splitMethod),W(p.mergeMethod),W(p.baseParticlesPerCell),W(p.collarCells),W(p.minPerAxis),
          bits(p.levelRatio),bits(p.splitLimit),bits(p.mergeLimit),bits(p.maxWeightRatio),
          W(p.mergeOld),W(p.mergeNew),W(p.mergeTries),bits(p.mergeRatioMax),bits(p.lightRatioMax),
          bits(p.splitDensityFloorCm3),W(p.mergeLight),1}; // version of keyed population draws
}
inline bool DecodePopulation(const PopulationWire& a,Settings& result) {
  if(a[0]!=2 || a[28]!=1 || a[27]>1) return false;
  for(int i:{1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,21,22,23})
    if(a[i]>std::numeric_limits<int>::max()) return false;
  auto number=[](PopulationWord w) {double d; std::memcpy(&d,&w,sizeof(d)); return d;};
  using namespace PIC::ParticlePopulation;
  Settings s{Weight(a[1]),Exchange(a[2]),Population(a[3]),int(a[4]),int(a[5])};
  if(s.weight>Weight::Conservative || s.exchange>Exchange::Neighbors || s.population>Population::Adaptive ||
     s.collarCells<1 || s.collarCells>2) return false;
  if(s.population==Population::Adaptive) {
    auto& p=s.adaptive;
    p.backend=Backend(a[6]); p.action=Action(a[7]); p.species=Species(a[8]); p.scope=Scope(a[9]);
    p.locality=Locality(a[10]); p.targetPolicy=TargetPolicy(a[11]); p.splitMethod=SplitMethod(a[12]);
    p.mergeMethod=MergeMethod(a[13]); p.baseParticlesPerCell=int(a[14]); p.collarCells=int(a[15]);
    p.minPerAxis=int(a[16]); p.levelRatio=number(a[17]); p.splitLimit=number(a[18]); p.mergeLimit=number(a[19]);
    p.maxWeightRatio=number(a[20]); p.mergeOld=int(a[21]); p.mergeNew=int(a[22]); p.mergeTries=int(a[23]);
    p.mergeRatioMax=number(a[24]); p.lightRatioMax=number(a[25]); p.splitDensityFloorCm3=number(a[26]);
    p.mergeLight=a[27];
    if(p.baseParticlesPerCell!=s.baseParticlesPerCell || p.collarCells!=s.collarCells ||
       s.weight!=Weight::Conservative || !ValidatePolicy(p).empty()) return false;
  } else if(s.population==Population::None ? s.baseParticlesPerCell!=0 :
            s.baseParticlesPerCell<=0 || s.baseParticlesPerCell>std::numeric_limits<int>::max()/8) return false;
  if(EncodePopulation(s)!=a) return false;
  result=s;
  return true;
}
inline std::string PopulationDigest(const Settings& s) {
  std::string bytes;
  for(auto w:EncodePopulation(s))
    for(int shift=56;shift>=0;shift-=8) bytes.push_back(char((w>>shift)&255));
  return AMPS::InputDigest::Sha256Hex(bytes);
}
inline std::string PopulationReceipt(const Settings& s) {
  using namespace PIC::ParticlePopulation;
  const auto& p=s.adaptive;
  std::ostringstream os;
  os.imbue(std::locale::classic());
  os<<std::setprecision(17)<<"ECSIM_ADAPTIVE_V2 sha256="<<PopulationDigest(s)
    <<" backend="<<(p.backend==Backend::Amps?"amps":"phase-space")
    <<" action="<<int(p.action)<<" species="<<int(p.species)<<" scope="<<int(p.scope)
    <<" target="<<int(p.targetPolicy)<<" base="<<p.baseParticlesPerCell<<" collar="<<p.collarCells
    <<" min_axis="<<p.minPerAxis<<" ratio="<<p.levelRatio<<" limits="<<p.splitLimit<<","<<p.mergeLimit
    <<" locality="<<int(p.locality)<<" split_method="<<int(p.splitMethod)
    <<" density_cm3="<<p.splitDensityFloorCm3<<" max_weight_ratio="<<p.maxWeightRatio
    <<" merge_method="<<int(p.mergeMethod)<<" group="<<p.mergeOld<<","<<p.mergeNew
    <<" tries="<<p.mergeTries<<" ratio_max="<<p.mergeRatioMax<<" light="<<p.mergeLight
    <<" light_max="<<p.lightRatioMax<<" weight=conservative exchange="<<int(s.exchange);
  for(int i=0;i<3;++i) {
    const auto t=BuildTarget(p,i==2,i==1);
    os<<" "<<(i==0?"coarse":i==1?"collar":"fine")<<"="<<t.nominal<<","<<t.splitMax<<","<<t.mergeMax<<","<<t.splitGoal;
  }
  return os.str();
}
}
