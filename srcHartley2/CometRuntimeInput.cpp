#include "CometRuntimeInput.h"

#include <algorithm>
#include <cerrno>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "CometBrightness.h"
#include "CometChemistry.h"
#include "CometChemistryVariants.h"
#include "CometDiagnostics.h"
#include "CometModel.h"
#include "CometPhysics.h"
#include "CometRadiativeCooling.h"
#include "RadialMesh.h"
#include "RadialSimulation.h"
#include "pic.h"
#include "src/general/input/amps_input.h"

bool Comet::RuntimeInput::Required=false;

namespace {
namespace In=AMPS::Input;

std::string LoadedInputPath;
std::string LoadedCaseName;
// Chemistry variants (srcHartley2/CHEMISTRY_VARIANTS.md): command-line
// selections, in the order given; the directory of the runtime input, against
// which relative rate-table paths are resolved; and a digest of every table
// and table-derived rate, compared across MPI ranks after the input is applied.
std::vector<std::pair<std::string,std::string>> ChemistryVariantOverrides;
std::string LoadedInputDirectory;
std::string LoadedChemistryTableDigest;

bool Fail(const std::string &message,std::string *error) {
  if (error!=NULL) *error=message;
  return false;
}

bool FailAt(const In::Assignment &item,const std::string &message,
    std::string *error) {
  return Fail(In::ErrorAt(item.where,message,item.text).message,error);
}

std::string Trim(const std::string &text) {
  std::size_t first=0,last=text.size();
  while (first<last && std::isspace(static_cast<unsigned char>(text[first])))
    first++;
  while (last>first &&
      std::isspace(static_cast<unsigned char>(text[last-1]))) last--;
  return text.substr(first,last-first);
}

std::string Upper(std::string text) {
  for (char &c:text)
    c=static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  return text;
}

std::vector<std::string> SplitPipe(const std::string &text) {
  std::vector<std::string> result;
  std::size_t begin=0;
  for (;;) {
    const std::size_t delimiter=text.find('|',begin);
    result.push_back(Trim(text.substr(begin,delimiter==std::string::npos ?
        std::string::npos : delimiter-begin)));
    if (delimiter==std::string::npos) break;
    begin=delimiter+1;
  }
  return result;
}

bool ParseDouble(const In::Assignment &item,double *value,std::string *error) {
  char *end=NULL;
  errno=0;
  const double parsed=std::strtod(item.value.c_str(),&end);
  if (errno!=0 || end==item.value.c_str() || *end!='\0' ||
      !std::isfinite(parsed))
    return FailAt(item,"expected a finite number",error);
  *value=parsed;
  return true;
}

bool ParseLong(const In::Assignment &item,long int *value,std::string *error) {
  char *end=NULL;
  errno=0;
  const long parsed=std::strtol(item.value.c_str(),&end,10);
  if (errno!=0 || end==item.value.c_str() || *end!='\0')
    return FailAt(item,"expected an integer",error);
  *value=parsed;
  return true;
}

bool ParseBool(const In::Assignment &item,bool *value,std::string *error) {
  const std::string normalized=Upper(item.value);
  if (normalized=="TRUE" || normalized=="ON") {
    *value=true;
    return true;
  }
  if (normalized=="FALSE" || normalized=="OFF") {
    *value=false;
    return true;
  }
  return FailAt(item,"expected true/false (on/off is also accepted)",error);
}

bool ParsePipeDoubles(const In::Assignment &item,std::size_t count,
    std::vector<double> *values,std::string *error) {
  const std::vector<std::string> fields=SplitPipe(item.value);
  if (fields.size()!=count)
    return FailAt(item,"expected "+std::to_string(count)+
        " pipe-separated numerical fields",error);
  values->clear();
  for (const std::string &field:fields) {
    In::Assignment scalar=item;
    scalar.value=field;
    double value=0.0;
    if (!ParseDouble(scalar,&value,error)) return false;
    values->push_back(value);
  }
  return true;
}

int FindSpecies(const std::string &symbol) {
  char compiled[_MAX_STRING_LENGTH_PIC_];
  for (int species=0;species<PIC::nTotalSpecies;species++) {
    PIC::MolecularData::GetChemSymbol(compiled,species);
    if (symbol==compiled) return species;
  }
  return -1;
}

// The reader makes unknown keys fatal. This is important for scientific
// receipts: a typo must not leave a compiled default active while appearing
// in the archived input. Every successful Take() records ownership.
class cAssignments {
 public:
  explicit cAssignments(const In::Block &block) {
    for (const In::Assignment &item:block.assignments) {
      if (Items.count(item.key)==0) Order.push_back(item.key);
      Items[item.key]=&item;
    }
  }

  bool Has(const std::string &key) const {return Items.count(key)!=0;}

  // Keys with the given prefix that no Take() has claimed yet, in input
  // order.  Used for optional, open-ended record families.
  std::vector<std::string> PendingWithPrefix(const std::string &prefix) const {
    std::vector<std::string> keys;
    for (const std::string &key:Order)
      if (key.compare(0,prefix.size(),prefix)==0 && Consumed.count(key)==0)
        keys.push_back(key);
    return keys;
  }

  const In::Assignment* Take(const std::string &key,std::string *error) {
    const auto found=Items.find(key);
    if (found==Items.end()) {
      Fail("runtime comet input is missing required key '"+key+"'",error);
      return NULL;
    }
    Consumed.insert(key);
    return found->second;
  }

  bool Finish(std::string *error) const {
    for (const auto &entry:Items)
      if (Consumed.count(entry.first)==0)
        return FailAt(*entry.second,"unknown comet runtime key '"+
            entry.first+"'",error);
    return true;
  }

 private:
  std::map<std::string,const In::Assignment*> Items;
  std::vector<std::string> Order;
  std::set<std::string> Consumed;
};

bool ReadPositiveDouble(cAssignments &input,const std::string &key,
    double *value,std::string *error,bool allowZero=false) {
  const In::Assignment *item=input.Take(key,error);
  if (item==NULL || !ParseDouble(*item,value,error)) return false;
  if (allowZero ? *value<0.0 : !(*value>0.0))
    return FailAt(*item,allowZero ? "value must be non-negative" :
        "value must be positive",error);
  return true;
}

bool ReadPositiveLong(cAssignments &input,const std::string &key,
    long int *value,std::string *error,bool allowZero=false) {
  const In::Assignment *item=input.Take(key,error);
  if (item==NULL || !ParseLong(*item,value,error)) return false;
  if (allowZero ? *value<0 : !(*value>0))
    return FailAt(*item,allowZero ? "value must be a non-negative integer" :
        "value must be a positive integer",error);
  return true;
}

bool ConfigureEmission(cAssignments &input,const std::string &key,int line,
    std::string *error) {
  const In::Assignment *item=input.Take(key,error);
  if (item==NULL) return false;
  const std::vector<std::string> field=SplitPipe(item->value);
  if (field.size()!=11)
    return FailAt(*item,"brightness emission expects SPECIES | TRANSITION | "
        "G_FACTOR_OR_MODEL | G_PROVENANCE | THIN | ISOTROPIC_4PI | "
        "NONE_OR_LINE_CENTER | CROSS_SECTION_M2 | TAU_THRESHOLD | "
        "TAU_PROVENANCE | EFFECTIVE_WAVELENGTH_NM",error);

  const std::string speciesName=Upper(field[0]);
  const int species=FindSpecies(speciesName);
  if (species<0) return FailAt(*item,"unknown compiled emission species '"+
      speciesName+"'",error);
  if (Upper(field[4])!="THIN" || Upper(field[5])!="ISOTROPIC_4PI")
    return FailAt(*item,"only THIN | ISOTROPIC_4PI brightness is implemented",error);

  int model=Comet::Brightness::GFactor::Fixed;
  double fixedG=0.0;
  const std::string modelName=Upper(field[2]);
  if (modelName=="H_LYA_IKL2020") {
    if (speciesName!="H")
      return FailAt(*item,"H_LYA_IKL2020 requires species H",error);
    model=Comet::Brightness::GFactor::HydrogenLymanAlphaIKL2020;
  }
  else if (modelName=="OH_AX00_SA1988_LOWELL_UNQUENCHED") {
    if (speciesName!="OH")
      return FailAt(*item,
          "OH_AX00_SA1988_LOWELL_UNQUENCHED requires species OH",error);
    model=Comet::Brightness::GFactor::HydroxylAX00SchleicherAhearn1988Unquenched;
  }
  else if (modelName=="O_I_1304_KVB2022_DIRECT_J2" ||
      modelName=="O_I_1304_SUMER2001_DIRECT_J2" ||
      modelName=="O_I_1304_SUMER2001_LYB_BOWEN_J2") {
    if (speciesName!="O")
      return FailAt(*item,modelName+" requires species O",error);
    model=modelName=="O_I_1304_KVB2022_DIRECT_J2" ?
        Comet::Brightness::GFactor::OxygenI1304DirectKVB2022GroundJ2 :
        modelName=="O_I_1304_SUMER2001_DIRECT_J2" ?
        Comet::Brightness::GFactor::OxygenI1304DirectSUMER2001GroundJ2 :
        Comet::Brightness::GFactor::OxygenI1304LymanBetaBowenSUMER2001GroundJ2;
  }
  else if (modelName=="NI_I_227_237NM_IUVS_1P66AU" ||
      modelName=="NI_I_245_2555NM_IUVS_1P66AU") {
    // Fe I / Ni I MAVEN/IUVS window models (i3_nife).  The core model accepts
    // only its tabulated heliocentric distance (case 2, 1.66 AU).
    if (speciesName!="NI")
      return FailAt(*item,modelName+" requires species Ni",error);
    model=modelName=="NI_I_227_237NM_IUVS_1P66AU" ?
        Comet::Brightness::GFactor::NickelI227To237NmIUVSAt1p66AU :
        Comet::Brightness::GFactor::NickelI245To2555NmIUVSAt1p66AU;
  }
  else if (modelName=="FE_I_227_237NM_IUVS_1P66AU" ||
      modelName=="FE_I_245_2555NM_IUVS_1P66AU") {
    if (speciesName!="FE")
      return FailAt(*item,modelName+" requires species Fe",error);
    model=modelName=="FE_I_227_237NM_IUVS_1P66AU" ?
        Comet::Brightness::GFactor::IronI227To237NmIUVSAt1p66AU :
        Comet::Brightness::GFactor::IronI245To2555NmIUVSAt1p66AU;
  }
  else {
    In::Assignment scalar=*item;
    scalar.value=field[2];
    if (!ParseDouble(scalar,&fixedG,error) || !(fixedG>0.0))
      return FailAt(*item,"unknown g-factor model or non-positive fixed g factor",error);
  }

  double crossSection=0.0,threshold=0.0,wavelengthNm=0.0;
  In::Assignment scalar=*item;
  scalar.value=field[7];
  if (!ParseDouble(scalar,&crossSection,error)) return false;
  scalar.value=field[8];
  if (!ParseDouble(scalar,&threshold,error)) return false;
  scalar.value=field[10];
  if (!ParseDouble(scalar,&wavelengthNm,error)) return false;

  const std::string tau=Upper(field[6]);
  int tauMode=Comet::Brightness::OpticalDepthDiagnostic::None;
  if (tau=="NONE") {
    if (crossSection!=0.0 || threshold!=0.0 || Upper(field[9])!="NONE")
      return FailAt(*item,"tau NONE requires zero values and provenance NONE",error);
  }
  else if (tau=="LINE_CENTER") {
    if (!(crossSection>0.0) || !(threshold>0.0) || Upper(field[9])=="NONE")
      return FailAt(*item,"LINE_CENTER requires positive cross section and "
          "threshold plus non-NONE provenance",error);
    tauMode=Comet::Brightness::OpticalDepthDiagnostic::LineCenter;
  }
  else return FailAt(*item,"tau mode must be NONE or LINE_CENTER",error);

  if (model==Comet::Brightness::GFactor::HydroxylAX00SchleicherAhearn1988Unquenched) {
    if (!(wavelengthNm>0.0))
      return FailAt(*item,"the OH energy g factor requires a positive wavelength",error);
  }
  else if (wavelengthNm!=0.0)
    return FailAt(*item,"this g factor requires zero effective wavelength",error);

  Comet::Brightness::EmissionSpecies[line]=species;
  Comet::Brightness::PhotonGFactor[line]=fixedG;
  Comet::Brightness::GFactorModel[line]=model;
  Comet::Brightness::EffectivePhotonWavelength[line]=wavelengthNm*1.0e-9;
  Comet::Brightness::TauDiagnosticMode[line]=tauMode;
  Comet::Brightness::LineCenterCrossSection[line]=crossSection;
  Comet::Brightness::TauFlagThreshold[line]=threshold;
  return Comet::Brightness::SetEmissionMetadata(line,field[1].c_str(),
      field[3].c_str(),field[9].c_str(),error);
}

bool ApplyCometBlock(const In::Block &block,const std::string &selectedCase,
    std::string *error) {
  if (!block.blocks.empty())
    return Fail(In::ErrorAt(block.blocks.front().begin,
        "the resolved comet application block may contain assignments only").message,error);
  cAssignments input(block);

  const In::Assignment *item=input.Take("schema",error);
  if (item==NULL || item->value!="1")
    return item==NULL ? false : FailAt(*item,"supported comet runtime schema is 1",error);
  item=input.Take("geometry",error);
  if (item==NULL || Upper(item->value)!="SPHERICAL")
    return item==NULL ? false : FailAt(*item,
        "this DIM1 executable requires geometry=spherical",error);
  Comet::Model::GeometryMode=Comet::Model::Geometry::Spherical;

  item=input.Take("case.index",error);
  if (item==NULL || item->value!=selectedCase)
    return item==NULL ? false : FailAt(*item,
        "case.index must match the explicit -case selector",error);
  // These receipt fields do not alter the solver, but consuming and requiring
  // them prevents observational provenance from being detached from a case.
  if (input.Take("case.campaign_phase",error)==NULL ||
      input.Take("case.observation_start_utc",error)==NULL ||
      input.Take("case.observation_end_utc",error)==NULL ||
      input.Take("case.exposure_mean_f107p_sfu",error)==NULL) return false;

  if (!ReadPositiveDouble(input,"heliocentric_distance_au",
      &Comet::Model::HeliocentricDistanceAU,error)) return false;
  Comet::Chemistry::HeliocentricDistanceAU=Comet::Model::HeliocentricDistanceAU;

  long int seed=0;
  if (!ReadPositiveLong(input,"random_seed",&seed,error)) return false;
  Comet::Model::RandomSeed=static_cast<std::uint64_t>(seed);
  Comet::Model::RandomSeedConfigured=true;
  Comet::Chemistry::ResidualPhaseSeed=Comet::Model::RandomSeed;

  for (int species=0;species<PIC::nTotalSpecies;species++) {
    Comet::Model::SurfaceProductionRate[species]=0.0;
    Comet::Model::SurfaceDistributionMode[species]=
        Comet::Model::SurfaceDistribution::Disabled;
    Comet::Model::SurfaceTemperature[species]=0.0;
    Comet::Model::SurfaceBulkSpeed[species]=0.0;
    Comet::Model::ExtendedProductionRate[species]=0.0;
    Comet::Model::ExtendedDistributionMode[species]=
        Comet::Model::ExtendedDistribution::Disabled;
  }
  // Direct (surface) sources: every compiled species that has a
  // source.<SPECIES>.* block, in compiled species order.  The I3 decks give
  // H2O, CO and CO2; the i3_nife deck gives H2O, FeCO5 and NiCO4.  At least
  // one source is required; source keys of a species that is not compiled
  // are left unconsumed and rejected by Finish().
  int directSourceCount=0;
  for (int species=0;species<PIC::nTotalSpecies;species++) {
    char symbol[_MAX_STRING_LENGTH_PIC_];
    PIC::MolecularData::GetChemSymbol(symbol,species);
    const std::string prefix=std::string("source.")+symbol+".";
    if (!input.Has(prefix+"distribution")) continue;
    directSourceCount++;
    item=input.Take(prefix+"distribution",error);
    if (item==NULL || Upper(item->value)!="UNIFORM")
      return item==NULL ? false : FailAt(*item,"I3 direct sources require uniform distribution",error);
    Comet::Model::SurfaceDistributionMode[species]=
        Comet::Model::SurfaceDistribution::Uniform;
    if (!ReadPositiveDouble(input,prefix+"rate_s-1",
        &Comet::Model::SurfaceProductionRate[species],error) ||
        !ReadPositiveDouble(input,prefix+"temperature_k",
        &Comet::Model::SurfaceTemperature[species],error) ||
        !ReadPositiveDouble(input,prefix+"bulk_speed_m_s",
        &Comet::Model::SurfaceBulkSpeed[species],error,true)) return false;
  }
  if (directSourceCount==0)
    return Fail("the runtime comet input defines no source.<SPECIES>.* block",error);

  if (!ReadPositiveDouble(input,"collision.temperature_floor_k",
      &Comet::Physics::CollisionTemperatureFloor,error) ||
      !ReadPositiveDouble(input,"collision.minimum_sample_particles",
      &Comet::Physics::CollisionTemperatureMinimumSampleParticleNumber,error,true))
    return false;

  bool enabled=false;
  item=input.Take("chemistry.enabled",error);
  if (item==NULL || !ParseBool(*item,&enabled,error)) return false;
  Comet::Chemistry::Enabled=enabled;
  if (!enabled) return FailAt(*item,"the compiled I3 network requires chemistry.enabled=true",error);
  item=input.Take("chemistry.residual_sampling",error);
  if (item==NULL) return false;
  const std::string residual=Upper(item->value);
  if (residual=="SYSTEMATIC")
    Comet::Chemistry::ResidualSamplingMode=
        Comet::Chemistry::ResidualSampling::RandomPhaseSystematic;
  else if (residual=="BERNOULLI")
    Comet::Chemistry::ResidualSamplingMode=
        Comet::Chemistry::ResidualSampling::IndependentBernoulli;
  else return FailAt(*item,"chemistry.residual_sampling must be systematic or bernoulli",error);
  // ---- Chemistry variants and rates (srcHartley2/CHEMISTRY_VARIANTS.md).
  // 1. The active variant of every compiled group: compiled default, then
  //    chemistry.variant.<GROUP> of the resolved input (the case block already
  //    overlays the global block), then --chemistry-variant on the command line.
  std::vector<std::pair<std::string,std::string>> provenance;
  std::string chemistryError;
  const std::size_t groupCount=Comet::Chemistry::GetCompiledGroupCount();
  auto variantList=[](const Comet::Chemistry::cCompiledGroup &group) {
    std::string names;
    for (int variant=0;variant<group.VariantCount;variant++)
      names+=(variant==0 ? "" : ", ")+std::string(group.VariantNames[variant]);
    return names;
  };
  auto groupList=[groupCount]() {
    std::string names;
    for (std::size_t group=0;group<groupCount;group++)
      names+=(group==0 ? "" : ", ")+
          std::string(Comet::Chemistry::GetCompiledGroup(group).Id);
    return names.empty() ? std::string("none") : names;
  };
  auto findVariant=[](const Comet::Chemistry::cCompiledGroup &group,
      const std::string &name) {
    for (int variant=0;variant<group.VariantCount;variant++)
      if (name==group.VariantNames[variant]) return variant;
    return -1;
  };
  for (const auto &selection:ChemistryVariantOverrides) {
    bool known=false;
    for (std::size_t group=0;group<groupCount;group++)
      known=known || Upper(selection.first)==Comet::Chemistry::GetCompiledGroup(group).Id;
    if (!known)
      return Fail("--chemistry-variant "+selection.first+"="+selection.second+
          ": unknown chemistry group '"+selection.first+"'; compiled groups: "+
          groupList(),error);
  }
  for (std::size_t group=0;group<groupCount;group++) {
    const Comet::Chemistry::cCompiledGroup &record=
        Comet::Chemistry::GetCompiledGroup(group);
    int variant=record.DefaultVariant;
    std::string source="compiled default";
    const std::string key=std::string("chemistry.variant.")+record.Id;
    if (input.Has(key)) {
      item=input.Take(key,error);
      variant=findVariant(record,Upper(item->value));
      if (variant<0)
        return FailAt(*item,"unknown variant '"+item->value+"' of chemistry group "+
            record.Id+"; compiled variants: "+variantList(record),error);
      source="runtime input "+item->where.file+":"+std::to_string(item->where.line);
    }
    for (const auto &selection:ChemistryVariantOverrides) {
      if (Upper(selection.first)!=record.Id) continue;
      variant=findVariant(record,Upper(selection.second));
      if (variant<0)
        return Fail("--chemistry-variant "+selection.first+"="+selection.second+
            ": unknown variant of chemistry group "+record.Id+"; compiled variants: "+
            variantList(record),error);
      source="command line";
    }
    if (!Comet::Chemistry::SetActiveVariant(group,variant,source,&chemistryError))
      return Fail(chemistryError,error);
    provenance.push_back({std::string("Chemistry.Variant.")+record.Id,
        std::string(record.VariantNames[variant])+"; source="+source});
  }
  for (const std::string &key:input.PendingWithPrefix("chemistry.variant.")) {
    item=input.Take(key,error);
    return FailAt(*item,"unknown chemistry group '"+
        key.substr(std::string("chemistry.variant.").size())+
        "'; compiled groups: "+groupList(),error);
  }

  // 2. Rate keys.  Active reactions with an input rate require
  //    chemistry.rate.<ID>_1au_s-1 (as before variants existed).  Reactions of
  //    an inactive variant get A=0; their keys are optional, checked, and
  //    recorded as ignored.  A table-rate reaction takes no rate key.
  std::vector<bool> tableNeeded(Comet::Chemistry::GetCompiledRateTableCount(),false);
  std::string ignoredRates;
  for (std::size_t reaction=0;
       reaction<Comet::Chemistry::GetCompiledReactionCount();reaction++) {
    const char *id=Comet::Chemistry::GetCompiledReactionId(reaction);
    if (id==NULL) return Fail("compiled chemistry contains an unnamed reaction",error);
    const Comet::Chemistry::cCompiledReactionVariant &variant=
        Comet::Chemistry::GetCompiledReactionVariant(reaction);
    const bool active=Comet::Chemistry::IsReactionVariantActive(reaction);
    const std::string key=std::string("chemistry.rate.")+id+"_1au_s-1";
    double rate=0.0;
    if (variant.RateTable>=0) {
      if (input.Has(key)) {
        item=input.Take(key,error);
        const std::string tableId=Comet::Chemistry::GetCompiledRateTable(
            static_cast<std::size_t>(variant.RateTable)).Id;
        return FailAt(*item,std::string("the rate of reaction ")+id+
            " is computed from rate table "+tableId+" (chemistry.table."+tableId+
            ".file); remove this key",error);
      }
      if (active) tableNeeded[static_cast<std::size_t>(variant.RateTable)]=true;
    }
    else if (active) {
      if (!ReadPositiveDouble(input,key,&rate,error)) return false;
    }
    else if (input.Has(key)) {
      double unused=0.0;
      if (!ReadPositiveDouble(input,key,&unused,error,true)) return false;
      ignoredRates+=(ignoredRates.empty() ? "" : ", ")+std::string(id);
    }
    if (!Comet::Chemistry::ConfigureReactionRate(id,rate,&chemistryError))
      return Fail(chemistryError,error);
  }
  if (!ignoredRates.empty())
    provenance.push_back({"Chemistry.IgnoredRates",
        ignoredRates+" (inactive variant; rate set to 0)"});

  // 3. Rate tables: chemistry.table.<TABLE>.file is required when an active
  //    reaction uses the table and accepted, but not read, otherwise (so the
  //    variant can be switched on the command line without editing the input).
  //    A relative path is resolved against the directory of the runtime input.
  std::vector<Comet::ChemistryVariants::cLifetimeTable> tables(tableNeeded.size());
  LoadedChemistryTableDigest.clear();
  for (std::size_t table=0;table<tableNeeded.size();table++) {
    const Comet::Chemistry::cCompiledRateTable &record=
        Comet::Chemistry::GetCompiledRateTable(table);
    const std::string key=std::string("chemistry.table.")+record.Id+".file";
    if (!input.Has(key)) {
      if (tableNeeded[table])
        return Fail(std::string("the active chemistry variant needs rate table ")+
            record.Id+": add '"+key+" = <file>' to the runtime input",error);
      continue;
    }
    item=input.Take(key,error);
    std::filesystem::path path(item->value);
    if (path.is_relative() && !LoadedInputDirectory.empty())
      path=std::filesystem::path(LoadedInputDirectory)/path;
    const std::string resolved=path.lexically_normal().string();
    if (!tableNeeded[table]) {
      provenance.push_back({std::string("Chemistry.RateTable.")+record.Id,
          "file="+item->value+"; used=no (no active reaction uses it; not read)"});
      continue;
    }
    if (Upper(record.Model)!="SA1982_OH_LIFETIME")
      return FailAt(*item,std::string("rate table ")+record.Id+" has model "+
          record.Model+", which this executable cannot evaluate",error);
    std::string tableError;
    if (!Comet::ChemistryVariants::ReadLifetimeTable(resolved,&tables[table],
        &tableError))
      return FailAt(*item,tableError+" (resolved from '"+item->value+
          "' against the directory of the runtime input)",error);
    char text[256];
    std::snprintf(text,sizeof(text),"; tau_fuv_s=%.17g; v_h_range_km_s=%.17g..%.17g; rows=%zu",
        tables[table].TauFuvS,tables[table].VelocityKmS.front(),
        tables[table].VelocityKmS.back(),tables[table].VelocityKmS.size());
    provenance.push_back({std::string("Chemistry.RateTable.")+record.Id,
        "file="+resolved+"; sha256="+tables[table].Sha256+text+
        "; model="+record.Model});
    LoadedChemistryTableDigest+=std::string(record.Id)+":"+tables[table].Sha256+";";
  }
  for (const std::string &key:input.PendingWithPrefix("chemistry.table.")) {
    item=input.Take(key,error);
    return FailAt(*item,"unknown chemistry rate-table key '"+key+"'",error);
  }

  item=input.Take("diagnostics.enabled",error);
  if (item==NULL || !ParseBool(*item,&Comet::Diagnostics::Enabled,error)) return false;

  std::fill(Comet::RadiativeCooling::SpeciesModel,
      Comet::RadiativeCooling::SpeciesModel+PIC::nTotalSpecies,0);
  item=input.Take("cooling.H2O.model",error);
  if (item==NULL) return false;
  const int water=FindSpecies("H2O");
  if (water<0) return Fail("runtime I3 input requires compiled species H2O",error);
  if (Upper(item->value)!="GOMBOSI1986_H2O")
    return FailAt(*item,"supported H2O cooling model is GOMBOSI1986_H2O",error);
  Comet::RadiativeCooling::SpeciesModel[water]=static_cast<int>(
      CometaryPhysics::RadiativeCooling::Model::Gombosi1986Water);

  if (!ReadPositiveDouble(input,"nucleus.radius_m",
      &Comet::RadialModel::NucleusRadius,error) ||
      !ReadPositiveDouble(input,"mesh.outer_radius_m",
      &Comet::RadialModel::DomainOuterRadius,error)) return false;
  Comet::RadialModel::DomainRadialExtent=-1.0;
  long int radialCells=0;
  if (!ReadPositiveLong(input,"mesh.radial_cell_count",&radialCells,error) ||
      radialCells>std::numeric_limits<int>::max()) return false;
  Comet::RadialModel::RequestedCellNumber=static_cast<int>(radialCells);
  if (!ReadPositiveDouble(input,"mesh.surface_resolution_m",
      &Comet::RadialModel::SurfaceResolution,error)) return false;

  long int referenceInjection=0;
  if (!ReadPositiveLong(input,"simulation.reference_injection_particles",
      &referenceInjection,error)) return false;
  PIC::ParticleWeightTimeStep::maxReferenceInjectedParticleNumber=
      static_cast<double>(referenceInjection);
  Comet::RadialSimulation::Enabled=true;
  if (!ReadPositiveDouble(input,"simulation.courant_number",
      &Comet::RadialSimulation::CourantNumber,error) ||
      !ReadPositiveDouble(input,"simulation.inner_boundary_temperature_k",
      &Comet::RadialSimulation::InnerBoundaryTemperature,error) ||
      !ReadPositiveLong(input,"simulation.sampling_length",
      &Comet::RadialSimulation::SamplingLength,error) ||
      !ReadPositiveLong(input,"simulation.weight_adaptation_interval",
      &Comet::RadialSimulation::ParticleWeightAdaptationInterval,error) ||
      !ReadPositiveLong(input,"simulation.load_balance_interval",
      &Comet::RadialSimulation::LoadBalanceInterval,error) ||
      !ReadPositiveLong(input,"simulation.max_iterations",
      &Comet::RadialSimulation::MaxIterations,error)) return false;

  item=input.Take("simulation.weight_adaptation_enabled",error);
  if (item==NULL || !ParseBool(*item,
      &Comet::RadialSimulation::ParticleWeightAdaptationEnabled,error)) return false;
  if (!ReadPositiveLong(input,"simulation.particles_per_cell.minimum",
      &Comet::RadialSimulation::MinimumParticlesPerCell,error) ||
      !ReadPositiveLong(input,"simulation.particles_per_cell.maximum",
      &Comet::RadialSimulation::MaximumParticlesPerCell,error)) return false;
  long int chemicalMinimum=0,chemicalMaximum=0;
  if (!ReadPositiveLong(input,"simulation.chemical_only_particles_per_cell.minimum",
      &chemicalMinimum,error) ||
      !ReadPositiveLong(input,"simulation.chemical_only_particles_per_cell.maximum",
      &chemicalMaximum,error)) return false;
  bool lockDirect=false;
  item=input.Take("simulation.lock_direct_source_weights",error);
  if (item==NULL || !ParseBool(*item,&lockDirect,error)) return false;
  // Initial carrier of the species without a direct source (RadialSimulation.h,
  // DaughterCarrierInitialization).  Optional; absent = MAXIMUM_DIRECT_SOURCE,
  // the behaviour of every deck written before 2026-11-30 (I3 included).
  Comet::RadialSimulation::DaughterCarrierInitializationMode=
      Comet::RadialSimulation::DaughterCarrierInitialization::MaximumDirectSource;
  if (input.Has("simulation.daughter_carrier_initialization")) {
    item=input.Take("simulation.daughter_carrier_initialization",error);
    const std::string mode=Upper(item->value);
    if (mode=="REACTION_ANCESTORS")
      Comet::RadialSimulation::DaughterCarrierInitializationMode=
          Comet::RadialSimulation::DaughterCarrierInitialization::ReactionAncestors;
    else if (mode!="MAXIMUM_DIRECT_SOURCE")
      return FailAt(*item,"simulation.daughter_carrier_initialization must be "
          "MAXIMUM_DIRECT_SOURCE or REACTION_ANCESTORS",error);
  }

  if (!ReadPositiveDouble(input,"simulation.emergency_buffer_utilization",
      &Comet::RadialSimulation::EmergencyParticleBufferUtilization,error) ||
      !ReadPositiveDouble(input,"simulation.allocation_low_watermark",
      &Comet::RadialSimulation::AllocationLowWatermark,error) ||
      !ReadPositiveDouble(input,"simulation.allocation_reserve_fraction",
      &Comet::RadialSimulation::AllocationReserveFraction,error) ||
      !ReadPositiveLong(input,"simulation.max_face_transfer_multiplicity",
      &Comet::RadialSimulation::MaximumFaceTransferMultiplicity,error) ||
      !ReadPositiveLong(input,"simulation.max_photochemical_products_per_reaction",
      &Comet::RadialSimulation::MaximumPhotochemicalProductsPerReaction,error) ||
      !ReadPositiveDouble(input,"simulation.convergence_tolerance",
      &Comet::RadialSimulation::ConvergenceTolerance,error)) return false;
  long int convergenceWindows=0;
  if (!ReadPositiveLong(input,"simulation.convergence_windows",
      &convergenceWindows,error) || convergenceWindows>std::numeric_limits<int>::max())
    return false;
  Comet::RadialSimulation::RequiredConvergedWindows=
      static_cast<int>(convergenceWindows);
  Comet::RadialSimulation::IndividualCorrectionWindowsEnabled=false;
  Comet::RadialSimulation::MaximumIndividualCorrectionWindowSplits=-1;
  Comet::RadialSimulation::Stage9ScienceDiagnosticsEnabled=false;

  for (int species=0;species<PIC::nTotalSpecies;species++) {
    char symbol[_MAX_STRING_LENGTH_PIC_];
    PIC::MolecularData::GetChemSymbol(symbol,species);
    if (!ReadPositiveDouble(input,std::string("transport.characteristic_speed.")+
        symbol+"_m_s",&Comet::RadialSimulation::CharacteristicSpeed[species],error))
      return false;
    const bool direct=Comet::Model::SurfaceProductionRate[species]>0.0;
    Comet::RadialSimulation::SpeciesMinimumParticlesPerCell[species]=
        direct ? Comet::RadialSimulation::MinimumParticlesPerCell : chemicalMinimum;
    Comet::RadialSimulation::SpeciesMaximumParticlesPerCell[species]=
        direct ? Comet::RadialSimulation::MaximumParticlesPerCell : chemicalMaximum;
    Comet::RadialSimulation::ParticleWeightLocked[species]=direct && lockDirect ? 1 : 0;
    Comet::RadialSimulation::PopulationPolicySource[species]=direct ?
        Comet::RadialSimulation::PolicySource::DirectSource :
        Comet::RadialSimulation::PolicySource::ChemicalOnly;
    Comet::RadialSimulation::PopulationClass[species]=direct ?
        Comet::RadialSimulation::PolicyClass::DirectSource :
        Comet::RadialSimulation::PolicyClass::ChemicalOnly;
    Comet::RadialSimulation::IndividualCorrectionWindowLower[species]=0.0;
    Comet::RadialSimulation::IndividualCorrectionWindowTarget[species]=0.0;
    Comet::RadialSimulation::IndividualCorrectionWindowUpper[species]=0.0;
    Comet::RadialSimulation::IndividualCorrectionWindowPolicySource[species]=0;
  }

  if (!Comet::Brightness::ResetRuntimeConfiguration(error)) return false;
  item=input.Take("brightness.enabled",error);
  if (item==NULL || !ParseBool(*item,&Comet::Brightness::Enabled,error)) return false;
  if (!Comet::Brightness::Enabled)
    return FailAt(*item,"the I3 runtime model requires brightness.enabled=true",error);
  item=input.Take("brightness.impact_parameter_grid",error);
  if (item==NULL) return false;
  std::vector<std::string> grid=SplitPipe(item->value);
  if (grid.size()!=4)
    return FailAt(*item,"brightness grid expects LOG|LINEAR | MIN_M | MAX_M | COUNT",error);
  const std::string gridMode=Upper(grid[0]);
  if (gridMode=="LOG")
    Comet::Brightness::ImpactParameterGridMode=Comet::Brightness::GridMode::Logarithmic;
  else if (gridMode=="LINEAR")
    Comet::Brightness::ImpactParameterGridMode=Comet::Brightness::GridMode::Linear;
  else return FailAt(*item,"brightness grid mode must be LOG or LINEAR",error);
  In::Assignment scalar=*item;
  scalar.value=grid[1];
  if (!ParseDouble(scalar,&Comet::Brightness::MinimumImpactParameter,error)) return false;
  scalar.value=grid[2];
  if (!ParseDouble(scalar,&Comet::Brightness::MaximumImpactParameter,error)) return false;
  scalar.value=grid[3];
  if (!ParseLong(scalar,&Comet::Brightness::ImpactParameterCount,error)) return false;

  item=input.Take("brightness.observation_geometry",error);
  std::vector<double> geometry;
  if (item==NULL || !ParsePipeDoubles(*item,9,&geometry,error)) return false;
  const double radial[3]={geometry[0],geometry[1],geometry[2]};
  const double los[3]={geometry[3],geometry[4],geometry[5]};
  const double impact[3]={geometry[6],geometry[7],geometry[8]};
  if (!Comet::Brightness::SetObservationGeometry(radial,los,impact,error)) return false;
  double radialVelocityKmS=0.0;
  item=input.Take("brightness.heliocentric_radial_velocity_km_s",error);
  if (item==NULL || !ParseDouble(*item,&radialVelocityKmS,error)) return false;
  double cometVelocity[3];
  for (int component=0;component<3;component++)
    cometVelocity[component]=radialVelocityKmS*1.0e3*radial[component];
  if (!Comet::Brightness::SetCometHeliocentricVelocity(cometVelocity,error))
    return false;

  // Table-derived rates of the active variants (srcHartley2/CHEMISTRY_VARIANTS.md,
  // section 3).  v_h is the case's heliocentric radial velocity, the same value
  // as used for the brightness g factors.  The rates are at 1 AU; the
  // heliocentric law of the compiled reaction (RREF_AU=1) applies (1 AU/r_h)^2.
  for (std::size_t reaction=0;
       reaction<Comet::Chemistry::GetCompiledReactionCount();reaction++) {
    const Comet::Chemistry::cCompiledReactionVariant &variant=
        Comet::Chemistry::GetCompiledReactionVariant(reaction);
    if (variant.RateTable<0 || !Comet::Chemistry::IsReactionVariantActive(reaction))
      continue;
    const std::size_t table=static_cast<std::size_t>(variant.RateTable);
    const Comet::Chemistry::cCompiledRateTable &record=
        Comet::Chemistry::GetCompiledRateTable(table);
    Comet::ChemistryVariants::cSA1982Rates rates;
    std::string rateError;
    if (!Comet::ChemistryVariants::EvaluateSA1982(tables[table],radialVelocityKmS,
        record.ScaleS,record.IonFraction,&rates,&rateError))
      return Fail(std::string("rate table ")+record.Id+": "+rateError,error);
    double rate=0.0;
    if (variant.RateRole==Comet::Chemistry::RateRole::Dissociation)
      rate=rates.Dissociation1AU;
    else if (variant.RateRole==Comet::Chemistry::RateRole::Ionization)
      rate=rates.Ionization1AU;
    else return Fail("compiled chemistry has a table-rate reaction without a role",error);
    if (!(rate>0.0) || !std::isfinite(rate))
      return Fail(std::string("rate table ")+record.Id+" gives a non-positive rate for "+
          Comet::Chemistry::GetCompiledReactionId(reaction),error);
    const char *id=Comet::Chemistry::GetCompiledReactionId(reaction);
    if (!Comet::Chemistry::ConfigureReactionRate(id,rate,&chemistryError))
      return Fail(chemistryError,error);
    char text[512];
    std::snprintf(text,sizeof(text),
        "rate_1au_s-1=%.17g; v_h_km_s=%.17g; ohtaus_1e5_s=%.17g; clamped=%s; "
        "scale_s=%.17g; ion_fraction=%.17g; table=%s",
        rate,rates.VelocityKmS,rates.Ohtaus,rates.Clamped ?
            "yes (v_h outside the table; end value used)" : "no",
        record.ScaleS,record.IonFraction,record.Id);
    provenance.push_back({std::string("Chemistry.TableRate.")+id,text});
    std::snprintf(text,sizeof(text),"%s=%.17g;",id,rate);
    LoadedChemistryTableDigest+=text;
  }

  item=input.Take("brightness.velocity_domain_policy",error);
  if (item==NULL) return false;
  const std::string velocityPolicy=Upper(item->value);
  if (velocityPolicy=="ABORT")
    Comet::Brightness::OutOfRangeVelocityPolicy=
        Comet::Brightness::VelocityDomainPolicy::Abort;
  else if (velocityPolicy=="EXCLUDE_AND_REPORT")
    Comet::Brightness::OutOfRangeVelocityPolicy=
        Comet::Brightness::VelocityDomainPolicy::ExcludeAndReport;
  else return FailAt(*item,
      "brightness.velocity_domain_policy must be ABORT or EXCLUDE_AND_REPORT",error);

  // brightness.emission.OH and .H come first when present (lines 0 and 1, as
  // in every I3 deck); a deck without OH or H (i3_nife) omits them.  Further
  // lines keep their input order, e.g. the O I 130.4-nm components
  // brightness.emission.O_DIRECT_KVB2022, ...  Each record names its species
  // and model explicitly; the key suffix is a label.
  int lineCount=0;
  for (const char *key:{"brightness.emission.OH","brightness.emission.H"}) {
    if (!input.Has(key)) continue;
    if (!ConfigureEmission(input,key,lineCount,error)) return false;
    lineCount++;
  }
  for (const std::string &key:input.PendingWithPrefix("brightness.emission.")) {
    if (lineCount>=Comet::Brightness::MaxEmissionLines)
      return Fail("too many brightness.emission records",error);
    if (!ConfigureEmission(input,key,lineCount,error)) return false;
    lineCount++;
  }
  Comet::Brightness::EmissionLineCount=lineCount;
  if (lineCount==0)
    return Fail("the I3 runtime model requires at least one brightness.emission record",error);

  // The O I solar fluxes are required by, and only accepted with, a model
  // that uses them; an unused irradiance record would otherwise read as if it
  // affected the archived run.
  bool needsOxygenTriplet=false,needsLymanBeta=false,needsLymanAlpha=false;
  for (int line=0;line<lineCount;line++) {
    const int model=Comet::Brightness::GFactorModel[line];
    needsLymanAlpha=needsLymanAlpha ||
        model==Comet::Brightness::GFactor::HydrogenLymanAlphaIKL2020;
    needsOxygenTriplet=needsOxygenTriplet ||
        model==Comet::Brightness::GFactor::OxygenI1304DirectKVB2022GroundJ2 ||
        model==Comet::Brightness::GFactor::OxygenI1304DirectSUMER2001GroundJ2;
    needsLymanBeta=needsLymanBeta ||
        model==Comet::Brightness::GFactor::OxygenI1304LymanBetaBowenSUMER2001GroundJ2;
  }
  const std::string oxygenKey=
      "brightness.solar_oi1304_triplet_flux_1au_photon_cm-2_s-1";
  const std::string lymanBetaKey="brightness.solar_lyb_flux_1au_photon_cm-2_s-1";
  double solarFluxCm2Value=0.0;
  const std::string lymanAlphaKey="brightness.solar_lya_flux_1au_photon_cm-2_s-1";
  if (needsLymanAlpha) {
    if (!ReadPositiveDouble(input,lymanAlphaKey,&solarFluxCm2Value,error)) return false;
    Comet::Brightness::SolarLymanAlphaFlux1AU=solarFluxCm2Value*1.0e4;
  }
  else if (input.Has(lymanAlphaKey)) {
    const In::Assignment *unused=input.Take(lymanAlphaKey,error);
    return FailAt(*unused,lymanAlphaKey+" requires H_LYA_IKL2020",error);
  }
  if (needsOxygenTriplet) {
    if (!ReadPositiveDouble(input,oxygenKey,&solarFluxCm2Value,error)) return false;
    Comet::Brightness::SolarOxygen1304TripletFlux1AU=solarFluxCm2Value*1.0e4;
  }
  else if (input.Has(oxygenKey)) {
    const In::Assignment *unused=input.Take(oxygenKey,error);
    return FailAt(*unused,oxygenKey+" requires an O I 130.4-nm direct model",error);
  }
  if (needsLymanBeta) {
    if (!ReadPositiveDouble(input,lymanBetaKey,&solarFluxCm2Value,error)) return false;
    Comet::Brightness::SolarLymanBetaFlux1AU=solarFluxCm2Value*1.0e4;
  }
  else if (input.Has(lymanBetaKey)) {
    const In::Assignment *unused=input.Take(lymanBetaKey,error);
    return FailAt(*unused,lymanBetaKey+" requires O_I_1304_SUMER2001_LYB_BOWEN_J2",error);
  }

  bool dust=false;
  item=input.Take("dust.enabled",error);
  if (item==NULL || !ParseBool(*item,&dust,error)) return false;
  if (dust) return FailAt(*item,"dust is not compiled into the I3 executable",error);

  Comet::Chemistry::SetVariantProvenance(provenance);
  return input.Finish(error);
}

std::uint64_t HashCanonical(const std::string &text) {
  std::uint64_t hash=UINT64_C(1469598103934665603);
  for (unsigned char byte:text) {
    hash^=byte;
    hash*=UINT64_C(1099511628211);
  }
  return hash;
}
}  // namespace

bool Comet::RuntimeInput::LoadAndApply(const std::string &path,
    const std::string &caseName,std::string *error) {
  In::Document document;
  In::Status status=In::ParseFile(path,&document);
  std::string localError=status.ok() ? std::string() : status.message;
  const In::Block *application=NULL;
  In::Block resolved;
  if (status.ok()) {
    status=In::RequireNoAssignments(document.root);
    if (status.ok()) status=In::RequireOnlyBlocks(document.root,{"application"},
        "the AMPS runtime-input root");
    if (status.ok()) {
      if (document.root.blocks.size()!=1 ||
          document.root.blocks.front().kind!="application" ||
          document.root.blocks.front().name!="comet")
        status=In::Status::Error(
            "runtime comet input requires exactly '#begin application: comet'");
      else application=&document.root.blocks.front();
    }
    if (status.ok()) status=In::ResolveCase(*application,caseName,&resolved);
    if (!status.ok()) localError=status.message;
  }

  int localOK=status.ok() ? 1 : 0,globalOK=0;
  MPI_Allreduce(&localOK,&globalOK,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  if (!globalOK)
    return Fail(localOK ? "another MPI rank could not parse/select the runtime input" :
        localError,error);

  const std::string canonical=In::ToCanonicalText(resolved);
  const unsigned long long localHash=HashCanonical(canonical);
  unsigned long long minimumHash=0,maximumHash=0;
  MPI_Allreduce(&localHash,&minimumHash,1,MPI_UNSIGNED_LONG_LONG,MPI_MIN,
      MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&localHash,&maximumHash,1,MPI_UNSIGNED_LONG_LONG,MPI_MAX,
      MPI_GLOBAL_COMMUNICATOR);
  if (minimumHash!=maximumHash)
    return Fail("MPI ranks resolved different runtime comet inputs",error);

  std::string applyError;
  LoadedInputDirectory=std::filesystem::path(path).parent_path().string();
  localOK=ApplyCometBlock(resolved,caseName,&applyError) ? 1 : 0;
  MPI_Allreduce(&localOK,&globalOK,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  if (!globalOK)
    return Fail(localOK ? "another MPI rank rejected the runtime comet input" :
        applyError,error);

  // Every rank read the chemistry rate tables itself; they must have read the
  // same bytes and derived the same rates.
  const unsigned long long localTableHash=
      HashCanonical(LoadedChemistryTableDigest);
  MPI_Allreduce(&localTableHash,&minimumHash,1,MPI_UNSIGNED_LONG_LONG,MPI_MIN,
      MPI_GLOBAL_COMMUNICATOR);
  MPI_Allreduce(&localTableHash,&maximumHash,1,MPI_UNSIGNED_LONG_LONG,MPI_MAX,
      MPI_GLOBAL_COMMUNICATOR);
  if (minimumHash!=maximumHash)
    return Fail("MPI ranks read different chemistry rate tables",error);

  LoadedInputPath=path;
  LoadedCaseName=caseName;
  return true;
}

const std::string& Comet::RuntimeInput::LoadedPath() { return LoadedInputPath; }

bool Comet::RuntimeInput::AddChemistryVariantOverride(
    const std::string &assignment,std::string *error) {
  const std::size_t equal=assignment.find('=');
  const std::string group=equal==std::string::npos ? std::string() :
      Trim(assignment.substr(0,equal));
  const std::string variant=equal==std::string::npos ? std::string() :
      Trim(assignment.substr(equal+1));
  if (group.empty() || variant.empty())
    return Fail("--chemistry-variant expects GROUP=VARIANT, got '"+assignment+"'",error);
  for (const auto &selection:ChemistryVariantOverrides)
    if (Upper(selection.first)==Upper(group))
      return Fail("--chemistry-variant selects group "+group+" more than once",error);
  ChemistryVariantOverrides.push_back({group,variant});
  return true;
}

bool Comet::RuntimeInput::HasChemistryVariantOverrides() {
  return !ChemistryVariantOverrides.empty();
}
const std::string& Comet::RuntimeInput::SelectedCase() { return LoadedCaseName; }
