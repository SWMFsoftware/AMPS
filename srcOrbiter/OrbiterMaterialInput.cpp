#include "OrbiterMaterialInput.h"

#include <algorithm>
#include <charconv>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <locale>
#include <map>
#include <set>
#include <sstream>
#include <utility>

#include "Surface.h"
#include "src/general/input/amps_input_digest.h"

namespace Orbiter { namespace Materials {

namespace {
namespace In=AMPS::Input;

// Only startup writes this state. All ranks validate the same resolved
// settings and mesh digest before any particle can see a material.
Plan active;
double meshScaleToMetres=0.0;

In::Status CheckKeys(const In::Block &block,const std::set<std::string> &keys) {
  for (const auto &field : block.assignments) {
    if (!keys.count(field.key)) return In::ErrorAt(field.where,
        "unexpected key '"+field.key+"' in '"+block.Label()+"'",field.text);
  }
  return In::Status::OK();
}

// Accept comma or whitespace separators, but never empty fields, zero,
// negative, overflowing or partially parsed IDs. Even two assignments to
// the same material are ambiguous authoring errors, so reject duplicates.
In::Status AssignAttributes(const In::Assignment &field,Plan *plan,Material *material) {
  const char *cursor=field.value.data();
  const char *end=cursor+field.value.size();
  auto space=[&]() {
    const char *begin=cursor;
    while (cursor!=end && std::isspace(static_cast<unsigned char>(*cursor))) ++cursor;
    return cursor!=begin;
  };
  auto invalid=[&]() {
    return In::ErrorAt(field.where,"attribute_ids requires positive integer NASTRAN property IDs",field.text);
  };

  space();
  for (;;) {
    int id=0;
    const auto number=std::from_chars(cursor,end,id);
    if (number.ec!=std::errc() || id<=0) return invalid();
    if (!plan->materialByAttribute.emplace(id,plan->materials.size()).second) return In::ErrorAt(field.where,
        "face attribute "+std::to_string(id)+" is assigned more than once",field.text);
    material->attributeIds.push_back(id);
    cursor=number.ptr;
    const bool whitespace=space();
    if (cursor==end) return In::Status::OK();
    if (*cursor==',') {
      ++cursor;
      space();
    }
    else if (!whitespace) return invalid();
  }
}

In::Status ParseParameters(const In::Block &physics,Material *material) {
  const auto *model=physics.Find("model");
  if (model==nullptr) return In::ErrorAt(physics.begin,"a material's gas_surface_interaction requires model");
  const auto *temperature=physics.Find("wall_temperature_k");
  if (temperature==nullptr) return In::ErrorAt(physics.begin,
      "a material requires an explicit wall_temperature_k");

  material->model=Surface::Model::Code(model->value);
  switch (material->model) {
  case Surface::Model::Specular:
  case Surface::Model::Diffuse:
  case Surface::Model::Maxwell:
  case Surface::Model::CLL:
  case Surface::Model::DRIA:
    break;
  default:
    return In::ErrorAt(model->where,"facet materials support specular, diffuse, maxwell, cll and dria",model->text);
  }

  for (const auto &species : physics.blocks) {
    const auto status=In::RequireOnlyBlocks(species,{},"the material species settings");
    if (!status.ok()) return status;
  }
  // Use the uniform-wall validator for exactly the same keys, dimensions,
  // coefficient bounds and required species. Validate restores all its
  // temporary startup state. No global model or coefficient changes at a hit.
  std::string error;
  if (!Surface::RuntimeInput::Validate(physics,&error)) return In::Status::Error(error);

  material->temperatureK=std::strtod(temperature->value.c_str(),nullptr);
  std::map<std::string,double> coefficients;
  for (const auto &field : In::Flatten(physics)) {
    if (field.key.compare(0,8,"species.")==0) {
      coefficients.emplace(field.key,std::strtod(field.value.c_str(),nullptr));
    }
  }
  for (int species=0;species<PIC::nTotalSpecies;++species) {
    const std::string prefix=std::string("species.")+PIC::MolecularData::GetChemSymbol(species)+'.';
    auto &parameters=material->species[species];
    switch (material->model) {
    case Surface::Model::Maxwell:
      parameters.accommodation=coefficients.at(prefix+"accommodation");
      break;
    case Surface::Model::CLL:
      parameters.normalEnergy=coefficients.at(prefix+"normal_energy_accommodation");
      parameters.tangentialMomentum=coefficients.at(prefix+"tangential_momentum_accommodation");
      break;
    case Surface::Model::DRIA:
      parameters.energy=coefficients.at(prefix+"energy_accommodation");
      break;
    }
  }
  return In::Status::OK();
}

bool Fail(const std::string &message,std::string *error) {
  if (error!=nullptr) *error=message;
  return false;
}

// The input grammar admits only letters, digits, hyphens and underscores in
// material names. Escape anyway so the compiled species names are also safe.
std::string Quote(const std::string &text) {
  std::ostringstream out;
  out<<'"';
  for (unsigned char ch : text) {
    if (ch=='"' || ch=='\\') out << '\\' << static_cast<char>(ch);
    else if (ch<0x20) out<<"\\u00"<<std::hex<<std::setfill('0')<<std::setw(2)<<static_cast<int>(ch);
    else out<<static_cast<char>(ch);
  }
  out<<'"';
  return out.str();
}
}

In::Status Parse(const In::Block &block,Plan *plan) {
  Plan parsed;
  auto status=CheckKeys(block,{"mesh_sha256"});
  if (!status.ok()) return status;
  status=In::RequireOnlyBlocks(block,{"material"},"the facet material settings");
  if (!status.ok()) return status;
  const auto *digest=block.Find("mesh_sha256");
  if (digest==nullptr) return In::ErrorAt(block.begin,"facet materials require mesh_sha256");
  if (digest->value.size()!=64 || !std::all_of(digest->value.begin(),digest->value.end(),
      [](char c) {return (c>='0' && c<='9') || (c>='a' && c<='f');})) {
    return In::ErrorAt(digest->where,"mesh_sha256 requires 64 lowercase hexadecimal digits",digest->text);
  }
  parsed.meshSha256=digest->value;
  if (block.blocks.empty()) return In::ErrorAt(block.begin,"at least one named material is required");

  for (const auto &entry : block.blocks) {
    if (entry.name.empty()) return In::ErrorAt(entry.begin,"a material block requires a name");
    // Element numbers and property groups are different namespaces. In
    // particular, GOCE has EIDs 1..300 but only PID 1 in the original mesh.
    if (const auto *old=entry.Find("facet_ids")) return In::ErrorAt(old->where,
        "facet_ids selects elements. Use attribute_ids with the mesh property IDs",old->text);
    status=CheckKeys(entry,{"attribute_ids"});
    if (!status.ok()) return status;
    const auto *attributes=entry.Find("attribute_ids");
    if (attributes==nullptr) return In::ErrorAt(entry.begin,"a material requires attribute_ids");
    if (entry.blocks.size()!=1 || entry.blocks.front().Label()!="physics: gas_surface_interaction") {
      return In::ErrorAt(entry.begin,"a material requires one complete 'physics: gas_surface_interaction' block");
    }
    Material material;
    material.name=entry.name;
    status=ParseParameters(entry.blocks.front(),&material);
    if (!status.ok()) return status;
    status=AssignAttributes(*attributes,&parsed,&material);
    if (!status.ok()) return status;
    parsed.materials.push_back(std::move(material));
  }
  *plan=std::move(parsed);
  return In::Status::OK();
}

void Install(Plan plan) {
  active=std::move(plan);
  meshScaleToMetres=0.0;
}

bool Enabled() {return !active.materials.empty();}

bool CheckMesh(const std::string &path,std::string *error) {
  std::ifstream source(path,std::ios::binary);
  if (!source) return Fail("could not open material mesh '"+path+"'",error);
  const std::string bytes{std::istreambuf_iterator<char>(source),std::istreambuf_iterator<char>()};
  if (source.bad()) return Fail("could not read material mesh '"+path+"'",error);
  const auto digest=AMPS::InputDigest::Sha256Hex(bytes);
  if (digest!=active.meshSha256) return Fail("material mesh SHA-256 mismatch for '"+path+
      "' (expected "+active.meshSha256+", read "+digest+")",error);
  return true;
}

bool BindAttributes(double scaleToMetres,std::string *error) {
  if (!(scaleToMetres>0.0) || !std::isfinite(scaleToMetres)) {
    return Fail("facet materials require a positive mesh scale in metres",error);
  }
  if (CutCell::nBoundaryTriangleFaces<=0 || !CutCell::BoundaryTriangleFaces) {
    return Fail("facet materials require a nonempty triangle mesh",error);
  }
  // Count the actual faces, including repeated property IDs. Check both
  // directions of coverage before publishing any counts. An unused tag is
  // an error even if other tags for that same material are present.
  std::vector<std::size_t> counts(active.materials.size());
  std::set<int> found;
  for (int i=0;i<CutCell::nBoundaryTriangleFaces;++i) {
    const int id=CutCell::BoundaryTriangleFaces[i].attribute;
    const auto entry=active.materialByAttribute.find(id);
    if (entry==active.materialByAttribute.end()) return Fail("mesh face attribute "+std::to_string(id)+" has no material assignment",error);
    found.insert(id);
    ++counts[entry->second];
  }
  for (const auto &material : active.materials) for (int id : material.attributeIds) {
    if (!found.count(id)) return Fail("assigned face attribute "+std::to_string(id)+" is absent from the mesh",error);
  }
  // Surface sources also use these native IDs. A retagged mesh that has
  // lost a configured source group would leave an empty ejection table.
  for (int i=0;i<InjectionModel::FaceEjection::InjectionDataTableLength;++i) {
    const int id=InjectionModel::FaceEjection::InjectionDataTable[i].faceat;
    if (!found.count(id)) return Fail("injection face attribute "+std::to_string(id)+" is absent from the mesh",error);
  }
  for (std::size_t i=0;i<counts.size();++i) active.materials[i].facetCount=counts[i];
  meshScaleToMetres=scaleToMetres;
  return true;
}

void Reflect(int species,double *velocity,CutCell::cTriangleFace *face) {
  // Use the actual contact's native group on every bounce. The lookup
  // neither writes to the face nor depends on triangle order or Temp_ID.
  const Plan &plan=active;
  const auto entry=plan.materialByAttribute.find(face->attribute);
  if (entry==plan.materialByAttribute.end()) {
    exit(__LINE__,__FILE__,"Error: unbound face attribute in the Orbiter material boundary");
    return;
  }
  const auto &material=plan.materials[entry->second];
  const auto &coefficients=material.species[species];
  const double temperature=material.temperatureK;
  // Use the same explicit-parameter kernels and random draws as the uniform
  // processors. All five branches re-emit immediately in the local face frame.
  switch (material.model) {
  case Surface::Model::Specular:
    Surface::SpecularReflection::Reflect(velocity,face);
    break;
  case Surface::Model::Diffuse:
    Surface::DiffuseReflection::Reemit(velocity,temperature,species,face);
    break;
  case Surface::Model::Maxwell:
    if (rnd()<coefficients.accommodation) Surface::DiffuseReflection::Reemit(velocity,temperature,species,face);
    else Surface::SpecularReflection::Reflect(velocity,face);
    break;
  case Surface::Model::CLL:
    Surface::CLL::Reflect(velocity,coefficients.normalEnergy,coefficients.tangentialMomentum,temperature,species,face);
    break;
  case Surface::Model::DRIA:
    Surface::DRIA::Reflect(velocity,coefficients.energy,temperature,species,face);
    break;
  default:
    exit(__LINE__,__FILE__,"Error: unknown model in the Orbiter material boundary");
  }
}

std::string ConfigurationJson() {
  std::ostringstream out;
  out.imbue(std::locale::classic());
  out<<std::setprecision(std::numeric_limits<double>::max_digits10);
  out<<"{\"mode\":\"facet_materials\",\"mesh_sha256\":"<<Quote(active.meshSha256)
     <<",\"mesh_scale_to_m\":"<<meshScaleToMetres<<",\"materials\":[";
  for (std::size_t i=0;i<active.materials.size();++i) {
    const auto &material=active.materials[i];
    if (i!=0) out<<',';
    out<<"{\"name\":"<<Quote(material.name)<<",\"attribute_ids\":[";
    for (std::size_t j=0;j<material.attributeIds.size();++j) {
      if (j!=0) out<<',';
      out<<material.attributeIds[j];
    }
    out<<"],\"facet_count\":"<<material.facetCount
       <<",\"wall_temperature_k\":"<<material.temperatureK<<",\"model\":"<<Quote(Surface::Model::Name(material.model))
       <<",\"species_parameters\":{";
    for (int species=0;species<PIC::nTotalSpecies;++species) {
      if (species!=0) out<<',';
      out<<Quote(PIC::MolecularData::GetChemSymbol(species))<<":{";
      const auto &coef=material.species[species];
      switch (material.model) {
      case Surface::Model::Maxwell: out<<"\"accommodation\":"<<coef.accommodation; break;
      case Surface::Model::CLL: out<<"\"normal_energy_accommodation\":"<<coef.normalEnergy
          <<",\"tangential_momentum_accommodation\":"<<coef.tangentialMomentum; break;
      case Surface::Model::DRIA: out<<"\"energy_accommodation\":"<<coef.energy; break;
      }
      out<<'}';
    }
    out<<"}}";
  }
  out<<"]}";
  return out.str();
}

} }
