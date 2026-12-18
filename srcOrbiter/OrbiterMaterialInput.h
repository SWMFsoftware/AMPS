#ifndef ORBITER_MATERIAL_INPUT_H
#define ORBITER_MATERIAL_INPUT_H

#include <array>
#include <string>
#include <unordered_map>
#include <vector>

#include "pic.h"
#include "src/general/input/amps_input.h"

namespace Orbiter { namespace Materials {

// Parameters have the same meanings as the corresponding uniform-wall model.
// A material shares a model and a temperature, while its coefficients may
// differ for every compiled gas species.
struct SpeciesParameters {
  double accommodation=0.0;       // Maxwell diffuse probability
  double normalEnergy=0.0;        // CLL energy accommodation
  double tangentialMomentum=0.0;  // CLL momentum accommodation
  double energy=0.0;              // DRIA energy accommodation
};

struct Material {
  std::string name;
  int model=-1;
  double temperatureK=0.0;
  std::array<SpeciesParameters,PIC::nTotalSpecies> species{};
  // Keep the input order for a reproducible receipt. Several distinct mesh
  // groups can share this material, and each can contain many triangles.
  std::vector<int> attributeIds;
  std::size_t facetCount=0;
};

struct Plan {
  std::string meshSha256;
  std::vector<Material> materials;
  // Sparse native group ID -> index in materials. Never allocate by max ID.
  std::unordered_map<int,std::size_t> materialByAttribute;
};

// Parse and validate all materials without installing any runtime state.
AMPS::Input::Status Parse(const AMPS::Input::Block &block,Plan *plan);
void Install(Plan plan);
bool Enabled();

// Hash the selected BDF before loading it. Validate the *loaded* native
// attributes and count the triangles belonging to each material afterwards.
bool CheckMesh(const std::string &path,std::string *error);
bool BindAttributes(double scaleToMetres,std::string *error);

// Used by the existing cut-surface callback before momentum/energy sampling.
// All read-only data have been checked and bound before any particle is moved.
void Reflect(int species,double *velocity,CutCell::cTriangleFace *face);

// Only used when a material wall is enabled. Homogeneous force records keep
// their original representation.
std::string ConfigurationJson();

} }

#endif
