// Conditional C2 diagnostic. The maintained front provider supplies the
// geometry, ambient, characteristic speeds and jump on each quadrature
// patch. This executable neither approximates the RH jump nor injects SEPs.
#include "shock_front/provider.h"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>

namespace {
namespace SF = SEP::CoronaSwcme::ShockFront;
namespace CW = SEP::CoronaSwcme;
namespace CME = SEP::CoronalCME;

std::string Read(const std::filesystem::path& path) {
  std::ifstream stream(path, std::ios::binary);
  if (!stream) throw std::runtime_error("cannot read C2 input " + path.string());
  std::string bytes((std::istreambuf_iterator<char>(stream)), {});
  if (stream.bad()) throw std::runtime_error("C2 input read failed");
  return bytes;
}

template<class T> T Checked(SEP::Core::Result<T> result) {
  if (!result.ok()) throw std::runtime_error(result.status.message);
  return std::move(result.value);
}
}

int main(int argc, char** argv) try {
  if (argc != 3) throw std::runtime_error("usage: coronal-candidate-probe CANDIDATE-DIR EPOCH-SECONDS");
  const std::filesystem::path dir(argv[1]);
  const std::string request(argv[2]);
  std::size_t parsed = 0;
  const double epoch = std::stod(request, &parsed);
  if (parsed != request.size()) throw std::runtime_error("invalid probe epoch");
  auto config = Checked(SF::ResolveConfiguration(Read(dir/"trial.event"),
      [&](const std::string& asset) {
        // The generated candidate directory owns its one hashed field file.
        // Refuse a path outside this packet before the resolver reads bytes.
        if (asset!="analytic_quadrupole.csv" && asset!="wso_cr1965.harmonics.csv")
          throw std::runtime_error("unexpected C2 field name");
        return SEP::Core::Result<std::string>::Success(Read(dir/asset));
      }, "trial.event"));
  const auto provider = Checked(SF::Provider::Create(config));
  const auto surface = Checked(provider->EvaluateEpoch(epoch, 1));
  if (surface->records.empty()) throw std::runtime_error("no native C2 surface quadrature");
  std::cout << std::setprecision(17)
            << "patch_id,x_m,y_m,z_m,area_m2,state,region,ne_m3,rho_kg_m3,"
               "p_pa,b_t,cos_bn,un_m_s,vn_m_s,u1_m_s,cf_m_s,mach,compression\n";
  for (const auto& record : surface->records) {
    const auto& g = record.geometry;
    const auto& upstream = record.upstream;
    const auto& p = upstream.plasma;
    std::cout << g.stableId << ',' << g.positionM.x << ',' << g.positionM.y << ','
              << g.positionM.z << ',' << g.areaM2 << ',' << SF::Name(record.status) << ',';
    // A provider-level ambient or geometry failure has no numeric state.
    // Keep its row and typed status so the scan cannot turn a missing region
    // into a low-density non-match. The shock's particle-side conditions
    // would need further topology and coverage before an event admission.
    if (!(p.electronNumberDensityM3>0) || !(record.characteristics.fastSpeedMPerS>0)) {
      std::cout << ",,,,,,,,,,,\n";
      continue;
    }
    // The native upstream flow velocity and shock-normal front speed in
    // HCI define u1. Use signed obliquity for provenance and the actual
    // thermal plus magnetic fast characteristics from the local primitive.
    std::cout << CW::Name(upstream.region) << ',' << p.electronNumberDensityM3 << ','
              << p.massDensityKgM3 << ',' << p.pressurePa << ',' << CME::Norm(upstream.magneticFieldT)
              << ',' << record.signedMagneticNormalCosine << ','
              << CME::Dot(upstream.velocityMPerS,g.outwardNormal) << ',' << g.normalSpeedMPerS
              << ',' << record.inflowMPerS << ',' << record.characteristics.fastSpeedMPerS << ','
              << record.fastMach << ',';
    if (record.status == SF::FrontStatus::SolvedFastShock && record.downstreamValid)
      std::cout << record.jump.compressionRatio;
    std::cout << '\n';
  }
  if (!std::cout) throw std::runtime_error("C2 surface CSV write failed");
  return 0;
} catch (const std::exception& problem) {
  std::cerr << problem.what() << '\n';
  return 1;
}
