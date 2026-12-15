// Proposal sizing only. Use the actual v1.3 trajectory, Parker wind, field
// and fast-shock classifier on the equatorial ray of conditional.event.
// Axisymmetry makes the local scalar jump independent of longitude. This
// calculation has no line tracer, accelerator inventory or observer flux.
// Its CSV describes trial input scales, with no observational verdict.
#include "shock_front/provider.h"
#include "sep_coronal_cme/constants.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace {
namespace SF = SEP::CoronaSwcme::ShockFront;
namespace CME = SEP::CoronalCME;
namespace K = CME::Constants;

std::string Read(const std::string& path) {
  // Hash verification in ResolveConfiguration needs the exact asset bytes.
  std::ifstream file(path, std::ios::binary);
  std::ostringstream contents;
  if (!file || !(contents << file.rdbuf()) || file.bad())
    throw std::runtime_error("cannot read " + path);
  return contents.str();
}

template<class T> T Checked(SEP::Core::Result<T> result) {
  if (!result.ok()) throw std::runtime_error(result.status.message);
  return std::move(result.value);
}

bool Sample(const SF::Provider& provider, double seconds, std::ostream& rows) {
  constexpr double c = K::kSpeedOfLightMPerS;
  constexpr double mev = 1.e6*K::kElementaryChargeC;
  constexpr double rest = K::kProtonMassKg*c*c;
  constexpr double seed = 0.10*mev;
  constexpr double seedEfficiency = 1.e-6;
  constexpr double confinementM = 1.e8;
  // Local particle speed uses the plasma-frame kinetic energy. The shock
  // speed and the undisturbed wind both use HCI. Their normal difference u1
  // tests the diffusion ordering at injection, independently of a GOES fit.
  const double seedSpeed = c*std::sqrt(seed*(seed+2*rest))/(seed+rest);
  const auto ray = Checked(provider.EvaluateRay({1,0,0},seconds));
  const auto front = Checked(provider.EvaluateFrontPoint(ray.positionM,seconds));
  const auto field = front.upstream.magneticFieldT;
  const double B = CME::Norm(field);
  const double normalB = std::abs(CME::Dot(field,ray.outwardNormal));
  const double u1 = front.inflowMPerS;
  const double density = front.upstream.plasma.protonNumberDensityM3;
  if (!(normalB>0 && B>0 && density>0 && std::isfinite(front.fastMach)))
    throw std::runtime_error("missing upstream state or transverse intersection");
  // m is based on the normal magnetic field, unlike the ordinary Alfven
  // Mach number. The pole r=m bounds the regular oblique fast branch.
  // Use this deck's pure hydrogen with zero electron mass. Beta includes
  // both thermal pressures and uses the full field. Report acute angles
  // from the actual primitives on each side, independent of field polarity.
  const double m = K::kVacuumPermeabilityHPerM*(K::kProtonMassKg*density)
                 * (u1/normalB)*(u1/normalB);
  const double beta = 2*K::kVacuumPermeabilityHPerM*front.upstream.plasma.pressurePa/(B*B);
  const auto angleDeg = [&](const auto& b) {
    return (180/K::kPi)*std::atan2(CME::Norm(CME::Cross(b,ray.outwardNormal)),
                                   std::abs(CME::Dot(b,ray.outwardNormal)));
  };
  rows << seconds << ',' << CME::Norm(ray.positionM)/K::kSolarRadiusM << ','
       << ray.normalSpeedMPerS/1000 << ',' << u1/1000 << ',' << B*1.e9 << ','
       << density*1.e-6 << ',' << normalB*1.e9 << ',' << front.upstream.plasma.pressurePa
       << ',' << front.fastMach << ',' << m << ',' << beta << ',' << angleDeg(field)
       << ',' << SF::Name(front.status);
  // Absence of a fast shock is a physical outcome. A missing jump solution
  // on a superfast patch disqualifies that row and the trajectory as a whole.
  if (front.status==SF::FrontStatus::SubfastFront ||
      front.status==SF::FrontStatus::NonForwardInflow) {
    rows << ",,,,,0,,\n";
    return true;
  }
  if (front.status!=SF::FrontStatus::SolvedFastShock || !front.downstreamValid) {
    // The ray queries are independent. Keep evaluating later states for
    // sizing, with missing jump outputs and an unsuccessful process status.
    // No particle calculation may advance across these unresolved epochs.
    rows << ",,,,,,,\n";
    std::cerr << "unresolved front at " << seconds << " s " << front.reason << '\n';
    return false;
  }

  // The regular oblique fast branch stays super-Alfvenic downstream
  // with respect to the normal component of B. Recompute the ratio from
  // the returned primitive so a mislabeled root remains visible in the
  // sizing CSV. Do not turn a spurious compression spike into a source.
  const double r = front.jump.compressionRatio;
  if (!(r>1 && u1>0)) throw std::runtime_error("invalid compressive jump");
  const auto& down = front.jump.downstream;
  const double u2 = ray.normalSpeedMPerS-CME::Dot(down.velocityMPerS,ray.outwardNormal);
  const double bn2 = std::abs(CME::Dot(down.magneticFieldT,ray.outwardNormal));
  if (!(bn2>0)) throw std::runtime_error("zero downstream normal field");
  const double mach2 = u2*std::sqrt(K::kVacuumPermeabilityHPerM*down.massDensityKgM3)/bn2;
  if (!std::isfinite(mach2)) throw std::runtime_error("invalid downstream state");
  rows << ',' << r << ',' << mach2 << ',' << angleDeg(down.magneticFieldT);
  if (!(mach2>1)) {
    rows << ",,,,\n";
    std::cerr << "downstream normal Alfven Mach " << mach2 << " at " << seconds << " s\n";
    return false;
  }

  // Scale the swept number per unit magnetic flux, n_p*u1/|B.n|, by the
  // proposed seed efficiency. q is the low-momentum steady DSA diagnostic.
  // Neither number is the escaping flux or a spectral boundary condition.
  const double seedsPerWbS = seedEfficiency*density*u1/normalB;

  // The instantaneous isotropic Bohm scale satisfies kappa_B/u1=L_c.
  // For p*v = H = 3*e*B*u1*L_c, solve T(T+2M)/(T+M)=H in joules,
  // using a rationalized root. This estimates the momentum range to
  // resolve. The matched transport calculation must never clip at this T.
  const double H = 3*K::kElementaryChargeC*B*u1*confinementM;
  const double scale = 0.5*H*(1+H/(std::hypot(H,2*rest)+2*rest));
  rows << ',' << 3*r/(r-1) << ',' << seedsPerWbS << ','
       << 3*u1/seedSpeed << ',' << scale/mev << '\n';
  return true;
}
} // namespace

int main(int argc, char** argv) {
  try {
    const bool zoom = argc==3 && std::string(argv[2])=="--first-hour";
    if (argc!=2 && !zoom)
      throw std::runtime_error("usage: front-sizing PROPOSAL_INPUT_DIRECTORY [--first-hour]");
    const std::string dir = std::string(argv[1])+"/";
    const auto config = Checked(SF::ResolveConfiguration(Read(dir+"conditional.event"),
        [&](const std::string& asset) {
          if (asset!="analytic_quadrupole.csv")
            throw std::runtime_error("only the proposed analytic field is supported");
          return SEP::Core::Result<std::string>::Success(Read(dir+asset));
        },"conditional.event"));
    const auto provider = Checked(SF::Provider::Create(config));
    // Include the exact final epoch. This is a time grid for sizing, so an
    // internal onset between samples still requires root finding in AMPS.
    std::ostringstream rows;
    rows << std::setprecision(17)
         << "elapsed_s,radius_Rsun,Vn_km_s,u1_km_s,B_nT,np_cm3,abs_Bn_nT,P_Pa,fast_Mach,"
            "m,beta,theta1_deg,status,compression,downstream_MAn,theta2_deg,q,"
            "seed_per_Wb_s,seed_harmonic,bohm_scale_MeV\n";
    const auto& support = config->ambient.support;
    const double cadenceS = zoom ? 1 : 60;
    const double endS = zoom ? support.startS+3600 : support.endS;
    if (endS>support.endS) throw std::runtime_error("requested hour outside event support");
    bool resolved = true;
    for (double t=support.startS; t<endS; t+=cadenceS)
      resolved = Sample(*provider,t,rows) && resolved;
    resolved = Sample(*provider,endS,rows) && resolved;
    // Do not publish a partial trajectory after a failed physical query.
    std::cout << rows.str();
    if (!std::cout) return 1;
    return resolved ? 0 : 2;
  } catch (const std::exception& problem) {
    std::cerr << "front sizing stopped: " << problem.what() << '\n';
    return 1;
  }
}
