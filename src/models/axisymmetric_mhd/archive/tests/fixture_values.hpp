// tests/fixture_values.hpp -- the deterministic KEYED fixture of the archive
// tests (proposal E3, package P3: "deterministic keyed fixtures").
//
// Header-only; depends on the C++ standard library only.  Both the program
// that writes the fixture (through the writer) and the programs that read it
// back (through the reader) regenerate the expected values from the same
// key, so a round trip is compared bit for bit without any stored reference.
//
// These numbers are SYNTHETIC FORMAT FIXTURES.  They exercise the container;
// they are not a solution of the MHD equations and are never evidence about
// the solver or about any observation.
//
// Generator (documented so that it can be reproduced by an independent tool)
//   SplitMix64(x):   x += 0x9E3779B97F4A7C15;
//                    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9;
//                    x = (x ^ (x >> 27)) * 0x94D049BB133111EB;
//                    return x ^ (x >> 31)
//   Fnv1a64(name):   h = 0xCBF29CE484222325; for each byte b: h ^= b;
//                    h *= 0x100000001B3
//   U(key, name, cut, k) = SplitMix64(SplitMix64(key ^ Fnv1a64(name))
//                                     + 0x9E3779B97F4A7C15 * (cut + 1) + k)
//   Unit(u) = (u >> 11) * 2^-53                      exact, in [0, 1)
//
// Values (cell k = i*Ntheta + j, angular index fastest; only IEEE-754
// binary64 additions, multiplications and one division, without contraction,
// so every conforming platform produces the same bits)
//   r_face[i]      = 1.0e9 + 2.5e8 * i + 1024 * Unit(U(key,"r_face",0,i))
//   theta_face[j]  = j * (pi / Ntheta), with theta_face[Ntheta] = pi exactly
//   mass, etot, rho, p, tag_mass_q :  1 + Unit(U(key,name,cut,k))    (> 0)
//   pr, ptheta, lz, flux_phi, div_v, heat, div_B, v, B :
//                                     Unit(U(key,name,cut,k)) - 0.5
//   psi(i,j)       = (U(key,"psi",cut,i*(Ntheta+1)+j) mod 2001) - 1000,
//                    on the (Nr+1) x (Ntheta+1) corners (small integers)
//   flux_r(i,j)    = psi(i,j+1) - psi(i,j)          (Nr+1) x Ntheta
//   flux_theta(i,j)= -(psi(i+1,j) - psi(i,j))       Nr x (Ntheta+1)
//                    => the four face fluxes of every cell sum to exactly 0
//   region = U mod 6,  valid = U mod 2,  flags = low 32 bits of U
#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace amhd_archive_test {

inline std::uint64_t SplitMix64(std::uint64_t x) {
  x += 0x9e3779b97f4a7c15ull;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
  return x ^ (x >> 31);
}

inline std::uint64_t Fnv1a64(const std::string& name) {
  std::uint64_t h = 0xcbf29ce484222325ull;
  for (unsigned char b : name) {
    h ^= b;
    h *= 0x100000001b3ull;
  }
  return h;
}

inline std::uint64_t KeyedU64(std::uint64_t key, const std::string& name, std::uint64_t cut,
                              std::uint64_t k) {
  return SplitMix64(SplitMix64(key ^ Fnv1a64(name)) + 0x9e3779b97f4a7c15ull * (cut + 1) + k);
}

inline double Unit(std::uint64_t u) { return static_cast<double>(u >> 11) * 0x1.0p-53; }

// The binary64 nearest to pi (same literal as the codec's kPi; repeated here
// so that this header needs no library header).
constexpr double kFixturePi = 3.14159265358979323846264338327950288;

// Description of one fixture series.
struct FixtureSpec {
  std::uint64_t key = 20261218;        // the fixture key
  std::string run_id = "fixture-a";    // run identity written to series.txt
  std::uint64_t nr = 3;
  std::uint64_t ntheta = 2;
  std::vector<std::string> tags = {"ejecta"};
  std::vector<std::string> capabilities = {"fluid", "magnetic", "tracks"};
  // One entry per cut.
  std::vector<double> elapsed_s = {0.0, 10.0, 20.0};
  std::vector<std::uint64_t> capability_masks = {7, 7, 7};
  // Cuts that also carry the optional derived caches (rho, p, v, B, div_v,
  // heat, div_B).
  std::vector<bool> caches = {true, false, true};
  // Scope token of each cut; empty means "full" for every cut.
  std::vector<std::string> scopes;
  // Add tracks/surfaces.tsv and tracks/limits.tsv.
  bool tracks = true;
  // If >= 0: add this amount [Wb] to flux_r(1, 0) of that cut, which breaks
  // the flux balance of the two cells sharing the face (negative control).
  std::int64_t break_flux_cut = -1;
  double break_flux_Wb = 0.0;

  std::uint64_t cuts() const { return elapsed_s.size(); }
};

inline std::vector<double> FixtureRFace(const FixtureSpec& s) {
  std::vector<double> r(s.nr + 1);
  for (std::uint64_t i = 0; i <= s.nr; ++i) {
    r[i] = 1.0e9 + 2.5e8 * static_cast<double>(i) + 1024.0 * Unit(KeyedU64(s.key, "r_face", 0, i));
  }
  return r;
}

inline std::vector<double> FixtureThetaFace(const FixtureSpec& s) {
  std::vector<double> theta(s.ntheta + 1);
  const double step = kFixturePi / static_cast<double>(s.ntheta);
  for (std::uint64_t j = 0; j <= s.ntheta; ++j) theta[j] = static_cast<double>(j) * step;
  theta[s.ntheta] = kFixturePi;
  return theta;
}

// Corner flux function psi of a cut (small integers stored as doubles).
inline std::vector<double> FixturePsi(const FixtureSpec& s, std::uint64_t cut) {
  std::vector<double> psi((s.nr + 1) * (s.ntheta + 1));
  for (std::uint64_t k = 0; k < psi.size(); ++k) {
    psi[k] = static_cast<double>(KeyedU64(s.key, "psi", cut, k) % 2001u) - 1000.0;
  }
  return psi;
}

// Expected content of f64 array `name` of cut `cut`.
inline std::vector<double> FixtureF64(const FixtureSpec& s, std::uint64_t cut, const std::string& name) {
  const std::uint64_t nr = s.nr, nt = s.ntheta;
  if (name == "flux_r") {
    const std::vector<double> psi = FixturePsi(s, cut);
    std::vector<double> f((nr + 1) * nt);
    for (std::uint64_t i = 0; i <= nr; ++i) {
      for (std::uint64_t j = 0; j < nt; ++j) {
        f[i * nt + j] = psi[i * (nt + 1) + j + 1] - psi[i * (nt + 1) + j];
      }
    }
    if (s.break_flux_cut >= 0 && static_cast<std::uint64_t>(s.break_flux_cut) == cut && nr >= 1) {
      f[1 * nt + 0] += s.break_flux_Wb;
    }
    return f;
  }
  if (name == "flux_theta") {
    const std::vector<double> psi = FixturePsi(s, cut);
    std::vector<double> f(nr * (nt + 1));
    for (std::uint64_t i = 0; i < nr; ++i) {
      for (std::uint64_t j = 0; j <= nt; ++j) {
        f[i * (nt + 1) + j] = -(psi[(i + 1) * (nt + 1) + j] - psi[i * (nt + 1) + j]);
      }
    }
    return f;
  }
  const bool vector3 = name == "v" || name == "B";
  const bool positive = name == "mass" || name == "etot" || name == "rho" || name == "p" ||
                        name.compare(0, 9, "tag_mass_") == 0;
  std::vector<double> values(nr * nt * (vector3 ? 3u : 1u));
  for (std::uint64_t k = 0; k < values.size(); ++k) {
    const double unit = Unit(KeyedU64(s.key, name, cut, k));
    values[k] = positive ? 1.0 + unit : unit - 0.5;
  }
  return values;
}

inline std::vector<std::uint8_t> FixtureU8(const FixtureSpec& s, std::uint64_t cut, const std::string& name) {
  std::vector<std::uint8_t> values(s.nr * s.ntheta);
  const std::uint64_t modulus = name == "region" ? 6u : 2u;
  for (std::uint64_t k = 0; k < values.size(); ++k) {
    values[k] = static_cast<std::uint8_t>(KeyedU64(s.key, name, cut, k) % modulus);
  }
  return values;
}

inline std::vector<std::uint32_t> FixtureU32(const FixtureSpec& s, std::uint64_t cut, const std::string& name) {
  std::vector<std::uint32_t> values(s.nr * s.ntheta);
  for (std::uint64_t k = 0; k < values.size(); ++k) {
    values[k] = static_cast<std::uint32_t>(KeyedU64(s.key, name, cut, k) & 0xffffffffull);
  }
  return values;
}

// Names of the f64 arrays of a cut: sources of truth, then caches if present.
inline std::vector<std::string> FixtureF64Names(const FixtureSpec& s, std::uint64_t cut) {
  std::vector<std::string> names = {"mass", "pr", "ptheta", "lz", "etot", "flux_r", "flux_theta", "flux_phi"};
  for (std::uint64_t q = 0; q < s.tags.size(); ++q) names.push_back("tag_mass_" + std::to_string(q));
  if (s.caches[cut]) {
    for (const char* cache : {"rho", "p", "v", "B", "div_v", "heat", "div_B"}) names.push_back(cache);
  }
  return names;
}

// The ledger table of a cut (structure only; column meaning is the solver's).
inline std::string FixtureLedger(const FixtureSpec& s, std::uint64_t cut) {
  std::string out = "integral\tsector\tstart\tfinish\tresidual\n";
  for (const char* integral : {"mass", "energy", "flux_imbalance"}) {
    out += std::string(integral) + "\tall\t" + std::to_string(KeyedU64(s.key, integral, cut, 0) % 1000u) +
           "\t" + std::to_string(KeyedU64(s.key, integral, cut, 1) % 1000u) + "\t0\n";
  }
  return out;
}

// The resolved configuration stored as config.txt (strict key=value text).
inline std::string FixtureConfig(const FixtureSpec& s) {
  return "geometry=spherical-axisymmetric\nnr=" + std::to_string(s.nr) + "\nntheta=" +
         std::to_string(s.ntheta) + "\nproblem=archive-fixture-1\nschema=amhd-run-1\n";
}

inline std::string FixtureTrack(const std::string& name) {
  return "ordinal\ttrack\tvalue\n0\t1\t" + name + "\n";
}

// Scalars of epoch.txt chosen for cut `c` (the writer adds the digests).
inline std::uint64_t FixtureSteps(std::uint64_t c) { return 10 * c; }
inline std::uint64_t FixtureGeneration(std::uint64_t c) { return 100 + 10 * c; }

}  // namespace amhd_archive_test
