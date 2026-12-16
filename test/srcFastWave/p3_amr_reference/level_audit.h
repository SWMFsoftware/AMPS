#pragma once

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <optional>
#include <string>

// Included only in the private CPU reference build. All records go to one
// file per rank. Opening the stream lazily keeps the clean run and the audit
// run on the same binary and leaves the solver's array layout untouched.
namespace P3LevelAudit {
inline bool enabled() {
  static const char* mode = std::getenv("P3_EXTERNAL_AUDIT");
  return mode && std::string(mode) == "levels";
}

inline std::ofstream& output() {
  static std::ofstream stream(
      "p3-levels-" + std::to_string(amrex::ParallelDescriptor::MyProc()) + ".tsv");
  if (!stream) amrex::Abort("P3 could not write level audit");
  stream << std::setprecision(17);
  return stream;
}

// A field update can also call the charge deposit. Select the instrumented
// interval explicitly so such unrelated deposits never enter the scorer.
inline int cycle = -1, pass = -1, target = -1;
inline bool active() { return enabled() && cycle >= 0; }

inline std::ostream& record(const char* type, int level) {
  return output() << type << ' ' << cycle << ' ' << pass << ' ' << target
                  << ' ' << level;
}

template<class Fab>
void scalar(const char* type, const Fab& field, int level) {
  if (!active()) return;
  for (amrex::MFIter mfi(field); mfi.isValid(); ++mfi) {
    const auto data = field[mfi].const_array();
    for (amrex::BoxIterator cell(mfi.validbox()); cell.ok(); ++cell) {
      const auto& i = cell();
      record(type, level) << ' ' << i[0] << ' ' << i[1] << ' ' << i[2]
                          << ' ' << data(i) << '\n';
    }
  }
}

template<class Fab>
void matrix(const Fab& field, const amrex::iMultiFab& status, int level) {
  if (!active()) return;
  for (amrex::MFIter mfi(field); mfi.isValid(); ++mfi) {
    const auto data = field[mfi].const_array();
    const auto flags = status[mfi].const_array();
    for (amrex::BoxIterator cell(mfi.validbox()); cell.ok(); ++cell) {
      const auto& i = cell();
      auto& row = record("H", level) << ' ' << i[0] << ' ' << i[1] << ' ' << i[2]
                                      << ' ' << flags(i);
      for (int t = 0; t < nCMMComponents; ++t) row << ' ' << data(i)[t];
      row << '\n';
    }
  }
}

template<class PicParticleContainer>
void particles(const PicParticleContainer& particles, const char* phase, int level) {
  if (!active()) return;
  for (const auto& [key, tile] : particles.GetParticles(level)) {
    for (const auto& p : tile.GetArrayOfStructs()) {
      record(phase, level)
          << ' ' << particles.get_speciesID() << ' ' << p.cpu() << ' ' << p.id()
          << ' ' << key.first << ' ' << p.rdata(PicParticleContainer::iqp_)
          << ' ' << p.pos(0) << ' ' << p.pos(1) << ' ' << p.pos(2) << '\n';
    }
  }
}

// Selection happens inside the real move loop, before any restore or
// deletion. The one-worker audit records the active branch and the actual
// trial delta. "u" retains the eight potential samples by physical corner of
// the centre-CIC stencil so the consumer can independently differentiate it.
template<class Particle>
void move(const char* reason, int species, int level, const Particle& p,
          const amrex::RealVect* delta = nullptr, const amrex::Real* potential = nullptr,
          const amrex::IntVect* low = nullptr) {
  if (!active()) return;
  auto& out = record("M", level) << ' ' << species << ' ' << p.cpu() << ' ' << p.id()
                                 << ' ' << reason;
  if (delta) {
    for (int d = 0; d < 3; ++d) out << ' ' << (*delta)[d];
    for (int d = 0; d < 3; ++d) out << ' ' << (*low)[d];
    for (int corner = 0; corner < 8; ++corner) out << ' ' << potential[corner];
  }
  out << '\n';
}
} // namespace P3LevelAudit
