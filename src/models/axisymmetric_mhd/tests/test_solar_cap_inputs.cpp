// tests/test_solar_cap_inputs.cpp
//
// Stage B, group `solar`: the cap input rows of DECISIONS.md item 30.
//   cap.deck.card                 the card of Appendix B1 resolves to its
//                                 listed values;
//   cap.deck.obsolete_key_refused a density-only gain key is refused;
//   cap.deck.peak_ratios          density and pressure reach 1 + G at full
//                                 drive, for two velocity increments;
//   cap.driver.profile            face means of the window, the time profile
//                                 and the inflow state against R2;
//   cap.driver.tag_rule           the tag of the inflow;
//   cap.driver.zero_voltage       no voltage and no Poynting flux at the
//                                 inner boundary;
//   cap.boundary.excess_mass, .excess_energy, .parcel_mass
//                                 what the driven boundary delivers, against
//                                 the exact integrals of R2.
//
// Fixtures: DECISIONS.md item 31, reading s (and readings e and f for the
// face rule of the driver and of the tag).
//
// Production code under test: the deck layer amps_mhd/problems/solar_deck.hpp
// (schema and resolution), the pack amps_mhd/problems/solar.hpp (driver,
// inflow state, boundary voltage) and MeridianSolver with the options a
// resolved deck gives.  Every solver run here is built from the card itself
// with the stated keys changed, through the same resolution amhd-run uses.
//
// Oracles: the card as printed in the proposal file (read from that file);
// the independent reference R2 (amps_mhd_reference_solar/cap_driver.hpp:
// long double closed forms and Gauss rules; it shares no code with the
// pack); the rule of section 9.4 for the tag and the voltage.
//
// Units SI; angles in radians; frame: inertial, centred on the point mass;
// times in seconds since the start of the run.  Deterministic, one thread.
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/config.hpp"
#include "amps_mhd/meridian_solver.hpp"
#include "amps_mhd/problems/solar.hpp"
#include "amps_mhd/problems/solar_deck.hpp"
#include "amps_mhd_reference_solar/cap_driver.hpp"
#include "amps_mhd_reference_solar/wind_profiles.hpp"
#include "support/row_writer.hpp"
#include "support/solar_fixtures.hpp"
#include "support/test_support.hpp"

using namespace AMPS::MHD;
using namespace AMPS::MHD::TestSupport;
namespace R2 = AMPS::MHD::Reference::Solar;

namespace {

using Clock = std::chrono::steady_clock;

// Gates of item 30.
const double kPeakGate = 1e-14;      // relative
const double kProfileGate = 1e-12;   // relative
const double kBoundaryGate = 1e-3;   // "within 0.1%"
// Reading s: the tag of a face cut by the edge angle against R2.
const double kCutFaceTagGate = 1e-14;

// The four meshes of definition 1 (cells along r and theta).
struct Size {
  int nr, ntheta;
  const char* name;
};
const Size kSizes[4] = {{256, 64, "256x64"}, {512, 128, "512x128"}, {1024, 256, "1,024x256"}, {769, 193, "769x193"}};

// Reading s: 13 times [s] from before the pulse (T = 3,600 s) to after it,
// with points next to both ends, where the profile falls to zero.
const double kTimes[13] = {-60.0, 0.0, 1.0, 60.0, 450.0, 900.0, 1350.0, 1800.0, 2700.0, 3540.0, 3599.0, 3600.0, 3660.0};

// ---------------------------------------------------------------------------
// The card
// ---------------------------------------------------------------------------
std::string ReadFile(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  Require(static_cast<bool>(in), "cannot open " + path);
  std::ostringstream text;
  text << in.rdbuf();
  return text.str();
}

// The fenced `ini` block of the proposal that holds problem=solar-cap-1: the
// bytes between the opening fence line and the closing fence.
std::string CardOfProposal(const std::string& proposal) {
  const std::string open = "```ini\n", close = "```";
  std::string found;
  int blocks = 0;
  for (std::size_t at = proposal.find(open); at != std::string::npos; at = proposal.find(open, at + 1)) {
    const std::size_t begin = at + open.size(), end = proposal.find(close, begin);
    Require(end != std::string::npos, "an ini block of the proposal is not closed");
    const std::string block = proposal.substr(begin, end - begin);
    if (block.find(std::string("problem=") + Solar::kCapProblem + "\n") != std::string::npos) {
      found = block;
      ++blocks;
    }
  }
  Require(blocks == 1, "the proposal must hold exactly one ini block with problem=solar-cap-1");
  return found;
}

// The assignments of a deck text, in order.
std::vector<std::pair<std::string, std::string>> Assignments(const std::string& text) {
  std::vector<std::pair<std::string, std::string>> lines;
  std::istringstream in(text);
  for (std::string line; std::getline(in, line);) {
    const std::size_t eq = line.find('=');
    Require(eq != std::string::npos, "a card line without '=': " + line);
    lines.push_back({line.substr(0, eq), line.substr(eq + 1)});
  }
  return lines;
}

// The card with the stated keys replaced (every key must be a card key).
std::string CardWith(const std::string& card, const std::vector<std::pair<std::string, std::string>>& changes) {
  std::vector<std::pair<std::string, std::string>> lines = Assignments(card);
  for (const auto& change : changes) {
    bool done = false;
    for (auto& line : lines)
      if (line.first == change.first) {
        line.second = change.second;
        done = true;
      }
    Require(done, "not a key of the card: " + change.first);
  }
  std::string text;
  for (const auto& line : lines) text += line.first + "=" + line.second + "\n";
  return text;
}

// Parses and resolves a deck text through the production path.
Result<Solar::CapDeck> Resolve(const std::string& text) {
  const Result<ConfigSchema> schema = Solar::CapDeckSchema();
  if (!schema.ok()) return schema.error();
  const Result<ParsedConfig> parsed = ParseConfig(text, schema.value());
  if (!parsed.ok()) return parsed.error();
  return Solar::ResolveCapDeck(parsed.value());
}

bool SameBits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }
bool SameBits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

// A list of exact checks: counts the failures and keeps the first.
struct Checks {
  long made = 0, failed = 0;
  std::string first;
  void operator()(bool ok, const std::string& what) {
    ++made;
    if (!ok) {
      if (failed == 0) first = what;
      ++failed;
    }
  }
};

R2::SolarParameters ReferenceParameters(const Solar::WindParameters& w) {
  R2::SolarParameters p;
  p.solar_radius_m = Solar::kSolarRadius_m;
  p.gm_m3_s2 = w.gm_m3_s2;
  p.gamma = w.gamma;
  p.mu0_H_m = w.mu0;
  p.r0_m = w.r0_m;
  p.rho0_kg_m3 = w.rho0_kg_m3;
  p.u0_m_s = w.u0_m_s;
  p.alfven_speed0_m_s = w.alfven0_m_s;
  return p;
}
R2::CapDriverParameters ReferenceDriver(const Solar::DriverParameters& d) {
  R2::CapDriverParameters r;
  r.delta_u_m_s = d.delta_u_m_s;
  r.compression = d.gain;
  r.duration_s = d.duration_s;
  r.theta_core_rad = d.core_angle_rad;
  r.theta_edge_rad = d.edge_angle_rad;
  return r;
}

// |value - reference| / |reference|; a reference of zero demands exactly zero.
double Relative(double value, long double reference) {
  if (reference == 0.0L) return value == 0.0 ? 0.0 : std::numeric_limits<double>::infinity();
  return static_cast<double>(std::fabs(static_cast<long double>(value) - reference) / std::fabs(reference));
}

// ---------------------------------------------------------------------------
// cap.deck.card
// ---------------------------------------------------------------------------
void CardRow(Rows& rows, const std::string& proposal_path, const std::string& examples_dir) {
  const auto t0 = Clock::now();
  const std::string card = CardOfProposal(ReadFile(proposal_path));
  const std::vector<std::pair<std::string, std::string>> lines = Assignments(card);
  Checks check;

  // The example deck is the card.
  check(ReadFile(examples_dir + "/solar-cap-1.in") == card, "examples/solar-cap-1.in holds the bytes of the card");

  // Every key of the card is a key of the schema and the reverse.
  const ConfigSchema schema = Take(Solar::CapDeckSchema(), "schema");
  // Departure 3 of DECISIONS.md item 35 adds the two keys of the shock-front
  // switch beside the 40 of the card (item 31, reading aa): the schema holds
  // the keys of the card, these two, and nothing else.
  {
    std::size_t beside = 0, of_switch = 0;
    for (const auto& spec : schema.specs()) {
      bool on_card = false;
      for (const auto& line : lines) on_card = on_card || line.first == spec.first;
      if (on_card) continue;
      ++beside;
      if (spec.first == "shock_switch" || spec.first == "shock_switch_threshold") ++of_switch;
    }
    check(schema.specs().size() == lines.size() + 2 && beside == 2 && of_switch == 2,
          "the schema has exactly the keys of the card and the two keys of the shock-front switch");
  }
  const Result<ParsedConfig> parsed = ParseConfig(card, schema);
  check(parsed.ok(), "the card parses" + (parsed.ok() ? std::string() : ": " + parsed.error().Describe()));
  if (parsed.ok()) {
    const ParsedConfig& deck = parsed.value();
    // Each key resolves to the listed text: numbers bit for bit after
    // conversion, tokens as text.
    for (const auto& line : lines) {
      const KeySpec* spec = schema.Find(line.first);
      check(spec != nullptr, "card key " + line.first + " is a schema key");
      if (!spec) continue;
      if (spec->type == ConfigType::real) {
        const Result<double> v = deck.GetReal(line.first);
        check(v.ok() && SameBits(v.value(), std::strtod(line.second.c_str(), nullptr)), line.first + " resolves to " + line.second);
      } else if (spec->type == ConfigType::count) {
        const Result<std::uint64_t> v = deck.GetCount(line.first);
        check(v.ok() && v.value() == std::strtoull(line.second.c_str(), nullptr, 10), line.first + " resolves to " + line.second);
      } else {
        const Result<std::string> v = deck.GetEnumeration(line.first);
        check(v.ok() && v.value() == line.second, line.first + " resolves to " + line.second);
      }
    }
    // The resolved run carries the same values.
    const Result<Solar::CapDeck> resolved = Solar::ResolveCapDeck(deck);
    check(resolved.ok(), "the card resolves" + (resolved.ok() ? std::string() : ": " + resolved.error().Describe()));
    if (resolved.ok()) {
      const Solar::CapDeck& run = resolved.value();
      const auto text = [&](const char* key) {
        for (const auto& line : lines)
          if (line.first == key) return line.second;
        Require(false, std::string("no card key ") + key);
        return std::string();
      };
      const auto number = [&](const char* key) { return std::strtod(text(key).c_str(), nullptr); };
      // Mesh: the faces of definition 1, bit for bit those the tests build.
      const MeridianMesh fixture = SolarMesh(256, 64);
      check(run.nr == 256 && run.ntheta == 64 && run.base_nr == 256, "256 by 64 cells, none appended");
      check(SameBits(run.r_face_m, fixture.r_face_m()), "radial faces are those of definition 1");
      check(SameBits(run.theta_face_rad, fixture.theta_face_rad()), "angular faces are those of definition 1");
      check(SameBits(run.r_face_m.front(), number("r_min_m")) && SameBits(run.r_face_m.back(), number("r_max_m")),
            "the end faces are r_min_m and r_max_m");
      check(SameBits(number("r_min_m"), 2.5 * Solar::kSolarRadius_m) && SameBits(number("r_max_m"), 50.0 * Solar::kSolarRadius_m),
            "r_min_m and r_max_m are 2.5 and 50 solar radii");
      check(run.theta_face_rad.front() == 0.0 && SameBits(run.theta_face_rad.back(), 0.5 * kPi), "from the axis to the equator");
      const Result<MeridianMesh> mesh = Solar::MakeCapMesh(run);
      check(mesh.ok() && mesh.value().spherical() && mesh.value().nr() == 256 && mesh.value().ntheta() == 64, "the mesh builds");
      // Wind: the card's digits, which are the pack's defaults.
      const Solar::WindParameters w = run.setup.wind, pack;
      check(SameBits(w.r0_m, number("r_min_m")) && SameBits(w.r0_m, pack.r0_m), "base radius");
      check(SameBits(w.gm_m3_s2, number("gm_m3_s2")) && SameBits(w.gm_m3_s2, pack.gm_m3_s2), "GM");
      check(SameBits(w.gamma, number("gamma")) && SameBits(w.gamma, pack.gamma), "gamma");
      check(SameBits(w.rho0_kg_m3, number("rho0_kg_m3")) && SameBits(w.rho0_kg_m3, pack.rho0_kg_m3), "base density");
      check(SameBits(w.u0_m_s, number("u0_m_s")) && SameBits(w.u0_m_s, pack.u0_m_s), "wind speed");
      check(SameBits(w.alfven0_m_s, number("alfven0_m_s")) && SameBits(w.alfven0_m_s, pack.alfven0_m_s), "base Alfven speed");
      check(SameBits(w.mu0, kMu0), "mu0");
      check(run.setup.pulse.epsilon == 0.0, "no pressure pulse");
      // Driver.
      const Solar::DriverParameters d = run.setup.driver;
      check(d.drive == Solar::Drive::localized, "drive=localized");
      check(SameBits(d.duration_s, number("pulse_duration_s")), "pulse duration");
      check(SameBits(d.delta_u_m_s, number("pulse_delta_u_m_s")), "velocity increment");
      check(SameBits(d.gain, number("pulse_gain")), "pulse gain");
      check(SameBits(d.core_angle_rad, number("core_angle_rad")) && SameBits(d.edge_angle_rad, number("edge_angle_rad")), "window angles");
      // 25 and 45 degrees to rounding of the conversion (section 9.4).
      check(std::fabs(d.core_angle_rad - 25.0 * kPi / 180.0) <= 4e-16 && std::fabs(d.edge_angle_rad - 45.0 * kPi / 180.0) <= 4e-16,
            "the window angles are 25 and 45 degrees");
      // Method.
      const MeridianOptions& o = run.options;
      check(o.face.solver && o.face.solver->Name() == text("solver"), "face solver");
      check(SameBits(o.face.gamma, number("gamma")) && SameBits(o.face.mu0, kMu0), "gamma and mu0 of the face solver");
      check(o.order == 2, "reconstruction=mc is order 2");
      check(SameBits(o.cfl, number("cfl")) && o.max_halvings == 8, "cfl and max_halvings");
      check(o.inner == MeridianBoundary::inflow && o.outer == MeridianBoundary::outflow && o.lower == MeridianBoundary::axis &&
                o.upper == MeridianBoundary::reflect,
            "boundary kinds");
      check(SameBits(o.gm_m3_s2, number("gm_m3_s2")) && o.heating, "gravity and heating on");
      check(o.transport == MeridianTransport::full, "transport=full");
      check(o.subtract_equilibrium, "balance=steady-wind-1 is the subtracted mode");
      check(o.tags == 1, "one tag with the drive on");
      check(o.quadrature_points == 5 && o.polar_source_at_face_centroid, "quadrature and polar source of readings i and k");
      check(o.fault == MeridianFault::none && !o.freeze_fluid && !o.stage_fault && o.force_two_wave_radial_face == -1 &&
                o.sector_cells == 0,
            "no fixture hook is set");
      // The card states neither key of the shock-front switch: it runs
      // without the switch (item 35: "A deck without the keys is the card as
      // printed").
      check(o.shock_switch == MeridianShockSwitch::none && o.shock_switch_threshold == 0.0 && !o.shock_switch_test_cells,
            "the card resolves to shock_switch=none");
      // Schedule.
      check(run.start_s == 0.0 && SameBits(run.stop_s, number("stop_s")) && SameBits(run.output_stride_s, number("output_stride_s")) &&
                SameBits(run.checkpoint_stride_s, number("checkpoint_stride_s")),
            "schedule");
      const Result<Solar::ProblemPtr> problem = Solar::MakeCapProblem(run);
      check(problem.ok() && !problem.value()->InitialDataContainJump(), "the problem builds and declares smooth initial data");
    }
  }

  // ---- the controls of the B1 table resolve, each changing only its keys -----------
  {
    const auto with = [&](const std::vector<std::pair<std::string, std::string>>& changes) { return Resolve(CardWith(card, changes)); };
    Result<Solar::CapDeck> r = with({{"drive", "none"}});
    check(r.ok() && r.value().setup.driver.drive == Solar::Drive::none && r.value().options.tags == 0, "drive=none disables the tracer");
    r = with({{"drive", "uniform"}});
    check(r.ok() && r.value().setup.driver.drive == Solar::Drive::uniform && r.value().options.tags == 1, "drive=uniform");
    r = with({{"balance", "none"}});
    check(r.ok() && !r.value().options.subtract_equilibrium, "balance=none");
    r = with({{"transport", "columns"}});
    check(r.ok() && r.value().options.transport == MeridianTransport::columns, "transport=columns");
    r = with({{"solver", "hll"}, {"induction", "uct-hll"}});
    check(r.ok() && r.value().options.face.solver->Name() == "hll", "the paired two-wave control");
    r = with({{"reconstruction", "constant"}});
    check(r.ok() && r.value().options.order == 1, "reconstruction=constant is order 1");
    r = with({{"nr", "512"}, {"ntheta", "128"}});
    check(r.ok() && SameBits(r.value().r_face_m, SolarMesh(512, 128).r_face_m()) &&
              SameBits(r.value().theta_face_rad, SolarMesh(512, 128).theta_face_rad()),
          "the 512 by 128 grid");
    r = with({{"cfl", "0.175"}, {"output_stride_s", "30"}});
    check(r.ok() && r.value().options.cfl == 0.175 && r.value().output_stride_s == 30.0, "half the Courant number and the 30 s stride");
    // The extended outer radius: the faces of definition 1, bit for bit those
    // of the unextended mesh, with whole cells of the same ratio appended.
    const MeridianMesh extended = ExtendedSolarMesh(256, 64, 60.0 * Solar::kSolarRadius_m);
    const int appended = extended.nr() - 256;
    const Result<double> outer = Solar::CapOuterRadius(256, appended);
    char digits[40];
    std::snprintf(digits, sizeof digits, "%.17g", outer.ok() ? outer.value() : 0.0);
    r = with({{"nr", std::to_string(256 + appended)}, {"r_max_m", digits}});
    check(outer.ok() && r.ok() && r.value().base_nr == 256 && SameBits(r.value().r_face_m, extended.r_face_m()),
          "the extended outer radius keeps the interior faces and appends whole cells");
    // The same radius stated to ten digits resolves to the same mesh.
    std::snprintf(digits, sizeof digits, "%.10g", outer.ok() ? outer.value() : 0.0);
    r = with({{"nr", std::to_string(256 + appended)}, {"r_max_m", digits}});
    check(r.ok() && SameBits(r.value().r_face_m, extended.r_face_m()), "the extended radius stated to ten digits");
  }

  // ---- what must be refused -----------------------------------------------------------
  {
    const auto refused = [&](const std::vector<std::pair<std::string, std::string>>& changes, const std::string& names) {
      const Result<Solar::CapDeck> r = Resolve(CardWith(card, changes));
      return !r.ok() && r.error().code == Code::invalid_input && r.error().Describe().find(names) != std::string::npos;
    };
    check(refused({{"induction", "uct-hll"}}, "induction"), "an unpaired induction is refused");
    check(refused({{"solver", "hll"}}, "induction"), "an unpaired solver is refused");
    check(refused({{"rho0_kg_m3", "2e-14"}}, "rho0_kg_m3"), "another base density is refused");
    check(refused({{"pulse_gain", "3"}}, "pulse_gain"), "another gain is refused");
    check(refused({{"pulse_delta_u_m_s", "700000"}}, "pulse_delta_u_m_s"), "another velocity increment is refused");
    check(refused({{"theta_max_rad", "3.141592653589793"}}, "theta_max_rad"), "the full shell is refused");
    check(refused({{"upper_angle", "axis"}}, "upper_angle"), "another equator boundary is refused");
    check(refused({{"r_max_m", "40000000000"}}, "r_max_m"), "an outer radius that fits no whole number of cells is refused");
    check(refused({{"r_max_m", "1739250000"}}, "r_max_m"), "an outer radius at the base is refused");
    check(refused({{"problem", "magnetic-ring-1"}}, "problem"), "another problem token is refused by this schema");
    // A missing key: the card without one of its stated keys.
    for (const char* key : {"drive", "balance", "transport", "solver", "induction", "reconstruction", "nr", "ntheta", "r_max_m", "cfl",
                            "max_halvings", "stop_s", "output_stride_s", "checkpoint_stride_s"}) {
      std::string text;
      for (const auto& line : lines)
        if (line.first != key) text += line.first + "=" + line.second + "\n";
      const Result<Solar::CapDeck> r = Resolve(text);
      check(!r.ok() && r.error().code == Code::invalid_input && r.error().Describe().find(std::string("'") + key + "'") != std::string::npos,
            std::string("a card without ") + key + " is refused");
    }
    // A fixed key may be omitted; the resolved deck then lists it.
    std::string text;
    for (const auto& line : lines)
      if (line.first != "gamma" && line.first != "pulse_gain") text += line.first + "=" + line.second + "\n";
    const ConfigSchema schema2 = Take(Solar::CapDeckSchema(), "schema");
    const Result<ParsedConfig> p = ParseConfig(text, schema2);
    check(p.ok() && parsed.ok() && p.value().canonical_text() == parsed.value().canonical_text(),
          "a card without two fixed keys resolves to the same canonical deck");
  }

  rows.Judge("cap.deck.card", check.failed == 0, static_cast<double>(check.failed), 0.0, "==", "failed checks",
             "the card of Appendix B1 as printed in the proposal file",
             "the card read from the proposal, the example deck, every key against its listed text (numbers bit for bit), the resolved "
             "mesh, wind, driver, method and schedule, the controls of the B1 table, and what must be refused (reading s)",
             check.first, Since(t0), {{"checks", static_cast<double>(check.made)}, {"card_keys", static_cast<double>(lines.size())}});
}

// ---------------------------------------------------------------------------
// cap.deck.obsolete_key_refused
// ---------------------------------------------------------------------------
void ObsoleteKeyRow(Rows& rows, const std::string& proposal_path) {
  const auto t0 = Clock::now();
  const std::string card = CardOfProposal(ReadFile(proposal_path));
  const std::vector<std::pair<std::string, std::string>> lines = Assignments(card);
  Checks check;
  check(Resolve(card).ok(), "control: the card itself is accepted");
  std::size_t gain_line = 0;  // 1-based line of pulse_gain
  for (std::size_t n = 0; n < lines.size(); ++n)
    if (lines[n].first == "pulse_gain") gain_line = n + 1;
  check(gain_line != 0, "the card has pulse_gain");
  // Reading s: three spellings of a density-only gain; the proposal names none.
  for (const char* name : {"pulse_density_gain", "pulse_density_ratio", "density_gain"}) {
    for (int beside = 0; beside < 2; ++beside) {
      // beside = 0: in place of pulse_gain; 1: on the line after it.
      std::string text;
      for (std::size_t n = 0; n < lines.size(); ++n) {
        const bool gain = n + 1 == gain_line;
        if (!gain || beside) text += lines[n].first + "=" + lines[n].second + "\n";
        if (gain) text += std::string(name) + "=2\n";
      }
      const std::size_t line_no = beside ? gain_line + 1 : gain_line;
      const Result<Solar::CapDeck> r = Resolve(text);
      const std::string said = r.ok() ? std::string() : r.error().Describe();
      check(!r.ok() && r.error().code == Code::invalid_input && said.find(std::string("'") + name + "'") != std::string::npos &&
                said.find("line " + std::to_string(line_no) + ",") != std::string::npos && said.find("unknown key") != std::string::npos,
            std::string(name) + (beside ? " beside pulse_gain" : " in place of pulse_gain") + " is refused by name and line");
    }
  }
  rows.Judge("cap.deck.obsolete_key_refused", check.failed == 0, static_cast<double>(check.failed), 0.0, "==", "failed checks",
             "Appendix B1: \"Reject the obsolete density-only name\"",
             "three spellings of a density-only gain (the proposal names none; reading s), each in place of pulse_gain and beside it: "
             "refused as an unknown key, with the key and its line named",
             check.first, Since(t0), {{"checks", static_cast<double>(check.made)}});
}

// ---------------------------------------------------------------------------
// The inner faces of a mesh
// ---------------------------------------------------------------------------
MeridianBoundaryFace InnerFace(const MeridianMesh& mesh, int j, double time_s) {
  MeridianBoundaryFace f;
  f.time_s = time_s;
  f.inner = true;
  f.x1 = mesh.r_face_m().front();
  f.x2_lo = mesh.theta_face_rad()[j];
  f.x2_hi = mesh.theta_face_rad()[j + 1];
  f.x2_centroid = mesh.centroid_theta_rad(j);
  f.quiet = false;
  return f;
}

// ---------------------------------------------------------------------------
// cap.deck.peak_ratios
// ---------------------------------------------------------------------------
void PeakRow(Rows& rows) {
  const auto t0 = Clock::now();
  const MeridianMesh mesh = SolarMesh(256, 64);
  Worst worst;
  Extra extra;
  double rho_ratio[2] = {0.0, 0.0}, p_ratio[2] = {0.0, 0.0};
  bool velocity_exact = true, full_drive = true;
  const double increments[2] = {1.4e6, 0.7e6};
  for (int k = 0; k < 2; ++k) {
    Solar::WindSetup setup;
    setup.driver.drive = Solar::Drive::localized;
    setup.driver.delta_u_m_s = increments[k];
    const Solar::ProblemPtr problem = Take(Solar::MakeWind(setup), "wind");
    const Solar::DriverParameters& d = setup.driver;
    // Full drive: a face inside the core at t = T/2, where g = 1 exactly.
    const MeridianBoundaryFace face = InnerFace(mesh, 3, 0.5 * d.duration_s);
    Require(face.x2_hi < d.core_angle_rad, "the face lies inside the core");
    if (Solar::WindowFaceMean(d, face.x2_lo, face.x2_hi) != 1.0 || Solar::TimeProfile(d, face.time_s) != 1.0) full_drive = false;
    MeridianBoundaryFace quiet = face;
    quiet.quiet = true;
    const MeridianState driven = Take(problem->InflowState(face), "driven state");
    const MeridianState undriven = Take(problem->InflowState(quiet), "undriven state");
    rho_ratio[k] = driven.rho / undriven.rho;
    p_ratio[k] = driven.p / undriven.p;
    const R2::CapDriverParameters rd = ReferenceDriver(d);
    const long double peak_rho = R2::CapPeakDensityRatio(rd), peak_p = R2::CapPeakPressureRatio(rd);
    const std::string tag = k == 0 ? "1400_km_s" : "700_km_s";
    worst.Add(std::fabs(rho_ratio[k] - (1.0 + d.gain)) / (1.0 + d.gain), [&] { return "density, increment " + tag; });
    worst.Add(std::fabs(p_ratio[k] - (1.0 + d.gain)) / (1.0 + d.gain), [&] { return "pressure, increment " + tag; });
    worst.Add(Relative(rho_ratio[k], peak_rho), [&] { return "density against R2, increment " + tag; });
    worst.Add(Relative(p_ratio[k], peak_p), [&] { return "pressure against R2, increment " + tag; });
    if (driven.v.x != undriven.v.x + increments[k] || driven.v.y != 0.0 || driven.v.z != 0.0) velocity_exact = false;
    extra.push_back({"density_ratio_" + tag, rho_ratio[k]});
    extra.push_back({"pressure_ratio_" + tag, p_ratio[k]});
    extra.push_back({"radial_speed_m_s_" + tag, driven.v.x});
  }
  const bool independent = SameBits(rho_ratio[0], rho_ratio[1]) && SameBits(p_ratio[0], p_ratio[1]);
  rows.Judge("cap.deck.peak_ratios", worst.value <= kPeakGate && independent && velocity_exact && full_drive, worst.value, kPeakGate, "<=",
             "relative", "1 + G = 3 (Appendix B1), and the peak ratios of R2",
             std::string("inflow state of the pack on a face inside the core at t = T/2 for the velocity increments 1,400 and 700 km/s; "
                         "g = 1 exactly there: ") +
                 (full_drive ? "yes" : "no") + "; both ratios identical for the two increments: " + (independent ? "yes" : "no") +
                 "; radial speed exactly u0 plus the increment, no transverse velocity: " + (velocity_exact ? "yes" : "no"),
             worst.where, Since(t0), extra);
}

// ---------------------------------------------------------------------------
// cap.driver.profile and cap.driver.tag_rule
// ---------------------------------------------------------------------------
void DriverRows(Rows& rows) {
  const auto t0 = Clock::now();
  Solar::WindSetup setup;
  setup.driver.drive = Solar::Drive::localized;
  const Solar::ProblemPtr problem = Take(Solar::MakeWind(setup), "wind");
  const Solar::DriverParameters& d = setup.driver;
  const R2::SolarParameters rp = ReferenceParameters(setup.wind);
  const R2::CapDriverParameters rd = ReferenceDriver(d);

  Worst window, profile, state;
  long zero_mismatch = 0, transverse = 0, states = 0;
  // Tag rule.
  long tag_wrong = 0, cut_faces = 0, tag_states = 0;
  Worst cut;
  std::string tag_where;
  Extra profile_extra, tag_extra;

  // The time profile, once per time.
  long double S_ref[13];
  for (int n = 0; n < 13; ++n) {
    S_ref[n] = R2::CapTimeProfile(rd, static_cast<long double>(kTimes[n]));
    const double S = Solar::TimeProfile(d, kTimes[n]);
    if ((S_ref[n] == 0.0L) != (S == 0.0)) ++zero_mismatch;
    profile.Add(Relative(S, S_ref[n]), [&] { return "time profile at t = " + std::to_string(kTimes[n]) + " s"; });
  }

  for (const Size& size : kSizes) {
    const MeridianMesh mesh = SolarMesh(size.nr, size.ntheta);
    long cut_here = 0;
    Worst window_here, state_here;
    for (int j = 0; j < mesh.ntheta(); ++j) {
      const double lo = mesh.theta_face_rad()[j], hi = mesh.theta_face_rad()[j + 1];
      const auto where = [&] { return std::string(size.name) + ", inner face " + std::to_string(j); };
      // Face mean of the window.
      const long double W_ref = R2::WindowBandMean(rd, 1, lo, hi);
      const double W = Solar::WindowFaceMean(d, lo, hi);
      if ((W_ref == 0.0L) != (W == 0.0)) ++zero_mismatch;
      window_here.Add(Relative(W, W_ref), where);
      // The solid-angle fraction of the face on which the drive is positive
      // (reading f), from R2's measure of the support.
      const long double solid = std::cos(static_cast<long double>(lo)) - std::cos(static_cast<long double>(hi));
      const long double support_ref = R2::WindowSupportBandMeasure(rd, lo, hi) / solid;
      const bool inside = hi <= d.edge_angle_rad, beyond = lo >= d.edge_angle_rad;
      if (!inside && !beyond) {
        ++cut_here;
        ++cut_faces;
      }
      for (int n = 0; n < 13; ++n) {
        const MeridianBoundaryFace face = InnerFace(mesh, j, kTimes[n]);
        const MeridianState s = Take(problem->InflowState(face), "inflow state");
        ++states;
        // The state of section 9.4 at g = (face mean of the window) x S
        // (reading e), from R2 alone.
        const R2::InflowState ref = R2::CapInflowState(rp, rd, W_ref * S_ref[n]);
        const auto at = [&] { return where() + ", t = " + std::to_string(kTimes[n]) + " s"; };
        state_here.Add(Relative(s.rho, ref.rho_kg_m3), [&] { return "density, " + at(); });
        state_here.Add(Relative(s.p, ref.p_Pa), [&] { return "pressure, " + at(); });
        state_here.Add(Relative(s.v.x, ref.v_r_m_s), [&] { return "radial speed, " + at(); });
        state_here.Add(Relative(s.B.x, ref.b_r_T), [&] { return "radial field, " + at(); });
        if (s.v.y != 0.0 || s.v.z != 0.0 || s.B.y != 0.0 || s.B.z != 0.0) ++transverse;

        // ---- the tag ---------------------------------------------------------------
        ++tag_states;
        const bool in_pulse = kTimes[n] > 0.0 && kTimes[n] < d.duration_s;
        const double tag = s.fraction[0];
        bool ok = true;
        if (!in_pulse || beyond) {
          ok = tag == 0.0;
        } else if (inside) {
          ok = tag == 1.0;
        } else {
          const double err = Relative(tag, support_ref);
          cut.Add(err, at);
          ok = err <= kCutFaceTagGate && tag > 0.0 && tag < 1.0;
        }
        // The undriven data requested for the quiet state carry no tag.
        MeridianBoundaryFace quiet = face;
        quiet.quiet = true;
        if (Take(problem->InflowState(quiet), "quiet inflow state").fraction[0] != 0.0) ok = false;
        if (!ok) {
          if (tag_wrong == 0) tag_where = at();
          ++tag_wrong;
        }
      }
    }
    window.Merge(window_here);
    state.Merge(state_here);
    const std::string tag = std::string(size.name) == "1,024x256" ? std::string("1024x256") : std::string(size.name);
    profile_extra.push_back({"window_face_mean_" + tag, window_here.value});
    profile_extra.push_back({"inflow_state_" + tag, state_here.value});
    tag_extra.push_back({"faces_cut_by_the_edge_angle_" + tag, static_cast<double>(cut_here)});
  }
  const double elapsed = Since(t0);
  Worst all = window;
  all.Merge(profile);
  all.Merge(state);
  profile_extra.push_back({"window_face_mean", window.value});
  profile_extra.push_back({"time_profile", profile.value});
  profile_extra.push_back({"inflow_state", state.value});
  profile_extra.push_back({"states_compared", static_cast<double>(states)});
  profile_extra.push_back({"zero_mismatches", static_cast<double>(zero_mismatch)});
  profile_extra.push_back({"states_with_transverse_components", static_cast<double>(transverse)});
  rows.Judge("cap.driver.profile", all.value <= kProfileGate && zero_mismatch == 0 && transverse == 0, all.value, kProfileGate, "<=",
             "relative", "R2: window band mean, time profile and the state of section 9.4, in long double",
             std::string("every inner face of 256x64, 512x128, 1,024x256 and 769x193 at 13 times from -60 s to 3,660 s: face mean of the "
                         "window, time profile, and the inflow state of the pack against R2's state at g = (face mean) x (time profile); "
                         "zero where R2 is zero: ") +
                 (zero_mismatch == 0 ? "yes" : "no") + "; no transverse velocity or field: " + (transverse == 0 ? "yes" : "no"),
             all.where, elapsed, profile_extra);

  tag_extra.push_back({"states_checked", static_cast<double>(tag_states)});
  tag_extra.push_back({"faces_cut_by_the_edge_angle", static_cast<double>(cut_faces)});
  tag_extra.push_back({"cut_face_against_r2", cut.value});
  rows.Judge("cap.driver.tag_rule", tag_wrong == 0 && cut_faces >= 1, static_cast<double>(tag_wrong), 0.0, "==", "states that break the rule",
             "section 9.4: C = 1 on the driven inflow wherever g > 0, zero elsewhere; on a face the solid-angle fraction with g > 0 "
             "(reading f)",
             "the same faces and times: exactly 1 on a face inside the edge angle during the pulse, exactly 0 beyond it and outside the "
             "pulse and for the quiet data; a face cut by the edge angle against R2's support measure to 1e-14",
             tag_where.empty() ? cut.where : tag_where, elapsed, tag_extra);
}

// ---------------------------------------------------------------------------
// A cap run built from the card
// ---------------------------------------------------------------------------
struct CapRun {
  Solar::CapDeck deck;
  MeridianMesh mesh;
  Solar::ProblemPtr problem;
};
CapRun MakeRun(const std::string& card, int nr, int ntheta) {
  Solar::CapDeck deck = Take(Resolve(CardWith(card, {{"nr", std::to_string(nr)}, {"ntheta", std::to_string(ntheta)}})), "deck");
  MeridianMesh mesh = Take(Solar::MakeCapMesh(deck), "mesh");
  Solar::ProblemPtr problem = Take(Solar::MakeCapProblem(deck), "problem");
  return CapRun{std::move(deck), std::move(mesh), std::move(problem)};
}

// ---------------------------------------------------------------------------
// cap.driver.zero_voltage
// ---------------------------------------------------------------------------
void VoltageRow(Rows& rows, const std::string& proposal_path) {
  const auto t0 = Clock::now();
  const std::string card = CardOfProposal(ReadFile(proposal_path));
  Checks check;
  long voltages = 0, poynting = 0;
  // ---- the pack: voltage at the corners, Poynting flux of the inflow state -------
  for (const Size& size : kSizes) {
    const CapRun run = MakeRun(card, size.nr, size.ntheta);
    const double mu0 = run.deck.setup.wind.mu0;
    for (int n = 0; n < 13; ++n) {
      for (int jf = 0; jf <= run.mesh.ntheta(); ++jf) {
        MeridianPoint at;
        at.time_s = kTimes[n];
        at.x1 = run.mesh.r_face_m().front();
        at.x2 = run.mesh.theta_face_rad()[jf];
        ++voltages;
        check(Take(run.problem->BoundaryVoltageV(at), "voltage") == 0.0 && Take(run.problem->QuietBoundaryVoltageV(at), "voltage") == 0.0,
              std::string("boundary voltage, ") + size.name + ", corner " + std::to_string(jf));
      }
      for (int j = 0; j < run.mesh.ntheta(); ++j) {
        const MeridianState s = Take(run.problem->InflowState(InnerFace(run.mesh, j, kTimes[n])), "inflow state");
        // E = -v x B and S_r = (E x B)_r / mu0 with components (r, theta, phi),
        // written out by this test.
        const double e_theta = -(s.v.z * s.B.x - s.v.x * s.B.z), e_phi = -(s.v.x * s.B.y - s.v.y * s.B.x);
        const double s_r = (e_theta * s.B.z - e_phi * s.B.y) / mu0;
        ++poynting;
        check(e_theta == 0.0 && e_phi == 0.0 && s_r == 0.0,
              std::string("tangential electric field and Poynting flux of the inflow state, ") + size.name + ", face " + std::to_string(j));
      }
    }
  }
  // ---- the solver: a driven run to the peak of the pulse ---------------------------
  const CapRun run = MakeRun(card, 256, 64);
  MeridianSolver s = Take(MeridianSolver::Create(run.mesh, run.problem, run.deck.options, 0.0), "create");
  const int nt = run.mesh.ntheta();
  std::vector<double> initial(nt);
  for (int j = 0; j < nt; ++j) initial[j] = s.solution().fluxes.flux_r[run.mesh.radial_face(0, j)];
  long changed = 0, toroidal = 0;
  const double stop_s = 1800.0;
  while (s.solution().time_s < stop_s) {
    Need(s.StepToward(stop_s), "step");
    for (int j = 0; j < nt; ++j)
      if (!SameBits(s.solution().fluxes.flux_r[run.mesh.radial_face(0, j)], initial[j])) ++changed;
    const MeridianBoundaryTotals totals = s.BoundaryTotals();
    if (totals.effective[0][5] != 0.0 || totals.raw[0][5] != 0.0) ++toroidal;
  }
  check(changed == 0, "the magnetic flux of an inner face changed");
  check(toroidal == 0, "toroidal flux crossed the inner boundary");
  // The run was driven: the boundary delivered tagged mass.
  const double tagged = s.BoundaryTotals().effective[0][6];
  check(tagged > 0.0, "control: the drive delivered tagged mass");
  rows.Judge("cap.driver.zero_voltage", check.failed == 0, static_cast<double>(check.failed), 0.0, "==", "failed checks",
             "section 9.4: parallel inflow gives zero boundary tangential electric field and zero Poynting flux",
             "the pack's boundary voltage at every corner of the inner boundary and the Poynting flux of its inflow state (by this "
             "test's own formula) on the four meshes at 13 times; and a localized drive on 256x64 to 1,800 s: the magnetic flux of "
             "every inner face keeps its initial bits at every accepted step and no toroidal flux crosses the inner boundary",
             check.first, Since(t0),
             {{"voltages_checked", static_cast<double>(voltages)},
              {"states_checked", static_cast<double>(poynting)},
              {"accepted_steps", static_cast<double>(s.counters().steps)},
              {"inner_face_flux_changes", static_cast<double>(changed)},
              {"steps_with_toroidal_flux", static_cast<double>(toroidal)},
              {"tagged_mass_delivered_kg", tagged}});
}

// ---------------------------------------------------------------------------
// cap.boundary.*
// ---------------------------------------------------------------------------
// Reading s: the localized drive with subtraction, run past the end of the
// pulse.
const double kBoundaryStop_s = 3660.0;

struct BoundaryMeasure {
  double mass = 0.0, energy = 0.0, parcel = 0.0;  // relative errors against R2
  double excess_mass_kg = 0.0, excess_energy_J = 0.0, parcel_kg = 0.0;
  double ref_excess_mass_kg = 0.0, ref_excess_energy_J = 0.0, ref_parcel_kg = 0.0;
  double undriven_mass_kg = 0.0, undriven_energy_J = 0.0;
  double steps = 0.0, halvings = 0.0, fallbacks = 0.0, elapsed_s = 0.0;
};

BoundaryMeasure RunBoundary(const std::string& card, const Size& size) {
  const auto t0 = Clock::now();
  const CapRun run = MakeRun(card, size.nr, size.ntheta);
  Require(run.deck.options.subtract_equilibrium && run.deck.options.tags == 1 &&
              run.deck.setup.driver.drive == Solar::Drive::localized,
          "the card is the localized drive with subtraction and one tag");
  MeridianSolver s = Take(MeridianSolver::Create(run.mesh, run.problem, run.deck.options, 0.0), "create");
  Need(s.AdvanceTo(kBoundaryStop_s), std::string("advance ") + size.name);
  const MeridianBoundaryTotals totals = s.BoundaryTotals();

  // R2 over the whole inner boundary of the hemisphere, from 0 to the stop.
  const R2::SolarParameters rp = ReferenceParameters(run.deck.setup.wind);
  const R2::CapDriverParameters rd = ReferenceDriver(run.deck.setup.driver);
  const long double lo = run.mesh.theta_face_rad().front(), hi = run.mesh.theta_face_rad().back();
  const long double t = kBoundaryStop_s;
  const long double undriven_mass = R2::UndrivenMass(rp, lo, hi, 0.0L, t);
  const long double undriven_energy = R2::UndrivenEnergy(rp, lo, hi, 0.0L, t).total_J;
  const long double ref_mass = R2::CapExcessMass(rp, rd, lo, hi, 0.0L, t);
  const long double ref_energy = R2::CapExcessEnergy(rp, rd, lo, hi, 0.0L, t).total_J;
  const long double ref_parcel = R2::CapParcelMass(rp, rd, lo, hi, 0.0L, t);

  BoundaryMeasure m;
  // Side 0 is the inner boundary; quantity 0 the mass, 4 the energy with its
  // potential part, 6 the first tag.  `raw` is the flux of the live state.
  const long double excess_mass = static_cast<long double>(totals.raw[0][0]) - undriven_mass;
  const long double excess_energy = static_cast<long double>(totals.raw[0][4]) - undriven_energy;
  m.excess_mass_kg = static_cast<double>(excess_mass);
  m.excess_energy_J = static_cast<double>(excess_energy);
  m.parcel_kg = totals.effective[0][6];
  m.ref_excess_mass_kg = static_cast<double>(ref_mass);
  m.ref_excess_energy_J = static_cast<double>(ref_energy);
  m.ref_parcel_kg = static_cast<double>(ref_parcel);
  m.undriven_mass_kg = static_cast<double>(undriven_mass);
  m.undriven_energy_J = static_cast<double>(undriven_energy);
  m.mass = static_cast<double>(std::fabs(excess_mass - ref_mass) / std::fabs(ref_mass));
  m.energy = static_cast<double>(std::fabs(excess_energy - ref_energy) / std::fabs(ref_energy));
  m.parcel = static_cast<double>(std::fabs(static_cast<long double>(m.parcel_kg) - ref_parcel) / std::fabs(ref_parcel));
  m.steps = static_cast<double>(s.counters().steps);
  m.halvings = static_cast<double>(s.counters().halvings);
  m.fallbacks = static_cast<double>(s.counters().face_fallbacks);
  m.elapsed_s = Since(t0);
  std::cerr << "  [run] localized drive " << size.name << " to " << kBoundaryStop_s << " s: " << m.steps << " steps, " << m.halvings
            << " halvings, " << m.fallbacks << " fallbacks, " << m.elapsed_s << " s; excess mass " << m.mass << ", excess energy "
            << m.energy << ", parcel mass " << m.parcel << " (relative to R2)\n";
  return m;
}

void BoundaryRows(Rows& rows, const std::string& proposal_path, int levels) {
  const auto t0 = Clock::now();
  const std::string card = CardOfProposal(ReadFile(proposal_path));
  Worst mass, energy, parcel;
  Extra em, ee, ep;
  for (int k = 0; k < levels; ++k) {
    const Size& size = kSizes[k];
    const BoundaryMeasure m = RunBoundary(card, size);
    const std::string tag = std::string(size.name) == "1,024x256" ? std::string("1024x256") : std::string(size.name);
    mass.Add(m.mass, [&] { return std::string(size.name); });
    energy.Add(m.energy, [&] { return std::string(size.name); });
    parcel.Add(m.parcel, [&] { return std::string(size.name); });
    for (Extra* e : {&em, &ee, &ep}) {
      e->push_back({"steps_" + tag, m.steps});
      e->push_back({"rejected_attempts_" + tag, m.halvings});
      e->push_back({"face_fallbacks_" + tag, m.fallbacks});
    }
    em.push_back({"relative_error_" + tag, m.mass});
    em.push_back({"excess_mass_kg_" + tag, m.excess_mass_kg});
    em.push_back({"reference_excess_mass_kg_" + tag, m.ref_excess_mass_kg});
    em.push_back({"undriven_mass_kg_" + tag, m.undriven_mass_kg});
    ee.push_back({"relative_error_" + tag, m.energy});
    ee.push_back({"excess_energy_J_" + tag, m.excess_energy_J});
    ee.push_back({"reference_excess_energy_J_" + tag, m.ref_excess_energy_J});
    ee.push_back({"undriven_energy_J_" + tag, m.undriven_energy_J});
    ep.push_back({"relative_error_" + tag, m.parcel});
    ep.push_back({"parcel_mass_kg_" + tag, m.parcel_kg});
    ep.push_back({"reference_parcel_mass_kg_" + tag, m.ref_parcel_kg});
  }
  if (levels < 3) {
    std::cerr << "[development] fewer than three meshes: no row is written\n";
    return;
  }
  const double elapsed = Since(t0);
  const std::string fixture =
      "the card (localized drive, with subtraction) on 256x64, 512x128 and 1,024x256, run to 3,660 s, past the end of the pulse; the "
      "inner-boundary totals of the solver over the whole boundary; ";
  rows.Judge("cap.boundary.excess_mass", mass.value <= kBoundaryGate, mass.value, kBoundaryGate, "<=", "relative",
             "R2: exact time and solid-angle integral of (rho v_r - rho0 u0) r0^2",
             fixture + "the mass that entered minus R2's undriven mass over the same time", mass.where, elapsed, em);
  rows.Judge("cap.boundary.excess_energy", energy.value <= kBoundaryGate, energy.value, kBoundaryGate, "<=", "relative",
             "R2: exact integral of the excess fluid energy flux plus the gravitational term Phi(r0) rho v_r",
             fixture + "the energy that entered, with its potential part, minus R2's undriven energy over the same time", energy.where,
             elapsed, ee);
  rows.Judge("cap.boundary.parcel_mass", parcel.value <= kBoundaryGate, parcel.value, kBoundaryGate, "<=", "relative",
             "R2: exact integral of C rho v_r r0^2 with C = 1 where the drive is positive",
             fixture + "the tagged mass that entered", parcel.where, elapsed, ep);
}

}  // namespace

int main(int argc, char** argv) {
  auto args = Args::Parse(argc, argv, {"group-dir", "group", "test-name", "only", "proposal", "examples", "development-levels"}, {});
  if (!args.ok()) {
    std::cerr << args.error().Describe() << '\n';
    return 2;
  }
  const std::string only = args.value().get("only"), proposal = args.value().get("proposal"), examples = args.value().get("examples");
  if (only.empty() || proposal.empty() || examples.empty()) {
    std::cerr << "--only (deck, driver, voltage or boundary), --proposal FILE and --examples DIR are required\n";
    return 2;
  }
  int levels = 3;
  const std::string dev = args.value().get("development-levels");
  if (!dev.empty()) {
    levels = dev == "1" ? 1 : dev == "2" ? 2 : 0;
    if (levels == 0 || only != "boundary") {
      std::cerr << "--development-levels takes 1 or 2 and belongs to --only boundary\n";
      return 2;
    }
  }
  auto ctx = RunContext::Open(args.value().get("group-dir"), args.value().get("group"), args.value().get("test-name", "cap-inputs-" + only));
  if (!ctx.ok()) {
    std::cerr << ctx.error().Describe() << '\n';
    return 2;
  }
  Rows rows;
  rows.ctx = &ctx.value();
  if (only == "deck") {
    RunFamily(rows, {"cap.deck.card"}, [&] { CardRow(rows, proposal, examples); });
    RunFamily(rows, {"cap.deck.obsolete_key_refused"}, [&] { ObsoleteKeyRow(rows, proposal); });
    RunFamily(rows, {"cap.deck.peak_ratios"}, [&] { PeakRow(rows); });
  } else if (only == "driver") {
    RunFamily(rows, {"cap.driver.profile", "cap.driver.tag_rule"}, [&] { DriverRows(rows); });
  } else if (only == "voltage") {
    RunFamily(rows, {"cap.driver.zero_voltage"}, [&] { VoltageRow(rows, proposal); });
  } else if (only == "boundary") {
    if (levels < 3) {
      // Development: the coarse meshes only; prints the measures, writes no row.
      try {
        BoundaryRows(rows, proposal, levels);
      } catch (const std::exception& e) {
        std::cerr << "[development] " << e.what() << '\n';
      }
      return 3;
    }
    RunFamily(rows, {"cap.boundary.excess_mass", "cap.boundary.excess_energy", "cap.boundary.parcel_mass"},
              [&] { BoundaryRows(rows, proposal, levels); });
  } else {
    std::cerr << "unknown --only " << only << '\n';
    return 2;
  }
  return rows.not_pass ? 1 : 0;
}
