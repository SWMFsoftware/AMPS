// tests/support/test_support.hpp
//
// Thin adapters shared by the verification executables:
//   * strict command-line parsing (unknown or repeated flags are errors);
//   * the oracle adapter: exact states come ONLY from the independent
//     reference library (reference/, namespace AMPS::MHD::Reference), never
//     from the solver under test;
//   * scheme definitions used by every planar test;
//   * small TSV writers for artifacts.
#pragma once

#include <chrono>
#include <map>
#include <string>
#include <vector>

#include "amps_mhd/planar_column.hpp"
#include "amps_mhd/problems/planar.hpp"
#include "amps_mhd/result_row.hpp"
#include "amps_mhd/status.hpp"

namespace AMPS::MHD::TestSupport {

// ---------------------------------------------------------------------------
// Command line: --key value pairs and bare --flags, declared up front.
// ---------------------------------------------------------------------------
class Args {
 public:
  // `with_value` and `flags` list the accepted option names (without --).
  static Result<Args> Parse(int argc, char** argv, const std::vector<std::string>& with_value,
                            const std::vector<std::string>& flags);
  bool has(const std::string& k) const { return values_.count(k) || flags_.count(k); }
  std::string get(const std::string& k, const std::string& fallback = "") const;
  Result<double> real(const std::string& k, double fallback) const;
  Result<int> count(const std::string& k, int fallback) const;
  std::vector<std::string> list(const std::string& k) const;  // comma separated

 private:
  std::map<std::string, std::string> values_;
  std::map<std::string, bool> flags_;
};

// ---------------------------------------------------------------------------
// Schemes.  A scheme name is "<solver><order>[+<correction>]": any face
// solver registered in FaceSolverRegistry::Global() followed by one order
// digit (hll1, hlld2, and any future solver without code changes here), and
// optionally '+' and a stage-flux correction registered in
// FluxCorrectionRegistry::Global() (hlld2+shock-layer).  Order 1 reproduces the
// historical fixture's method exactly in structure (piecewise constant,
// forward Euler, global CFL over cells and exterior ghosts); order 2 is the
// release candidate structure (MC limited primitives, SSP-RK2, cellwise §7
// timestep).
// ---------------------------------------------------------------------------
struct Scheme {
  std::string name;  // <solver><order>[+<correction>], e.g. hll1 | hlld2 | hlld2+shock-layer
  FaceSolverPtr solver = DefaultFaceSolver();
  FluxCorrectionPtr flux_correction;  // null: none
  Reconstruction reconstruction = Reconstruction::mc;
  Integrator integrator = Integrator::ssprk2;
  TimestepRule timestep = TimestepRule::cellwise;
};
Result<Scheme> SchemeByName(const std::string& name);
void Apply(const Scheme& s, PlanarConfig& c);

// Parameter variants of the shock-layer correction (parameter studies only;
// the release rows use the built-in "shock-layer" with frozen defaults).
// `spec` is "<name>:<key>=<value>[,<key>=<value>...]"; the variant is
// registered in FluxCorrectionRegistry::Global() under <name> and is then
// selected by the scheme suffix "+<name>".  Keys (ShockLayerParameters):
//   seed  half  pad  reach  xfull  xzero  rfull  rzero  mingrid
// Unlisted keys keep their default.  Code::invalid_input for a malformed
// spec, an unknown key, an unusable value or a name already registered.
Status RegisterShockLayerVariant(const std::string& spec);

// ---------------------------------------------------------------------------
// Oracle adapter (independent reference library)
// ---------------------------------------------------------------------------
struct ExactJump {
  Primitive left, right;  // SI, lab frame
  double Bx_T = 0.0;
  double speed_m_s = 0.0;
  double compression = 0.0;
  double max_residual = 0.0;  // largest normalized RH residual reported by the oracle
};
// §10 fast shock with the E1 upstream state and normal field bn (units of B*).
Result<ExactJump> FastShockOracle(const Planar::Units& u, double bn_units, double gamma);
// §10 contact PMHD03.
ExactJump ContactOracle(const Planar::Units& u);

struct SuddenPistonExact {
  double mach = 0.0, shock_speed_m_s = 0.0, rho2 = 0.0, p2 = 0.0;
};
Result<SuddenPistonExact> SuddenPistonOracle(double gamma, double rho1, double p1, double U);

// §9.3 item 3 front locator (independent reference implementation): the
// leading half-density jump between the ambient density and the
// extrapolated immediate post-shock density.  Cells ordered by increasing x.
struct FrontLocation {
  double position_m = 0.0;
  double rho_post = 0.0;
  int transition_faces = 0;
};
Result<FrontLocation> LocateFront(const std::vector<double>& x_m, const std::vector<double>& rho,
                                  double rho_ambient);

// ---------------------------------------------------------------------------
// Artifacts
// ---------------------------------------------------------------------------
// Write a tab-separated table (header + rows) with %.17g numbers.
Status WriteTable(const std::string& path, const std::vector<std::string>& header,
                  const std::vector<std::vector<double>>& rows);

double Seconds(std::chrono::steady_clock::time_point since);

// Print a row to stdout in a compact human-readable form and write it.
Status Emit(RunContext& ctx, const ResultRow& row);

std::string Fmt(double x);  // %.6g

}  // namespace AMPS::MHD::TestSupport
