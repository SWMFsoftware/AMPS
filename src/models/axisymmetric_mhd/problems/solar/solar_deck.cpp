// problems/solar/solar_deck.cpp -- see amps_mhd/problems/solar_deck.hpp.
#include "amps_mhd/problems/solar_deck.hpp"

#include <cmath>
#include <cstdint>
#include <utility>

#include "amps_mhd/face_solver.hpp"
#include "amps_mhd/state.hpp"

namespace AMPS::MHD::Solar {
namespace {

constexpr char kOp[] = "Solar::ResolveCapDeck";

// Limits of the numerical method, as in the stage A path of amhd-run: the
// solver needs two cells in each direction and accepts 0..30 halvings.
constexpr std::uint64_t kMinCells = 2;
constexpr std::uint64_t kMaxHalvingsLimit = 30;

// Token of the induction key that belongs to a face solver.
std::string InductionOf(const std::string& solver) { return "uct-" + solver; }

Error Invalid(const std::string& detail) { return MakeError(Code::invalid_input, kOp, detail); }

// The radial faces [m] of the mesh with `base_nr` cells between 2.5 and 50
// solar radii and `appended` cells of the same ratio beyond (header).
Result<std::vector<double>> RadialFaces(int base_nr, int appended) {
  MeridianMeshSpec spec;
  spec.r_min_m = kCapInnerRadius_m;
  spec.r_max_m = kCapOuterRadius_m;
  spec.theta_min_rad = 0.0;
  spec.theta_max_rad = kCapEquator_rad;
  spec.nr = base_nr;
  spec.ntheta = 2;  // the angular division plays no part in the radial faces
  spec.spacing = RadialSpacing::logarithmic;
  const Result<MeridianMesh> base = MeridianMesh::Create(spec);
  if (!base.ok()) return base.error();
  std::vector<double> r = base.value().r_face_m();
  // The appended faces: r_min ratio^((N + k)/N) with the ratio of the base
  // range itself, so that they continue the same geometric sequence.
  const double r_min = r.front(), ratio = r.back() / r.front();
  for (int k = 1; k <= appended; ++k) r.push_back(r_min * std::pow(ratio, static_cast<double>(base_nr + k) / base_nr));
  return r;
}

}  // namespace

Result<ConfigSchema> CapDeckSchema() {
  ConfigSchema c;
  std::vector<Status> st;
  // A value that problem version 1 fixes: optional with the fixed value as
  // its default, and admissible only at that value.
  const auto fixed = [&](const char* key, const char* unit, double value) {
    st.push_back(c.AddReal(key, unit, RealRange::Closed(value, value), value));
  };
  const auto fixed_token = [&](const char* key, const char* token) {
    st.push_back(c.AddEnumeration(key, {token}, std::string(token)));
  };
  // The constants are read from the pack's own defaults, which are what
  // MakeWind builds the profile from; the card's digits are checked against
  // them by the row cap.deck.card.
  const WindParameters w;
  const DriverParameters d;

  fixed_token("schema", "amhd-run-1");
  fixed_token("problem", kCapProblem);
  fixed_token("geometry", "spherical-axisymmetric");
  fixed_token("frame", "controlled-inertial");
  fixed("r_min_m", "_m", kCapInnerRadius_m);
  st.push_back(c.AddReal("r_max_m", "_m", RealRange::Positive()));
  fixed_token("r_spacing", "log");
  fixed("theta_min_rad", "_rad", 0.0);
  fixed("theta_max_rad", "_rad", kCapEquator_rad);
  st.push_back(c.AddCount("nr", "", {kMinCells, static_cast<std::uint64_t>(kMeridianMaxCellsPerDirection)}));
  st.push_back(c.AddCount("ntheta", "", {kMinCells, static_cast<std::uint64_t>(kMeridianMaxCellsPerDirection)}));
  fixed("gamma", "", w.gamma);
  fixed_token("gravity", "point-mass");
  fixed("gm_m3_s2", "_m3_s2", w.gm_m3_s2);
  fixed_token("heating", "steady-wind-1");
  fixed("rho0_kg_m3", "_kg_m3", w.rho0_kg_m3);
  fixed("u0_m_s", "_m_s", w.u0_m_s);
  fixed("alfven0_m_s", "_m_s", w.alfven0_m_s);
  fixed_token("inner", "driven-superfast");
  fixed_token("outer", "outgoing-superfast");
  fixed_token("lower_angle", "axis");
  fixed_token("upper_angle", "equator-reflect");
  st.push_back(c.AddEnumeration("drive", {DriveName(Drive::none), DriveName(Drive::uniform), DriveName(Drive::localized)}));
  fixed("pulse_duration_s", "_s", d.duration_s);
  fixed("pulse_delta_u_m_s", "_m_s", d.delta_u_m_s);
  fixed("pulse_gain", "", d.gain);
  fixed("core_angle_rad", "_rad", d.core_angle_rad);
  fixed("edge_angle_rad", "_rad", d.edge_angle_rad);
  st.push_back(c.AddEnumeration("transport", {MeridianTransportName(MeridianTransport::full),
                                              MeridianTransportName(MeridianTransport::columns)}));
  // Every solver registered when the schema is built is a valid token, and
  // each has its induction token; nothing here names a particular solver.
  const std::vector<std::string> solvers = FaceSolverRegistry::Global().Names();
  std::vector<std::string> inductions;
  for (const std::string& name : solvers) inductions.push_back(InductionOf(name));
  st.push_back(c.AddEnumeration("solver", solvers));
  st.push_back(c.AddEnumeration("reconstruction", {"constant", "mc"}));
  st.push_back(c.AddEnumeration("induction", inductions));
  fixed_token("integrator", "ssprk2");
  st.push_back(c.AddEnumeration("balance", {"steady-wind-1", "none"}));
  st.push_back(c.AddReal("cfl", "", RealRange::Make(0.0, false, 1.0, true)));
  st.push_back(c.AddCount("max_halvings", "", {0, kMaxHalvingsLimit}));
  fixed("start_s", "_s", 0.0);
  st.push_back(c.AddReal("stop_s", "_s", RealRange::Positive()));
  st.push_back(c.AddReal("output_stride_s", "_s", RealRange::Positive()));
  st.push_back(c.AddReal("checkpoint_stride_s", "_s", RealRange::Positive()));
  // The shock-front switch (header): two keys beside the 40 of the card, both
  // optional, so that the card as printed parses and runs without the switch.
  // The threshold carries the schema value "not stated"; ResolveCapDeck asks
  // the parsed deck whether a line stated it.
  st.push_back(c.AddEnumeration("shock_switch",
                                {MeridianShockSwitchName(MeridianShockSwitch::none),
                                 MeridianShockSwitchName(MeridianShockSwitch::pressure_jump_1)},
                                std::string(MeridianShockSwitchName(MeridianShockSwitch::none))));
  st.push_back(c.AddReal("shock_switch_threshold", "", RealRange::NonNegative(), kCapShockThresholdNotStated));
  for (const Status& s : st)
    if (!s.ok()) return s.error();
  return c;
}

Result<double> CapOuterRadius(int base_nr, int appended) {
  if (base_nr < 2 || appended < 0)
    return MakeError(Code::invalid_input, "Solar::CapOuterRadius", "needs base_nr >= 2 and appended >= 0");
  const Result<std::vector<double>> r = RadialFaces(base_nr, appended);
  if (!r.ok()) return r.error();
  return r.value().back();
}

Result<CapDeck> ResolveCapDeck(const ParsedConfig& deck) {
  // Typed reads.  A key that is missing from the parsed deck means the deck
  // was not parsed with CapDeckSchema(); that is reported, never defaulted.
  Status missing = Status::Ok();
  const auto real = [&](const char* key) {
    const Result<double> v = deck.GetReal(key);
    if (!v.ok()) {
      if (missing.ok()) missing = v.error();
      return 0.0;
    }
    return v.value();
  };
  const auto count = [&](const char* key) {
    const Result<std::uint64_t> v = deck.GetCount(key);
    if (!v.ok()) {
      if (missing.ok()) missing = v.error();
      return std::uint64_t{0};
    }
    return v.value();
  };
  const auto token = [&](const char* key) {
    const Result<std::string> v = deck.GetEnumeration(key);
    if (!v.ok()) {
      if (missing.ok()) missing = v.error();
      return std::string();
    }
    return v.value();
  };

  CapDeck run;
  const std::uint64_t nr = count("nr"), ntheta = count("ntheta");
  const double r_min = real("r_min_m"), r_max = real("r_max_m");
  const double theta_min = real("theta_min_rad"), theta_max = real("theta_max_rad");
  const std::string solver = token("solver"), induction = token("induction");
  const std::string reconstruction = token("reconstruction"), balance = token("balance");
  const std::string transport = token("transport"), drive = token("drive");
  const std::string shock_switch = token("shock_switch");
  const double shock_threshold = real("shock_switch_threshold");
  WindParameters w;
  w.r0_m = r_min;
  w.gm_m3_s2 = real("gm_m3_s2");
  w.rho0_kg_m3 = real("rho0_kg_m3");
  w.u0_m_s = real("u0_m_s");
  w.alfven0_m_s = real("alfven0_m_s");
  w.gamma = real("gamma");
  w.mu0 = kMu0;
  DriverParameters d;
  d.duration_s = real("pulse_duration_s");
  d.delta_u_m_s = real("pulse_delta_u_m_s");
  d.gain = real("pulse_gain");
  d.core_angle_rad = real("core_angle_rad");
  d.edge_angle_rad = real("edge_angle_rad");
  run.options.cfl = real("cfl");
  run.options.max_halvings = static_cast<int>(count("max_halvings"));
  run.start_s = real("start_s");
  run.stop_s = real("stop_s");
  run.output_stride_s = real("output_stride_s");
  run.checkpoint_stride_s = real("checkpoint_stride_s");
  // The tokens that are fixed are read as well, so that a deck parsed with
  // another schema cannot pass for this one.
  for (const char* key : {"schema", "problem", "geometry", "frame", "r_spacing", "gravity", "heating", "inner", "outer",
                          "lower_angle", "upper_angle", "integrator"})
    token(key);
  if (!missing.ok()) return missing.error();

  // ---- the paired keys -------------------------------------------------------------
  if (induction != InductionOf(solver))
    return Invalid("induction=" + induction + " does not belong to solver=" + solver + "; the pair is solver=" + solver +
                   " with induction=" + InductionOf(solver));

  // ---- the shock-front switch ------------------------------------------------------
  // Whether a line of the deck stated the threshold (line 0: the schema value).
  const Result<std::size_t> threshold_line = deck.SourceLine("shock_switch_threshold");
  if (!threshold_line.ok()) return threshold_line.error();
  const bool threshold_stated = threshold_line.value() != 0;
  const bool switch_on = shock_switch == MeridianShockSwitchName(MeridianShockSwitch::pressure_jump_1);
  if (!switch_on) {
    if (threshold_stated)
      return Invalid("shock_switch_threshold is stated but shock_switch=none; the key belongs to shock_switch=pressure-jump-1");
  } else {
    if (!threshold_stated)
      return Invalid("shock_switch=pressure-jump-1 needs the key shock_switch_threshold, which has no default");
    if (!(std::isfinite(shock_threshold) && shock_threshold > 0.0))
      return Invalid("shock_switch_threshold must be finite and positive");
    if (solver == "hll")
      return Invalid("shock_switch=pressure-jump-1 replaces the face solver by the two-wave solver hll at marked cells; with "
                     "solver=hll there is nothing to switch to");
  }

  // ---- mesh ----------------------------------------------------------------------
  // N cells to 50 solar radii, nr - N appended (header).  r_max > r_min is
  // required before the logarithm is taken.
  if (!(r_max > r_min)) return Invalid("r_max_m must exceed r_min_m");
  const double base_ratio = kCapOuterRadius_m / kCapInnerRadius_m;
  const double cells_to_base = static_cast<double>(nr) * std::log(base_ratio) / std::log(r_max / r_min);
  const double base_nr = std::round(cells_to_base);
  if (!(base_nr >= static_cast<double>(kMinCells) && base_nr <= static_cast<double>(nr) &&
        std::fabs(cells_to_base - base_nr) <= kCapCellCountTolerance * base_nr))
    return Invalid("r_max_m with nr does not describe the range 2.5 to 50 solar radii, alone or extended by whole cells of "
                   "the same ratio: nr ln(20) / ln(r_max_m / r_min_m) must be a whole number of cells not above nr");
  run.nr = static_cast<int>(nr);
  run.ntheta = static_cast<int>(ntheta);
  run.base_nr = static_cast<int>(base_nr);
  Result<std::vector<double>> r_faces = RadialFaces(run.base_nr, run.nr - run.base_nr);
  if (!r_faces.ok()) return r_faces.error();
  run.r_face_m = std::move(r_faces).value();
  {
    // The angular faces of the uniform division, as MeridianMesh::Create
    // makes them, so that the mesh is the one the tests build.
    MeridianMeshSpec spec;
    spec.r_min_m = kCapInnerRadius_m;
    spec.r_max_m = kCapOuterRadius_m;
    spec.theta_min_rad = theta_min;
    spec.theta_max_rad = theta_max;
    spec.nr = 2;  // the radial division plays no part in the angular faces
    spec.ntheta = run.ntheta;
    spec.spacing = RadialSpacing::logarithmic;
    const Result<MeridianMesh> angular = MeridianMesh::Create(spec);
    if (!angular.ok()) return angular.error();
    run.theta_face_rad = angular.value().theta_face_rad();
  }

  // ---- problem ---------------------------------------------------------------------
  d.drive = drive == DriveName(Drive::uniform) ? Drive::uniform : drive == DriveName(Drive::localized) ? Drive::localized : Drive::none;
  run.setup.wind = w;
  run.setup.driver = d;  // no pressure pulse: PulseParameters keeps epsilon = 0
  Status st = Validate(w);
  if (!st.ok()) return st.error();
  st = Validate(d);
  if (!st.ok()) return st.error();

  // ---- method ------------------------------------------------------------------------
  MeridianOptions& o = run.options;
  Result<FaceSolverPtr> face = FindFaceSolver(solver);
  if (!face.ok()) return face.error();
  o.face.solver = face.value();
  o.face.gamma = w.gamma;
  o.face.mu0 = w.mu0;
  o.order = reconstruction == "mc" ? 2 : 1;
  o.inner = MeridianBoundary::inflow;    // inner=driven-superfast
  o.outer = MeridianBoundary::outflow;   // outer=outgoing-superfast
  o.lower = MeridianBoundary::axis;      // lower_angle=axis
  o.upper = MeridianBoundary::reflect;   // upper_angle=equator-reflect
  o.gm_m3_s2 = w.gm_m3_s2;               // gravity=point-mass
  o.heating = true;                      // heating=steady-wind-1
  o.transport = transport == MeridianTransportName(MeridianTransport::columns) ? MeridianTransport::columns : MeridianTransport::full;
  o.quadrature_points = 5;               // DECISIONS.md item 31, reading i
  o.polar_source_at_face_centroid = true;  // DECISIONS.md item 31, reading k
  o.subtract_equilibrium = balance == "steady-wind-1";
  // Section 9.4: the tracer marks the injected parcel; "For zero drive
  // explicitly disable the tracer".
  o.tags = d.drive == Drive::none ? 0 : 1;
  // The shock-front switch (checked above).  Without it both options keep
  // their defaults, `none` and a threshold of zero.
  if (switch_on) {
    o.shock_switch = MeridianShockSwitch::pressure_jump_1;
    o.shock_switch_threshold = shock_threshold;
  }
  return run;
}

Result<MeridianMesh> MakeCapMesh(const CapDeck& deck) { return MeridianMesh::FromFaces(deck.r_face_m, deck.theta_face_rad); }

Result<ProblemPtr> MakeCapProblem(const CapDeck& deck) { return MakeWind(deck.setup); }

int CapSectorCells(const CapDeck& deck) {
  // The angular faces ascend from the polar axis; the midpoint of cell j is
  // the mean of its two faces [rad].
  int cells = 0;
  for (std::size_t j = 0; j + 1 < deck.theta_face_rad.size(); ++j) {
    if (0.5 * (deck.theta_face_rad[j] + deck.theta_face_rad[j + 1]) >= kCapSectorAngle_rad) break;
    ++cells;
  }
  return cells;
}

}  // namespace AMPS::MHD::Solar
