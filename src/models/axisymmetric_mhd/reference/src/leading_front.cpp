// leading_front.cpp -- the Section 9.3 item 3 front locator:
// "the leading half-density jump between the ambient and the extrapolated
// immediate post-shock state".  See planar_jump.hpp for the full contract.
//
// Geometry and sign conventions
//   * Cells are indexed by increasing x (lab coordinates, metres).  The front
//     propagates towards +x; the ambient (upstream) gas is at large x, the
//     compressed (downstream) gas at small x.
//   * Face i (1 <= i <= n-1) lies between cells i-1 and i.  Its density
//     gradient g_i = (rho_{i-1} - rho_i)/(x_i - x_{i-1}) [kg m^-4] is POSITIVE
//     when density rises towards the downstream side, i.e. across a
//     compression moving towards +x.  Using a gradient rather than a raw
//     difference makes "steepest" meaningful on non-uniform cells (the
//     Lagrangian reference has cells ~r times narrower behind the shock).
//   * The density profile between cell centres is the piecewise-linear
//     interpolant; the returned position is where it crosses
//     rho_half = rho_amb + (rho_post - rho_amb)/2.
//
// Failure behaviour: every refusal throws ReferenceError with the indices and
// densities involved.  Nothing is smoothed, clipped or guessed.

#include <cmath>
#include <limits>
#include <sstream>
#include <string>

#include "amps_mhd_reference/planar_jump.hpp"

namespace AMPS::MHD::Reference {
namespace {

using LD = long double;
constexpr const char* kWhere = "LocateLeadingFront";

std::string Fmt(double v) {
  std::ostringstream os;
  os.precision(17);
  os << v;
  return os.str();
}

[[noreturn]] void Fail(ErrorKind kind, const std::string& message) {
  throw ReferenceError(kind, kWhere, message);
}

void ValidateOptions(const FrontLocatorOptions& o) {
  auto bad = [](const std::string& m) { Fail(ErrorKind::kInvalidInput, m); };
  if (!std::isfinite(o.detection_excess_fraction) ||
      !(o.detection_excess_fraction > 0.0))
    bad("detection_excess_fraction must be finite and > 0");
  if (!std::isfinite(o.plateau_fraction) || !(o.plateau_fraction > 0.0) ||
      !(o.plateau_fraction < 1.0))
    bad("plateau_fraction must lie in (0, 1)");
  if (!std::isfinite(o.ambiguity_fraction) ||
      !(o.ambiguity_fraction > o.plateau_fraction) ||
      !(o.ambiguity_fraction <= 1.0))
    bad("ambiguity_fraction must lie in (plateau_fraction, 1]");
  if (o.post_shock_window_cells < 2)
    bad("post_shock_window_cells must be >= 2 for a linear fit");
  if (!std::isfinite(o.window_linearity_fraction) ||
      !(o.window_linearity_fraction > 0.0))
    bad("window_linearity_fraction must be finite and > 0");
  if (o.min_upstream_cells < 1) bad("min_upstream_cells must be >= 1");
}

}  // namespace

LeadingFront LocateLeadingFront(const std::vector<double>& x,
                                const std::vector<double>& rho,
                                double rho_amb,
                                const FrontLocatorOptions& opt) {
  // ---- Input validation ----------------------------------------------------
  ValidateOptions(opt);
  const std::size_t n = x.size();
  if (rho.size() != n)
    Fail(ErrorKind::kInvalidInput, "x has " + std::to_string(n) +
                                       " entries but rho has " +
                                       std::to_string(rho.size()));
  if (n < 3) Fail(ErrorKind::kInvalidInput, "need at least 3 cells");
  if (!std::isfinite(rho_amb) || !(rho_amb > 0.0))
    Fail(ErrorKind::kInvalidInput, "rho_ambient must be finite and > 0");
  for (std::size_t i = 0; i < n; ++i) {
    if (!std::isfinite(x[i]))
      Fail(ErrorKind::kInvalidInput, "x[" + std::to_string(i) + "] not finite");
    if (!std::isfinite(rho[i]) || !(rho[i] > 0.0))
      Fail(ErrorKind::kInvalidInput, "rho[" + std::to_string(i) + "]=" +
                                         Fmt(rho[i]) + " not finite/positive");
    if (i > 0 && !(x[i] > x[i - 1]))
      Fail(ErrorKind::kInvalidInput,
           "cell centres must be strictly increasing; x[" +
               std::to_string(i - 1) + "]=" + Fmt(x[i - 1]) + " >= x[" +
               std::to_string(i) + "]=" + Fmt(x[i]));
  }

  const double threshold = opt.detection_excess_fraction * rho_amb;

  // ---- 1. Detection: first compressed cell scanning from the large-x end --
  std::size_t k = n;  // n == "none"
  for (std::size_t j = n; j-- > 0;) {
    if (rho[j] - rho_amb > threshold) {
      k = j;
      break;
    }
  }
  if (k == n)
    Fail(ErrorKind::kNoFront,
         "no cell exceeds the ambient density " + Fmt(rho_amb) + " by more than " +
             Fmt(opt.detection_excess_fraction) + " of it");
  if (n - 1 - k < opt.min_upstream_cells)
    Fail(ErrorKind::kInsufficientSupport,
         "first compressed cell " + std::to_string(k) + " has only " +
             std::to_string(n - 1 - k) +
             " cells ahead of it; ambient support ahead of the front is "
             "required (min_upstream_cells=" +
             std::to_string(opt.min_upstream_cells) + ")");

  auto gradient = [&](std::size_t face) -> double {
    return (rho[face - 1] - rho[face]) / (x[face] - x[face - 1]);
  };

  // ---- 2. Transition: steepest face and end of the leading rise ------------
  // Face k+1 separates the first compressed cell k from the uncompressed cell
  // k+1, so its gradient is strictly positive and seeds g_max.
  const std::size_t f0 = k + 1;
  double g_max = gradient(f0);
  std::size_t f_max = f0;
  std::size_t f_end = 0;  // 0 == "not found" (face 0 does not exist)
  for (std::size_t f = f0 - 1; f >= 1; --f) {
    const double g = gradient(f);
    if (g > g_max) {
      g_max = g;
      f_max = f;
    } else if (g <= opt.plateau_fraction * g_max) {
      f_end = f;
      break;
    }
  }
  if (f_end == 0)
    Fail(ErrorKind::kInsufficientSupport,
         "the leading rise starting at cell " + std::to_string(k) +
             " never flattens (no face with gradient <= " +
             Fmt(opt.plateau_fraction) +
             " of the steepest) before the small-x end of the profile");

  // ---- 3. Ambiguity: the steep faces must form one contiguous block --------
  {
    const double steep = opt.ambiguity_fraction * g_max;
    int blocks = 0;
    bool in_block = false;
    for (std::size_t f = f0; f > f_end; --f) {
      const bool is_steep = gradient(f) >= steep;
      if (is_steep && !in_block) ++blocks;
      in_block = is_steep;
    }
    if (blocks != 1)
      Fail(ErrorKind::kAmbiguousFront,
           std::to_string(blocks) +
               " separated blocks of faces steeper than " +
               Fmt(opt.ambiguity_fraction) +
               " of the steepest gradient inside the leading transition "
               "(cells " +
               std::to_string(f_end) + ".." + std::to_string(f0) +
               "): split or double front");
  }

  // ---- 4. Post-shock linear extrapolation ----------------------------------
  // Cell f_end is the first cell behind the transition (its downstream face
  // f_end is flat).  Skip the gap, then fit the window.
  const std::size_t gap = opt.post_shock_gap_cells;
  const std::size_t w = opt.post_shock_window_cells;
  if (f_end < gap + w - 1)
    Fail(ErrorKind::kInsufficientSupport,
         "only " + std::to_string(f_end + 1) +
             " cells behind the transition (end cell " + std::to_string(f_end) +
             "); gap " + std::to_string(gap) + " + window " + std::to_string(w) +
             " cells are required");
  const std::size_t win_first = f_end - gap;          // largest x in window
  const std::size_t win_last = f_end - gap - (w - 1);  // smallest x in window

  // Least squares rho = a + b (x - x_mean), centred for conditioning.
  LD x_mean = 0.0L, r_mean = 0.0L;
  for (std::size_t i = win_last; i <= win_first; ++i) {
    x_mean += x[i];
    r_mean += rho[i];
  }
  x_mean /= static_cast<LD>(w);
  r_mean /= static_cast<LD>(w);
  LD sxx = 0.0L, sxr = 0.0L;
  for (std::size_t i = win_last; i <= win_first; ++i) {
    const LD dx = static_cast<LD>(x[i]) - x_mean;
    sxx += dx * dx;
    sxr += dx * (static_cast<LD>(rho[i]) - r_mean);
  }
  // sxx > 0 because x is strictly increasing and w >= 2.
  const LD slope = sxr / sxx;
  const LD x_jump =
      0.5L * (static_cast<LD>(x[f_max - 1]) + static_cast<LD>(x[f_max]));
  const LD rho_post = r_mean + slope * (x_jump - x_mean);
  const LD jump = rho_post - static_cast<LD>(rho_amb);
  if (!(jump > 2.0L * static_cast<LD>(threshold)))
    Fail(ErrorKind::kAmbiguousFront,
         "extrapolated post-shock density " + Fmt(static_cast<double>(rho_post)) +
             " exceeds ambient by less than twice the detection threshold: the "
             "leading compression is a weak precursor, not a resolved front");

  LD max_dev = 0.0L;
  for (std::size_t i = win_last; i <= win_first; ++i) {
    const LD fit = r_mean + slope * (static_cast<LD>(x[i]) - x_mean);
    const LD dev = std::fabs(static_cast<LD>(rho[i]) - fit);
    if (dev > max_dev) max_dev = dev;
  }
  const LD dev_fraction = max_dev / jump;
  if (dev_fraction > static_cast<LD>(opt.window_linearity_fraction))
    Fail(ErrorKind::kAmbiguousFront,
         "post-shock window (cells " + std::to_string(win_last) + ".." +
             std::to_string(win_first) + ") deviates from its linear fit by " +
             Fmt(static_cast<double>(dev_fraction)) +
             " of the jump (limit " + Fmt(opt.window_linearity_fraction) +
             "): another structure lies in the window");

  const LD rho_half = static_cast<LD>(rho_amb) + 0.5L * jump;
  for (std::size_t i = win_last; i <= win_first; ++i) {
    if (!(static_cast<LD>(rho[i]) > rho_half))
      Fail(ErrorKind::kAmbiguousFront,
           "post-shock window cell " + std::to_string(i) + " (rho=" +
               Fmt(rho[i]) + ") is not above the half-density level " +
               Fmt(static_cast<double>(rho_half)));
  }

  // ---- 5. Half-density crossing on the piecewise-linear profile ------------
  std::size_t down = 0, up = 0, cross_cell = 0;
  LD position = 0.0L;
  for (std::size_t i = win_first + 1; i < n; ++i) {
    const LD a = static_cast<LD>(rho[i - 1]) - rho_half;
    const LD b = static_cast<LD>(rho[i]) - rho_half;
    if (a >= 0.0L && b < 0.0L) {
      ++down;
      cross_cell = i - 1;
      position = static_cast<LD>(x[i - 1]) +
                 a / (a - b) * (static_cast<LD>(x[i]) - static_cast<LD>(x[i - 1]));
    } else if (a < 0.0L && b >= 0.0L) {
      ++up;
    }
  }
  if (down != 1 || up != 0)
    Fail(ErrorKind::kAmbiguousFront,
         "half-density level " + Fmt(static_cast<double>(rho_half)) +
             " is crossed downward " + std::to_string(down) +
             " time(s) and upward " + std::to_string(up) +
             " time(s) between the post-shock window and the upstream end");

  LeadingFront out;
  out.position_m = static_cast<double>(position);
  out.rho_post_kg_m3 = static_cast<double>(rho_post);
  out.rho_half_kg_m3 = static_cast<double>(rho_half);
  out.jump_position_m = static_cast<double>(x_jump);
  out.steepest_gradient = g_max;
  out.detection_cell = k;
  out.steepest_face_upstream_cell = f_max;
  out.transition_end_cell = f_end;
  out.window_first_cell = win_first;
  out.window_last_cell = win_last;
  out.crossing_downstream_cell = cross_cell;
  out.window_slope_kg_m4 = static_cast<double>(slope);
  out.window_max_deviation_fraction = static_cast<double>(dev_fraction);
  out.transition_faces = f0 - f_end;
  return out;
}

}  // namespace AMPS::MHD::Reference
