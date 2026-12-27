// analysis/cap_metrics.cpp -- see amps_mhd/analysis/cap_metrics.hpp.
#include "amps_mhd/analysis/cap_metrics.hpp"

#include <cmath>
#include <string>

namespace AMPS::MHD::Analysis {

namespace {

constexpr double kPi = 3.14159265358979323846;
const double kNaN = std::numeric_limits<double>::quiet_NaN();

Error Invalid(const char* operation, const std::string& what) { return MakeError(Code::invalid_input, operation, what); }

// Empty when the grid describes a mesh, else what is wrong with it.
std::string GridDefect(const CapGrid& grid) {
  if (grid.r_face_m.size() < 2 || grid.theta_face_rad.size() < 2) return "the grid needs at least two faces in each direction";
  if (!(grid.r_face_m.front() > 0.0)) return "the first radial face is not positive";
  for (std::size_t i = 0; i + 1 < grid.r_face_m.size(); ++i)
    if (!(grid.r_face_m[i + 1] > grid.r_face_m[i]) || !std::isfinite(grid.r_face_m[i + 1])) return "the radial faces do not ascend";
  if (!std::isfinite(grid.theta_face_rad.front())) return "the first polar face is not finite";
  if (grid.theta_face_rad.front() < 0.0 || grid.theta_face_rad.back() > kPi) return "the polar faces leave the interval from 0 to pi";
  for (std::size_t j = 0; j + 1 < grid.theta_face_rad.size(); ++j)
    if (!(grid.theta_face_rad[j + 1] > grid.theta_face_rad[j]) || !std::isfinite(grid.theta_face_rad[j + 1]))
      return "the polar faces do not ascend";
  return std::string();
}

// Empty when the cut has one front and one material boundary per column and
// every valid surface has a finite radius.
std::string CutDefect(const CapGrid& grid, const CapCut& cut) {
  const std::size_t nt = grid.ntheta();
  if (cut.front.size() != nt || cut.contact.size() != nt) return "the cut does not hold one front and one material boundary per column";
  for (std::size_t j = 0; j < nt; ++j) {
    for (const CapSurface* s : {&cut.front[j], &cut.contact[j]}) {
      if (s->valid && !(std::isfinite(s->radius_m) && s->radius_m > 0.0))
        return "a valid surface of column " + std::to_string(j) + " has no positive finite radius";
      if (s->valid && s->limits &&
          !(std::isfinite(s->extraction_width_m) && std::isfinite(s->location_error_m) && s->extraction_width_m >= 0.0 &&
            s->location_error_m >= 0.0))
        return "a surface of column " + std::to_string(j) + " has limits but no extraction width or location error that is finite and not negative";
    }
  }
  for (const std::vector<double>* a : cut.arrays)
    if (a && a->size() != grid.nr() * nt) return "a cell array of the cut has the wrong length";
  return std::string();
}

// Column sum without checks (the callers have made them).
double ColumnSum(const CapGrid& grid, const std::vector<double>& values, std::size_t j, double r_inner, double r_outer) {
  const std::size_t nt = grid.ntheta();
  double sum = 0.0;
  for (std::size_t i = 0; i < grid.nr(); ++i) {
    const double f = CapShellFraction(grid.r_face_m[i], grid.r_face_m[i + 1], r_inner, r_outer);
    if (f > 0.0) sum += values[i * nt + j] * f;
  }
  return sum;
}

// The inventories of one column [unit of the arrays]: whole sheath and the
// three layer variants.  A null array gives NaN.
struct ColumnInventories {
  std::array<double, kCapInventories> whole{{kNaN, kNaN, kNaN}};
  std::array<std::array<double, kCapInventories>, 3> layer{};
};
ColumnInventories ColumnSheath(const CapGrid& grid, const CapCut& cut, std::size_t j) {
  ColumnInventories out;
  const double r_c = cut.contact[j].radius_m, r_s = cut.front[j].radius_m;
  for (int q = 0; q < kCapInventories; ++q) {
    const std::vector<double>* values = cut.arrays[static_cast<std::size_t>(q)];
    out.whole[static_cast<std::size_t>(q)] = values ? ColumnSum(grid, *values, j, r_c, r_s) : kNaN;
    for (std::size_t f = 0; f < kCapLayerFractions.size(); ++f)
      out.layer[f][static_cast<std::size_t>(q)] =
          values ? ColumnSum(grid, *values, j, r_c + kCapLayerFractions[f] * (r_s - r_c), r_s) : kNaN;
  }
  return out;
}

bool Finite(std::initializer_list<double> values) {
  for (const double v : values)
    if (!std::isfinite(v)) return false;
  return true;
}

}  // namespace

double CapCentreAngle(const CapGrid& grid, std::size_t j) { return 0.5 * (grid.theta_face_rad[j] + grid.theta_face_rad[j + 1]); }

double CapColumnSolidAngle(const CapGrid& grid, std::size_t j) {
  return 2.0 * kPi * (std::cos(grid.theta_face_rad[j]) - std::cos(grid.theta_face_rad[j + 1]));
}

double CapShellFraction(double a_m, double b_m, double r_inner_m, double r_outer_m) {
  const double low = a_m > r_inner_m ? a_m : r_inner_m;
  const double high = b_m < r_outer_m ? b_m : r_outer_m;
  if (!(high > low)) return 0.0;
  return (high * high * high - low * low * low) / (b_m * b_m * b_m - a_m * a_m * a_m);
}

Result<AngleStencil> FixedAngleStencil(const CapGrid& grid, double angle_rad) {
  const std::string defect = GridDefect(grid);
  if (!defect.empty()) return Invalid("FixedAngleStencil", defect);
  if (!std::isfinite(angle_rad)) return Invalid("FixedAngleStencil", "the angle is not finite");
  const std::size_t nt = grid.ntheta();
  AngleStencil s;
  s.angle_rad = angle_rad;
  if (angle_rad <= CapCentreAngle(grid, 0)) return s;  // the first centre alone
  if (angle_rad >= CapCentreAngle(grid, nt - 1)) {
    s.j_low = s.j_high = nt - 1;
    return s;
  }
  std::size_t j = 0;
  while (j + 2 < nt && CapCentreAngle(grid, j + 1) <= angle_rad) ++j;
  const double c0 = CapCentreAngle(grid, j), c1 = CapCentreAngle(grid, j + 1);
  // On a centre (to the tolerance of the header) that column stands alone.
  const auto alone = [&](std::size_t column) {
    const double width = grid.theta_face_rad[column + 1] - grid.theta_face_rad[column];
    return std::fabs(angle_rad - CapCentreAngle(grid, column)) <= kCapCentreTolerance * width;
  };
  if (alone(j) || alone(j + 1)) {
    s.j_low = s.j_high = alone(j) ? j : j + 1;
    return s;
  }
  s.j_low = j;
  s.j_high = j + 1;
  s.w_high = (angle_rad - c0) / (c1 - c0);
  s.w_low = 1.0 - s.w_high;
  return s;
}

Result<double> CapColumnInventory(const CapGrid& grid, const std::vector<double>& values, std::size_t j, double r_inner_m,
                                  double r_outer_m) {
  const std::string defect = GridDefect(grid);
  if (!defect.empty()) return Invalid("CapColumnInventory", defect);
  if (values.size() != grid.nr() * grid.ntheta()) return Invalid("CapColumnInventory", "the array has the wrong length");
  if (j >= grid.ntheta()) return Invalid("CapColumnInventory", "the column lies outside the mesh");
  if (!Finite({r_inner_m, r_outer_m})) return Invalid("CapColumnInventory", "a radius is not finite");
  return ColumnSum(grid, values, j, r_inner_m, r_outer_m);
}

const char* CapSampleStatusName(CapSampleStatus s) {
  switch (s) {
    case CapSampleStatus::scored: return "scored";
    case CapSampleStatus::no_contact: return "no_contact";
    case CapSampleStatus::no_front: return "no_front";
    case CapSampleStatus::no_limits: return "no_limits";
    case CapSampleStatus::front_incomplete: return "front_incomplete";
    case CapSampleStatus::not_separated: return "not_separated";
  }
  return "unknown";
}

Result<CapSample> EvaluateFixedAngle(const CapGrid& grid, const CapCut& cut, const AngleStencil& stencil) {
  std::string defect = GridDefect(grid);
  if (defect.empty()) defect = CutDefect(grid, cut);
  if (!defect.empty()) return Invalid("EvaluateFixedAngle", defect);
  const std::size_t nt = grid.ntheta();
  if (stencil.j_low >= nt || stencil.j_high >= nt || !Finite({stencil.w_low, stencil.w_high}))
    return Invalid("EvaluateFixedAngle", "the stencil does not lie on the mesh");
  // One column with weight one, or two neighbours whose weights are not
  // negative and add up to one (to rounding).
  const bool one_column = stencil.j_high == stencil.j_low && stencil.w_low == 1.0 && stencil.w_high == 0.0;
  const bool two_columns = stencil.j_high == stencil.j_low + 1 && stencil.w_low >= 0.0 && stencil.w_high >= 0.0 &&
                           std::fabs(stencil.w_low + stencil.w_high - 1.0) <= 1e-12;
  if (!one_column && !two_columns) return Invalid("EvaluateFixedAngle", "the stencil is not one column or two weighted neighbours");

  const std::size_t columns[2] = {stencil.j_low, stencil.j_high};
  const double weights[2] = {stencil.w_low, stencil.j_high == stencil.j_low ? 0.0 : stencil.w_high};
  const int used = stencil.j_high == stencil.j_low ? 1 : 2;
  // Linear interpolation of a per-column number to the angle.
  const auto at_angle = [&](const auto& value) {
    double sum = 0.0;
    for (int n = 0; n < used; ++n) sum += weights[n] * value(columns[n]);
    return used == 1 ? value(columns[0]) : sum;
  };

  bool contact_valid = true, front_valid = true, limits = true, front_complete = true;
  for (int n = 0; n < used; ++n) {
    const CapSurface& f = cut.front[columns[n]];
    const CapSurface& c = cut.contact[columns[n]];
    contact_valid = contact_valid && c.valid;
    front_valid = front_valid && f.valid;
    limits = limits && f.limits && c.limits;
    front_complete = front_complete && Finite({f.normal_speed_m_s, f.compression, f.obliquity_rad});
  }

  CapSample out;
  if (front_valid) {
    out.front_radius_m = at_angle([&](std::size_t j) { return cut.front[j].radius_m; });
    out.normal_speed_m_s = at_angle([&](std::size_t j) { return cut.front[j].normal_speed_m_s; });
    out.compression = at_angle([&](std::size_t j) { return cut.front[j].compression; });
    out.obliquity_rad = at_angle([&](std::size_t j) { return cut.front[j].obliquity_rad; });
  }
  if (contact_valid) out.contact_radius_m = at_angle([&](std::size_t j) { return cut.contact[j].radius_m; });
  if (front_valid && contact_valid) {
    out.thickness_m = out.front_radius_m - out.contact_radius_m;
    // Each column with its own radii, per unit solid angle, then to the angle.
    ColumnInventories per_column[2];
    for (int n = 0; n < used; ++n) per_column[n] = ColumnSheath(grid, cut, columns[n]);
    const auto per_solid_angle = [&](const auto& pick) {
      double sum = 0.0;
      for (int n = 0; n < used; ++n) sum += (used == 1 ? 1.0 : weights[n]) * pick(per_column[n]) / CapColumnSolidAngle(grid, columns[n]);
      return sum;
    };
    for (std::size_t q = 0; q < kCapInventories; ++q) {
      out.inventory[q] = per_solid_angle([&](const ColumnInventories& c) { return c.whole[q]; });
      for (std::size_t f = 0; f < kCapLayerFractions.size(); ++f)
        out.layer[f][q] = per_solid_angle([&](const ColumnInventories& c) { return c.layer[f][q]; });
    }
  }
  if (front_valid && contact_valid && limits) {
    out.combined_width_m = at_angle([&](std::size_t j) {
      return cut.front[j].extraction_width_m + cut.front[j].location_error_m + cut.contact[j].extraction_width_m +
             cut.contact[j].location_error_m;
    });
    out.separation_ratio = out.combined_width_m > 0.0 ? out.thickness_m / out.combined_width_m
                                                      : (out.thickness_m > 0.0 ? std::numeric_limits<double>::infinity() : 0.0);
  }

  if (!contact_valid) out.status = CapSampleStatus::no_contact;
  else if (!front_valid) out.status = CapSampleStatus::no_front;
  else if (!limits) out.status = CapSampleStatus::no_limits;
  else if (!front_complete) out.status = CapSampleStatus::front_incomplete;
  else if (!(out.separation_ratio > 1.0)) out.status = CapSampleStatus::not_separated;
  else out.status = CapSampleStatus::scored;
  return out;
}

Result<CapSector> EvaluateSector(const CapGrid& grid, const CapCut& cut, std::size_t sector_cells) {
  std::string defect = GridDefect(grid);
  if (defect.empty()) defect = CutDefect(grid, cut);
  if (!defect.empty()) return Invalid("EvaluateSector", defect);
  if (sector_cells < 1 || sector_cells > grid.ntheta()) return Invalid("EvaluateSector", "the sector is empty or not inside the mesh");
  CapSector out;
  for (std::size_t j = 0; j < sector_cells; ++j)
    if (!cut.front[j].valid || !cut.contact[j].valid) return out;
  out.exists = true;
  for (std::size_t q = 0; q < kCapInventories; ++q) {
    if (!cut.arrays[q]) continue;  // stays NaN
    out.inventory[q] = 0.0;
    for (auto& row : out.layer) row[q] = 0.0;
  }
  for (std::size_t j = 0; j < sector_cells; ++j) {
    const ColumnInventories column = ColumnSheath(grid, cut, j);
    for (std::size_t q = 0; q < kCapInventories; ++q) {
      if (!cut.arrays[q]) continue;
      out.inventory[q] += column.whole[q];
      for (std::size_t f = 0; f < kCapLayerFractions.size(); ++f) out.layer[f][q] += column.layer[f][q];
    }
  }
  return out;
}

double CapRelativeDifference(double value, double reference) {
  if (!std::isfinite(value) || !std::isfinite(reference)) return kNaN;
  const double difference = std::fabs(value - reference);
  if (reference == 0.0) return difference == 0.0 ? 0.0 : std::numeric_limits<double>::infinity();
  return difference / std::fabs(reference);
}

CapDifference CompareSamples(const CapSample& sample, const CapSample& reference) {
  CapDifference d;
  d.front_radius = CapRelativeDifference(sample.front_radius_m, reference.front_radius_m);
  d.contact_radius = CapRelativeDifference(sample.contact_radius_m, reference.contact_radius_m);
  d.normal_speed = CapRelativeDifference(sample.normal_speed_m_s, reference.normal_speed_m_s);
  d.compression = CapRelativeDifference(sample.compression, reference.compression);
  d.obliquity_rad = Finite({sample.obliquity_rad, reference.obliquity_rad}) ? std::fabs(sample.obliquity_rad - reference.obliquity_rad) : kNaN;
  d.thickness = CapRelativeDifference(sample.thickness_m, reference.thickness_m);
  for (std::size_t q = 0; q < kCapInventories; ++q) {
    d.inventory[q] = CapRelativeDifference(sample.inventory[q], reference.inventory[q]);
    for (std::size_t f = 0; f < kCapLayerFractions.size(); ++f)
      d.layer[f][q] = CapRelativeDifference(sample.layer[f][q], reference.layer[f][q]);
  }
  return d;
}

Result<CapSheathRates> SheathMassRates(const CapGrid& grid, const CapCut& cut, std::size_t sector_cells,
                                       const std::vector<double>& rho, const std::vector<double>& v_theta) {
  std::string defect = GridDefect(grid);
  if (defect.empty()) defect = CutDefect(grid, cut);
  if (!defect.empty()) return Invalid("SheathMassRates", defect);
  const std::size_t nr = grid.nr(), nt = grid.ntheta();
  if (sector_cells < 1 || sector_cells >= nt)
    return Invalid("SheathMassRates", "the sector is empty or leaves no column beyond its conical face");
  if (rho.size() != nr * nt || v_theta.size() != nr * nt) return Invalid("SheathMassRates", "a cell array has the wrong length");
  const std::vector<double>* mass = cut.arrays[kCapMass];
  if (!mass) return Invalid("SheathMassRates", "the cut carries no mass array");

  CapSheathRates out;
  // The column beyond the conical face needs its two radii only.
  for (std::size_t j = 0; j <= sector_cells; ++j)
    if (!cut.front[j].valid || !cut.contact[j].valid) return out;
  for (std::size_t j = 0; j < sector_cells; ++j) {
    for (const CapSurface* s : {&cut.front[j], &cut.contact[j]}) {
      if (!s->limits) return out;
      if (!Finite({s->normal_r, s->normal_theta, s->normal_speed_m_s, s->side_rho_kg_m3, s->side_v_r_m_s, s->side_v_theta_m_s}) ||
          !(s->normal_r > 0.0))
        return out;
    }
  }
  out.exists = true;
  out.mass_kg = 0.0;
  out.front_kg_s = 0.0;
  out.contact_kg_s = 0.0;
  for (std::size_t j = 0; j < sector_cells; ++j) {
    const CapSurface& f = cut.front[j];
    const CapSurface& c = cut.contact[j];
    const double solid_angle = CapColumnSolidAngle(grid, j);
    out.mass_kg += ColumnSum(grid, *mass, j, c.radius_m, f.radius_m);
    // Area of a surface inside the column: r^2 dOmega / n_r.
    const double front_area = f.radius_m * f.radius_m * solid_angle / f.normal_r;
    const double contact_area = c.radius_m * c.radius_m * solid_angle / c.normal_r;
    const double upstream_vn = f.side_v_r_m_s * f.normal_r + f.side_v_theta_m_s * f.normal_theta;
    const double outer_vn = c.side_v_r_m_s * c.normal_r + c.side_v_theta_m_s * c.normal_theta;
    out.front_kg_s += f.side_rho_kg_m3 * (f.normal_speed_m_s - upstream_vn) * front_area;
    out.contact_kg_s += c.side_rho_kg_m3 * (outer_vn - c.normal_speed_m_s) * contact_area;
  }
  // The conical face between the columns sector_cells - 1 and sector_cells.
  const std::size_t j_in = sector_cells - 1, j_out = sector_cells;
  const double r_c = 0.5 * (cut.contact[j_in].radius_m + cut.contact[j_out].radius_m);
  const double r_s = 0.5 * (cut.front[j_in].radius_m + cut.front[j_out].radius_m);
  const double sin_face = std::sin(grid.theta_face_rad[sector_cells]);
  out.cone_kg_s = 0.0;
  for (std::size_t i = 0; i < nr; ++i) {
    const double a = grid.r_face_m[i], b = grid.r_face_m[i + 1];
    const double low = a > r_c ? a : r_c, high = b < r_s ? b : r_s;
    if (!(high > low)) continue;
    const double area = kPi * (high * high - low * low) * sin_face;  // the part of the face between the two radii
    const double rho_face = 0.5 * (rho[i * nt + j_in] + rho[i * nt + j_out]);
    const double v_face = 0.5 * (v_theta[i * nt + j_in] + v_theta[i * nt + j_out]);
    out.cone_kg_s += rho_face * v_face * area;
  }
  return out;
}

Result<CapMassBalance> SheathMassBalance(const CapSheathRates& earlier, double earlier_s, const CapSheathRates& later,
                                         double later_s) {
  if (!earlier.exists || !later.exists) return Invalid("SheathMassBalance", "the rates of a cut do not exist");
  if (!(later_s > earlier_s) || !Finite({earlier_s, later_s})) return Invalid("SheathMassBalance", "the times do not ascend");
  const double dt = later_s - earlier_s;
  CapMassBalance b;
  b.change_kg = later.mass_kg - earlier.mass_kg;
  b.front_kg = 0.5 * (earlier.front_kg_s + later.front_kg_s) * dt;
  b.contact_kg = 0.5 * (earlier.contact_kg_s + later.contact_kg_s) * dt;
  b.cone_kg = 0.5 * (earlier.cone_kg_s + later.cone_kg_s) * dt;
  b.residual_kg = b.change_kg - b.front_kg - b.contact_kg + b.cone_kg;
  b.scale_kg = std::fabs(earlier.mass_kg) + std::fabs(later.mass_kg) + std::fabs(b.front_kg) + std::fabs(b.contact_kg) + std::fabs(b.cone_kg);
  b.relative = b.scale_kg > 0.0 ? std::fabs(b.residual_kg) / b.scale_kg : 0.0;
  return b;
}

}  // namespace AMPS::MHD::Analysis
