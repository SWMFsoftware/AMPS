// tests/support/test_support.cpp -- see test_support.hpp.
// The oracle adapter functions live in oracle_adapter.cpp so that this file
// never includes a reference header and the reference never includes this.
#include "test_support.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>

namespace AMPS::MHD::TestSupport {

Result<Args> Args::Parse(int argc, char** argv, const std::vector<std::string>& with_value,
                         const std::vector<std::string>& flags) {
  Args a;
  for (int i = 1; i < argc; ++i) {
    const std::string tok = argv[i];
    if (tok.rfind("--", 0) != 0)
      return MakeError(Code::invalid_input, "Args::Parse", "unexpected token '" + tok + "'");
    const std::string key = tok.substr(2);
    const bool takes = std::find(with_value.begin(), with_value.end(), key) != with_value.end();
    const bool flag = std::find(flags.begin(), flags.end(), key) != flags.end();
    if (!takes && !flag) return MakeError(Code::invalid_input, "Args::Parse", "unknown option --" + key);
    if (a.has(key)) return MakeError(Code::invalid_input, "Args::Parse", "repeated option --" + key);
    if (flag) {
      a.flags_[key] = true;
      continue;
    }
    if (i + 1 >= argc)
      return MakeError(Code::invalid_input, "Args::Parse", "option --" + key + " needs a value");
    a.values_[key] = argv[++i];
  }
  return a;
}

std::string Args::get(const std::string& k, const std::string& fallback) const {
  auto it = values_.find(k);
  return it == values_.end() ? fallback : it->second;
}

Result<double> Args::real(const std::string& k, double fallback) const {
  auto it = values_.find(k);
  if (it == values_.end()) return fallback;
  errno = 0;
  char* end = nullptr;
  const double v = std::strtod(it->second.c_str(), &end);
  if (errno != 0 || end == it->second.c_str() || *end != '\0' || !std::isfinite(v))
    return MakeError(Code::invalid_input, "Args::real", "bad number for --" + k);
  return v;
}

Result<int> Args::count(const std::string& k, int fallback) const {
  auto it = values_.find(k);
  if (it == values_.end()) return fallback;
  const std::string& s = it->second;
  if (s.empty() || s.size() > 9 || !std::all_of(s.begin(), s.end(), [](char c) { return c >= '0' && c <= '9'; }))
    return MakeError(Code::invalid_input, "Args::count", "bad count for --" + k);
  return std::atoi(s.c_str());
}

std::vector<std::string> Args::list(const std::string& k) const {
  std::vector<std::string> out;
  const std::string s = get(k);
  std::size_t start = 0;
  while (start <= s.size() && !s.empty()) {
    const std::size_t comma = s.find(',', start);
    out.push_back(s.substr(start, comma == std::string::npos ? std::string::npos : comma - start));
    if (comma == std::string::npos) break;
    start = comma + 1;
  }
  return out;
}

Result<Scheme> SchemeByName(const std::string& name) {
  // "<solver><order>": the last character is the order digit, everything
  // before it the registered solver name.
  // An optional "+<correction>" suffix selects a registered stage-flux
  // correction ('+' cannot occur in a solver or correction name).
  Scheme s;
  s.name = name;
  std::string base = name;
  const std::size_t plus = name.find('+');
  if (plus != std::string::npos) {
    base = name.substr(0, plus);
    const std::string cname = name.substr(plus + 1);
    auto corr = FindFluxCorrection(cname);
    if (!corr.ok() || !corr.value())  // "+none" is not a scheme name: omit the suffix instead
      return MakeError(Code::invalid_input, "SchemeByName",
                       "unknown scheme '" + name + "': " +
                           (corr.ok() ? std::string("the suffix must name a correction") : corr.error().detail));
    s.flux_correction = corr.value();
  }
  if (base.size() < 2)
    return MakeError(Code::invalid_input, "SchemeByName", "unknown scheme '" + name + "'");
  const char order = base.back();
  auto solver = FindFaceSolver(base.substr(0, base.size() - 1));
  if (!solver.ok())
    return MakeError(Code::invalid_input, "SchemeByName",
                     "unknown scheme '" + name + "': " + solver.error().detail);
  s.solver = solver.value();
  if (order == '1') {
    s.reconstruction = Reconstruction::constant;
    s.integrator = Integrator::euler;
    s.timestep = TimestepRule::global;
  } else if (order == '2') {
    s.reconstruction = Reconstruction::mc;
    s.integrator = Integrator::ssprk2;
    s.timestep = TimestepRule::cellwise;
  } else {
    return MakeError(Code::invalid_input, "SchemeByName",
                     "unknown scheme '" + name + "': the order digit must be 1 or 2");
  }
  return s;
}

Status RegisterShockLayerVariant(const std::string& spec) {
  const char* op = "RegisterShockLayerVariant";
  const std::size_t colon = spec.find(':');
  if (colon == std::string::npos || colon == 0)
    return MakeError(Code::invalid_input, op, "expected <name>:<key>=<value>[,...], got '" + spec + "'");
  const std::string name = spec.substr(0, colon);
  ShockLayerParameters p;
  std::size_t start = colon + 1;
  while (start < spec.size()) {
    const std::size_t comma = spec.find(',', start);
    const std::string item = spec.substr(start, comma == std::string::npos ? std::string::npos : comma - start);
    start = comma == std::string::npos ? spec.size() : comma + 1;
    const std::size_t eq = item.find('=');
    if (eq == std::string::npos || eq == 0 || eq + 1 >= item.size())
      return MakeError(Code::invalid_input, op, "malformed item '" + item + "'");
    const std::string key = item.substr(0, eq), text = item.substr(eq + 1);
    char* end = nullptr;
    const double v = std::strtod(text.c_str(), &end);
    if (end == text.c_str() || *end != '\0' || !std::isfinite(v))
      return MakeError(Code::invalid_input, op, "value of '" + key + "' is not a number: '" + text + "'");
    const bool integral = v == std::floor(v) && std::fabs(v) <= 1e6;
    if (key == "seed") p.seed_compression = v;
    else if (key == "xfull") p.outside_full = v;
    else if (key == "xzero") p.outside_zero = v;
    else if (key == "rfull") p.residual_full = v;
    else if (key == "rzero") p.residual_zero = v;
    else if (key == "mingrid") p.min_grid_speed = v;
    else if (key == "half" || key == "reach" || key == "pad") {
      if (!integral) return MakeError(Code::invalid_input, op, "'" + key + "' must be an integer");
      (key == "half" ? p.half_width_faces : key == "reach" ? p.neighbourhood_faces : p.pad_cells) = static_cast<int>(v);
    } else {
      return MakeError(Code::invalid_input, op, "unknown key '" + key + "'");
    }
  }
  auto c = MakeShockLayerCorrection(name, p);
  if (!c.ok()) return c.error();
  return FluxCorrectionRegistry::Global().Register(c.value());
}

void Apply(const Scheme& s, PlanarConfig& c) {
  c.solver = s.solver;
  c.flux_correction = s.flux_correction;
  c.reconstruction = s.reconstruction;
  c.integrator = s.integrator;
  c.timestep = s.timestep;
}

Status WriteTable(const std::string& path, const std::vector<std::string>& header,
                  const std::vector<std::vector<double>>& rows) {
  std::FILE* f = std::fopen(path.c_str(), "w");
  if (!f) return MakeError(Code::io_failure, "WriteTable", "cannot open " + path);
  for (std::size_t i = 0; i < header.size(); ++i) std::fprintf(f, "%s%s", i ? "\t" : "", header[i].c_str());
  std::fprintf(f, "\n");
  for (const auto& r : rows) {
    for (std::size_t i = 0; i < r.size(); ++i) std::fprintf(f, "%s%.17g", i ? "\t" : "", r[i]);
    std::fprintf(f, "\n");
  }
  const bool ok = std::fclose(f) == 0;
  if (!ok) return MakeError(Code::io_failure, "WriteTable", "close failed for " + path);
  return Status::Ok();
}

double Seconds(std::chrono::steady_clock::time_point since) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - since).count();
}

std::string Fmt(double x) {
  char b[32];
  std::snprintf(b, sizeof b, "%.6g", x);
  return b;
}

Status Emit(RunContext& ctx, const ResultRow& row) {
  std::cout << '[' << row.status << "] " << row.name << " measured=" << Fmt(row.measured) << ' '
            << row.unit << ' ' << row.comparison << ' ' << Fmt(row.threshold);
  if (!row.max_location.empty()) std::cout << " at " << row.max_location;
  if (!row.reason.empty()) std::cout << " -- " << row.reason;
  std::cout << '\n';
  return ctx.Write(row);
}

}  // namespace AMPS::MHD::TestSupport
