// amhd-cylindrical-ring-compare -- refinement, temporal and domain differences
// between result files of amhd-cylindrical-ring (proposal v3, Section 12 item 3
// and Appendix B2: "Refine the independent calculation until its contribution
// is below 1%", "Enlarge the independent reference domain until changing its
// boundaries changes every retained norm by less than 0.1%").
//
// Consecutive files are compared pairwise; in each pair the SECOND file is the
// reference.  List the files from coarse to fine, or from one domain to the
// next.  For every bin quantity q the program prints
//   N_q            = sum over bins of |q_reference|
//   sum|diff|      = sum over bins of |q_first - q_reference|
//   rel            = sum|diff| / N_q                         (the gated number)
//   norm change    = |N_q(first) - N_q(reference)| / N_q     (never larger)
// and, for two consecutive refinement pairs with mesh ratio 2, the observed
// order p = log2(sum|diff|_coarse / sum|diff|_fine) and the Richardson estimate
// of the error of the finest file, sum|diff|_fine / (2^p - 1) / N_q.
//
// Exit codes
//   0  all gates passed
//   1  usage error
//   2  a file could not be read or the files do not describe the same problem
//   3  a gate failed (refinement/temporal difference of the last such pair
//      above --max-refinement, or any domain difference above --max-domain)

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <vector>

#include "amps_mhd_reference_cylindrical/ring_io.hpp"

namespace cyl = AMPS::MHD::Reference::Cylindrical;

namespace {

void Usage(std::FILE* out) {
  std::fprintf(out,
      "usage: amhd-cylindrical-ring-compare FILE1 FILE2 [FILE3 ...] [options]\n"
      "  Consecutive files are compared pairwise; the second file of a pair is the\n"
      "  reference (list coarse to fine, or domain to domain).\n"
      "  --max-refinement X  limit on the refinement or temporal difference of the\n"
      "                      last such pair, as a fraction of the norm (0.01)\n"
      "  --max-domain X      limit on every domain difference (0.001)\n"
      "  --summary FILE      also write the numbers as '# key=value' lines\n"
      "  --overwrite         replace an existing summary file\n");
}

bool ParseDouble(const std::string& s, double& v) {
  char* end = nullptr;
  v = std::strtod(s.c_str(), &end);
  return end != s.c_str() && *end == '\0' && std::isfinite(v);
}

std::string D17(double v) {
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

}  // namespace

int main(int argc, char** argv) {
  std::vector<std::string> paths;
  double max_refinement = 0.01;  // proposal Section 12 item 3: below 1%
  double max_domain = 0.001;     // proposal Appendix B2: less than 0.1%
  std::string summary_path;
  bool overwrite = false;
  for (int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto value = [&](std::string& v) -> bool {
      if (i + 1 >= argc) {
        std::fprintf(stderr, "error: option %s needs a value\n", a.c_str());
        return false;
      }
      v = argv[++i];
      return true;
    };
    std::string v;
    bool ok = true;
    if (a == "--max-refinement") {
      ok = value(v) && ParseDouble(v, max_refinement) && max_refinement > 0.0;
    } else if (a == "--max-domain") {
      ok = value(v) && ParseDouble(v, max_domain) && max_domain > 0.0;
    } else if (a == "--summary") {
      ok = value(summary_path);
    } else if (a == "--overwrite") {
      overwrite = true;
    } else if (a == "--help" || a == "-h") {
      Usage(stdout);
      return 0;
    } else if (a.rfind("--", 0) == 0) {
      std::fprintf(stderr, "error: unknown option '%s'\n", a.c_str());
      ok = false;
    } else {
      paths.push_back(a);
    }
    if (!ok) {
      Usage(stderr);
      return 1;
    }
  }
  if (paths.size() < 2) {
    std::fprintf(stderr, "error: need at least two result files\n");
    Usage(stderr);
    return 1;
  }
  if (!summary_path.empty() && !overwrite) {
    if (std::FILE* f = std::fopen(summary_path.c_str(), "r")) {
      std::fclose(f);
      std::fprintf(stderr, "error: refusing to overwrite existing summary '%s'\n",
                   summary_path.c_str());
      return 1;
    }
  }

  std::vector<cyl::RingFile> files;
  std::vector<cyl::RingPairComparison> pairs;
  try {
    for (const std::string& p : paths) files.push_back(cyl::ReadRingFile(p));
    for (std::size_t k = 0; k + 1 < files.size(); ++k)
      pairs.push_back(cyl::CompareRingFiles(files[k], files[k + 1]));
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR: %s\n", e.what());
    return 2;
  }

  std::vector<cyl::MetadataEntry> summary;
  auto note = [&summary](const std::string& k, const std::string& v) {
    summary.push_back({k, v});
  };
  note("schema", cyl::kRingConvergenceSchema);
  note("generator", "amhd-cylindrical-ring-compare");
  note("difference_definition", "sum over bins |q_first - q_reference| / sum over bins "
                                "|q_reference|; the second file of a pair is the reference");
  note("max_refinement", D17(max_refinement));
  note("max_domain", D17(max_domain));
  for (std::size_t k = 0; k < files.size(); ++k) {
    const cyl::RingFile& f = files[k];
    const std::string tag = "file" + std::to_string(k + 1);
    note(tag, f.path);
    note(tag + "_cells_per_r0", f.Get("cells_per_r0"));
    note(tag + "_steps", f.Get("steps"));
    note(tag + "_domain_m", f.Get("r_min_m") + " " + f.Get("r_max_m") + " " + f.Get("z_min_m") +
                                " " + f.Get("z_max_m"));
    note(tag + "_self_checks", f.Get("self_checks"));
    note(tag + "_source_sha256", f.Has("source_sha256") ? f.Get("source_sha256") : "unknown");
  }

  const auto& names = cyl::RingQuantityNames();
  bool gates_ok = true;
  // A result file whose own self-checks failed must not certify anything.
  for (const cyl::RingFile& f : files) {
    if (f.Get("self_checks") != "OK") {
      std::printf("GATE FAILED: %s reports self_checks=%s\n", f.path.c_str(),
                  f.Get("self_checks").c_str());
      gates_ok = false;
    }
  }
  int last_refinement_pair = -1;
  for (std::size_t k = 0; k < pairs.size(); ++k)
    if (pairs[k].kind == cyl::RingPairKind::kRefinement ||
        pairs[k].kind == cyl::RingPairKind::kTemporal)
      last_refinement_pair = static_cast<int>(k);

  for (std::size_t k = 0; k < pairs.size(); ++k) {
    const cyl::RingPairComparison& c = pairs[k];
    const cyl::RingFile& a = files[k];
    const cyl::RingFile& b = files[k + 1];
    const std::string tag = "pair" + std::to_string(k + 1);
    std::printf("pair %zu: %s\n     -> %s\n", k + 1, a.path.c_str(), b.path.c_str());
    std::printf("  kind=%s  cells_per_r0 %s -> %s  steps %s -> %s\n", cyl::ToString(c.kind),
                a.Get("cells_per_r0").c_str(), b.Get("cells_per_r0").c_str(),
                a.Get("steps").c_str(), b.Get("steps").c_str());
    std::printf("  domain [%s, %s] x [%s, %s] m -> [%s, %s] x [%s, %s] m\n",
                a.Get("r_min_m").c_str(), a.Get("r_max_m").c_str(), a.Get("z_min_m").c_str(),
                a.Get("z_max_m").c_str(), b.Get("r_min_m").c_str(), b.Get("r_max_m").c_str(),
                b.Get("z_min_m").c_str(), b.Get("z_max_m").c_str());
    note(tag + "_kind", cyl::ToString(c.kind));
    std::printf("  %-8s %-24s %-24s %-12s %-12s\n", "quantity", "N_q (reference)", "sum|diff|",
                "rel", "norm change");
    for (int q = 0; q < cyl::kRingQuantities; ++q) {
      const std::size_t qq = static_cast<std::size_t>(q);
      const double norm_a = a.GetDouble(cyl::RingNormKey(q));
      const double norm_change = c.norm[qq] > 0.0 ? std::fabs(norm_a - c.norm[qq]) / c.norm[qq] : 0.0;
      std::printf("  %-8s %-24.17g %-24.17g %-12.4e %-12.4e\n", names[qq], c.norm[qq],
                  c.abs_difference[qq], c.rel_difference[qq], norm_change);
      note(tag + "_norm_" + names[qq], D17(c.norm[qq]));
      note(tag + "_rel_" + names[qq], D17(c.rel_difference[qq]));
      note(tag + "_norm_change_rel_" + names[qq], D17(norm_change));
    }
    const char* flank_names[2] = {"flank_inner_energy_J", "flank_outer_energy_J"};
    for (std::size_t s = 0; s < 2; ++s) {
      std::printf("  %-22s %.17g -> %.17g  rel %.4e\n", flank_names[s], c.flank_energy_a[s],
                  c.flank_energy_b[s], c.flank_energy_rel[s]);
      note(tag + "_rel_" + flank_names[s], D17(c.flank_energy_rel[s]));
    }
    const double worst = std::fmax(c.max_rel_difference,
                                   std::fmax(c.flank_energy_rel[0], c.flank_energy_rel[1]));
    note(tag + "_max_rel", D17(worst));
    const char* verdict = "not gated";
    if (c.kind == cyl::RingPairKind::kDomain) {
      const bool ok = worst <= max_domain;
      verdict = ok ? "PASS (domain)" : "FAIL (domain)";
      gates_ok = gates_ok && ok;
    } else if (static_cast<int>(k) == last_refinement_pair) {
      const bool ok = worst <= max_refinement;
      verdict = ok ? "PASS (refinement)" : "FAIL (refinement)";
      gates_ok = gates_ok && ok;
    }
    std::printf("  largest relative difference %.4e : %s\n", worst, verdict);
    note(tag + "_verdict", verdict);
  }

  // Observed order and Richardson estimate for consecutive refinement pairs
  // with mesh ratio 2.
  for (std::size_t k = 0; k + 1 < pairs.size(); ++k) {
    if (pairs[k].kind != cyl::RingPairKind::kRefinement ||
        pairs[k + 1].kind != cyl::RingPairKind::kRefinement)
      continue;
    const long long n1 = files[k].GetInt("cells_per_r0");
    const long long n2 = files[k + 1].GetInt("cells_per_r0");
    const long long n3 = files[k + 2].GetInt("cells_per_r0");
    if (n2 != 2 * n1 || n3 != 2 * n2) continue;
    const std::string tag = "ladder" + std::to_string(k + 1);
    std::printf("refinement ladder %lld -> %lld -> %lld cells per r0 (ratio 2):\n", n1, n2, n3);
    std::printf("  %-22s %-8s %-28s %-28s\n", "quantity", "order",
                "Richardson rel (observed p)", "Richardson rel (p = 4)");
    note(tag + "_cells_per_r0", std::to_string(n1) + " " + std::to_string(n2) + " " +
                                    std::to_string(n3));
    auto report = [&](const std::string& name, double d_coarse, double d_fine, double norm) {
      // p from the ratio of successive differences; the error of the finest
      // file is then d_fine / (2^p - 1).  The formal order of the scheme is 4.
      const bool valid = d_coarse > 0.0 && d_fine > 0.0;
      const double p = valid ? std::log2(d_coarse / d_fine) : std::nan("");
      const double rich_obs = (valid && p > 0.5) ? d_fine / (std::pow(2.0, p) - 1.0) / norm
                                                 : std::nan("");
      const double rich_formal = d_fine / 15.0 / norm;
      std::printf("  %-22s %-8.3f %-28.4e %-28.4e\n", name.c_str(), p, rich_obs, rich_formal);
      note(tag + "_order_" + name, D17(p));
      note(tag + "_richardson_rel_" + name, D17(rich_obs));
      note(tag + "_richardson_formal4_rel_" + name, D17(rich_formal));
    };
    for (int q = 0; q < cyl::kRingQuantities; ++q) {
      const std::size_t qq = static_cast<std::size_t>(q);
      report(names[qq], pairs[k].abs_difference[qq], pairs[k + 1].abs_difference[qq],
             pairs[k + 1].norm[qq]);
    }
    const char* flank_names[2] = {"flank_inner_energy_J", "flank_outer_energy_J"};
    for (std::size_t s = 0; s < 2; ++s)
      report(flank_names[s],
             std::fabs(pairs[k].flank_energy_a[s] - pairs[k].flank_energy_b[s]),
             std::fabs(pairs[k + 1].flank_energy_a[s] - pairs[k + 1].flank_energy_b[s]),
             std::fabs(pairs[k + 1].flank_energy_b[s]));
  }

  std::printf("gates: %s\n", gates_ok ? "PASS" : "FAIL");
  note("gates", gates_ok ? "PASS" : "FAIL");

  if (!summary_path.empty()) {
    const std::string tmp = summary_path + ".partial";
    std::FILE* f = std::fopen(tmp.c_str(), "w");
    bool ok = f != nullptr;
    for (const cyl::MetadataEntry& e : summary)
      ok = ok && std::fprintf(f, "# %s=%s\n", e.key.c_str(), e.value.c_str()) > 0;
    if (f && std::fclose(f) != 0) ok = false;
    if (!ok || std::rename(tmp.c_str(), summary_path.c_str()) != 0) {
      std::remove(tmp.c_str());
      std::fprintf(stderr, "ERROR: cannot write summary '%s'\n", summary_path.c_str());
      return 2;
    }
  }
  return gates_ok ? 0 : 3;
}
