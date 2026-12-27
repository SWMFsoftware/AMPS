// tests/support/cap_campaign_matrix.hpp
//
// The run matrix of the cap campaign of part 2, stage B (DECISIONS.md item
// 30, "run matrix" and definition 1; item 31, reading y and its second
// addition; item 35 for the two controls of the shock-front switch; item 38
// for the finer mesh).  One definition for the program that writes the decks and
// scores the archives (tests/test_solar_campaign.cpp) and for the timing
// pilot that projects the cost of the matrix (tests/test_solar_pilot.cpp).
// Header only.
//
// Meshes: coarse 256x64, mid 512x128, fine 1,024x256, the face-phase mesh
// 769x193 and the finer mesh 2,048x512 of item 38.  Eighteen cases, every one
// to 10,800 s with an output every 60 s unless stated:
//   <drive>-<mesh>           drive none | uniform | localized on coarse, mid
//                            and fine, each as a comparison run (arms full
//                            and columns in lockstep)
//   localized-phase          769x193, one arm
//   localized-fine-halfcfl   Courant number 0.175, one arm
//   localized-fine-cadence   an output every 30 s, one arm
//   localized-fine-extended  the fewest whole cells appended that bring the
//                            outer radius to at least 60 solar radii, one arm
//   twowave-mid              the two-wave face solver with its own edge
//                            rule, comparison run
//   firstorder-mid           first-order reconstruction, comparison run
//   noswitch-mid             the localized drive on the mid mesh without the
//                            shock-front switch, one arm
//   noswitch-fine            the same on the fine mesh, one arm
//   localized-finer          the localized drive on the finer mesh 2,048x512,
//                            one arm (item 38): the deck of localized-fine
//                            with nr and ntheta doubled, the switch included.
//                            Every second face of its mesh is a face of the
//                            fine mesh.  It is compared with localized-fine
//                            by the rules of the base comparison.
// The DEVELOPMENT matrix is the same eighteen cases on 64x16, 128x32, 256x64,
// 193x49 and 512x128 with another stop time; it exists to exercise the
// programs and none of its rows is a row of record.
//
// ORDER.  Cases() returns the cases in the order above, which is the order
// of every row that runs over the cases.  RunOrder() is the order in which
// the campaign starts them: the cases on a mesh finer than `fine` first,
// because they are the longest, then the others as in Cases().  Every case
// is a serial run on its own core, so the order changes no result.
//
// THE SHOCK-FRONT SWITCH (DECISIONS.md item 35, "The campaign").  The deck of
// every case states the key shock_switch.  Every case that uses the HLLD pair
// states `pressure-jump-1` with the threshold 5, the first-order control
// included, so that it differs from its base in the reconstruction alone.
// `twowave-mid` states `none`: its solver is the two-wave solver everywhere.
// The two cases `noswitch-*` state `none` with the HLLD pair: they are the
// configuration of the first formal run (job amhd-stage-b.npw2OynC), kept as
// controls of the switch.
//
// Failure behaviour: FindCase and Extension throw std::runtime_error (the
// convention of tests/support/row_writer.hpp: an infrastructure failure).
#pragma once

#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "amps_mhd/problems/solar_deck.hpp"
#include "support/row_writer.hpp"

namespace AMPS::MHD::TestSupport {

// Outer radius the extended mesh must reach [solar radii] and the solar
// radius of the card [m] (item 30, definition 1).
inline constexpr double kExtendedSolarRadii = 60.0;
inline constexpr double kSolarRadius_m = 6.957e8;
// Threshold of the sensor of the shock-front switch in the campaign
// (dimensionless; item 35: the default of Mignone et al. 2012, eq. B1).
inline constexpr double kCampaignShockThreshold = 5.0;

// ---------------------------------------------------------------------------
// The run matrix
// ---------------------------------------------------------------------------
struct Size {
  int nr = 0, ntheta = 0;
};
struct Matrix {
  bool development = false;
  Size coarse{256, 64}, mid{512, 128}, fine{1024, 256}, phase{769, 193};
  // The finer mesh of DECISIONS.md item 38: twice the fine mesh in both
  // directions on the same domain.
  Size finer{2048, 512};
  double stop_s = 10800.0;
  std::string Label() const {
    return development ? "DEVELOPMENT MATRIX, not the run matrix of item 30 and not a row of record; " : std::string();
  }
};
struct Case {
  std::string name, drive;
  Size size;
  bool compare = true;
  double cfl = 0.35, stride_s = 60.0;
  bool extended = false;
  std::string solver = "hlld", induction = "uct-hlld", reconstruction = "mc";
  // true: the deck states shock_switch=pressure-jump-1 with the threshold
  // kCampaignShockThreshold; false: it states shock_switch=none.
  bool shock_switch = true;
  std::vector<std::string> Arms() const { return compare ? std::vector<std::string>{"full", "columns"} : std::vector<std::string>{"full"}; }
};

inline std::vector<Case> Cases(const Matrix& m) {
  std::vector<Case> cases;
  const std::pair<const char*, Size> meshes[] = {{"coarse", m.coarse}, {"mid", m.mid}, {"fine", m.fine}};
  for (const char* drive : {"none", "uniform", "localized"}) {
    for (const auto& mesh : meshes) {
      Case c;
      c.name = std::string(drive) + "-" + mesh.first;
      c.drive = drive;
      c.size = mesh.second;
      cases.push_back(c);
    }
  }
  Case variant;
  variant.drive = "localized";
  variant.compare = false;
  variant.size = m.phase;
  variant.name = "localized-phase";
  cases.push_back(variant);
  variant.size = m.fine;
  variant.name = "localized-fine-halfcfl";
  variant.cfl = 0.175;
  cases.push_back(variant);
  variant.cfl = 0.35;
  variant.name = "localized-fine-cadence";
  variant.stride_s = 30.0;
  cases.push_back(variant);
  variant.stride_s = 60.0;
  variant.name = "localized-fine-extended";
  variant.extended = true;
  cases.push_back(variant);
  Case control;
  control.drive = "localized";
  control.size = m.mid;
  control.name = "twowave-mid";
  control.solver = "hll";
  control.induction = "uct-hll";
  control.shock_switch = false;  // the switch is refused with the two-wave solver: nothing to switch to
  cases.push_back(control);
  control.solver = "hlld";
  control.induction = "uct-hlld";
  control.shock_switch = true;
  control.name = "firstorder-mid";
  control.reconstruction = "constant";
  cases.push_back(control);
  // The controls of the switch itself (item 35): the HLLD pair without it,
  // coupled arm only.
  Case unswitched;
  unswitched.drive = "localized";
  unswitched.compare = false;
  unswitched.shock_switch = false;
  unswitched.size = m.mid;
  unswitched.name = "noswitch-mid";
  cases.push_back(unswitched);
  unswitched.size = m.fine;
  unswitched.name = "noswitch-fine";
  cases.push_back(unswitched);
  // The finer mesh (item 38): the localized drive with the switch, coupled
  // arm only.  It differs from localized-fine in the mesh alone.
  Case finer;
  finer.drive = "localized";
  finer.compare = false;
  finer.size = m.finer;
  finer.name = "localized-finer";
  cases.push_back(finer);
  return cases;
}

// The cases in the order in which the campaign starts them (see ORDER in the
// header comment): those with more radial cells than the fine mesh first,
// the others after them, each group in the order of Cases().
inline std::vector<Case> RunOrder(const Matrix& m) {
  const std::vector<Case> cases = Cases(m);
  std::vector<Case> order;
  for (const Case& c : cases)
    if (c.size.nr > m.fine.nr) order.push_back(c);
  for (const Case& c : cases)
    if (!(c.size.nr > m.fine.nr)) order.push_back(c);
  return order;
}

// `deck` with the keys of the shock-front switch appended.  The card of
// Appendix B1 does not hold them (they are the two optional keys of item 35),
// so they are added as new lines and not replaced.  `on`: pressure-jump-1
// with the threshold of the campaign; otherwise shock_switch=none, without a
// threshold (a deck that states one beside `none` is refused).
inline std::string WithShockSwitch(std::string deck, bool on) {
  if (!deck.empty() && deck.back() != '\n') deck += '\n';
  if (!on) return deck + "shock_switch=none\n";
  // 5 is written as the integer text; it reads back as exactly 5.0.
  Require(kCampaignShockThreshold == 5.0, "the deck text of the threshold is written for the value 5");
  return deck + "shock_switch=pressure-jump-1\nshock_switch_threshold=5\n";
}

inline const Case& FindCase(const std::vector<Case>& cases, const std::string& name) {
  for (const Case& c : cases)
    if (c.name == name) return c;
  throw std::runtime_error("fixture: no case " + name + " in the matrix");
}

// Fewest whole cells appended to `base_nr` cells that bring the outer radius
// to at least 60 solar radii, and that radius [m] (definition 1).
inline std::pair<int, double> Extension(int base_nr) {
  for (int k = 0; k <= base_nr; ++k) {
    const double r = Take(Solar::CapOuterRadius(base_nr, k), "outer radius of the extended mesh");
    if (r >= kExtendedSolarRadii * kSolarRadius_m) return {k, r};
  }
  throw std::runtime_error("fixture: no extension of the mesh reaches 60 solar radii");
}

}  // namespace AMPS::MHD::TestSupport
