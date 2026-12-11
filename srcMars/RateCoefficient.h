#pragma once
// Dissociative-recombination rate coefficients of the Mars hot-atom sources.
//
// A rate law is a list of temperature segments. Segment i applies for
//   Te <= upper_i   (the first segment whose bound is not exceeded is used)
// and gives
//   alpha(Te) = a_i * (Tref_i/Te)^b_i * exp(-c_i/Te)        [cm^3 s^-1]
// with Te the electron temperature in K. The exp factor is applied only when
// c_i != 0, so a pure power law is evaluated exactly as the legacy literals
// were. The last upper bound is always +inf.
//
// The callers multiply alpha by the ion and electron densities converted from
// the M-GITM unit m^-3 to cm^-3 and convert the product from cm^-3 s^-1 to
// m^-3 s^-1: rate = alpha*(n_ion/1e6)*(n_e/1e6)*1e6. Both callers keep that
// order of operations, which reproduces the frozen O replay bit for bit.
//
// The runtime input selects a law by name with `rate_model = NAME`, from the
// compiled library below or from a user block in the selected case:
//
//   #begin rate_coefficient: NAME
//     coefficient_cm3_s = a_1, a_2, ...
//     reference_temperature_k = Tref_1, Tref_2, ...
//     exponent = b_1, b_2, ...
//     upper_temperature_k = T_1, ..., inf      ! optional for one segment
//     activation_temperature_k = c_1, ...      ! optional, default 0
//     reference = free text                    ! optional, logged
//   #end rate_coefficient
//
// Library names cannot be reused by a user block. Every user block in the
// selected case is validated, including blocks the case does not select.
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace AMPS { namespace Input { struct Block; } }

namespace newMars {
namespace RateCoefficient {

enum class Reaction {
    O2pElectron,   // O2+ + e- -> O + O, the Hot O source
    COpElectron    // CO+ + e- -> C + O, the COpDR Hot C source
};

struct Segment {
    double coefficient;            // a, cm^3 s^-1
    double referenceTemperature;   // Tref, K
    double exponent;               // b, dimensionless
    double activationTemperature;  // c, K; zero skips the exp factor
    double upperTemperature;       // inclusive upper bound of Te, K; +inf for the last segment
};

struct Law {
    std::string name;
    std::string reference;         // citation or user note
    bool user = false;             // true for a rate_coefficient block of the runtime input
    std::vector<Segment> segments;

    // alpha(Te) in cm^3 s^-1. A NaN Te matches no segment and returns NaN;
    // the O caller keeps the legacy zero rate for that case.
    double Evaluate(double Te) const;
};

const char* ReactionName(Reaction reaction);

// Compiled library entry, or nullptr.
const Law* FindLibraryLaw(Reaction reaction, const std::string& name);
// Comma-separated library names of one reaction.
std::string LibraryNames(Reaction reaction);

// Check the segment list: at least one segment, finite positive a and Tref,
// finite b and c, strictly increasing finite positive bounds before a last
// bound of +inf. Throws std::runtime_error naming `where`.
void Validate(const Law& law, const std::string& where);

// Parse and validate every rate_coefficient block of a resolved case.
std::vector<Law> UserLaws(const AMPS::Input::Block& selectedCase);

// Resolve `rate_model` of a recombination case to a user or library law.
Law Select(const AMPS::Input::Block& selectedCase, Reaction reaction);

// One-line provenance: the name, where it comes from, the formula of every
// segment, the relative jump at each inner bound, and alpha at 300, 1000 and
// 3000 K.
std::string Describe(const Law& law, Reaction reaction);

inline double Law::Evaluate(double Te) const {
    for (const Segment& s : segments) {
        if (Te <= s.upperTemperature) {
            double alpha = s.coefficient*std::pow(s.referenceTemperature/Te, s.exponent);
            if (s.activationTemperature != 0.0) alpha *= std::exp(-s.activationTemperature/Te);
            return alpha;
        }
    }
    // Only a NaN temperature fails every bound, because the last one is +inf.
    return std::numeric_limits<double>::quiet_NaN();
}

}  // namespace RateCoefficient
}  // namespace newMars
