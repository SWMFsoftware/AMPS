// Library and runtime selection of the Mars dissociative-recombination rate
// coefficients. See RateCoefficient.h for the formula, units and input keys.
#include "RateCoefficient.h"
#include "input/amps_input.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

namespace newMars {
namespace RateCoefficient {
namespace {
constexpr double inf = std::numeric_limits<double>::infinity();

// The coefficients are those of the legacy srcMars and Hot C handoff code;
// the citations are the code comments' own. A law with one segment covers
// every temperature. Mehr and Rosen are the laws of the frozen O and COpDR
// replays; their literals and order of operations must not change.
const Law Library[] = {
    {"Mehr", "Mehr and Biondi [1969]", false,
     {{1.95E-7, 300.0, 0.7, 0.0, 1200.0}, {7.39E-8, 1200.0, 0.56, 0.0, inf}}},
    {"Hodges", "Hodges [2000]", false, {{1.6E-7, 300.0, 0.55, 0.0, inf}}},
    {"Peverall", "Peverall [2001]", false, {{2.4E-7, 300.0, 0.7, 0.0, inf}}},
    {"Rosen", "Rosen [1998]", false, {{2.75E-7, 300.0, 0.55, 0.0, inf}}},
    {"Cloutier", "Cloutier and Daniell [1979]", false, {{6.47E-7, 300.0, 0.53, 0.0, inf}}},
    {"Mitchell", "Mitchell and Hus [1985]", false, {{2.0E-7, 300.0, 0.48, 0.0, inf}}},
};

Reaction LibraryReaction(const Law& law) {
    const std::string& n = law.name;
    return n == "Mehr" || n == "Hodges" || n == "Peverall" ? Reaction::O2pElectron : Reaction::COpElectron;
}

bool IsLibraryName(const std::string& name) {
    return std::any_of(std::begin(Library), std::end(Library),
                       [&](const Law& law) { return law.name == name; });
}

// Shortest %g text that reads back to the same double.
std::string Text(double value) {
    if (value == inf) return "inf";
    char buffer[32];
    if (value == std::floor(value) && std::fabs(value) < 1e15) {
        std::snprintf(buffer, sizeof(buffer), "%.0f", value);
        return buffer;
    }
    for (int digits = 1; digits <= 17; ++digits) {
        std::snprintf(buffer, sizeof(buffer), "%.*g", digits, value);
        if (std::strtod(buffer, nullptr) == value) break;
    }
    return buffer;
}

std::string Trim(const std::string& text) {
    const auto first = text.find_first_not_of(" \t");
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t") - first + 1);
}

// Comma-separated numbers. `inf` is accepted only where allowInf is set.
std::vector<double> List(const AMPS::Input::Assignment& entry, bool allowInf) {
    std::vector<double> values;
    std::stringstream stream(entry.value);
    std::string token;
    while (std::getline(stream, token, ',')) {
        token = Trim(token);
        double value;
        if (allowInf && token == "inf") value = inf;
        else {
            char* end = nullptr;
            value = std::strtod(token.c_str(), &end);
            if (token.empty() || *end != '\0' || !std::isfinite(value))
                throw std::runtime_error(entry.where.Prefix() + entry.key + ": '" + token +
                                         "' is not a finite number");
        }
        values.push_back(value);
    }
    if (values.empty()) throw std::runtime_error(entry.where.Prefix() + entry.key + " is empty");
    return values;
}

Law ParseUser(const AMPS::Input::Block& block) {
    const std::string where = block.begin.Prefix() + block.Label();
    if (block.name.empty()) throw std::runtime_error(where + ": a rate_coefficient block needs a name");
    if (IsLibraryName(block.name))
        throw std::runtime_error(where + ": '" + block.name + "' is a library rate coefficient; "
                                 "give the user-defined law another name");
    if (!block.blocks.empty()) throw std::runtime_error(where + ": unsupported nested block");
    static const char* const keys[] = {"coefficient_cm3_s", "reference_temperature_k", "exponent",
                                       "upper_temperature_k", "activation_temperature_k", "reference"};
    for (const auto& entry : block.assignments)
        if (std::find_if(std::begin(keys), std::end(keys),
                         [&](const char* key) { return entry.key == key; }) == std::end(keys))
            throw std::runtime_error(entry.where.Prefix() + block.Label() + ": unsupported key " + entry.key);
    auto required = [&](const char* key) -> const AMPS::Input::Assignment& {
        const auto* entry = block.Find(key);
        if (!entry) throw std::runtime_error(where + ": missing " + key);
        return *entry;
    };
    const auto a = List(required("coefficient_cm3_s"), false);
    const auto t = List(required("reference_temperature_k"), false);
    const auto b = List(required("exponent"), false);
    const std::size_t n = a.size();
    std::vector<double> upper{inf}, c(n, 0.0);
    if (const auto* entry = block.Find("upper_temperature_k")) upper = List(*entry, true);
    else if (n != 1) throw std::runtime_error(where + ": upper_temperature_k is required for several segments");
    if (const auto* entry = block.Find("activation_temperature_k")) c = List(*entry, false);
    if (t.size() != n || b.size() != n || upper.size() != n || c.size() != n)
        throw std::runtime_error(where + ": coefficient_cm3_s, reference_temperature_k, exponent, "
                                 "upper_temperature_k and activation_temperature_k need one value per segment");
    Law law;
    law.name = block.name;
    law.user = true;
    if (const auto* entry = block.Find("reference")) law.reference = entry->value;
    for (std::size_t i = 0; i < n; ++i) law.segments.push_back({a[i], t[i], b[i], c[i], upper[i]});
    Validate(law, where);
    return law;
}
}  // namespace

const char* ReactionName(Reaction reaction) {
    return reaction == Reaction::O2pElectron ? "O2+ + e- -> O + O" : "CO+ + e- -> C + O";
}

const Law* FindLibraryLaw(Reaction reaction, const std::string& name) {
    for (const Law& law : Library)
        if (law.name == name && LibraryReaction(law) == reaction) return &law;
    return nullptr;
}

std::string LibraryNames(Reaction reaction) {
    std::string names;
    for (const Law& law : Library)
        if (LibraryReaction(law) == reaction) names += (names.empty() ? "" : ", ") + law.name;
    return names;
}

void Validate(const Law& law, const std::string& where) {
    if (law.segments.empty()) throw std::runtime_error(where + ": a rate coefficient needs at least one segment");
    double previous = 0.0;
    for (std::size_t i = 0; i < law.segments.size(); ++i) {
        const Segment& s = law.segments[i];
        const std::string segment = where + ": segment " + std::to_string(i + 1) + ": ";
        if (!(std::isfinite(s.coefficient) && s.coefficient > 0.0))
            throw std::runtime_error(segment + "coefficient_cm3_s must be finite and positive");
        if (!(std::isfinite(s.referenceTemperature) && s.referenceTemperature > 0.0))
            throw std::runtime_error(segment + "reference_temperature_k must be finite and positive");
        if (!std::isfinite(s.exponent)) throw std::runtime_error(segment + "exponent must be finite");
        if (!std::isfinite(s.activationTemperature))
            throw std::runtime_error(segment + "activation_temperature_k must be finite");
        const bool last = i + 1 == law.segments.size();
        if (last ? s.upperTemperature != inf
                 : !(std::isfinite(s.upperTemperature) && s.upperTemperature > previous))
            throw std::runtime_error(segment + "upper_temperature_k must increase from a positive value "
                                     "and end with inf");
        previous = s.upperTemperature;
    }
}

std::vector<Law> UserLaws(const AMPS::Input::Block& selectedCase) {
    std::vector<Law> laws;
    for (const auto* block : selectedCase.BlocksOfKind("rate_coefficient")) {
        Law law = ParseUser(*block);
        if (std::any_of(laws.begin(), laws.end(), [&](const Law& other) { return other.name == law.name; }))
            throw std::runtime_error(block->begin.Prefix() + block->Label() + ": defined twice");
        laws.push_back(std::move(law));
    }
    return laws;
}

Law Select(const AMPS::Input::Block& selectedCase, Reaction reaction) {
    const auto users = UserLaws(selectedCase);
    std::string userNames;
    for (const Law& law : users) userNames += (userNames.empty() ? "" : ", ") + law.name;
    const auto* entry = selectedCase.Find("rate_model");
    const std::string choices = std::string(" for ") + ReactionName(reaction) + " (library: " +
                                LibraryNames(reaction) + "; user-defined: " +
                                (userNames.empty() ? "none" : userNames) + ")";
    if (!entry || entry->value.empty())
        throw std::runtime_error(selectedCase.Label() + ": missing rate_model" + choices);
    for (const Law& law : users)
        if (law.name == entry->value) return law;
    if (const Law* law = FindLibraryLaw(reaction, entry->value)) return *law;
    throw std::runtime_error(entry->where.Prefix() + "unknown rate_model '" + entry->value + "'" + choices);
}

std::string Describe(const Law& law, Reaction reaction) {
    std::ostringstream out;
    out << "Mars rate coefficient " << ReactionName(reaction) << ": " << law.name << " ("
        << (law.user ? "user-defined" : "library");
    if (!law.reference.empty()) out << "; " << law.reference;
    out << "):";
    double lower = 0.0;
    for (std::size_t i = 0; i < law.segments.size(); ++i) {
        const Segment& s = law.segments[i];
        out << (i ? ";" : "") << " alpha = " << Text(s.coefficient) << "*(" << Text(s.referenceTemperature)
            << "/Te)^" << Text(s.exponent);
        if (s.activationTemperature != 0.0) out << "*exp(-" << Text(s.activationTemperature) << "/Te)";
        out << " cm^3/s for ";
        if (law.segments.size() == 1) out << "all Te";
        else if (i == 0) out << "Te <= " << Text(s.upperTemperature) << " K";
        else if (s.upperTemperature == inf) out << "Te > " << Text(lower) << " K";
        else out << Text(lower) << " K < Te <= " << Text(s.upperTemperature) << " K";
        if (i + 1 < law.segments.size()) {
            // Relative jump of alpha where the next segment takes over.
            const Segment& n = law.segments[i + 1];
            const double below = s.coefficient*std::pow(s.referenceTemperature/s.upperTemperature, s.exponent)*
                                 std::exp(-s.activationTemperature/s.upperTemperature);
            const double above = n.coefficient*std::pow(n.referenceTemperature/s.upperTemperature, n.exponent)*
                                 std::exp(-n.activationTemperature/s.upperTemperature);
            char jump[32];
            std::snprintf(jump, sizeof(jump), "%+.3g", (above - below)/below);
            out << " (relative jump at " << Text(s.upperTemperature) << " K: " << jump << ")";
        }
        lower = s.upperTemperature;
    }
    char values[160];
    std::snprintf(values, sizeof(values), "; alpha(300, 1000, 3000 K) = %.6e, %.6e, %.6e cm^3/s",
                  law.Evaluate(300.0), law.Evaluate(1000.0), law.Evaluate(3000.0));
    out << values;
    return out.str();
}

}  // namespace RateCoefficient
}  // namespace newMars
