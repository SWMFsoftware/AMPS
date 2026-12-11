// Stand-alone checks of srcMars/RateCoefficient.{h,cpp}: the production
// library and input parser, without MPI or the AMPS mesh.
//
//   test_rate_coefficients values    print alpha(Te) of every library law
//                                    (checked by check_rate_coefficients.py
//                                    against its own evaluation)
//   test_rate_coefficients selftest  bitwise legacy equivalence and parser cases
//
// Compile as check_rate_coefficients.py does, with the AMPS flags -O3
// -std=c++17 and the include paths srcMars and src/general.
#include "RateCoefficient.h"
#include "input/amps_input.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

using namespace newMars::RateCoefficient;
using AMPS::Input::Block;

namespace {
int failures = 0;

void Report(bool ok, const std::string& name, const std::string& detail = {}) {
    std::printf("%s %s%s%s\n", ok ? "PASS" : "FAIL", name.c_str(), detail.empty() ? "" : ": ", detail.c_str());
    if (!ok) ++failures;
}

bool SameBits(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }

// The removed production expressions (srcMars at 5d69b11), copied verbatim
// apart from the interpolated arguments.
double LegacyMehr(double Te, double nO2p, double ne) {
    double production_rate=0.0;
    if (Te<=1200.0) {production_rate=1.95E-7*pow(300/Te,0.7)*(nO2p/1.0e6)*(ne/1.0e6);}
    else if (Te>1200.0) {production_rate=7.39E-8*pow(1200/Te,0.56)*(nO2p/1.0e6)*(ne/1.0e6);}
    return production_rate*1.0e6;
}
double LegacyRosen(double Te, double nCOp, double tE) {
    double production_rate=0.0;
    production_rate=2.75E-7*pow(300/Te,0.55)*(nCOp/1.0E6)*(tE/1.0E6);
    return production_rate*1.0e6;
}
// The new production expressions (O/Oxygen.cpp, C/Recombination.cpp).
double NewO(const Law& law, double Te, double nO2p, double ne) {
    double production_rate=0.0;
    if (std::isnan(Te)) return 0.0;
    production_rate=law.Evaluate(Te)*(nO2p/1.0e6)*(ne/1.0e6);
    return production_rate*1.0e6;
}
double NewC(const Law& law, double Te, double nCOp, double tE) {
    double production_rate=0.0;
    production_rate=law.Evaluate(Te)*(nCOp/1.0E6)*(tE/1.0E6);
    return production_rate*1.0e6;
}

std::vector<double> Temperatures() {
    std::vector<double> t;
    for (int i = 0; i <= 20000; ++i) t.push_back(50.0*std::pow(400.0, i/20000.0));  // 50 K .. 20000 K
    for (double edge : {300.0, 1200.0}) {
        t.push_back(edge);
        t.push_back(std::nextafter(edge, 0.0));
        t.push_back(std::nextafter(edge, 1e9));
    }
    t.push_back(HUGE_VAL);
    return t;
}

// Resolve one case of a species block, as srcMars/Runtime.cpp does.
Block Resolve(const std::string& text, const std::string& caseName) {
    AMPS::Input::Document doc;
    auto status = AMPS::Input::ParseText(text, "fixture.in", ".", &doc);
    if (!status.ok()) throw std::runtime_error(status.message);
    Block selected;
    status = AMPS::Input::ResolveCase(*doc.root.FindBlock("species"), caseName, &selected);
    if (!status.ok()) throw std::runtime_error(status.message);
    return selected;
}

std::string SelectError(const std::string& text, Reaction reaction) {
    try {
        Select(Resolve(text, "c"), reaction);
    } catch (const std::exception& error) {
        return error.what();
    }
    return {};
}

void ExpectError(const std::string& name, const std::string& text, const std::string& fragment,
                 Reaction reaction = Reaction::O2pElectron) {
    const auto message = SelectError(text, reaction);
    Report(!message.empty() && message.find(fragment) != std::string::npos, "input rejects " + name,
           message.empty() ? "accepted" : message);
}

std::string Case(const std::string& caseBody, const std::string& speciesBody = {}) {
    return "#begin species: O\n" + speciesBody + "  #begin case: c\n" + caseBody + "  #end case\n#end species\n";
}

const std::string MehrClone =
    "  #begin rate_coefficient: mehr-copy\n"
    "    coefficient_cm3_s = 1.95E-7, 7.39E-8\n"
    "    reference_temperature_k = 300, 1200\n"
    "    exponent = 0.7, 0.56\n"
    "    upper_temperature_k = 1200, inf\n"
    "    reference = typed from Mehr and Biondi [1969] as in the library\n"
    "  #end rate_coefficient\n";

void SelfTest() {
    const Law& mehr = *FindLibraryLaw(Reaction::O2pElectron, "Mehr");
    const Law& rosen = *FindLibraryLaw(Reaction::COpElectron, "Rosen");
    const double densities[] = {3.0e7, 6.5268e10, 2.0e11, 1.0e12};
    long compared = 0, mismatched = 0;
    for (double Te : Temperatures())
        for (double n1 : densities)
            for (double n2 : densities) {
                compared += 2;
                mismatched += !SameBits(NewO(mehr, Te, n1, n2), LegacyMehr(Te, n1, n2));
                mismatched += !SameBits(NewC(rosen, Te, n1, n2), LegacyRosen(Te, n1, n2));
            }
    Report(mismatched == 0, "library Mehr and Rosen reproduce the removed expressions bit for bit",
           std::to_string(compared) + " evaluations, " + std::to_string(mismatched) + " differ");
    Report(NewO(mehr, std::nan(""), 1e11, 1e11) == 0.0, "NaN electron temperature keeps the legacy zero O rate");

    // A user block that restates Mehr-Biondi selects the same numbers.
    const Law clone = Select(Resolve(Case("    rate_model = mehr-copy\n", MehrClone), "c"), Reaction::O2pElectron);
    mismatched = 0;
    for (double Te : Temperatures()) mismatched += !SameBits(clone.Evaluate(Te), mehr.Evaluate(Te));
    Report(clone.user && mismatched == 0, "user block equal to Mehr evaluates bit for bit like the library");

    // Selection: library names per reaction, species-level user law inherited by the case.
    Report(Select(Resolve(Case("    rate_model = Hodges\n"), "c"), Reaction::O2pElectron).name == "Hodges",
           "rate_model selects a library law");
    Report(Select(Resolve(Case("    rate_model = Cloutier\n"), "c"), Reaction::COpElectron).name == "Cloutier",
           "rate_model selects a CO+ library law");

    // One segment without bounds, with an activation temperature.
    const Law kooij = Select(Resolve(Case(
        "    rate_model = fit\n"
        "    #begin rate_coefficient: fit\n"
        "      coefficient_cm3_s = 2.0E-7\n"
        "      reference_temperature_k = 300\n"
        "      exponent = 0.6\n"
        "      activation_temperature_k = 50\n"
        "    #end rate_coefficient\n"), "c"), Reaction::O2pElectron);
    const double expected = 2.0E-7*std::pow(300.0/800.0, 0.6)*std::exp(-50.0/800.0);
    char detail[64];
    std::snprintf(detail, sizeof(detail), "alpha(800 K) = %.17g cm^3/s", kooij.Evaluate(800.0));
    Report(std::fabs(kooij.Evaluate(800.0)/expected - 1.0) < 1e-15, "activation temperature term", detail);

    ExpectError("a missing rate_model", Case("    reaction = o2p-electron-recombination\n"), "missing rate_model");
    ExpectError("an unknown name and lists the choices", Case("    rate_model = Mehr-Biondi\n", MehrClone),
                "library: Mehr, Hodges, Peverall; user-defined: mehr-copy");
    ExpectError("a CO+ law for O2+", Case("    rate_model = Rosen\n"), "unknown rate_model 'Rosen'");
    ExpectError("a user block named like a library law",
                Case("    rate_model = Mehr\n    #begin rate_coefficient: Mehr\n      coefficient_cm3_s = 1e-7\n"
                     "      reference_temperature_k = 300\n      exponent = 0.5\n    #end rate_coefficient\n"),
                "is a library rate coefficient");
    ExpectError("unequal list lengths",
                Case("    rate_model = u\n    #begin rate_coefficient: u\n      coefficient_cm3_s = 1e-7, 2e-7\n"
                     "      reference_temperature_k = 300\n      exponent = 0.5, 0.6\n"
                     "      upper_temperature_k = 1000, inf\n    #end rate_coefficient\n"),
                "one value per segment");
    ExpectError("several segments without bounds",
                Case("    rate_model = u\n    #begin rate_coefficient: u\n      coefficient_cm3_s = 1e-7, 2e-7\n"
                     "      reference_temperature_k = 300, 300\n      exponent = 0.5, 0.6\n    #end rate_coefficient\n"),
                "upper_temperature_k is required");
    ExpectError("decreasing bounds",
                Case("    rate_model = u\n    #begin rate_coefficient: u\n      coefficient_cm3_s = 1e-7, 2e-7, 3e-7\n"
                     "      reference_temperature_k = 300, 300, 300\n      exponent = 0.5, 0.6, 0.7\n"
                     "      upper_temperature_k = 1000, 500, inf\n    #end rate_coefficient\n"),
                "segment 2: upper_temperature_k must increase");
    ExpectError("a finite last bound",
                Case("    rate_model = u\n    #begin rate_coefficient: u\n      coefficient_cm3_s = 1e-7\n"
                     "      reference_temperature_k = 300\n      exponent = 0.5\n      upper_temperature_k = 5000\n"
                     "    #end rate_coefficient\n"),
                "end with inf");
    ExpectError("a negative coefficient",
                Case("    rate_model = u\n    #begin rate_coefficient: u\n      coefficient_cm3_s = -1e-7\n"
                     "      reference_temperature_k = 300\n      exponent = 0.5\n    #end rate_coefficient\n"),
                "coefficient_cm3_s must be finite and positive");
    ExpectError("inf as a coefficient",
                Case("    rate_model = u\n    #begin rate_coefficient: u\n      coefficient_cm3_s = inf\n"
                     "      reference_temperature_k = 300\n      exponent = 0.5\n    #end rate_coefficient\n"),
                "is not a finite number");
    ExpectError("a misspelt key",
                Case("    rate_model = u\n    #begin rate_coefficient: u\n      coefficient_cm3_s = 1e-7\n"
                     "      reference_temperature_K = 300\n      exponent = 0.5\n    #end rate_coefficient\n"),
                "unsupported key reference_temperature_K");
    ExpectError("an invalid block the case does not select",
                Case("    rate_model = Mehr\n",
                     "  #begin rate_coefficient: unused\n    coefficient_cm3_s = 1e-7\n  #end rate_coefficient\n"),
                "missing reference_temperature_k");

    std::printf("Describe: %s\n", Describe(mehr, Reaction::O2pElectron).c_str());
    std::printf("Describe: %s\n", Describe(kooij, Reaction::O2pElectron).c_str());
}

void Values() {
    const double temperatures[] = {100.0, 300.0, 500.0, 1000.0, 1200.0, 1500.0, 2000.0, 3000.0, 5000.0};
    for (Reaction reaction : {Reaction::O2pElectron, Reaction::COpElectron}) {
        std::string names = LibraryNames(reaction) + ",";
        for (std::size_t start = 0, comma; (comma = names.find(',', start)) != std::string::npos; start = comma + 1) {
            std::string name = names.substr(start, comma - start);
            if (name[0] == ' ') name.erase(0, 1);
            const Law& law = *FindLibraryLaw(reaction, name);
            for (double Te : temperatures) std::printf("%s %.17g %.17g\n", name.c_str(), Te, law.Evaluate(Te));
        }
    }
}
}  // namespace

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "";
    try {
        if (mode == "values") Values();
        else if (mode == "selftest") SelfTest();
        else {
            std::fprintf(stderr, "usage: %s values|selftest\n", argv[0]);
            return 2;
        }
    } catch (const std::exception& error) {
        std::printf("ERROR %s\n", error.what());
        return 1;
    }
    return failures ? 1 : 0;
}
