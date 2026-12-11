// Hot C library tables; the formats are described in Tables.h.
#include "Tables.h"

#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace newMars::Carbon {
namespace {
// One array of a table kind: its name, element type and, when fixed by the
// consuming code, its length (0 = any positive length).
struct ArraySpec {
    const char* name;
    bool single;        // true: float (binary32); false: double.
    std::size_t count;
};

struct KindSpec {
    const char* kind;
    std::vector<ArraySpec> arrays;
    std::vector<const char*> scalars; // Required scalar values.
};

// The schema of every table kind. A new kind is added here and documented in
// srcMars/README.md ("Adding a table kind"). Units are part of the names.
const std::vector<KindSpec>& Kinds() {
    static const std::vector<KindSpec> kinds = {
        // Photochemical spectrum: per-bin centre wavelength, bin-integrated
        // frequency per parent molecule and total excess energy; the declared
        // total must equal the bin sum to 1e-12 relative.
        {"photon-spectrum", {{"wavelength_nm", false, 0}, {"frequency_s-1", false, 0},
                             {"excess_energy_eV", false, 0}}, {"total_frequency_s-1"}},
        // Electron-impact dissociation of CO2 on the handoff grid: 80
        // altitudes, 18 solar zenith angles, 200 energy bins.
        {"eid-spectrum", {{"alt_centers_km", false, 80}, {"sza_centers_deg", false, 18},
                          {"e_centers", true, 200}, {"delta_e", true, 200}, {"excess_e", true, 200},
                          {"freq_flat", true, 80*18*200}}, {}},
        // C-O elastic scattering (Bop & Gacesa grid): 77 energies, 1801 angles.
        {"dcs-c-o", {{"energy_eV", false, 77}, {"angle_deg", false, 1801}, {"tcs_m2", false, 77},
                     {"dcs_m2_sr", false, 77*1801}}, {}},
        // C-CO2 elastic scattering: 41 energies (fixed by the class), any
        // number of angles, DCS angle-major.
        {"dcs-c-co2", {{"energy_eV", false, 41}, {"angle_deg", false, 0}, {"dcs", false, 0}}, {}},
    };
    return kinds;
}

const KindSpec& Spec(const std::string& kind) {
    for (const auto& spec : Kinds())
        if (kind == spec.kind) return spec;
    throw std::runtime_error("unknown table kind '" + kind + "' (" + TableKindNames() + ")");
}

// Descriptive keys allowed in an inline table besides its arrays and scalars.
const char* const InlineNotes[] = {"source", "reference", "units", "note"};

[[noreturn]] void Fail(const std::string& where, const std::string& message) {
    throw std::runtime_error(where + ": " + message);
}

std::string Trim(const std::string& text) {
    const auto first = text.find_first_not_of(" \t\r");
    if (first == std::string::npos) return "";
    return text.substr(first, text.find_last_not_of(" \t\r") - first + 1);
}

// Convert one C numeric literal with the compiler's rounding. A float
// literal is rounded once to float; an unsuffixed literal is rounded to
// double, then (for float arrays) converted to float, as an initializer does.
// Gradual underflow is accepted as in C; non-finite values are rejected.
template <typename T>
T Literal(const std::string& token, const std::string& where) {
    const bool single = !token.empty() && (token.back() == 'f' || token.back() == 'F');
    const std::string digits = single ? token.substr(0, token.size() - 1) : token;
    char* end = nullptr;
    errno = 0;
    T value;
    if (single) value = static_cast<T>(std::strtof(digits.c_str(), &end));
    else value = static_cast<T>(std::strtod(digits.c_str(), &end));
    if (digits.empty() || end != digits.c_str() + digits.size() || !std::isfinite(value))
        Fail(where, "invalid numeric literal '" + token + "'");
    return value;
}

// Split an inline value list on commas and blanks.
std::vector<std::string> Tokens(const std::string& text) {
    std::vector<std::string> tokens;
    std::string token;
    for (char c : text + " ") {
        if (c == ',' || c == ' ' || c == '\t') {
            if (!token.empty()) tokens.push_back(token);
            token.clear();
        } else token += c;
    }
    return tokens;
}

// Checks shared by file and inline tables, after all values are read.
void Validate(Table& table, const KindSpec& spec) {
    for (const auto& array : spec.arrays) {
        const std::size_t have = array.single ? table.Floats(array.name).size() : table.Doubles(array.name).size();
        if (have == 0 || (array.count && have != array.count))
            Fail(table.origin, "array '" + std::string(array.name) + "' has " + std::to_string(have) +
                               " values, expected " + (array.count ? std::to_string(array.count) : "at least 1"));
    }
    for (const char* scalar : spec.scalars) table.Number(scalar);

    if (table.kind == "photon-spectrum") {
        const auto& frequency = table.Doubles("frequency_s-1");
        const std::size_t bins = table.Doubles("wavelength_nm").size();
        if (frequency.size() != bins || table.Doubles("excess_energy_eV").size() != bins)
            Fail(table.origin, "photon-spectrum arrays must have equal lengths");
        // The source rate uses the declared total and the energy sampler the
        // bins; a table whose two disagree would be inconsistent. The sum is
        // taken in bin order, as the cumulative distribution is built.
        double sum = 0.0;
        for (double value : frequency) {
            if (value < 0.0) Fail(table.origin, "negative frequency_s-1");
            sum += value;
        }
        const double total = table.Number("total_frequency_s-1");
        if (!(total > 0.0) || std::fabs(sum - total) > 1e-12*total)
            Fail(table.origin, "total_frequency_s-1 differs from the bin sum by more than 1e-12 relative");
    }
    if (table.kind == "dcs-c-co2") {
        const auto angles = table.Doubles("angle_deg").size();
        if (table.Doubles("dcs").size() != angles*41)
            Fail(table.origin, "dcs must hold 41 values per angle (angle-major)");
    }
}

Table ReadFile(const TableSource& source, const KindSpec& spec) {
    std::ifstream in(source.path);
    if (!in) Fail(source.path, "cannot open table");
    Table table;
    table.name = source.name;
    table.origin = source.path;
    std::string line;
    const ArraySpec* array = nullptr;
    std::size_t expected = 0, have = 0;
    int number = 0;
    auto where = [&]() { return source.path + ":" + std::to_string(number); };
    // The metadata header precedes the arrays. Check the format and the kind
    // there, so a file of another kind is reported as such, not by the first
    // array name the declared kind does not know.
    bool headerChecked = false;
    auto checkHeader = [&]() {
        if (headerChecked) return;
        headerChecked = true;
        if (table.Meta("format") != "1") Fail(source.path, "unsupported table format " + table.Meta("format"));
        if (table.Meta("kind") != spec.kind)
            Fail(source.path, "file holds kind '" + table.Meta("kind") + "', the input declares '" + spec.kind + "'");
    };
    auto finish = [&]() {
        if (array && have != expected)
            Fail(where(), "array '" + std::string(array->name) + "' has " + std::to_string(have) +
                          " values, declared " + std::to_string(expected));
        array = nullptr;
    };
    while (std::getline(in, line)) {
        ++number;
        const auto text = Trim(line);
        if (text.empty()) continue;
        if (text[0] == '#') {
            const auto equals = text.find(" = ");
            if (equals != std::string::npos) {
                const auto key = Trim(text.substr(1, equals - 1));
                if (!table.meta.emplace(key, Trim(text.substr(equals + 3))).second)
                    Fail(where(), "duplicate metadata '" + key + "'");
            }
            continue;
        }
        if (text.rfind("@array", 0) == 0) {
            checkHeader();
            finish();
            std::istringstream header(text.substr(6));
            std::string name, type;
            long long count = -1;
            if (!(header >> name >> type >> count) || count <= 0 || !(header >> std::ws).eof())
                Fail(where(), "expected '@array NAME TYPE COUNT'");
            for (const auto& candidate : spec.arrays)
                if (name == candidate.name) array = &candidate;
            if (!array) Fail(where(), "array '" + name + "' is not part of kind " + spec.kind);
            if (type != (array->single ? "float" : "double"))
                Fail(where(), "array '" + name + "' must be " + (array->single ? "float" : "double"));
            if (table.doubles.count(name) || table.floats.count(name)) Fail(where(), "duplicate array '" + name + "'");
            expected = static_cast<std::size_t>(count);
            have = 0;
            if (array->single) table.floats[name].reserve(expected);
            else table.doubles[name].reserve(expected);
            continue;
        }
        if (!array) Fail(where(), "values before the first @array");
        std::istringstream values(text);
        std::string token;
        while (values >> token) {
            if (++have > expected) Fail(where(), "array '" + std::string(array->name) + "' has more than " +
                                                 std::to_string(expected) + " values");
            if (array->single) table.floats[array->name].push_back(Literal<float>(token, where()));
            else table.doubles[array->name].push_back(Literal<double>(token, where()));
        }
    }
    if (in.bad()) Fail(source.path, "read error");
    finish();
    checkHeader(); // also for a file without arrays
    return table;
}

Table ReadInline(const TableSource& source, const KindSpec& spec) {
    Table table;
    table.name = source.name;
    table.origin = "input table " + source.name + " at " + source.location;
    for (const auto& [key, value] : source.values) {
        const ArraySpec* array = nullptr;
        for (const auto& candidate : spec.arrays)
            if (key == candidate.name) array = &candidate;
        if (!array) {
            table.meta[key] = value;
            continue;
        }
        for (const auto& token : Tokens(value)) {
            if (array->single) table.floats[array->name].push_back(Literal<float>(token, table.origin + " (" + key + ")"));
            else table.doubles[array->name].push_back(Literal<double>(token, table.origin + " (" + key + ")"));
        }
    }
    return table;
}
}

const std::string& Table::Meta(const std::string& key) const {
    const auto found = meta.find(key);
    if (found == meta.end()) Fail(origin, "missing '" + key + "'");
    return found->second;
}

double Table::Number(const std::string& key) const {
    return Literal<double>(Meta(key), origin + " (" + key + ")");
}

const std::vector<double>& Table::Doubles(const std::string& name, std::size_t count) const {
    const auto found = doubles.find(name);
    if (found == doubles.end()) Fail(origin, "missing array '" + name + "'");
    if (count && found->second.size() != count)
        Fail(origin, "array '" + name + "' has " + std::to_string(found->second.size()) + " values, expected " +
                     std::to_string(count));
    return found->second;
}

const std::vector<float>& Table::Floats(const std::string& name, std::size_t count) const {
    const auto found = floats.find(name);
    if (found == floats.end()) Fail(origin, "missing array '" + name + "'");
    if (count && found->second.size() != count)
        Fail(origin, "array '" + name + "' has " + std::to_string(found->second.size()) + " values, expected " +
                     std::to_string(count));
    return found->second;
}

bool KnownTableKind(const std::string& kind) {
    for (const auto& spec : Kinds())
        if (kind == spec.kind) return true;
    return false;
}

std::string TableKindNames() {
    std::string names;
    for (const auto& spec : Kinds()) names += (names.empty() ? "" : ", ") + std::string(spec.kind);
    return names;
}

std::vector<std::string> InlineTableKeys(const std::string& kind) {
    const auto& spec = Spec(kind);
    std::vector<std::string> keys;
    for (const auto& array : spec.arrays) keys.push_back(array.name);
    for (const char* scalar : spec.scalars) keys.push_back(scalar);
    for (const char* note : InlineNotes) keys.push_back(note);
    return keys;
}

Table LoadTable(const TableSource& source) {
    const auto& spec = Spec(source.kind);
    Table table = source.path.empty() ? ReadInline(source, spec) : ReadFile(source, spec);
    table.kind = spec.kind;
    Validate(table, spec);
    return table;
}
}
