#include "Mars.h"
#include "input/amps_input.h"
#include "input/amps_input_digest.h"

#include <climits>
#include <fstream>
#include <stdexcept>

namespace newMars {
namespace {
using AMPS::Input::Block;
ReplaySettings settings;

// The shared AMPS parser checks the document grammar. Each Mars owner also
// checks its vocabulary so an unused or misspelt physics option fails early.
void RequireKeys(const Block& block, std::initializer_list<std::string_view> keys,
                 std::initializer_list<std::string_view> children = {}) {
    for (const auto& entry : block.assignments)
        if (std::find(keys.begin(), keys.end(), entry.key) == keys.end())
            throw std::runtime_error(block.Label() + ": unsupported key " + entry.key);
    for (const auto& child : block.blocks)
        if (std::find(children.begin(), children.end(), child.kind) == children.end())
            throw std::runtime_error(block.Label() + ": unsupported block " + child.Label());
}

const Block& Child(const Block& parent, const char* kind, const char* name = "") {
    const auto* block = parent.FindBlock(kind, name);
    if (!block) throw std::runtime_error(std::string("Missing Mars input block ") + kind + " " + name);
    return *block;
}

std::string Value(const Block& block, const char* key) {
    const auto* entry = block.Find(key);
    if (!entry || entry->value.empty()) throw std::runtime_error(block.Label() + ": missing " + key);
    return entry->value;
}

void Is(const Block& block, const char* key, const std::string& expected) {
    if (Value(block, key) != expected)
        throw std::runtime_error(block.Label() + ": expected " + key + " = " + expected);
}

double Number(const Block& block, const char* key) {
    const auto text = Value(block, key);
    std::size_t end = 0;
    double n = std::stod(text, &end);
    if (end != text.size() || !std::isfinite(n)) throw std::runtime_error(std::string("Invalid ") + key);
    return n;
}

int PositiveInt(const Block& block, const char* key, int maximum) {
    const auto text = Value(block, key);
    std::size_t end = 0;
    long n = std::stol(text, &end);
    if (end != text.size() || n < 1 || n > maximum) throw std::runtime_error(std::string("Invalid ") + key);
    return static_cast<int>(n);
}

struct CarbonCase {
    const char* name;
    Carbon::Case id;
    const char* reaction;
    const char* atmosphere;
    const char* spectrum;
};

const CarbonCase CarbonCases[] = {
    {"pdco", Carbon::Case::PDCO, "co-photodissociation", "AEQMIN", "PDCO_freq"},
    {"pdco2", Carbon::Case::PDCO2, "co2-photodissociation", "AEQMAX", "PDCO2_freq"},
    {"pico", Carbon::Case::PICO, "co-dissociative-photoionization", "AEQMIN", "CO_PI_freq"},
    {"copdr", Carbon::Case::COpDR, "cop-electron-recombination", "PERMIN", nullptr},
    {"eidco2-permax-1561a", Carbon::Case::EID1561, "co2-electron-impact-dissociation", "PERMAX", "freq_data_PERMAX_1561A"},
    {"eidco2-permax-1657a", Carbon::Case::EID1657, "co2-electron-impact-dissociation", "PERMAX", "freq_data_PERMAX_1657A"}
};

std::string DataFile(const Block& environment, const std::string& name, const char* roles) {
    const auto& dataset = Child(environment, "dataset", name.c_str());
    RequireKeys(dataset, {"file", "sha256", "roles", "longitude_sign", "longitude_offset_deg",
                          "altitude_reference_radius_m", "wind_basis"});
    Is(dataset, "roles", roles);
    Is(dataset, "longitude_sign", "1");
    Is(dataset, "longitude_offset_deg", "0");
    // Native replay uses the original axes and altitude datum. Applying a
    // relative rotation or putting two data sets on one physical sphere
    // requires provider metadata and a separately qualified environment.
    if (Number(dataset, "altitude_reference_radius_m") != _RADIUS_(_TARGET_))
        throw std::runtime_error("Dataset altitude datum must match the legacy replay radius");
    const auto* field = dataset.Find("file");
    if (!field) throw std::runtime_error("Missing dataset file");
    std::filesystem::path path(field->value);
    // Resolve paths against the file that declared them, even when the
    // environment is included by a root input in another directory.
    if (path.is_relative()) path = std::filesystem::path(field->where.file).parent_path()/path;
    if (!std::filesystem::is_regular_file(path)) throw std::runtime_error("Missing atmosphere " + path.string());
    const auto hash = Value(dataset, "sha256");
    if (hash.size() != 64 || hash.find_first_not_of("0123456789abcdef") != std::string::npos)
        throw std::runtime_error("Expected lowercase hexadecimal SHA-256 for " + path.string());
    if (PIC::ThisThread == 0) {
        // Hash the exact native bytes once. All ranks subsequently verify
        // the same resolved input, including this declared asset digest.
        std::ifstream stream(path, std::ios::binary);
        if (!stream) throw std::runtime_error("Cannot open atmosphere " + path.string());
        std::string contents(std::istreambuf_iterator<char>{stream}, {});
        if (stream.bad() || AMPS::InputDigest::Sha256Hex(contents) != hash)
            throw std::runtime_error("Atmosphere SHA-256 mismatch for " + path.string());
    }
    return std::filesystem::absolute(path).lexically_normal().string();
}
}

const ReplaySettings& Settings() { return settings; }

bool Active(int species) {
    return species >= 0 && ((species == _O_SPEC_ && settings.oxygen) ||
                            (species == _C_SPEC_ && CarbonActive()));
}

void LoadSettings(int argc, char** argv) {
    if (argc == 1) {
        // Historical O-only Table runs use the compiled input deck.
        if (_O_SPEC_ < 0 || _C_SPEC_ >= 0)
            throw std::runtime_error("Use -i mars.in to select a case for a carbon-capable build");
        settings.oxygen = true;
        return;
    }
    if ((argc != 3 && (argc != 4 || std::string(argv[3]) != "--check-input")) ||
        std::string(argv[1]) != "-i")
        throw std::runtime_error("Usage: amps -i mars.in [--check-input]");

    using namespace AMPS::Input;
    Document doc;
    auto status = ParseFile(argv[2], &doc);
    if (!status.ok()) throw std::runtime_error(status.message);
    RequireKeys(doc.root, {}, {"run", "body", "mesh", "application"});
    if (doc.root.blocks.size() != 4) throw std::runtime_error("Expected one run, mesh, body, and application block");
    const Block& run = Child(doc.root, "run");
    RequireKeys(run, {"time_step_mode", "maximum_time_steps", "random_seed"});
    if (_SIMULATION_TIME_STEP_MODE_ != _SPECIES_DEPENDENT_LOCAL_TIME_STEP_)
        throw std::runtime_error("This executable lacks species-local time stepping");
    Is(run, "time_step_mode", "species-local");
    settings.steps = PositiveInt(run, "maximum_time_steps", INT_MAX);
    if (run.Find("random_seed")) {
        // rnd_seed assigns additional worker offsets internally. With b+r
        // those offsets collide with other ranks' thread-zero seeds in a
        // hybrid build, so this input contract is limited to MPI-only.
        if (_COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_)
            throw std::runtime_error("run.random_seed requires an MPI-only build");
        settings.seed = PositiveInt(run, "random_seed", INT_MAX - (PIC::nTotalThreads - 1)) + PIC::ThisThread;
    }
    const auto& body = Child(doc.root, "body", "mars");
    RequireKeys(body, {"radius_m"});
    if (Number(body, "radius_m") != _RADIUS_(_TARGET_))
        throw std::runtime_error("body: mars radius_m disagrees with the compiled radius " +
                                 std::to_string(_RADIUS_(_TARGET_)));
    const auto& mesh = Child(doc.root, "mesh");
    RequireKeys(mesh, {}, {"refinement"});
    if (mesh.blocks.size() != 1) throw std::runtime_error("Expected one Mars refinement shell");
    const auto& shell = Child(mesh, "refinement", "mars-radial-shell");
    RequireKeys(shell, {"inner_radius_m", "outer_radius_m", "target_cell_size_m",
                        "background_cell_size_body_radii"});
    Is(shell, "inner_radius_m", "3500000");
    Is(shell, "outer_radius_m", "3800000");
    Is(shell, "target_cell_size_m", "200000");
    Is(shell, "background_cell_size_body_radii", "10");
    const auto& app = Child(doc.root, "application", "mars");
    RequireKeys(app, {"active_species", "case.O", "case.C", "environment", "startup_maps"},
                {"species", "environment"});
    const auto active = Value(app, "active_species");
    if (active != "O" && active != "C")
        throw std::runtime_error("Physical joint Mars runs require a qualified environment and transport gates");
    const bool oxygen = active == "O";
    if ((oxygen ? _O_SPEC_ : _C_SPEC_) < 0) throw std::runtime_error("Requested species is not compiled");
    if (app.Find(oxygen ? "case.C" : "case.O")) throw std::runtime_error("Selector for an inactive species");
    const auto name = Value(app, oxygen ? "case.O" : "case.C");
    Block selected;
    status = ResolveCase(Child(app, "species", active.c_str()), name, &selected);
    if (!status.ok()) throw std::runtime_error(status.message);

    const auto environmentName = Value(app, "environment");
    const auto& environment = Child(app, "environment", environmentName.c_str());
    if (app.BlocksOfKind("environment").size() != 1)
        throw std::runtime_error("Expected one Mars environment");
    RequireKeys(environment, {"purpose", "frame", "collision_dataset", "collision_partner_law",
                             "partner_temperature_k", "partner_wind_m_s", "subsolar_latitude_deg",
                             "subsolar_longitude_deg"}, {"dataset", "loss_forcing"});
    Is(environment, "purpose", "legacy-replay");
    Is(environment, "collision_partner_law", "maxwellian");
    Is(environment, "partner_wind_m_s", "0,0,0");
    settings.partnerTemperature = Number(environment, "partner_temperature_k");
    settings.latitude = Number(environment, "subsolar_latitude_deg");
    settings.longitude = Number(environment, "subsolar_longitude_deg");
    if (settings.partnerTemperature != 179.0) throw std::runtime_error("Replay requires the 179 K collision bath");
    const auto diagnostics = Value(app, "startup_maps");
    if (diagnostics != "on" && diagnostics != "off") throw std::runtime_error("startup_maps must be on or off");
    settings.startupMaps = diagnostics == "on";
    settings.diagnostics = _PIC_NIGHTLY_TEST_MODE_ == _PIC_MODE_ON_;

    std::string dataset;
    if (oxygen) {
        RequireKeys(selected, {"reaction", "rate_model", "loss_model", "source_atmosphere"});
        Is(selected, "reaction", "o2p-electron-recombination");
        Is(selected, "rate_model", "Mehr");
        Is(selected, "loss_model", "hot-o-ionization");
        dataset = "PERMAX2";
        settings.oxygen = true;
        const auto& loss = Child(environment, "loss_forcing", "O");
        RequireKeys(loss, {"lifetime_selection", "solar_wind_profile", "bow_shock_frame",
                           "heliocentric_distance_au", "lifetime_solar_min_1au_s",
                           "lifetime_solar_max_1au_s", "ionopause_altitude_m"});
        Is(loss, "lifetime_selection", "arithmetic-mean");
        Is(loss, "solar_wind_profile", "legacy-o-1xeuv");
        Is(loss, "bow_shock_frame", "legacy-o-x-axis");
        settings.distance = Number(loss, "heliocentric_distance_au");
        settings.photoMin = Number(loss, "lifetime_solar_min_1au_s");
        settings.photoMax = Number(loss, "lifetime_solar_max_1au_s");
        settings.ionopause = Number(loss, "ionopause_altitude_m");
        if (_RADIUS_(_TARGET_) != 3396000 || settings.latitude != -24 || settings.longitude != 0 ||
            settings.distance != 1.381497 || settings.photoMin != 3.7e6 ||
            settings.photoMax != 1.7e6 || settings.ionopause != 350000)
            throw std::runtime_error("O environment does not match the historical replay constants");
    } else {
        RequireKeys(selected, {"reaction", "rate_model", "loss_model", "source_atmosphere",
                               "spectrum", "diagnostic_atmosphere"});
        const auto* choice = std::find_if(std::begin(CarbonCases), std::end(CarbonCases),
                                          [&](const auto& entry) { return name == entry.name; });
        if (choice == std::end(CarbonCases)) throw std::runtime_error("Unsupported carbon case " + name);
        settings.carbon = choice->id;
        dataset = choice->atmosphere;
        Is(selected, "reaction", choice->reaction);
        Is(selected, "loss_model", "off");
        if (choice->spectrum) Is(selected, "spectrum", choice->spectrum);
        else Is(selected, "rate_model", "Rosen");
        const bool eid = choice->id == Carbon::Case::EID1561 || choice->id == Carbon::Case::EID1657;
        if (_RADIUS_(_TARGET_) != 3388250 || settings.latitude != (eid ? -25.19 : 0) ||
            settings.longitude != 180) throw std::runtime_error("C environment does not match the historical replay constants");
        if (choice->id == Carbon::Case::PDCO2 && settings.startupMaps) {
            // The historical map loads PERMAX2 independently of the active
            // source and the neutral background, which both use AEQMAX.
            Is(selected, "diagnostic_atmosphere", "PERMAX2");
            settings.diagnostic = DataFile(environment, "PERMAX2", "diagnostic");
        }
    }
    Is(selected, "source_atmosphere", dataset);
    Is(environment, "collision_dataset", dataset);
    settings.atmosphere = DataFile(environment, dataset, oxygen ? "source.O,collisions" : "source.C,collisions");

    // Preserve the selected overlay and check that every rank resolved it identically.
    Document resolved = doc;
    auto* resolvedApp = &*std::find_if(resolved.root.blocks.begin(), resolved.root.blocks.end(),
                                       [](const Block& block) {return block.kind == "application" && block.name == "mars";});
    resolvedApp->blocks = {environment, selected};
    auto input = ToCanonicalText(resolved.root);
    auto digest = AMPS::InputDigest::Sha256Hex(input);
    char rankZero[65] = {};
    if (PIC::ThisThread == 0) std::copy(digest.begin(), digest.end(), rankZero);
    MPI_Bcast(rankZero, sizeof(rankZero), MPI_CHAR, 0, MPI_GLOBAL_COMMUNICATOR);
    if (digest != rankZero) throw std::runtime_error("Mars input digest differs between MPI ranks");
    if (PIC::ThisThread == 0) {
        std::ofstream out("mars.resolved.in");
        out << input;
        if (!out) throw std::runtime_error("Cannot write resolved Mars input");
        std::cout << "Mars replay " << active << "/" << name << " configuration SHA-256 " << digest << std::endl;
        for (const auto& entry : doc.sourceBytes)
            std::cout << "Mars input SHA-256 " << AMPS::InputDigest::Sha256Hex(entry.second)
                      << " " << entry.first << std::endl;
    }
}
}
