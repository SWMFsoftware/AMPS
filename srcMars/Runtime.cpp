#include "Mars.h"
#include "input/amps_input.h"
#include "input/amps_input_digest.h"

#include <cctype>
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

std::string VerifiedFile(const Block& block, const std::filesystem::path& dataRoot, const char* what) {
    const auto* field = block.Find("file");
    if (!field || field->value.empty()) throw std::runtime_error(block.Label() + ": missing file");
    std::filesystem::path path(field->value);
    // A custom included file keeps its declaration-relative path unless
    // the application explicitly sets a common data root.
    if (path.is_relative()) {
        const auto base = dataRoot.empty() ? std::filesystem::path(field->where.file).parent_path() : dataRoot;
        path = base/path;
    }
    if (!std::filesystem::is_regular_file(path)) throw std::runtime_error(std::string("Missing ") + what + " " + path.string());
    const auto hash = Value(block, "sha256");
    if (hash.size() != 64 || hash.find_first_not_of("0123456789abcdef") != std::string::npos)
        throw std::runtime_error("Expected lowercase hexadecimal SHA-256 for " + path.string());
    if (PIC::ThisThread == 0) {
        // Hash the exact bytes once. All ranks subsequently verify the same
        // resolved input, including this declared digest.
        std::ifstream stream(path, std::ios::binary);
        if (!stream) throw std::runtime_error(std::string("Cannot open ") + what + " " + path.string());
        std::string contents(std::istreambuf_iterator<char>{stream}, {});
        if (stream.bad() || AMPS::InputDigest::Sha256Hex(contents) != hash) {
            std::string label = what;
            label[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(label[0])));
            throw std::runtime_error(label + " SHA-256 mismatch for " + path.string());
        }
    }
    return std::filesystem::absolute(path).lexically_normal().string();
}


// data_root selects the directory against which relative dataset names are
// resolved:
//   model-data-path  PIC::UserModelInputDataPath, compiled in by
//                    ./Config.pl -model-data-path=DIR (MODELINPUTDATA);
//   checkout         the AMPS checkout above the input file, so the packaged
//                    decks work from input/test or from Config.pl's copy;
//   an absolute directory, as snapshots may name.
// When a custom deck omits this key, paths remain relative to their owner.
std::filesystem::path DataRoot(const Block& app, const std::filesystem::path& inputFile) {
    if (!app.Find("data_root")) return {};
    const auto root = Value(app, "data_root");
    if (root == "model-data-path") {
        const std::filesystem::path path(PIC::UserModelInputDataPath);
        if (!path.is_absolute() || !std::filesystem::is_directory(path))
            throw std::runtime_error("data_root = model-data-path: '" + path.string() +
                                     "' is not a directory; configure with ./Config.pl -model-data-path=DIR");
        return path.lexically_normal();
    }
    if (root == "checkout") {
        auto directory = std::filesystem::absolute(inputFile).lexically_normal().parent_path();
        for (;;) {
            if (std::filesystem::is_regular_file(directory/"Config.pl") &&
                std::filesystem::is_directory(directory/"srcMars")) return directory;
            const auto parent = directory.parent_path();
            if (parent == directory) break;
            directory = parent;
        }
        throw std::runtime_error("data_root = checkout requires a Mars input inside an AMPS checkout");
    }
    if (!std::filesystem::path(root).is_absolute() || !std::filesystem::is_directory(root))
        throw std::runtime_error("data_root must be model-data-path, checkout or an existing absolute directory");
    return root;
}

// Resolve block's `file` against the data root (or, without one, against
// the declaring file), check its declared SHA-256 on rank 0 and return the
// absolute path. All ranks later agree on the resolved input, hash included.
std::string VerifiedFile(const Block& block, const std::filesystem::path& dataRoot, const char* what);

std::string DataFile(const Block& environment, const std::string& name, const char* roles,
                     const std::filesystem::path& dataRoot) {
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
    return VerifiedFile(dataset, dataRoot, "atmosphere");
}

std::string HashText(const Block& block) {
    const auto hash = Value(block, "sha256");
    if (hash.size() != 64 || hash.find_first_not_of("0123456789abcdef") != std::string::npos)
        throw std::runtime_error(block.Label() + ": expected lowercase hexadecimal SHA-256");
    return hash;
}

// Check the keys of every declared Hot C table block without opening any
// file, so a table no case uses may be absent from the data path. A table is
// either a file (kind, file, sha256) or inline (kind plus the kind's arrays
// and scalars; see C/Tables.h).
void CheckTables(const Block& selected) {
    for (const auto* table : selected.BlocksOfKind("table")) {
        if (!table->blocks.empty()) throw std::runtime_error(table->Label() + ": a table holds no blocks");
        const auto kind = Value(*table, "kind");
        if (!Carbon::KnownTableKind(kind))
            throw std::runtime_error(table->Label() + ": unknown kind '" + kind + "' (" + Carbon::TableKindNames() + ")");
        if (table->Find("file")) {
            RequireKeys(*table, {"kind", "file", "sha256"});
            HashText(*table);
            continue;
        }
        if (table->Find("sha256")) throw std::runtime_error(table->Label() + ": sha256 applies to a table file");
        const auto allowed = Carbon::InlineTableKeys(kind);
        for (const auto& entry : table->assignments)
            if (entry.key != "kind" && std::find(allowed.begin(), allowed.end(), entry.key) == allowed.end())
                throw std::runtime_error(entry.where.Prefix() + table->Label() + ": key " + entry.key +
                                         " is not part of an inline " + kind + " table");
    }
}

// Resolve the table block named by `role`, check its kind and return it,
// with a file table's bytes verified. Inline tables are parsed here, so a
// malformed one fails the input check before any mesh work.
Carbon::TableSource TableFor(const Block& selected, const char* role, const char* kind,
                             const std::filesystem::path& dataRoot) {
    const auto name = Value(selected, role);
    const auto* table = selected.FindBlock("table", name);
    if (!table) throw std::runtime_error(selected.Label() + ": " + role + " = " + name +
                                         " names no #begin table: " + name + " block");
    if (Value(*table, "kind") != kind)
        throw std::runtime_error(table->Label() + ": " + role + " needs a table of kind " + kind +
                                 ", not " + Value(*table, "kind"));
    Carbon::TableSource source;
    source.name = name;
    source.kind = kind;
    source.location = table->begin.file + ":" + std::to_string(table->begin.line);
    if (table->Find("file")) source.path = VerifiedFile(*table, dataRoot, "table");
    else {
        for (const auto& entry : table->assignments)
            if (entry.key != "kind") source.values.emplace_back(entry.key, entry.value);
        Carbon::LoadTable(source);
    }
    return source;
}
}

const ReplaySettings& Settings() { return settings; }

bool Active(int species) {
    return species >= 0 && ((species == _O_SPEC_ && settings.oxygen) ||
                            (species == _C_SPEC_ && CarbonActive()));
}

bool LoadSettings(int argc, char** argv) {
    const char* usage = "Usage: amps -i FILE.in -case NAME [--check-input] [--source-cache DIR]";
    if (argc == 1) {
        // Historical O-only Table runs use the compiled input deck.
        if (_O_SPEC_ < 0 || _C_SPEC_ >= 0)
            throw std::runtime_error(usage);
        settings.oxygen = true;
        settings.recombination = *RateCoefficient::FindLibraryLaw(RateCoefficient::Reaction::O2pElectron, "Mehr");
        return false;
    }
    std::string filename, name;
    bool checkInput = false;
    for (int i=1; i<argc; ++i) {
        const std::string_view option = argv[i];
        if (option == "--check-input" && !checkInput) {
            checkInput = true;
            continue;
        }
        if (i+1 < argc && argv[i+1][0] != '-') {
            if (option == "-i" && filename.empty()) {
                filename = argv[++i];
                continue;
            }
            if (option == "-case" && name.empty()) {
                name = argv[++i];
                continue;
            }
            if (option == "--source-cache" && settings.sourceCacheDirectory.empty()) {
                // This is an output location for reusable initialization
                // data. It does not belong to the resolved physical deck.
                settings.sourceCacheDirectory=std::filesystem::absolute(argv[++i]).lexically_normal().string();
                continue;
            }
        }
        throw std::runtime_error(usage);
    }
    if (filename.empty()) throw std::runtime_error(usage);
    if (name.empty()) throw std::runtime_error("Specify the Mars reaction with -case NAME");

    using namespace AMPS::Input;
    Document doc;
    auto status = ParseFile(filename, &doc);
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
    RequireKeys(app, {"active_species", "data_root", "startup_maps", "source_balance"}, {"species", "environment"});
    const auto active = Value(app, "active_species");
    if (active != "O" && active != "C")
        throw std::runtime_error("Physical joint Mars runs require a qualified environment and transport gates");
    const bool oxygen = active == "O";
    if ((oxygen ? _O_SPEC_ : _C_SPEC_) < 0) throw std::runtime_error("Requested species is not compiled");
    if (app.BlocksOfKind("species").size() != 1)
        throw std::runtime_error("Expected one Mars species per runtime input");
    Block selected;
    status = ResolveCase(Child(app, "species", active.c_str()), name, &selected);
    if (!status.ok()) throw std::runtime_error(status.message);

    // The chemical case owns the environment choice. Different cases can
    // share one forcing state, and unused datasets need not be installed.
    const auto environmentName = Value(selected, "environment");
    const auto& environment = Child(app, "environment", environmentName.c_str());
    const auto dataRoot = DataRoot(app, filename);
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
    // startup_maps: off; on (full historical maps); first-layer (the same
    // maps, with the PDCO2 map limited to its first altitude layer, 135 km).
    const auto diagnostics = Value(app, "startup_maps");
    if (diagnostics != "on" && diagnostics != "off" && diagnostics != "first-layer")
        throw std::runtime_error("startup_maps must be on, off or first-layer");
    settings.startupMaps = diagnostics != "off";
    settings.startupMapLayers = diagnostics == "first-layer" ? 1 : 500;
    // source_balance (optional, default cyclic): distribute the initial cell
    // source integration over all ranks (SourceBalance.cpp); off keeps the
    // owner-computes path. Both give bitwise-equal cell sources.
    const auto* balance = app.Find("source_balance");
    if (balance && balance->value != "cyclic" && balance->value != "off")
        throw std::runtime_error(balance->where.Prefix() + "source_balance must be cyclic or off");
    settings.sourceBalance = !balance || balance->value == "cyclic";
    settings.diagnostics = _PIC_NIGHTLY_TEST_MODE_ == _PIC_MODE_ON_;

    std::string dataset;
    if (oxygen) {
        RequireKeys(selected, {"reaction", "rate_model", "loss_model", "source_atmosphere", "environment"},
                    {"rate_coefficient"});
        Is(selected, "reaction", "o2p-electron-recombination");
        settings.recombination = RateCoefficient::Select(selected, RateCoefficient::Reaction::O2pElectron);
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
        // A case is assembled from the Hot C library: the reaction model,
        // the tables it needs and the shared collision tables. Species-level
        // keys and table blocks are inherited by every case.
        RequireKeys(selected, {"reaction", "rate_model", "loss_model", "source_atmosphere", "environment",
                               "spectrum", "diagnostic_atmosphere", "collision_o", "collision_co2"},
                    {"rate_coefficient", "table"});
        const auto reactionName = Value(selected, "reaction");
        const auto* reaction = Carbon::FindReaction(reactionName);
        if (!reaction)
            throw std::runtime_error(selected.Label() + ": unknown reaction '" + reactionName +
                                     "' (library: " + Carbon::ReactionNames() + ")");
        settings.carbon = reaction->id;
        dataset = Value(selected, "source_atmosphere");
        Is(selected, "loss_model", "off");
        CheckTables(selected);
        if (reaction->tableKind) {
            settings.spectrum = TableFor(selected, "spectrum", reaction->tableKind, dataRoot);
            // Shared user laws are still validated; a photon or EID case has
            // no rate coefficient to select.
            RateCoefficient::UserLaws(selected);
            if (selected.Find("rate_model"))
                throw std::runtime_error(selected.Label() + ": rate_model applies only to recombination cases");
        } else {
            if (selected.Find("spectrum"))
                throw std::runtime_error(selected.Label() + ": spectrum does not apply to " + reactionName);
            settings.recombination = RateCoefficient::Select(selected, RateCoefficient::Reaction::COpElectron);
        }
        settings.collisionO = TableFor(selected, "collision_o", Carbon::CollisionTableKindO, dataRoot);
        settings.collisionCO2 = TableFor(selected, "collision_co2", Carbon::CollisionTableKindCO2, dataRoot);
        // The Carbon build compiles the 3388.25 km body of the handoff runs.
        if (_RADIUS_(_TARGET_) != 3388250) throw std::runtime_error("Hot C requires the 3388250 m Carbon build");
        if (reaction->id == Carbon::Reaction::PhotodissociationCO2 && settings.startupMaps) {
            // The historical map loads its own atmosphere, independently of
            // the active source and the neutral background.
            settings.diagnostic = DataFile(environment, Value(selected, "diagnostic_atmosphere"), "diagnostic", dataRoot);
        }
        // --check-input also parses the selected table files, so a file of
        // the wrong kind, shape or total fails here; a run parses them in
        // Carbon::Prepare and Carbon::Initialize.
        if (checkInput) {
            if (reaction->tableKind) Carbon::LoadTable(settings.spectrum);
            Carbon::LoadTable(settings.collisionO);
            Carbon::LoadTable(settings.collisionCO2);
        }
        // Only the tables this case uses enter the resolved input and its
        // digest, so declaring another library table leaves the source cache
        // and the recorded configuration of this case unchanged.
        std::vector<std::string> used = {Value(selected, "collision_o"), Value(selected, "collision_co2")};
        if (reaction->tableKind) used.push_back(Value(selected, "spectrum"));
        selected.blocks.erase(std::remove_if(selected.blocks.begin(), selected.blocks.end(), [&](const Block& block) {
            return block.kind == "table" && std::find(used.begin(), used.end(), block.name) == used.end();
        }), selected.blocks.end());
    }
    Is(selected, "source_atmosphere", dataset);
    Is(environment, "collision_dataset", dataset);
    settings.atmosphere = DataFile(environment, dataset, oxygen ? "source.O,collisions" : "source.C,collisions", dataRoot);

    // Preserve the selected overlay and check that every rank resolved it identically.
    Document resolved = doc;
    auto* resolvedApp = &*std::find_if(resolved.root.blocks.begin(), resolved.root.blocks.end(),
                                       [](const Block& block) {return block.kind == "application" && block.name == "mars";});
    resolvedApp->assignments.push_back({"case", name, {}, {}});
    resolvedApp->blocks = {environment, selected};
    auto input = ToCanonicalText(resolved.root);
    auto digest = AMPS::InputDigest::Sha256Hex(input);
    // Persist identity in memory for the optional source cache. MPI rank
    // agreement is checked before the application initializes any cells.
    settings.inputDigest=digest;
    settings.executablePath=argv[0];
    char rankZero[65] = {};
    if (PIC::ThisThread == 0) std::copy(digest.begin(), digest.end(), rankZero);
    MPI_Bcast(rankZero, sizeof(rankZero), MPI_CHAR, 0, MPI_GLOBAL_COMMUNICATOR);
    if (digest != rankZero) throw std::runtime_error("Mars input digest differs between MPI ranks");
    if (PIC::ThisThread == 0) {
        std::ofstream out("mars.resolved.in");
        out << input;
        if (!out) throw std::runtime_error("Cannot write resolved Mars input");
        std::cout << "Mars replay " << active << "/" << name << " configuration SHA-256 " << digest << std::endl;
        if (!dataRoot.empty()) std::cout << "Mars data root " << dataRoot.string() << std::endl;
        if (!settings.recombination.segments.empty())
            std::cout << RateCoefficient::Describe(settings.recombination, oxygen ?
                         RateCoefficient::Reaction::O2pElectron : RateCoefficient::Reaction::COpElectron) << std::endl;
        for (const auto& entry : doc.sourceBytes)
            std::cout << "Mars input SHA-256 " << AMPS::InputDigest::Sha256Hex(entry.second)
                      << " " << entry.first << std::endl;
    }
    return checkInput;
}
}
