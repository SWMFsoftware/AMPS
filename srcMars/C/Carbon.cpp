#include "Mars.h"
#include "Tables.h"

#include <memory>

namespace newMars::Carbon {
// The reaction library. Adding a model means adding a row here, its rate,
// velocity and speed-limit branches below, and documenting its table kind
// (srcMars/README.md, "Adding a reaction").
const ReactionInfo Reactions[] = {
    {Reaction::PhotodissociationCO, "co-photodissociation", "photon-spectrum", false},
    {Reaction::PhotodissociationCO2, "co2-photodissociation", "photon-spectrum", false},
    {Reaction::PhotoionizationCO, "co-dissociative-photoionization", "photon-spectrum", false},
    {Reaction::RecombinationCOp, "cop-electron-recombination", nullptr, true},
    {Reaction::ElectronImpactCO2, "co2-electron-impact-dissociation", "eid-spectrum", false},
};

const ReactionInfo* FindReaction(const std::string& name) {
    for (const auto& reaction : Reactions)
        if (name == reaction.name) return &reaction;
    return nullptr;
}

std::string ReactionNames() {
    std::string names;
    for (const auto& reaction : Reactions) names += (names.empty() ? "" : ", ") + std::string(reaction.name);
    return names;
}
}

#if _C_SPEC_ >= 0
#include "PhotonSpectrum.h"
#include "EIDSpectrum.h"
#include "CollisionCO.h"
#include "CollisionCCO2.h"

namespace newMars::Carbon {
namespace {
const double massCO2 = massC + massO + massO;
constexpr float RecoilEnergy[] = {2.90 * 1.60217653e-19, 1.64 * 1.60217653e-19,
                                  0.94 * 1.60217653e-19};

// Photon reactions differ only in their recoil partner; the spectrum and
// its per-parent loss frequency come from the selected table.
struct PhotonSource {
    Reaction reaction;
    double partnerMass;    // Recoil partner mass in kg.
};

const PhotonSource PhotonSources[] = {
    {Reaction::PhotodissociationCO, massO},
    {Reaction::PhotodissociationCO2, massO2},
    {Reaction::PhotoionizationCO, massO}
};

const PhotonSource* photon = nullptr;
// Selected photon spectrum rows {nm, s^-1, eV} and the table's declared
// total per-parent frequency in s^-1 (the photon source rate per parent).
std::vector<cPhotodissociationFrequency> photonTable;
double photonTotalFrequency = 0.0;
std::string spectrumName;
// Selected electron-impact channel; its tables are owned by the instance.
std::unique_ptr<cEID> eid;
double eidMaximumEnergy = 0.0; // J, from occupied bins before extrapolation.
// Collision tables stay loaded: the C-O model keeps pointers into them.
Table collisionO, collisionCO2;
std::vector<cDiffCrossSectionEnergyTableCCO2> co2Energies;
std::vector<cDiffCrossSectionAngularProfileCCO2> co2Profiles;
cPhotodissociation spectrum;
cDiffCrossSection_CO atomO;
cDiffCrossSection_CCO2 moleculeCO2;
double maximumSpeed;
double sun[3];

double Radius(const double* x) {
    return sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
}

double SolarZenith(const double* x, double radius) {
    const double reciprocal = radius > 0.0 ? 1.0/radius : 0.0;
    double cosine = (x[0]*reciprocal)*sun[0] + (x[1]*reciprocal)*sun[1] + (x[2]*reciprocal)*sun[2];
    return acos(std::max(-1.0, std::min(1.0, cosine)))*(180.0/Pi);
}

bool InShadow(const double* x) {
    // The photon handoffs use a cylindrical shadow of the solid body. The
    // axial sign picks the nightside and the transverse distance sets the edge.
    double anti[3] = {-sun[0], -sun[1], -sun[2]};
    const double axial = anti[0]*x[0]+anti[1]*x[1]+anti[2]*x[2];
    const double transverse = sqrt(pow(x[0]-anti[0]*axial, 2)
                                  +pow(x[1]-anti[1]*axial, 2)
                                  +pow(x[2]-anti[2]*axial, 2));
    return axial > 0.0 && transverse < _RADIUS_(_TARGET_);
}

bool BelowSourceAltitude(const double* x) {
    // Coordinates and the native altitude are in metres. Retain the
    // source's strict squared-radius test at the lower atmospheric surface.
    return x[0]*x[0]+x[1]*x[1]+x[2]*x[2] < pow(O.PlanetRadius+O.minAltitude, 2);
}

double PhotonFrequency(const double* x) {
    // The existing hard altitude cutoff and strict cylindrical shadow tests
    // give zero production before any density is needed.
    return BelowSourceAltitude(x) || InShadow(x) ? 0.0 : photonTotalFrequency;
}
}

void Prepare() {
    // Bind the selected case once before AMPS registers its injection and
    // collision callbacks. Only the chosen EID table gets extrapolated.
    const auto reaction = Settings().carbon;
    const double lat = Settings().latitude*Pi/180;
    const double lon = Settings().longitude*Pi/180;
    sun[0] = cos(lat)*cos(lon);
    sun[1] = cos(lat)*sin(lon);
    sun[2] = sin(lat);
    for (const auto& source : PhotonSources)
        if (source.reaction == reaction) photon = &source;
    if (photon) {
        // Table columns: wavelength in nm, bin-integrated frequency in s^-1,
        // total excess energy in eV. The declared total is the historical
        // per-parent frequency; it is used as written, not re-summed.
        const Table table = LoadTable(Settings().spectrum);
        const auto& wavelength = table.Doubles("wavelength_nm");
        const auto& frequency = table.Doubles("frequency_s-1", wavelength.size());
        const auto& excess = table.Doubles("excess_energy_eV", wavelength.size());
        for (std::size_t i = 0; i < wavelength.size(); ++i)
            photonTable.push_back({wavelength[i], frequency[i], excess[i]});
        // LoadTable checked it against the bin sum (1e-12 relative).
        photonTotalFrequency = table.Number("total_frequency_s-1");
        spectrumName = table.name;
    }

    if (reaction == Reaction::ElectronImpactCO2) {
        const Table table = LoadTable(Settings().spectrum);
        eid = std::make_unique<cEID>(table);
        spectrumName = table.name;
        // The legacy step limiter uses the largest populated energy of the
        // native table, before extrapolation and before recoil partition.
        double maximum = 0.0;
        const auto& flat = eid->freq_flat();
        const auto& excess = eid->excess_e();
        for (std::size_t i = 0; i < flat.size(); ++i)
            if (flat[i] > 0.0f) maximum = std::max(maximum, static_cast<double>(excess[i % excess.size()]));
        if (maximum <= 0) exit(__LINE__, __FILE__, "No positive EID excess energy");
        eidMaximumEnergy = maximum * 1.602176634e-19;
    }
    if (eid) {
        const double reciprocal = 1.0/Radius(sun);
        for (double& component : sun) component *= reciprocal;
        maximumSpeed = sqrt((2*eidMaximumEnergy)/massC);
    } else {
        // The legacy injection limit uses a binary32 maximum for photon cases
        // and the maximum branch energy for COpDR.
        float energy = RecoilEnergy[0];
        if (photon) {
            double supplied = spectrum.getMaxEnergy(static_cast<int>(photonTable.size()), photonTable.data());
            if (reaction == Reaction::PhotoionizationCO) supplied = supplied * massO / (massC + massO);
            energy = supplied;
        }
        maximumSpeed = sqrt((2*energy)/massC);
    }
}

void Initialize() {
    // The C--O integration and C--CO2 normalization use the energy
    // grids and differential cross sections supplied with the handoff.
    // C-CO2: 41 collision energies in eV and, per scattering angle in
    // degrees, one differential cross section per energy (angle-major).
    collisionCO2 = LoadTable(Settings().collisionCO2);
    const auto& energies = collisionCO2.Doubles("energy_eV", 41);
    const auto& angles = collisionCO2.Doubles("angle_deg");
    const auto& dcs = collisionCO2.Doubles("dcs", angles.size()*energies.size());
    for (double energy : energies) co2Energies.push_back({energy});
    co2Profiles.resize(angles.size());
    for (std::size_t i = 0; i < angles.size(); ++i) {
        co2Profiles[i].ScatteringAngle = angles[i];
        for (std::size_t e = 0; e < energies.size(); ++e)
            co2Profiles[i].DifferentialCrossSection[e] = dcs[i*energies.size()+e];
    }
    moleculeCO2.Set_nEnergyLayers(500);
    moleculeCO2.AddProfile(static_cast<int>(co2Energies.size()), co2Energies.data(),
                           static_cast<int>(co2Profiles.size()), co2Profiles.data());
    moleculeCO2.InitInternalTable();
    collisionO = LoadTable(Settings().collisionO);
    cDiffCrossSection_CO::SetTable(collisionO);
    atomO.InitInternalTable(500, cDiffCrossSection_CO::IntegratedDCS);
    if (photon) {
        spectrum.AddProfile(static_cast<int>(photonTable.size()), photonTable.data());
        if (Settings().diagnostics && PIC::ThisThread == 0) spectrum.PrintFrequencyPlot();
    }
    if (eid) {
        // Each rank fits the same tail; only rank 0 writes the legacy profile.
        eid->build_extrapolation_model();
        if (Settings().diagnostics && PIC::ThisThread == 0) eid->write_total_freq_0_1000km();
    }
    if (PIC::ThisThread == 0) std::cout << Describe() << std::endl;
}

double Rate(double* x) {
    cAtmospherePoint point(x);
    return Rate(point);
}

double Rate(cAtmospherePoint& point) {
    // The legacy cutoff and all table lookups use the same body-centred
    // position. A photon rate is the parent density times frequency.
    // point.Value(field) is bitwise equal to field.Interpolate(x).
    double* x = point.x;
    if (photon) {
        const double frequency = PhotonFrequency(x);
        // In shadow the photon source is zero for any parent density.
        // Skip the density interpolation on the quadrature and birth paths.
        if (frequency==0.0) return 0.0;
        return point.Value(photon->reaction == Reaction::PhotodissociationCO2 ? CO2 : CO)*frequency;
    }
    if (BelowSourceAltitude(x)) return 0.0;
    if (eid) {
        const double radius = Radius(x);
        double frequency = eid->total_frequency((radius-_RADIUS_(_TARGET_))/1000.0, SolarZenith(x, radius));
        return point.Value(CO2)*frequency;
    }
    return RecombinationRate(point);
}

int PhotonParentSpecies() {
    // Return a neutral-background registry index. A photon product remains
    // tracked C even when CO or CO2 supplies the local parent density.
    if (!photon) return -1;
    return photon->reaction==Reaction::PhotodissociationCO2 ? _CO2_BACKGROUND_SPEC_ : _CO_BACKGROUND_SPEC_;
}

double PhotonRateFromParentDensity(const double* x,double density) {
    // This entry is used only with an active photon case. Reapply its
    // independent source mask to the density already sampled for collisions.
    const double frequency=PhotonFrequency(x);
    return frequency==0.0 ? 0.0 : density*frequency;
}

double MaximumSpeed() { return maximumSpeed; }

int ReferenceInjectionParticleNumber() {
    // EID's two channels used a smaller simulated population than the
    // photon and recombination handoffs. This changes particle weights and
    // event counts at the same physical source rate.
    return eid ? 1000 : 3000;
}

void Velocity(double* x, double* velocity) {
    // Normalized isotropic Gaussian components give the recoil direction.
    // Keep the handoff expression and draw order for exact replay.
    double orientation[3], length = 0.0;
    for (double& component : orientation) {
        component = sqrt(-2.0*log(rnd()))*cos(2*Pi*rnd());
        length += component*component;
    }
    length = sqrt(length);
    for (double& component : orientation) component /= length;

    // The photon and electron-impact handoffs also consume the branch draw.
    const double branch = rnd();
    const double altitude = Radius(x)-_RADIUS_(_TARGET_);
    double speed, beta;
    if (photon) {
        const double excess = spectrum.GetExcessEnergy(static_cast<int>(photonTable.size()), photonTable.data());
        speed = sqrt(2.0*excess*photon->partnerMass/(massC*(massC+photon->partnerMass)));
        beta = (photon->reaction == Reaction::PhotodissociationCO2 ? massCO2 : massCO)/(2*k*Tn.Interpolate(x));
    } else if (eid) {
        speed = sqrt(eid->GetExcessEnergy(altitude/1000.0, SolarZenith(x, Radius(x)))*
                     ((4*massO)/(2*massO*massC+massC*massC)));
        beta = massCO2/(2*k*Tn.Interpolate(x));
    } else {
        const auto energy = RecoilEnergy[branch < .761 ? 0 : branch < .906 ? 1 : 2];
        speed = sqrt(energy/((massC*massO+massC*massC)/(2*massO)));
        if (altitude > 300.0e3)
            beta = massCO/(2*k*(4200-3750*exp((180-(altitude/1000))/89.6)));
        else if (altitude > 200.0e3)
            beta = massCO/(2*k*(pow(10,(2.243+((altitude/1000)-180)/95))));
        else
            beta = massCO/(2*k*Ti.Interpolate(x));
    }
    // Draw the parent thermal speed using the case's parent mass and
    // temperature model, then add the native flow and recoil in m/s.
    double bulk[3] = {};
    BGMeanFlowVelocity(bulk, x);
    for (int i=0; i<3; ++i) {
        const double c = sqrt(-log(rnd())/beta);
        const double parent = cos(2*Pi*rnd())*c+bulk[i];
        velocity[i] = parent + speed*orientation[i];
    }
}

double CrossSection(int partner, double energy) {
    // Background index identifies the partner independently of the projectile.
    // The legacy N2 and molecular CO totals are constant in m^2.
    if (partner == _O_BACKGROUND_SPEC_) return atomO.GetTotalCrossSection(energy);
    if (partner == _CO2_BACKGROUND_SPEC_) return moleculeCO2.GetTotalCrossSection(energy);
    return 1.8e-18;
}

double Majorant(int partner) {
    // Legacy trial-rate majorant in m^3/s uses a 10 km/s speed scale.
    // Physical joint transport needs a bound valid over the velocity law.
    if (partner == _O_BACKGROUND_SPEC_) return 10000.0*atomO.GetMaxTotalCrossSection();
    if (partner == _CO2_BACKGROUND_SPEC_) return 10000.0*moleculeCO2.GetMaxTotalCrossSection();
    return 10000.0*1.8e-18;
}

double ScatteringAngle(int partner, double energy) {
    if (partner == _O_BACKGROUND_SPEC_) return atomO.GetRandomScatteringAngle(energy);
    if (partner == _CO2_BACKGROUND_SPEC_) return moleculeCO2.GetRandomScatteringAngle(energy);
    return ForwardCollisionCrossSection.GetRandomScatteringAngle(energy);
}

std::string Describe() {
    const auto reaction = Settings().carbon;
    std::string text = "Mars Hot C library: reaction ";
    for (const auto& entry : Reactions) if (entry.id == reaction) text += entry.name;
    if (!spectrumName.empty()) text += ", spectrum " + spectrumName;
    if (photon) {
        char total[64];
        snprintf(total, sizeof(total), " (total %.12e s^-1)", photonTotalFrequency);
        text += total;
    }
    if (reaction == Reaction::RecombinationCOp) text += ", rate " + Settings().recombination.name;
    return text + ", C-O " + collisionO.name + ", C-CO2 " + collisionCO2.name;
}

void StartupMap() {
    // Preserve the optional historical PERMAX2 diagnostic and its grid.
    // The model's PDCO2 source and collision tables still come from AEQMAX.
    if (PIC::ThisThread != 0) return;
    cDataSetMGITM co2;
    co2.PlanetRadius = _RADIUS_(_TARGET_);
    co2.OutsideDomainInterpolationMode = _MTGCM_INTERPOLATION_MODE_VERTICAL_SCALE_HIGHT__FORCE_POSITIVE_;
    co2.ReadDataFile(_nCO2_MGITM_, Settings().diagnostic.c_str());
    FILE* out = fopen("interpolation.dat", "w");
    if (!out) exit(__LINE__, __FILE__, "Cannot write PDCO2 startup map");
    constexpr int n = 300;
    const double dLon = 2.0*Pi/(n-1), dLat = Pi/(n-1);
    fprintf(out,"VARIABLES = \"Longitude\",\"Latitude\",\"Alt\", \"prodrate\"\nZONE I=%i, J=%i, DATAPACKING=POINT\n", n, n);
    double radius = 135.0e3 + 3388.25e3;
    // startup_maps = first-layer writes only k = 0 (135 km): the layer the
    // PDCO2 check reads, and the only one the ZONE header above describes.
    for (int k=0; k<Settings().startupMapLayers; ++k, radius+=2.5e3) {
        for (int i=0; i<n; ++i) {
            const double lat = -Pi/2.0+i*dLat;
            for (int j=0; j<n; ++j) {
                const double lon = -Pi+j*dLon;
                double x[3] = {radius*cos(lat)*cos(lon), radius*cos(lat)*sin(lon), radius*sin(lat)};
                fprintf(out,"%e  %e  %e  %e\n",lon*180.0/Pi,lat*180.0/Pi,
                        (radius-3388.25e3)/1000,co2.Interpolate(x)*7.71e-7);
            }
        }
    }
    if (fclose(out)) exit(__LINE__, __FILE__, "Cannot close PDCO2 startup map");
}
}
#endif

#if _C_SPEC_ >= 0
long int newMars::HotCarbon::HotCProduction(int i, int j, int k, PIC::Mesh::cDataCenterNode* cell,
                                            cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node) {
    const int species = _C_SPEC_;
    const double weight = node->block->GetLocalParticleWeight(species);
    // Divide the integrated physical source in atoms/s by the statistical
    // weight. The simulator then samples events over this block's local dt.
    const double rate = PIC::VolumeParticleInjection::GetCellInjectionRate(species, cell)/weight;
    if (rate <= 0.0) return 0;
    const double dt = node->block->GetLocalTimeStep(species);
    auto* data = cell->GetAssociatedDataBufferPointer();
    const double maximum = reinterpret_cast<double*>(data+maxLocalCellOxigenProductionRateOffset)[species];

    long int count = 0;
    double time = 0.0;
    while ((time += -log(rnd())/rate) < dt) {
        double x[3], velocity[3], probability;
        do {
            do {
                PIC::VolumeParticleInjection::GetRandomCellPosition(x,i,j,k,node);
            } while (!Ti.DataValueDefined(x));
            probability = CheckSourceEnvelope(species, Carbon::Rate(x), maximum);
        } while (probability < rnd());
        Carbon::Velocity(x, velocity);

        const long int particle = PIC::ParticleBuffer::GetNewParticle();
        auto* particleData = PIC::ParticleBuffer::GetParticleDataPointer(particle);
        PIC::ParticleBuffer::SetParticleAllocated(particleData);
        ++count;
        ++PIC::BC::nInjectedParticles[species];
        PIC::BC::ParticleProductionRate[species] += weight/dt;
        PIC::ParticleBuffer::SetX(x,particleData);
        PIC::ParticleBuffer::SetV(velocity,particleData);
        PIC::ParticleBuffer::SetI(species,particleData);
        PIC::ParticleBuffer::SetIndividualStatWeightCorrection(1.0,particleData);
        // The new particle advances only for the part of the step after birth.
        _PIC_PARTICLE_MOVER__MOVE_PARTICLE_BOUNDARY_INJECTION_(particle,dt-time,node,true);

        PIC::VolumeParticleInjection::SourceRate[species] += weight/dt;
        reinterpret_cast<double*>(data+sampledLocalInjectionRateOffset+PIC::Mesh::collectingCellSampleDataPointerOffset)[species]
            += weight/dt/cell->Measure;
        const int element = SphericalSamplingMesh.GetSamplingElementNumber(x);
        if (element != -1) SphericalSamplingMesh.SamplingBuffer[2*species+LocalSourceRateOffsetSamplingSphericalVolumeMesh][element]
            += weight/dt;
    }
    return count;
}
#else
long int newMars::HotCarbon::HotCProduction(int, int, int, PIC::Mesh::cDataCenterNode*,
                                            cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>*) { return 0; }
#endif
