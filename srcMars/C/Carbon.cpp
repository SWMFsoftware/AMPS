#include "Mars.h"

#if _C_SPEC_ >= 0
#define PDCO_ACTIVE_CASE PDCO_CASE_EQUMIN
#define PDCO2_ACTIVE_CASE PDCO2_CASE_EQUMAX
#define CO_PI_ACTIVE_CASE CO_PI_CASE_EQUMIN
#include "data/native/PDCO_freq.h"
#include "data/native/PDCO2_freq.h"
#include "data/native/CO_PI_freq.h"
#include "data/native/DifferentialCrossSection_C-O-Edependent.h"
#include "data/native/NewCCO2-table_E.h"
#include "data/native/NewCCO2-allE-total-smoothed.h"

namespace newMars::Carbon {
namespace {
const double massCO2 = massC + massO + massO;
constexpr float RecoilEnergy[] = {2.90 * 1.60217653e-19, 1.64 * 1.60217653e-19,
                                  0.94 * 1.60217653e-19};

struct PhotonSource {
    Case reaction;
    int bins;
    const cPhotodissociationFrequency* spectrum;
    double totalFrequency; // Historical per-parent loss frequency, s^-1.
    double partnerMass;    // Recoil partner mass in kg.
};

const PhotonSource PhotonSources[] = {
    {Case::PDCO, _PDCO_FREQ_TABLE_LENGTH_, _PDCO_FREQ_TABLE_DATA_, 1.231405400000e-06, massO},
    {Case::PDCO2, _PDCO2_FREQ_TABLE_LENGTH_, _PDCO2_FREQ_TABLE_DATA_, 8.419412540000e-08, massO2},
    {Case::PICO, _CO_PI_FREQ_TABLE_LENGTH_, _CO_PI_FREQ_TABLE_DATA_, 9.055472976413e-09, massO}
};

const PhotonSource* photon = nullptr;
const EIDChannel* eid = nullptr;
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
    return BelowSourceAltitude(x) || InShadow(x) ? 0.0 : photon->totalFrequency;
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

    if (reaction == Case::EID1561) eid = &EID1561;
    if (reaction == Case::EID1657) eid = &EID1657;
    if (eid) {
        const double reciprocal = 1.0/Radius(sun);
        for (double& component : sun) component *= reciprocal;
        maximumSpeed = sqrt((2*eid->maximumEnergy())/massC);
    } else {
        // The legacy injection limit uses a binary32 maximum for photon cases
        // and the maximum branch energy for COpDR.
        float energy = RecoilEnergy[0];
        if (photon) {
            double supplied = spectrum.getMaxEnergy(photon->bins, photon->spectrum);
            if (reaction == Case::PICO) supplied = supplied * massO / (massC + massO);
            energy = supplied;
        }
        maximumSpeed = sqrt((2*energy)/massC);
    }
}

void Initialize() {
    // The C--O integration and C--CO2 normalization use the energy
    // grids and differential cross sections supplied with the handoff.
    moleculeCO2.Set_nEnergyLayers(500);
    moleculeCO2.AddProfile(_NEWCCO2_TABLE_E_LENGTH_, _NEWCCO2_TABLE_E_DATA_,
                           _NEWCCO2_allE_LENGTH_, _NEWCCO2_allE_DATA_);
    moleculeCO2.InitInternalTable();
    atomO.InitInternalTable(500, cDiffCrossSection_CO::IntegratedDCS);
    if (photon) {
        spectrum.AddProfile(photon->bins, photon->spectrum);
        if (Settings().diagnostics && PIC::ThisThread == 0) spectrum.PrintFrequencyPlot();
    }
    if (eid) eid->initialize(Settings().diagnostics && PIC::ThisThread == 0);
}

double Rate(double* x) {
    // The legacy cutoff and all table lookups use the same body-centred
    // position. A photon rate is the parent density times frequency.
    if (photon) {
        const double frequency = PhotonFrequency(x);
        // In shadow the photon source is zero for any parent density.
        // Skip the density interpolation on the quadrature and birth paths.
        if (frequency==0.0) return 0.0;
        return (photon->reaction == Case::PDCO2 ? CO2 : CO).Interpolate(x)*frequency;
    }
    if (BelowSourceAltitude(x)) return 0.0;
    if (eid) {
        const double radius = Radius(x);
        double frequency = eid->frequency((radius-_RADIUS_(_TARGET_))/1000.0, SolarZenith(x, radius));
        return CO2.Interpolate(x)*frequency;
    }
    return RecombinationRate(x);
}

int PhotonParentSpecies() {
    // Return a neutral-background registry index. A photon product remains
    // tracked C even when CO or CO2 supplies the local parent density.
    if (!photon) return -1;
    return photon->reaction==Case::PDCO2 ? _CO2_BACKGROUND_SPEC_ : _CO_BACKGROUND_SPEC_;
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
        const double excess = spectrum.GetExcessEnergy(photon->bins, photon->spectrum);
        speed = sqrt(2.0*excess*photon->partnerMass/(massC*(massC+photon->partnerMass)));
        beta = (photon->reaction == Case::PDCO2 ? massCO2 : massCO)/(2*k*Tn.Interpolate(x));
    } else if (eid) {
        speed = sqrt(eid->energy(altitude/1000.0, SolarZenith(x, Radius(x)))*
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
    for (int k=0; k<500; ++k, radius+=2.5e3) {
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
