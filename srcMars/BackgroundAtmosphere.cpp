//====================================================
//$Id: BackgroundAtmosphere.cpp,v 1.9 2016/09/11 20:39:17 yunilee Exp $
//====================================================
//define specific functions for modeling collisions with the backgound atmosphere

#include "pic.h"
#include "MTGCM.h"
#include "Mars.h"
#include "m-gitm.h"


#include <atomic>

namespace {
// The core samples collision candidates at n * majorant. Record any trial
// above that bound while preserving the historical replay acceptance rule.
// Rows use the ordered projectile identities O and C. Columns use the
// background atmosphere's fixed neutral species order.
struct CollisionBoundDiagnostic {
    std::atomic<unsigned long long> count{0};
    std::atomic<double> maximumRatio{0};
};
CollisionBoundDiagnostic collisionBounds[2][4];

double CrossSection(int species, int partner, double energy) {
#if _BACKGROUND_ATMOSPHERE_COLLISION_CROSS_SECTION_ == _BACKGROUND_ATMOSPHERE_COLLISION_CROSS_SECTION__HARD_SPHERE_
    return 3.0e-19;
#elif _BACKGROUND_ATMOSPHERE_COLLISION_CROSS_SECTION_ == _BACKGROUND_ATMOSPHERE_COLLISION_CROSS_SECTION__FORWARD_SCATTERING_
#if _C_SPEC_ >= 0
    if (species==_C_SPEC_) return newMars::Carbon::CrossSection(partner,energy);
#endif
    if (partner==_O_BACKGROUND_SPEC_) return ForwardCollisionCrossSection.GetTotalCrossSection(energy);
    if (partner==_CO2_BACKGROUND_SPEC_) return ForwardCollisionCrossSection_OCO2.GetTotalCrossSection(energy);
    return 1.8e-18;
#else
    exit(__LINE__,__FILE__,"Unsupported Mars cross section");
#endif
}

double Majorant(int species, int partner) {
#if _BACKGROUND_ATMOSPHERE_COLLISION_CROSS_SECTION_ == _BACKGROUND_ATMOSPHERE_COLLISION_CROSS_SECTION__HARD_SPHERE_
    return 10000.0*3.0e-19;
#elif _BACKGROUND_ATMOSPHERE_COLLISION_CROSS_SECTION_ == _BACKGROUND_ATMOSPHERE_COLLISION_CROSS_SECTION__FORWARD_SCATTERING_
#if _C_SPEC_ >= 0
    if (species==_C_SPEC_) return newMars::Carbon::Majorant(partner);
#endif
    if (partner==_O_BACKGROUND_SPEC_) return 10000.0*ForwardCollisionCrossSection.GetMaxTotalCrossSection();
    if (partner==_CO2_BACKGROUND_SPEC_) return 10000.0*ForwardCollisionCrossSection_OCO2.GetMaxTotalCrossSection();
    return 10000.0*1.8e-18;
#else
    exit(__LINE__,__FILE__,"Unsupported Mars collision majorant");
#endif
}
}

double PIC::MolecularCollisions::BackgroundAtmosphere::GetCollisionCrossSectionBackgoundAtmosphereParticle(
    int spec,int partner,PIC::ParticleBuffer::byte*,PIC::ParticleBuffer::byte*,double energy,double cr2) {
    const double crossSection=CrossSection(spec,partner,energy);
    const double sigmaSpeed=crossSection*sqrt(cr2);
    const double bound=Majorant(spec,partner);
    if (sigmaSpeed>bound) {
        auto& diagnostic=collisionBounds[spec==_O_SPEC_ ? 0 : 1][partner];
        ++diagnostic.count;
        const double ratio=sigmaSpeed/bound;
        double previous=diagnostic.maximumRatio.load();
        while (ratio>previous && !diagnostic.maximumRatio.compare_exchange_weak(previous,ratio)) {}
    }
    return crossSection;
}

double PIC::MolecularCollisions::BackgroundAtmosphere::GetSigmaCrMax(
    int spec,int partner,PIC::ParticleBuffer::byte*) {
    return Majorant(spec,partner);
}

void newMars::ReportCollisionBounds() {
    for (int species=0; species<2; ++species) for (int partner=0; partner<4; ++partner) {
        const auto& diagnostic=collisionBounds[species][partner];
        unsigned long long localCount=diagnostic.count.load(), total=0;
        double localRatio=diagnostic.maximumRatio.load(), maximum=0;
        MPI_Reduce(&localCount,&total,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
        MPI_Reduce(&localRatio,&maximum,1,MPI_DOUBLE,MPI_MAX,0,MPI_GLOBAL_COMMUNICATOR);
        if (PIC::ThisThread==0 && total)
            std::cout<<"Mars collision majorant violations: "<<(species==0 ? "O" : "C")
                     <<" partner index "<<partner<<", count "<<total<<", maximum ratio "<<maximum<<std::endl;
    }
}

//distribute the direction of the relative velocity of particles after collision
double PIC::MolecularCollisions::BackgroundAtmosphere::GetCollisionScatteringAngle(double* Vrel,double TranslationalEnergy,int spec,int BackgroundSpecieNumber) {
#if _C_SPEC_ >= 0
  if (spec==_C_SPEC_) return newMars::Carbon::ScatteringAngle(BackgroundSpecieNumber, TranslationalEnergy);
#endif

  //return ForwardCollisionCrossSection.GetRandomScatteringAngle(TranslationalEnergy);
  if (BackgroundSpecieNumber==_CO2_BACKGROUND_SPEC_) {return ForwardCollisionCrossSection_OCO2.GetRandomScatteringAngle(TranslationalEnergy);}
    else {
        return ForwardCollisionCrossSection.GetRandomScatteringAngle(TranslationalEnergy);
    }
}


double GetBackgroundMolecularMass(int BackgroundSpecieNumber) {
    static const double BackgroundSpecieMass[4]={26.56E-27,73.05E-27,46.53E-27,46.49E-27};
  return BackgroundSpecieMass[BackgroundSpecieNumber];
}

void PIC::MolecularCollisions::BackgroundAtmosphere::GenerateBackgoundAtmosphereParticle(PIC::ParticleBuffer::byte *BackgroundAtmosphereParticleData,int BackgroundSpecieNumber,PIC::Mesh::cDataCenterNode *cell,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
  int idim;
  double *xmin,*xmax,*xMiddle,x[3],v[3],beta;

  const double GlobalNeutalTemeprature=newMars::Settings().partnerTemperature;

  //generate positions of the background particle in the cell
  xmin=node->xmin;
  xmax=node->xmax;
  xMiddle=cell->GetX();

  x[0]=xMiddle[0]+(xmax[0]-xmin[0])/_BLOCK_CELLS_X_*(rnd()-0.5);
  x[1]=xMiddle[1]+(xmax[1]-xmin[1])/_BLOCK_CELLS_Y_*(rnd()-0.5);
  x[2]=xMiddle[2]+(xmax[2]-xmin[2])/_BLOCK_CELLS_Z_*(rnd()-0.5);

  PIC::ParticleBuffer::SetX(x,BackgroundAtmosphereParticleData);

  //generate velocity vector for a particle representing the bacground atmosphere
  beta=GetBackgroundMolecularMass(BackgroundSpecieNumber)/(2*Kbol*GlobalNeutalTemeprature);

  for (idim=0;idim<3;idim++) v[idim]=cos(2*Pi*rnd())*sqrt(-log(rnd())/beta);

  PIC::ParticleBuffer::SetV(v,BackgroundAtmosphereParticleData);
  // BackgroundSpecieNumber belongs to the background registry, not the
  // tracked-particle registry accepted by SetI (e.g. CO2 is background index
  // 1 in an oxygen-only run with nTotalSpecies=1). The collision processor
  // carries this index separately and only reads this temporary particle's
  // velocity. If it retains the particle, it assigns the tracked species via
  // Background2ModelSpeciesConversionTable before calling KeepCondition.
  // Writing the background index here would abort on the first CO2 collision.
}

namespace {
#if _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__MTGCM_
cDataSetMGITM& NeutralDensityField(int species) {
    using newMars::O; using newMars::CO2; using newMars::CO; using newMars::N2;

    switch (species) {
        case _O_BACKGROUND_SPEC_: return O;
        case _CO2_BACKGROUND_SPEC_: return CO2;
        case _CO_BACKGROUND_SPEC_: return CO;
        case _N2_BACKGROUND_SPEC_: return N2;
        default:
            exit(__LINE__,__FILE__,"Unsupported Mars background species");
            return O;
    }
}
#endif
}

bool newMars::UpdateBackgroundDensityExtrema(double* x,int speciesCount,double* maximum,double* minimum,
                                             int parentSpecies,double* parentDensity) {
    cAtmospherePoint point(x);
    return UpdateBackgroundDensityExtrema(point,speciesCount,maximum,minimum,parentSpecies,parentDensity);
}

bool newMars::UpdateBackgroundDensityExtrema(cAtmospherePoint& point,int speciesCount,double* maximum,double* minimum,
                                             int parentSpecies,double* parentDensity) {
    // Only a defined parent sample may be reused. Density initialization
    // still visits every neutral collisional partner, including in shadow.
    bool hasParent=false;
#if _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__MTGCM_
    const auto radius=point.Radius();
#endif
    for (int species=0;species<speciesCount;++species) {
#if _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__MTGCM_
        auto& field=NeutralDensityField(species);
        double density=0.0;
        if (field.DataValueDefined(radius)) {
            // ReadMTGCM loads every neutral column from the same native
            // atmosphere file, so the point converts x once and locates its
            // grid cell once for all four. Points below the data grid skip
            // the conversion. The value equals field.Interpolate(x) and is
            // shared with the source rate at the same point.
            density=point.Value(field);
            if (species==parentSpecies && parentDensity) {
                // Pass back the raw interpolated density in m^-3. The
                // caller applies the photon frequency and source geometry.
                *parentDensity=density;
                hasParent=true;
            }
        }
#else
        const double density=PIC::MolecularCollisions::BackgroundAtmosphere::GetBackgroundLocalNumberDensity(species,point.x);
#endif
        if (maximum[species]<density) maximum[species]=density;
        if (minimum[species]<0.0 || minimum[species]>density) minimum[species]=density;
    }
    return hasParent;
}

double PIC::MolecularCollisions::BackgroundAtmosphere::GetBackgroundLocalNumberDensity(int BackgroundSpecieNumber,double *x) {
    double res=0.0;
#if _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__MTGCM_
    auto& field=NeutralDensityField(BackgroundSpecieNumber);
    const auto radius=cDataSetMGITM::RadiusAt(x);
    res=field.DataValueDefined(radius) ? field.Interpolate(field.CoordinatesAt(x,radius)) : 0.0;
#elif _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__FOX_
    switch (BackgroundSpecieNumber) {
        case _O_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_O(x);
            break;
        case _CO2_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_CO2(x);
            break;
        case _N2_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_N2(x);
            break;
        case _CO_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_CO(x);
            break;
        default:
            exit(__LINE__,__FILE__,"Error: the optino is not found");
    }
#else
    exit(__LINE__,__FILE__,"Error: the option is not defined");
#endif
    
    return res;
}

double PIC::MolecularCollisions::BackgroundAtmosphere::GetCellMeanBackgroundNumberDensity(int BackgroundSpecieNumber,PIC::Mesh::cDataCenterNode *cell,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
  double x[3];
  cell->GetX(x);

#if _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__MTGCM_
  return GetBackgroundLocalNumberDensity(BackgroundSpecieNumber,x);
#elif _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__FOX_
    
#elif _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__FOX_
    double res;
    
    switch (BackgroundSpecieNumber) {
        case _O_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_O(x);
            break;
        case _CO2_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_CO2(x);
            break;
        case _N2_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_N2(x);
            break;
        case _CO_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_CO(x);
            break;
        default:
            exit(__LINE__,__FILE__,"Error: the optino is not found");
    }
    
    return res;
#else
        exit(__LINE__,__FILE__,"Error: the option is not defined");
#endif

}

double PIC::MolecularCollisions::BackgroundAtmosphere::GetCellMaximumBackgroundNumberDensity(int BackgroundSpecieNumber,PIC::Mesh::cDataCenterNode *cell,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
  return *(BackgroundSpecieNumber+(double*)(maxLocalBackdroundDensityOffset+cell->GetAssociatedDataBufferPointer()));
}

double PIC::MolecularCollisions::BackgroundAtmosphere::GetCellLocalBackgroundNumberDensity(double x[3],int BackgroundSpecieNumber,PIC::Mesh::cDataCenterNode *cell,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
#if _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__MTGCM_
  return GetBackgroundLocalNumberDensity(BackgroundSpecieNumber,x);
#elif _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__FOX_
    double res;
    
    switch (BackgroundSpecieNumber) {
        case _O_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_O(x);
            break;
        case _CO2_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_CO2(x);
            break;
        case _N2_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_N2(x);
            break;
        case _CO_BACKGROUND_SPEC_ :
            res=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetBackgroundDensity_CO(x);
            break;
        default:
            exit(__LINE__,__FILE__,"Error: the optino is not found");
    }
    
    return res;

#else
        exit(__LINE__,__FILE__,"Error: the option is not defined");
#endif
}





//check if the particle should remain in the simulation
#if _THERMALIZED_PARTICLE_REMOVE_CRITERION_ == _THERMALIZED_PARTICLE_REMOVE_CRITERION__ESCAPE_SPEED_
bool PIC::MolecularCollisions::BackgroundAtmosphere::KeepConditionModelParticle(PIC::ParticleBuffer::byte *BackgroundAtmosphereParticleData) {
  double x[3]={0.0,0.0,0.0},v[3]={0.0,0.0,0.0};

  PIC::ParticleBuffer::GetV(v,BackgroundAtmosphereParticleData);
  PIC::ParticleBuffer::GetX(x,BackgroundAtmosphereParticleData);

  return (0.5*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2])>GravityConstant*_MASS_(_TARGET_)/sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2])) ? true : false;
}
#elif _THERMALIZED_PARTICLE_REMOVE_CRITERION_ == _THERMALIZED_PARTICLE_REMOVE_CRITERION__LOCAL_BACKGROUND_THERMAL_SPEED_
bool  PIC::MolecularCollisions::BackgroundAtmosphere::KeepConditionModelParticle(PIC::ParticleBuffer::byte *BackgroundAtmosphereParticleData) {

    const int species=PIC::ParticleBuffer::GetI(BackgroundAtmosphereParticleData);
    if (!newMars::Active(species)) return false;
    const double mass=species==_O_SPEC_ ? massO : massC;
    using newMars::Tn;

  double x[3]={0.0,0.0,0.0},v[3]={0.0,0.0,0.0},vThermal2;

  PIC::ParticleBuffer::GetV(v,BackgroundAtmosphereParticleData);
  PIC::ParticleBuffer::GetX(x,BackgroundAtmosphereParticleData);

  //the neutral temeprature
  double temp;


#if _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__MTGCM_
  const static double GlobalNeutalTemeprature=179.0;

  temp=(Tn.DataValueDefined(x)==true) ? Tn.Interpolate(x) : GlobalNeutalTemeprature;
#elif _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__FOX_
  temp=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetNeutralTemeprature(x);
#else
        exit(__LINE__,__FILE__,"Error: the option is not defined");
#endif


  vThermal2=3.0*Kbol*temp/mass;

  return (v[0]*v[0]+v[1]*v[1]+v[2]*v[2]>4*vThermal2) ? true : false;
}
#endif


int GetTotalNumberBackgroundSpecies() {
  return 4;
}
