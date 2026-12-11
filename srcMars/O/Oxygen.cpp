#include "Mars.h"

// Match the original single-precision recoil energies in joules. Promoting
// the constants before the binary32 assignment changes the legacy speeds.
float newMars::HotOxygen::KineticEnergy1=0.0f;
float newMars::HotOxygen::KineticEnergy2=0.0f;
float newMars::HotOxygen::KineticEnergy3=0.0f;
float newMars::HotOxygen::KineticEnergy4=0.0f;
float newMars::HotOxygen::KineticEnergy=0.0f;

// O2+ dissociative-recombination events per m^3 per s. The rate coefficient
// alpha(Te) is in cm^3/s (RateCoefficient.h, selected by rate_model in the
// runtime input). The M-GITM densities are m^-3, so both are converted to
// cm^-3 and the product from cm^-3 s^-1 back to m^-3 s^-1. With Mehr this
// is the legacy expression and order of operations. A NaN electron
// temperature keeps the legacy zero rate.
double newMars::ProductionRateCaluclation_HotO(double *x) {
    cAtmospherePoint point(x);
    return ProductionRateCaluclation_HotO(point);
}

// point.Value(field) is bitwise equal to field.Interpolate(x); the position
// is converted once for the three fields instead of once per field.
double newMars::ProductionRateCaluclation_HotO(cAtmospherePoint& point) {
    double* x=point.x;
    double production_rate=0.0;
    if (x[0]*x[0]+x[1]*x[1]+x[2]*x[2]<pow(O.PlanetRadius+O.minAltitude,2)) return 0.0;

    const double electronTemperature=point.Value(Te);
    if (std::isnan(electronTemperature)) return 0.0;
    production_rate=Settings().recombination.Evaluate(electronTemperature)*(point.Value(O2p)/1.0e6)*(point.Value(E)/1.0e6);

    return production_rate*1.0e6;

}

// Historical O replay produces paired particles with opposite recoil in
// the parent frame. Preserve the half-rate event counter and its random
// draws pending the review of the tracked O yield per physical event.
long int newMars::HotOxygen::HotOProduction(int iCellIndex,int jCellIndex,int kCellIndex,PIC::Mesh::cDataCenterNode *cell, cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
       long int nInjectedParticles=0;


 //      return 0;


       //get the productino rate
//       bool InjectionFlag[PIC::nTotalSpecies];
//       double Rate[PIC::nTotalSpecies];
       double ModelParticleInjectionRate,TimeCounter=0.0,LocalTimeStep;
       long int newParticle;
       PIC::ParticleBuffer::byte *newParticleData;
       double LocalParticleWeight=node->block->GetLocalParticleWeight(_O_SPEC_);

       /*
       ProductionRateCaluclation(InjectionFlag,Rate,iCellIndex,jCellIndex,kCellIndex,cell,node);
       ModelParticleInjectionRate=Rate[0]*cell->Measure/node->block->GetLocalParticleWeight(0);
       */


       //two O particles will be produce ar the same time
       ModelParticleInjectionRate=0.5*PIC::VolumeParticleInjection::GetCellInjectionRate(_O_SPEC_,cell)/LocalParticleWeight;
       LocalTimeStep=node->block->GetLocalTimeStep(_O_SPEC_);



 //      return 0;



//=======================  DEBUG =============
       /*
//test the particle injection at a particular altitude
double xTest[3]={0.0,0.0,200.0E3+_RADIUS_(_TARGET_)};
static cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *testNode=PIC::Mesh::mesh->findTreeNode(xTest);

if (testNode!=node) return 0;
ModelParticleInjectionRate=0.1/LocalTimeStep;
*/
//=======================  END DEBUG =============



       if (ModelParticleInjectionRate<=0.0) return 0;

       while ((TimeCounter+=-log(rnd())/ModelParticleInjectionRate)<LocalTimeStep) {

    //Calculate the velocity for each hot O (2 hot O's moving oppositely to each other)
      //Assigin random position of the new hot O on the sphere
    double r=0.0, Randomposition[3], x[3];
    int idim;

    //get particle position
#if _PIC_VOLUME_PARTICLE_INJECTION__INJECTION_MODE_ == _PIC_VOLUME_PARTICLE_INJECTION__INJECTION_MODE__UNIFORM_

    //distribute randomly the initial positino of a particle in a cell
#if _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__MTGCM
    do {
      PIC::VolumeParticleInjection::GetRandomCellPosition(x,iCellIndex,jCellIndex,kCellIndex,node);
    } while (Ti.DataValueDefined(x)==false);
#elif _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__FOX_
      PIC::VolumeParticleInjection::GetRandomCellPosition(x,iCellIndex,jCellIndex,kCellIndex,node);
#else
      exit(__LINE__,__FILE__,"Error: the option is net recognized");
#endif

#elif _PIC_VOLUME_PARTICLE_INJECTION__INJECTION_MODE_ == _PIC_VOLUME_PARTICLE_INJECTION__INJECTION_MODE__RATE_DEPENDENT_
    //distribute initial particle position according to the local production within the cell
    double p,maxInjectionRate=*((double*)(maxLocalCellOxigenProductionRateOffset+cell->GetAssociatedDataBufferPointer()+_O_SPEC_*sizeof(double)));

    do {
#if _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__MTGCM_
      do {
        PIC::VolumeParticleInjection::GetRandomCellPosition(x,iCellIndex,jCellIndex,kCellIndex,node);
      } while (Ti.DataValueDefined(x)==false);

      p=CheckSourceEnvelope(_O_SPEC_,ProductionRateCaluclation_HotO(x),maxInjectionRate);
#elif _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__FOX_
      PIC::VolumeParticleInjection::GetRandomCellPosition(x,iCellIndex,jCellIndex,kCellIndex,node);
      p=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetTotalOInjectionRate(x)/maxInjectionRate;
#else
        exit(__LINE__,__FILE__,"Error: the option is not defined");
#endif

    }
    while (p<rnd());
#endif



    for (idim=0;idim<3;idim++) {
      Randomposition[idim]=sqrt(-2.0*log(rnd()))*cos(2*Pi*rnd());
      r+=Randomposition[idim]*Randomposition[idim];}
      r=sqrt(r);
    for (idim=0;idim<3;idim++) {Randomposition[idim]/=r;}

    //Determine the energy for new hot O
    double BrRatio=rnd(); //Branch Ratio for 4 channels from dissociative recombination Kella et al. ['97]
    double speed;

    if      (BrRatio<.22) {speed=sqrt(KineticEnergy4/massO);}
    else if (BrRatio<.64) {speed=sqrt(KineticEnergy3/massO);}
    else if (BrRatio<.95) {speed=sqrt(KineticEnergy2/massO);}
    else                  {speed=sqrt(KineticEnergy1/massO);}

//=======================  DEBUG =============
//test the particle injection with particular energy
//speed=sqrt(3.0*eV2J*2.0/massO);
//=======================  END DEBUG =============

    //Speed of the parent molecule (O2+)
    double vparent[3],bulkVelocity[3]={0.0,0.0,0.0},c;
    double betaO2;
    double rr=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
    double Altitude=rr-_RADIUS_(_TARGET_);


#if _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__MTGCM_
           betaO2=massO2/(2*k*Ti.Interpolate(x));
           BGMeanFlowVelocity(bulkVelocity,x);
#elif _MARS_BACKGROUND_ATMOSPHERE_MODEL_ == _MARS_BACKGROUND_ATMOSPHERE_MODEL__FOX_
    betaO2=massCO/(2*k*MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetNeutralTemeprature(x));
#endif



        for (idim=0;idim<3;idim++) {
      c=sqrt(-log(rnd())/betaO2);
//      vparent[idim]=c*Randomposition[idim]+bulkVelocity[idim];

      vparent[idim]=cos(2*Pi*rnd())*c+bulkVelocity[idim];


        }



//TEST!!!!!!
//        for (idim=0;idim<3;idim++) vparent[idim]=0.0; //,Randomposition[idim]=0.0;
//        Randomposition[2]=1.0;

        //=============


        /*--------- Take Energy distribution from J. Fox distribution -----------*/
//        memcpy(x,xTest,3*sizeof(double));



//        double KineticEnergy=MARS_BACKGROUND_ATMOSPHERE_J_FOX_::GetInjectionEnergy(x)*eV2J;
//        speed=sqrt(2.0*KineticEnergy/massO);



    //Calculate velocity (vector) for new hot O
    double velocityO1[3],velocityO2[3];

    for (idim=0;idim<3;idim++) {
      velocityO1[idim]=vparent[idim]+speed*Randomposition[idim];
      velocityO2[idim]=vparent[idim]+speed*(-Randomposition[idim]);

      #if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
      if (!isfinite(velocityO1[idim])) {
        exit(__LINE__,__FILE__,"Error: Floating Point Exeption");
      }
      #endif
    }

   // for (idim=0;idim<3;idim++) {velocityO2[idim]=  /*vparent[idim]+*/    speed*(-Randomposition[idim]);}

    //generate new particles


    //particle ONE
    newParticle=PIC::ParticleBuffer::GetNewParticle();
    newParticleData=PIC::ParticleBuffer::GetParticleDataPointer(newParticle);
    PIC::ParticleBuffer::SetParticleAllocated((PIC::ParticleBuffer::byte*)newParticleData);

    nInjectedParticles++;
    PIC::BC::nInjectedParticles[_O_SPEC_]++;
    PIC::BC::ParticleProductionRate[_O_SPEC_]+=LocalParticleWeight/LocalTimeStep;

    PIC::ParticleBuffer::SetX(x,newParticleData);
    PIC::ParticleBuffer::SetV(velocityO1,newParticleData);
    PIC::ParticleBuffer::SetI(_O_SPEC_,newParticleData);


    //TEST!!!!!!!
//    PIC::ParticleBuffer::SetX(xTest,newParticleData);
    //TEST END

    PIC::ParticleBuffer::SetIndividualStatWeightCorrection(1.0,newParticleData);


    //inject the particle into the system
    //PIC::Mover::MoveParticleBoundaryInjection[0](newParticle,LocalTimeStep-TimeCounter,node,true);
    _PIC_PARTICLE_MOVER__MOVE_PARTICLE_BOUNDARY_INJECTION_(newParticle,LocalTimeStep-TimeCounter,node,true);

    //particle TWO
    newParticle=PIC::ParticleBuffer::GetNewParticle();
    newParticleData=PIC::ParticleBuffer::GetParticleDataPointer(newParticle);
    PIC::ParticleBuffer::SetParticleAllocated((PIC::ParticleBuffer::byte*)newParticleData);

    nInjectedParticles++;
    PIC::BC::nInjectedParticles[_O_SPEC_]++;
    PIC::BC::ParticleProductionRate[_O_SPEC_]+=LocalParticleWeight/LocalTimeStep;

    PIC::ParticleBuffer::SetX(x,newParticleData);
    PIC::ParticleBuffer::SetV(velocityO2,newParticleData);
    PIC::ParticleBuffer::SetI(_O_SPEC_,newParticleData);


    //TEST!!!!!!!
//    PIC::ParticleBuffer::SetX(xTest,newParticleData);
    //TEST END



    PIC::ParticleBuffer::SetIndividualStatWeightCorrection(1.0,newParticleData);


    //inject the particle into the system
    //PIC::Mover::MoveParticleBoundaryInjection[0](newParticle,LocalTimeStep-TimeCounter,node,true);
    _PIC_PARTICLE_MOVER__MOVE_PARTICLE_BOUNDARY_INJECTION_(newParticle,LocalTimeStep-TimeCounter,node,true);

    //increment the source rate counter
    PIC::VolumeParticleInjection::SourceRate[_O_SPEC_]+=2.0*node->block->GetLocalParticleWeight(_O_SPEC_)/LocalTimeStep;
    *(_O_SPEC_+(double*)(sampledLocalInjectionRateOffset+PIC::Mesh::collectingCellSampleDataPointerOffset+cell->GetAssociatedDataBufferPointer()))+=2.0*node->block->GetLocalParticleWeight(_O_SPEC_)/LocalTimeStep/cell->Measure;

         //sample production rate on the spherical mesh
         int el=SphericalSamplingMesh.GetSamplingElementNumber(x);
         if (el!=-1) {
             SphericalSamplingMesh.SamplingBuffer[2*_O_SPEC_+LocalSourceRateOffsetSamplingSphericalVolumeMesh][el]+=2.0*node->block->GetLocalParticleWeight(_O_SPEC_)/LocalTimeStep;

#if _PIC_DEBUGGER_MODE_ == _PIC_DEBUGGER_MODE_ON_
             if (!isfinite(SphericalSamplingMesh.SamplingBuffer[2*_O_SPEC_+LocalSourceRateOffsetSamplingSphericalVolumeMesh][el])) {
                 exit(__LINE__,__FILE__,"Error: Floating Point Exeption");
             }
#endif
}


       }

    return nInjectedParticles;
  }
double newMars::PhotoIonizationHotOFrequency(PIC::ParticleBuffer::byte *modelParticleData) {
    double x[3]={0.0,0.0,0.0},v[3]={0.0,0.0,0.0};
    double frequency=0.0;
    // The replay uses the prescribed heliocentric distance in AU. The name
    // is inherited from Hot O. The configured value is 1.381497 AU.
    const double SemiMajorDistance=Settings().distance;

    const double PhotoionizationTimeSolarMin=Settings().photoMin*pow(SemiMajorDistance,2); // [s] at 1AU: 2.2E6 from Lammer 03 or 3.7E6 from Hodges 00.
    //[s-1] at Mars: 8.89E-8 from Schunk 00 or 10.7E-8 from Modolo 05 or 11.7E-8 from Hodges 00.
    const double PhotoionizationTimeSolarMax=Settings().photoMax*pow(SemiMajorDistance,2); // [s] at 1AU: 1.7E6 from Hodges 00.
    //[s-1] at Mars: 2.73E-7 from Schunk 00 or 2.6E-7 from Hodges 00 or 31.25E-8 from Modolo 05.

    const double PhotoionizationTime=(PhotoionizationTimeSolarMin+PhotoionizationTimeSolarMax)/2;//solar moderate
    //const double PhotoionizationTime=PhotoionizationTimeSolarMin;//solar min
    //const double PhotoionizationTime=PhotoionizationTimeSolarMax;//solar max

    // The replay uses the same 350 km altitude for the global loss cutoff
    // and for padding the radius of the cylindrical nightside shadow.
    double IonopauseAltitude=Settings().ionopause;

    PIC::ParticleBuffer::GetV(v,modelParticleData);
    PIC::ParticleBuffer::GetX(x,modelParticleData);

double AltI=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2])-_RADIUS_(_TARGET_);
    //frequency=(1/PhotoionizationTime)*(1/pow(AltI,2));
    frequency=1/PhotoionizationTime;


    //determine the positon of the subsolar point (tilt angle = 25.19 deg)
    double Lat,Lon,xsun[3],xunit[3],x_proj;
    Lat=Settings().latitude*Pi/180; // Subsolar latitude in the replay's native frame.
    Lon=Settings().longitude*Pi/180;

    //unit vector for anti-subsolar point
    xunit[0]=-cos(Lat)*cos(Lon);
    xunit[1]=-cos(Lat)*sin(Lon);
    xunit[2]=-sin(Lat);

    //x_proj_to_anti-subsolar=unit_vec(unit_vec.x)
    xsun[0]=xunit[0]*(xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2]);
    xsun[1]=xunit[1]*(xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2]);
    xsun[2]=xunit[2]*(xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2]);

    x_proj=sqrt(pow((x[0]-xsun[0]),2)+pow((x[1]-xsun[1]),2)+pow((x[2]-xsun[2]),2));

    if (((xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2])>0.0)&&(x_proj<(_RADIUS_(_TARGET_)+IonopauseAltitude))) frequency=0.0;

    //if ((x[0]<0.0)&&((sqrt(x[1]*x[1]+x[2]*x[2]))<(_RADIUS_(_TARGET_)+IonopauseAltitude))) frequency=0.0;
    if ((sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2])-_RADIUS_(_TARGET_))<IonopauseAltitude) frequency=0.0;

    return frequency;
}


double newMars::ChargeExchangeHotOFrequency(PIC::ParticleBuffer::byte *modelParticleData) {
    double x[3]={0.0,0.0,0.0},v[3]={0.0,0.0,0.0};
    double frequency=0.0;
    double CXcrossSection=8.0E-20; //[m2] from Stebbings 64.
    double IonopauseAltitude=Settings().ionopause; // Same altitude and shadow rule as photoionization.


    double SolarWindProtonDensityx1EUV=2.5E6; //[m-3] from Lammer 03 from Selsis 02 or Zhang 93.
    double SolarWindSpeedx1EUV=4E5; //[m.s-1] from Lammer 03 or Zhang 93 from Newkirk 80.
    //    const double SolarWindProtonDensityx3EUV=8E6; //[m-3] from Lammer 03 from Selsis 02 or 6E6 from Zhang 93.
    //    const double SolarWindSpeedx3EUV=4.8E5; //[m.s-1] from Lammer 03 or 5E5 from Zhang from Newkirk 80.
    //    const double SolarWindProtonDensityx6EUV=4E7; //[m-3] from Lammer 03 from Selsis 02 or 4.3E6 from Zhang 93.
    //    const double SolarWindSpeedx6EUV=7E5; //[m.s-1] from Lammer 03 or Zhang 93 from Newkirk 80.

    double SolarWindProtonDensity=SolarWindProtonDensityx1EUV;
    double SolarWindSpeed=SolarWindSpeedx1EUV;


double AltI=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2])-_RADIUS_(_TARGET_);
    //frequency=CXcrossSection*SolarWindProtonDensity*SolarWindSpeed*(1/pow(AltI,2)); //[s-1]
    frequency=CXcrossSection*SolarWindProtonDensity*SolarWindSpeed; //[s-1]

    PIC::ParticleBuffer::GetV(v,modelParticleData);
    PIC::ParticleBuffer::GetX(x,modelParticleData);

    //determine the positon of the subsolar point (tilt angle = 25.19 deg)
    double Lat,Lon,xsun[3],xunit[3],x_proj;
    Lat=Settings().latitude*Pi/180;
    Lon=Settings().longitude*Pi/180;

    //unit vector for anti-subsolar point
    xunit[0]=-cos(Lat)*cos(Lon);
    xunit[1]=-cos(Lat)*sin(Lon);
    xunit[2]=-sin(Lat);

    //x_proj_to_anti-subsolar=unit_vec(unit_vec.x)
    xsun[0]=xunit[0]*(xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2]);
    xsun[1]=xunit[1]*(xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2]);
    xsun[2]=xunit[2]*(xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2]);

    x_proj=sqrt(pow((x[0]-xsun[0]),2)+pow((x[1]-xsun[1]),2)+pow((x[2]-xsun[2]),2));

    if (((xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2])>0.0)&&(x_proj<(_RADIUS_(_TARGET_)+IonopauseAltitude))) frequency=0.0;

    //if ((x[0]<0.0)&&((sqrt(x[1]*x[1]+x[2]*x[2]))<(_RADIUS_(_TARGET_)+IonopauseAltitude))) frequency=0.0;
    if ((sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2])-_RADIUS_(_TARGET_))<IonopauseAltitude) frequency=0.0;

    return frequency;
}


double newMars::ElectronImpactHotOFrequency(PIC::ParticleBuffer::byte *modelParticleData) {
    double x[3]={0.0,0.0,0.0},v[3]={0.0,0.0,0.0};
    double frequency=0.0;
    double IonopauseAltitude=Settings().ionopause; // Same altitude and shadow rule as photoionization.

    double SolarWindProtonDensityx1EUV=2.5E6; //[m-3] from Lammer 03 from Selsis 02 or Zhang 93.
    //    const double SolarWindProtonDensityx3EUV=8E6; //[m-3] from Lammer 03 from Selsis 02 or 6E6 from Zhang 93.
    //    const double SolarWindProtonDensityx6EUV=4E7; //[m-3] from Lammer 03 from Selsis 02 or 4.3E6 from Zhang 93.

    double SolarWindProtonDensity=SolarWindProtonDensityx1EUV;

    double SolarWindElectronDensityAboveBowShock=SolarWindProtonDensity; // m^-3.
    double SolarWindElectronDensityBehindBowShock=4*SolarWindProtonDensity; // m^-3.
    double frequencyPerIncidentElectronAboveBowShock=2E-14; //[m3.s-1] function of Te from Cravens 87.
    double frequencyPerIncidentElectronBehindBowShock=8E-14; //[m3.s-1] function of Te from Cravens 87.

    PIC::ParticleBuffer::GetV(v,modelParticleData);
    PIC::ParticleBuffer::GetX(x,modelParticleData);

    double Xf=0.6*_RADIUS_(_TARGET_);
    double L=2.081*_RADIUS_(_TARGET_);
    double epsi=1.026;
    double Ybs=sqrt(max((pow(epsi,2)-1)*pow((x[0]-Xf),2)-2*epsi*L*(x[0]-Xf)+pow(L,2),0.1));
    double YY=sqrt(x[1]*x[1]+x[2]*x[2]);

    if (YY<Ybs) {frequency=SolarWindElectronDensityBehindBowShock*frequencyPerIncidentElectronBehindBowShock;}
    else {frequency=SolarWindElectronDensityAboveBowShock*frequencyPerIncidentElectronAboveBowShock;}


double AltI=sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2])-_RADIUS_(_TARGET_);
//frequency=frequency*(1/pow(AltI,2));



    //determine the positon of the subsolar point (tilt angle = 25.19 deg)
    double Lat,Lon,xsun[3],xunit[3],x_proj;
    Lat=Settings().latitude*Pi/180;
    Lon=Settings().longitude*Pi/180;

    //unit vector for anti-subsolar point
    xunit[0]=-cos(Lat)*cos(Lon);
    xunit[1]=-cos(Lat)*sin(Lon);
    xunit[2]=-sin(Lat);

    //x_proj_to_anti-subsolar=unit_vec(unit_vec.x)
    xsun[0]=xunit[0]*(xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2]);
    xsun[1]=xunit[1]*(xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2]);
    xsun[2]=xunit[2]*(xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2]);

    x_proj=sqrt(pow((x[0]-xsun[0]),2)+pow((x[1]-xsun[1]),2)+pow((x[2]-xsun[2]),2));

    if (((xunit[0]*x[0]+xunit[1]*x[1]+xunit[2]*x[2])>0.0)&&(x_proj<(_RADIUS_(_TARGET_)+IonopauseAltitude))) frequency=0.0;

    //if ((x[0]<0.0)&&((sqrt(x[1]*x[1]+x[2]*x[2]))<(_RADIUS_(_TARGET_)+IonopauseAltitude))) frequency=0.0;
    if ((sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2])-_RADIUS_(_TARGET_))<IonopauseAltitude) frequency=0.0;

    return frequency;
}
