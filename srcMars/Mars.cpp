/*
 * newMars.cpp
 *
 *  Created on: Dec 6, 2011
 *      Author: vtenishe
 */
/*
 * $Log: Mars.cpp,v $
 * Revision 1.12  2016/09/11 20:39:17  yunilee
 * This version is for hot O corona simulation (especially for autumnal equinox solar minimum).
 * If ionization is OFF, it corresponds to the results in hot O paper (doi:10.1002/2015JE004890).
 * The simulation done for hot O paper uses 3396km for the planet's radius.
 * When using the M-GITM in the MAVEN SDC site, use 3388.25km.
 *
 * Revision 1.10  2016/03/24 21:16:56  yunilee
 * All the functions and parameters that have required manual chnages for different model species are now merged for a target-species switch in input file.
 * Mars codes (Mars.cpp Mars.h main.cpp) are now specie-dependent.
 * Model species is switchable by changing "SpeciesList" in input file (single/multispecies).
 * Modifications were made in the functions listed below:
 * 1. Production rate calculation function in Mars.h (double ProductionRateCaluclation_HotO, double Carbon::Rate)
 * 2. Independent namespaces are created for target species in Mars.h
 * 3. In Mars.cpp: Former is a wrapper function for latter (see below):
 * void newMars::ProductionRateCaluclation --> void newMars::SpeciesProductionRateCaluclation
 * long int newMars::HotAtomProduction_wrapper --> long int newMars::HotOxygen::HotOProduction, long int newMars::HotCarbon::HotCProduction
 * 4. main.cpp will now initialize species assigned by input file
 *
 * Working cases for current verstion: Hot O (Dissociative recombination of O2+), Hot C (Photodissociation of CO)
 *
 * Revision 1.9  2015/10/23 18:51:23  dborovik
 * reverting to the previous versions
 *
 * Revision 1.7  2015/05/26 14:56:27  vtenishe
 * a bug in the loop limits is fixed
 *
 * Revision 1.6  2015/03/31 22:40:30  vtenishe
 * the particle allocation flag is set when the new particle is generated
 *
 * Revision 1.5  2015/03/13 19:17:12  yunilee
 * Changes for Mars code initialization
 *
 * Revision 1.4  2014/11/25 04:52:40  vtenishe
 * few function calls are changed
 *
 * Revision 1.1  2014/10/27 16:32:04  yunilee
 * source files for mars simulation
 *
 * Revision 1.2  2013/03/06 21:42:08  ylee5
 * Te&Ti eqns from Dr.Bougher Fox93
 *
 * Revision 1.1  2013/03/06 21:40:30  ylee5
 *
 */
//The placeholder for the glocal variables of the Mars model


int maxLocalBackdroundDensityOffset=-1;

#include <atomic>
#include "rnd.h"
#include "pic.h"
#include "Mars.h"
#include "PhotolyticReactions.h"

int newMars::maxLocalCellOxigenProductionRateOffset=-1;//,newMars::maxLocalBackdroundDensityOffset=-1;
int newMars::minLocalCellOxigenProductionRateOffset=-1,newMars::minLocalBackdroundDensityOffset=-1;
int newMars::sampledLocalInjectionRateOffset=-1;
double *newMars::SampledEscapeRate=NULL;
double *newMars::IonizationRate=NULL;


//spherical mesh for sampling macroscopic parameters
cSphericalVolumeMesh newMars::SphericalSamplingMesh;

//cDataSetMTGCM newMars::Te,newMars::Ti,newMars::Tn,newMars::O,newMars::CO2,newMars::O2p,newMars::Un,newMars::Vn,newMars::Wn,newMars::COp,newMars::CO,newMars::E,newMars::TnEQU,newMars::OEQU,newMars::CO2EQU;
cDataSetMGITM newMars::Te,newMars::Ti,newMars::Tn,newMars::O,newMars::CO2,newMars::CO,newMars::N2,newMars::O2p,newMars::E,newMars::Un,newMars::Vn,newMars::Wn,newMars::COp;

//read the forward collision cross section data
//cDiffCrossSection newMars::ForwardCollisionCrossSection;

cDiffCrossSection ForwardCollisionCrossSection;
cDiffCrossSection_OCO2 ForwardCollisionCrossSection_OCO2;
// cDiffCrossSection_CCO2 ForwardCollisionCrossSection_CCO2;

//output sampled data to the spherical sampling mesh
int newMars::PrintVariableListSphericalVolumeMesh(FILE* fout) {
    fprintf(fout,"\"Theoretical O Production Rate\", \"O2p density\", \"Te\", \"Local Hot O Density\", \"Numerical Source Rate\"");
    
    return 5;
}

double newMars::GetSampledVariableSphericalSamplingMesh(int var,double* x,int el) {
    double res=0.0;
    
    const int spec=CarbonActive() ? _C_SPEC_ : _O_SPEC_;
    switch (var) {
        case 0:
            res=0.0;//ProductionRateCaluclation(x);
            break;
        case 1:
            res=O2p.Interpolate(x);
            break;
        case 2:
            res=Te.Interpolate(x);
            break;
            
        case 3:
            if (PIC::LastSampleLength!=0) {
                res=SphericalSamplingMesh.SamplingBuffer[2*spec+LocalDensityOffsetSamplingSphericalVolumeMesh][el]/PIC::LastSampleLength/SphericalSamplingMesh.GetVolumeSamplingElement(el);
            }
            break;
        case 4:
            if (PIC::LastSampleLength!=0) {
                res=SphericalSamplingMesh.SamplingBuffer[2*spec+LocalSourceRateOffsetSamplingSphericalVolumeMesh][el]/PIC::LastSampleLength/SphericalSamplingMesh.GetVolumeSamplingElement(el);
            }
            break;
            
        default:
            exit(__LINE__,__FILE__,"Error: the option is unknown");
    }
    
    return res;
}



int newMars::RequestSamplingData(int offset) {
  sampledLocalInjectionRateOffset=offset;
  return PIC::nTotalSpecies*sizeof(double);
}

int newMars::RequestStaticCellData(int offset) {
  maxLocalCellOxigenProductionRateOffset=offset;
    offset+=PIC::nTotalSpecies*sizeof(double);

  maxLocalBackdroundDensityOffset=offset;
  offset+=PIC::MolecularCollisions::BackgroundAtmosphere::GetTotalNumberBackgroundSpecies()*sizeof(double);

  minLocalCellOxigenProductionRateOffset=offset;
    offset+=PIC::nTotalSpecies*sizeof(double);

  minLocalBackdroundDensityOffset=offset;
  offset+=PIC::MolecularCollisions::BackgroundAtmosphere::GetTotalNumberBackgroundSpecies()*sizeof(double);

  return 2*(PIC::nTotalSpecies+PIC::MolecularCollisions::BackgroundAtmosphere::GetTotalNumberBackgroundSpecies())*sizeof(double);
}

  void newMars::OutputSampledModelData(int DataOutputFileNumber) {
    double buffer[PIC::nTotalSpecies*PIC::nTotalThreads];
    double TotalIonizationRate[PIC::nTotalSpecies*PIC::nTotalThreads];

      int s;
      
      //output data sampled on the spherical mesh
      char fname[300];
      sprintf(fname,"pic.SphericalMesh.out=%i.dat",DataOutputFileNumber);
      SphericalSamplingMesh.plot(fname);
      


    MPI_Gather(SampledEscapeRate,PIC::nTotalSpecies,MPI_DOUBLE,buffer,PIC::nTotalSpecies,MPI_DOUBLE,0,MPI_COMM_WORLD);
    MPI_Gather(IonizationRate,PIC::nTotalSpecies,MPI_DOUBLE,TotalIonizationRate,PIC::nTotalSpecies,MPI_DOUBLE,0,MPI_COMM_WORLD);

    if (PIC::ThisThread==0) {
      char ChemSymbol[_MAX_STRING_LENGTH_PIC_];

        
        
      for (int thread=1;thread<PIC::nTotalThreads;thread++) for (s=0;s<PIC::nTotalSpecies;s++) buffer[s]+=buffer[thread*PIC::nTotalSpecies+s];
      printf("Total escape rate: \n Specie \t Escape rate [s^{-1}]\n");

      for (s=0;s<PIC::nTotalSpecies;s++) {
        PIC::MolecularData::GetChemSymbol(ChemSymbol,s);
        printf("%s (s=%i):\t %e\n",ChemSymbol,s,buffer[s]/PIC::LastSampleLength);
      }

      printf("\n");
        
        
        for (int thread=1;thread<PIC::nTotalThreads;thread++) for (s=0;s<PIC::nTotalSpecies;s++) TotalIonizationRate[s]+=TotalIonizationRate[thread*PIC::nTotalSpecies+s];
        printf("Total Inoization rate: \n Specie \t Ionization rate [s^{-1}]\n");
        
        for (s=0;s<PIC::nTotalSpecies;s++) {
            PIC::MolecularData::GetChemSymbol(ChemSymbol,s);
            printf("%s (s=%i):\t %e\n",ChemSymbol,s,TotalIonizationRate[s]/PIC::LastSampleLength);
        }
        
        printf("\n");
        
    }

      if (PIC::SamplingMode==_RESTART_SAMPLING_MODE_) for (s=0;s<PIC::nTotalSpecies;s++) {
          
          
      SampledEscapeRate[s]=0.0;
      IonizationRate[s]=0.0;
          
      }
  }

  void newMars::PrintVariableList(FILE* fout,int DataSetNumber) {
    // The mesh invokes this callback for one species data set at a time.
    // The plot interpolator divides each physical cell rate by its volume
    // before filling the temporary plotting node at a mesh vertex.
    const char* symbol=(DataSetNumber>=0 && DataSetNumber<PIC::nTotalSpecies)
        ? PIC::MolecularData::GetChemSymbol(DataSetNumber) : "Mars";
    fprintf(fout,", \"%s source density maximum [m^-3 s^-1]\", \"%s source density minimum [m^-3 s^-1]\", "
                 "\"%s theoretical source density [m^-3 s^-1]\", \"%s sampled source density [m^-3 s^-1]\", "
                 "\"Electron temperature [K]\", \"Electron density [m^-3]\", \"O2+ density [m^-3]\"",
            symbol,symbol,symbol,symbol);

    for (int bspec=0;bspec<PIC::MolecularCollisions::BackgroundAtmosphere::GetTotalNumberBackgroundSpecies();bspec++) {
      fprintf(fout,", \"Minimum Background Desnity s=%i\", \"Maximum Background Desnity s=%i\"",bspec,bspec);
    }
  }

void newMars::SampleModelData() {
  //do nothing
}

void newMars::PrintData(FILE* fout,int DataSetNumber,CMPI_channel *pipe,int CenterNodeThread,PIC::Mesh::cDataCenterNode *CenterNode) {

  struct cDataExchengeBuffer {
    double NumericalLocalInjectionRate,TheoreticalLocalInjectionRate;
    double maxTheoreticalLocalInjectionRate,minTheoreticalLocalInjectionRate;
  };

  struct cBackgroundDensityBuffer {
    double minValue,maxValue;
  };

  int nBackgroundSpecies=PIC::MolecularCollisions::BackgroundAtmosphere::GetTotalNumberBackgroundSpecies();

  cDataExchengeBuffer buffer{};
  cBackgroundDensityBuffer BackgroundDensityBuffer[nBackgroundSpecies];

  if (pipe->ThisThread==CenterNodeThread) {
    if (Active(DataSetNumber)) {
      const auto* data=CenterNode->GetAssociatedDataBufferPointer();
      const auto* sampled=reinterpret_cast<const double*>(data+sampledLocalInjectionRateOffset+
                                                           PIC::Mesh::completedCellSampleDataPointerOffset);
      buffer.TheoreticalLocalInjectionRate=PIC::VolumeParticleInjection::GetCellInjectionRate(DataSetNumber,CenterNode);
      buffer.NumericalLocalInjectionRate=sampled[DataSetNumber];
      buffer.maxTheoreticalLocalInjectionRate=reinterpret_cast<const double*>(data+maxLocalCellOxigenProductionRateOffset)[DataSetNumber];
      buffer.minTheoreticalLocalInjectionRate=reinterpret_cast<const double*>(data+minLocalCellOxigenProductionRateOffset)[DataSetNumber];
    }

    for (int bspec=0;bspec<nBackgroundSpecies;bspec++) {
      BackgroundDensityBuffer[bspec].minValue=*(bspec+(double*)(minLocalBackdroundDensityOffset+CenterNode->GetAssociatedDataBufferPointer()));
      BackgroundDensityBuffer[bspec].maxValue=*(bspec+(double*)(maxLocalBackdroundDensityOffset+CenterNode->GetAssociatedDataBufferPointer()));
    }
  }


  if (pipe->ThisThread==0) {
    if (CenterNodeThread!=0) {
      pipe->recv((char*)&buffer,sizeof(cDataExchengeBuffer),CenterNodeThread);
      pipe->recv((char*)&BackgroundDensityBuffer,nBackgroundSpecies*sizeof(cBackgroundDensityBuffer),CenterNodeThread);
    }

    double *x=CenterNode->GetX();

    if (PIC::LastSampleLength!=0) buffer.NumericalLocalInjectionRate/=PIC::LastSampleLength;

    if (Te.DataValueDefined(x)==true) fprintf(fout,"%e  %e  %e  %e  %e  %e  %e  ",buffer.maxTheoreticalLocalInjectionRate,buffer.minTheoreticalLocalInjectionRate,buffer.TheoreticalLocalInjectionRate,buffer.NumericalLocalInjectionRate,Te.Interpolate(x),E.Interpolate(x),O2p.Interpolate(x));
    else  fprintf(fout,"0.0  0.0  0.0  0.0  0.0  0.0  0.0 ");

    for (int bspec=0;bspec<nBackgroundSpecies;bspec++) fprintf(fout,"%e  %e  ",BackgroundDensityBuffer[bspec].minValue,BackgroundDensityBuffer[bspec].maxValue);
  }
  else {
    pipe->send((char*)&buffer,sizeof(cDataExchengeBuffer));
    pipe->send((char*)&BackgroundDensityBuffer,nBackgroundSpecies*sizeof(cBackgroundDensityBuffer));
  }


}

void newMars::Interpolate(PIC::Mesh::cDataCenterNode** nodes,double* coefficients,int count,PIC::Mesh::cDataCenterNode* center) {
  auto* destination = center->GetAssociatedDataBufferPointer();
  for (int species=0; species<PIC::nTotalSpecies; ++species) {
    double sampled=0, theoretical=0, maximum=0;
    for (int i=0; i<count; ++i) {
      auto* data = nodes[i]->GetAssociatedDataBufferPointer();
      sampled += coefficients[i]*reinterpret_cast<double*>(data+sampledLocalInjectionRateOffset+PIC::Mesh::completedCellSampleDataPointerOffset)[species];
      theoretical += coefficients[i]*PIC::VolumeParticleInjection::GetCellInjectionRate(species,nodes[i])/nodes[i]->Measure;
      maximum = std::max(maximum,reinterpret_cast<double*>(data+maxLocalCellOxigenProductionRateOffset)[species]);
    }
    reinterpret_cast<double*>(destination+sampledLocalInjectionRateOffset+PIC::Mesh::completedCellSampleDataPointerOffset)[species]=sampled;
    reinterpret_cast<double*>(destination+PIC::Mesh::cDataCenterNode_static_data::LocalParticleVolumeInjectionRateOffset)[species]=theoretical;
    reinterpret_cast<double*>(destination+maxLocalCellOxigenProductionRateOffset)[species]=maximum;
  }
}

//PRODUCTION RATE
void newMars::ProductionRateCaluclation(bool *InjectionFlag,double *Rate, int iCellIndex,int jCellIndex,int kCellIndex,PIC::Mesh::cDataCenterNode *cell, cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
  if (SourceCache::RestoreCell(cell,InjectionFlag,Rate)) return;
  int spec;

  for (spec=0;spec<PIC::nTotalSpecies;spec++) {
    bool SingleSpeciesInjectionFlag;
    double SingleSpeciesProductionRate;

    SpeciesProductionRateCaluclation(spec,SingleSpeciesInjectionFlag,SingleSpeciesProductionRate,iCellIndex,jCellIndex,kCellIndex,cell,node);

    InjectionFlag[spec]=SingleSpeciesInjectionFlag;
    Rate[spec]=SingleSpeciesProductionRate;
  }
  SourceCache::RecordCell(cell,Rate);
}


void newMars::SpeciesProductionRateCaluclation(int spec,bool &InjectionFlag,double &Rate, int iCellIndex,int jCellIndex,int kCellIndex,PIC::Mesh::cDataCenterNode *cell, cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
  double xCenter[3]={0.0,0.0,0.0},dx[3]={0.0,0.0,0.0};

  if (node==NULL || !Active(spec)) {
    InjectionFlag=false;
    Rate=0.0;
    return;
  }

  cell->GetX(xCenter);

  dx[0]=(node->xmax[0]-node->xmin[0])/_BLOCK_CELLS_X_;
  dx[1]=(node->xmax[1]-node->xmin[1])/_BLOCK_CELLS_Y_;
  dx[2]=(node->xmax[2]-node->xmin[2])/_BLOCK_CELLS_Z_;

  const int bspecMax=PIC::MolecularCollisions::BackgroundAtmosphere::GetTotalNumberBackgroundSpecies();
  std::vector<double> row(CellSourceRowSize());
  IntegrateCellSource(spec,xCenter,dx,row.data());

  // Store the bounds where the birth and collision samplers read them.
  auto* data=cell->GetAssociatedDataBufferPointer();
  ((double*)(maxLocalCellOxigenProductionRateOffset+data))[spec]=row[1];
  ((double*)(minLocalCellOxigenProductionRateOffset+data))[spec]=row[2];
  for (int bspec=0;bspec<bspecMax;bspec++) {
    ((double*)(maxLocalBackdroundDensityOffset+data))[bspec]=row[3+bspec];
    ((double*)(minLocalBackdroundDensityOffset+data))[bspec]=row[3+bspecMax+bspec];
  }

  InjectionFlag=true;
  Rate=row[0];
}

int newMars::CellSourceRowSize() {
  return 3+2*PIC::MolecularCollisions::BackgroundAtmosphere::GetTotalNumberBackgroundSpecies();
}

// The source of one cell, as a pure function of the species, the cell centre
// and the cell size (m) and of the loaded atmosphere and tables. Any rank can
// therefore integrate any cell (SourceBalance.cpp). The row layout is the one
// of the source cache: [0] integrated rate in s^-1, [1] and [2] the largest
// and smallest local rate on the scan grid in m^-3 s^-1, then the largest and
// the smallest density of every background species in m^-3.
// The arithmetic and its order are those of the former cell routine.
void newMars::IntegrateCellSource(int spec,const double* xCenter,const double* dx,double* row) {
  double xmin[3],xmax[3];
  int iLevel,i,LastLevel=0;
  double LastResult=0.0,res;

  const int iLevelMax=spec==_C_SPEC_ ? 100 : 10;

  for (i=0;i<DIM;i++) xmin[i]=xCenter[i]-0.5*dx[i],xmax[i]=xCenter[i]+0.5*dx[i];

  // Resolve the species once. Quadrature and the extrema scan use exactly
  // the same local rate, with the original order and accumulation rules.
  double (*source)(cAtmospherePoint&)=ProductionRateCaluclation_HotO;
#if _C_SPEC_ >= 0
  if (spec==_C_SPEC_) source=Carbon::Rate;
#endif
#if _MARS_BACKGROUND_ATMOSPHERE_MODEL_ != _MARS_BACKGROUND_ATMOSPHERE_MODEL__MTGCM_
  exit(__LINE__,__FILE__,"Mars volume injection requires the configured MTGCM atmosphere");
#endif
  // Each quadrature node is a new position: convert it once for all the
  // fields the rate reads there.
  const auto evaluate=[source](double* x) { cAtmospherePoint point(x); return source(point); };
  for (iLevel=1;iLevel<iLevelMax;iLevel*=2) {
    res=Quadrature::Gauss::Cube::GaussLegendre(DIM,iLevel,evaluate,xmin,xmax);

    if (res>10.0) {
      if (fabs(LastResult-res)/res<0.01) {
        LastResult=res;
        LastLevel=iLevel;
        break;
      }
      else {
        LastResult=res;
        LastLevel=iLevel;
      }
    }
    else {
      LastResult=res;
      LastLevel=iLevel;
      break;
    }
  }

  //evaluate the maximum and minimum value of the oxigen production rate and lacal background density in a cell
  int j,k,bspec,bspecMax;
  double x[3],c;

  bspecMax=PIC::MolecularCollisions::BackgroundAtmosphere::GetTotalNumberBackgroundSpecies();
#if _C_SPEC_ >= 0
  const int parentSpecies=spec==_C_SPEC_ ? Carbon::PhotonParentSpecies() : -1;
#endif

  double* maxRate=row+1;
  double* minRate=row+2;
  double* maxBdens=row+3;
  double* minBdens=row+3+bspecMax;

  *maxRate=0.0;
  *minRate=-1.0;

  for (bspec=0;bspec<bspecMax;bspec++) maxBdens[bspec]=0.0,minBdens[bspec]=-1.0;

  iLevel=LastLevel+1; //increse the number of points to check for the min and max values

  for (i=0;i<iLevel;i++) {
    x[0]=xCenter[0]+(double(i)/double(iLevel-1)-0.5)*dx[0];

    for (j=0;j<iLevel;j++) {
      x[1]=xCenter[1]+(double(j)/double(iLevel-1)-0.5)*dx[1];

      for (k=0;k<iLevel;k++) {
        x[2]=xCenter[2]+(double(k)/double(iLevel-1)-0.5)*dx[2];
        // The rate and the neutral bounds share one conversion of x and
        // the field values they both read (bitwise equal to separate
        // Interpolate calls, so the visiting order does not matter).
        cAtmospherePoint point(x);

#if _C_SPEC_ >= 0
        if (parentSpecies>=0) {
          double parentDensity;
          const bool hasParent=UpdateBackgroundDensityExtrema(point,bspecMax,maxBdens,minBdens,
                                                               parentSpecies,&parentDensity);
          // An exact lower-bound point can be allowed for the source while
          // the neutral cutoff rejects it. Keep the original source lookup
          // in that case rather than substituting a background zero.
          c=hasParent ? Carbon::PhotonRateFromParentDensity(x,parentDensity) : source(point);
        }
        else
#endif
        {
          // The other reactions use their existing rate callbacks and the
          // original order of source and neutral samples.
          c=source(point);
          UpdateBackgroundDensityExtrema(point,bspecMax,maxBdens,minBdens);
        }

        if (*maxRate<c) *maxRate=c;
        if ((*minRate<0.0)||(*minRate>c)) *minRate=c;
      }
    }
  }

  row[0]=LastResult;
}

//BOUNDARY CONDITIONS
int newMars::ProcessOutsideDomainParticles(long int ptr,double* xInit,double* vInit,int nIntersectionFace,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>  *startNode) { //(long int ptr,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>  *startNode) {
  int spec;
  double rate;
  PIC::ParticleBuffer::byte *ParticleData;

  ParticleData=PIC::ParticleBuffer::GetParticleDataPointer(ptr);
  spec=PIC::ParticleBuffer::GetI(ParticleData);
  rate=PIC::ParticleBuffer::GetIndividualStatWeightCorrection(ParticleData)*startNode->block->GetLocalParticleWeight(spec)/startNode->block->GetLocalTimeStep(spec);

/*#if _MARS_ESCAPE_PARTICLES_COUNTING_MODE_ == _MARS_ESCAPE_PARTICLES_COUNTING_MODE__COUNT_ALL_
  SampledEscapeRate[spec]+=rate;
#elif  _MARS_ESCAPE_PARTICLES_COUNTING_MODE_ == _MARS_ESCAPE_PARTICLES_COUNTING_MODE__ESCAPE_SPEED_
*/
#if  _MARS_ESCAPE_PARTICLES_COUNTING_MODE_ == _MARS_ESCAPE_PARTICLES_COUNTING_MODE__ESCAPE_SPEED_
  double x[3],v[3];

  PIC::ParticleBuffer::GetX(x,ParticleData);
  PIC::ParticleBuffer::GetV(v,ParticleData);

  if (0.5*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2])>GravityConstant*_MASS_(_TARGET_)/sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2])) SampledEscapeRate[spec]+=rate;

#else
  exit(__LINE__,__FILE__,"Error: the option is not found");
#endif

  return _PARTICLE_DELETED_ON_THE_FACE_;
}
//HOT OXIGEN BLOCK


/*
//Total ionization of hot O corona
double newMars::IonizationHotO(PIC::ParticleBuffer::byte *modelParticleData) {
    double x[3]={0.0,0.0,0.0},v[3]={0.0,0.0,0.0};
    double localTimeStep;
    int spec;
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::Mesh::mesh->ParallelNodesDistributionList[PIC::Mesh::mesh->ThisThread];
    
    PIC::ParticleBuffer::GetV(v,modelParticleData);
    PIC::ParticleBuffer::GetX(x,modelParticleData);
    spec=PIC::ParticleBuffer::GetI(modelParticleData);
    localTimeStep=node->block->GetLocalTimeStep(spec);
    
    //    localTimeStep=node->block->GetLocalTimeStep(_O_SPEC_);
    
    double TotalIonizationFrequency=PhotoIonizationHotOFrequency(modelParticleData)+ChargeExchangeHotOFrequency(modelParticleData)+ElectronImpactHotOFrequency(modelParticleData);
    double p=1.0-exp(-localTimeStep*TotalIonizationFrequency);
    //    double p=1.0-exp(-1.0*TotalIonizationFrequency);
    
    //printf("%e, %i",localTimeStep,localTimeStep);
    //exit(__LINE__,__FILE__,"Timestep printing");
    
    return (rnd()<p)? true:false;
}*/


//default function for calculation of the lifetile
double newMars::TotalLifeTime(double *x,int spec,long int ptr,bool &ReactionAllowedFlag,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
    // The Mars processor uses a frequency in s^-1 in exp(-dt*nu). C
    // replay has no configured loss. Exit before evaluating any O term.
    ReactionAllowedFlag=Active(spec) && spec==_O_SPEC_;
    if (!ReactionAllowedFlag) return 0.0;
    auto* particle=PIC::ParticleBuffer::GetParticleDataPointer(ptr);
    return PhotoIonizationHotOFrequency(particle)+ChargeExchangeHotOFrequency(particle)+
           ElectronImpactHotOFrequency(particle);
}

//process particle chemical transformation
void newMars::PhotochemicalModelProcessor(long int ptr,long int& FirstParticleCell,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node) {
    int *ReactionProductsList,nReactionProducts;
    double *ReactionProductVelocity;
    int ReactionChannel,spec;
    bool PhotolyticReactionRoute;
    PIC::ParticleBuffer::byte *ParticleData;
    double vParent[3],xParent[3],ParentLifeTime;
    double rateI;

    
    
    //get the particle data
    ParticleData=PIC::ParticleBuffer::GetParticleDataPointer(ptr);
    spec=PIC::ParticleBuffer::GetI(ParticleData);
    PIC::ParticleBuffer::GetV(vParent,ParticleData);
    PIC::ParticleBuffer::GetX(xParent,ParticleData);
    
    rateI=PIC::ParticleBuffer::GetIndividualStatWeightCorrection(ParticleData)*node->block->GetLocalParticleWeight(spec)/node->block->GetLocalTimeStep(spec);
    
    bool PhotolyticReactionAllowedFlag;
    
    ParentLifeTime=TotalLifeTime(NULL,spec,ptr,PhotolyticReactionAllowedFlag,node);
    
//    exit(__LINE__,__FILE__,"test0");
    if (PhotolyticReactionAllowedFlag==false) {
        //no reaction occurs -> add the particle to the list
        //the particle is remain in the system
        PIC::ParticleBuffer::SetNext(FirstParticleCell,ptr);
        PIC::ParticleBuffer::SetPrev(-1,ptr);
        
 //   exit(__LINE__,__FILE__,"test0.5");
        if (FirstParticleCell!=-1) PIC::ParticleBuffer::SetPrev(ptr,FirstParticleCell);
        FirstParticleCell=ptr;
        return;
    }
    
    //exit(__LINE__,__FILE__,"test1");
  /*  //init the reaction tables
    static bool initflag=false;
    static double ProductionYieldTable[PIC::nTotalSpecies][PIC::nTotalSpecies];
    
    if (initflag==false) {
        int iParent,iProduct;
        initflag=true;
        
        for (iParent=0;iParent<PIC::nTotalSpecies;iParent++) for (iProduct=0;iProduct<PIC::nTotalSpecies;iProduct++) {
            ProductionYieldTable[iParent][iProduct]=0.0;
            
            if (PhotolyticReactions::ModelAvailable(iParent)==true) {
                ProductionYieldTable[iParent][iProduct]=PhotolyticReactions::GetSpeciesReactionYield(iProduct,iParent);
            }
        }
    }*/
    
    //inject the products of the reaction
    double ParentTimeStep,ParentParticleWeight;
    
#if  _SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_
    ParentParticleWeight=PIC::ParticleWeightTimeStep::GlobalParticleWeight[spec];
#else
    ParentParticleWeight=0.0;
    exit(__LINE__,__FILE__,"Error: the weight mode is node defined");
#endif
    
#if _SIMULATION_TIME_STEP_MODE_ == _SPECIES_DEPENDENT_GLOBAL_TIME_STEP_
    ParentTimeStep=PIC::ParticleWeightTimeStep::GlobalTimeStep[spec];
#else
    ParentTimeStep=node->block->GetLocalTimeStep(spec);
#endif
    
    
    //account for the parent particle correction factor
    ParentParticleWeight*=PIC::ParticleBuffer::GetIndividualStatWeightCorrection(ParticleData);
    
    //the particle buffer used to set-up the new particle data
    char tempParticleData[PIC::ParticleBuffer::ParticleDataLength];
    PIC::ParticleBuffer::SetParticleAllocated((PIC::ParticleBuffer::byte*)tempParticleData);
    
    //copy the state of the initial parent particle into the new-daugher particle (just in case....)
    PIC::ParticleBuffer::CloneParticle((PIC::ParticleBuffer::byte*)tempParticleData,ParticleData);
    
    for (int specProduct=0;specProduct<PIC::nTotalSpecies;specProduct++) if (specProduct!=spec) {
        double ProductTimeStep,ProductParticleWeight;
        double ModelParticleInjectionRate,TimeCounter=0.0,TimeIncrement,ProductWeightCorrection=1.0;
        int iProduct;
        long int newParticle;
        PIC::ParticleBuffer::byte *newParticleData;
        
        
#if  _SIMULATION_PARTICLE_WEIGHT_MODE_ == _SPECIES_DEPENDENT_GLOBAL_PARTICLE_WEIGHT_
        ProductParticleWeight=PIC::ParticleWeightTimeStep::GlobalParticleWeight[specProduct];
#else
        ProductParticleWeight=0.0;
        exit(__LINE__,__FILE__,"Error: the weight mode is node defined");
#endif
        
#if _SIMULATION_TIME_STEP_MODE_ == _SPECIES_DEPENDENT_GLOBAL_TIME_STEP_
        ProductTimeStep=PIC::ParticleWeightTimeStep::GlobalTimeStep[specProduct];
#else
        ProductTimeStep=node->block->GetLocalTimeStep(specProduct);
#endif
        
    /*
        double anpart=ProductionYieldTable[spec][specProduct]*(1.0-exp(-ProductTimeStep/ParentLifeTime))*ParentParticleWeight/ProductParticleWeight;
        int npart=(int)anpart;
        if (anpart-npart>rnd()) npart+=1;
        
        for (int n=0;n<npart;n++) {
            //generate model particle with spec=specProduct
            bool flag=false;
            
            do {
                //generate a reaction channel
                PhotolyticReactions::GenerateReactionProducts(spec,ReactionChannel,nReactionProducts,ReactionProductsList,ReactionProductVelocity);
                
                //check whether the products contain species with spec=specProduct
                for (iProduct=0;iProduct<nReactionProducts;iProduct++) if (ReactionProductsList[iProduct]==specProduct) {
                    flag=true;
                    break;
                }
            }
            while (flag==false);
   
   
            //determine the velocity of the product specie
            double x[3],v[3],c=rnd();
            
            for (int idim=0;idim<3;idim++) {
                x[idim]=xParent[idim];
                v[idim]=vParent[idim]+ReactionProductVelocity[idim+3*iProduct];
            }
            
            //generate a particle
            PIC::ParticleBuffer::SetX(x,(PIC::ParticleBuffer::byte*)tempParticleData);
            PIC::ParticleBuffer::SetV(v,(PIC::ParticleBuffer::byte*)tempParticleData);
            PIC::ParticleBuffer::SetI(specProduct,(PIC::ParticleBuffer::byte*)tempParticleData);
            
#if _INDIVIDUAL_PARTICLE_WEIGHT_MODE_ == _INDIVIDUAL_PARTICLE_WEIGHT_ON_
            PIC::ParticleBuffer::SetIndividualStatWeightCorrection(ProductWeightCorrection,(PIC::ParticleBuffer::byte*)tempParticleData);
#endif
            
            //apply condition of tracking the particle
#if _PIC_PARTICLE_TRACKER_MODE_ == _PIC_MODE_ON_
            PIC::ParticleTracker::InitParticleID(tempParticleData);
            PIC::ParticleTracker::ApplyTrajectoryTrackingCondition(x,v,specProduct,tempParticleData,(void*)node);
#endif
            
            
            //get and injection into the system the new model particle
            newParticle=PIC::ParticleBuffer::GetNewParticle(FirstParticleCell);
            newParticleData=PIC::ParticleBuffer::GetParticleDataPointer(newParticle);
            
            PIC::ParticleBuffer::CloneParticle(newParticleData,(PIC::ParticleBuffer::byte *)tempParticleData);
        }
     */
    }
    
            
            
    double probI=exp(-ParentTimeStep*ParentLifeTime);
    double randomN=rnd();

 //determine whether the parent particle is removed
    //if (rnd()<exp(-ParentTimeStep*ParentLifeTime)) {
   
 if (randomN<probI) {
        //the particle is remain in the system
        PIC::ParticleBuffer::SetNext(FirstParticleCell,ptr);
        PIC::ParticleBuffer::SetPrev(-1,ptr);
      
/* 
if (ParentLifeTime<3.0 && ParentLifeTime>0.0){ 
    printf("%e  %e  %e\n",ParentTimeStep,ParentLifeTime,probI);
    exit(__LINE__,__FILE__,"test2");
    }
*/
        if (FirstParticleCell!=-1) PIC::ParticleBuffer::SetPrev(ptr,FirstParticleCell);
        FirstParticleCell=ptr;
    }
    else {
        //the particle is removed from the system
        PIC::ParticleBuffer::DeleteParticle(ptr);
        IonizationRate[spec]+=rateI;
   // exit(__LINE__,__FILE__,"test3");
        
    }
}
/////////////////////////Ionization////////////////////////////////////////////////////////



   double newMars::LocalTimeStep(int spec,bool& TimeStepLimitationImposed, cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {


    if (!Active(spec)) {
      TimeStepLimitationImposed=false;
      return 0;
    }
    double Vmax=sqrt(newMars::HotOxygen::KineticEnergy/massO);
#if _C_SPEC_ >= 0
    if (spec==_C_SPEC_) Vmax=Carbon::MaximumSpeed();
#endif

    TimeStepLimitationImposed=true;

    double dx=(node->xmax[0]-node->xmin[0])/_BLOCK_CELLS_X_;

    if (DIM>1) dx=min(dx,(node->xmax[1]-node->xmin[1])/_BLOCK_CELLS_Y_);
    if (DIM>2) dx=min(dx,(node->xmax[2]-node->xmin[2])/_BLOCK_CELLS_Z_);

    return dx/Vmax;

  }


   void newMars::TotalParticleAcceleration(double *accl,int spec,long int ptr,double *x,double *v,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>  *startNode) {


     accl[0]=0.0,accl[1]=0.0,accl[2]=0.0;

   //  return;

     //the gravity force
     double r2=x[0]*x[0]+x[1]*x[1]+x[2]*x[2];
     double r=sqrt(r2);
     int idim;

       if (spec==_O_SPEC_) {
     for (idim=0;idim<DIM;idim++) {
       accl[idim]-=GravityConstant*_MASS_(_TARGET_)/r2*x[idim]/r;
     }
	}

       else if (spec==_C_SPEC_) {
     for (idim=0;idim<DIM;idim++) {
       accl[idim]-=GravityConstant*_MASS_(_TARGET_)/r2*x[idim]/r;
     }
	}
       else {
           exit(__LINE__,__FILE__,"Error: species is not defined");
       }


   }

//wrapper function
long int newMars::HotAtomProduction_wrapper(int iCellIndex,int jCellIndex,int kCellIndex,PIC::Mesh::cDataCenterNode *cell, cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node){
    long int count=0;
    if (Active(_O_SPEC_)) count+=HotOxygen::HotOProduction(iCellIndex,jCellIndex,kCellIndex,cell,node);
    if (Active(_C_SPEC_)) count+=HotCarbon::HotCProduction(iCellIndex,jCellIndex,kCellIndex,cell,node);
    return count;
}

namespace {
std::atomic<unsigned long long> sourceEnvelopeViolations{0};
}

double newMars::CheckSourceEnvelope(int species, double rate, double maximum) {
    const double ratio=rate/maximum;
    if (!std::isfinite(ratio) || ratio>1.0) ++sourceEnvelopeViolations;
    return ratio; // Preserve the historical single-species acceptance rule for replay.
}

void newMars::ReportEnvelopeViolations() {
    unsigned long long local=sourceEnvelopeViolations.load(), total=0;
    MPI_Reduce(&local,&total,1,MPI_UNSIGNED_LONG_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
    if (PIC::ThisThread==0) std::cout<<"Mars source envelope violations (legacy replay): "<<total<<std::endl;
}
