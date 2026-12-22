
//$Id$

/*
 * BoundaryInjection.cpp
 *
 *  Created on: Nov 18, 2016
 *      Author: vtenishe
 */


#include "pic.h"

#if defined(AMPS_ORBITER_NORMAL_FLUX) && AMPS_ORBITER_NORMAL_FLUX == _PIC_MODE_ON_
#include "NormalFlux.h"
#endif

namespace {

// All three consumers use the same number flux per unit area. This
// keeps the Poisson rate and constant-weight normalization consistent.
double UpstreamFaceNumberFlux(int species, double* outwardNormal) {
#if defined(AMPS_ORBITER_NORMAL_FLUX) && AMPS_ORBITER_NORMAL_FLUX == _PIC_MODE_ON_
  static_assert(DIM == 3, "Orbiter normal-flux injection requires a 3-D mesh");
  double flux;
  if (!Orbiter::NormalFlux::FaceNumberFlux(
          Orbiter::UpstreamBC::NumberDensity[species], Orbiter::UpstreamBC::Temperature,
          PIC::MolecularData::GetMass(species), Kbol, Orbiter::UpstreamBC::Velocity,
          outwardNormal, flux)) {
    exit(__LINE__, __FILE__, "Invalid Orbiter upstream state or overflow in normal number flux");
  }
  return flux;
#else
  return PIC::BC::CalculateInjectionRate_MaxwellianDistribution(
      Orbiter::UpstreamBC::NumberDensity[species], Orbiter::UpstreamBC::Temperature,
      Orbiter::UpstreamBC::Velocity, outwardNormal, species);
#endif
}

}  // namespace


bool Orbiter::UpstreamBC::BoundingBoxParticleInjectionIndicator(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode) {
   bool ExternalFaces[6];
   double ExternalNormal[3];
   int nface;

#if defined(AMPS_ORBITER_NORMAL_FLUX) && AMPS_ORBITER_NORMAL_FLUX == _PIC_MODE_ON_
   if (PIC::ThisThread == 0) {
     static const bool reported = [] {
       printf("$PREFIX: GOCE normal-flux injection enabled (native normal support +/-10 thermal units)\n");
       return true;
     }();
     (void)reported;
   }
   if (!UpstreamSourceMode) return false;
#endif

   if (PIC::Mesh::mesh->ExternalBoundaryBlock(startNode,ExternalFaces)==_EXTERNAL_BOUNDARY_BLOCK_) {
     for (nface=0;nface<2*DIM;nface++) if (ExternalFaces[nface]==true) {
       startNode->GetExternalNormal(ExternalNormal,nface);

#if defined(AMPS_ORBITER_NORMAL_FLUX) && AMPS_ORBITER_NORMAL_FLUX == _PIC_MODE_ON_
       if (Orbiter::NormalFlux::AnySpeciesEnters(PIC::nTotalSpecies,
           [&](int species) { return UpstreamFaceNumberFlux(species, ExternalNormal); })) return true;
#else
       // Historical mode used the rate of the last species.
       if (UpstreamFaceNumberFlux(PIC::nTotalSpecies-1, ExternalNormal)>0.0) return true;
#endif
     }
   }

   return false;
 }

//injection of model particles through the faces of the bounding box
long int Orbiter::UpstreamBC::BoundingBoxInjection(int spec,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode) {
   bool ExternalFaces[6];
   double ParticleWeight,LocalTimeStep,TimeCounter,ExternalNormal[3],x[3],x0[3],e0[3],e1[3],c0,c1;
   int nface,idim;
   long int newParticle;
   PIC::ParticleBuffer::byte *newParticleData;
   long int nInjectedParticles=0;
   double v[3];
   double ModelParticlesInjectionRate;

   if (PIC::Mesh::mesh->ExternalBoundaryBlock(startNode,ExternalFaces)==_EXTERNAL_BOUNDARY_BLOCK_) {
     ParticleWeight=startNode->block->GetLocalParticleWeight(spec);
     LocalTimeStep=startNode->block->GetLocalTimeStep(spec);


     for (nface=0;nface<2*DIM;nface++) if (ExternalFaces[nface]==true) {
       startNode->GetExternalNormal(ExternalNormal,nface);
       TimeCounter=0.0;

       ModelParticlesInjectionRate=UpstreamFaceNumberFlux(spec,ExternalNormal);

       if (ModelParticlesInjectionRate>0.0) {
         ModelParticlesInjectionRate*=startNode->GetBlockFaceSurfaceArea(nface)/ParticleWeight;

         PIC::Mesh::mesh->GetBlockFaceCoordinateFrame_3D(x0,e0,e1,nface,startNode);

         #if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
         #pragma omp parallel default(none)  shared(ParticleWeight,PIC::BC::nInjectedParticles,PIC::BC::ParticleProductionRate,PIC::BC::ParticleMassProductionRate,nInjectedParticles,ModelParticlesInjectionRate,LocalTimeStep,x0,e0,e1,Orbiter::UpstreamBC::Velocity,Orbiter::UpstreamBC::Temperature,ExternalNormal,spec,startNode) \
           private (idim,c0,c1,x,v,newParticle,newParticleData) firstprivate (TimeCounter)
           {
             #pragma omp single
             {
         #endif //_COMPILATION_MODE_

         while ((TimeCounter+=-log(rnd())/ModelParticlesInjectionRate)<LocalTimeStep) {
           //increment the particle counter
           nInjectedParticles++;

           PIC::BC::nInjectedParticles[spec]++;
           PIC::BC::ParticleProductionRate[spec]+=ParticleWeight/LocalTimeStep;
           PIC::BC::ParticleMassProductionRate[spec]+=ParticleWeight*PIC::MolecularData::GetMass(spec)/LocalTimeStep;

           #if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
           #pragma omp task default (none) shared(ModelParticlesInjectionRate,LocalTimeStep,x0,e0,e1,Orbiter::UpstreamBC::Velocity,Orbiter::UpstreamBC::Temperature,ExternalNormal,spec,startNode) \
             private (idim,c0,c1,x,v,newParticle,newParticleData) firstprivate (TimeCounter)
             {
           #endif //_COMPILATION_MODE_

           //generate the new particle position on the face
           for (idim=0,c0=rnd(),c1=rnd();idim<DIM;idim++) x[idim]=x0[idim]+c0*e0[idim]+c1*e1[idim];

           //generate a particle
           newParticle=PIC::ParticleBuffer::GetNewParticle();
           newParticleData=PIC::ParticleBuffer::GetParticleDataPointer(newParticle);


           //generate particles' velocity
           PIC::Distribution::InjectMaxwellianDistribution(v,Orbiter::UpstreamBC::Velocity,Orbiter::UpstreamBC::Temperature,ExternalNormal,spec,-1);

           PIC::ParticleBuffer::SetX(x,newParticleData);
           PIC::ParticleBuffer::SetV(v,newParticleData);
           PIC::ParticleBuffer::SetI(spec,newParticleData);
           PIC::ParticleBuffer::SetIndividualStatWeightCorrection(1.0,newParticleData);

           //inject the particle into the system
           _PIC_PARTICLE_MOVER__MOVE_PARTICLE_TIME_STEP_(newParticle,LocalTimeStep-TimeCounter,startNode);

           //end task
           #if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
             }
           #endif
         }

         //end OpenMP parallel section
         #if _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
         }}
         #endif

       }

     }
   }

   return nInjectedParticles;
 }

long int Orbiter::UpstreamBC::BoundingBoxInjection(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode) {
  long int nInjectedParticles=0;

  if (UpstreamSourceMode==true) for (int s=0;s<PIC::nTotalSpecies;s++) nInjectedParticles+=BoundingBoxInjection(s,startNode);

  return nInjectedParticles;
}

double Orbiter::UpstreamBC::BoundingBoxInjectionRate(int spec,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode) {

  bool ExternalFaces[6];
  double ExternalNormal[3],BlockSurfaceArea;
  int nface;

  if (UpstreamSourceMode==false)  return 0.0;

  //calculate the soruce rate
  double ModelParticlesInjectionRate=0.0;

  if (PIC::Mesh::mesh->ExternalBoundaryBlock(startNode,ExternalFaces)==_EXTERNAL_BOUNDARY_BLOCK_) {
    for (nface=0;nface<2*DIM;nface++) if (ExternalFaces[nface]==true) {
      startNode->GetExternalNormal(ExternalNormal,nface);
      BlockSurfaceArea=startNode->GetBlockFaceSurfaceArea(nface);
      ModelParticlesInjectionRate+=BlockSurfaceArea*UpstreamFaceNumberFlux(spec,ExternalNormal);
    }
  }

  return ModelParticlesInjectionRate;
}


