#include <algorithm>
#include <climits>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <vector>

#include "pic.h"
#include "FacetForces.h"
#include "src/general/input/amps_input_digest.h"

bool Orbiter::FacetForces::Enabled=false;

namespace {

// Store the vector force on the body, its absolute sum for error bounds,
// the time-weighted particle hit rate and the signed gas energy rate.
// Local-normal and tangential vectors use the fixed native face normal at
// output, since projection onto one fixed normal commutes with averaging.
constexpr int Force=0, AbsForce=3, HitRate=6, GasPower=7, AbsGasPower=8, Fields=9;
std::vector<double> sums;
std::vector<long long> hits;
std::size_t rowsPerThread=0;
std::string geometryDigest;
bool firstWindow=true;

const char *ForceHeader=
  "output_number,sample_length_iterations,geometry_sha256,face_index,species,hits,hit_rate_s-1,"
  "fx_N,fy_N,fz_N,abs_fx_N,abs_fy_N,abs_fz_N,normal_fx_N,normal_fy_N,normal_fz_N,"
  "tangential_fx_N,tangential_fy_N,tangential_fz_N,gas_translational_power_W,"
  "wall_translational_power_W,abs_gas_translational_power_W\n";

void SetOutputPrecision(std::ios &out) {
  out.imbue(std::locale::classic());
  out.precision(std::numeric_limits<double>::max_digits10);
}

void CheckWrite(std::ofstream &file,const std::string &path) {
  file.close();
  if (!file) exit(__LINE__,__FILE__,("Error writing Orbiter facet diagnostics to "+path).c_str());
}

}

void Orbiter::FacetForces::Init() {
  const int nFaces=CutCell::nBoundaryTriangleFaces;
  const int nSpecies=PIC::nTotalSpecies;
  const int nThreads=PIC::nTotalThreadsOpenMP;
  if (nFaces<=0 || nSpecies<=0 || nThreads<=0 ||
      static_cast<std::size_t>(nFaces)>INT_MAX/Fields/static_cast<std::size_t>(nSpecies)) {
    exit(__LINE__,__FILE__,"Orbiter facet forces require a nonempty mesh and an MPI-sized diagnostic buffer");
    return;
  }
  rowsPerThread=static_cast<std::size_t>(nFaces)*nSpecies;
  const auto threads=static_cast<std::size_t>(nThreads);
  if (rowsPerThread>sums.max_size()/Fields/threads || rowsPerThread>hits.max_size()/threads) {
    exit(__LINE__,__FILE__,"Orbiter facet force buffer size exceeds host indexing capacity");
    return;
  }
  sums.assign(rowsPerThread*Fields*threads,0.0);
  hits.assign(rowsPerThread*threads,0);

  // Use the native array order, which the current readers put in Temp_ID.
  // MeshFileID and attribute retain the reader's meanings. A digest of the
  // exact output geometry (including the repaired outward normals) both
  // names the record and prevents MPI from reducing unmatched triangles.
  std::ostringstream geometry;
  SetOutputPrecision(geometry);
  geometry<<"face_index,mesh_file_id,attribute,area_m2,nx,ny,nz,x0_m,y0_m,z0_m,x1_m,y1_m,z1_m,x2_m,y2_m,z2_m\n";
  for (int i=0;i<nFaces;++i) {
    const auto &face=CutCell::BoundaryTriangleFaces[i];
    const auto *normal=face.ExternalNormal;
    const double normalLength=std::hypot(normal[0],normal[1],normal[2]);
    if (face.Temp_ID!=i || !std::isfinite(face.SurfaceArea) || face.SurfaceArea<=0.0 ||
        !std::isfinite(normalLength) || std::abs(normalLength-1.0)>64*std::numeric_limits<double>::epsilon()) {
      exit(__LINE__,__FILE__,"Orbiter facet forces require indexed faces with positive area and unit outward normals");
      return;
    }
    geometry<<i<<','<<face.MeshFileID<<','<<face.attribute<<','<<face.SurfaceArea;
    for (int axis=0;axis<3;++axis) geometry<<','<<normal[axis];
    for (const auto *vertex : {face.x0Face,face.x1Face,face.x2Face}) {
      for (int axis=0;axis<3;++axis) {
        if (!std::isfinite(vertex[axis])) {
          exit(__LINE__,__FILE__,"Orbiter facet forces require finite triangle coordinates");
          return;
        }
        geometry<<','<<vertex[axis];
      }
    }
    geometry<<'\n';
  }
  const std::string csv=geometry.str();
  geometryDigest=AMPS::InputDigest::Sha256Hex(csv);
  std::string rootDigest=geometryDigest;
  MPI_Bcast(rootDigest.data(),static_cast<int>(rootDigest.size()),MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
  const int agrees=geometryDigest==rootDigest ? 1 : 0;
  int allAgree=0;
  MPI_Allreduce(&agrees,&allAgree,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
  if (allAgree!=1) {
    exit(__LINE__,__FILE__,"Orbiter facet geometry differs between MPI ranks");
    return;
  }
  if (PIC::ThisThread==0) {
    const std::string path=std::string(PIC::OutputDataFileDirectory)+"/facet-geometry.csv";
    std::ofstream file(path,std::ios::binary | std::ios::trunc);
    file<<csv;
    CheckWrite(file,path);
  }
}

void Orbiter::FacetForces::AddHit(const CutCell::cTriangleFace &face,int species,int thread,
    const double *force,double hitRate,double gasPower) {
  const int i=face.Temp_ID;
  if (i<0 || i>=CutCell::nBoundaryTriangleFaces || &CutCell::BoundaryTriangleFaces[i]!=&face) {
    exit(__LINE__,__FILE__,"Orbiter facet force sample received a face outside the loaded mesh");
    return;
  }
  const std::size_t row=thread*rowsPerThread+static_cast<std::size_t>(i)*PIC::nTotalSpecies+species;
  double *sum=sums.data()+row*Fields;
  for (int axis=0;axis<3;++axis) {
    sum[Force+axis]+=force[axis];
    sum[AbsForce+axis]+=std::abs(force[axis]);
  }
  sum[HitRate]+=hitRate;
  sum[GasPower]+=gasPower;
  sum[AbsGasPower]+=std::abs(gasPower);
  ++hits[row];
}

void Orbiter::FacetForces::OutputAndReset(int outputNumber,long sampleLength) {
  if (sampleLength<=0) {
    exit(__LINE__,__FILE__,"Orbiter facet force output requires a positive sample length");
    return;
  }
  const int nRows=static_cast<int>(rowsPerThread);
  const int nFields=nRows*Fields; // Init verifies the MPI count fits in int.
  for (int thread=1;thread<PIC::nTotalThreadsOpenMP;++thread) {
    const auto offset=static_cast<std::size_t>(thread)*rowsPerThread;
    for (int i=0;i<nFields;++i) sums[i]+=sums[offset*Fields+i];
    for (int i=0;i<nRows;++i) hits[i]+=hits[offset+i];
  }
  // Use rank zero's thread-zero segment as the receive buffer. The other
  // ranks need only their own accumulators. This follows the original
  // drag reductions so the latter keep their collective order.
  const bool root=PIC::ThisThread==0;
  MPI_Reduce(root ? MPI_IN_PLACE : sums.data(),root ? sums.data() : nullptr,
      nFields,MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Reduce(root ? MPI_IN_PLACE : hits.data(),root ? hits.data() : nullptr,
      nRows,MPI_LONG_LONG,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);

  if (root) {
    const std::string path=std::string(PIC::OutputDataFileDirectory)+"/facet-forces.csv";
    std::ofstream file(path,firstWindow ? std::ios::trunc : std::ios::app);
    SetOutputPrecision(file);
    if (firstWindow) file<<ForceHeader;
    const double length=static_cast<double>(sampleLength);
    for (int i=0;i<CutCell::nBoundaryTriangleFaces;++i) {
      const auto *normal=CutCell::BoundaryTriangleFaces[i].ExternalNormal;
      for (int s=0;s<PIC::nTotalSpecies;++s) {
        const std::size_t row=static_cast<std::size_t>(i)*PIC::nTotalSpecies+s;
        const double *sum=sums.data()+row*Fields;
        const double force[3]={sum[Force]/length,sum[Force+1]/length,sum[Force+2]/length};
        const double normalForce=force[0]*normal[0]+force[1]*normal[1]+force[2]*normal[2];
        const double gasPower=sum[GasPower]/length;
        file<<outputNumber<<','<<sampleLength<<','<<geometryDigest<<','<<i<<','
            <<PIC::MolecularData::GetChemSymbol(s)<<','<<hits[row]<<','<<sum[HitRate]/length;
        for (double value : force) file<<','<<value;
        for (int axis=0;axis<3;++axis) file<<','<<sum[AbsForce+axis]/length;
        for (int axis=0;axis<3;++axis) file<<','<<normalForce*normal[axis];
        for (int axis=0;axis<3;++axis) file<<','<<force[axis]-normalForce*normal[axis];
        file<<','<<gasPower<<','<<-gasPower<<','<<sum[AbsGasPower]/length<<'\n';
      }
    }
    CheckWrite(file,path);
    firstWindow=false;
  }
  std::fill(sums.begin(),sums.end(),0.0);
  std::fill(hits.begin(),hits.end(),0);
}
