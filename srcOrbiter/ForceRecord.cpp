//$Id$
//The machine-readable force record of the Orbiter application (ForceRecord.h; change 1c of
//studies/spacecraft_drag/CAMPAIGN_PLAN.md, WP1). The record is plain JSON built here as text: the values are numbers,
//arrays of numbers and short strings, so no JSON library is needed.

#include <cmath>
#include <cstdio>
#include <string>

#include "pic.h"
#include "Surface.h"
#include "OrbiterMaterialInput.h"
#include "OrbiterRuntimeInput.h"
#include "ProjectionRaster.h"
#include "ForceRecord.h"

namespace {
  namespace D=Orbiter::Sampling::DragCoefficient;

  //a number with 17 significant digits (a binary64 value is read back exactly); JSON has no NaN or infinity, so a value
  //that is not finite is written as null
  std::string Number(double x) {
    if (!std::isfinite(x)) return "null";

    char buf[40];
    snprintf(buf,sizeof(buf),"%.17g",x);
    return buf;
  }

  std::string Integer(long long n) {
    char buf[32];
    snprintf(buf,sizeof(buf),"%lld",n);
    return buf;
  }

  //a JSON string: the quote, the backslash and the control characters are escaped (paths and names are copied as bytes)
  std::string Text(const std::string &s) {
    std::string res="\"";

    for (unsigned char c : s) {
      if (c=='"') res+="\\\"";
      else if (c=='\\') res+="\\\\";
      else if (c<0x20) {
        char buf[8];
        snprintf(buf,sizeof(buf),"\\u%04x",c);
        res+=buf;
      }
      else res+=(char)c;
    }

    return res+"\"";
  }

  std::string Vector(const double *x) {
    return "["+Number(x[0])+","+Number(x[1])+","+Number(x[2])+"]";
  }

  //the statistical part of a species or of the total from the sums of the products dp_i dp_j over the hits:
  //covariance of the mean force C_ij = sum(dp_i dp_j)/L^2 [N^2], sigma_i = sqrt(C_ii) [N]
  std::string Covariance(const double *xx_yy_zz_xy_xz_yz,double L) {
    const double *p=xx_yy_zz_xy_xz_yz;
    const double c[3][3]={{p[0],p[3],p[4]},{p[3],p[1],p[5]},{p[4],p[5],p[2]}};
    const double sigma[3]={sqrt(c[0][0])/L,sqrt(c[1][1])/L,sqrt(c[2][2])/L};
    std::string res="\"force_covariance_N2\":[";

    for (int i=0;i<3;i++) {
      double row[3];

      for (int j=0;j<3;j++) row[j]=c[i][j]/(L*L);
      res+=Vector(row)+(i<2 ? "," : "");
    }

    return res+"],\"sigma_force_N\":"+Vector(sigma);
  }
}

void Orbiter::Sampling::DragCoefficient::ForceRecord::Write(const cSample &r) {
  const int nSpecies=PIC::nTotalSpecies;
  const double L=(double)r.SampleLength;
  const double *U=Orbiter::UpstreamBC::Velocity;
  const double speed=sqrt(U[0]*U[0]+U[1]*U[1]+U[2]*U[2]);
  std::string json;

  //the sample
  json+="{\"schema\":\"amps-orbiter-force-record/1\"";
  json+=",\"output_number\":"+Integer(r.OutputNumber);
  json+=",\"sample_length_iterations\":"+Integer(r.SampleLength);
  json+=",\"mpi_processes\":"+Integer(PIC::nTotalThreads);
  json+=",\"openmp_threads_per_process\":"+Integer(PIC::nTotalThreadsOpenMP);

  if (Orbiter::RuntimeInput::Seed>0) {
    json+=",\"random_seed\":{\"run_seed\":"+Integer(Orbiter::RuntimeInput::Seed)+
        ",\"rank_seed_rule\":\"1+((run_seed-1+rank) mod 2147483647)\"}";
  }
  else {
    //the run was not reseeded: every MPI process keeps the generator's built-in state (OrbiterRuntimeInput.h)
    json+=",\"random_seed\":null";
  }

  //the runtime input and the gas-surface interaction, when a runtime input was loaded
  if (Orbiter::RuntimeInput::Loaded) {
    json+=",\"runtime_input\":{\"path\":"+Text(Orbiter::RuntimeInput::LoadedPath)+",\"case\":"+Text(Orbiter::RuntimeInput::SelectedCase);
    if (!Orbiter::RuntimeInput::SelectedWall.empty()) {
      json+=",\"wall\":"+Text(Orbiter::RuntimeInput::SelectedWall)+
          ",\"resolved_sha256\":"+Text(Orbiter::RuntimeInput::ResolvedDigest);
    }
    json+="}";
    if (Orbiter::Materials::Enabled()) {
      json+=",\"gas_surface_interaction\":"+Orbiter::Materials::ConfigurationJson();
    }
    else {
      json+=",\"gas_surface_interaction\":{\"wall_temperature_k\":"+Number(Surface::Temperature::Isothremal::Temp)+",\"model\":{";

      for (int s=0;s<nSpecies;s++) {
        json+=std::string(s>0 ? "," : "")+Text(PIC::MolecularData::GetChemSymbol(s))+":"+Text(Surface::Model::Name(Surface::Model::Selected[s]));
      }

      json+="}}";
    }
  }
  else json+=",\"runtime_input\":null,\"gas_surface_interaction\":null";

  //the frame, the inflow and the reference area
  json+=",\"frame\":\"the Cartesian axes of the surface mesh as read (after SurfaceMeshScalingFactor), SI units; "
      "force_N is the force exerted by the gas on the body\"";
  json+=",\"inflow\":{\"velocity_m_s\":"+Vector(U)+",\"speed_m_s\":"+Number(speed)+
      ",\"temperature_k\":"+Number(Orbiter::UpstreamBC::Temperature)+",\"mass_density_kg_m-3\":"+Number(r.MassDensity)+",\"species\":[";

  for (int s=0;s<nSpecies;s++) {
    json+=std::string(s>0 ? "," : "")+"{\"name\":"+Text(PIC::MolecularData::GetChemSymbol(s))+
        ",\"number_density_m-3\":"+Number(Orbiter::UpstreamBC::NumberDensity[s])+",\"mass_kg\":"+Number(PIC::MolecularData::GetMass(s))+"}";
  }

  json+="]},\"projected_area_m2\":"+Number(r.ProjectionArea);
  if (Orbiter::Projection::Configured) {
    json+=",\"projection\":{\"method\":"+Text(Orbiter::Projection::PixelCenter ? "pixel_center" : "legacy")+
        ",\"pixels\":"+Integer(Orbiter::Projection::Pixels)+
        ",\"write_map\":"+(Orbiter::Projection::WriteMap ? "true" : "false")+"}";
  }
  json+=",\"statistics\":\"covariance = sum over hits of dp_i dp_j / L^2: exact for independent hits (no molecule hits the "
      "body twice, e.g. a convex body); for a concave body use replicates with different run.seed\"";

  //per species: the sums of change 1b
  double totalProducts[6]={0.0,0.0,0.0,0.0,0.0,0.0};
  long long totalHits=0;

  json+=",\"species\":[";

  for (int s=0;s<nSpecies;s++) {
    const double *p=r.SpeciesSums+s*nSpeciesSumFields;
    const double sum[3]={p[SpeciesSumDpX],p[SpeciesSumDpY],p[SpeciesSumDpZ]};
    const double abssum[3]={p[SpeciesSumAbsDpX],p[SpeciesSumAbsDpY],p[SpeciesSumAbsDpZ]};
    const double force[3]={sum[0]/L,sum[1]/L,sum[2]/L};
    const double products[6]={p[SpeciesSumDpXX],p[SpeciesSumDpYY],p[SpeciesSumDpZZ],p[SpeciesSumDpXY],p[SpeciesSumDpXZ],p[SpeciesSumDpYZ]};
    const double drag=(speed>0.0) ? (U[0]*sum[0]+U[1]*sum[1]+U[2]*sum[2])/(speed*L) : 0.0;

    for (int i=0;i<6;i++) totalProducts[i]+=products[i];
    totalHits+=r.SpeciesHits[s];

    json+=std::string(s>0 ? "," : "")+"{\"name\":"+Text(PIC::MolecularData::GetChemSymbol(s));
    json+=",\"hits\":"+Integer(r.SpeciesHits[s]);
    json+=",\"hit_rate_s-1\":"+Number(p[SpeciesSumFlux]/L);
    json+=",\"momentum_rate_sum_N\":"+Vector(sum);
    json+=",\"abs_momentum_rate_sum_N\":"+Vector(abssum);
    json+=",\"force_N\":"+Vector(force);
    json+=","+Covariance(products,L);
    json+=",\"drag_N\":"+Number(drag);
    json+=",\"sigma_drag_N\":"+Number(sqrt(p[SpeciesSumDpProjection2])/L);
    json+=",\"dp_projection2_sum_N2\":"+Number(p[SpeciesSumDpProjection2]);
    json+="}";
  }

  //the total: the existing accumulators (equal to the text outputs); its covariance is the sum of the species products,
  //exact because every hit belongs to one species
  const double totalForce[3]={r.MomentumRateSum[0]/L,r.MomentumRateSum[1]/L,r.MomentumRateSum[2]/L};

  json+="],\"total\":{\"hits\":"+Integer(totalHits);
  json+=",\"hit_counter\":"+Integer(r.HitCounter);
  json+=",\"hit_rate_s-1\":"+Number(r.HitRate);
  json+=",\"momentum_rate_sum_N\":"+Vector(r.MomentumRateSum);
  json+=",\"force_N\":"+Vector(totalForce);
  json+=","+Covariance(totalProducts,L);
  json+=",\"drag_N\":"+Number(r.DragForce);
  json+=",\"sigma_drag_N\":"+Number(sqrt(r.DpProjection2Sum)/L);
  json+=",\"dp_projection2_sum_N2\":"+Number(r.DpProjection2Sum);
  json+=",\"Cd\":"+Number(r.Cd);
  json+=",\"sigma_Cd\":"+Number(r.CdSigma);
  json+="}}\n";

  //force.json: written to a temporary file and renamed, so that a reader never sees a partial record
  const std::string dir=PIC::OutputDataFileDirectory;
  const std::string path=dir+"/force.json",tmp=path+".tmp";
  FILE *f=fopen(tmp.c_str(),"w");

  if (f==NULL) exit(__LINE__,__FILE__,("Error: cannot write the force record "+tmp).c_str());
  if ((fputs(json.c_str(),f)<0)|(fclose(f)!=0)) exit(__LINE__,__FILE__,("Error: cannot write the force record "+tmp).c_str());
  if (rename(tmp.c_str(),path.c_str())!=0) exit(__LINE__,__FILE__,("Error: cannot rename the force record to "+path).c_str());

  //force-history.jsonl: emptied at the first output of the run, then one line per output
  static bool first=true;
  const std::string history=dir+"/force-history.jsonl";

  f=fopen(history.c_str(),first ? "w" : "a");
  if (f==NULL) exit(__LINE__,__FILE__,("Error: cannot write the force history "+history).c_str());
  if ((fputs(json.c_str(),f)<0)|(fclose(f)!=0)) exit(__LINE__,__FILE__,("Error: cannot write the force history "+history).c_str());
  first=false;
}

void Orbiter::Sampling::DragCoefficient::ForceRecord::WriteComponents(int outputNumber,long int sampleLength,
    const double *componentSums) {
  const double length=static_cast<double>(sampleLength);
  // Both vector components point in the mesh frame and are forces exerted by the gas on the body.
  // Absolute sums allow downstream checks to distinguish floating point summation error from a mismatch.
  const auto fields=[length](const double *sum) {
    const auto meanVector=[sum,length](int field) {
      const double mean[3]={sum[field]/length,sum[field+1]/length,sum[field+2]/length};
      return Vector(mean);
    };
    return "\"normal_force_N\":"+meanVector(D::NormalSum)+
        ",\"tangential_force_N\":"+meanVector(D::TangentialSum)+
        ",\"abs_normal_force_N\":"+meanVector(D::AbsNormalSum)+
        ",\"abs_tangential_force_N\":"+meanVector(D::AbsTangentialSum)+
        ",\"gas_translational_power_W\":"+Number(sum[D::GasPowerSum]/length)+
        ",\"wall_translational_power_W\":"+Number(-sum[D::GasPowerSum]/length);
  };

  std::string json="{\"schema\":\"amps-orbiter-force-components/1\",\"output_number\":"+Integer(outputNumber)+
      ",\"sample_length_iterations\":"+Integer(sampleLength)+",\"species\":[";
  double total[D::nComponentSumFields]={};

  for (int species=0;species<PIC::nTotalSpecies;species++) {
    const double *sum=componentSums+species*D::nComponentSumFields;
    for (int field=0;field<D::nComponentSumFields;field++) total[field]+=sum[field];
    if (species!=0) json+=",";
    json+="{\"name\":"+Text(PIC::MolecularData::GetChemSymbol(species))+","+fields(sum)+"}";
  }

  json+="],\"total\":{"+fields(total)+"}}\n";
  const std::string path=std::string(PIC::OutputDataFileDirectory)+"/force-components.jsonl";
  // Match the lifetime of force-history.jsonl. A new process truncates an old file before writing its first
  // sample. Treat a write failure as a fatal output error so the launcher cannot mark an incomplete case done.
  static bool first=true;
  FILE *file=fopen(path.c_str(),first ? "w" : "a");
  if (file==nullptr) exit(__LINE__,__FILE__,("Error: cannot open "+path).c_str());
  const bool written=fputs(json.c_str(),file)>=0;
  if (fclose(file)!=0 || !written) exit(__LINE__,__FILE__,("Error: cannot write "+path).c_str());
  first=false;
}
