// Included in LinkedCochainAMR after the compatible AMPS mesh operators.
// The field values and caches used here belong only to this fixture. The
// native ECSIM timestep and its resolution guards keep their own state.
namespace LinkedVacuum {
Values InitialPotential(const DegreeMap& map) {
  // Seed a smooth non-symmetric finite patch centred on the x refinement
  // interface. Computing B from the cochain curl initializes the magnetic
  // Gauss identity independently of spectral or pointwise interpolation.
  constexpr double centre[3]={4.,2.,2.},pol[3]={1.,-.5,.25};
  Values a;
  for(const Entity& key:map.keys) {
    double product=1.,component=0.;
    for(int d=0;d<3;++d) {
      const bool along=key.axes&(1u<<d);
      const double x=tick*(key.lower[d]+(along ? .5*key.step : 0.));
      const double u=(x-centre[d])/2.;
      const double bump=std::max(0.,1.-u*u);
      product*=bump*bump;
      if(along) component=pol[d];
    }
    a.push_back(tick*key.step*component*product);
  }
  return a;
}

void Write(FILE* out,const double* data,size_t count) {
  if(out) Require(std::fwrite(data,sizeof(double),count,out)==count,"linked vacuum: short history record");
}

void WriteFrame(FILE* out,int inverseStep,int step,const Values& E,const Values& B,
                double energy,double weakE,double divB,double ampere,double faraday,int count) {
  if(!out) return;
  const double record[]={double(inverseStep),double(step),double(step)/inverseStep,
                         energy,weakE,divB,ampere,faraday,double(count)};
  Write(out,record,sizeof(record)/sizeof(record[0]));
  Write(out,E.data(),E.size());
  Write(out,B.data(),B.size());
}

void Evolve(const Operator& op,const Values& initialB,int inverseStep,FILE* output) {
  const double dt=1./inverseStep,half=.5*dt;
  Values E(op.mesh.degrees[1].keys.size()),B=initialB;
  const double energy0=.5*Dot(B,op.magnetic.Apply(B));
  Require(energy0>0. && std::isfinite(energy0),"linked vacuum: degenerate initial energy");
  WriteFrame(output,inverseStep,0,E,B,energy0,0.,Max(op.mesh.Apply(2,B))/std::max(1.,Max(B)),0.,0.,0);
  std::array<double,5> peaks{};
  for(int n=1;n<=inverseStep/4;++n) {
    int iterations=0;
    const Values middleE=op.Midpoint(E,B,half,iterations);
    const Values ce=op.mesh.Apply(1,middleE);
    const Values afterB=Axpy(B,-dt,ce);
    const Values afterE=Axpy(Diff(middleE,E),1.,middleE);
    // Calculate the original two rows from the stored endpoints. Here the
    // measured energy and Gauss operators use fresh metric actions rather
    // than the overlapping Krylov recurrence. The output exposes every
    // canonical value for an independent reconstruction.
    const Values me=op.electric.Apply(afterE);
    const Values mb=op.magnetic.Apply(afterB);
    const double energy=.5*(Dot(afterE,me)+Dot(afterB,mb));
    const double weakE=Max(op.mesh.Transpose(0,me))/std::max(1.,Max(me));
    const double divB=Max(op.mesh.Apply(2,afterB))/std::max(1.,Max(afterB));
    const Values electricChange=op.electric.Apply(Diff(afterE,E));
    const Values ampereSource=op.mesh.Transpose(1,op.magnetic.Apply(Axpy(B,-half,ce)));
    const double ampere=Max(Axpy(electricChange,-dt,ampereSource))/
        std::max({1.,Max(electricChange),dt*Max(ampereSource)});
    const double faraday=Max(Axpy(Diff(afterB,B),dt,ce))/std::max({1.,Max(B),Max(afterB)});
    const std::array<double,5> invariants{std::abs(energy/energy0-1.),weakE,divB,ampere,faraday};
    for(size_t i=0;i<peaks.size();++i) {
      Require(std::isfinite(invariants[i]) && invariants[i]<=historyTolerance,
              "linked vacuum: energy, Gauss, or midpoint row inconsistent");
      peaks[i]=std::max(peaks[i],invariants[i]);
    }
    WriteFrame(output,inverseStep,n,afterE,afterB,energy,weakE,divB,ampere,faraday,iterations);
    E=afterE;
    B=afterB;
  }
  if(output) {
    Require(std::fflush(output)==0,"linked vacuum: incomplete history");
    std::printf("FO_AMR_VACUUM_V1 inverse_dt=%d advances=%d energy=%.17g weak_e=%.17g div_b=%.17g ampere=%.17g faraday=%.17g\n",
        inverseStep,inverseStep/4,peaks[0],peaks[1],peaks[2],peaks[3],peaks[4]);
  }
}
} // namespace LinkedVacuum

void AdvanceVacuum(const Complex& mesh) {
  const LinkedVacuum::Operator op(mesh);
  const Values a=LinkedVacuum::InitialPotential(mesh.degrees[1]);
  const Values B=mesh.Apply(1,a);
  Require(Max(mesh.Apply(2,B))<=LinkedVacuum::historyTolerance,"linked vacuum: invalid initial magnetic divergence");
  // Detect an error in caching the owner metric before advancing it.
  for(int degree:{1,2}) {
    const auto& field=degree==1 ? a : B;
    const auto& mass=degree==1 ? op.electric : op.magnetic;
    const Values direct=mesh.Metric(degree,field);
    Require(Max(Diff(direct,mass.Apply(field)))<=tolerance*std::max(1.,Max(direct)),
            "linked vacuum: cached metric disagrees with its original action");
  }
  FILE* out=nullptr;
  if(PIC::ThisThread==0) {
    out=std::fopen("linked-vacuum.f64","wbx");
    Require(out!=nullptr,"linked vacuum: cannot open canonical history");
  }
  // Native-endian binary64. Rank zero uses stable degree order from the
  // companion linked-cochain.tsv whose owner geometry was written first.
  const double header[]={1.,double(a.size()),double(B.size()),double(PIC::nTotalThreads),3.};
  LinkedVacuum::Write(out,header,sizeof(header)/sizeof(header[0]));
  for(int inverseStep:{32,64,128}) LinkedVacuum::Evolve(op,B,inverseStep,out);
  if(out) Require(std::fclose(out)==0,"linked vacuum: cannot close canonical history");
}
