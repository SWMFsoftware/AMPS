// Included in LinkedCochainAMR after the compatible AMPS mesh operators.
// The field values and caches used here belong only to this fixture. The
// native ECSIM timestep and its resolution guards keep their own state.
namespace LinkedVacuum {
constexpr double solveTolerance=4e-15;
constexpr double historyTolerance=2e-11;

// Cache the assembled owner contribution P^T H_leaf P. Repeated applications
// reuse the same sparse rows at every step. Geometry and cochains are
// replicated on this small fixture. Each physical leaf contributes on its
// AMPS owner only; an MPI sum returns the full mass action to every rank.
struct OwnerMass {
  std::vector<SparseRow> rows;
  Values diagonal;

  OwnerMass(const Complex& mesh,int degree)
      :rows(mesh.degrees[degree].keys.size()),diagonal(rows.size()) {
    std::vector<std::map<int,double>> local(rows.size());
    for(size_t l=0;l<mesh.leaves.size();++l) {
      const Leaf& leaf=mesh.leaves[l];
      if(leaf.owner!=PIC::ThisThread) continue;
      const auto& keys=leaf.keys[degree];
      const auto& constraint=mesh.local[degree][l];
      const double h=leaf.width*tick;
      // Metric units are length^(3-2*degree), since a local edge or face
      // degree carries its integral, rather than its pointwise amplitude.
      const double volumeScale=degree==1 ? h : 1./h;
      std::vector<Index> index;
      for(const auto& key:keys) index.push_back(LocalBasisIndex(leaf,key));
      for(size_t i=0;i<keys.size();++i) for(size_t j=0;j<keys.size();++j) {
        if(keys[i].axes!=keys[j].axes) continue;
        const double weight=TensorMassEntry(keys[i].axes,index[i],index[j],volumeScale);
        for(const auto& [r,pi]:constraint[i])
          for(const auto& [c,pj]:constraint[j])
            local[r][c]+=pi*weight*pj;
      }
    }
    for(size_t r=0;r<rows.size();++r) {
      for(const auto& [c,v]:local[r]) {
        if(v!=0.) rows[r].emplace_back(c,v);
        if(static_cast<size_t>(c)==r) diagonal[r]=v;
      }
    }
    Sum(diagonal);
    Require(std::all_of(diagonal.begin(),diagonal.end(),[](double a){return a>0. && std::isfinite(a);}),
            "linked vacuum: mass matrix diagonal lost positivity");
  }

  static void Sum(Values& x) {
    MPI_Allreduce(MPI_IN_PLACE,x.data(),static_cast<int>(x.size()),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  }

  Values Apply(const Values& x) const {
    Values y;
    y.reserve(rows.size());
    for(const auto& row:rows) y.push_back(Complex::RowValue(row,x));
    Sum(y);
    return y;
  }
};

Values Axpy(Values base,double scale,const Values& x) {
  for(size_t i=0;i<base.size();++i) base[i]+=scale*x[i];
  return base;
}

struct Operator {
  const Complex& mesh;
  const OwnerMass electric,magnetic;

  explicit Operator(const Complex& geometry):mesh(geometry),electric(mesh,1),magnetic(mesh,2) {}

  Values Schur(const Values& x,double half) const {
    // With c=1 and C the oriented edge-to-face circulation:
    //   M_E (E_new-E_old) = dt C^T M_B B_mid
    //   B_new-B_old       = -dt C E_mid.
    // Substitute B_mid = B_old-(dt/2) C E_mid. The positive
    // Schur action is M_E + (dt/2)^2 C^T M_B C. The incidence and
    // its exact transpose enforce adjoint work. Summing the two
    // updates against the corresponding midpoint fields cancels
    // the two terms and conserves their joint quadratic energy.
    return Axpy(electric.Apply(x),half*half,mesh.Transpose(1,magnetic.Apply(mesh.Apply(1,x))));
  }

  Values Midpoint(const Values& E,const Values& B,double half,int& count) const {
    const Values rhs=Axpy(electric.Apply(E),half,mesh.Transpose(1,magnetic.Apply(B)));
    Values x=E,r=Diff(rhs,Schur(x,half)),z=r;
    const double residualScale=std::sqrt(Dot(rhs,rhs));
    for(size_t i=0;i<z.size();++i) z[i]/=electric.diagonal[i];
    Values p=z;
    double rz=Dot(r,z);
    count=0;
    // Jacobi preconditioning uses the electric Gram diagonal. The solve
    // terminates in the original unpreconditioned residual norm.
    while(std::sqrt(Dot(r,r))>solveTolerance*residualScale && count<600) {
      const Values sp=Schur(p,half);
      const double positive=Dot(p,sp);
      Require(positive>0. && std::isfinite(positive),"linked vacuum: invalid Schur curvature");
      const double alpha=rz/positive;
      x=Axpy(std::move(x),alpha,p);
      r=Axpy(std::move(r),-alpha,sp);
      for(size_t i=0;i<z.size();++i) z[i]=r[i]/electric.diagonal[i];
      const double next=Dot(r,z);
      const double beta=next/rz;
      p=Axpy(z,beta,p);
      rz=next;
      ++count;
    }
    Require(count<600,"linked vacuum: Schur solver exhausted");
    return x;
  }
};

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
