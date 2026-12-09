#pragma once

#include "compatible_field.h"

namespace LinkedCochainAMR::LinkedVacuum {
inline constexpr double solveTolerance=4e-15;
inline constexpr double historyTolerance=2e-11;

// Cache the assembled owner contribution P^T H_leaf P. Repeated applications
// reuse the same sparse rows at every step. Geometry and cochains are
// replicated on this small fixture. Each physical leaf contributes on its
// AMPS owner only; an MPI sum returns the full mass action to every rank.
// In weak form M_E is the integral of E basis products and M_B is the
// integral of B basis products. With P mapping global cochains to one
// leaf, the contribution is P^T H_leaf P. Thus neither hanging traces
// nor an image of a shared edge creates an extra physical integration
// volume. The 3-D scaling h^(3-2k) comes from h^3 in the measure and
// h^-k in each basis factor. The electric Gram has off-diagonal entries
// because adjacent basis functions overlap. Its positive diagonal is
// appropriate for Jacobi, and positivity of the full norm follows from
// the positive leaf metrics and an identity row for every independent
// degree in P.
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
      const double h=leaf.width*mesh.physicalTick;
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

inline Values Axpy(Values base,double scale,const Values& x) {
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
    // The Schur residual is an electric dual vector. In vacuum,
    // if A is the Schur matrix and r its residual, the one-step
    // error injected into (E_new,B_new) has squared energy norm
    // 4 r^T A^-1 r. The inequality A >= M_E bounds this by
    // 4 r^T M_E^-1 r without using the Jacobi diagonal as a bound.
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

} // namespace LinkedCochainAMR::LinkedVacuum
