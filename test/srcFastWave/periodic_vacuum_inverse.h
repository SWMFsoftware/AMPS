#pragma once

#include "ecsim/compatible_field.h"

#include <complex>

namespace FastWaveFields {

// In a uniform periodic box, translation by one physical cell commutes
// with the vacuum midpoint operator and a uniform multiple of the
// electric Gram. A Fourier transform over physical
// cells leaves a small Hermitian block for the degrees within one cell.
// For the edge/face basis there are 24 electric integrals per cell. This
// inverse includes their parity-dependent coupling instead of treating
// the integral basis as a single scalar finite difference on half cells.
class PeriodicVacuumInverse {
  using Complex=std::complex<double>;
  using Values=LinkedCochainAMR::Values;
  using Index=LinkedCochainAMR::Index;
  std::array<int,3> count;
  std::size_t nodes;
  std::vector<std::vector<std::size_t>> order;
  std::vector<Complex> factors;

  void Transform(std::vector<Complex>& data,bool inverse) const {
    // The experimental fast-wave grid has power-of-two counts. A strided
    // radix-2 transform avoids an extra library and uses the same ordering
    // for the block symbol and the residual. The inverse divides by the
    // number of cells once per full tensor transform.
    std::size_t stride=1;
    for (int d=2;d>=0;--d) {
      const std::size_t length=count[d];
      for (std::size_t tile=0;tile<nodes;tile+=stride*length)
        for (std::size_t lane=0;lane<stride;++lane) {
          const auto base=tile+lane;
          for (std::size_t i=1,j=0;i<length;++i) {
            std::size_t bit=length/2;
            for (;j&bit;bit/=2) j^=bit;
            j^=bit;
            if (i<j) std::swap(data[base+i*stride],data[base+j*stride]);
          }
          for (std::size_t width=2;width<=length;width*=2) {
            const auto phase=std::polar(1.,(inverse ? 2. : -2.)*std::acos(-1.)/width);
            for (std::size_t k=0;k<length;k+=width) {
              Complex w=1.;
              for (std::size_t j=0;j<width/2;++j,w*=phase) {
                const auto a=base+(k+j)*stride,b=a+(width/2)*stride;
                const Complex hi=w*data[b],lo=data[a];
                data[a]=lo+hi;
                data[b]=lo-hi;
              }
            }
          }
        }
      stride*=length;
    }
    if (inverse) for (auto& v:data) v/=nodes;
  }

  std::size_t Entry(std::size_t k,std::size_t i,std::size_t j) const {
    return (k*order.size()+i)*order.size()+j;
  }

public:
  template<class Action>
  PeriodicVacuumInverse(const Index& dimensions,std::vector<std::vector<std::size_t>> indices,
                        const Action& vacuumAction)
      :count(dimensions),nodes(std::size_t(count[0])*count[1]*count[2]),order(std::move(indices)),
       factors(nodes*order.size()*order.size()) {
    using LinkedCochainAMR::Require;
    for (int n:count)
      Require(n>0 && (n&(n-1))==0,"fast-wave: block Fourier inverse requires power-of-two periods");
    const auto width=order.size();
    Values impulse(width*nodes);
    for (std::size_t i=0;i<width;++i) {
      impulse[order[i][0]]=1.;
      const auto column=vacuumAction(impulse);
      impulse[order[i][0]]=0.;
      for (std::size_t j=0;j<width;++j) {
        std::vector<Complex> row(nodes);
        for (std::size_t k=0;k<nodes;++k) row[k]=column[order[j][k]];
        // Reciprocity makes the impulse column at cell 0 the row
        // indexed over translated source cells. The row symbol uses
        // exp(+ikx), the conjugate of the forward transform of this
        // real impulse response.
        Transform(row,false);
        for (std::size_t k=0;k<nodes;++k) factors[Entry(k,i,j)]=std::conj(row[k]);
      }
    }
    for (std::size_t k=0;k<nodes;++k) {
      // The mass metric makes every block positive, even at zero curl.
      // Check the Hermitian defect before overwriting the lower triangle
      // with its Cholesky factor. The scale is the block's diagonal size.
      double scale=0.;
      for (std::size_t i=0;i<width;++i) scale=std::max(scale,std::abs(factors[Entry(k,i,i)]));
      for (std::size_t i=0;i<width;++i)
        for (std::size_t j=0;j<=i;++j)
          Require(std::abs(factors[Entry(k,i,j)]-std::conj(factors[Entry(k,j,i)]))<=2e-13*scale,
                  "fast-wave: vacuum Fourier symbol lost Hermitian symmetry");
      for (std::size_t i=0;i<width;++i)
        for (std::size_t j=0;j<=i;++j) {
          auto a=factors[Entry(k,i,j)];
          for (std::size_t q=0;q<j;++q)
            a-=factors[Entry(k,i,q)]*std::conj(factors[Entry(k,j,q)]);
          if (i==j) {
            Require(a.real()>0. && std::abs(a.imag())<=2e-13*scale,
                    "fast-wave: nonpositive vacuum Fourier block");
            factors[Entry(k,i,j)]=std::sqrt(a.real());
          } else factors[Entry(k,i,j)]=a/factors[Entry(k,j,j)].real();
        }
    }
  }

  Values Apply(const Values& residual) const {
    const auto width=order.size();
    std::vector<std::vector<Complex>> frequency(width,std::vector<Complex>(nodes));
    for (std::size_t i=0;i<width;++i) {
      for (std::size_t k=0;k<nodes;++k) frequency[i][k]=residual[order[i][k]];
      Transform(frequency[i],false);
    }
    for (std::size_t k=0;k<nodes;++k) {
      for (std::size_t i=0;i<width;++i) {
        for (std::size_t j=0;j<i;++j) frequency[i][k]-=factors[Entry(k,i,j)]*frequency[j][k];
        frequency[i][k]/=factors[Entry(k,i,i)].real();
      }
      for (std::size_t i=width;i-- > 0;) {
        for (std::size_t j=i+1;j<width;++j)
          frequency[i][k]-=std::conj(factors[Entry(k,j,i)])*frequency[j][k];
        frequency[i][k]/=factors[Entry(k,i,i)].real();
      }
    }
    Values result(residual.size());
    for (std::size_t i=0;i<width;++i) {
      Transform(frequency[i],true);
      for (std::size_t k=0;k<nodes;++k) result[order[i][k]]=frequency[i][k].real();
    }
    return result;
  }
};

} // namespace FastWaveFields
