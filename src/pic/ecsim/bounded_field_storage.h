#pragma once

#include "composite_nodal.h"
#include <cstring>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::BoundedFieldStorage {

namespace N=CompositeNodal;

// Store the symbolic part of H_p = S_p P on a fixed leaf. P prolongs the
// independent master values to the eight leaf corners. S_p is trilinear
// CIC at the particle's CURRENT position. Each term names the compact slot
// for one master coefficient of P. Order the terms by corner, then by the
// original trace key. This preserves the accumulation for each master even
// when several hanging corners contribute to it. Visit the resulting weights
// in ascending master order so both field gathering and moment scattering
// retain their existing rounding. Wall masters and zero weights participate
// in this plan just as they do in Operator::Shape.
class ParticleShapes {
  struct Term {
    unsigned corner;
    std::size_t slot;
    double weight;
  };

  std::vector<std::size_t> keyOffsets{0}, termOffsets{0}, keys;
  std::vector<Term> terms;
  std::vector<double> scratch;

public:
  ParticleShapes(const N::Operator& op, std::size_t leafCount) {
    std::vector<std::size_t> support;
    std::size_t largest=0;
    for(std::size_t l=0;l<leafCount;++l) {
      const auto& trace=op.CornerTrace(l);
      support.clear();
      for(const auto& row:trace)
        for(const auto& entry:row) support.push_back(entry.first);
      std::sort(support.begin(),support.end());
      support.erase(std::unique(support.begin(),support.end()),support.end());
      largest=std::max(largest,support.size());
      for(unsigned corner=0;corner<trace.size();++corner)
        for(const auto& [key,weight]:trace[corner]) {
          const auto slot=std::lower_bound(support.begin(),support.end(),key)-support.begin();
          terms.push_back({corner,static_cast<std::size_t>(slot),weight});
        }
      keys.insert(keys.end(),support.begin(),support.end());
      keyOffsets.push_back(keys.size());
      termOffsets.push_back(terms.size());
    }
    scratch.resize(largest);
  }

  // This scratch belongs to the serial preparation and gather on each
  // rank. A threaded caller would need private scratch for each worker.
  // The coordinate expression and CIC multiplication match Operator::Shape.
  template<class VisitWeight>
  void Visit(std::size_t l,const N::Leaf& leaf,double tick,
             const N::Vector& position,const VisitWeight& visit,
             const N::Row* reference=nullptr) {
    N::Vector x{};
    for(int d=0;d<3;++d) x[d]=(position[d]/tick-leaf.lower[d])/leaf.width;
    std::array<double,8> cornerWeights{};
    for(unsigned c=0;c<8;++c) cornerWeights[c]=N::CIC(x,c);
    const auto begin=keyOffsets[l], count=keyOffsets[l+1]-begin;
    std::fill_n(scratch.begin(),count,0.);
    for(auto i=termOffsets[l];i<termOffsets[l+1];++i) {
      const auto& term=terms[i];
      scratch[term.slot]+=term.weight*cornerWeights[term.corner];
    }
    if(reference) {
      if(reference->size()!=count) throw std::runtime_error("bounded shape support size");
      auto it=reference->begin();
      for(std::size_t i=0;i<count;++i,++it)
        if(keys[begin+i]!=it->first ||
           std::memcmp(&scratch[i],&it->second,sizeof(double))!=0)
          throw std::runtime_error("bounded shape key or weight differs from map");
    }
    for(std::size_t i=0;i<count;++i) visit(keys[begin+i],scratch[i]);
  }

  std::size_t Bytes() const {
    return sizeof(*this)+sizeof(std::size_t)*(keyOffsets.capacity()+termOffsets.capacity()+keys.capacity())
        +sizeof(Term)*terms.capacity()+sizeof(double)*scratch.capacity();
  }
};

// Pack the already-folded discrete curl L=C P in leaf/component order.
// The coefficients still refer to master scalars, including prescribed
// walls. For L^T V_B, apply the same entries in the same order and form
// (coefficient * physical leaf volume) * field before accumulating. This
// retains the adjoint pairing in the midpoint field-work identity. Leaving
// stored zero entries in place also preserves the reference traversal.
// Both methods keep their original solve representation. These arrays
// accelerate only the factored evaluations and the physical field updates.
class CurlRows {
  std::vector<std::size_t> offsets{0}, columns;
  std::vector<double> coefficients;
public:
  CurlRows(const N::Operator& op,std::size_t leafCount) {
    for(std::size_t l=0;l<leafCount;++l)
      for(const auto& row:op.CurlRows(l)) {
        for(const auto& [index,coefficient]:row) {
          columns.push_back(index);
          coefficients.push_back(coefficient);
        }
        offsets.push_back(columns.size());
      }
  }

  N::Values Apply(const N::Values& electric) const {
    N::Values curl(offsets.size()-1);
    for(std::size_t r=0;r<curl.size();++r)
      for(auto i=offsets[r];i<offsets[r+1];++i)
        curl[r]+=coefficients[i]*electric[columns[i]];
    return curl;
  }

  N::Values Transpose(const N::Operator& op,const N::Values& magnetic) const {
    N::Values out(op.volume.size());
    for(std::size_t r=0;r+1<offsets.size();++r) {
      const auto volume=op.CellVolume(r/3);
      for(auto i=offsets[r];i<offsets[r+1];++i)
        out[columns[i]]+=coefficients[i]*volume*magnetic[r];
    }
    return out;
  }

  std::size_t Bytes() const {
    return sizeof(*this)+sizeof(std::size_t)*(offsets.capacity()+columns.capacity())
        +sizeof(double)*coefficients.capacity();
  }
};
}
