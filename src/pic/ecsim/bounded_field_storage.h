#pragma once

#include "composite_nodal.h"
#include "bounded_openmp.h"
#include <mpi.h>
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>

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
  std::size_t ScratchSize() const {return scratch.size();}

  template<class VisitWeight>
  void Visit(std::size_t l,const N::Leaf& leaf,double tick,
             const N::Vector& position,const VisitWeight& visit,
             const N::Row* reference=nullptr,std::vector<double>* privateScratch=nullptr) {
    // The compact coefficients are immutable. T1 supplies one pre-sized
    // scratch array per gather worker, while the serial caller reuses
    // the rank's existing array.
    auto& weights=privateScratch ? *privateScratch : scratch;
    N::Vector x{};
    for(int d=0;d<3;++d) x[d]=(position[d]/tick-leaf.lower[d])/leaf.width;
    std::array<double,8> cornerWeights{};
    for(unsigned c=0;c<8;++c) cornerWeights[c]=N::CIC(x,c);
    const auto begin=keyOffsets[l], count=keyOffsets[l+1]-begin;
    std::fill_n(weights.begin(),count,0.);
    for(auto i=termOffsets[l];i<termOffsets[l+1];++i) {
      const auto& term=terms[i];
      weights[term.slot]+=term.weight*cornerWeights[term.corner];
    }
    if(reference) {
      if(reference->size()!=count) throw std::runtime_error("bounded shape support size");
      auto it=reference->begin();
      for(std::size_t i=0;i<count;++i,++it)
        if(keys[begin+i]!=it->first ||
           std::memcmp(&weights[i],&it->second,sizeof(double))!=0)
          throw std::runtime_error("bounded shape key or weight differs from map");
    }
    for(std::size_t i=0;i<count;++i) visit(keys[begin+i],weights[i]);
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
  struct TransposeTerm {std::size_t row, entry;};
  BoundedOpenMP::OrderedIncidence<TransposeTerm> transposed;
public:
  CurlRows(const N::Operator& op,std::size_t leafCount,bool parallelTranspose=false) {
    for(std::size_t l=0;l<leafCount;++l)
      for(const auto& row:op.CurlRows(l)) {
        for(const auto& [index,coefficient]:row) {
          columns.push_back(index);
          coefficients.push_back(coefficient);
        }
        offsets.push_back(columns.size());
      }
    if(parallelTranspose)
      transposed.Build(op.volume.size(),[&](const auto& emit) {
        for(std::size_t row=0;row+1<offsets.size();++row)
          for(auto entry=offsets[row];entry<offsets[row+1];++entry)
            emit(columns[entry],{row,entry});
      });
  }

  N::Values Apply(const N::Values& electric,int threads=1) const {
    N::Values curl(offsets.size()-1);
    BoundedOpenMP::For(curl.size(),threads,[&](std::size_t r,int) {
      for(auto i=offsets[r];i<offsets[r+1];++i)
        curl[r]+=coefficients[i]*electric[columns[i]];
    });
    return curl;
  }

  N::Values Transpose(const N::Operator& op,const N::Values& magnetic,int threads=1) const {
    N::Values out(op.volume.size());
    if(threads>1) {
      // Each output scalar owns a stable list of incident leaf rows.
      // Reuse the forward coefficients with the same volume weighting
      // and order as the scatter so the discrete work pairing is intact.
      BoundedOpenMP::For(out.size(),threads,[&](std::size_t i,int) {
        for(auto k=transposed.offsets[i];k<transposed.offsets[i+1];++k) {
          const auto& term=transposed.entries[k];
          out[i]+=coefficients[term.entry]*op.CellVolume(term.row/3)*magnetic[term.row];
        }
      });
      return out;
    }
    for(std::size_t r=0;r+1<offsets.size();++r) {
      const auto volume=op.CellVolume(r/3);
      for(auto i=offsets[r];i<offsets[r+1];++i)
        out[columns[i]]+=coefficients[i]*volume*magnetic[r];
    }
    return out;
  }

  // Rows [rowBegin,rowEnd) of Apply, written to out[0..rowEnd-rowBegin).
  // Each row starts at +0 and adds its terms in stored order, as Apply does.
  void ApplyRows(const N::Values& electric,std::size_t rowBegin,std::size_t rowEnd,double* out) const {
    for(std::size_t r=rowBegin;r<rowEnd;++r) {
      double sum=0.;
      for(auto i=offsets[r];i<offsets[r+1];++i) sum+=coefficients[i]*electric[columns[i]];
      out[r-rowBegin]=sum;
    }
  }

  // Visit every stored term as (leaf row, master scalar, coefficient) in the
  // row-major order of Apply and of the serial Transpose scatter.
  template<class Visit>
  void EachTerm(const Visit& visit) const {
    for(std::size_t r=0;r+1<offsets.size();++r)
      for(auto i=offsets[r];i<offsets[r+1];++i) visit(r,columns[i],coefficients[i]);
  }

  std::size_t Rows() const {return offsets.size()-1;}

  std::size_t Bytes() const {
    return sizeof(*this)+sizeof(std::size_t)*(offsets.capacity()+columns.capacity())
        +sizeof(double)*coefficients.capacity()+transposed.Bytes();
  }
};

// field_partition = distributed (stage 1 of partitioning the bounded field
// work). Without it every rank evaluates the packed curl L e (3 rows per
// leaf), the transpose L^T V_B b (3 scalars per master) and the nodal
// magnetic projection over the whole mesh. Here rank r evaluates only a
// contiguous share of each output: leaves [L r/P, L (r+1)/P) for the curl
// and masters [N r/P, N (r+1)/P) for the transpose and the projection.
// One MPI_Allgatherv then rebuilds the replicated vector on every rank,
// because the remaining consumers (norms, energy audits, drift, samples)
// still read whole vectors.
//
// Bitwise contract: every output scalar has the same terms, added from +0
// in the same order with the same floating-point expression as the
// replicated code. The curl rows are those of CurlRows::Apply. A transpose
// output adds (coefficient*leaf volume)*b over its incident rows in
// row-major order, as the serial CurlRows::Transpose scatter does; the
// stored weight is that same first product. A nodal B output adds
// ((leaf volume*p)*B_leaf)/8 in leaf, corner and trace-key order and is
// then divided by the master volume, as Operator::MagneticNodes does.
// The equality assumes the same compiler contraction policy for both
// paths; diagnostics = witness compares every call with the original
// operator on every rank. The gather moves data only.
//
// Units: the operators are those of N::Operator (Gaussian NORM fields,
// lengths in ticks of the bounded chart); nothing here changes units.
// Every rank must call Curl, Transpose and MagneticNodes collectively, in
// the same order, on the communicator given to the constructor.
class FieldPartition {
  struct Weighted {double weight; std::size_t index;};
  MPI_Comm comm;
  int rank=0,size=1;
  std::size_t leafCount=0,masterCount=0;
  std::size_t leafBegin=0,leafEnd=0,masterBegin=0,masterEnd=0;
  // MPI_Allgatherv counts and displacements in doubles (3 per leaf or master).
  std::vector<int> leafCounts,leafOffsets,masterCounts,masterOffsets;
  // Terms of this rank's outputs only, grouped by output in original order.
  BoundedOpenMP::OrderedIncidence<Weighted> transpose,magnetic;

  static std::size_t Split(std::size_t count,int part,int parts) {
    return static_cast<std::size_t>((static_cast<unsigned long long>(count)*part)/parts);
  }

  static void Layout(std::size_t count,int parts,std::vector<int>& counts,std::vector<int>& offsets) {
    counts.resize(parts);
    offsets.resize(parts);
    for(int r=0;r<parts;++r) {
      const auto begin=Split(count,r,parts),end=Split(count,r+1,parts);
      if(3*end>static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::overflow_error("ECSIM_BOUNDED_FIELD_PARTITION_COUNT_OVERFLOW");
      counts[r]=static_cast<int>(3*(end-begin));
      offsets[r]=static_cast<int>(3*begin);
    }
  }

  void Gather(N::Values& out,std::vector<int>& counts,std::vector<int>& offsets) const {
    BoundedOpenMP::Timer timing(BoundedOpenMP::Phase::FieldGather);
    MPI_Allgatherv(MPI_IN_PLACE,0,MPI_DATATYPE_NULL,out.data(),counts.data(),offsets.data(),
                   MPI_DOUBLE,comm);
  }

public:
  FieldPartition(const N::Operator& op,const CurlRows& curl,std::size_t leaves,MPI_Comm communicator)
      :comm(communicator),leafCount(leaves),masterCount(op.nodes.size()) {
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&size);
    if(curl.Rows()!=3*leafCount || op.volume.size()!=3*masterCount)
      throw std::logic_error("ECSIM_BOUNDED_FIELD_PARTITION_SHAPE");
    leafBegin=Split(leafCount,rank,size); leafEnd=Split(leafCount,rank+1,size);
    masterBegin=Split(masterCount,rank,size); masterEnd=Split(masterCount,rank+1,size);
    Layout(leafCount,size,leafCounts,leafOffsets);
    Layout(masterCount,size,masterCounts,masterOffsets);
    const std::size_t first=3*masterBegin,last=3*masterEnd;
    transpose.Build(last-first,[&](const auto& emit) {
      curl.EachTerm([&](std::size_t row,std::size_t column,double coefficient) {
        if(column>=first && column<last) emit(column-first,Weighted{coefficient*op.CellVolume(row/3),row});
      });
    });
    magnetic.Build(masterEnd-masterBegin,[&](const auto& emit) {
      for(std::size_t l=0;l<leafCount;++l)
        for(const auto& shape:op.CornerTrace(l))
          for(const auto& [i,p]:shape)
            if(i>=masterBegin && i<masterEnd) emit(i-masterBegin,Weighted{op.CellVolume(l)*p,l});
    });
    unsigned long long local[3]{transpose.entries.size(),magnetic.entries.size(),Bytes()},largest[3]{};
    MPI_Allreduce(local,largest,3,MPI_UNSIGNED_LONG_LONG,MPI_MAX,comm);
    if(rank==0)
      std::printf("ECSIM_BOUNDED_FIELD_PARTITION_V1 ranks=%d leaves=%zu masters=%zu leaf_share_max=%zu "
                  "master_share_max=%zu transpose_terms_max=%llu magnetic_terms_max=%llu bytes_max=%llu\n",
                  size,leafCount,masterCount,Split(leafCount,1,size)+(leafCount%size!=0),
                  Split(masterCount,1,size)+(masterCount%size!=0),largest[0],largest[1],largest[2]);
  }

  // L e for all leaves: this rank's rows, then the gather.
  N::Values Curl(const CurlRows& curl,const N::Values& electric) {
    N::Values out(3*leafCount);
    curl.ApplyRows(electric,3*leafBegin,3*leafEnd,out.data()+3*leafBegin);
    Gather(out,leafCounts,leafOffsets);
    return out;
  }

  // L^T V_B b for all master scalars: this rank's outputs, then the gather.
  N::Values Transpose(const N::Values& magneticField) {
    N::Values out(3*masterCount);
    const std::size_t first=3*masterBegin;
    for(std::size_t o=0;o+1<transpose.offsets.size();++o) {
      double sum=0.;
      for(auto k=transpose.offsets[o];k<transpose.offsets[o+1];++k) {
        const auto& term=transpose.entries[k];
        sum+=term.weight*magneticField[term.index];
      }
      out[first+o]=sum;
    }
    Gather(out,masterCounts,masterOffsets);
    return out;
  }

  // Operator::MagneticNodes(centered): this rank's masters, then the gather.
  N::Values MagneticNodes(const N::Operator& op,const N::Values& centered) {
    if(centered.size()!=3*leafCount) throw std::invalid_argument("ECSIM_MAGNETIC_LEAF_SIZE");
    N::Values out(3*masterCount);
    for(std::size_t m=0;m+1<magnetic.offsets.size();++m) {
      const std::size_t i=masterBegin+m;
      for(int d=0;d<3;++d) {
        double sum=0.;
        for(auto k=magnetic.offsets[m];k<magnetic.offsets[m+1];++k) {
          const auto& term=magnetic.entries[k];
          sum+=term.weight*centered[3*term.index+d]/8.;
        }
        out[3*i+d]=sum/op.volume[3*i+d];
      }
    }
    Gather(out,masterCounts,masterOffsets);
    return out;
  }

  std::size_t Bytes() const {
    return sizeof(*this)+transpose.Bytes()+magnetic.Bytes()
        +sizeof(int)*(leafCounts.capacity()+leafOffsets.capacity()+masterCounts.capacity()+masterOffsets.capacity());
  }
};
}
