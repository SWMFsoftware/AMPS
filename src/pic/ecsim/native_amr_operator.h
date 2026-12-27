#pragma once

#include "composite_nodal.h"
#include "bounded_openmp.h"

#include <climits>
#include <cmath>
#include <limits>
#include <set>

namespace PIC::FieldSolver::Electromagnetic::ECSIM::NativeAMR {

// A block row has three Cartesian components at one independent electric
// master. This assembler uses physical master indices supplied by the trace
// generator. The first physical leaf incident to a master selects its rank.
// A dependent corner contributes through P and never owns a field row.
class ElectricRows {
  using Operator=CompositeNodal::Operator;
  using Values=CompositeNodal::Values;
  using Key=std::pair<int,int>;
  using Block=std::array<double,9>; // row component first
  struct Contribution {
    std::size_t destination;
    unsigned particlePair;
    double traceProduct;
  };

  struct AssemblyTerm {
    std::size_t leaf;
    unsigned particlePair;
    double traceProduct;
  };

  // Ordered by peer, then by global key. Forward messages send one copy of
  // an owned value to each consuming rank. Assembly messages send numerical
  // blocks in the graph's order. The plan is rebuilt for a new generation.
  struct Exchange {
    std::vector<int> count,offset;
    explicit Exchange(int ranks) : count(ranks),offset(ranks) {}
    int Finish(int width) {
      int total=0;
      for(std::size_t p=0;p<count.size();++p) {
        Require(count[p]<=(INT_MAX-total)/width,"ECSIM_NATIVE_AMR_MPI_COUNT_OVERFLOW");
        offset[p]=total;
        count[p]*=width;
        total+=count[p];
      }
      return total;
    }
  };

  static void Require(bool pass,const char* message) {
    if(!pass) exit(__LINE__,__FILE__,message);
  }

  template<class T>
  static void Transfer(const std::vector<T>& send,const Exchange& outgoing,
                       std::vector<T>& recv,const Exchange& incoming,
                       MPI_Datatype type,int tag) {
    // These requests are scoped to one exchange. Fixed lengths and ordering
    // are agreed at setup. No rank sends a row or vector to itself here.
    std::vector<MPI_Request> messages;
    for(int p=0;p<nTotalThreads;++p) if(incoming.count[p]) {
      messages.emplace_back();
      MPI_Irecv(recv.data()+incoming.offset[p],incoming.count[p],type,p,tag,
                MPI_GLOBAL_COMMUNICATOR,&messages.back());
    }
    const auto receives=messages.size();
    for(int p=0;p<nTotalThreads;++p) if(outgoing.count[p]) {
      messages.emplace_back();
      MPI_Isend(send.data()+outgoing.offset[p],outgoing.count[p],type,p,tag,
                MPI_GLOBAL_COMMUNICATOR,&messages.back());
    }
    std::vector<MPI_Status> status(messages.size());
    if(!messages.empty()) MPI_Waitall(int(messages.size()),messages.data(),status.data());
    std::size_t k=0;
    for(int p=0;p<nTotalThreads;++p) if(incoming.count[p]) {
      int count=0;
      MPI_Get_count(&status[k++],type,&count);
      Require(count==incoming.count[p],"ECSIM_NATIVE_AMR_MPI_COUNT_MISMATCH");
    }
    Require(k==receives,"ECSIM_NATIVE_AMR_MPI_ROUTE_MISMATCH");
  }

  Exchange assemblyOut{nTotalThreads},assemblyIn{nTotalThreads};
  Exchange haloOut{nTotalThreads},haloIn{nTotalThreads};
  std::vector<int> masters,rowPointers,columns,haloSend,haloReceive;
  // Owner rank of every master (the rule below), kept for the owned field
  // layout of field_sums = owner (bounded_owned_layout.h). Read only.
  std::vector<int> masterOwner;
  std::vector<double> sqrtVolume;
  std::vector<std::size_t> localTargets,remoteTargets;
  std::vector<std::vector<Contribution>> leafResponse;
  BoundedOpenMP::OrderedIncidence<AssemblyTerm> byDestination;
  std::vector<std::size_t> rowCuts;
  const int actionThreads,assemblyThreads;
  std::vector<Block> vacuum,matrix,partial;
  Values outgoing,incoming;
  mutable Values haloSendValues,haloReceiveValues;
  mutable int actions=0;

  // Block-Jacobi right preconditioner (linear_solver key native_preconditioner).
  // selfBlock[i] is the CSR slot of the diagonal block (master i, master i) of
  // owned row i. fixedDiagonal[i] is that block's identity plus radiation
  // impedance part, saved before the curl term is added; the plasma part is
  // matrix - vacuum. inverse[i] holds the inverse of the selected block after
  // FactorBlockJacobi. All blocks are dimensionless (volume-scaled unknowns).
  std::vector<std::size_t> selfBlock;
  std::vector<Block> fixedDiagonal,inverse;
  // A 3x3 block is refused as numerically singular when |det| falls below
  // this multiple of machine epsilon times the product of its row 2-norms
  // (Hadamard's bound on |det|). The assembled blocks are I plus positive
  // terms, so a refusal indicates corrupted assembly, not a stiff case.
  static constexpr double singularBlockTolerance=64.*std::numeric_limits<double>::epsilon();

  static bool InvertBlock(const Block& a,Block& inv) {
    // Adjugate over determinant; a is row-major, a[3*row+col].
    const double c00=a[4]*a[8]-a[5]*a[7],c01=a[5]*a[6]-a[3]*a[8],c02=a[3]*a[7]-a[4]*a[6];
    const double det=a[0]*c00+a[1]*c01+a[2]*c02;
    double bound=1.;
    for(int row=0;row<3;++row)
      bound*=std::sqrt(a[3*row]*a[3*row]+a[3*row+1]*a[3*row+1]+a[3*row+2]*a[3*row+2]);
    if(!std::isfinite(det) || !(std::abs(det)>singularBlockTolerance*bound)) return false;
    inv={c00/det,(a[2]*a[7]-a[1]*a[8])/det,(a[1]*a[5]-a[2]*a[4])/det,
         c01/det,(a[0]*a[8]-a[2]*a[6])/det,(a[2]*a[3]-a[0]*a[5])/det,
         c02/det,(a[1]*a[6]-a[0]*a[7])/det,(a[0]*a[4]-a[1]*a[3])/det};
    return true;
  }

public:
  ElectricRows(const Operator& op,const std::vector<int>& owners,
               const std::vector<bool>& free,const std::vector<std::size_t>& localLeaves,
               double s,int multiplyWorkers=1,int assemblyWorkers=1,
               const Values* radiationDiagonal=nullptr)
      :actionThreads(multiplyWorkers),assemblyThreads(assemblyWorkers) {
    Require(op.nodes.size()<=std::size_t(INT_MAX)/3,"ECSIM_NATIVE_AMR_TOO_MANY_MASTERS");
    const int count=int(op.nodes.size());
    std::vector<int> owner(count,-1),local(count,-1);
    sqrtVolume.resize(count);
    for(int i=0;i<count;++i) sqrtVolume[i]=std::sqrt(op.volume[3*i]);

    // Geometry is replicated in this first bounded implementation. Each
    // process visits only symbolic rows relevant to its owned cells or
    // masters. The matrix, value exchange and Arnoldi basis are distributed.
    for(std::size_t l=0;l<owners.size();++l)
      for(const auto& corner:op.CornerTrace(l)) for(const auto& [i,p]:corner)
        if(p!=0. && owner[i]<0) owner[i]=owners[l];
    masterOwner=owner;
    for(int i=0;i<count;++i) {
      Require(owner[i]>=0 && owner[i]<nTotalThreads,"ECSIM_NATIVE_AMR_MISSING_OWNER");
      if(free[i] && owner[i]==ThisThread) {
        local[i]=int(masters.size());
        masters.push_back(i);
      }
    }

    std::vector<std::set<Key>> sent(nTotalThreads),received(nTotalThreads);
    std::set<Key> rowKeys;
    for(std::size_t l=0;l<owners.size();++l) {
      std::set<int> support;
      for(const auto& corner:op.CornerTrace(l)) for(const auto& [i,p]:corner)
        if(p!=0. && free[i]) support.insert(int(i));
      const int source=owners[l];
      for(int i:support) if(owner[i]==ThisThread || source==ThisThread) for(int j:support) {
        const Key key{i,j};
        if(owner[i]==ThisThread) {
          rowKeys.insert(key);
          if(source!=ThisThread) received[source].insert(key);
        } else sent[owner[i]].insert(key);
      }
    }

    Require(rowKeys.size()<=std::size_t(INT_MAX),"ECSIM_NATIVE_AMR_TOO_MANY_BLOCKS");
    std::map<Key,std::size_t> rows,targets;
    std::vector<std::set<int>> need(nTotalThreads);
    rowPointers.resize(masters.size()+1);
    for(const auto& key:rowKeys) {
      rows.emplace(key,columns.size());
      ++rowPointers[local[key.first]+1];
      columns.push_back(key.second);
      if(owner[key.second]!=ThisThread) need[owner[key.second]].insert(key.second);
    }
    for(std::size_t i=1;i<rowPointers.size();++i) rowPointers[i]+=rowPointers[i-1];

    // Give local leaf contributions a stable slot per (row master, column
    // master). All leaves on this rank accumulate into that slot. Several
    // senders may contribute to one owned matrix block.
    std::set<Key> localKeys;
    for(auto l:localLeaves) {
      const auto& corners=op.CornerTrace(l);
      for(const auto& a:corners) for(const auto& [i,pi]:a) if(pi!=0. && free[i] && owner[i]==ThisThread)
        for(const auto& b:corners) for(const auto& [j,pj]:b) if(pj!=0. && free[j])
          localKeys.emplace(int(i),int(j));
    }
    for(const auto& key:localKeys) {
      targets.emplace(key,targets.size());
      localTargets.push_back(rows.at(key));
    }
    for(int p=0;p<nTotalThreads;++p) {
      Require(sent[p].size()<=std::size_t(INT_MAX)/9 && received[p].size()<=std::size_t(INT_MAX)/9,
              "ECSIM_NATIVE_AMR_MPI_COUNT_OVERFLOW");
      assemblyOut.count[p]=int(sent[p].size());
      assemblyIn.count[p]=int(received[p].size());
      for(const auto& key:sent[p]) targets.emplace(key,targets.size());
      for(const auto& key:received[p]) remoteTargets.push_back(rows.at(key));
      haloIn.count[p]=int(need[p].size());
    }
    outgoing.resize(assemblyOut.Finish(9));
    incoming.resize(assemblyIn.Finish(9));

    // Verify the ordered assembly keys independently across the peer
    // contract before posting numerical messages. Different peer counts
    // in opposite directions are valid at a coarse-fine contact.
    Exchange keyOut(nTotalThreads),keyIn(nTotalThreads);
    for(int p=0;p<nTotalThreads;++p) keyOut.count[p]=int(sent[p].size());
    MPI_Alltoall(keyOut.count.data(),1,MPI_INT,keyIn.count.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
    for(int p=0;p<nTotalThreads;++p)
      Require(std::size_t(keyIn.count[p])==received[p].size(),"ECSIM_NATIVE_AMR_ASSEMBLY_COUNT");
    std::vector<int> keysOut(keyOut.Finish(2)),keysIn(keyIn.Finish(2));
    for(int p=0;p<nTotalThreads;++p) {
      int k=keyOut.offset[p];
      for(const auto& key:sent[p]) {keysOut[k++]=key.first; keysOut[k++]=key.second;}
    }
    Transfer(keysOut,keyOut,keysIn,keyIn,MPI_INT,171);
    for(int p=0;p<nTotalThreads;++p) {
      int k=keyIn.offset[p];
      for(const auto& key:received[p])
        Require(keysIn[k++]==key.first && keysIn[k++]==key.second,"ECSIM_NATIVE_AMR_ASSEMBLY_KEY");
    }

    // The column halo is the reverse of a one-time request for the owners
    // of off-rank columns. Rewrite the CSR columns in local vector indices.
    MPI_Alltoall(haloIn.count.data(),1,MPI_INT,haloOut.count.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
    auto requests=haloIn, replies=haloOut;
    std::vector<int> requested(requests.Finish(1)),held(replies.Finish(1));
    for(int p=0;p<nTotalThreads;++p) {
      int k=requests.offset[p];
      for(int key:need[p]) {
        local[key]=int(masters.size()+haloReceive.size());
        haloReceive.push_back(key);
        requested[k++]=key;
      }
    }
    Transfer(requested,requests,held,replies,MPI_INT,172);
    for(int key:held) {
      Require(key>=0 && key<count && owner[key]==ThisThread && local[key]>=0,
              "ECSIM_NATIVE_AMR_BAD_COLUMN_REQUEST");
      haloSend.push_back(local[key]);
    }
    haloSendValues.resize(haloOut.Finish(3));
    haloReceiveValues.resize(haloIn.Finish(3));
    for(auto& j:columns) j=local[j];

    // D + s² L^T V_B L is fixed. Use the already folded leaf curl rows
    // for the product, with the electric volume scaling on both sides.
    vacuum.resize(rows.size());
    matrix.resize(rows.size());
    for(int i:masters) {
      auto& diag=vacuum[rows.at({i,i})];
      for(int d=0;d<3;++d) diag[3*d+d]=1.;
      if(radiationDiagonal)
        for(int d=0;d<3;++d) {
          // Two D^(-1/2) factors scale the surface contribution into the
          // same unknown and row units as the volume mass and curl.
          const auto k=3*i+d;
          diag[3*d+d]+=s*(*radiationDiagonal)[k]/op.volume[k];
        }
    }
    // Keep the self-block slot and its identity plus radiation part for the
    // optional block-Jacobi preconditioner, before the curl term is folded in.
    selfBlock.resize(masters.size());
    fixedDiagonal.resize(masters.size());
    for(std::size_t i=0;i<masters.size();++i) {
      selfBlock[i]=rows.at({masters[i],masters[i]});
      fixedDiagonal[i]=vacuum[selfBlock[i]];
    }
    for(std::size_t l=0;l<owners.size();++l)
      for(const auto& row:op.CurlRows(l))
        for(const auto& [i,a]:row) if(a!=0. && owner[i/3]==ThisThread && free[i/3])
          for(const auto& [j,b]:row) if(b!=0. && free[j/3])
            vacuum[rows.at({int(i/3),int(j/3)})][3*(i%3)+j%3]+=
                (s*s*op.CellVolume(l))*a*b/(sqrtVolume[i/3]*sqrtVolume[j/3]);

    // Assemble K by trace folding both indices. The local response tensor
    // K_ab is stored only for unordered corner pairs. K_ab = K_ba as
    // Cartesian blocks. Rotation makes each block nonsymmetric, so swapping
    // the two corner indices must never transpose its Cartesian entries.
    partial.resize(targets.size());
    leafResponse.resize(localLeaves.size());
    for(std::size_t l=0;l<localLeaves.size();++l) {
      const auto& corners=op.CornerTrace(localLeaves[l]);
      for(unsigned a=0;a<8;++a) for(unsigned b=0;b<8;++b) {
        const auto hi=std::max(a,b),lo=std::min(a,b);
        const unsigned pair=hi*(hi+1)/2+lo;
        for(const auto& [i,pi]:corners[a]) if(pi!=0. && free[i])
          for(const auto& [j,pj]:corners[b]) if(pj!=0. && free[j])
            leafResponse[l].push_back({targets.at({int(i),int(j)}),pair,
                                      pi*pj/(sqrtVolume[i]*sqrtVolume[j])});
      }
    }
    if(assemblyThreads>1) {
      // Fold onto rank-local destinations in precisely the original leaf
      // and corner-pair order. A destination may belong to a neighboring
      // rank. Its block is still accumulated once on this rank, then sent
      // by the existing MPI exchange. The receive merge retains peer order.
      byDestination.Build(partial.size(),[&](const auto& emit) {
        for(std::size_t leaf=0;leaf<leafResponse.size();++leaf)
          for(const auto& entry:leafResponse[leaf])
            emit(entry.destination,{leaf,entry.particlePair,entry.traceProduct});
      });
      std::vector<std::vector<Contribution>>().swap(leafResponse);
    }
    if(actionThreads>1) {
      // Partition complete block rows by cumulative nonzero blocks. A
      // worker writes all three components of each row in its interval.
      rowCuts.resize(actionThreads+1);
      rowCuts.back()=masters.size();
      for(int worker=1;worker<actionThreads;++worker) {
        const auto target=static_cast<long long>(rowPointers.back())*worker/actionThreads;
        rowCuts[worker]=std::lower_bound(rowPointers.begin(),rowPointers.end(),target)-rowPointers.begin();
      }
    }
  }

  std::size_t ThreadPlanBytes() const {
    return byDestination.Bytes()+rowCuts.capacity()*sizeof(std::size_t);
  }

  template<class Cell>
  void Assemble(const std::vector<Cell>& cells,double scale) {
    actions=0;
    const auto add=[](Block& dest,const auto& response,double weight) {
      // The two corner indices are symmetric. The rotated 3x3 Cartesian
      // tensor itself is nonsymmetric and uses its original orientation.
      for(int row=0;row<3;++row) for(int col=0;col<3;++col)
        dest[3*row+col]+=weight*response[col][row];
    };
    if(assemblyThreads>1) {
      BoundedOpenMP::For(partial.size(),assemblyThreads,[&](std::size_t dest,int) {
        Block block{};
        for(auto k=byDestination.offsets[dest];k<byDestination.offsets[dest+1];++k) {
          const auto& entry=byDestination.entries[k];
          add(block,cells[entry.leaf].response[entry.particlePair],entry.traceProduct);
        }
        partial[dest]=block;
      });
    } else {
      std::fill(partial.begin(),partial.end(),Block{});
      for(std::size_t l=0;l<cells.size();++l)
        for(const auto& c:leafResponse[l])
          add(partial[c.destination],cells[l].response[c.particlePair],c.traceProduct);
    }
    matrix=vacuum;
    for(std::size_t k=0;k<localTargets.size();++k)
      for(int d=0;d<9;++d) matrix[localTargets[k]][d]+=scale*partial[k][d];
    const auto remote=localTargets.size();
    // The receive graph is sized independently of the send graph.
    for(std::size_t k=remote;k<partial.size();++k)
      std::copy_n(partial[k].begin(),9,outgoing.data()+9*(k-remote));
    Transfer(outgoing,assemblyOut,incoming,assemblyIn,MPI_DOUBLE,173);
    for(std::size_t k=0;k<remoteTargets.size();++k)
      for(int d=0;d<9;++d) matrix[remoteTargets[k]][d]+=scale*incoming[9*k+d];
  }

  Values Multiply(const Values& x,bool countAction=true) const {
    // Development probes exercise the same stored operator without
    // counting as actions taken by the linear solver.
    if(countAction) ++actions;
    for(std::size_t k=0;k<haloSend.size();++k)
      std::copy_n(x.data()+3*haloSend[k],3,haloSendValues.data()+3*k);
    Transfer(haloSendValues,haloOut,haloReceiveValues,haloIn,MPI_DOUBLE,174);
    Values result(x.size());
    // Halo values are complete before workers read any column. Reserve
    // complete rows so no two workers accumulate into the same vector slot.
    const auto multiplyRows=[&](std::size_t first,std::size_t last) {
      for(std::size_t i=first;i<last;++i) for(int k=rowPointers[i];k<rowPointers[i+1];++k) {
        const auto j=std::size_t(columns[k]);
        const auto* v=j<masters.size() ? x.data()+3*j : haloReceiveValues.data()+3*(j-masters.size());
        for(int row=0;row<3;++row) for(int col=0;col<3;++col)
          result[3*i+row]+=matrix[k][3*row+col]*v[col];
      }
    };
    if(actionThreads>1)
      BoundedOpenMP::For(rowCuts.size()-1,actionThreads,[&](std::size_t range,int) {
        multiplyRows(rowCuts[range],rowCuts[range+1]);
      });
    else multiplyRows(0,masters.size());
    return result;
  }

  Values Restrict(const Values& full,int sqrtPower) const {
    Values local(3*masters.size());
    for(std::size_t i=0;i<masters.size();++i)
      for(int d=0;d<3;++d) {
        const int master=masters[i];
        const double u=full[3*master+d];
        local[3*i+d]=sqrtPower<0 ? u/sqrtVolume[master] :
                     sqrtPower>0 ? u*sqrtVolume[master] : u;
      }
    return local;
  }

  // Compatibility with the compact prepare and publish path. The solve
  // uses owner vectors and column halos. Only the final stored midpoint
  // is re-expanded here, outside the Krylov loop.
  Values ExpandOwned(const Values& local) const {
    Values full(3*sqrtVolume.size());
    for(std::size_t i=0;i<masters.size();++i)
      for(int d=0;d<3;++d) full[3*masters[i]+d]=local[3*i+d]/sqrtVolume[masters[i]];
    return full;
  }

  // Factor the block-Jacobi preconditioner from the matrix of the last
  // Assemble. full=true inverts the complete self block A_ii (vacuum curl,
  // identity, radiation and plasma); full=false inverts the mass block
  // fixedDiagonal_i + (A_ii - vacuum_ii) = I + s Gamma_ii + 4 pi s K_ii.
  // Collective: every rank must call it after the same Assemble. Stops all
  // ranks with ECSIM_NATIVE_AMR_SINGULAR_DIAGONAL_BLOCK if any block fails
  // InvertBlock. Returns the global maximum over owned blocks of
  // max_{r,c} |(B_i B_i^(-1))_rc - delta_rc|, a check of each inverse.
  double FactorBlockJacobi(bool full) {
    inverse.resize(masters.size());
    int invertible=1;
    double defect=0.;
    for(std::size_t i=0;i<masters.size();++i) {
      Block block=matrix[selfBlock[i]];
      if(!full)
        for(int d=0;d<9;++d) block[d]=fixedDiagonal[i][d]+(block[d]-vacuum[selfBlock[i]][d]);
      if(!InvertBlock(block,inverse[i])) {
        invertible=0;
        continue;
      }
      for(int row=0;row<3;++row) for(int col=0;col<3;++col) {
        double product=0.;
        for(int k=0;k<3;++k) product+=block[3*row+k]*inverse[i][3*k+col];
        defect=std::max(defect,std::abs(product-(row==col ? 1. : 0.)));
      }
    }
    MPI_Allreduce(MPI_IN_PLACE,&invertible,1,MPI_INT,MPI_MIN,MPI_GLOBAL_COMMUNICATOR);
    Require(invertible,"ECSIM_NATIVE_AMR_SINGULAR_DIAGONAL_BLOCK");
    MPI_Allreduce(MPI_IN_PLACE,&defect,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    return defect;
  }

  // out = P^(-1) in on the owned rows; purely rank-local, no communication.
  // Requires FactorBlockJacobi after the current Assemble.
  void ApplyBlockJacobi(const Values& in,Values& out) const {
    Require(in.size()==3*masters.size() && inverse.size()==masters.size(),
            "ECSIM_NATIVE_AMR_PRECONDITIONER_NOT_FACTORED");
    out.resize(in.size());
    for(std::size_t i=0;i<masters.size();++i) {
      const double* v=in.data()+3*i;
      const auto& m=inverse[i];
      for(int row=0;row<3;++row)
        out[3*i+row]=m[3*row]*v[0]+m[3*row+1]*v[1]+m[3*row+2]*v[2];
    }
  }

  int Actions() const {return actions;}
  // The owner of each master: the owner of the first leaf, in catalogue
  // order, whose corner trace includes the master with a nonzero weight.
  const std::vector<int>& MasterOwners() const {return masterOwner;}
  // This rank's free owned masters (its rows), ascending.
  const std::vector<int>& OwnedRows() const {return masters;}
  // sqrt(master volume), per master: the scaling of Restrict and
  // ExpandOwned (the owned midpoint of field_partition = owned). Read only.
  const std::vector<double>& SqrtVolume() const {return sqrtVolume;}
  std::size_t Blocks() const {return columns.size();}
  std::size_t Rows() const {return 3*masters.size();}
};
}
