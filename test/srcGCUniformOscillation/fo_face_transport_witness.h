#pragma once

// Included inside FullOrbitCellContinuity after its record I/O declarations.
// The frozen bounded card has at most one marker per species. The logical
// path identifier (push, species, leg) consequently survives exchange and
// deletion. The reduction below errors on multiple markers with the same
// identifier. A many-particle application would supply its persistent ID.
namespace FaceWitness {
namespace Transport=PIC::FieldSolver::Electromagnetic::ECSIM::CentreChargeTransport;
struct State {
  double q;
  Vec x,v;
  int owner;
  bool present;
};
struct Hit {
  int count=0;
  bool absorbed=false;
  Vec x{};
};
inline std::array<State,2> previous{},local{};
inline std::array<Hit,2> hits{};
inline bool prescribedExit=false;

inline void Marker(int s,double q,const double* x,const double* v) {
  Check(!local[s].present,"face transport: more than one marker with the same fixture ID");
  local[s]={q,{x[0],x[1],x[2]},{v[0],v[1],v[2]},PIC::ThisThread,true};
}
inline void SphereContact(int s,const Vec& x,bool absorbed) {
  Check(!hits[s].count,"face transport: repeated sphere contact in the same drift");
  hits[s]={1,absorbed,x};
}

inline void FinishSnapshot() {
  // Gather the actual post-exchange endpoints and the geometrical contact
  // from the production boundary callback. A marker's old owner emits each
  // realized leg once. No nearest-image guess or reconstruction from vbar
  // is used for ordinary or reflected bounded pushes. An absorbing sphere
  // changes plasma to retained charge at the same contact shape. Its signed
  // reservoir update is verified independently against the real store.
  const int nodes=(cells[0]+1)*(cells[1]+1)*(cells[2]+1);
  std::vector<double> faces(advance ? 6*nodes : 0);
  FILE* segments=advance ? Open("cpp-path",advance) : nullptr;
  const Transport::Grid mesh({0.,0.,0.},{h,h,h},cells,{false,false,false});
  for (int s=0;s<2;++s) {
    const State& p=local[s];
    const Hit& hit=hits[s];
    std::array<double,14> rec{double(p.present),double(p.owner),p.q,p.x[0],p.x[1],p.x[2],
      p.v[0],p.v[1],p.v[2],double(hit.count),double(hit.absorbed),hit.x[0],hit.x[1],hit.x[2]};
    MPI_Allreduce(MPI_IN_PLACE,rec.data(),rec.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    Check((rec[0]==0. || rec[0]==1.) && (rec[9]==0. || rec[9]==1.),"face transport: duplicate owner or hit");
    const State now{rec[2],{rec[3],rec[4],rec[5]},{rec[6],rec[7],rec[8]},int(rec[1]),rec[0]!=0.};
    const State& old=previous[s];
    if (advance) {
      Check(old.present || (!now.present && rec[9]==0.),"face transport: unbooked marker creation or hit");
      if (old.present && now.present)
        Check(old.q==now.q,"face transport: represented marker charge changed across owners");
    }
    if (advance && old.present && PIC::ThisThread==old.owner) {
      auto add=[&](int axis,const Index& key,double amount) {
        faces[(3*NodalID(key)+axis)*2+s]+=amount;
      };
      auto leg=[&](int number,int event,const Vec& a,const Vec& b) {
        mesh.Segment(a,b,old.q,add);
        Write(segments,std::array<double,10>{double(s),double(number),double(event),old.q,
          a[0],a[1],a[2],b[0],b[1],b[2]});
      };
      if (rec[9]) {
        const bool absorbed=rec[10]!=0.;
        const Vec contact{rec[11],rec[12],rec[13]};
        Check(absorbed!=now.present,"face transport: sphere disposition disagrees with marker presence");
        leg(0,absorbed ? 1 : 2,old.x,contact);
        if (!absorbed) leg(1,3,contact,now.x);
      } else if (now.present) {
        leg(0,0,old.x,now.x);
      } else {
        // The DELETE outer-boundary mover publishes no terminal point. This
        // card permits a missing endpoint only on the prescribed E=B=0 exit
        // fixture, where v_kicked=v_old exactly. Intersect that straight
        // segment with the first outer plane. Equal-time ties choose the
        // lowest axis, also used when reversing a prescribed entry.
        Check(prescribedExit,"face transport: missing endpoint without a recorded boundary event");
        int axis=-1;
        double first=2.;
        for (int d=0;d<3;++d) {
          if (old.v[d]==0.) continue;
          const double face=old.v[d]>0. ? h*cells[d] : 0.;
          const double fraction=(face-old.x[d])/(dt*old.v[d]);
          if (fraction>=0. && fraction<=1. && fraction<first) {
            first=fraction;
            axis=d;
          }
        }
        Check(axis>=0,"face transport: lost marker did not reach the physical box boundary");
        const bool high=old.v[axis]>0.;
        Vec contact{};
        for (int d=0;d<3;++d) contact[d]=old.x[d]+first*dt*old.v[d];
        contact[axis]=high ? h*cells[axis] : 0.;
        leg(0,4,old.x,contact);
        mesh.Boundary(contact,old.q,axis,high,Transport::Grid::Crossing::Leave,add);
      }
    }
    previous[s]=now;
  }
  local={};
  hits={};
  if (!advance) return;
  Close(segments);
  // This is a small-mesh diagnostic. The collectives operate on independent
  // face charge only, never the field arrays. Each oriented interior face
  // belongs to the cell on its positive side. At a high wall its only cell
  // owns it. Every observer file therefore has one physical owner even for
  // a transfer whose path began on a different MPI rank.
  MPI_Allreduce(MPI_IN_PLACE,faces.data(),faces.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  FILE* file=Open("cpp-face",advance);
  ForOwnedCells([&](Block*,int,int,int,const Index& x) {
    for (int d=0;d<3;++d) for (int side=0;side<=int(x[d]==cells[d]-1);++side) {
      Index key=x;
      key[d]+=side;
      const int id=NodalID(key),slot=2*(3*id+d);
      Write(file,std::array<double,4>{double(id),double(d),faces[slot],faces[slot+1]});
    }
  });
  Close(file);
}
}
