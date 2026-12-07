//  Copyright (C) 2002 Regents of the University of Michigan, portions used with permission 
//  For more information, see http://csem.engin.umich.edu/tools/swmf
//$Id$

#include <stdio.h>
#include <stdlib.h>
#include <algorithm>
#include <atomic>
#include <vector>
#include <string.h>
#include <list>
#include <math.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <time.h>
#include <iostream>
#include <iostream>
#include <fstream>
#include <signal.h>
#include <string>
#include <unordered_map>

#include <sys/time.h>
#include <sys/resource.h>

using namespace std;

#include "constants.h"
#include "specfunc.h"
#include "ifileopr.h"
#include "meshAMRcutcell.h"

#include "pic.h"

namespace {

// Compose paths in dynamically sized storage.  The historical callers used
// sprintf("%s/%s",...), so this helper deliberately preserves that exact
// spelling, including a possible double slash when the supplied directory
// already ends in '/'.  std::filesystem::path is not used here because its
// treatment of absolute second operands would change the long-standing API
// semantics by discarding the caller-supplied prefix.
bool BuildSurfaceMeshPath(const char* directory,const char* fileName,
                          std::string* result) {
  if (directory==NULL || fileName==NULL || result==NULL) {
    exit(__LINE__,__FILE__,
         "Error: a null directory, mesh filename, or output path was supplied");
    // The AMPS trap terminates a normal run but is not declared [[noreturn]].
    // Return a status so a debugger that intercepts the trap cannot continue
    // into std::string construction with a null pointer.
    return false;
  }

  *result=std::string(directory)+"/"+fileName;
  return true;
}

// cSurfaceMeshFile is a public legacy record whose MeshFileName member has a
// fixed ABI-visible size.  Keep that layout unchanged, but centralize every
// internal assignment and fail before copying when the complete terminating
// NUL would not fit.  Truncation is not acceptable: two different surface
// files can share the same truncated prefix, and silently opening the wrong
// triangulation would corrupt geometry rather than merely affect a label.
template <std::size_t Capacity>
bool AssignSurfaceMeshFileName(char (&destination)[Capacity],
                               const std::string& source) {
  if (source.size()>=Capacity) {
    const std::string message=
        "Error: surface-mesh filename requires "+
        std::to_string(source.size()+1)+" bytes including the terminating NUL, "
        "but cSurfaceMeshFile::MeshFileName holds only "+
        std::to_string(Capacity)+" bytes";
    exit(__LINE__,__FILE__,message.c_str());

    // Preserve a valid empty C string if the debugger forces the AMPS fatal
    // trap to return.  The false result makes every caller stop before I/O.
    destination[0]='\0';
    return false;
  }

  // source.size()<Capacity proves that size()+1 bytes fit, including NUL.
  // memcpy is used instead of strncpy so successful assignments are exact and
  // never depend on padding or an implicit truncation convention.
  memcpy(destination,source.c_str(),source.size()+1);
  return true;
}

template <std::size_t Capacity>
bool AssignSurfaceMeshFileName(char (&destination)[Capacity],
                               const char* source) {
  if (source==NULL) {
    exit(__LINE__,__FILE__,"Error: a null surface-mesh filename was supplied");
    destination[0]='\0';
    return false;
  }

  return AssignSurfaceMeshFileName(destination,std::string(source));
}

template <std::size_t Capacity>
bool AssignSurfaceMeshFileName(char (&destination)[Capacity],
                               const char* directory,const char* fileName) {
  std::string completePath;
  if (!BuildSurfaceMeshPath(directory,fileName,&completePath)) {
    destination[0]='\0';
    return false;
  }

  return AssignSurfaceMeshFileName(destination,completePath);
}

/* The fixed direction of the classification ray.  It has irrational-looking
 * component ratios so manufactured axis-aligned surfaces do not repeatedly
 * hit shared edges.  The candidate tree below relies only on it being a
 * nonzero vector. */
const double ClassificationRayDirection[3]={1.0,0.3713906763541037,0.5291502622129182};

/* Candidate search for the classification ray of
 * PointInTriangulatedComputationalDomain().
 *
 * Testing every face of the surface for every point made the cut-cell volume
 * integration of GetRemainedBlockVolume() scale as (number of classified
 * points) x (number of faces): with the 100,000-face comet surface of the CG
 * tests the cell-volume initialization took many hours instead of about a
 * minute (see src/test/GEOMETRY_PERFORMANCE_INVESTIGATION.md, which found the
 * same path for Hartley2).  The tree is a bounding-volume hierarchy of the
 * faces.  It only removes faces from the search that cannot be hit: every
 * face for which cTriangleFace::RayIntersection() can return true is still
 * tested with that same predicate, so the set of hit parameters, their
 * sorted order, the merging of shared crossings and the parity are the same
 * as in the linear scan.  For that the face bounds are conservative:
 *
 *  - a hit point is x+l*t with t>=0, or x itself when a hit up to EPS behind
 *    the origin is clamped to t=0;
 *  - the projection of a hit point onto the face plane lies inside the face
 *    enlarged by the barycentric tolerance EPS/faceLength (and by
 *    -xLocalMargin when that margin is negative): at most 3*EPS (resp.
 *    3*|xLocalMargin|*faceLength) from the face; the clamped hit point x is
 *    at most EPS from the plane.  Each face box is therefore enlarged by
 *    4*EPS+3*max(0,-xLocalMargin)*faceLength;
 *  - the box is enlarged further by 1e-6*faceLength plus 64 rounding units
 *    of the coordinates, which bounds the rounding of the projected local
 *    coordinates of well-conditioned faces with sin(angle)^2>1e-6 by a wide
 *    margin.  Faces that are more ill-conditioned than that, or have
 *    nonfinite data, are not bounded at all: they are tested for every point,
 *    exactly as before.
 *
 * The tree belongs to one surface and one EPS and is valid only while the
 * geometry does not change.  It is therefore created explicitly for the
 * duration of one volume initialization by
 * CutCell::cVolumeIntegrationAcceleration (see InitCellMeasure()) and is used
 * only for queries on that surface with that EPS and the xLocalMargin it was
 * built with; any other query uses the linear scan.  It is read-only after
 * construction, so concurrent queries from OpenMP tasks are safe.
 *
 * The rays of the classification all have the fixed direction
 * ClassificationRayDirection, so the faces are also indexed in a grid over
 * the plane perpendicular to it (see GetCandidatesClassificationDirection()):
 * a query reads one grid cell, which is several times faster than the descent
 * of the tree; the tree serves rays of other directions.
 *
 * Setting the environment variable AMPS_CUTCELL_VERIFY_ACCELERATION=N
 * repeats every N-th accelerated query with the linear scan (N=1: all of
 * them) and stops on any difference of the hit parameters. */
class cClassificationRayTree {
public:
  cClassificationRayTree(CutCell::cTriangleFace *s,int n,double eps) :
      surface(s),nSurface(n),EPS(eps),LocalMargin(CutCell::xLocalMargin) {
    const double spatialTolerance=(EPS>0.0) ? EPS : 0.0;
    const double roundoff=64.0*numeric_limits<double>::epsilon();

    FaceMin.resize(3*(size_t)nSurface);
    FaceMax.resize(3*(size_t)nSurface);
    FaceCenter.resize(3*(size_t)nSurface);
    FaceIndex.reserve(nSurface);

    for (int nface=0;nface<nSurface;nface++) {
      const CutCell::cTriangleFace& f=surface[nface];
      const double *v[3]={f.x0Face,f.x1Face,f.x2Face};
      double lo[3],hi[3],vmax=0.0;
      bool finite=isfinite(f.c) && isfinite(f.c00) && isfinite(f.c11);

      for (int idim=0;idim<3;idim++) {
        lo[idim]=fmin(v[0][idim],fmin(v[1][idim],v[2][idim]));
        hi[idim]=fmax(v[0][idim],fmax(v[1][idim],v[2][idim]));
        for (int i=0;i<3;i++) {
          if (!isfinite(v[i][idim])) finite=false;
          vmax=fmax(vmax,fabs(v[i][idim]));
        }
      }

      double edge2=0.0;
      for (int idim=0;idim<3;idim++) edge2+=(v[2][idim]-v[1][idim])*(v[2][idim]-v[1][idim]);
      const double faceLength=fmax(f.e0Length,fmax(f.e1Length,sqrt(edge2)));
      const bool wellConditioned=finite && (faceLength>0.0) && isfinite(faceLength) &&
          (f.c>1.0E-6*f.c00*f.c11);

      if (!wellConditioned) {
        AlwaysTested.push_back(nface);
        continue;
      }

      const double inflate=4.0*spatialTolerance+3.0*fmax(0.0,-LocalMargin)*faceLength+
          1.0E-6*faceLength+roundoff*fmax(vmax,1.0);

      for (int idim=0;idim<3;idim++) {
        FaceMin[3*nface+idim]=lo[idim]-inflate;
        FaceMax[3*nface+idim]=hi[idim]+inflate;
        FaceCenter[3*nface+idim]=0.5*(lo[idim]+hi[idim]);
      }

      FaceIndex.push_back(nface);
    }

    if (!FaceIndex.empty()) {
      Nodes.reserve(2*FaceIndex.size()/LeafSize+2);
      Build(0,(int)FaceIndex.size());
      BuildProjectionGrid();
    }
  }

  bool Matches(const CutCell::cTriangleFace *s,int n,double eps) const {
    return (s==surface)&&(n==nSurface)&&(eps==EPS)&&(CutCell::xLocalMargin==LocalMargin);
  }

  //append to 'candidates' every face that the ray x+l*t, t>=0, can hit
  void GetCandidates(const double *x,const double *l,vector<int>& candidates) const {
    if ((l[0]==ClassificationRayDirection[0])&&(l[1]==ClassificationRayDirection[1])&&(l[2]==ClassificationRayDirection[2])&&(GridSize>0)) {
      GetCandidatesClassificationDirection(x,candidates);
      return;
    }

    candidates.insert(candidates.end(),AlwaysTested.begin(),AlwaysTested.end());
    if (Nodes.empty()) return;

    int stack[128],nStack=0;
    stack[nStack++]=0;

    while (nStack>0) {
      const cNode& node=Nodes[stack[--nStack]];

      if (!RayHitsBox(x,l,node.lo,node.hi)) continue;

      if (node.count>0) {
        for (int i=node.first;i<node.first+node.count;i++) {
          const int nface=FaceIndex[i];
          if (RayHitsBox(x,l,&FaceMin[3*nface],&FaceMax[3*nface])) candidates.push_back(nface);
        }
      }
      else {
        if (nStack+2>128) exit(__LINE__,__FILE__,"Error: the classification ray tree is too deep");
        stack[nStack++]=node.right;
        stack[nStack++]=node.left;
      }
    }
  }

  /* The rays of the point classification all have the direction
   * ClassificationRayDirection.  For them the faces are also indexed in a
   * uniform grid over the plane perpendicular to that direction: a ray from
   * x is the single point (x.u,x.v) of that plane, so a query reads one grid
   * cell instead of descending the tree.  A face is a candidate when the
   * projection of its (inflated, conservative) box onto the plane, enlarged
   * by a rounding margin, contains (x.u,x.v) and the box reaches x.d or
   * beyond along the ray; every face that the ray can hit passes this test
   * (the ray meets the box only where the projections overlap and at s>=x.d),
   * so the candidates are a superset of the tree's and the hits, which
   * RayIntersection() decides, are the same. */
  void GetCandidatesClassificationDirection(const double *x,vector<int>& candidates) const {
    const double pu=x[0]*GridU[0]+x[1]*GridU[1]+x[2]*GridU[2];
    const double pv=x[0]*GridV[0]+x[1]*GridV[1]+x[2]*GridV[2];
    const double ps=x[0]*GridD[0]+x[1]*GridD[1]+x[2]*GridD[2];

    candidates.insert(candidates.end(),AlwaysTested.begin(),AlwaysTested.end());

    for (size_t n=0;n<GridLarge.size();n++) if (ProjectionContains(GridLarge[n],pu,pv,ps)) candidates.push_back(GridLarge[n]);

    const int i=GridCell(pu,0),j=GridCell(pv,1);
    if ((i<0)||(j<0)) return;

    for (int k=GridStart[i+GridSize*j];k<GridStart[i+GridSize*j+1];k++) {
      if (ProjectionContains(GridFace[k],pu,pv,ps)) candidates.push_back(GridFace[k]);
    }
  }

private:
  struct cNode {
    double lo[3],hi[3];
    int first,count; //faces FaceIndex[first..first+count-1] of a leaf (count>0)
    int left,right;  //children of an internal node (count==0)
  };

  //the grid of the faces projected along ClassificationRayDirection (GridSize x GridSize cells)
  double GridU[3],GridV[3],GridD[3],GridMin[2],GridMax[2],GridCellSize[2];
  int GridSize=0;
  vector<int> GridStart,GridFace,GridLarge;  //GridLarge: faces too large for the grid, tested at every query
  vector<double> FaceProjection;             //per face: umin,umax,vmin,vmax,smax

  bool ProjectionContains(int nface,double pu,double pv,double ps) const {
    const double *p=&FaceProjection[5*nface];
    return (p[0]<=pu)&&(pu<=p[1])&&(p[2]<=pv)&&(pv<=p[3])&&(ps<=p[4]);
  }

  //the grid cell of a projected coordinate (-1 outside the grid); the cells of the faces are found the same way
  int GridCell(double p,int idim) const {
    if ((p<GridMin[idim])||(p>GridMax[idim])) return -1;
    return GridCellClamped(p,idim);
  }

  int GridCellClamped(double p,int idim) const {
    const double c=floor((p-GridMin[idim])/GridCellSize[idim]);
    return (c<0.0) ? 0 : ((c>=GridSize) ? GridSize-1 : (int)c);
  }

  void BuildProjectionGrid() {
    //orthonormal basis: GridD along the classification direction, GridU and GridV perpendicular to it
    double l=0.0,a[3]={0.0,0.0,0.0};

    for (int idim=0;idim<3;idim++) l+=ClassificationRayDirection[idim]*ClassificationRayDirection[idim];
    for (int idim=0;idim<3;idim++) GridD[idim]=ClassificationRayDirection[idim]/sqrt(l);

    a[(fabs(GridD[0])<0.9) ? 0 : 1]=1.0;
    double ad=a[0]*GridD[0]+a[1]*GridD[1]+a[2]*GridD[2];
    for (int idim=0;idim<3;idim++) GridU[idim]=a[idim]-ad*GridD[idim];
    l=sqrt(GridU[0]*GridU[0]+GridU[1]*GridU[1]+GridU[2]*GridU[2]);
    for (int idim=0;idim<3;idim++) GridU[idim]/=l;
    GridV[0]=GridD[1]*GridU[2]-GridD[2]*GridU[1];
    GridV[1]=GridD[2]*GridU[0]-GridD[0]*GridU[2];
    GridV[2]=GridD[0]*GridU[1]-GridD[1]*GridU[0];

    //the projected boxes of the faces, enlarged by a rounding margin of the projections; a face hit up to EPS
    //behind x is also a hit (RayIntersection() clamps it to t=0): its inflated box extends beyond x along the ray
    double lo[2]={numeric_limits<double>::infinity(),numeric_limits<double>::infinity()},hi[2]={-numeric_limits<double>::infinity(),-numeric_limits<double>::infinity()};

    FaceProjection.assign(5*(size_t)nSurface,0.0);

    for (size_t n=0;n<FaceIndex.size();n++) {
      const int nface=FaceIndex[n];
      double p[5]={numeric_limits<double>::infinity(),-numeric_limits<double>::infinity(),numeric_limits<double>::infinity(),-numeric_limits<double>::infinity(),-numeric_limits<double>::infinity()};
      double scale=1.0;

      for (int corner=0;corner<8;corner++) {
        double c[3];

        for (int idim=0;idim<3;idim++) {
          c[idim]=((corner>>idim)&1) ? FaceMax[3*nface+idim] : FaceMin[3*nface+idim];
          scale=fmax(scale,fabs(c[idim]));
        }

        const double cu=c[0]*GridU[0]+c[1]*GridU[1]+c[2]*GridU[2];
        const double cv=c[0]*GridV[0]+c[1]*GridV[1]+c[2]*GridV[2];
        const double cs=c[0]*GridD[0]+c[1]*GridD[1]+c[2]*GridD[2];

        p[0]=fmin(p[0],cu),p[1]=fmax(p[1],cu),p[2]=fmin(p[2],cv),p[3]=fmax(p[3],cv),p[4]=fmax(p[4],cs);
      }

      const double margin=1.0E-12*scale;
      p[0]-=margin,p[1]+=margin,p[2]-=margin,p[3]+=margin,p[4]+=margin;

      for (int i=0;i<5;i++) FaceProjection[5*nface+i]=p[i];
      lo[0]=fmin(lo[0],p[0]),hi[0]=fmax(hi[0],p[1]),lo[1]=fmin(lo[1],p[2]),hi[1]=fmax(hi[1],p[3]);
    }

    GridSize=(int)fmin(2048.0,fmax(1.0,ceil(2.0*sqrt((double)FaceIndex.size()))));

    for (int idim=0;idim<2;idim++) {
      GridMin[idim]=lo[idim],GridMax[idim]=hi[idim];
      GridCellSize[idim]=(hi[idim]-lo[idim])/GridSize;
      if (!(GridCellSize[idim]>0.0)||!isfinite(GridCellSize[idim])) GridCellSize[idim]=1.0;
    }

    //compressed lists of the faces of the cells; a face that covers more than 1024 cells is tested at every query
    vector<int> count((size_t)GridSize*GridSize+1,0);

    for (int pass=0;pass<2;pass++) {
      if (pass==1) {
        GridStart.assign((size_t)GridSize*GridSize+1,0);
        for (size_t c=0;c<(size_t)GridSize*GridSize;c++) GridStart[c+1]=GridStart[c]+count[c];
        GridFace.assign(GridStart.back(),0);
        std::fill(count.begin(),count.end(),0);
      }

      for (size_t n=0;n<FaceIndex.size();n++) {
        const int nface=FaceIndex[n];
        const double *p=&FaceProjection[5*nface];
        const int i0=GridCellClamped(p[0],0),i1=GridCellClamped(p[1],0),j0=GridCellClamped(p[2],1),j1=GridCellClamped(p[3],1);

        if ((long int)(i1-i0+1)*(j1-j0+1)>1024) {
          if (pass==0) GridLarge.push_back(nface);
          continue;
        }

        for (int j=j0;j<=j1;j++) for (int i=i0;i<=i1;i++) {
          const size_t c=i+(size_t)GridSize*j;

          if (pass==1) GridFace[GridStart[c]+count[c]]=nface;
          count[c]++;
        }
      }
    }
  }

  static const int LeafSize=4;

  CutCell::cTriangleFace *surface;
  int nSurface;
  double EPS,LocalMargin;

  vector<double> FaceMin,FaceMax,FaceCenter;
  vector<int> FaceIndex,AlwaysTested;
  vector<cNode> Nodes;

  int Build(int first,int count) {
    const int nnode=(int)Nodes.size();
    Nodes.push_back(cNode());

    double lo[3],hi[3],clo[3],chi[3];
    for (int idim=0;idim<3;idim++) lo[idim]=clo[idim]=numeric_limits<double>::infinity(),hi[idim]=chi[idim]=-numeric_limits<double>::infinity();

    for (int i=first;i<first+count;i++) {
      const int nface=FaceIndex[i];
      for (int idim=0;idim<3;idim++) {
        lo[idim]=fmin(lo[idim],FaceMin[3*nface+idim]),hi[idim]=fmax(hi[idim],FaceMax[3*nface+idim]);
        clo[idim]=fmin(clo[idim],FaceCenter[3*nface+idim]),chi[idim]=fmax(chi[idim],FaceCenter[3*nface+idim]);
      }
    }

    for (int idim=0;idim<3;idim++) Nodes[nnode].lo[idim]=lo[idim],Nodes[nnode].hi[idim]=hi[idim];

    if (count<=LeafSize) {
      Nodes[nnode].first=first,Nodes[nnode].count=count,Nodes[nnode].left=Nodes[nnode].right=-1;
      return nnode;
    }

    //split at the median of the face centers along the longest extent of the centers
    int axis=0;
    for (int idim=1;idim<3;idim++) if (chi[idim]-clo[idim]>chi[axis]-clo[axis]) axis=idim;

    const int half=count/2;
    const vector<double>& center=FaceCenter;
    nth_element(FaceIndex.begin()+first,FaceIndex.begin()+first+half,FaceIndex.begin()+first+count,
        [&center,axis](int a,int b) {return center[3*a+axis]<center[3*b+axis];});

    const int left=Build(first,half);
    const int right=Build(first+half,count-half);

    Nodes[nnode].first=first,Nodes[nnode].count=0,Nodes[nnode].left=left,Nodes[nnode].right=right;
    return nnode;
  }

  //conservative slab test of the ray x+l*t, t>=0, against the box [lo,hi]
  static bool RayHitsBox(const double *x,const double *l,const double *lo,const double *hi) {
    double tEnter=0.0,tExit=numeric_limits<double>::infinity();

    for (int idim=0;idim<3;idim++) {
      if (l[idim]==0.0) {
        if ((x[idim]<lo[idim])||(x[idim]>hi[idim])) return false;
        continue;
      }

      double t0=(lo[idim]-x[idim])/l[idim],t1=(hi[idim]-x[idim])/l[idim];
      if (t0>t1) swap(t0,t1);

      tEnter=fmax(tEnter,t0);
      tExit=fmin(tExit,t1);
    }

    //the rounding of the slab parameters is far below the margins of the boxes;
    //the slack only makes the comparison safe at exact contact
    return tEnter<=tExit+1.0E-12*fmax(1.0,fmax(fabs(tEnter),fabs(tExit)));
  }
};

//the tree used by the volume initialization that is currently running (if any)
cClassificationRayTree *ActiveClassificationRayTree=NULL;

//AMPS_CUTCELL_VERIFY_ACCELERATION=N (N>0): repeat every N-th accelerated query with the linear scan
bool VerifyClassificationAcceleration() {
  static const long int period=[] {
    const char *s=getenv("AMPS_CUTCELL_VERIFY_ACCELERATION");
    return (s!=NULL) ? atol(s) : 0L;
  }();
  static std::atomic<long int> counter(0);

  return (period>0)&&(counter.fetch_add(1)%period==0);
}

/* Classify a point against a closed triangular surface without consulting the
 * process-global ray-tracing mesh.  We sort and merge equal ray parameters
 * because two triangles share every polygonal edge: one physical crossing
 * must contribute one parity event, not two.  An even number of forward
 * crossings is the AMPS computational domain (outside an internal body); an
 * odd number is excluded.  EPS has length units and is converted to a
 * ray-parameter tolerance.  The candidate faces come from the active
 * cClassificationRayTree when it belongs to this surface, otherwise every
 * face is tested.
 */
bool PointInTriangulatedComputationalDomain(
    double *x,CutCell::cTriangleFace *surface,int nSurface,double EPS) {
  if (surface==NULL || nSurface<=0) return true;

  /* The parity of the crossings of a ray is ambiguous when the ray passes within the tolerance of an edge or a vertex
   * of the surface: RayIntersection() then reports the faces that share the edge, and whether their hits are one
   * crossing (the surface crosses the ray) or none (the ray touches a ridge or a valley of the surface) cannot be
   * decided from the ray parameters.  Merging equal parameters into one crossing (the procedure until 2026-11)
   * misclassified such points: e.g. a sub-cell of a cylinder (test/srcCutCellTetraTest) counted as inside the body,
   * 1/64 of the cell volume lost.  A ray with such a hit is rejected and the next direction is used; only when all
   * directions are ambiguous the majority of the parities of the merged crossings decides. */
  static const double directions[7][3]={
    {ClassificationRayDirection[0],ClassificationRayDirection[1],ClassificationRayDirection[2]},
    {-0.5617349158,0.8126394771,0.1552897640},{0.2364829515,-0.4150392311,0.8784531427},{-0.7071067812,-0.3162277660,-0.6324555320},
    {0.6146933536,0.2785329124,-0.7380917716},{-0.1883578281,-0.9417891405,0.2785329124},{0.9325048676,-0.3060718243,0.1915208563}};

  const cClassificationRayTree *tree=ActiveClassificationRayTree;
  const bool useTree=(tree!=NULL)&&(tree->Matches(surface,nSurface,EPS));
  int votesInside=0,votesOutside=0;

  for (int idir=0;idir<7;idir++) {
    double direction[3]={directions[idir][0],directions[idir][1],directions[idir][2]};
    const double directionLength=sqrt(direction[0]*direction[0]+direction[1]*direction[1]+direction[2]*direction[2]);
    vector<double> parameters;
    bool ambiguous=false;

    auto Test=[&](int nface) {
      double t,xLocal[2],xIntersection[3];

      if (surface[nface].RayIntersection(x,direction,t,xLocal,xIntersection,EPS)) {
        //the hit is within the tolerance of an edge (or of the origin): the barycentric margin of RayIntersection()
        const double faceLength=fmax(surface[nface].e0Length,surface[nface].e1Length);
        const double margin=(faceLength>0.0) ? 2.0*EPS/faceLength+1.0E-9 : 1.0E-9;

        if ((xLocal[0]<margin)||(xLocal[1]<margin)||(xLocal[0]+xLocal[1]>1.0-margin)||(t*directionLength<=EPS)) ambiguous=true;
        parameters.push_back(t);
      }
    };

    if (useTree) {
      vector<int> candidates;

      tree->GetCandidates(x,direction,candidates);
      for (vector<int>::const_iterator it=candidates.begin();it!=candidates.end();++it) Test(*it);

      if (VerifyClassificationAcceleration()) {
        vector<double> accelerated=parameters;
        bool a=ambiguous;

        parameters.clear();
        for (int nface=0;nface<nSurface;nface++) Test(nface);
        sort(accelerated.begin(),accelerated.end()),sort(parameters.begin(),parameters.end());
        if (accelerated!=parameters) exit(__LINE__,__FILE__,"Error: the accelerated surface classification differs from the linear scan");
        ambiguous=a||ambiguous;
      }
    }
    else for (int nface=0;nface<nSurface;nface++) Test(nface);

    sort(parameters.begin(),parameters.end());

    //two hits at the same distance are an edge crossing (or two sheets of the surface within the tolerance): ambiguous
    int crossings=0;
    double previous=0.0;
    const double absoluteTolerance=((EPS>0.0) ? EPS : 0.0)/directionLength;

    for (vector<double>::const_iterator it=parameters.begin();it!=parameters.end();++it) {
      const double scale=fmax(1.0,fabs(*it));
      const double tolerance=fmax(absoluteTolerance,128.0*numeric_limits<double>::epsilon()*scale);

      if (crossings==0 || fabs(*it-previous)>tolerance) {
        previous=*it;
        crossings++;
      }
      else ambiguous=true;
    }

    if (ambiguous==false) return crossings%2==0;
    if (crossings%2==0) votesOutside++;
    else votesInside++;
  }

  return votesOutside>=votesInside;
}

} // namespace

bool CutCell::PointInComputationalDomain(double *x,CutCell::cTriangleFace *SurfaceTriangulation,int nSurfaceTriangulation,double EPS) {
  return PointInTriangulatedComputationalDomain(x,SurfaceTriangulation,nSurfaceTriangulation,EPS);
}

CutCell::cTriangleFace *CutCell::BoundaryTriangleFaces=NULL;
int CutCell::nBoundaryTriangleFaces=0;

CutCell::cNASTRANnode *CutCell::BoundaryTriangleNodes=NULL;
int CutCell::nBoundaryTriangleNodes=0;

list<CutCell::cTriangleEdge> CutCell::BoundaryTriangleEdges;

cAMRstack<CutCell::cTriangleFaceDescriptor> CutCell::BoundaryTriangleFaceDescriptor;

CutCell::fCheckPointInsideDomain CutCell::CheckPointInsideDomain=CutCell::CheckPointInsideDomain_default;
CutCell::fInitRayTracingModule CutCell::InitRayTracingModule=CutCell::InitRayTracingModule_default;

double CutCell::xLocalMargin=0.0;

CutCell::cVolumeIntegrationAcceleration::cVolumeIntegrationAcceleration(cTriangleFace* SurfaceTriangulation,int nSurfaceTriangulation,double EPS) {
  previous=ActiveClassificationRayTree,tree=NULL;

  if ((SurfaceTriangulation!=NULL)&&(nSurfaceTriangulation>0)) {
    cClassificationRayTree *t=new cClassificationRayTree(SurfaceTriangulation,nSurfaceTriangulation,EPS);

    tree=t;
    ActiveClassificationRayTree=t;
  }
}

CutCell::cVolumeIntegrationAcceleration::~cVolumeIntegrationAcceleration() {
  if (tree!=NULL) {
    ActiveClassificationRayTree=static_cast<cClassificationRayTree*>(previous);
    delete static_cast<cClassificationRayTree*>(tree);
  }
}

/*struct cNodeCoordinates {
  double *x;
  int id;
};

struct cFaceNodeConnection {
  list<cNodeCoordinates>::iterator node[3];
};*/

//get triangulation signature
unsigned long int CutCell::GetTriangulationSignature() {
  CRC32 Signature;

  Signature.add(nBoundaryTriangleFaces);
  Signature.add(nBoundaryTriangleNodes);

  for (int nface=0;nface<CutCell::nBoundaryTriangleFaces;nface++) {
    Signature.add(BoundaryTriangleFaces[nface].x0Face,3);
    Signature.add(BoundaryTriangleFaces[nface].x1Face,3);
    Signature.add(BoundaryTriangleFaces[nface].x2Face,3);
  }

  return Signature.checksum();
}

void CutCell::PrintSurfaceTriangulationMesh(const char *fname,CutCell::cTriangleFace* SurfaceTriangulation,int nSurfaceTriangulation,double EPS) {
  int nface,pnode,cnt;
  bool flag;
  double *xNode,*xFace;

  list<cNodeCoordinates> nodeCoordinates;
  list<cNodeCoordinates>::iterator nodeitr;
  cFaceNodeConnection *FaceNodeConnection=new cFaceNodeConnection[nSurfaceTriangulation];

  //reconstruct the node list
  for (nface=0;nface<nSurfaceTriangulation;nface++) for (pnode=0;pnode<3;pnode++) {
    flag=false;

    switch (pnode) {
    case 0:
      xFace=(SurfaceTriangulation+nface)->x0Face;
      break;
    case 1:
      xFace=(SurfaceTriangulation+nface)->x1Face;
      break;
    case 2:
      xFace=(SurfaceTriangulation+nface)->x2Face;
      break;
    }

    for (nodeitr=nodeCoordinates.begin();nodeitr!=nodeCoordinates.end();nodeitr++) {
      xNode=nodeitr->x;

      if (pow(xFace[0]-xNode[0],2)+pow(xFace[1]-xNode[1],2)+pow(xFace[2]-xNode[2],2)<EPS*EPS) {
        flag=true;
        FaceNodeConnection[nface].node[pnode]=nodeitr;
        break;
      }
    }

    if (flag==false) {
      //the node is not found -> create new node
      cNodeCoordinates nd;

      nd.id=0;
      nd.x=xFace;
      nd.pic__shadow_attribute=SurfaceTriangulation[nface].pic__shadow_attribute;

      nd.nface=nface;

      nodeCoordinates.push_front(nd);

      FaceNodeConnection[nface].node[pnode]=nodeCoordinates.begin();
    }
  }


  //print the mesh
  FILE *fout=fopen(fname,"w");
  fprintf(fout,"VARIABLES=\"X\",\"Y\",\"Z\",\"Surface shadow attribute\", \"nface\"\nZONE N=%i, E=%i, DATAPACKING=POINT, ZONETYPE=FETRIANGLE\n",(int)nodeCoordinates.size(),nSurfaceTriangulation);


  for (cnt=1,nodeitr=nodeCoordinates.begin();nodeitr!=nodeCoordinates.end();nodeitr++) {
    nodeitr->id=cnt++;
    fprintf(fout,"%e %e %e %i %i\n",nodeitr->x[0],nodeitr->x[1],nodeitr->x[2],nodeitr->pic__shadow_attribute,nodeitr->nface);
  }

  for (nface=0;nface<nSurfaceTriangulation;nface++) {
    fprintf(fout,"%i %i %i\n",FaceNodeConnection[nface].node[0]->id,FaceNodeConnection[nface].node[1]->id,FaceNodeConnection[nface].node[2]->id);
  }

  fclose(fout);
  delete [] FaceNodeConnection;
}

void CutCell::PrintSurfaceData(const char *fname) {
#if  _CUT_CELL__TRIANGULAR_FACE__USER_DATA__MODE_ == _ON_AMR_MESH_
  int nface,i;

  int rank;
  MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR,&rank);

  //collect the surface data from all processors
  CMPI_channel pipe(1000000);

  if (rank==0) pipe.openRecvAll();
  else pipe.openSend(0);

  for (nface=0;nface<nBoundaryTriangleFaces;nface++) BoundaryTriangleFaces[nface].UserData.Gather(&pipe);

  if (rank==0) pipe.closeRecvAll();
  else pipe.closeSend();


  //output the data file
  if (rank==0) {
    FILE *fout=fopen(fname,"w");

    struct cNodelInterpolationBase {
      double TotalInterpolationWeight;
      int StencilLength;
      int StencilOffset;
    };

    struct cFaceInterpolationStencil {
      double Weight;
      cTriangleFaceUserData_internal *UserData;
      int nface;
    };

    //prepare the list of the faces that contains the same node
    cNodelInterpolationBase *InterpolationBase=new cNodelInterpolationBase[nBoundaryTriangleNodes];
    cFaceInterpolationStencil *Stencil=new cFaceInterpolationStencil[3*nBoundaryTriangleFaces];
    int maxStencilLength=0,offset=0;

    for (i=0;i<nBoundaryTriangleNodes;i++) {
      BoundaryTriangleNodes[i].id=i;
      InterpolationBase[i].TotalInterpolationWeight=0.0;
      InterpolationBase[i].StencilLength=0;
      InterpolationBase[i].StencilOffset=0;
    }

    for (nface=0;nface<nBoundaryTriangleFaces;nface++) for (i=0;i<3;i++) {
      InterpolationBase[BoundaryTriangleFaces[nface].node[i]->id].StencilLength++;
    }


    for (i=0;i<nBoundaryTriangleNodes;i++) {
      InterpolationBase[i].StencilOffset=offset;

      offset+=InterpolationBase[i].StencilLength;
      if (maxStencilLength<InterpolationBase[i].StencilLength) maxStencilLength=InterpolationBase[i].StencilLength;
    }

    //populate the interpolation base list
    for (i=0;i<nBoundaryTriangleNodes;i++) InterpolationBase[i].StencilLength=0;

    for (nface=0;nface<nBoundaryTriangleFaces;nface++) for (i=0;i<3;i++) {
      double weight=BoundaryTriangleFaces[nface].SurfaceArea;
      int nnode=BoundaryTriangleFaces[nface].node[i]->id;

      if (isfinite(weight)==false) {
        exit(__LINE__,__FILE__,"Error: area of one of the surface elements is not defined");
      }

      Stencil[InterpolationBase[nnode].StencilOffset+InterpolationBase[nnode].StencilLength].UserData=&(BoundaryTriangleFaces[nface].UserData);
      Stencil[InterpolationBase[nnode].StencilOffset+InterpolationBase[nnode].StencilLength].Weight=weight;
      Stencil[InterpolationBase[nnode].StencilOffset+InterpolationBase[nnode].StencilLength].nface=nface;

      InterpolationBase[nnode].TotalInterpolationWeight+=weight;
      InterpolationBase[nnode].StencilLength++;
    }

    //normalize the interpolation weights
    for (i=0;i<nBoundaryTriangleNodes;i++) for (nface=0;nface<InterpolationBase[i].StencilLength;nface++) {
      if (InterpolationBase[i].TotalInterpolationWeight>0.0) {
        Stencil[InterpolationBase[i].StencilOffset+nface].Weight/=InterpolationBase[i].TotalInterpolationWeight;
      }

      if (isfinite(Stencil[InterpolationBase[i].StencilOffset+nface].Weight)==false) {
        exit(__LINE__,__FILE__,"Error: area of one of the surface elements is not defined");
      }
    }

    double *InterpolationWeightList=new double [maxStencilLength];
    cTriangleFaceUserData_internal **InterpolationFaceList=new cTriangleFaceUserData_internal* [maxStencilLength];
    int SurfaceFaceList[maxStencilLength];

    //print the variable list
    fprintf(fout,"VARIABLES=\"X\",\"Y\",\"Z\",\"faceat\",\"Mesh File ID\"");
    BoundaryTriangleFaces[0].UserData.PrintVarableList(fout);
    fprintf(fout,"\nZONE N=%i, E=%i, DATAPACKING=POINT, ZONETYPE=FETRIANGLE\n",nBoundaryTriangleNodes,nBoundaryTriangleFaces);

    //print the list of the data points
    for (i=0;i<nBoundaryTriangleNodes;i++) {
      fprintf(fout,"%e %e %e ",BoundaryTriangleNodes[i].x[0],BoundaryTriangleNodes[i].x[1],BoundaryTriangleNodes[i].x[2]);

      //Prepare the interpolation stencil
      for (nface=0;nface<InterpolationBase[i].StencilLength;nface++) {
        InterpolationWeightList[nface]=Stencil[InterpolationBase[i].StencilOffset+nface].Weight;
        InterpolationFaceList[nface]=Stencil[InterpolationBase[i].StencilOffset+nface].UserData;
        SurfaceFaceList[nface]=Stencil[InterpolationBase[i].StencilOffset+nface].nface;
      }

      //output faceat and Mesh file for one of the faces that contains the node
      if (InterpolationBase[i].StencilLength!=0) {
        fprintf(fout,"%i %i ",BoundaryTriangleFaces[SurfaceFaceList[0]].attribute,BoundaryTriangleFaces[SurfaceFaceList[0]].MeshFileID);
      }
      else fprintf(fout,"-1 -1 ");

      //output the user-defined surface data
      BoundaryTriangleFaces[0].UserData.Print(fout,InterpolationWeightList,InterpolationFaceList,SurfaceFaceList,InterpolationBase[i].StencilLength);
      fprintf(fout,"\n");
    }

    //print the connectovoty list
    for (nface=0;nface<nBoundaryTriangleFaces;nface++) {
      fprintf(fout,"%i %i %i\n",1+BoundaryTriangleFaces[nface].node[0]->id,1+BoundaryTriangleFaces[nface].node[1]->id,1+BoundaryTriangleFaces[nface].node[2]->id);
    }

    //close the file
    fclose(fout);

    //delete the temporary buffers
    delete [] InterpolationBase;
    delete [] Stencil;
    delete [] InterpolationWeightList;
    delete [] InterpolationFaceList;
  }

  //flush the sampling buffer
  for (nface=0;nface<nBoundaryTriangleFaces;nface++) BoundaryTriangleFaces[nface].UserData.Flush();
#endif //  _CUT_CELL__TRIANGULAR_FACE__USER_DATA__MODE_
}


void CutCell::PrintSurfaceTriangulationMesh(const char *fname,const char *path) {
  // This overload is not constrained by cSurfaceMeshFile's legacy 600-byte
  // storage.  Keep the complete requested path in dynamic storage instead of
  // introducing another fixed-buffer overflow or silently truncated output.
  std::string fullname;
  if (!BuildSurfaceMeshPath(path,fname,&fullname)) return;

  PrintSurfaceTriangulationMesh(fullname.c_str());
}

void CutCell::PrintSurfaceTriangulationMesh(const char *fname) {
  long int nface,nnode,pnode;

  int rank;
  MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR,&rank);
  if (rank!=0) return;

  printf("$PREFIX: printing the surface triangulation mesh.....  ");

  class cTempNodeData {
  public:
    int shadow_attribute,faceat;
    long int nface;
    double cos_illumination_angle;
    int MeshFileID;
    double ExternalNormal[3];

    cTempNodeData() {
       shadow_attribute=0,faceat=0;
       nface=0;
       cos_illumination_angle=0.0;
       MeshFileID=0; 
       for (int i=0;i<3;i++) ExternalNormal[i]=0.0;
     }
  };

  cTempNodeData *TempNodeData=new cTempNodeData[nBoundaryTriangleNodes];

  for (nface=0;nface<nBoundaryTriangleFaces;nface++) {
    for (pnode=0;pnode<3;pnode++) {
      nnode=BoundaryTriangleFaces[nface].node[pnode]-BoundaryTriangleNodes;

      TempNodeData[nnode].shadow_attribute=BoundaryTriangleFaces[nface].pic__shadow_attribute;
      TempNodeData[nnode].faceat=BoundaryTriangleFaces[nface].attribute;
      TempNodeData[nnode].cos_illumination_angle=BoundaryTriangleFaces[nface].pic__cosine_illumination_angle;
      TempNodeData[nnode].nface=nface;
      TempNodeData[nnode].MeshFileID=BoundaryTriangleFaces[nface].MeshFileID;
      memcpy(TempNodeData[nnode].ExternalNormal,BoundaryTriangleFaces[nface].ExternalNormal,3*sizeof(double));

      if ((nnode<0)||(nnode>=nBoundaryTriangleNodes)) exit(__LINE__,__FILE__,"Error: out of range");
    }
  }


  //print the mesh
  FILE *fout=fopen(fname,"w");
  fprintf(fout,"VARIABLES=\"X\",\"Y\",\"Z\",\"Surface shadow attribute\", \"cos(face illumination angle)\", \"faceat\", \"nface\",\"Mesh File ID\", \"External NormX\",\"External NormY\",\"External NormZ\"");
  fprintf(fout,"\nZONE N=%i, E=%i, DATAPACKING=POINT, ZONETYPE=FETRIANGLE\n",nBoundaryTriangleNodes,nBoundaryTriangleFaces);

  for (nnode=0;nnode<nBoundaryTriangleNodes;nnode++) {
    fprintf(fout,"%e %e %e %i %e %i %ld %i %e %e %e\n",BoundaryTriangleNodes[nnode].x[0],BoundaryTriangleNodes[nnode].x[1],BoundaryTriangleNodes[nnode].x[2],
        TempNodeData[nnode].shadow_attribute,TempNodeData[nnode].cos_illumination_angle,TempNodeData[nnode].faceat,TempNodeData[nnode].nface,TempNodeData[nnode].MeshFileID,
        TempNodeData[nnode].ExternalNormal[0],TempNodeData[nnode].ExternalNormal[1],TempNodeData[nnode].ExternalNormal[2]);
  }

  for (nface=0;nface<nBoundaryTriangleFaces;nface++) {
    fprintf(fout,"%ld %ld %ld\n",1+(long int)(BoundaryTriangleFaces[nface].node[0]-BoundaryTriangleNodes),1+(long int)(BoundaryTriangleFaces[nface].node[1]-BoundaryTriangleNodes),1+(long int)(BoundaryTriangleFaces[nface].node[2]-BoundaryTriangleNodes));
  }

  fclose(fout);
  delete [] TempNodeData;

  printf("done. \n");
}


/*struct cNASTRANnode {
  double x[3];
  int id;
};

struct cNASTRANface {
  int node[3],faceat;
  double externalNormal[3];
};*/

void CutCell::ReadCEASurfaceMeshLongFormat(const char *fname,double UnitConversitonFactor) {
  cSurfaceMeshFile MeshFile;
  list<cSurfaceMeshFile> SurfaceMeshFileList;

  if (!AssignSurfaceMeshFileName(MeshFile.MeshFileName,fname)) return;
  MeshFile.faceat=-1;

  SurfaceMeshFileList.push_back(MeshFile);

  ReadCEASurfaceMeshLongFormat(SurfaceMeshFileList,UnitConversitonFactor);
}


void CutCell::SaveCEASurfaceMeshLongFormat(const char* fname) {
  FILE *fout=fopen(fname,"w");
  int nface,pnode,cnt;
  bool flag;
  double *xNode,*xFace;

  //output the numebr of the mesh elements 
  fprintf(fout,"%i %i\n",nBoundaryTriangleNodes,nBoundaryTriangleFaces); 

  //output the coordinates
  for (int i=0;i<nBoundaryTriangleNodes;i++) {   
     double *x=BoundaryTriangleNodes[i].x;
     fprintf(fout,"%e %e %e\n",x[0],x[1],x[2]);
  }

  //output the connectivity list  
  for (nface=0;nface<nBoundaryTriangleFaces;nface++) {
    fprintf(fout,"%i %i %i\n",BoundaryTriangleFaces[nface].node[0]->id,BoundaryTriangleFaces[nface].node[1]->id,BoundaryTriangleFaces[nface].node[2]->id);
  }

  fclose(fout);
}

void CutCell::SaveNastranSurfaceMeshLongFormat(const char* fname) {
  /*
   * This writer intentionally emits the small, documented NASTRAN subset
   * consumed by ReadNastranSurfaceMeshLongFormat(): each Cartesian GRID entry
   * occupies two free-field lines and each triangular element is CTRIA3.
   * Coordinates retain the caller's length unit; no implicit SI/km scaling is
   * performed.  Node and element IDs are serialization-local, consecutive,
   * and one based.  Therefore a read/write/read cycle promises geometry,
   * winding, connectivity, and the CTRIA3 property (AMPS face attribute), but
   * does not promise preservation of input record order or sparse input IDs.
   */
  if (fname==NULL) {
    exit(__LINE__,__FILE__,"Error: a null NASTRAN output filename was supplied");
    return;
  }
  if (nBoundaryTriangleNodes<0 || nBoundaryTriangleFaces<0 ||
      (nBoundaryTriangleNodes>0 && BoundaryTriangleNodes==NULL) ||
      (nBoundaryTriangleFaces>0 && BoundaryTriangleFaces==NULL)) {
    exit(__LINE__,__FILE__,
         "Error: inconsistent global surface arrays cannot be written as NASTRAN");
    return;
  }

  FILE *fout=fopen(fname,"w");
  if (fout==NULL) {
    const string message=string("Error: cannot open NASTRAN output file: ")+fname;
    exit(__LINE__,__FILE__,message.c_str());
    return;
  }

  fprintf(fout,"$ AMPS triangular surface: free-field GRID-star/CTRIA3\n");
  for (int nnode=0;nnode<nBoundaryTriangleNodes;nnode++) {
    const double *x=BoundaryTriangleNodes[nnode].x;
    fprintf(fout,"GRID* %d 0 %.17e %.17e\n",nnode+1,x[0],x[1]);
    fprintf(fout,"* %.17e\n",x[2]);
  }

  for (int nface=0;nface<nBoundaryTriangleFaces;nface++) {
    const ptrdiff_t i0=BoundaryTriangleFaces[nface].node[0]-BoundaryTriangleNodes;
    const ptrdiff_t i1=BoundaryTriangleFaces[nface].node[1]-BoundaryTriangleNodes;
    const ptrdiff_t i2=BoundaryTriangleFaces[nface].node[2]-BoundaryTriangleNodes;

    if (i0<0 || i0>=nBoundaryTriangleNodes ||
        i1<0 || i1>=nBoundaryTriangleNodes ||
        i2<0 || i2>=nBoundaryTriangleNodes) {
      fclose(fout);
      exit(__LINE__,__FILE__,
           "Error: a NASTRAN face references a node outside the global node array");
      return;
    }

    fprintf(fout,"CTRIA3 %d %d %td %td %td\n",nface+1,
            BoundaryTriangleFaces[nface].attribute,i0+1,i1+1,i2+1);
  }

  // The reader requests the record following the last CTRIA3 to terminate its
  // loop, so emit an explicit non-element sentinel rather than relying on EOF
  // behavior of the legacy input wrapper.
  fprintf(fout,"ENDDATA\n");

  if (fclose(fout)!=0) {
    exit(__LINE__,__FILE__,"Error: failed to close the NASTRAN output file");
  }
}

void CutCell::ReadCEASurfaceMeshLongFormat(list<cSurfaceMeshFile> SurfaceMeshFileList,double UnitConversitonFactor) {
  CiFileOperations ifile;
  char str[10000],dat[10000],*endptr;
  long int idim,nnodes=0,nfaces=0;
  long int nTriangulationNodes=-1,nTriangulationFaces=-1;
  int faceat,NodeNumberOffset=0;

  if (BoundaryTriangleFaces!=NULL) exit(__LINE__,__FILE__,"Error: redifinition of the surface triangulation array");


  cNASTRANnode node;
  vector<cNASTRANnode> nodes;

  cNASTRANface face;
  vector<cNASTRANface> faces;

  //loop through all mesh files
  list<cSurfaceMeshFile>::iterator MeshFile;

  for (MeshFile=SurfaceMeshFileList.begin();MeshFile!=SurfaceMeshFileList.end();MeshFile++) {
    ifile.openfile(MeshFile->MeshFileName);
    faceat=(MeshFile->faceat!=-1) ? MeshFile->faceat : 0;

    do {
     ifile.GetInputStr(str,sizeof(str));

     if ((str[0]>='0')||(str[0]<='9')) {
       //the fist line file a number has been found
       ifile.CutInputStr(dat,str);
       nTriangulationNodes=strtol(dat,&endptr,10);

       ifile.CutInputStr(dat,str);
       nTriangulationFaces=strtol(dat,&endptr,10);
     }
    }
    while (nTriangulationNodes==-1);


    //read nodes from the file
    for (int cnt=0;cnt<nTriangulationNodes;cnt++) {
      ifile.GetInputStr(str,sizeof(str));
      node.id=cnt+1;

      ifile.CutInputStr(dat,str);
      node.x[0]=UnitConversitonFactor*strtod(dat,&endptr);

      ifile.CutInputStr(dat,str);
      node.x[1]=UnitConversitonFactor*strtod(dat,&endptr);

      ifile.CutInputStr(dat,str);
      node.x[2]=UnitConversitonFactor*strtod(dat,&endptr);

      nodes.push_back(node);
      nnodes++;
    }


    //read the face information
    for (int cnt=0;cnt<nTriangulationFaces;cnt++) {
      ifile.GetInputStr(str,sizeof(str));

      face.faceat=faceat;

      for (idim=0;idim<3;idim++) {
        ifile.CutInputStr(dat,str);
        face.node[idim]=NodeNumberOffset+strtol(dat,&endptr,10)-1;
      }

      nfaces++;
      faces.push_back(face);
    }

    ifile.closefile();
    NodeNumberOffset=nodes.size();
  }


  //create the surface triangulation array
  long int nd,nfc;

  nBoundaryTriangleFaces=nfaces;
  BoundaryTriangleFaces=new cTriangleFace[nfaces];

  nBoundaryTriangleNodes=nnodes;
  BoundaryTriangleNodes=new cNASTRANnode[nnodes];

  //copy nodes and faces into the array
  for (nd=0;nd<nnodes;nd++) {
    BoundaryTriangleNodes[nd]=nodes[nd];
    for (int idim=0;idim<3;idim++) BoundaryTriangleNodes[nd].BallAveragedExternalNormal[idim]=0.0;
  }

  for (nfc=0;nfc<nfaces;nfc++) {
    BoundaryTriangleFaces[nfc].SetFaceNodes(nodes[faces[nfc].node[0]].x,nodes[faces[nfc].node[1]].x,nodes[faces[nfc].node[2]].x);

    for (int idim=0;idim<3;idim++) BoundaryTriangleFaces[nfc].node[idim]=BoundaryTriangleNodes+faces[nfc].node[idim];
    BoundaryTriangleFaces[nfc].attribute=faces[nfc].faceat;
    BoundaryTriangleFaces[nfc].Temp_ID=nfc;
  }
}




void CutCell::ReadNastranSurfaceMeshLongFormat(list<cSurfaceMeshFile> SurfaceMeshFileList,double *xSurfaceMin,double *xSurfaceMax,double EPS) {
  CiFileOperations ifile;
  char str[10000],dat[10000],*endptr;
  long int i,j,idim,nnodes=0,nfaces=0;
  int MeshFileID=0;

  if (BoundaryTriangleFaces!=NULL) exit(__LINE__,__FILE__,"Error: redifinition of the surface triangulation array");


  cNASTRANnode node;
  vector<cNASTRANnode> nodes;

  cNASTRANface face;
  vector<cNASTRANface> faces;

  //loop through all mesh files
  list<cSurfaceMeshFile>::iterator MeshFile;

  for (MeshFile=SurfaceMeshFileList.begin();MeshFile!=SurfaceMeshFileList.end();MeshFile++) {
    ifile.openfile(MeshFile->MeshFileName);
    ifile.GetInputStr(str,sizeof(str));

    //read nodes from the file

    ifile.GetInputStr(str,sizeof(str));
    ifile.CutInputStr(dat,str);

    //load the nodes
    while (strcmp("GRID*",dat)==0) {
      ifile.CutInputStr(dat,str);
      node.id=strtol(dat,&endptr,10);

      ifile.CutInputStr(dat,str);
      ifile.CutInputStr(dat,str);
      node.x[0]=strtod(dat,&endptr);

      ifile.CutInputStr(dat,str);
      node.x[1]=strtod(dat,&endptr);

      ifile.GetInputStr(str,sizeof(str));
      ifile.CutInputStr(dat,str);

      ifile.CutInputStr(dat,str);
      node.x[2]=strtod(dat,&endptr);


      if (nnodes==0) for (idim=0;idim<3;idim++) xSurfaceMin[idim]=node.x[idim],xSurfaceMax[idim]=node.x[idim];
      else {
        for (idim=0;idim<3;idim++) {
          if (xSurfaceMin[idim]>node.x[idim]) xSurfaceMin[idim]=node.x[idim];
          if (xSurfaceMax[idim]<node.x[idim]) xSurfaceMax[idim]=node.x[idim];
        }
      }

      nodes.push_back(node);
      nnodes++;

      ifile.GetInputStr(str,sizeof(str));
      ifile.CutInputStr(dat,str);
    }

    //find the beginig for the face information
    while (strcmp("CBAR",dat)==0) {
      ifile.GetInputStr(str,sizeof(str));
      ifile.CutInputStr(dat,str);
    }

    //read the face information
    while (strcmp("CTRIA3",dat)==0) {
      ifile.CutInputStr(dat,str);

      ifile.CutInputStr(dat,str);
      face.faceat=(MeshFile->faceat==-1) ? strtol(dat,&endptr,10) : MeshFile->faceat;

      face.MeshFileID=MeshFileID;

      for (idim=0;idim<3;idim++) {
        ifile.CutInputStr(dat,str);
        face.node[idim]=strtol(dat,&endptr,10);
      }

      nfaces++;
      faces.push_back(face);

      ifile.GetInputStr(str,sizeof(str));
      ifile.CutInputStr(dat,str);
    }

    MeshFileID++;
    ifile.closefile();
  }


  //check the distances between nodes
  long int nNode0,nNode1;
  long int nd,nfc,id;
  double d,*xNode0,*xNode1;

  for (nNode0=0;nNode0<nnodes;nNode0++) {
    xNode0=nodes[nNode0].x;

    for (nNode1=nNode0+1;nNode1<nnodes;nNode1++) {
      xNode1=nodes[nNode1].x;
      d=sqrt(pow(xNode1[0]-xNode0[0],2)+pow(xNode1[1]-xNode0[1],2)+pow(xNode1[2]-xNode0[2],2));

      if (d<EPS) {
        id=nodes[nNode1].id;

        //change the node's of the faces
        for (nfc=0;nfc<nfaces;nfc++) for (idim=0;idim<3;idim++) if (faces[nfc].node[idim]==id) faces[nfc].node[idim]=nodes[nNode0].id;

        //remove the node
        nodes.erase(nodes.begin()+nNode1);
        --nNode1;
        --nnodes;
      }
    }
  }

  //remove faces that have at least two identical node
  int *nlist;
  bool removeface;

  for (nfc=0;nfc<nfaces;nfc++) {
    nlist=faces[nfc].node;
    removeface=false;

    for (i=0;i<3;i++) for (j=i+1;j<3;j++) if (nlist[i]==nlist[j]) removeface=true; //remove the face

    if (removeface==true) {
      faces.erase(faces.begin()+nfc);
      --nfc;
      --nfaces;
    }
  }


  //renumerate nodes
  for (nfc=0;nfc<nfaces;nfc++) for (idim=0;idim<3;idim++) {
    id=faces[nfc].node[idim];

    for (nd=0;nd<nnodes;nd++) if (nodes[nd].id==id) {
      faces[nfc].node[idim]=nd;
      break;
    }
  }

  for (nd=0;nd<nnodes;nd++) nodes[nd].id=nd;


  //create the surface triangulation array
  nBoundaryTriangleFaces=nfaces;
  BoundaryTriangleFaces=new cTriangleFace[nfaces];

  nBoundaryTriangleNodes=nnodes;
  BoundaryTriangleNodes=new cNASTRANnode[nnodes];

  //copy the local nodes' vector into the array
  for (nd=0;nd<nnodes;nd++) {
    BoundaryTriangleNodes[nd]=nodes[nd];
    for (int idim=0;idim<3;idim++) BoundaryTriangleNodes[nd].BallAveragedExternalNormal[idim]=0.0;
  }

  for (nfc=0;nfc<nfaces;nfc++) {
    BoundaryTriangleFaces[nfc].SetFaceNodes(nodes[faces[nfc].node[0]].x,nodes[faces[nfc].node[1]].x,nodes[faces[nfc].node[2]].x);
    BoundaryTriangleFaces[nfc].Temp_ID=nfc;
    BoundaryTriangleFaces[nfc].MeshFileID=faces[nfc].MeshFileID;

    for (int idim=0;idim<3;idim++) BoundaryTriangleFaces[nfc].node[idim]=BoundaryTriangleNodes+faces[nfc].node[idim];
  }

  //calculate external normals to the faces
  double x0[3],e0[3],e1[3],SearchDirection[3],l,l0;
  long int nface;
  cNASTRANface *fcptr;
  cNASTRANnode *nd0,*nd1,*nd2;
  double xLocal[2];

  const double angleCosMin=cos(85.0/180.0*3.141592654);

  int nStartFace,nFinishFace,nTotalThreads,ThisThread,nFaceThread;

  MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR,&ThisThread);
  MPI_Comm_size(MPI_GLOBAL_COMMUNICATOR,&nTotalThreads);

  nFaceThread=nfaces/nTotalThreads;
  nStartFace=nFaceThread*ThisThread;
  nFinishFace=nStartFace+nFaceThread;
  if (ThisThread==nTotalThreads-1) nFinishFace=nfaces;



  for (nface=nStartFace;nface<nFinishFace;nface++) {
    fcptr=&faces[nface];

    nd0=&nodes[fcptr->node[0]];
    nd1=&nodes[fcptr->node[1]];
    nd2=&nodes[fcptr->node[2]];

    do {
      xLocal[0]=sqrt(rnd());
      xLocal[1]=(1.0-xLocal[0])*rnd();
    }
    while ((xLocal[0]<1.0E-4)||(xLocal[1]<1.0E-4)||(1.0-xLocal[0]-xLocal[1]<1.0E-4));

    for (idim=0,l=0.0,l0=0.0;idim<3;idim++) {
      e0[idim]=nd1->x[idim]-nd0->x[idim],e1[idim]=nd2->x[idim]-nd0->x[idim];
      x0[idim]=nd0->x[idim]+xLocal[0]*e0[idim]+xLocal[1]*e1[idim];

      SearchDirection[idim]=sqrt(-2.0*log(rnd()))*cos(2.0*3.1415926*rnd());
      l+=pow(SearchDirection[idim],2);
      l0+=SearchDirection[idim]*BoundaryTriangleFaces[nface].ExternalNormal[idim];
    }

    l=sqrt(l);
    if (l0<0.0) l*=-1.0;

    for (idim=0;idim<3;idim++) SearchDirection[idim]/=l;

    //count face intersections
    int nIntersections=0;

    for (nfc=0;nfc<nfaces;nfc++) if (nfc!=nface) {
      if (BoundaryTriangleFaces[nfc].RayIntersection(x0,SearchDirection,EPS)==true) nIntersections++;
    }

    if (nIntersections%2!=0) {
      //the norm has to be reversed
      for (idim=0;idim<3;idim++) BoundaryTriangleFaces[nface].ExternalNormal[idim]*=-1.0;
    }
  }

  //collect the surface normals
  double sendBuffer[3*2*nFaceThread];
  int thread,cnt;

  for (thread=0;thread<nTotalThreads;thread++) {
    nStartFace=nFaceThread*thread;
    nFinishFace=nStartFace+nFaceThread;
    if (thread==nTotalThreads-1) nFinishFace=nfaces;

    if (thread==ThisThread) {
      for (nface=nStartFace,cnt=0;nface<nFinishFace;nface++,cnt++) memcpy(sendBuffer+3*cnt,BoundaryTriangleFaces[nface].ExternalNormal,3*sizeof(double));
    }

    MPI_Bcast(sendBuffer,3*(nFinishFace-nStartFace),MPI_DOUBLE,thread,MPI_GLOBAL_COMMUNICATOR);

    if (thread!=ThisThread) {
      for (nface=nStartFace,cnt=0;nface<nFinishFace;nface++,cnt++) memcpy(BoundaryTriangleFaces[nface].ExternalNormal,sendBuffer+3*cnt,3*sizeof(double));
    }
  }

  //set up the face attribute
  for (nfc=0;nfc<nfaces;nfc++) {
    memcpy(faces[nfc].externalNormal,BoundaryTriangleFaces[nfc].ExternalNormal,3*sizeof(double));
    BoundaryTriangleFaces[nfc].attribute=faces[nfc].faceat;
  }

  //calculate the ball averaged normal for the surface nodes
  for (nfc=0;nfc<nfaces;nfc++) for (int nd=0;nd<3;nd++) for (int idim=0;idim<3;idim++) {
    BoundaryTriangleFaces[nfc].node[nd]->BallAveragedExternalNormal[idim]+=BoundaryTriangleFaces[nfc].ExternalNormal[idim];
  }

  for (int nd=0;nd<nBoundaryTriangleNodes;nd++) {
    double l;
    int idim;

    for (idim=0,l=0.0;idim<3;idim++) l+=pow(BoundaryTriangleNodes[nd].BallAveragedExternalNormal[idim],2);

    if (l>1.0E-50) {
      for (idim=0,l=sqrt(l);idim<3;idim++) BoundaryTriangleNodes[nd].BallAveragedExternalNormal[idim]/=l;
    }
  }

}

void CutCell::ReadNastranSurfaceMeshLongFormat(list<cSurfaceMeshFile> SurfaceMeshFileList,double UnitConversitonFactor) {
  CiFileOperations ifile;
  char str[10000],dat[10000],*endptr;
  int idim,nnodes=0,nfaces=0,MeshFileID=1;

  if (BoundaryTriangleFaces!=NULL) exit(__LINE__,__FILE__,"Error: redifinition of the surface triangulation array");


  cNASTRANnode node;
  vector<cNASTRANnode> nodes;

  cNASTRANface face;
  vector<cNASTRANface> faces;

  //loop through all mesh files
  list<cSurfaceMeshFile>::iterator MeshFile;

  for (MeshFile=SurfaceMeshFileList.begin();MeshFile!=SurfaceMeshFileList.end();MeshFile++) {
    /* NASTRAN GRID identifiers are keys, not dense array offsets.  A valid
     * deck may use sparse IDs and may list them in any order.  Build a map for
     * this file to the corresponding index in the concatenated AMPS node
     * vector.  Keeping the map per file also permits independent decks to
     * reuse the same external IDs without cross-file aliasing. */
    unordered_map<int,int> NodeIdToIndex;

    ifile.openfile(MeshFile->MeshFileName);
    ifile.GetInputStr(str,sizeof(str));

    //read nodes from the file
    ifile.GetInputStr(str,sizeof(str));
    ifile.CutInputStr(dat,str);

    //load the nodes
    while (strcmp("GRID*",dat)==0) {
      ifile.CutInputStr(dat,str);
      node.id=strtol(dat,&endptr,10);

      if (NodeIdToIndex.find(node.id)!=NodeIdToIndex.end()) {
        exit(__LINE__,__FILE__,"Error: duplicate GRID identifier in a NASTRAN surface mesh");
        ifile.closefile();
        return;
      }

      ifile.CutInputStr(dat,str);
      ifile.CutInputStr(dat,str);
      node.x[0]=UnitConversitonFactor*strtod(dat,&endptr);

      ifile.CutInputStr(dat,str);
      node.x[1]=UnitConversitonFactor*strtod(dat,&endptr);

      ifile.GetInputStr(str,sizeof(str));
      ifile.CutInputStr(dat,str);

      ifile.CutInputStr(dat,str);
      node.x[2]=UnitConversitonFactor*strtod(dat,&endptr);

      NodeIdToIndex[node.id]=nnodes;
      nodes.push_back(node);
      nnodes++;

      ifile.GetInputStr(str,sizeof(str));
      ifile.CutInputStr(dat,str);
    }

    //find the beginig for the face information
    while (strcmp("CBAR",dat)==0) {
      ifile.GetInputStr(str,sizeof(str));
      ifile.CutInputStr(dat,str);
    }

    //read the face information
    while (strcmp("CTRIA3",dat)==0) {
      ifile.CutInputStr(dat,str);

      ifile.CutInputStr(dat,str);
      face.faceat=(MeshFile->faceat==-1) ? strtol(dat,&endptr,10) : MeshFile->faceat;

      face.MeshFileID=MeshFileID;

      for (idim=0;idim<3;idim++) {
        ifile.CutInputStr(dat,str);
        const int ExternalNodeId=strtol(dat,&endptr,10);
        const unordered_map<int,int>::const_iterator NodeEntry=
            NodeIdToIndex.find(ExternalNodeId);

        if (NodeEntry==NodeIdToIndex.end()) {
          exit(__LINE__,__FILE__,
               "Error: CTRIA3 references an undefined GRID identifier");
          ifile.closefile();
          return;
        }

        face.node[idim]=NodeEntry->second;
      }

      nfaces++;
      faces.push_back(face);

      ifile.GetInputStr(str,sizeof(str));
      ifile.CutInputStr(dat,str);
    }

    MeshFileID++;
    ifile.closefile();
  }



  //create the surface triangulation array
  int nd,nfc;

  nBoundaryTriangleFaces=nfaces;
  BoundaryTriangleFaces=new cTriangleFace[nfaces];

  nBoundaryTriangleNodes=nnodes;
  BoundaryTriangleNodes=new cNASTRANnode[nnodes];

  //copy nodes and faces into the array
  for (nd=0;nd<nnodes;nd++) {
    BoundaryTriangleNodes[nd]=nodes[nd];
    for (int idim=0;idim<3;idim++) BoundaryTriangleNodes[nd].BallAveragedExternalNormal[idim]=0.0;
  }

  for (nfc=0;nfc<nfaces;nfc++) {
    BoundaryTriangleFaces[nfc].SetFaceNodes(nodes[faces[nfc].node[0]].x,nodes[faces[nfc].node[1]].x,nodes[faces[nfc].node[2]].x);

    for (int idim=0;idim<3;idim++) BoundaryTriangleFaces[nfc].node[idim]=BoundaryTriangleNodes+faces[nfc].node[idim];
    BoundaryTriangleFaces[nfc].attribute=faces[nfc].faceat;
    BoundaryTriangleFaces[nfc].Temp_ID=nfc;
    BoundaryTriangleFaces[nfc].MeshFileID=faces[nfc].MeshFileID;
  }

}


//begin: read surface mesh with a given cconvertion factor
void CutCell::ReadNastranSurfaceMeshLongFormat(const char *fname,double UnitConversitonFactor) {
  cSurfaceMeshFile MeshFile;
  list<cSurfaceMeshFile> MeshFileList;

  if (!AssignSurfaceMeshFileName(MeshFile.MeshFileName,fname)) return;
  MeshFile.faceat=-1;

  MeshFileList.push_back(MeshFile);

  ReadNastranSurfaceMeshLongFormat(MeshFileList,UnitConversitonFactor);
}



void CutCell::ReadNastranSurfaceMeshLongFormat(const char *fname,const char *path,double UnitConversitonFactor) {
  cSurfaceMeshFile MeshFile;
  list<cSurfaceMeshFile> MeshFileList;

  if (!AssignSurfaceMeshFileName(MeshFile.MeshFileName,path,fname)) return;
  MeshFile.faceat=-1;

  MeshFileList.push_back(MeshFile);

  ReadNastranSurfaceMeshLongFormat(MeshFileList,UnitConversitonFactor);
}

void CutCell::ReadNastranSurfaceMeshLongFormat(list<cSurfaceMeshFile> SurfaceMeshFileList,const char *path,double UnitConversitonFactor) {
  list<cSurfaceMeshFile> tempSurfaceMeshFileList;
  list<cSurfaceMeshFile>::iterator MeshFile,tempMeshFile;

  tempSurfaceMeshFileList=SurfaceMeshFileList;

  for (tempMeshFile=tempSurfaceMeshFileList.begin(),MeshFile=SurfaceMeshFileList.begin();tempMeshFile!=tempSurfaceMeshFileList.end();tempMeshFile++,MeshFile++) {
    if (!AssignSurfaceMeshFileName(tempMeshFile->MeshFileName,path,
                                   MeshFile->MeshFileName)) return;
  }

  ReadNastranSurfaceMeshLongFormat(tempSurfaceMeshFileList,UnitConversitonFactor);
}
//end: read surface mesh with a given cconvertion factor

//begin: read surface mesh given in km
void CutCell::ReadNastranSurfaceMeshLongFormat_km(list<cSurfaceMeshFile> MeshFileList) {
  ReadNastranSurfaceMeshLongFormat(MeshFileList,1.0E3);
}

void CutCell::ReadNastranSurfaceMeshLongFormat_km(const char *fname) {
  cSurfaceMeshFile MeshFile;
  list<cSurfaceMeshFile> MeshFileList;

  if (!AssignSurfaceMeshFileName(MeshFile.MeshFileName,fname)) return;
  MeshFile.faceat=-1;

  MeshFileList.push_back(MeshFile);

  ReadNastranSurfaceMeshLongFormat(MeshFileList,1.0E3);
}
//end: read surface mesh given in km

//begin: read surface mesh given in km, and a path to the file
void CutCell::ReadNastranSurfaceMeshLongFormat_km(const char *fname,const char *path) {
  cSurfaceMeshFile MeshFile;
  list<cSurfaceMeshFile> MeshFileList;

  if (!AssignSurfaceMeshFileName(MeshFile.MeshFileName,path,fname)) return;
  MeshFile.faceat=-1;

  MeshFileList.push_back(MeshFile);

  ReadNastranSurfaceMeshLongFormat_km(MeshFileList);
}

void CutCell::ReadNastranSurfaceMeshLongFormat_km(list<cSurfaceMeshFile> SurfaceMeshFileList,const char *path) {
  list<cSurfaceMeshFile> tempSurfaceMeshFileList;
  list<cSurfaceMeshFile>::iterator MeshFile,tempMeshFile;

  tempSurfaceMeshFileList=SurfaceMeshFileList;

  for (tempMeshFile=tempSurfaceMeshFileList.begin(),MeshFile=SurfaceMeshFileList.begin();tempMeshFile!=tempSurfaceMeshFileList.end();tempMeshFile++,MeshFile++) {
    if (!AssignSurfaceMeshFileName(tempMeshFile->MeshFileName,path,
                                   MeshFile->MeshFileName)) return;
  }

  ReadNastranSurfaceMeshLongFormat_km(tempSurfaceMeshFileList);
}
//end: read surface mesh given in km


//calcualte the size limit of the surface mesh
void CutCell::GetSurfaceSizeLimits(double* xmin,double *xmax) {
  int idim;
  long int nnode;

  for (idim=0;idim<3;idim++) xmin[idim]=BoundaryTriangleNodes->x[idim],xmax[idim]=BoundaryTriangleNodes->x[idim];

  for (nnode=1;nnode<nBoundaryTriangleNodes;nnode++) for (idim=0;idim<3;idim++) {
    if (xmin[idim]>BoundaryTriangleNodes[nnode].x[idim]) xmin[idim]=BoundaryTriangleNodes[nnode].x[idim];
    if (xmax[idim]<BoundaryTriangleNodes[nnode].x[idim]) xmax[idim]=BoundaryTriangleNodes[nnode].x[idim];
  }
}


//init the ray tracing module of AMPS
void CutCell::InitRayTracingModule_default() {
  PIC::RayTracing::Init();
}

//check weather a point (x0) in insed the domain:
//if the number if interasections of the ray (x=x0+l*t) is even than the point is within the domain; otherwise the point is outsede the domain
//l -> is a random ray (intersection search) direction
bool CutCell::CheckPointInsideDomain_default(double *x,CutCell::cTriangleFace* SurfaceTriangulation,int nSurfaceTriangulation,bool ParallelCheck,double EPS) {
  int iIntersections;
  double SearchDirection[3],l;
  int idim;
  bool flag=true;

  if (SurfaceTriangulation==NULL) return true;

  static bool initflag=false;
  static int ThisThread,nTotalThreads;

  if (initflag==false) {
    MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR,&ThisThread);
    MPI_Comm_size(MPI_GLOBAL_COMMUNICATOR,&nTotalThreads);
    initflag=true;
  }

  bool flagbuffer[nTotalThreads];

  do {
    //distribute ditrction of the search
    for (l=0.0,idim=0;idim<3;idim++) {
      SearchDirection[idim]=sqrt(-2.0*log(rnd()))*cos(2.0*3.1415926*rnd());
      l+=pow(SearchDirection[idim],2);
    }

    if (ParallelCheck==true) MPI_Bcast(SearchDirection,3,MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);

    for (l=sqrt(l),idim=0;idim<3;idim++) SearchDirection[idim]/=l;
    iIntersections=0;
    flag=true;

    //find intersections with the faces on the mesh
   double xLength,xTarget[3];

   // The segment endpoint must be outside every internal surface for the
   // even/odd intersection test to classify the starting point.  The old
   // |x| length can terminate inside a body when x is just above its surface
   // and the random direction points inward, producing a false "inside"
   // result.  Twice the AMR-domain diagonal reaches beyond the containing
   // box from any point in the domain and is independent of the coordinate
   // origin or body radius.
   xLength=0.0;
   // AMR domain extents contain one entry per mesh dimension.  The ray below
   // remains a three-component geometric vector, but its required escape
   // length must only read coordinates that exist in the selected mesh.
   for (int idim=0;idim<_MESH_DIMENSION_;idim++) {
     const double extent=PIC::Mesh::mesh->xGlobalMax[idim]-
         PIC::Mesh::mesh->xGlobalMin[idim];
     xLength+=extent*extent;
   }
   xLength=max(2.0*sqrt(xLength),1.0);
   for (int idim=0;idim<3;idim++) xTarget[idim]=x[idim]+SearchDirection[idim]*xLength; 

   iIntersections=PIC::RayTracing::CountFaceIntersectionNumber(x,xTarget,-1,ParallelCheck,NULL);
   flag=true;


    if (ParallelCheck==true) {
      MPI_Gather(&flag,sizeof(bool),MPI_CHAR,flagbuffer,sizeof(bool),MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
      if (ThisThread==0) for (int thread=1;thread<nTotalThreads;thread++) if (flagbuffer[thread]==false) flag=false;
      MPI_Bcast(&flag,sizeof(bool),MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
    }
  }
  while (flag==false);

  if (ParallelCheck==true) {
    int t;

    MPI_Allreduce(&iIntersections,&t,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    iIntersections=t;
  }


  return (2*(iIntersections/2)==iIntersections) ? true : false;
}

bool CutCell::GetClosestSurfaceIntersectionPoint(double *x0,double *lSearch,double *xIntersection,double &tIntersection,CutCell::cTriangleFace* &FaceIntersection,CutCell::cTriangleFace* SurfaceTriangulation,int nSurfaceTriangulation,double EPS) {
  int nface,nfaceStart,nfaceFinish,nFaceIntersection=-1;
  double t;

  FaceIntersection=NULL,tIntersection=0.0;

  static bool initflag=false;
  static int ThisThread,nTotalThreads;

  if (initflag==false) {
    MPI_Comm_rank(MPI_GLOBAL_COMMUNICATOR,&ThisThread);
    MPI_Comm_size(MPI_GLOBAL_COMMUNICATOR,&nTotalThreads);
    initflag=true;
  }

  MPI_Bcast(lSearch,3,MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);

  nfaceStart=ThisThread*(nSurfaceTriangulation/nTotalThreads);
  nfaceFinish=(ThisThread+1)*(nSurfaceTriangulation/nTotalThreads);
  if (ThisThread==nTotalThreads-1) nfaceFinish=nSurfaceTriangulation;

  for (nface=nfaceStart;nface<nfaceFinish;nface++) {
    if (SurfaceTriangulation[nface].RayIntersection(x0,lSearch,t,EPS)==true) {
      if (FaceIntersection==NULL) {
        FaceIntersection=SurfaceTriangulation+nface,tIntersection=t,nFaceIntersection=nface;
        for (int idim=0;idim<3;idim++) xIntersection[idim]=x0[idim]+t*lSearch[idim];
      }
      else {
        if (t<tIntersection) {
          FaceIntersection=SurfaceTriangulation+nface,tIntersection=t,nFaceIntersection=nface;
          for (int idim=0;idim<3;idim++) xIntersection[idim]=x0[idim]+t*lSearch[idim];
        }
      }
    }
  }

  struct cBuffer {
    int nFaceIntersection;
    double tIntersection;
  };

  cBuffer buffer[nTotalThreads],t1;


  buffer[0].nFaceIntersection=nFaceIntersection;
  buffer[0].tIntersection=tIntersection;

  cBuffer bufferRecv[nTotalThreads];

  MPI_Gather(buffer,sizeof(cBuffer),MPI_CHAR,bufferRecv,sizeof(cBuffer),MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);
  memcpy(buffer,bufferRecv,nTotalThreads*sizeof(cBuffer));

  if (ThisThread==0) {
    for (int thread=1;thread<nTotalThreads;thread++) if (buffer[thread].nFaceIntersection!=-1) if ((tIntersection>buffer[thread].tIntersection)||(nFaceIntersection==-1)) {
      tIntersection=buffer[thread].tIntersection;
      nFaceIntersection=buffer[thread].nFaceIntersection;
    }
  }

  t1.nFaceIntersection=nFaceIntersection;
  t1.tIntersection=tIntersection;
  MPI_Bcast(&t1,sizeof(cBuffer),MPI_CHAR,0,MPI_GLOBAL_COMMUNICATOR);

  if (t1.nFaceIntersection!=-1) {
    FaceIntersection=SurfaceTriangulation+t1.nFaceIntersection,tIntersection=t1.tIntersection,nFaceIntersection=t1.nFaceIntersection;
    for (int idim=0;idim<3;idim++) xIntersection[idim]=x0[idim]+tIntersection*lSearch[idim];
  }

  return (FaceIntersection==NULL) ? false : true;
}


// Preserve the intersection decisions used for recursive cell-volume
// integration. This path uses a contracted interior for the volume test below,
// with its own tolerance and quadrature behavior. The closed BlockIntersection
// predicate keeps conservative collision candidates for AMR leaves.
bool CutCell::CellMeasureBoxIntersection(const cTriangleFace& face,const double *xmin,const double *xmax,double EPS) {
  const double *vertices[3]={face.x0Face,face.x1Face,face.x2Face};

  const auto pointNearBox=[&](const double *point,int skipAxis) {
    for (int axis=0;axis<3;axis++) {
      if (axis==skipAxis) continue;
      if (point[axis]<xmin[axis]-EPS || point[axis]>xmax[axis]+EPS) return false;
    }
    return true;
  };

  for (auto point : vertices) if (pointNearBox(point,-1)) return true;

  for (int axis=0;axis<3;axis++) {
    const double a=vertices[0][axis],b=vertices[1][axis],c=vertices[2][axis];
    const double triangleMin=std::min(a,std::min(b,c))-EPS;
    const double triangleMax=std::max(a,std::max(b,c))+EPS;
    if (triangleMax<xmin[axis]-EPS || triangleMin>xmax[axis]+EPS) return false;
  }

  // Test the triangle's edges against the box faces.
  for (int axis=0;axis<3;axis++) {
    for (int edge=0;edge<3;edge++) {
      const double *start=vertices[edge],*end=vertices[(edge+1)%3];
      for (int side=0;side<2;side++) {
        const double plane=side==0 ? xmin[axis] : xmax[axis];
        if (std::min(start[axis],end[axis])>plane+EPS || std::max(start[axis],end[axis])<plane-EPS) continue;
        const double direction[3]={end[0]-start[0],end[1]-start[1],end[2]-start[2]};
        if (std::abs(direction[axis])<EPS) continue;
        const double t=(plane-start[axis])/direction[axis];
        if (t < -EPS || t > 1.0+EPS) continue;

        double point[3];
        for (int d=0;d<3;d++) point[d]=start[d]+t*direction[d];
        if (pointNearBox(point,axis)) return true;
      }
    }
  }

  // Retain the edge-intersection criterion used in the volume quadrature.
  const double *origin=vertices[0];
  const double e1[3]={vertices[1][0]-origin[0],vertices[1][1]-origin[1],vertices[1][2]-origin[2]};
  const double e2[3]={vertices[2][0]-origin[0],vertices[2][1]-origin[1],vertices[2][2]-origin[2]};
  const auto edgeIntersectsTriangle=[&](const double *start,const double *direction) {
    const double h[3]={direction[1]*e2[2]-direction[2]*e2[1],
        direction[2]*e2[0]-direction[0]*e2[2],direction[0]*e2[1]-direction[1]*e2[0]};
    const double determinant=e1[0]*h[0]+e1[1]*h[1]+e1[2]*h[2];
    if (std::abs(determinant)<EPS) return false;
    const double factor=1.0/determinant;
    const double s[3]={start[0]-origin[0],start[1]-origin[1],start[2]-origin[2]};
    const double u=factor*(s[0]*h[0]+s[1]*h[1]+s[2]*h[2]);
    if (u < -EPS || u > 1.0+EPS) return false;

    const double q[3]={s[1]*e1[2]-s[2]*e1[1],s[2]*e1[0]-s[0]*e1[2],s[0]*e1[1]-s[1]*e1[0]};
    const double v=factor*(direction[0]*q[0]+direction[1]*q[1]+direction[2]*q[2]);
    if (v < -EPS || u+v > 1.0+EPS) return false;

    const double t=factor*(e2[0]*q[0]+e2[1]*q[1]+e2[2]*q[2]);
    return t>EPS && t>=0.0 && t<=1.0;
  };

  for (int axis=0;axis<3;axis++) {
    const int a=(axis+1)%3,b=(axis+2)%3;
    for (int i=0;i<2;i++) {
      for (int j=0;j<2;j++) {
        double start[3],direction[3]={0.0,0.0,0.0};
        start[axis]=i==0 ? xmin[axis] : xmax[axis];
        start[a]=j==0 ? xmin[a] : xmax[a];
        start[b]=xmin[b];
        direction[b]=xmax[b]-xmin[b];
        if (edgeIntersectsTriangle(start,direction)) return true;
      }
    }
  }

  return false;
}

//calculate the part of the block that is within the computational domain

/*class cCutBlockNode {
public:
  double x[3];
  int id;

  cCutBlockNode() {
    for (int idim=0;idim<3;idim++) x[idim]=0.0;
    id=-1;
  }
};

class cCutData {
public:
  double x0[3],norm[3];

  cCutData() {
    for (int idim=0;idim<3;idim++) x0[idim]=0.0,norm[idim]=0.0;
  }
};


class cCutEdge {
public:
  cCutBlockNode* cutPoint;
  cCutData* cutData;

  cCutEdge() {
    cutPoint=NULL,cutData=NULL;
  }
};

class cTetrahedron {
public:
  list<cCutBlockNode>::iterator node[4];

  cTetrahedron() {
//    for (int i=0;i<3;i++) node[i]=NULL;
  }

  double Volume() {
    double e1[3],e2[3],e3[3],*x0,*x1,*x2,*x3;

    x0=node[0]->x,x1=node[1]->x,x2=node[2]->x,x3=node[3]->x;

    for (int i=0;i<3;i++) {
      e1[i]=x1[i]-x0[i];
      e2[i]=x2[i]-x0[i];
      e3[i]=x3[i]-x0[i];
    }

    return fabs(e1[0]*(e2[1]*e3[2]-e2[2]*e3[1])-e1[1]*(e2[0]*e3[2]-e2[2]*e3[0])+e1[2]*(e2[0]*e3[1]-e2[1]*e3[0]))/6.0;
  }
};

class cQuadrilateral {
public:
  list<cCutBlockNode>::iterator node[8];
};

class cTriangleCutFace : public cTriangleFace {
public:
  list<cCutBlockNode>::iterator node[3];
};*/


double CutCell::GetRemainedBlockVolume(double* xCellMin,double* xCellMax,
    double EPS,double RelativeError,list<cTriangleFace*>& BlockTriangulationSet,
    int maxIntegrationLevel,int IntegrationLevel) {
  return GetRemainedBlockVolume(xCellMin,xCellMax,EPS,RelativeError,
      BlockTriangulationSet,maxIntegrationLevel,IntegrationLevel,
      BoundaryTriangleFaces,nBoundaryTriangleFaces);
}

double CutCell::GetRemainedBlockVolume(double* xCellMin,double* xCellMax,
    double EPS,double RelativeError,list<cTriangleFace*>& BlockTriangulationSet,
    int maxIntegrationLevel,int IntegrationLevel,
    cTriangleFace *SurfaceTriangulation,int nSurfaceTriangulation) {
  double VolumeL1=0.0;

/*
   class cCutBlock {
  public:
    list<cCutBlockNode>::iterator node[3][3][3];
    cCutEdge* edge[12];
    double dxBlock[3],xBlockMin[3],xBlockMax[3];

    list<cCutBlockNode> NodeBuffer;

    cCutBlock() {
      for (int i=0;i<3;i++) for (int j=0;j<3;j++) for (int k=0;k<3;k++) node[i][j][k]=NodeBuffer.end();
      for (int i=0;i<12;i++) edge[i]=NULL;
    }

    list<cCutBlockNode>::iterator AddNode(double *x,int i,int j,int k) {
       if (node[i][j][k]!=NodeBuffer.end()) exit(__LINE__,__FILE__,"Error: redefinition if the node");

       cCutBlockNode nd;

       memcpy(nd.x,x,3*sizeof(double));
       NodeBuffer.push_front(nd);

       node[i][j][k]=NodeBuffer.begin();
       return node[i][j][k];
    }

    list<cCutBlockNode>::iterator AddNode(double x0,double x1,double x2,int i,int j,int k) {
      double x[3];

      x[0]=x0,x[1]=x1,x[2]=x2;
      return AddNode(x,i,j,k);
    }

    void Reset() {
      for (int i=0;i<3;i++) for (int j=0;j<3;j++) for (int k=0;k<3;k++) node[i][j][k]=NodeBuffer.end();
    }

    void ClearNode(int i,int j, int k) {
      if (node[i][j][k]!=NodeBuffer.end()) {
        NodeBuffer.erase(node[i][j][k]);
        node[i][j][k]=NodeBuffer.end();
      }
    }
  };
 */

  //determine is the block is within/outside of domain
  list<cTriangleFace*>::iterator BlockTriangulationItr;
  bool IntersectionFound=false;

  /* A closed collision candidate may touch a block only on its boundary. A
   * surface touching only the boundary has zero three-dimensional measure;
   * sending such a block through the terminal tetrahedral reconstruction
   * perturbs an otherwise exact, grid-aligned cut on both sides of the shared
   * face.  Test the open block by contracting every face by a length margin
   * larger than the geometry tolerance.  The 4*EPS term keeps a triangle at
   * x=xmax outside the tolerance of the integration intersection test.
   * The roundoff term has the same coordinate units
   * as the mesh and prevents an exactly shared IEEE-754 face from leaking back
   * into the open box when EPS is zero.
   *
   * If a cell is no wider than twice the margin, no numerically meaningful
   * open box remains; in that resolution-limited case retain the conservative
   * inclusive test instead of guessing a side.  This changes only zero-volume
   * boundary contacts.  A surface crossing the cell interior still intersects
   * the contracted box and follows the existing recursive/tetrahedral path. */
  double xOpenMin[3],xOpenMax[3];
  bool OpenBlockIsResolvable=true;

  for (int idim=0;idim<3;idim++) {
    const double coordinateScale=fmax(1.0,
        fmax(fabs(xCellMin[idim]),fabs(xCellMax[idim])));
    const double margin=fmax(4.0*fabs(EPS),
        128.0*numeric_limits<double>::epsilon()*coordinateScale);

    xOpenMin[idim]=xCellMin[idim]+margin;
    xOpenMax[idim]=xCellMax[idim]-margin;
    if (!(xOpenMin[idim]<xOpenMax[idim])) OpenBlockIsResolvable=false;
  }

  for (BlockTriangulationItr=BlockTriangulationSet.begin();BlockTriangulationItr!=BlockTriangulationSet.end();BlockTriangulationItr++) {
    const bool IntersectsVolume=OpenBlockIsResolvable ?
        CellMeasureBoxIntersection(**BlockTriangulationItr,xOpenMin,xOpenMax,EPS) :
        CellMeasureBoxIntersection(**BlockTriangulationItr,xCellMin,xCellMax,EPS);

    if (IntersectsVolume==true) {
      IntersectionFound=true;
      break;
    }
  }

  //if no intersection is found -> determine weather the block is inside or outside of the domain
  if (IntersectionFound==false) {
    /* With no boundary crossing, the connected block is wholly on one side
     * of a closed surface.  Classify its center against the explicit surface
     * supplied by the caller.  The old unconditional full-volume return made
     * every recursively generated block inside a solid body count as plasma
     * volume, and the old commented alternative silently referred to the
     * unrelated process-global triangulation. */
    double xCellCenter[3];
    for (int idim=0;idim<3;idim++)
      xCellCenter[idim]=0.5*(xCellMin[idim]+xCellMax[idim]);

    if (PointInTriangulatedComputationalDomain(xCellCenter,
          SurfaceTriangulation,nSurfaceTriangulation,EPS)) {
      return (xCellMax[0]-xCellMin[0])*(xCellMax[1]-xCellMin[1])*(xCellMax[2]-xCellMin[2]);
    }

    return 0.0;
  }



  //perform integration
  if (IntegrationLevel==maxIntegrationLevel) {
    cCutBlock bl;
    list<cTetrahedron> indomainConnectivityList,outdomainConnectivityList;
    list<cTriangleCutFace> TriangleCutConnectivity;
    list<cTetrahedron>::iterator itr;

    VolumeL1=0.0;

    //populate the nodes of the block
    //nodes

    //check if the node is within the domain
    double xCellCenter[3];
    int IntersectionCounter;
    bool CellCenterInsideDomain;

    for (int ii=0;ii<3;ii++) xCellCenter[ii]=(xCellMax[ii]+xCellMin[ii])/2.0;

    CellCenterInsideDomain=PointInTriangulatedComputationalDomain(
        xCellCenter,SurfaceTriangulation,nSurfaceTriangulation,EPS);


    for (int i=0;i<2;i+=1) for (int j=0;j<2;j+=1) for (int k=0;k<2;k+=1) {
      double x[3];
      list<cTriangleFace*>::iterator BlockTriangulationItr;

      x[0]=xCellMin[0]+i*(xCellMax[0]-xCellMin[0]);
      x[1]=xCellMin[1]+j*(xCellMax[1]-xCellMin[1]);
      x[2]=xCellMin[2]+k*(xCellMax[2]-xCellMin[2]);

      for (IntersectionCounter=0,BlockTriangulationItr=BlockTriangulationSet.begin();BlockTriangulationItr!=BlockTriangulationSet.end();BlockTriangulationItr++) {
        if ((*BlockTriangulationItr)->IntervalIntersection(x,xCellCenter,EPS)==true) {
          IntersectionCounter++;
        }
      }

      if ( ((CellCenterInsideDomain==true)&&(IntersectionCounter%2==0)) || ((CellCenterInsideDomain==false)&&(IntersectionCounter%2!=0)) ) {
        bl.AddNode(x,2*i,2*j,2*k);
      }
    }

    //add cut point on the edges
    //edges
    static const int EdgeMiddleNodeMap[12][3]={{1,0,0},{1,2,0},{1,2,2},{1,0,2},  {0,1,0},{2,1,0},{2,1,2},{0,1,2},  {0,0,1},{2,0,1},{2,2,1},{0,2,1}};
    static const int x0EdgeMap[12][3]={{0,0,0},{0,2,0},{0,2,2},{0,0,2},  {0,0,0},{2,0,0},{2,0,2},{0,0,2},  {0,0,0},{2,0,0},{2,2,0},{0,2,0}};
    static const int x1EdgeMap[12][3]={{2,0,0},{2,2,0},{2,2,2},{2,0,2},  {0,2,0},{2,2,0},{2,2,2},{0,2,2},  {0,0,2},{2,0,2},{2,2,2},{0,2,2}};

    for (int nedge=0;nedge<12;nedge++) {
      double x0[3],x1[3],xIntersection[3];
      list<cTriangleFace*>::iterator BlockTriangulationItr;

      for (int iii=0;iii<3;iii++) {
        x0[iii]=xCellMin[iii]+0.5*x0EdgeMap[nedge][iii]*(xCellMax[iii]-xCellMin[iii]);
        x1[iii]=xCellMin[iii]+0.5*x1EdgeMap[nedge][iii]*(xCellMax[iii]-xCellMin[iii]);
      }


      for (IntersectionCounter=0,BlockTriangulationItr=BlockTriangulationSet.begin();BlockTriangulationItr!=BlockTriangulationSet.end();BlockTriangulationItr++) {
        if ((*BlockTriangulationItr)->IntervalIntersection(x0,x1,xIntersection,EPS)==true) {
          int cnt=0;

          if (bl.node[x0EdgeMap[nedge][0]][x0EdgeMap[nedge][1]][x0EdgeMap[nedge][2]]!=bl.NodeBuffer.end()) cnt++;
          if (bl.node[x1EdgeMap[nedge][0]][x1EdgeMap[nedge][1]][x1EdgeMap[nedge][2]]!=bl.NodeBuffer.end()) cnt++;
          if ((cnt==0)||(cnt==2)) continue;

          bl.AddNode(xIntersection,EdgeMiddleNodeMap[nedge][0],EdgeMiddleNodeMap[nedge][1],EdgeMiddleNodeMap[nedge][2]);

          break;
        }
      }

    }

    //check the consistency of the cut edges
    for (int nedge=0;nedge<12;nedge++) {
        int cnt=0;

        if (bl.node[x0EdgeMap[nedge][0]][x0EdgeMap[nedge][1]][x0EdgeMap[nedge][2]]!=bl.NodeBuffer.end()) cnt++;
        if (bl.node[x1EdgeMap[nedge][0]][x1EdgeMap[nedge][1]][x1EdgeMap[nedge][2]]!=bl.NodeBuffer.end()) cnt++;

        if ((cnt==0)||(cnt==2)) {
          if (bl.node[EdgeMiddleNodeMap[nedge][0]][EdgeMiddleNodeMap[nedge][1]][EdgeMiddleNodeMap[nedge][2]]!=bl.NodeBuffer.end()) {
            //remove the cut-point
            bl.node[EdgeMiddleNodeMap[nedge][0]][EdgeMiddleNodeMap[nedge][1]][EdgeMiddleNodeMap[nedge][2]]=bl.NodeBuffer.end();
          }
        }
        else {
          if (bl.node[EdgeMiddleNodeMap[nedge][0]][EdgeMiddleNodeMap[nedge][1]][EdgeMiddleNodeMap[nedge][2]]==bl.NodeBuffer.end()) {
            double xIntersection[3];

            for (int iii=0;iii<3;iii++) {
              xIntersection[iii]=xCellMin[iii]+0.5*EdgeMiddleNodeMap[nedge][iii]*(xCellMax[iii]-xCellMin[iii]);
            }

            bl.AddNode(xIntersection,EdgeMiddleNodeMap[nedge][0],EdgeMiddleNodeMap[nedge][1],EdgeMiddleNodeMap[nedge][2]);
          }
        }
    }



    memcpy(bl.xBlockMin,xCellMin,3*sizeof(double));
    memcpy(bl.xBlockMax,xCellMax,3*sizeof(double));
    for (int i=0;i<3;i++) bl.dxBlock[i]=xCellMax[i]-xCellMin[i];

    cutBlockTetrahedronConnectivity(&bl,indomainConnectivityList,outdomainConnectivityList,TriangleCutConnectivity);

 //   cutBlockTetrahedronConnectivity<cCutBlockNode,cCutBlock,cCutData,cTetrahedron,cTriangleCutFace>(&bl,indomainConnectivityList,outdomainConnectivityList,TriangleCutConnectivity);
//  int cutBlockTetrahedronConnectivity(cCutBlock* bl,list<cTetrahedron>& indomainConnectivityList,list<cTetrahedron>& outdomainConnectivityList,list<cTriangleCutFace> TriangleCutFaceConnectivity) {

    if (bl.NodeBuffer.begin()!=bl.NodeBuffer.end()) {
      for (itr=indomainConnectivityList.begin();itr!=indomainConnectivityList.end();itr++) {
        VolumeL1+=itr->Volume();
      }
    }
    else {
      VolumeL1=pow(0.25,3)*(xCellMax[0]-xCellMin[0])*(xCellMax[1]-xCellMin[1])*(xCellMax[2]-xCellMin[2]);
    }
  }
  else {
    //the level of the resolution does not reached the maximum allowed value
    //increase the refinment level
    list<cTriangleFace*> BlockTriangulationSubSet;
    list<cTriangleFace*>::iterator BlockTriangulationSetItr;
    int ii,jj,kk;
    double x0[3],x1[3];

      for (ii=0;ii<2;ii++) for (jj=0;jj<2;jj++) for (kk=0;kk<2;kk++) {
        x0[0]=xCellMin[0]+0.5*ii*(xCellMax[0]-xCellMin[0]);
        x0[1]=xCellMin[1]+0.5*jj*(xCellMax[1]-xCellMin[1]);
        x0[2]=xCellMin[2]+0.5*kk*(xCellMax[2]-xCellMin[2]);

        x1[0]=x0[0]+0.5*(xCellMax[0]-xCellMin[0]);
        x1[1]=x0[1]+0.5*(xCellMax[1]-xCellMin[1]);
        x1[2]=x0[2]+0.5*(xCellMax[2]-xCellMin[2]);

        //determine the sub-set of the cut faces that intersects the refined cell
        BlockTriangulationSubSet.clear();

        for (BlockTriangulationItr=BlockTriangulationSet.begin();BlockTriangulationItr!=BlockTriangulationSet.end();BlockTriangulationItr++) {
          if (CellMeasureBoxIntersection(**BlockTriangulationItr,x0,x1,EPS)) {
          BlockTriangulationSubSet.push_back(*BlockTriangulationItr);
          }
        }

        //calcualte the volume
        VolumeL1+=GetRemainedBlockVolume(x0,x1,EPS,RelativeError,
            BlockTriangulationSubSet,maxIntegrationLevel,IntegrationLevel+1,
            SurfaceTriangulation,nSurfaceTriangulation);
      }
  }



  return VolumeL1;
}


double CutCell::GetRemainedBlockVolume(double* xCellMin,double* xCellMax,double EPS,double RelativeError, CutCell::cTriangleFace* SurfaceTriangulation,int nSurfaceTriangulation,CutCell::cTriangleFaceDescriptor* TriangleCutFaceDescriptorList) {
  int maxIntegrationLevel;

  /* Each recursive level halves all three cell lengths.  The unresolved
   * volume of a smooth cut is a layer whose thickness is one subcell width h,
   * so its leading error is O(A*h), where A is interface area, rather than the
   * O(h^3) volume of one isolated subcell.  Requiring h/L0 <= RelativeError
   * therefore gives
   *
   *   L = ceil(log2(RelativeError^(-1)))
   *     = ceil(-log(RelativeError)/log(2)).
   *
   * RelativeError is dimensionless; coordinates and returned volume retain
   * the caller's length and length-cubed units.  The configured hard maximum
   * remains authoritative, so requests tighter than 2^-Lmax are explicitly
   * resolution-limited rather than silently allocating an unbounded octree.
   * Grid-aligned planar cuts are handled exactly by the open-block contact
   * test above and do not depend on this asymptotic estimate. */
  if (!(RelativeError>0.0) || !isfinite(RelativeError)) {
    exit(__LINE__,__FILE__,"Error: cut-cell relative volume error must be finite and positive");
    return 0.0;
  }

  maxIntegrationLevel=(RelativeError>=1.0) ? 0 :
      (int)ceil(-log(RelativeError)/log(2.0));

  if (maxIntegrationLevel<0) maxIntegrationLevel=0;
  if (maxIntegrationLevel>_AMR__CUT_CELL_VOLUME_CALCULATION__MAX_REFINMENT_LEVEL_) maxIntegrationLevel=_AMR__CUT_CELL_VOLUME_CALCULATION__MAX_REFINMENT_LEVEL_;

  //create the list of the intersecting triangular elements
  list<cTriangleFace*> BlockTriangulationSet;
  cTriangleFaceDescriptor *FaceDescriptor;

  for (FaceDescriptor=TriangleCutFaceDescriptorList;FaceDescriptor!=NULL;FaceDescriptor=FaceDescriptor->next) BlockTriangulationSet.push_back(FaceDescriptor->TriangleFace)  ;

  /* The terminal tetrahedral reconstruction takes the cut point of a sub-cell
   * edge from the first face of the list that crosses the edge, so the volume
   * depends on the order of the faces.  The cut-face lists of the blocks come
   * in different orders on the process that generated the mesh and on the
   * processes that read it from the mesh file (readMeshFile() prepends each
   * face), and in a list collected for a box of cells they come in yet
   * another order.  Sorting the faces by their position in the surface
   * (SurfaceTriangulation is one array) makes the volume a function of the
   * cell and the surface only: it does not depend on the process or on the
   * block whose list is used. */
  BlockTriangulationSet.sort();
  BlockTriangulationSet.unique();

  return GetRemainedBlockVolume(xCellMin,xCellMax,EPS,RelativeError,
      BlockTriangulationSet,maxIntegrationLevel,0,
      SurfaceTriangulation,nSurfaceTriangulation);
}

void CutCell::ReconstructConnectivityList(list<CutCell::cConnectivityListTriangleNode>& nodes,list<CutCell::cConnectivityListTriangleEdge>& edges,list<CutCell::cConnectivityListTriangleFace>& faces,list<cConnectivityListTriangleEdgeDescriptor>& RecoveredEdgeDescriptorList) {
  long int nd,nface;
  int idim;
  list<cConnectivityListTriangleNode>::iterator *tempNodeIteratorVector=new list<cConnectivityListTriangleNode>::iterator [nBoundaryTriangleNodes];

  //init the list of the nodes
  for (nd=0;nd<nBoundaryTriangleNodes;nd++) {
    cConnectivityListTriangleNode t;

    t.node=BoundaryTriangleNodes+nd;
    t.ballEdgeList=RecoveredEdgeDescriptorList.end();

    nodes.push_front(t);
    tempNodeIteratorVector[nd]=nodes.begin();
  }

  //init the list of the faces
  for (nface=0;nface<nBoundaryTriangleFaces;nface++) {
    cConnectivityListTriangleFace t;

    for (idim=0;idim<3;idim++) {
      t.edge[idim]=edges.end();
      t.node[idim]=tempNodeIteratorVector[(long int)(BoundaryTriangleFaces[nface].node[idim]-BoundaryTriangleNodes)];
    }

    for (int i=0;i<2;i++) t.neib[i]=faces.end();

    t.Triangle=BoundaryTriangleFaces+nface;
    faces.push_back(t);
  }

  //create the connectivity list
  list <cConnectivityListTriangleFace>::iterator f;

  for (nface=0,f=faces.begin();nface<nBoundaryTriangleFaces;f++,nface++) {
    int pedge,pnode,cnt;

    for (pedge=0;pedge<3;pedge++) {
      bool flag;
      list<cConnectivityListTriangleEdgeDescriptor>::iterator ptr;
      list<cConnectivityListTriangleNode>::iterator n[2];

      //determine the nodes of the prospective edge
      for (cnt=0,pnode=0;pnode<3;pnode++) if (pnode!=pedge) n[cnt++]=f->node[pnode];

      //determine whether such edge already exists
      for (flag=false,ptr=n[0]->ballEdgeList;ptr!=RecoveredEdgeDescriptorList.end();ptr=ptr->next) {
        list<cConnectivityListTriangleNode>::iterator ballEdgeNode[2];
        list<cConnectivityListTriangleEdge>::iterator ballEdge;

        ballEdge=ptr->edge;

        ballEdgeNode[0]=ballEdge->node[0];
        ballEdgeNode[1]=ballEdge->node[1];

        if ( ((n[0]==ballEdgeNode[0])&&(n[1]==ballEdgeNode[1])) || ((n[0]==ballEdgeNode[1])&&(n[1]==ballEdgeNode[0])) ) {
          //the edge has been found
          f->edge[pedge]=ballEdge;
          f->neib[pedge]=ballEdge->face[0];
          ballEdge->face[1]=f;

          //connect the neibours
          for (idim=0;idim<3;idim++) if (ballEdge->face[0]->edge[idim]==ballEdge) {
            ballEdge->face[0]->neib[idim]=f;
            break;
          }

          flag=true;
          break;
        }
      }

      if (flag==false) {
        //the edge has not beed detected -> generate a new edge
        cConnectivityListTriangleEdge e;
        cConnectivityListTriangleEdgeDescriptor d;
        list<cConnectivityListTriangleEdgeDescriptor>::iterator ptr;

        e.node[0]=n[0],e.node[1]=n[1],e.face[1]=faces.end();
        e.face[0]=f;

        edges.push_front(e);

        f->edge[pedge]=edges.begin();

        //save the descriptor
        d.edge=edges.begin();

        RecoveredEdgeDescriptorList.push_front(d);
        ptr=RecoveredEdgeDescriptorList.begin();
        ptr->next=n[0]->ballEdgeList;
        n[0]->ballEdgeList=ptr;

        RecoveredEdgeDescriptorList.push_front(d);
        ptr=RecoveredEdgeDescriptorList.begin();
        ptr->next=n[1]->ballEdgeList;
        n[1]->ballEdgeList=ptr;
      }

    }
  }

  delete [] tempNodeIteratorVector;
}


//refin a cell if the size ratio between the neibours exeeds 'MaxNeibSizeRatio'
void CutCell::SmoothMeshResolution(double MaxNeibSizeRatio) {
  list<cConnectivityListTriangleNode> nodes;
  list<cConnectivityListTriangleEdge> edges;
  list<cConnectivityListTriangleFace> faces;
  list<cConnectivityListTriangleEdgeDescriptor> RecoveredEdgeDescriptorList;

  //reconstruct the connectivity list
  ReconstructConnectivityList(nodes,edges,faces,RecoveredEdgeDescriptorList);

  //determine the faces that need to be deleted
  list<list<cConnectivityListTriangleFace>::iterator> RefineFaceList;



}



void CutCell::SmoothRefine(double SmoothingCoefficient) {
  int idim;

  list<cConnectivityListTriangleNode> OrigonalNodes;
  list<cConnectivityListTriangleEdge> OriginalEdges;
  list<cConnectivityListTriangleFace> OriginalTriangleFaces;
  list<cConnectivityListTriangleEdgeDescriptor> OriginalRecoveredEdgeDescriptorList;

  ReconstructConnectivityList(OrigonalNodes,OriginalEdges,OriginalTriangleFaces,OriginalRecoveredEdgeDescriptorList);

  //refine the triangle edges
  cNASTRANnode *NewEdgeMiddleNode=new cNASTRANnode[OriginalEdges.size()];
  list<cConnectivityListTriangleNode> NewNodes;
  list<cConnectivityListTriangleEdge>::iterator edge;
  long int cnt;

  for (cnt=0,edge=OriginalEdges.begin();edge!=OriginalEdges.end();cnt++,edge++) {
    cConnectivityListTriangleNode n;

    edge->GetMiddleNode(NewEdgeMiddleNode[cnt].x);
    n.node=NewEdgeMiddleNode+cnt;

    NewNodes.push_front(n);
    edge->MiddleNode=NewNodes.begin();
  }

  //refine the triangles
  list<cConnectivityListTriangleFace>::iterator tr;
  list<cConnectivityListTriangleFace> NewTriangleFaces;

  for (tr=OriginalTriangleFaces.begin();tr!=OriginalTriangleFaces.end();tr++) {
    cConnectivityListTriangleFace newTriangle;

    newTriangle.upFace=tr;

    //triangle: nd0,e2,e1
    newTriangle.node[0]=tr->node[0];
    newTriangle.node[1]=tr->edge[2]->MiddleNode;
    newTriangle.node[2]=tr->edge[1]->MiddleNode;
    NewTriangleFaces.push_back(newTriangle);

    //triangle:e2,nd1,e0
    newTriangle.node[0]=tr->edge[2]->MiddleNode;
    newTriangle.node[1]=tr->node[1];
    newTriangle.node[2]=tr->edge[0]->MiddleNode;
    NewTriangleFaces.push_back(newTriangle);

    //triangle: e1,e0,dn2;
    newTriangle.node[0]=tr->edge[1]->MiddleNode;
    newTriangle.node[1]=tr->edge[0]->MiddleNode;
    newTriangle.node[2]=tr->node[2];
    NewTriangleFaces.push_back(newTriangle);


    //triangle:e0,e1,e2
    newTriangle.node[0]=tr->edge[0]->MiddleNode;
    newTriangle.node[1]=tr->edge[1]->MiddleNode;
    newTriangle.node[2]=tr->edge[2]->MiddleNode;
    NewTriangleFaces.push_back(newTriangle);
  }


  //determine the list of triangles that share the same point
  list<cConnectivityListTriangleFaceDescriptor> NewFaceDescriptorList;
  list<cConnectivityListTriangleNode>::iterator node;


  for (int i=0;i<2;i++) {
    list<cConnectivityListTriangleNode>::iterator ndBegin,ndEnd;

    if (i==0) ndBegin=OrigonalNodes.begin(),ndEnd=OrigonalNodes.end();
    else ndBegin=NewNodes.begin(),ndEnd=NewNodes.end();

    for (node=ndBegin;node!=ndEnd;node++) node->ball=NewFaceDescriptorList.end();
  }


  for (int i=0;i<2;i++) {
    list<cConnectivityListTriangleFace>::iterator trBegin,trEnd;

    if (i==0) trBegin=OriginalTriangleFaces.begin(),trEnd=OriginalTriangleFaces.end();
    else trBegin=NewTriangleFaces.begin(),trEnd=NewTriangleFaces.end();

    for (tr=trBegin;tr!=trEnd;tr++) for (idim=0;idim<3;idim++) {
      cConnectivityListTriangleFaceDescriptor d;

      d.face=tr;
      d.next=tr->node[idim]->ball;
      NewFaceDescriptorList.push_front(d);
      tr->node[idim]->ball=NewFaceDescriptorList.begin();
    }
  }


  //determine smoother positions of the surface nodes
  for (int i=0;i<2;i++) {
    list<cConnectivityListTriangleNode>::iterator ndBegin,ndEnd;

    if (i==0) ndBegin=OrigonalNodes.begin(),ndEnd=OrigonalNodes.end();
    else ndBegin=NewNodes.begin(),ndEnd=NewNodes.end();

    for (node=ndBegin;node!=ndEnd;node++) {
      int cnt=0;
      double x[3]={0.0,0.0,0.0};
      list<cConnectivityListTriangleFaceDescriptor>::iterator p;


      for (p=node->ball;p!=NewFaceDescriptorList.end();p=p->next) {
        for (idim=0,cnt++;idim<3;idim++) if (p->face->node[idim]!=node) for (int ii=0;ii<3;ii++) x[ii]+=0.5*p->face->node[idim]->node->x[ii];
      }

      for (idim=0;idim<3;idim++) node->xSurfaceTriangulationSmooth[idim]=(1.0-SmoothingCoefficient)*node->node->x[idim]+SmoothingCoefficient*x[idim]/(double)cnt;
    }
  }


  //init the new array of the surface triangualtion
  cTriangleFace *newBoundaryTriangleFaces=new cTriangleFace[NewTriangleFaces.size()];
  cNASTRANnode  *newBoundaryTriangleNodes=new cNASTRANnode[OrigonalNodes.size()+OriginalEdges.size()];
  long int nnode,nface,i;

  for (nnode=0,i=0;i<2;i++) {
    list<cConnectivityListTriangleNode>::iterator ndBegin,ndEnd;

    if (i==0) ndBegin=OrigonalNodes.begin(),ndEnd=OrigonalNodes.end();
    else ndBegin=NewNodes.begin(),ndEnd=NewNodes.end();

    for (node=ndBegin;node!=ndEnd;node++) {
      newBoundaryTriangleNodes[nnode].id=nnode;
      node->node->id=nnode;
      memcpy(newBoundaryTriangleNodes[nnode].x,node->xSurfaceTriangulationSmooth,3*sizeof(double));

      nnode++;
    }
  }

  for (nface=0,tr=NewTriangleFaces.begin();tr!=NewTriangleFaces.end();tr++,nface++) {
    double c=0.0;

    newBoundaryTriangleFaces[nface].SetFaceNodes(tr->node[0]->xSurfaceTriangulationSmooth,tr->node[1]->xSurfaceTriangulationSmooth,tr->node[2]->xSurfaceTriangulationSmooth);
    newBoundaryTriangleFaces[nface].attribute=tr->upFace->Triangle->attribute;

    for (idim=0;idim<3;idim++) {
      newBoundaryTriangleFaces[nface].node[idim]=newBoundaryTriangleNodes+tr->node[idim]->node->id;

      c+=newBoundaryTriangleFaces[nface].ExternalNormal[idim]*tr->upFace->Triangle->ExternalNormal[idim];
    }

    //the direction of the external notmal must coinside with that of the priginal face
    if (c<0.0) for (idim=0;idim<3;idim++) newBoundaryTriangleFaces[nface].ExternalNormal[idim]*=-1.0;
  }

  //update the arrays
  delete [] BoundaryTriangleFaces;
  delete [] BoundaryTriangleNodes;

  BoundaryTriangleFaces=newBoundaryTriangleFaces;
  nBoundaryTriangleFaces=NewTriangleFaces.size();

  BoundaryTriangleNodes=newBoundaryTriangleNodes;
  nBoundaryTriangleNodes=OrigonalNodes.size()+OriginalEdges.size();


  //calculate the ball averaged normal for the surface nodes
  for (long int nd=0;nd<nBoundaryTriangleNodes;nd++) for (int idim=0;idim<3;idim++) BoundaryTriangleNodes[nd].BallAveragedExternalNormal[idim]=0.0;

  for (long int nfc=0;nfc<nBoundaryTriangleFaces;nfc++) for (int nd=0;nd<3;nd++) for (int idim=0;idim<3;idim++) {
    BoundaryTriangleFaces[nfc].node[nd]->BallAveragedExternalNormal[idim]+=BoundaryTriangleFaces[nfc].ExternalNormal[idim];
  }

  for (int nd=0;nd<nBoundaryTriangleNodes;nd++) {
    double l;
    int idim;

    for (idim=0,l=0.0;idim<3;idim++) l+=pow(BoundaryTriangleNodes[nd].BallAveragedExternalNormal[idim],2);

    if (l>1.0E-50) {
      for (idim=0,l=sqrt(l);idim<3;idim++) BoundaryTriangleNodes[nd].BallAveragedExternalNormal[idim]/=l;
    }
  }

  delete [] NewEdgeMiddleNode;
}

int CutCell::cutBlockTetrahedronConnectivity(CutCell::cCutBlock* bl,list<CutCell::cTetrahedron>& indomainConnectivityList,list<CutCell::cTetrahedron>& outdomainConnectivityList,list<CutCell::cTriangleCutFace> &TriangleCutFaceConnectivity) {
    int nedge,idim,i,j,k;
    int connectivityLength=0;



//-------
/*


#define _N_TEST_NODES_ 4


bool PRINTEDFLAG=false;
int BLOCKPRINTED=0;
static int PRINTEDCELLS=0;

//int nodeIDlist[_N_TEST_NODES_]={2082,23977,23676};

//int nodeIDlist[_N_TEST_NODES_]={359410,359343,353757};
//int nodeIDlist[_N_TEST_NODES_]={1791752,1790002,1791751};

//int nodeIDlist[_N_TEST_NODES_]={44770,44773,44772,246963};

int nodeIDlist[_N_TEST_NODES_]={73780,73780,73780,-1};

int nnds=0;

for (int i=0;i<_N_TEST_NODES_;i++) {
  for (int ii=0;ii<3;ii++) for (int jj=0;jj<3;jj++) for (int kk=0;kk<3;kk++) if (bl->node[ii][jj][kk]!=NULL) if (bl->node[ii][jj][kk]->TEMP_IDENTIFYER_NODE==nodeIDlist[i]) ++nnds;

  for (int nedge=0;nedge<12;nedge++) if (bl->edge[nedge]->cutPoint!=NULL) if (bl->edge[nedge]->cutPoint->TEMP_IDENTIFYER_NODE==nodeIDlist[i]) ++nnds;
}

if (nnds==3) {






//if (bl->TEMP_IDENTIFYER_BLOCK==116267) {

//if ((9.76-0.01<bl->xmin[0])&&(bl->xmin[0]<9.76+0.01)&& (8.12-0.01<bl->xmin[1])&&(bl->xmin[1]<8.12+0.01)&& (2.1-0.01<bl->xmin[2])&&(bl->xmin[2]<2.1+0.01)) {

//if (bl->node[2][2][2]->nodeno==10985) {

//for (int i=0;i<3;i++) for (int j=0;j<3;j++) for (int k=0;k<3;k++) if (bl->node[i][j][k]!=NULL) if (bl->node[i][j][k]->nodeno==3116) {

//for (int ii=0;ii<3;ii++) for (int jj=0;jj<3;jj++) for (int kk=0;kk<3;kk++) if (bl->node[ii][jj][kk]!=NULL) if (bl->node[ii][jj][kk]->TEMP_IDENTIFYER_NODE==13635) {

//for (int ii=0;ii<3;ii++) for (int jj=0;jj<3;jj++) for (int kk=0;kk<3;kk++) if (bl->node[ii][jj][kk]!=NULL) if (bl->node[ii][jj][kk]->TEMP_IDENTIFYER_NODE==10985) {

//if (bl->node[2][2][2]->TEMP_IDENTIFYER_NODE==10356) {

cout <<"line=" << __LINE__ << endl;
}
*/



///--------

    /* MAPS
    static const int faceEdges[6][4]={{4,11,7,8},{5,10,6,9},{0,9,3,8},{1,10,2,11},{0,5,1,4},{3,6,2,7}};
    static const int nodeEdges[8][3]={{0,4,8},{0,5,9},{5,10,1},{4,11,1},{8,3,7},{3,9,6},{2,10,6},{7,11,2}};
    */

    static const int edgeCutNodeCoordinates[12][3]={{1,0,0},{1,2,0},{1,2,2},{1,0,2},   {0,1,0},{2,1,0},{2,1,2},{0,1,2},  {0,0,1},{2,0,1},{2,2,1},{0,2,1}};

    int globalNodeMask[3][3][3];

    globalNodeMask[0][0][0]=0;
    globalNodeMask[2][0][0]=1;
    globalNodeMask[2][2][0]=2;
    globalNodeMask[0][2][0]=3;

    globalNodeMask[0][0][2]=4;
    globalNodeMask[2][0][2]=5;
    globalNodeMask[2][2][2]=6;
    globalNodeMask[0][2][2]=7;



    //the nodes od the block
    #define nConnectionsMax 20
    #define blNodeListLengthMax  20

    class cBlockNode {
    public:
      int nConnections;
      cBlockNode *Connection[nConnectionsMax];
      list<cCutBlockNode>::iterator meshNode;
      int ExtendedNodeMapID;

      bool ghostNode;

      cBlockNode() {nConnections=0,ghostNode=false;}

      void assign(list<cCutBlockNode>::iterator nd) {
        meshNode=nd;
        nConnections=0;
      }

      bool checkConnection(cBlockNode* nd) {
        for (int i=0;i<nConnections;i++) if (Connection[i]==nd) return true;

        return false;
      }

      void Connect(cBlockNode* nd) {
        bool errorflag=false;

        if (checkConnection(nd)==false) {
          if (nConnections==nConnectionsMax) errorflag=true;
          else Connection[nConnections++]=nd;
        }

        if (nd->checkConnection(this)==false) {
          if (nd->nConnections==nConnectionsMax) errorflag=true;
          else nd->Connection[nd->nConnections++]=this;
        }

        if (errorflag==true) {
          cout << "ERROR: too many connections (file=" << __FILE__ << ", line=" << __LINE__ << endl;
          ::exit(0);
        }
      }

      void removeConnection(cBlockNode* nd) {
        bool foundFirst=false,foundSecond=false;
        int i;

        for (i=0;i<nConnections;i++) if (Connection[i]==nd) {
          for (++i;i<nConnections;i++) Connection[i-1]=Connection[i];
          nConnections--;
          foundFirst=true;
        }

        for (i=0;i<nd->nConnections;i++) if (nd->Connection[i]==this) {
          for (++i;i<nd->nConnections;i++) nd->Connection[i-1]=nd->Connection[i];
          nd->nConnections--;
          foundSecond=true;
        }

        if ((foundFirst==false)||(foundSecond==false)) {
          cout << "Error: no connections found (file=" << __FILE__ << ", line=" << __LINE__ << endl;
          ::exit(0);
        }
      }
    };


    int blNodeListLength=0;
    cBlockNode blNodeList[blNodeListLengthMax];
    cBlockNode *nodeMesh[3][3][3];

    for (i=0;i<3;i++) for (j=0;j<3;j++) for (k=0;k<3;k++) nodeMesh[i][j][k]=NULL;

    //get the cut information for the block
/*    cCutData *cutData=NULL;

    //first set the cut information with the block data
    //cutData=bl->cutData;

    //if the block doe's not have a cut information, search the edjes of the block
    if (cutData==NULL) for (nedge=0;nedge<12;nedge++) if (bl->edge[nedge]->cutData!=NULL) {
      cutData=bl->edge[nedge]->cutData;
      break;
    }*/


    bool CutBlockFlag=false;

    for (i=0;i<3;i++) for (j=0;j<3;j++) for (k=0;k<3;k++) if ((i==1)||(j==1)||(k==1)) if (bl->node[i][j][k]!=bl->NodeBuffer.end()) CutBlockFlag=true;

    //if a cut is not found, return connectivity list based on four nodes of the block
    if (CutBlockFlag==false) {   ////(cutData==NULL) {

/*
      exit(__LINE__,"Error: this is not a cutted block");

      #if _USE_CELLS_ == _USE_CELLS_ON_
      bl->cell->Volume=bl->dxBlock[0]*bl->dxBlock[1]*bl->dxBlock[2];
      #endif
*/

/*
    for (i=0;i<3;i+=3) for (j=0;j<3;j++) for (k=0;k<3;k++) if (bl->node[i][j][k]!=NULL) {
       if (bl->node[i][j][k]->nodeno==-1) {
                bl->node[i][j][k]->nodeno=nodenoCounter++;
          elementPosition=nodes.GetEntryCountingNumber(bl->node[i][j][k]);
                fwrite(&elementPosition,sizeof(long int),1,nodesListFile);

                elementPosition=blocks.GetEntryCountingNumber(bl);
                fwrite(&elementPosition,sizeof(long int),1,nodesListFile);
       }

           }

          blocknoCounter++;

          //check if all nodes are already counted
          for (int ii=0;ii<3;ii+=2) for (int jj=0;jj<3;jj+=2) for (int kk=0;kk<3;kk+=2) if (bl->node[ii][jj][kk]->nodeno<0) exit(__LINE__,"Un-numbered node is found");

          elementPosition=nodes.GetEntryCountingNumber(bl->node[0][0][0]);
          fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

          elementPosition=nodes.GetEntryCountingNumber(bl->node[2][0][0]);
          fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

          elementPosition=nodes.GetEntryCountingNumber(bl->node[2][2][0]);
          fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

          elementPosition=nodes.GetEntryCountingNumber(bl->node[0][2][0]);
          fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

          elementPosition=nodes.GetEntryCountingNumber(bl->node[0][0][2]);
          fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

          elementPosition=nodes.GetEntryCountingNumber(bl->node[2][0][2]);
          fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

          elementPosition=nodes.GetEntryCountingNumber(bl->node[2][2][2]);
          fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

          elementPosition=nodes.GetEntryCountingNumber(bl->node[0][2][2]);
          fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

      return 1;*/

      //the block is not cut -> return the triangulation of an un-cut cube
      static const int nonCutBlockThetrahedronConnectivity[6][4]={{0,1,2,5},{0,2,4,5},{6,2,4,5},     {4,6,7,3},{2,6,4,3},{2,0,4,3}};
      static const int InternalNodeMap[8][3]={{0,0,0},{2,0,0},{2,2,0},{0,2,0},    {0,0,2},{2,0,2},{2,2,2},{0,2,2}};



      for (int nTetrahedron=0;nTetrahedron<6;nTetrahedron++) {
        cTetrahedron tt;

        for (int iNode=0;iNode<4;iNode++) {
          int i=InternalNodeMap[nonCutBlockThetrahedronConnectivity[nTetrahedron][iNode]][0];
          int j=InternalNodeMap[nonCutBlockThetrahedronConnectivity[nTetrahedron][iNode]][1];
          int k=InternalNodeMap[nonCutBlockThetrahedronConnectivity[nTetrahedron][iNode]][2];

          tt.node[iNode]=bl->node[i][j][k];
        }

        indomainConnectivityList.push_back(tt);
      }

      return 6;
    }

    //init the mesh
    //corner nodes of the block
//    int nnode,iedge;

    #define _IN_DOMAIN_      0
    #define _OUT_DOMAIN_     1
    #define _DEFAULT_DOMAIN_ 2

/*    int node_in_domain;

    bool cutBlockFlag=true;


    //a block is considered to be cut if at lease two face are cuted
    bool block_cut_flag=false;
    int nFaceIntersection=0;

    for (int nface=0;nface<6;nface++) {
      int nEdgeIntersection=0;

      for (int pedge=0;pedge<4;pedge++) if (bl->edge[faceEdges[nface][pedge]]->cutPoint!=NULL) nEdgeIntersection++;
      if (nEdgeIntersection>=2) nFaceIntersection++;
    }

    if (nFaceIntersection<2) { //the block cannot be considered to be cut: the regular connectivity list is printing
       std::cout << "ERROR: cutBlockConnectivity - found an uncut block" << std::endl;

      #if _USE_CELLS_ == _USE_CELLS_ON_
      bl->cell->Volume=bl->dxBlock[0]*bl->dxBlock[1]*bl->dxBlock[2];
      #endif


      for (i=0;i<3;i+=2) for (j=0;j<3;j+=2) for (k=0;k<3;k+=2) if (bl->node[i][j][k]!=NULL) {
        if (bl->node[i][j][k]->nodeno==-1) {
           bl->node[i][j][k]->nodeno=nodenoCounter++;
           elementPosition=nodes.GetEntryCountingNumber(bl->node[i][j][k]);
           fwrite(&elementPosition,sizeof(long int),1,nodesListFile);

           elementPosition=blocks.GetEntryCountingNumber(bl);
           fwrite(&elementPosition,sizeof(long int),1,nodesListFile);
        }
      }

      blocknoCounter++;

      elementPosition=nodes.GetEntryCountingNumber(bl->node[0][0][0]);
      fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

      elementPosition=nodes.GetEntryCountingNumber(bl->node[2][0][0]);
      fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

      elementPosition=nodes.GetEntryCountingNumber(bl->node[2][2][0]);
      fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

      elementPosition=nodes.GetEntryCountingNumber(bl->node[0][2][0]);
      fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

      elementPosition=nodes.GetEntryCountingNumber(bl->node[0][0][2]);
      fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

      elementPosition=nodes.GetEntryCountingNumber(bl->node[2][0][2]);
      fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

      elementPosition=nodes.GetEntryCountingNumber(bl->node[2][2][2]);
      fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

      elementPosition=nodes.GetEntryCountingNumber(bl->node[0][2][2]);
      fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

      return 1;

cutBlockFlag=false;

    }*/




//NEW PROCEDURE FOR POPULATING THE BLOCK'S NODE MESH
//  1. the cut node on a edge determines weather the nearby corner nodes exists
//  2. a) for a cut node on a edge : it is removed is two nearby corner nodes are not exists (the whole edge is removed)
//  2. b) for a cut node on a edge : it is removed is two nearby corner nodes are  exists  (the edge sgould not be cut)

    for (i=0;i<3;i++) for (j=0;j<3;j++) for (k=0;k<3;k++) globalNodeMask[i][j][k]=0;



    //test consistency of the edge cut
    for (nedge=0;nedge<12;nedge++) {
       i=edgeCutNodeCoordinates[nedge][0];
       j=edgeCutNodeCoordinates[nedge][1];
       k=edgeCutNodeCoordinates[nedge][2];

       //check existance of the cornet nodes
       int pnode;
       int ii,jj,kk;

       //if the cut node does not exists ->
       int cnt=0;

       for (pnode=-1;pnode<2;pnode+=2) {
         if (i==1) ii=i+pnode,jj=j,kk=k;
         if (j==1) ii=i,jj=j+pnode,kk=k;
         if (k==1) ii=i,jj=j,kk=k+pnode;

         if (bl->node[ii][jj][kk]!=bl->NodeBuffer.end()) cnt++;
       }

       if (bl->node[i][j][k]!=bl->NodeBuffer.end()) {
         if ((cnt==0)||(cnt==2)) exit(__LINE__,__FILE__,"Error: a cut-point is found on a non-cut edge");

         globalNodeMask[i][j][k]=1;

         if (blNodeListLength==blNodeListLengthMax) exit(__LINE__,__FILE__,"Error: blNodeListLength reached its maximum value");
         blNodeList[blNodeListLength].assign(bl->node[i][j][k]);
         nodeMesh[i][j][k]=blNodeList+blNodeListLength;
         nodeMesh[i][j][k]->ghostNode=false;
         blNodeListLength++;
       }
       else {
         if (cnt==1) exit(__LINE__,__FILE__,"Error: a cut-point is not found on a cut-edge");

         globalNodeMask[i][j][k]=-1;
       }
    }

/*

    for (nedge=0;nedge<12;nedge++) {
      i=edgeCutNodeCoordinates[nedge][0];
      j=edgeCutNodeCoordinates[nedge][1];
      k=edgeCutNodeCoordinates[nedge][2];

      //check existance of the cornet nodes
      int pnode;
      int ii,jj,kk;

      //if the cut node does not exists ->
      for (pnode=-1;pnode<2;pnode+=2) {
        if (i==1) ii=i+pnode,jj=j,kk=k;
        if (j==1) ii=i,jj=j+pnode,kk=k;
        if (k==1) ii=i,jj=j,kk=k+pnode;

//      if ((globalNodeMask[ii][jj][kk]==0)||(globalNodeMask[ii][jj][kk]==1)) {  //the node has not been removed from the block node mesh by this procedure
          if (bl->edge[nedge]->cutPoint!=NULL) {  // if the cut node doe not existes -> noth corner nodes should be on the mesh (if the edge itself on the mesh)
            //check if the corner nodes sould be on the mesh

            x[0]=bl->xmin[0]+bl->dxBlock[0]*ii/2.0;
            x[1]=bl->xmin[1]+bl->dxBlock[1]*jj/2.0;
            x[2]=bl->xmin[2]+bl->dxBlock[2]*kk/2.0;

            cutData=bl->edge[nedge]->cutData;

            for (c=0.0,idim=0;idim<3;idim++) c+=(x[idim]-cutData->x0[idim])*cutData->norm[idim];

              if (c==0.0) continue;

//            if (cutBlockFlag==true) {



              if (globalNodeMask[ii][jj][kk]==0) globalNodeMask[ii][jj][kk]=(c>1.0E-6) ? -1 : 1;
              else {
                int code=(c>1.0E-6) ? -1 : 1;

                if (code!=globalNodeMask[ii][jj][kk]) {
                  code=1;

                  for (long int nSurfaceElement=0;nSurfaceElement<nSurfaceNASTRANelements;nSurfaceElement++) {
                    code=(surfaceNASTRANmesh[nSurfaceElement].checkPointInsideDomain(x,EPS)==true) ? 1 : -1;
                    if (code==-1) break;
                  }

                  globalNodeMask[ii][jj][kk]=code;
                }

              }


//            } else globalNodeMask[ii][jj][kk]=1;
          }
//        }
      }
    }





//#################  EXPLIVCITLY CHECK THE CORNER AND CUT NODES ################
{
   //check the corner nodes of the block





if (bl->TEMP_IDENTIFYER_BLOCK==22469) {
cout << __LINE__ << endl;
}

    for (i=0;i<3;i+=2) for (j=0;j<3;j+=2) for (k=0;k<3;k+=2) { ///if (globalNodeMask[i][j][k]>=0) {

      globalNodeMask[i][j][k] = (checkPointInsideDomain(bl->node[i][j][k]->x)==true) ? 1 : -1;
    }






    //check the cut nodes

   int cnt,ii,jj,kk,pnode;

   for (nedge=0;nedge<12;nedge++) {
      cnt=0;

      i=edgeCutNodeCoordinates[nedge][0];
      j=edgeCutNodeCoordinates[nedge][1];
      k=edgeCutNodeCoordinates[nedge][2];

      //check existance of the cornet nodes
      //if the cut node does not exists ->
      for (pnode=-1;pnode<2;pnode+=2) {
        if (i==1) ii=i+pnode,jj=j,kk=k;
        if (j==1) ii=i,jj=j+pnode,kk=k;
        if (k==1) ii=i,jj=j,kk=k+pnode;

        if (globalNodeMask[ii][jj][kk]==1) cnt++;
      }

      if (cnt==1) {

        //the cut should be here

        //check if the cut is steed up
        if (bl->edge[nedge]->cutData!=NULL) {
          double *n=bl->edge[nedge]->cutData->norm;

          if (n[0]*n[0]+n[1]*n[1]+n[2]*n[2]>0.00001) continue;
        }


        //set the buffers
        if (bl->edge[nedge]->cutPoint==NULL) {
          bl->edge[nedge]->cutPoint=nodes.newElement();
        }

        if (bl->edge[nedge]->cutData==NULL) {
          bl->edge[nedge]->cutData=cutGeometryData.newElement();
        }


        //init the cut data
        double l;

        for (l=0.0,idim=0;idim<3;idim++) {
          bl->edge[nedge]->cutPoint->x[idim]=0.5*(bl->edge[nedge]->node[0]->x[idim]+bl->edge[nedge]->node[1]->x[idim]);
          bl->edge[nedge]->cutPoint->nodeat=bl->node[ii][jj][kk]->nodeat;

          bl->edge[nedge]->cutData->x0[idim]=bl->edge[nedge]->cutPoint->x[idim];
          bl->edge[nedge]->cutData->norm[idim]=bl->edge[nedge]->node[1]->x[idim]-bl->edge[nedge]->node[0]->x[idim];
          l+=pow(bl->edge[nedge]->cutData->norm[idim],2);
        }

        l=sqrt(l);

        if (globalNodeMask[ii][jj][kk]==1) {
          if (bl->node[ii][jj][kk]==bl->edge[nedge]->node[1]) l*=-1.0;
        }
        else {
          if (bl->node[ii][jj][kk]==bl->edge[nedge]->node[0]) l*=-1.0;
        }

        for (idim=0;idim<3;idim++) bl->edge[nedge]->cutData->norm[idim]/=l;
      }
      else {

        //the cut shpild not be here

        //check if the cut is setted up
        if (bl->edge[nedge]->cutData!=NULL) {
          double *n=bl->edge[nedge]->cutData->norm;

//################  DEBUG #################

if (bl->edge[nedge]->cutPoint->TEMP_IDENTIFYER_NODE==71215) {
cout << __LINE__ << endl;
}

//################ END DEBUG ##############



          if (n[0]*n[0]+n[1]*n[1]+n[2]*n[2]>0.00001) n[0]=0.0,n[1]=0.0,n[2]=0.0;
        }

      }
    }

}
//################ END: EXPLIVCITLY CHECK THE CORNER AND CUT NODES ################



    //set up the cut nodes on edges: a cut node can exists when only one corner node of the edge exists
    for (nedge=0;nedge<12;nedge++) {
      i=edgeCutNodeCoordinates[nedge][0];
      j=edgeCutNodeCoordinates[nedge][1];
      k=edgeCutNodeCoordinates[nedge][2];

      globalNodeMask[i][j][k]=-1;


      //the cut node exists if
      //1. bl->edge[nedge]->cutData!=NULL
      //2. the length of bl->edge[nedge]->cutData->norm > 0.0
      //3. only one of nodes that defines the edge if the block exists

      if (bl->edge[nedge]->cutData==NULL) continue;

      double *cutNorm=bl->edge[nedge]->cutData->norm;
      if (cutNorm[0]*cutNorm[0]+cutNorm[1]*cutNorm[1]+cutNorm[2]*cutNorm[2]<0.01) continue;



      //check existance of the cornet nodes
      int pnode;
      int ii,jj,kk;

      int nCornerNodes=0;

      //if the cut node does not exists ->
      for (pnode=-1;pnode<2;pnode+=2) {
        if (i==1) ii=i+pnode,jj=j,kk=k;
        if (j==1) ii=i,jj=j+pnode,kk=k;
        if (k==1) ii=i,jj=j,kk=k+pnode;

        if (globalNodeMask[ii][jj][kk]>=0) nCornerNodes++;
      }







      //add the cut node to the node mesh
      if (bl->edge[nedge]->cutPoint!=NULL) if ( (cutBlockFlag==false) || (nCornerNodes==1)) {   ///////((nCornerNodes==1)&&(bl->edge[nedge]->cutPoint!=NULL)) {
        if (blNodeListLength==blNodeListLengthMax) {
          exit(__LINE__,"Error: the nodeList is too short");
        }

        globalNodeMask[i][j][k]=1;

        blNodeList[blNodeListLength].assign(bl->edge[nedge]->cutPoint);
        nodeMesh[i][j][k]=blNodeList+blNodeListLength;
        nodeMesh[i][j][k]->ghostNode=false;
        blNodeListLength++;

        if (bl->edge[nedge]->cutPoint->nodeno==-1) {
          bl->edge[nedge]->cutPoint->nodeno=nodenoCounter++;
          elementPosition=nodes.GetEntryCountingNumber(bl->edge[nedge]->cutPoint);
          fwrite(&elementPosition,sizeof(long int),1,nodesListFile);

          elementPosition=blocks.GetEntryCountingNumber(bl);
          fwrite(&elementPosition,sizeof(long int),1,nodesListFile);
        }
      }
    }*/

    //add the corner nodes to the nodes mesh
    list<cCutBlockNode> GhostNodeList;


    for (i=0;i<3;i+=2) for (j=0;j<3;j+=2) for (k=0;k<3;k+=2) {
      globalNodeMask[i][j][k]=(bl->node[i][j][k]!=bl->NodeBuffer.end()) ? 1 : -1;

      if (globalNodeMask[i][j][k]==-1) {
        cCutBlockNode GhostNode;

         GhostNode.x[0]=bl->xBlockMin[0]+0.5*i*bl->dxBlock[0];
         GhostNode.x[1]=bl->xBlockMin[1]+0.5*j*bl->dxBlock[1];
         GhostNode.x[2]=bl->xBlockMin[2]+0.5*k*bl->dxBlock[2];

         GhostNodeList.push_front(GhostNode);
      }

      if (blNodeListLength==blNodeListLengthMax) exit(__LINE__,__FILE__,"Error: blNodeListLength reached its maximum value");

      blNodeList[blNodeListLength].assign(((globalNodeMask[i][j][k]!=-1) ? bl->node[i][j][k] : GhostNodeList.begin()));

      nodeMesh[i][j][k]=blNodeList+blNodeListLength;
      nodeMesh[i][j][k]->ghostNode=(globalNodeMask[i][j][k]>=0) ? false : true;
      blNodeListLength++;
    }




/*

    for (i=0;i<3;i+=2) for (j=0;j<3;j+=2) for (k=0;k<3;k+=2) { ///if (globalNodeMask[i][j][k]>=0) {
      if (blNodeListLength==blNodeListLengthMax) {
        exit(__LINE__,__FILE__,"Error: the nodeList is too short");
      }




if (globalNodeMask[i][j][k]==0) {
  globalNodeMask[i][j][k]=1;

  for (long int nSurfaceElement=0;nSurfaceElement<nSurfaceNASTRANelements;nSurfaceElement++) {
    if (surfaceNASTRANmesh[nSurfaceElement].checkPointInsideDomain(bl->node[i][j][k]->x,EPS)==false) {
      globalNodeMask[i][j][k]=-1;
      break;
    }
  }
}



//////globalNodeMask[i][j][k]=(surfaceNASTRANmesh.checkPointInsideDomain(bl->node[i][j][k]->x)==true) ? 1 : -1;







      blNodeList[blNodeListLength].assign(bl->node[i][j][k]);
      nodeMesh[i][j][k]=blNodeList+blNodeListLength;


nodeMesh[i][j][k]->ghostNode=(globalNodeMask[i][j][k]>=0) ? false : true;

      blNodeListLength++;



      if ( (nodeMesh[i][j][k]->ghostNode==false) || (cutBlockFlag==false) ) if (bl->node[i][j][k]->nodeno==-1) {
        bl->node[i][j][k]->nodeno=nodenoCounter++;
        elementPosition=nodes.GetEntryCountingNumber(bl->node[i][j][k]);
        fwrite(&elementPosition,sizeof(long int),1,nodesListFile);

        elementPosition=blocks.GetEntryCountingNumber(bl);
        fwrite(&elementPosition,sizeof(long int),1,nodesListFile);
      }

    }

*/






// END OF NEW PROCEDURE FOR POPULATING THE BLOCK'S NODE MESH

    //connect nodes:nodes in corners of a block can be connected only along coordinate directions; nodes that cut edges sould be connected to another cutting node on the same face
    cBlockNode *connectNode,*nd;
    int n,ndir;
//    bool foundflag;


    //connect the corner nodes
    for (i=0;i<3;i+=2) for (j=0;j<3;j+=2) for (k=0;k<3;k+=2) if (nodeMesh[i][j][k]!=NULL) {
      nd=nodeMesh[i][j][k];

      for (ndir=0;ndir<3;ndir++) {
        connectNode=NULL;

        switch (ndir) {
        case 0:
          //check connection in the i-direction
          connectNode=(nodeMesh[1][j][k]==NULL) ? nodeMesh[(i==0) ? 2 : 0][j][k] : nodeMesh[1][j][k];
          break;
        case 1:
          //check connection in the j-direction
          connectNode=(nodeMesh[i][1][k]==NULL) ? nodeMesh[i][(j==0) ? 2 : 0][k] : nodeMesh[i][1][k];
          break;
        case 2:
          //check connection in the k-direction
          connectNode=(nodeMesh[i][j][1]==NULL) ? nodeMesh[i][j][(k==0) ? 2 : 0] : nodeMesh[i][j][1];
        }

        if (connectNode!=NULL) nd->Connect(connectNode);
      }
    }




    //connect cutting nodes: only those cutting nodes are connected that belongs to the same face
    cBlockNode *nd0,*nd1,*nd2,*nd3;
//    int nCuts,nface,pedge;







    //check connection of nodes that cuts the edges
    for (i=0;i<3;i++) for (j=0;j<3;j++) for (k=0;k<3;k++) if ((i==1)||(j==1)||(k==1)) if (nodeMesh[i][j][k]!=NULL) if (nodeMesh[i][j][k]->nConnections==0) {
      exit(__LINE__,"Error: a cutting node has no connections");
    }


/*
    //copy the cut nodes on the block's node map
  for (i=0;i<3;i++) for (j=0;j<3;j++) for (k=0;k<3;k++) if ((i==1)||(j==1)||(k==1)) if (nodeMesh[i][j][k]!=NULL) bl->node[i][j][k]=nodeMesh[i][j][k]->meshNode;
*/




    //combine the nodes into thetrahedrones
    int nConnections;
    int nnodesNumber=blNodeListLength;

    double *xt0ptr,xt1[3],*xt1ptr,xt2[3],*xt2ptr,xt3[3],*xt3ptr,tVolume;
    cBlockNode *tn0;

    //reset the volume of the cell associated with the block
/*
    #if _USE_CELLS_ == _USE_CELLS_ON_
    bl->cell->Volume=0.0;
    #endif
*/

    while (nnodesNumber>3) {
      //choose the first point that has 3 connections or a point that has a maximum number of connections


//choose the gost nodes

    for (n=0,nd0=NULL,nConnections=-1;n<blNodeListLength;n++) if ((blNodeList[n].ghostNode==true)&&(blNodeList[n].nConnections==3)) {
          int itn1,itn2,itn3,tn0Connections;
          bool zeroVolume=false;

          //check the volume of possible tetraedrons
          tn0=blNodeList+n;
          tn0Connections=tn0->nConnections;

          for (itn1=0;(itn1<tn0Connections)&&(zeroVolume==false);itn1++)  for (itn2=itn1+1;(itn2<tn0Connections)&&(zeroVolume==false);itn2++) for (itn3=itn2+1;(itn3<tn0Connections)&&(zeroVolume==false);itn3++) {
            xt0ptr=tn0->meshNode->x;
            xt1ptr=tn0->Connection[itn1]->meshNode->x;
            xt2ptr=tn0->Connection[itn2]->meshNode->x;
            xt3ptr=tn0->Connection[itn3]->meshNode->x;

            for (idim=0;idim<3;idim++) {
              xt1[idim]=xt1ptr[idim]-xt0ptr[idim];
              xt2[idim]=xt2ptr[idim]-xt0ptr[idim];
              xt3[idim]=xt3ptr[idim]-xt0ptr[idim];
            }


            tVolume=fabs(xt1[0]*(xt2[1]*xt3[2]-xt2[2]*xt3[1])-xt1[1]*(xt2[0]*xt3[2]-xt2[2]*xt3[0])+xt1[2]*(xt2[0]*xt3[1]-xt2[1]*xt3[0]))/6.0;
            if (tVolume>1.0E-25*bl->dxBlock[0]*bl->dxBlock[1]*bl->dxBlock[2]) {
              nd0=blNodeList+n,nConnections=blNodeList[n].nConnections;
            }
            else zeroVolume=true;

        }

      }


      if (nd0==NULL) for (n=0,nd0=NULL,nConnections=-1;n<blNodeListLength;n++) if (blNodeList[n].nConnections==3) {
        //check the volume of the prospective a tetrahedron
        tn0=blNodeList+n;

        xt0ptr=tn0->meshNode->x;
        xt1ptr=tn0->Connection[0]->meshNode->x;
        xt2ptr=tn0->Connection[1]->meshNode->x;
        xt3ptr=tn0->Connection[2]->meshNode->x;

        if ((tn0->Connection[0]->ghostNode==true)||(tn0->Connection[1]->ghostNode==true)||(tn0->Connection[2]->ghostNode==true)) continue;


        for (idim=0;idim<3;idim++) {
          xt1[idim]=xt1ptr[idim]-xt0ptr[idim];
          xt2[idim]=xt2ptr[idim]-xt0ptr[idim];
          xt3[idim]=xt3ptr[idim]-xt0ptr[idim];
        }

        tVolume=fabs(xt1[0]*(xt2[1]*xt3[2]-xt2[2]*xt3[1])-xt1[1]*(xt2[0]*xt3[2]-xt2[2]*xt3[0])+xt1[2]*(xt2[0]*xt3[1]-xt2[1]*xt3[0]))/6.0;
        if (tVolume>1.0E-15*bl->dxBlock[0]*bl->dxBlock[1]*bl->dxBlock[2]) {
          nd0=blNodeList+n;
          break;
        }
      }



    if (nd0==NULL) for (n=0,nd0=NULL,nConnections=-1;n<blNodeListLength;n++) if (blNodeList[n].ghostNode==true) {
          int itn1,itn2,itn3,tn0Connections;
          bool zeroVolume=false;

          //check the volume of possible tetraedrons
          tn0=blNodeList+n;
          tn0Connections=tn0->nConnections;

          for (itn1=0;(itn1<tn0Connections)&&(zeroVolume==false);itn1++)  for (itn2=itn1+1;(itn2<tn0Connections)&&(zeroVolume==false);itn2++) for (itn3=itn2+1;(itn3<tn0Connections)&&(zeroVolume==false);itn3++) {
            xt0ptr=tn0->meshNode->x;
            xt1ptr=tn0->Connection[itn1]->meshNode->x;
            xt2ptr=tn0->Connection[itn2]->meshNode->x;
            xt3ptr=tn0->Connection[itn3]->meshNode->x;

            for (idim=0;idim<3;idim++) {
              xt1[idim]=xt1ptr[idim]-xt0ptr[idim];
              xt2[idim]=xt2ptr[idim]-xt0ptr[idim];
              xt3[idim]=xt3ptr[idim]-xt0ptr[idim];
            }


            tVolume=fabs(xt1[0]*(xt2[1]*xt3[2]-xt2[2]*xt3[1])-xt1[1]*(xt2[0]*xt3[2]-xt2[2]*xt3[0])+xt1[2]*(xt2[0]*xt3[1]-xt2[1]*xt3[0]))/6.0;
            if (tVolume>1.0E-25*bl->dxBlock[0]*bl->dxBlock[1]*bl->dxBlock[2]) {
              nd0=blNodeList+n,nConnections=blNodeList[n].nConnections;
            }
            else zeroVolume=true;

        }

      }




      if (nd0==NULL) for (n=0,nd0=NULL,nConnections=-1;n<blNodeListLength;n++) if (blNodeList[n].nConnections==3) {
        //check the volume of the prospective a tetrahedron
        tn0=blNodeList+n;

        xt0ptr=tn0->meshNode->x;
        xt1ptr=tn0->Connection[0]->meshNode->x;
        xt2ptr=tn0->Connection[1]->meshNode->x;
        xt3ptr=tn0->Connection[2]->meshNode->x;

        for (idim=0;idim<3;idim++) {
          xt1[idim]=xt1ptr[idim]-xt0ptr[idim];
          xt2[idim]=xt2ptr[idim]-xt0ptr[idim];
          xt3[idim]=xt3ptr[idim]-xt0ptr[idim];
        }

        tVolume=fabs(xt1[0]*(xt2[1]*xt3[2]-xt2[2]*xt3[1])-xt1[1]*(xt2[0]*xt3[2]-xt2[2]*xt3[0])+xt1[2]*(xt2[0]*xt3[1]-xt2[1]*xt3[0]))/6.0;
        if (tVolume>1.0E-15*bl->dxBlock[0]*bl->dxBlock[1]*bl->dxBlock[2]) {
          nd0=blNodeList+n;
          break;
        }
      }


       if (nd0==NULL) for (n=0,nd0=NULL,nConnections=-1;n<blNodeListLength;n++) {
          int itn1,itn2,itn3,tn0Connections;
          bool zeroVolume=false;

          //check the volume of possible tetraedrons
          tn0=blNodeList+n;
          tn0Connections=tn0->nConnections;

          for (itn1=0;(itn1<tn0Connections)&&(zeroVolume==false);itn1++)  for (itn2=itn1+1;(itn2<tn0Connections)&&(zeroVolume==false);itn2++) for (itn3=itn2+1;(itn3<tn0Connections)&&(zeroVolume==false);itn3++) {
            xt0ptr=tn0->meshNode->x;
            xt1ptr=tn0->Connection[itn1]->meshNode->x;
            xt2ptr=tn0->Connection[itn2]->meshNode->x;
            xt3ptr=tn0->Connection[itn3]->meshNode->x;

            for (idim=0;idim<3;idim++) {
              xt1[idim]=xt1ptr[idim]-xt0ptr[idim];
              xt2[idim]=xt2ptr[idim]-xt0ptr[idim];
              xt3[idim]=xt3ptr[idim]-xt0ptr[idim];
            }

            tVolume=fabs(xt1[0]*(xt2[1]*xt3[2]-xt2[2]*xt3[1])-xt1[1]*(xt2[0]*xt3[2]-xt2[2]*xt3[0])+xt1[2]*(xt2[0]*xt3[1]-xt2[1]*xt3[0]))/6.0;
            if (tVolume>1.0E-15*bl->dxBlock[0]*bl->dxBlock[1]*bl->dxBlock[2]) {
              nd0=blNodeList+n,nConnections=blNodeList[n].nConnections;
            }
            else zeroVolume=true;
          }
        }


      if (nd0==NULL) {
        return connectivityLength;
      }

      if (nd0->nConnections==3) {
        //if the node nd0 has only 3 connections, combine them into a thetrahedral
        nd1=nd0->Connection[0];
        nd2=nd0->Connection[1];
        nd3=nd0->Connection[2];

        //combine the nodes into a thetrahedron
        cTetrahedron tt;

        tt.node[0]=nd0->meshNode;
        tt.node[1]=nd1->meshNode;
        tt.node[2]=nd2->meshNode;
        tt.node[3]=nd3->meshNode;

        if ((nd0->ghostNode==false)&&(nd1->ghostNode==false)&&(nd2->ghostNode==false)&&(nd3->ghostNode==false)) {
          indomainConnectivityList.push_back(tt);
        }
        else {
          outdomainConnectivityList.push_back(tt);
        }

        //connect the nodes
        nd1->Connect(nd2);
        nd1->Connect(nd3);
        nd2->Connect(nd3);

/*
        #if _USE_CELLS_ == _USE_CELLS_ON_
        bl->cell->Volume+=tVolume;
        #endif
*/

        //print the connectivity list
      if (true) {   //////((FileOutputFlag==true)&&(printConnectivityList==true)) {

/*
/////
 //NBLOCKS++;
 BLOCKPRINTED++;


if (PRINTEDFLAG==false) PRINTEDFLAG=true,PRINTEDCELLS++;
///





if (  (cutBlockFlag==false) ||  ((nd0->ghostNode==false)&&(nd1->ghostNode==false)&&(nd2->ghostNode==false)&&(nd3->ghostNode==false))) {

  blocknoCounter++;

        if (nd1->meshNode->nodeno<0) exit(__LINE__,"Un-numbered node is found");
        elementPosition=nodes.GetEntryCountingNumber(nd1->meshNode);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

        if (nd2->meshNode->nodeno<0) exit(__LINE__,"Un-numbered node is found");
        elementPosition=nodes.GetEntryCountingNumber(nd2->meshNode);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

        if (nd3->meshNode->nodeno<0) exit(__LINE__,"Un-numbered node is found");
        elementPosition=nodes.GetEntryCountingNumber(nd3->meshNode);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

        if (nd0->meshNode->nodeno<0) exit(__LINE__,"Un-numbered node is found");
        elementPosition=nodes.GetEntryCountingNumber(nd0->meshNode);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);






////////

if ((1+nd0->meshNode->nodeno==0)||(1+nd1->meshNode->nodeno==0)||(1+nd2->meshNode->nodeno==0)||(1+nd3->meshNode->nodeno==0)) {
cout << __LINE__ << endl;
}
//////


}
*/



          //the surface mesh should contain faces that:
          //1. are a part of a thetrahedrons that contain a ghost node (<-> the face is adjesent to the boundary)
          //2. the face itself should not contain any ghost nodes
          //3. all nodes that compose the cut face should have an attribute that is different from _DEFAULT_NODEAT_


          //prepare data for the surface mesh
//          cAMRnode<cNode> *thetraNodes[4];

        list<cCutBlockNode>::iterator thetraNodes[4];
        int i,j,k;


          bool flag;
          cBlockNode *ndlist[4];



          //the thetrahedral face is a surface face only if each node of the face has the nodeat different from _DEFAULT_NODEAT_
          //the first thetrahedron
          thetraNodes[0]=nd1->meshNode;
          thetraNodes[1]=nd2->meshNode;
          thetraNodes[2]=nd3->meshNode;
          thetraNodes[3]=nd0->meshNode;

          ndlist[0]=nd1;
          ndlist[1]=nd2;
          ndlist[2]=nd3;
          ndlist[3]=nd0;




if (true) { ///(cutBlockFlag==true) {
//the block is cut


          for (i=0;i<4;i++)  {
            for (flag=false,j=0;j<4;j++) if (i!=j) if (ndlist[j]->ghostNode==true) {
              flag=true;
              break;
            }

            if (flag==true) continue;


            //if the node ndlist[i] is 'ghostNode' than the face 'ndlist[j]' belongs to the surface
            if (ndlist[i]->ghostNode==true) flag=true;



             //if 'flag==true' -> the surface face is found

             if (flag==true) {

/*                 cTriangularSurfaceFace newface;
                 cAMRnode<cNode> *upNode;*/

                 cTriangleCutFace newface;
                 list<cCutBlockNode>::iterator upNode;


                 for (k=0,j=0;j<4;j++) {
                   if (i!=j) {
                     newface.node[k++]=thetraNodes[j];

/*                     if (thetraNodes[j]->nodeat!=_DEFAULT_NODEAT_) newface.faceat=thetraNodes[j]->nodeat;*/

                   }
                   else upNode=thetraNodes[j];
                 }

                 //get the external normal and the surface area of the cut face
                 double e0[3],e1[3],l,*x0,*x1,*x2,norm[3],c;

                 x0=newface.node[0]->x;
                 x1=newface.node[1]->x;
                 x2=newface.node[2]->x;

                 for (idim=0;idim<3;idim++) e0[idim]=x1[idim]-x0[idim],e1[idim]=x2[idim]-x0[idim];



                 norm[0]=e0[1]*e1[2]-e1[1]*e0[2];
                 norm[1]=e1[0]*e0[2]-e0[0]*e1[2];
                 norm[2]=e0[0]*e1[1]-e1[0]*e0[1];

                 l=sqrt(norm[0]*norm[0]+norm[1]*norm[1]+norm[2]*norm[2]);
                 newface.SurfaceArea=0.5*l;

                 for (idim=0,c=0.0;idim<3;idim++) c+=norm[idim]*(upNode->x[idim]-x0[idim]);

                 if (c>0.0) l*=-1.0;

                 for (idim=0,c=0.0;idim<3;idim++) newface.ExternalNormal[idim]=norm[idim]/l;



                 //add the cut surface to the surface mesh
/*                 newface.nextSurfaceCutFace=bl->firstSurfaceCutFace;
                 newface.block=bl;
                 bl->firstSurfaceCutFace=SurfaceMeshData.nfaces;

                 SurfaceMeshData.faces.push_back(newface);
                 SurfaceMeshData.nfaces++;*/

                 TriangleCutFaceConnectivity.push_back(newface);
              }
          }

}
else {
  //the block is not cut

exit(__LINE__,"ERROR: the block is not cut - non finished section");


  //the surface face: 1. must contan a node that is an cutting node of an edge
  //2. must contain a node that is belongs to the computational domain

/*  int nface,pedge,nedge,nCorner,i[3],searchDirection,cnt,nd;
  cCutBlockNode *firstNode,*secondNode,*thirdNode,*forthNode;

  static const int edgeCutNodeCoordinates[12][3]={{1,0,0},{1,2,0},{1,2,2},{1,0,2},   {0,1,0},{2,1,0},{2,1,2},{0,1,2},  {0,0,1},{2,0,1},{2,2,1},{0,2,1}};
  static const int faceEdges[6][4]={{4,11,7,8},{5,10,6,9},{0,9,3,8},{1,10,2,11},{0,5,1,4},{3,6,2,7}};*/




}



        }

        //inicrement the connectivity counter
if (  ((nd0->ghostNode==false)&&(nd1->ghostNode==false)&&(nd2->ghostNode==false)&&(nd3->ghostNode==false)) )      ++connectivityLength;

        //disconnect the point nd0
        nd1->removeConnection(nd0);
        nd2->removeConnection(nd0);
        nd3->removeConnection(nd0);

        //udpate the number of left nodes
        if (nd0->nConnections==0) nnodesNumber--;
        if (nd1->nConnections==0) nnodesNumber--;
        if (nd2->nConnections==0) nnodesNumber--;
        if (nd3->nConnections==0) nnodesNumber--;
      }
      else if (nd0->nConnections>3) {
        //create a plane and sort the nodes in the plane
        //the point of the origin of the plane, normal to the plane aand coordinate vectors wrelated to the plane
        double x0[3]={0.0,0.0,0.0},norm[3],e0[3],e1[3];
        double *x,length;
        cBlockNode **nd0Connection=nd0->Connection;

        for (n=0;n<nConnections;n++) for (x=nd0Connection[n]->meshNode->x,idim=0;idim<3;idim++) x0[idim]+=x[idim];

        for (idim=0,length=0.0;idim<3;idim++) {
          x0[idim]/=nConnections;

          e0[idim]=nd0Connection[1]->meshNode->x[idim]-nd0Connection[0]->meshNode->x[idim];
          e1[idim]=nd0Connection[2]->meshNode->x[idim]-nd0Connection[0]->meshNode->x[idim];
        }


        norm[0]=e1[1]*e0[2]-e1[2]*e0[1];
        norm[1]=e1[2]*e0[0]-e1[0]*e0[2];
        norm[2]=e1[0]*e0[1]-e1[1]*e0[0];

        length=sqrt(norm[0]*norm[0]+norm[1]*norm[1]+norm[2]*norm[2]);




        for (idim=0;idim<3;idim++) norm[idim]/=length;

        //construct a coordinate system in the plane: get the first coordinate vector
        if (fabs(norm[0])>1.0E-1) {
          double t=sqrt(norm[0]*norm[0]+norm[1]*norm[1]);

          e0[0]=norm[1]/t,e0[1]=-norm[0]/t,e0[2]=0.0;
        }
        else {
          double t=sqrt(norm[2]*norm[2]+norm[1]*norm[1]);

          e0[0]=0.0,e0[1]=-norm[2]/t,e0[2]=norm[1]/t;
        }

        //get the second coordinate vector
        e1[0]=norm[1]*e0[2]-norm[2]*e0[1];
        e1[1]=norm[2]*e0[0]-norm[0]*e0[2];
        e1[2]=norm[0]*e0[1]-norm[1]*e0[0];

        //get the angles of projections of the nodes in the plane (e0,e1,norm)
        double xplane[2];
        double *phi_nd0Connection=new double[nConnections];

        for (n=0;n<nConnections;n++) {
          x=nd0Connection[n]->meshNode->x;

          for (idim=0,xplane[0]=0.0,xplane[1]=0.0;idim<3;idim++) xplane[0]+=(x[idim]-x0[idim])*e0[idim],xplane[1]+=(x[idim]-x0[idim])*e1[idim];

          phi_nd0Connection[n]=acos(xplane[0]/sqrt(xplane[0]*xplane[0]+xplane[1]*xplane[1]));
          if (xplane[1]<0.0) phi_nd0Connection[n]=2.0*Pi-phi_nd0Connection[n];
        }

        //sort the nodes with an increase of the angle
        int nmin,n1;
        double minphi;

        for (n=0;n<nConnections;n++) {
          for (n1=n+1,nmin=n,minphi=phi_nd0Connection[n];n1<nConnections;n1++) if (minphi>phi_nd0Connection[n1]) nmin=n1,minphi=phi_nd0Connection[n1];

          if (nmin!=n) {
            //swap the nodes in the list
            cBlockNode *t;

            t=nd0Connection[n];
            nd0Connection[n]=nd0Connection[nmin];
            nd0Connection[nmin]=t;

            phi_nd0Connection[nmin]=phi_nd0Connection[n];
          }
        }

        delete [] phi_nd0Connection;

        //construct the set of thetrahedrons
        int nthetra;

        for (nd1=nd0Connection[0],nthetra=0;nthetra<nConnections-2;nthetra++) {
          nd2=nd0Connection[nthetra+1];
          nd3=nd0Connection[nthetra+2];

          nd1->Connect(nd2);
          nd1->Connect(nd3);
          nd2->Connect(nd3);

          //combine the nodes into a thetrahedron
          cTetrahedron tt;

          tt.node[0]=nd0->meshNode;
          tt.node[1]=nd1->meshNode;
          tt.node[2]=nd2->meshNode;
          tt.node[3]=nd3->meshNode;

          if ((nd0->ghostNode==false)&&(nd1->ghostNode==false)&&(nd2->ghostNode==false)&&(nd3->ghostNode==false)) {
            indomainConnectivityList.push_back(tt);
          }
          else {
            outdomainConnectivityList.push_back(tt);
          }


          //increment the volume of the cell assiciated with the block
//          #if _USE_CELLS_ == _USE_CELLS_ON_
          xt0ptr=nd0->meshNode->x;
          xt1ptr=nd1->meshNode->x;
          xt2ptr=nd2->meshNode->x;
          xt3ptr=nd3->meshNode->x;

          for (idim=0;idim<3;idim++) {
            xt1[idim]=xt1ptr[idim]-xt0ptr[idim];
            xt2[idim]=xt2ptr[idim]-xt0ptr[idim];
            xt3[idim]=xt3ptr[idim]-xt0ptr[idim];
          }

          tVolume=fabs(xt1[0]*(xt2[1]*xt3[2]-xt2[2]*xt3[1])-xt1[1]*(xt2[0]*xt3[2]-xt2[2]*xt3[0])+xt1[2]*(xt2[0]*xt3[1]-xt2[1]*xt3[0]))/6.0;
//          bl->cell->Volume+=tVolume;
//          #endif



          //print the connectivity list
      if (true) {  /////((FileOutputFlag==true)&&(printConnectivityList==true)) {



/*
if (  (cutBlockFlag==false) ||  ((nd0->ghostNode==false)&&(nd1->ghostNode==false)&&(nd2->ghostNode==false)&&(nd3->ghostNode==false)) ) {


  blocknoCounter++;

        if (nd1->meshNode->nodeno<0) exit(__LINE__,"Un-numbered node is found");
        elementPosition=nodes.GetEntryCountingNumber(nd1->meshNode);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

        if (nd2->meshNode->nodeno<0) exit(__LINE__,"Un-numbered node is found");
        elementPosition=nodes.GetEntryCountingNumber(nd2->meshNode);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

        if (nd3->meshNode->nodeno<0) exit(__LINE__,"Un-numbered node is found");
        elementPosition=nodes.GetEntryCountingNumber(nd3->meshNode);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);

        if (nd0->meshNode->nodeno<0) exit(__LINE__,"Un-numbered node is found");
        elementPosition=nodes.GetEntryCountingNumber(nd0->meshNode);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);
        fwrite(&elementPosition,sizeof(long int),1,connectivityListFile);






////////

if ((1+nd0->meshNode->nodeno==0)||(1+nd1->meshNode->nodeno==0)||(1+nd2->meshNode->nodeno==0)||(1+nd3->meshNode->nodeno==0)) {
cout << __LINE__ << endl;
}
//////



}
*/

            //prepare data for the surface mesh generation
        list<cCutBlockNode>::iterator thetraNodes[4];
            int i,j,k;

          bool flag;
          cBlockNode *ndlist[4];

            //the thetrahedral face is a surface face only if each node of the face has the nodeat different from _DEFAULT_NODEAT_
            //the first thetrahedron
            thetraNodes[0]=nd1->meshNode;
            thetraNodes[1]=nd2->meshNode;
            thetraNodes[2]=nd3->meshNode;
            thetraNodes[3]=nd0->meshNode;

          ndlist[0]=nd1;
          ndlist[1]=nd2;
          ndlist[2]=nd3;
          ndlist[3]=nd0;


if (true) { //(cutBlockFlag==true) {
//the block is cut


          for (i=0;i<4;i++)  {
            for (flag=false,j=0;j<4;j++) if (i!=j) if (ndlist[j]->ghostNode==true) {
              flag=true;
              break;
            }

            if (flag==true) continue;


            //if the node ndlist[i] is 'ghostNode' than the face 'ndlist[j]' belongs to the surface
            if (ndlist[i]->ghostNode==true) flag=true;


             if (flag==true) {

               cTriangleCutFace newface;
               list<cCutBlockNode>::iterator upNode;


                 for (k=0,j=0;j<4;j++) {
                   if (i!=j) {
                     newface.node[k++]=thetraNodes[j];
//                     if (thetraNodes[j]->nodeat!=_DEFAULT_NODEAT_) newface.faceat=thetraNodes[j]->nodeat;
                   }
                   else upNode=thetraNodes[j];
                 }


                 //get the external normal and the surface area of the cut face
                 double e0[3],e1[3],l,*x0,*x1,*x2,norm[3],c;

                 x0=newface.node[0]->x;
                 x1=newface.node[1]->x;
                 x2=newface.node[2]->x;

                 for (idim=0;idim<3;idim++) e0[idim]=x1[idim]-x0[idim],e1[idim]=x2[idim]-x0[idim];

                 norm[0]=e0[1]*e1[2]-e1[1]*e0[2];
                 norm[1]=e1[0]*e0[2]-e0[0]*e1[2];
                 norm[2]=e0[0]*e1[1]-e1[0]*e0[1];


                 l=sqrt(norm[0]*norm[0]+norm[1]*norm[1]+norm[2]*norm[2]);
                 newface.SurfaceArea=0.5*l;

                 for (idim=0,c=0.0;idim<3;idim++) c+=norm[idim]*(upNode->x[idim]-x0[idim]);

                 if (c>0.0) l*=-1.0;

                 for (idim=0,c=0.0;idim<3;idim++) newface.ExternalNormal[idim]=norm[idim]/l;


                  //add the cut surface to the surface mesh
/*                  newface.nextSurfaceCutFace=bl->firstSurfaceCutFace;
                  newface.block=bl;
                  bl->firstSurfaceCutFace=SurfaceMeshData.nfaces;

                  SurfaceMeshData.faces.push_back(newface);
                  SurfaceMeshData.nfaces++;*/

                 TriangleCutFaceConnectivity.push_back(newface);
              }


            }

}
else {
  //the block is not cut


exit(__LINE__,"ERROR: the block is not cut - non finished section");

  //the surface face: 1. must contan a node that is an cutting node of an edge
  //2. must contain a node that is belongs to the computational domain

/*  int nface,pedge,nedge,nCorner,i[3],searchDirection,cnt,nd;
  cCutBlockNode *firstNode,*secondNode,*thirdNode,*forthNode;

  static const int edgeCutNodeCoordinates[12][3]={{1,0,0},{1,2,0},{1,2,2},{1,0,2},   {0,1,0},{2,1,0},{2,1,2},{0,1,2},  {0,0,1},{2,0,1},{2,2,1},{0,2,1}};
  static const int faceEdges[6][4]={{4,11,7,8},{5,10,6,9},{0,9,3,8},{1,10,2,11},{0,5,1,4},{3,6,2,7}};*/



}





          }

          //inicrement the connectivity counter
if (  ((nd0->ghostNode==false)&&(nd1->ghostNode==false)&&(nd2->ghostNode==false)&&(nd3->ghostNode==false)) )        ++connectivityLength;



        }

        //disconnect the point nd0
        for (n=0;n<nConnections;n++) {
          nd1=nd0->Connection[0];
          nd0->removeConnection(nd1);
          if (nd1->nConnections==0) nnodesNumber--;
        }

        if (nd0->nConnections==0) nnodesNumber--;
      }
      else {
       //if the node nd0 has less than tree connections -> error
       exit(__LINE__,"Error: the maximum number of connections is less that three");
     }

    }






//////
/*
if (PRINTEDCELLS==252) {
cout << "printed bloks: "<< NBLOCKS << endl;

//fclose(fout);
//exit(0);
}
*/
/////

    return connectivityLength;
  }

//=============================================================================================================
//Exact decomposition of a cut cell into tetrahedra (see the description in meshAMRcutcell.h)
namespace {
  struct cCCPoint {double x[3];};

  struct cCCFace {
    std::vector<cCCPoint> v;   //a convex polygon
    int plane;                 //-1: a face of the cell, otherwise the index of the cutting plane
    int side;                  //the piece is on the side 'side' (+1/-1) of the plane
  };

  struct cCCPiece {std::vector<cCCFace> f;};

  //a face of one of the bodies that cross the cell: the vertices, the external normal and the index of the body
  struct cCCTriangle {double v[3][3],n[3]; int body;};

  struct cCCPlane {
    double n[3],d;
    std::vector<int> faces;    //the triangles in this plane (indices in the triangle list of the cell)
    bool surface;              //one of them is a face of the triangulated surface (body 0)
  };

  inline double CCDot(const double *a,const double *b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}

  double CCSignedVolume(const double *a,const double *b,const double *c,const double *d) {
    double e1[3],e2[3],e3[3];
    for (int i=0;i<3;i++) e1[i]=b[i]-a[i],e2[i]=c[i]-a[i],e3[i]=d[i]-a[i];
    return (e1[0]*(e2[1]*e3[2]-e2[2]*e3[1])-e1[1]*(e2[0]*e3[2]-e2[2]*e3[0])+e1[2]*(e2[0]*e3[1]-e2[1]*e3[0]))/6.0;
  }

  void CCCentroid(const cCCPiece& p,double *c) {
    int n=0;
    c[0]=c[1]=c[2]=0.0;
    for (size_t i=0;i<p.f.size();i++) for (size_t j=0;j<p.f[i].v.size();j++,n++) for (int d=0;d<3;d++) c[d]+=p.f[i].v[j].x[d];
    if (n>0) for (int d=0;d<3;d++) c[d]/=n;
  }

  //volume of a convex piece: sum of the tetrahedra (centroid, face fan)
  double CCVolume(const cCCPiece& p) {
    double c[3],v=0.0;
    CCCentroid(p,c);
    for (size_t i=0;i<p.f.size();i++) {
      const std::vector<cCCPoint>& f=p.f[i].v;
      for (size_t j=1;j+1<f.size();j++) v+=fabs(CCSignedVolume(c,f[0].x,f[j].x,f[j+1].x));
    }
    return v;
  }

  //split the convex piece 'p' by the plane (n,d): the parts with n.x-d>0 and <0 (empty if there is none)
  void CCSplit(const cCCPiece& p,const cCCPlane& pl,int iplane,double tol,cCCPiece& pos,cCCPiece& neg,bool& hasPos,bool& hasNeg) {
    double smin=1.0E300,smax=-1.0E300;
    pos.f.clear(),neg.f.clear();

    for (size_t i=0;i<p.f.size();i++) for (size_t j=0;j<p.f[i].v.size();j++) {
      double s=CCDot(pl.n,p.f[i].v[j].x)-pl.d;
      smin=std::min(smin,s),smax=std::max(smax,s);
    }

    if (smax<=tol) {neg=p,hasNeg=true,hasPos=false; return;}
    if (smin>=-tol) {pos=p,hasPos=true,hasNeg=false; return;}

    std::vector<cCCPoint> cap;

    for (size_t i=0;i<p.f.size();i++) {
      const std::vector<cCCPoint>& v=p.f[i].v;
      cCCFace fp,fn;
      size_t nv=v.size();
      std::vector<double> s(nv);

      fp.plane=fn.plane=p.f[i].plane,fp.side=fn.side=p.f[i].side;
      for (size_t j=0;j<nv;j++) {
        s[j]=CCDot(pl.n,v[j].x)-pl.d;
        if (fabs(s[j])<=tol) s[j]=0.0;
      }

      for (size_t j=0;j<nv;j++) {
        size_t k=(j+1)%nv;

        if (s[j]>=0.0) fp.v.push_back(v[j]);
        if (s[j]<=0.0) fn.v.push_back(v[j]);
        if (s[j]==0.0) cap.push_back(v[j]);

        if (((s[j]>0.0)&&(s[k]<0.0))||((s[j]<0.0)&&(s[k]>0.0))) {
          cCCPoint q;
          double t=s[j]/(s[j]-s[k]);
          for (int d=0;d<3;d++) q.x[d]=v[j].x[d]+t*(v[k].x[d]-v[j].x[d]);
          fp.v.push_back(q),fn.v.push_back(q),cap.push_back(q);
        }
      }

      if (fp.v.size()>=3) pos.f.push_back(fp);
      if (fn.v.size()>=3) neg.f.push_back(fn);
    }

    //the cap: unique points ordered around their centroid in the plane
    std::vector<cCCPoint> u;
    for (size_t i=0;i<cap.size();i++) {
      bool found=false;
      for (size_t j=0;(j<u.size())&&(found==false);j++) {
        double d2=0.0;
        for (int d=0;d<3;d++) d2+=pow(cap[i].x[d]-u[j].x[d],2);
        if (d2<=tol*tol) found=true;
      }
      if (found==false) u.push_back(cap[i]);
    }

    if (u.size()>=3) {
      double c[3]={0.0,0.0,0.0},e0[3],e1[3],l;
      for (size_t i=0;i<u.size();i++) for (int d=0;d<3;d++) c[d]+=u[i].x[d]/u.size();

      //a basis of the plane
      if (fabs(pl.n[0])<0.9) e0[0]=0.0,e0[1]=pl.n[2],e0[2]=-pl.n[1];
      else e0[0]=-pl.n[2],e0[1]=0.0,e0[2]=pl.n[0];
      l=sqrt(CCDot(e0,e0));
      for (int d=0;d<3;d++) e0[d]/=l;
      e1[0]=pl.n[1]*e0[2]-pl.n[2]*e0[1],e1[1]=pl.n[2]*e0[0]-pl.n[0]*e0[2],e1[2]=pl.n[0]*e0[1]-pl.n[1]*e0[0];

      std::vector<std::pair<double,int> > a(u.size());
      for (size_t i=0;i<u.size();i++) {
        double r[3]={u[i].x[0]-c[0],u[i].x[1]-c[1],u[i].x[2]-c[2]};
        a[i]=std::make_pair(atan2(CCDot(r,e1),CCDot(r,e0)),(int)i);
      }
      std::sort(a.begin(),a.end());

      cCCFace fp,fn;
      fp.plane=fn.plane=iplane,fp.side=1,fn.side=-1;
      for (size_t i=0;i<a.size();i++) fp.v.push_back(u[a[i].second]),fn.v.push_back(u[a[i].second]);
      pos.f.push_back(fp),neg.f.push_back(fn);
    }

    hasPos=(pos.f.size()>=4),hasNeg=(neg.f.size()>=4);
  }

  //do the convex polygon 'cap' (in the plane pl) and one of the faces of the surface in that plane overlap (by more than
  //the tolerance: a face that only touches the boundary of the cap does not cross the piece)
  bool CCCapOverlapsFace(const std::vector<cCCPoint>& cap,const cCCPlane& pl,const std::vector<cCCTriangle>& tri,double tol) {
    double e0[3],e1[3],l;

    if (fabs(pl.n[0])<0.9) e0[0]=0.0,e0[1]=pl.n[2],e0[2]=-pl.n[1];
    else e0[0]=-pl.n[2],e0[1]=0.0,e0[2]=pl.n[0];
    l=sqrt(CCDot(e0,e0));
    for (int d=0;d<3;d++) e0[d]/=l;
    e1[0]=pl.n[1]*e0[2]-pl.n[2]*e0[1],e1[1]=pl.n[2]*e0[0]-pl.n[0]*e0[2],e1[2]=pl.n[0]*e0[1]-pl.n[1]*e0[0];

    std::vector<double> a;
    for (size_t i=0;i<cap.size();i++) a.push_back(CCDot(cap[i].x,e0)),a.push_back(CCDot(cap[i].x,e1));

    for (size_t n=0;n<pl.faces.size();n++) {
      const cCCTriangle& f=tri[pl.faces[n]];
      double b[6];
      for (int k=0;k<3;k++) b[2*k]=CCDot(f.v[k],e0),b[2*k+1]=CCDot(f.v[k],e1);

      //separating axis: the normals of the edges of both polygons
      bool separated=false;
      for (int poly=0;(poly<2)&&!separated;poly++) {
        const double *p=(poly==0) ? a.data() : b;
        int np=(poly==0) ? (int)cap.size() : 3;

        for (int i=0;(i<np)&&!separated;i++) {
          int j=(i+1)%np;
          double ax=-(p[2*j+1]-p[2*i+1]),ay=p[2*j]-p[2*i],al=sqrt(ax*ax+ay*ay);
          if (!(al>0.0)) continue;
          ax/=al,ay/=al;

          double amin=1.0E300,amax=-1.0E300,bmin=1.0E300,bmax=-1.0E300;
          for (size_t k=0;k<cap.size();k++) {double t=a[2*k]*ax+a[2*k+1]*ay; amin=std::min(amin,t),amax=std::max(amax,t);}
          for (int k=0;k<3;k++) {double t=b[2*k]*ax+b[2*k+1]*ay; bmin=std::min(bmin,t),bmax=std::max(bmax,t);}
          if ((amax<=bmin+tol)||(bmax<=amin+tol)) separated=true;
        }
      }

      if (!separated) return true;
    }

    return false;
  }

  //is the point x of the plane pl inside one of the faces of the body 'body' that lie in the plane
  bool CCOnSurfaceFace(const double *x,const cCCPlane& pl,const std::vector<cCCTriangle>& tri,int body,double tol) {
    for (size_t n=0;n<pl.faces.size();n++) {
      const cCCTriangle& f=tri[pl.faces[n]];
      if (f.body!=body) continue;

      const double *a=f.v[0],*b=f.v[1],*c=f.v[2];
      double e[3][3],nn[3],area2;
      const double *v[3]={a,b,c};
      bool inside=true;

      for (int d=0;d<3;d++) e[0][d]=b[d]-a[d],e[1][d]=c[d]-a[d];
      nn[0]=e[0][1]*e[1][2]-e[0][2]*e[1][1],nn[1]=e[0][2]*e[1][0]-e[0][0]*e[1][2],nn[2]=e[0][0]*e[1][1]-e[0][1]*e[1][0];
      area2=sqrt(CCDot(nn,nn));
      if (area2<=0.0) continue;

      //x is inside the triangle when it is on the inner side of the three edges (to the tolerance)
      for (int k=0;(k<3)&&inside;k++) {
        const double *p0=v[k],*p1=v[(k+1)%3];
        double ed[3],r[3],cr[3],len;
        for (int d=0;d<3;d++) ed[d]=p1[d]-p0[d],r[d]=x[d]-p0[d];
        cr[0]=ed[1]*r[2]-ed[2]*r[1],cr[1]=ed[2]*r[0]-ed[0]*r[2],cr[2]=ed[0]*r[1]-ed[1]*r[0];
        len=sqrt(CCDot(ed,ed));
        if (CCDot(cr,nn)/area2<-tol*len) inside=false;
      }

      if (inside) return true;
    }

    return false;
  }

  //does the triangle v intersect the box [bmin,bmax] enlarged by tol (separating axes: the box axes, the normal of the
  //triangle and the cross products of the edges)
  bool CCTriangleBoxOverlap(const double v[3][3],const double *bmin,const double *bmax,double tol) {
    double c[3],e[3],t[3][3],f[3][3],n[3];

    for (int d=0;d<3;d++) c[d]=0.5*(bmin[d]+bmax[d]),e[d]=0.5*(bmax[d]-bmin[d])+tol;
    for (int k=0;k<3;k++) for (int d=0;d<3;d++) t[k][d]=v[k][d]-c[d];

    for (int d=0;d<3;d++) {
      double mn=std::min(t[0][d],std::min(t[1][d],t[2][d])),mx=std::max(t[0][d],std::max(t[1][d],t[2][d]));
      if ((mn>e[d])||(mx<-e[d])) return false;
    }

    for (int k=0;k<3;k++) for (int d=0;d<3;d++) f[k][d]=t[(k+1)%3][d]-t[k][d];
    n[0]=f[0][1]*f[1][2]-f[0][2]*f[1][1],n[1]=f[0][2]*f[1][0]-f[0][0]*f[1][2],n[2]=f[0][0]*f[1][1]-f[0][1]*f[1][0];
    if (fabs(CCDot(n,t[0]))>e[0]*fabs(n[0])+e[1]*fabs(n[1])+e[2]*fabs(n[2])) return false;

    for (int k=0;k<3;k++) for (int d=0;d<3;d++) {
      double a[3]={0.0,0.0,0.0},u[3]={0.0,0.0,0.0},p[3],r;
      u[d]=1.0;
      a[0]=u[1]*f[k][2]-u[2]*f[k][1],a[1]=u[2]*f[k][0]-u[0]*f[k][2],a[2]=u[0]*f[k][1]-u[1]*f[k][0];
      for (int m=0;m<3;m++) p[m]=CCDot(a,t[m]);
      r=e[0]*fabs(a[0])+e[1]*fabs(a[1])+e[2]*fabs(a[2]);
      if ((std::min(p[0],std::min(p[1],p[2]))>r)||(std::max(p[0],std::max(p[1],p[2]))<-r)) return false;
    }

    return true;
  }
}

//=============================================================================================================
//An analytic sphere as a closed triangulated surface (the 'cube sphere', see meshAMRcutcell.h)
double CutCell::SphereApproximationTolerance=1.0E-2;

CutCell::cSphereApproximation::cSphereApproximation() : R(0.0),N(0) {
  x0[0]=x0[1]=x0[2]=0.0;
}

CutCell::cSphereApproximation::cSphereApproximation(const double *Center,double Radius,int Resolution) : R(Radius),N(Resolution) {
  for (int d=0;d<3;d++) x0[d]=Center[d];
}

int CutCell::cSphereApproximation::Resolution(double Radius,double CellSize) {
  //the largest facets (at the centers of the cube faces) have the circumradius angle sqrt(2)/N, so the distance between a
  //facet and the sphere is at most R(1-cos(sqrt(2)/N)) ~ R/N^2
  double n=sqrt(Radius/(SphereApproximationTolerance*CellSize));

  if (!(n<16384.0)) n=16384.0;
  return std::max(4,(int)ceil(n));
}

//the vertex of the integer point (ix,iy,iz) of the cube [0,N]^3 (one coordinate is 0 or N): all faces that share it
//compute it from the same numbers, so the surface is closed
void CutCell::cSphereApproximation::Vertex(int ix,int iy,int iz,double *x) const {
  double p[3]={(double)(2*ix-N)/N,(double)(2*iy-N)/N,(double)(2*iz-N)/N};
  double l=sqrt(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]);

  for (int d=0;d<3;d++) x[d]=x0[d]+R*p[d]/l;
}

//triangle t (0,1) of the grid quad (i,j) of the cube face 'face' (axis face/2, at -1 for an even 'face' and +1 for an odd
//one; the grid runs along the axes (axis+1)%3 and (axis+2)%3), oriented counterclockwise seen from outside
void CutCell::cSphereApproximation::Facet(int face,int i,int j,int t,double v[3][3]) const {
  int k=face/2,a=(k+1)%3,b=(k+2)%3,I[4][3];
  const int di[4]={0,1,1,0},dj[4]={0,0,1,1};
  const int corner[2][3]={{0,1,2},{0,2,3}};

  for (int m=0;m<4;m++) I[m][k]=(face%2==1) ? N : 0,I[m][a]=i+di[m],I[m][b]=j+dj[m];

  for (int m=0;m<3;m++) {
    int c=corner[t][(face%2==1) ? m : ((m==0) ? 0 : 3-m)];
    Vertex(I[c][0],I[c][1],I[c][2],v[m]);
  }
}

//is the point x inside the polyhedron: the ray from the center through x crosses the facet that the gnomonic
//projection of x onto the cube selects
bool CutCell::cSphereApproximation::Inside(const double *x) const {
  double r[3],m;
  int k=0;

  for (int d=0;d<3;d++) r[d]=x[d]-x0[d];
  if (fabs(r[1])>fabs(r[k])) k=1;
  if (fabs(r[2])>fabs(r[k])) k=2;
  m=fabs(r[k]);
  if (m==0.0) return true;

  int a=(k+1)%3,b=(k+2)%3,face=2*k+((r[k]>0.0) ? 1 : 0);
  double u=r[a]/m,w=r[b]/m;
  int i=(int)floor(0.5*(u+1.0)*N),j=(int)floor(0.5*(w+1.0)*N);

  i=std::max(0,std::min(N-1,i)),j=std::max(0,std::min(N-1,j));

  double v[3][3],e1[3],e2[3],n[3],s[3];
  int t=((u-(double)(2*i-N)/N)>=(w-(double)(2*j-N)/N)) ? 0 : 1;

  Facet(face,i,j,t,v);
  for (int d=0;d<3;d++) e1[d]=v[1][d]-v[0][d],e2[d]=v[2][d]-v[0][d],s[d]=x[d]-v[0][d];
  n[0]=e1[1]*e2[2]-e1[2]*e2[1],n[1]=e1[2]*e2[0]-e1[0]*e2[2],n[2]=e1[0]*e2[1]-e1[1]*e2[0];

  return CCDot(n,s)<0.0;
}

double CutCell::cSphereApproximation::InnerRadius() const {
  //no point of a facet is closer to the center than R*cos(theta), theta=2*sqrt(2)/N bounds the angular size of a facet
  double theta=2.0*sqrt(2.0)/N;
  return (theta<0.5*acos(-1.0)) ? R*cos(theta) : 0.0;
}

void CutCell::cSphereApproximation::GetFacets(const double *xmin,const double *xmax,double tol,std::vector<cFacet>& Facets) const {
  double dmin2=0.0,dmax2=0.0;

  //the box misses the shell between the inner radius and the sphere
  for (int d=0;d<3;d++) {
    double lo=xmin[d]-x0[d],hi=xmax[d]-x0[d];
    if (lo>0.0) dmin2+=lo*lo;
    else if (hi<0.0) dmin2+=hi*hi;
    dmax2+=std::max(lo*lo,hi*hi);
  }

  if ((sqrt(dmin2)>R+tol)||(sqrt(dmax2)<InnerRadius()-tol)) return;

  //a facet of the cube face (k,s) has s*(x_k-x0_k)>=R/sqrt(3) (every vertex has), and its gnomonic projection onto the cube
  //face is inside its grid quad: the quads that the projection of the box overlaps (with one quad of margin) are tested
  const double rk=R/sqrt(3.0)*(1.0-1.0E-12)-tol;

  for (int face=0;face<6;face++) {
    int k=face/2,a=(k+1)%3,b=(k+2)%3;
    double s=(face%2==1) ? 1.0 : -1.0,lo[3],hi[3];

    for (int d=0;d<3;d++) lo[d]=xmin[d]-x0[d]-tol,hi[d]=xmax[d]-x0[d]+tol;
    if (s>0.0) lo[k]=std::max(lo[k],rk);
    else hi[k]=std::min(hi[k],-rk);
    if (lo[k]>hi[k]) continue;

    double umin=1.0E300,umax=-1.0E300,vmin=1.0E300,vmax=-1.0E300;

    for (int c=0;c<8;c++) {
      double p[3]={(c&1) ? hi[0] : lo[0],(c&2) ? hi[1] : lo[1],(c&4) ? hi[2] : lo[2]};
      double m=s*p[k],u=p[a]/m,v=p[b]/m;
      umin=std::min(umin,u),umax=std::max(umax,u),vmin=std::min(vmin,v),vmax=std::max(vmax,v);
    }

    if ((umin>1.0)||(umax<-1.0)||(vmin>1.0)||(vmax<-1.0)) continue;

    int i0=std::max(0,(int)floor(0.5*(std::max(umin,-1.0)+1.0)*N)-1),i1=std::min(N-1,(int)floor(0.5*(std::min(umax,1.0)+1.0)*N)+1);
    int j0=std::max(0,(int)floor(0.5*(std::max(vmin,-1.0)+1.0)*N)-1),j1=std::min(N-1,(int)floor(0.5*(std::min(vmax,1.0)+1.0)*N)+1);

    for (int i=i0;i<=i1;i++) for (int j=j0;j<=j1;j++) for (int t=0;t<2;t++) {
      cFacet f;

      Facet(face,i,j,t,f.x);
      if (CCTriangleBoxOverlap(f.x,xmin,xmax,tol)) Facets.push_back(f);
    }
  }
}

//=============================================================================================================
//The decomposition of a cell by the bodies: the triangulated surface (the faces of FaceList that intersect the cell)
//and the analytic spheres (their facets that intersect the cell)
int CutCell::GetCutCellTetrahedra(const double *xmin,const double *xmax,CutCell::cTriangleFaceDescriptor* FaceList,const std::vector<cSphereApproximation>& Spheres,double EPS,
    std::vector<CutCell::cCutCellTetrahedron>* Outside,std::vector<CutCell::cCutCellTetrahedron>* Inside,double* OutsideVolume,double* InsideVolume) {
  double h=0.0,vCell=1.0,bmin[3],bmax[3];

  for (int d=0;d<3;d++) {
    h=std::max(h,xmax[d]-xmin[d]),vCell*=xmax[d]-xmin[d];
    bmin[d]=xmin[d],bmax[d]=xmax[d];
  }

  //tolerance of the geometric decisions: round-off of the coordinates
  double scale=h;
  for (int d=0;d<3;d++) scale=std::max(scale,std::max(fabs(xmin[d]),fabs(xmax[d])));
  const double tol=1.0E-11*scale;

  if (OutsideVolume!=NULL) *OutsideVolume=0.0;
  if (InsideVolume!=NULL) *InsideVolume=0.0;

  //the bodies: 0 is the triangulated surface (when there is one), 1+n the sphere n; the faces of each body that may
  //cross the cell. The faces of the surface are taken in the order of the surface array: the cut-face list of a block
  //has a different order on the process that generated the mesh and on those that read it, and the result must not
  //depend on it
  std::vector<cCCTriangle> tri;
  const int nBodies=1+(int)Spheres.size();
  std::vector<int> nBodyFaces(nBodies,0);

  {
    std::vector<CutCell::cTriangleFace*> candidates;

    for (CutCell::cTriangleFaceDescriptor *t=FaceList;t!=NULL;t=t->next) {
      if (t->TriangleFace->BlockIntersection(bmin,bmax,EPS)==true) candidates.push_back(t->TriangleFace);
    }

    std::sort(candidates.begin(),candidates.end());
    candidates.erase(std::unique(candidates.begin(),candidates.end()),candidates.end());

    for (size_t ic=0;ic<candidates.size();ic++) {
      cCCTriangle t;
      const double *v[3]={candidates[ic]->x0Face,candidates[ic]->x1Face,candidates[ic]->x2Face};

      for (int k=0;k<3;k++) for (int d=0;d<3;d++) t.v[k][d]=v[k][d];
      for (int d=0;d<3;d++) t.n[d]=candidates[ic]->ExternalNormal[d];
      t.body=0;
      tri.push_back(t);
    }

    for (size_t ns=0;ns<Spheres.size();ns++) {
      std::vector<cSphereApproximation::cFacet> facets;

      Spheres[ns].GetFacets(xmin,xmax,tol,facets);

      for (size_t n=0;n<facets.size();n++) {
        cCCTriangle t;
        double e1[3],e2[3];

        for (int k=0;k<3;k++) for (int d=0;d<3;d++) t.v[k][d]=facets[n].x[k][d];
        for (int d=0;d<3;d++) e1[d]=t.v[1][d]-t.v[0][d],e2[d]=t.v[2][d]-t.v[0][d];
        t.n[0]=e1[1]*e2[2]-e1[2]*e2[1],t.n[1]=e1[2]*e2[0]-e1[0]*e2[2],t.n[2]=e1[0]*e2[1]-e1[1]*e2[0];
        t.body=1+(int)ns;
        tri.push_back(t);
      }
    }

    for (size_t n=0;n<tri.size();n++) nBodyFaces[tri[n].body]++;
  }

  //the planes of the faces (coplanar faces share a plane)
  std::vector<cCCPlane> planes;

  for (size_t it=0;it<tri.size();it++) {
    double n[3],l;

    for (int d=0;d<3;d++) n[d]=tri[it].n[d];
    l=sqrt(CCDot(n,n));
    if (!(l>0.0)) continue;
    for (int d=0;d<3;d++) n[d]/=l;

    double dd=CCDot(n,tri[it].v[0]);
    bool found=false;

    //faces of the triangulated surface whose planes nearly coincide inside the cell (they differ by less than 1e-4 of
    //the cell size at its corners: coplanar faces, or a step of the surface below that size, as in the test-1853-shape
    //surface) share one plane: two splits by nearly coincident planes create slivers whose splitting is not reliable.
    //The facets of a sphere approximation are well shaped, but the two triangles of a grid quad are nearly coplanar:
    //they share a plane only when they coincide to the round-off, so the approximation is decomposed exactly
    for (size_t i=0;(i<planes.size())&&(found==false);i++) if (CCDot(planes[i].n,n)>0.0) {
      double diff=0.0,merge=((tri[it].body==0)||planes[i].surface) ? std::max(1.0E-4*h,tol) : tol;

      for (int ic=0;ic<8;ic++) {
        double x[3]={(ic&1) ? xmax[0] : xmin[0],(ic&2) ? xmax[1] : xmin[1],(ic&4) ? xmax[2] : xmin[2]};
        diff=std::max(diff,fabs((CCDot(planes[i].n,x)-planes[i].d)-(CCDot(n,x)-dd)));
      }

      if (diff<merge) {
        planes[i].faces.push_back((int)it),found=true;
        if (tri[it].body==0) planes[i].surface=true;
      }
    }

    if (found==false) {
      cCCPlane p;
      for (int d=0;d<3;d++) p.n[d]=n[d];
      p.d=dd;
      p.faces.push_back((int)it);
      p.surface=(tri[it].body==0);
      planes.push_back(p);
    }
  }

  //the cell as a convex piece
  cCCPiece box;
  {
    static const int faceCorner[6][4]={{0,2,6,4},{1,5,7,3},{0,4,5,1},{2,3,7,6},{0,1,3,2},{4,6,7,5}};
    cCCPoint corner[8];

    for (int i=0;i<8;i++) {
      corner[i].x[0]=(i&1) ? xmax[0] : xmin[0];
      corner[i].x[1]=(i&2) ? xmax[1] : xmin[1];
      corner[i].x[2]=(i&4) ? xmax[2] : xmin[2];
    }

    for (int i=0;i<6;i++) {
      cCCFace f;
      f.plane=-1,f.side=0;
      for (int j=0;j<4;j++) f.v.push_back(corner[faceCorner[i][j]]);
      box.f.push_back(f);
    }
  }

  std::vector<cCCPiece> pieces(1,box);

  for (size_t ip=0;ip<planes.size();ip++) {
    std::vector<cCCPiece> next;

    for (size_t i=0;i<pieces.size();i++) {
      cCCPiece pos,neg;
      bool hasPos,hasNeg;

      CCSplit(pieces[i],planes[ip],ip,tol,pos,neg,hasPos,hasNeg);

      //the piece is split only where a face of the surface in this plane crosses it: a piece that the plane crosses
      //outside of those faces is not crossed by the surface there (fewer and less degenerate pieces)
      if (hasPos&&hasNeg) {
        const cCCFace *cap=NULL;
        for (size_t j=0;j<pos.f.size();j++) if (pos.f[j].plane==(int)ip) cap=&pos.f[j];

        if ((cap!=NULL)&&(CCCapOverlapsFace(cap->v,planes[ip],tri,tol)==false)) {
          pos=pieces[i],hasNeg=false;
        }
      }

      //a split that does not conserve the volume (a plane that nearly coincides with a face of the piece, at an angle
      //below the round-off) is not done: the piece stays on the side of the plane where most of it is. Not doing it
      //misplaces the smaller part, so it is skipped only when its volume error is not small compared to that part: the
      //vertices within 'tol' of the plane are taken on the plane, which changes the volumes by up to ~tol*area (1e-10
      //V_cell); a fixed threshold of that order made the result depend on the round-off of the cell bounds
      if (hasPos&&hasNeg) {
        double v0=CCVolume(pieces[i]),vp=CCVolume(pos),vn=CCVolume(neg);

        if (fabs(vp+vn-v0)>std::max(1.0E-12*vCell,1.0E-3*std::min(vp,vn))) {
          if (vp>=vn) pos=pieces[i],hasNeg=false;
          else neg=pieces[i],hasPos=false;
        }
      }

      if (hasPos) next.push_back(pos);
      if (hasNeg) next.push_back(neg);
    }

    pieces.swap(next);
  }

  //the side of a body that has no face in the cell is the same for the whole cell (evaluated once, at the center)
  std::vector<int> cellSide(nBodies,-1);   //-1: not evaluated, 0: outside the body, 1: inside

  auto BodyInside=[&] (int b,double *x) -> bool {
    if (b==0) {
      //(the parity of the crossings of rays with the whole surface; CutCell::CheckPointInsideDomain() is not used: it
      //takes one random ray traced through the blocks, which can pass along an edge of the surface and misclassify the point)
      return PointInTriangulatedComputationalDomain(x,CutCell::BoundaryTriangleFaces,CutCell::nBoundaryTriangleFaces,EPS)==false;
    }

    return Spheres[b-1].Inside(x);
  };

  //classify and decompose the pieces
  int nOutside=0,nInside=0;

  for (size_t i=0;i<pieces.size();i++) {
    const cCCPiece& p=pieces[i];
    double v=CCVolume(p),c[3];

    if (v<=1.0E-14*vCell) continue;   //a sliver of the size of the round-off

    CCCentroid(p,c);

    //the piece is in the computational domain when it is outside every body. It is outside a body when one of its faces
    //lies on a face of that body and the piece is on the side of the external normal; a piece that does not touch the
    //body is classified with its centroid
    int status=0;

    for (int b=0;(b<nBodies)&&(status==0);b++) {
      bool inside;

      if ((b==0)&&(CutCell::nBoundaryTriangleFaces<=0)) continue;

      if (nBodyFaces[b]==0) {
        if (cellSide[b]<0) {
          double xc[3];
          for (int d=0;d<3;d++) xc[d]=0.5*(xmin[d]+xmax[d]);
          cellSide[b]=BodyInside(b,xc) ? 1 : 0;
        }

        inside=(cellSide[b]==1);
      }
      else {
        int side=-1;
        double bestArea=0.0;

        for (size_t j=0;j<p.f.size();j++) if (p.f[j].plane>=0) {
          const std::vector<cCCPoint>& fv=p.f[j].v;
          double fc[3]={0.0,0.0,0.0},area=0.0,cr[3];

          for (size_t k=0;k<fv.size();k++) for (int d=0;d<3;d++) fc[d]+=fv[k].x[d]/fv.size();
          for (size_t k=1;k+1<fv.size();k++) {
            double e1[3],e2[3];
            for (int d=0;d<3;d++) e1[d]=fv[k].x[d]-fv[0].x[d],e2[d]=fv[k+1].x[d]-fv[0].x[d];
            cr[0]=e1[1]*e2[2]-e1[2]*e2[1],cr[1]=e1[2]*e2[0]-e1[0]*e2[2],cr[2]=e1[0]*e2[1]-e1[1]*e2[0];
            area+=0.5*sqrt(CCDot(cr,cr));
          }

          if ((area>bestArea)&&(CCOnSurfaceFace(fc,planes[p.f[j].plane],tri,b,tol))) {
            bestArea=area;
            side=(p.f[j].side>0) ? 0 : 1;
          }
        }

        inside=(side>=0) ? (side==1) : BodyInside(b,c);
      }

      if (inside) status=1;
    }

    if (status==0) {
      nOutside++;
      if (OutsideVolume!=NULL) *OutsideVolume+=v;
    }
    else {
      nInside++;
      if (InsideVolume!=NULL) *InsideVolume+=v;
    }

    std::vector<CutCell::cCutCellTetrahedron>* list=(status==0) ? Outside : Inside;
    if (list==NULL) continue;

    //the tetrahedra: a fan from a vertex of the piece (the apex) over the faces that do not contain it (the faces that
    //contain it would give tetrahedra of zero volume). The apex is the vertex on the most faces: fewer tetrahedra than a
    //fan from the centroid over all faces
    const double *apex=NULL;
    std::vector<bool> onApex(p.f.size(),false);
    {
      int best=-1;

      for (size_t j=0;j<p.f.size();j++) for (size_t k=0;k<p.f[j].v.size();k++) {
        const double *x=p.f[j].v[k].x;
        int cnt=0;

        for (size_t m=0;m<p.f.size();m++) for (size_t q=0;q<p.f[m].v.size();q++) {
          const double *y=p.f[m].v[q].x;
          if (pow(x[0]-y[0],2)+pow(x[1]-y[1],2)+pow(x[2]-y[2],2)<=tol*tol) {cnt++; break;}
        }

        if (cnt>best) best=cnt,apex=x;
      }

      for (size_t m=0;m<p.f.size();m++) for (size_t q=0;q<p.f[m].v.size();q++) {
        const double *y=p.f[m].v[q].x;
        if (pow(apex[0]-y[0],2)+pow(apex[1]-y[1],2)+pow(apex[2]-y[2],2)<=tol*tol) {onApex[m]=true; break;}
      }
    }

    for (size_t j=0;j<p.f.size();j++) if (onApex[j]==false) {
      const std::vector<cCCPoint>& fv=p.f[j].v;

      for (size_t k=1;k+1<fv.size();k++) {
        CutCell::cCutCellTetrahedron tet;
        double tv=CCSignedVolume(apex,fv[0].x,fv[k].x,fv[k+1].x);

        if (fabs(tv)<=1.0E-16*vCell) continue;

        for (int d=0;d<3;d++) {
          tet.x[0][d]=apex[d];
          tet.x[1][d]=fv[0].x[d];
          tet.x[2][d]=(tv>0.0) ? fv[k].x[d] : fv[k+1].x[d];
          tet.x[3][d]=(tv>0.0) ? fv[k+1].x[d] : fv[k].x[d];
        }

        list->push_back(tet);
      }
    }
  }

  if (nInside==0) return _cut_cell__outside_;
  if (nOutside==0) return _cut_cell__inside_;
  return _cut_cell__cut_;
}

int CutCell::GetCutCellTetrahedra(const double *xmin,const double *xmax,CutCell::cTriangleFaceDescriptor* FaceList,double EPS,
    std::vector<CutCell::cCutCellTetrahedron>* Outside,std::vector<CutCell::cCutCellTetrahedron>* Inside,double* OutsideVolume,double* InsideVolume) {
  static const std::vector<cSphereApproximation> NoSpheres;

  return GetCutCellTetrahedra(xmin,xmax,FaceList,NoSpheres,EPS,Outside,Inside,OutsideVolume,InsideVolume);
}
