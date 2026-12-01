// Standalone binary64 endpoint controls against exact binary fractions.
#include "gc_inlet_geometry.h"
#include <cassert>
#include <cstdio>

namespace G=PIC::FieldSolver::Electromagnetic::ECSIM::Inlet::Geometry;

int main() {
  const double lo[3]={-8,-8,-8},hi[3]={8,8,8};
  double x[3]={-8,0,7.5},v[3]={0.125,0,0.0625},p[3];
  assert(G::Advance(x,v,8,lo,hi,p)==G::Result::Exit && p[2]==8);
  x[2]=std::nextafter(7.5,0.0);
  assert(G::Advance(x,v,8,lo,hi,p)==G::Result::Inside && p[2]==std::nextafter(8.0,0.0));
  x[2]=std::nextafter(7.5,8.0);
  assert(G::Advance(x,v,8,lo,hi,p)==G::Result::Exit && p[2]==8);
  x[2]=7.5;
  assert(G::Advance(x,v,std::nextafter(8.0,0.0),lo,hi,p)==G::Result::Inside && p[2]==std::nextafter(8.0,0.0));
  // At the upper tangent there is no segment in the half-open box.
  x[2]=8;
  v[2]=0;
  assert(G::Advance(x,v,8,lo,hi,p)==G::Result::Exit);
  x[2]=-8;
  assert(G::Advance(x,v,8,lo,hi,p)==G::Result::Inside && p[2]==-8);
  x[2]=-7.5;
  v[2]=-0.0625;
  assert(G::Advance(x,v,8,lo,hi,p)==G::Result::Exit && p[2]==-8);
  x[2]=std::nextafter(-7.5,0.0);
  assert(G::Advance(x,v,8,lo,hi,p)==G::Result::Inside && p[2]==std::nextafter(-8.0,0.0));
  x[2]=std::nextafter(-7.5,-8.0);
  assert(G::Advance(x,v,8,lo,hi,p)==G::Result::Exit && p[2]==-8);
  x[2]=-7.5;
  assert(G::Advance(x,v,std::nextafter(8.0,0.0),lo,hi,p)==G::Result::Inside && p[2]==-8);
  x[1]=7.5;
  v[1]=0.0625;
  assert(G::Advance(x,v,8,lo,hi,p)==G::Result::Exit && p[1]==8 && p[2]==-8);
  assert(G::WithinIndexRoundoff(std::nextafter(8.0,0.0),8.0,-8.0));
  assert(!G::WithinIndexRoundoff(7.999,8.0,-8.0));
  assert(G::Contains(lo,lo,hi) && !G::Contains(hi,lo,hi));
  std::puts("GCV-18 binary64 pre-step geometry, inside/outside rounding, tangent, edge and index reconciliation PASS");
}
