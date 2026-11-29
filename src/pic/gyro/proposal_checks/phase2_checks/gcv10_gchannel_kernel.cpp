// Second review of PHASE2_DESIGN.md (2026-11-29), finding R2-1: the GCV-10 G channel with the production GC kernel
// header (src/pic/gyro/gc_implicit_response.h, unmodified), polarization ON, theta = 1/2, 20000 random states.
// r_written: the channel as first written in PHASE2_DESIGN.md 8.1 (mirror work with V_bar, which contains v_pol)
// r_gc:      the channel with V_gc = V_bar - v_pol in both terms (the identity of PHASE1_DESIGN.md 2.3 holds for the GC part)
// Build/run (from this directory): g++ -std=c++17 -O2 -I../.. gcv10_gchannel_kernel.cpp -o /tmp/x && /tmp/x
#include <cstdio>
#include <random>
#include "gc_implicit_response.h"
using namespace PIC::GYROKINETIC::Implicit;
int main(){
  std::mt19937_64 g(20261129); std::uniform_real_distribution<double> U(-1,1);
  double max_w=0,max_g=0,max_pm=0; int n=0;
  for (int it=0;it<20000;it++){
    double B[3]={0.3*U(g),0.3*U(g),1.0+0.2*U(g)},gB[3][3];
    for(int i=0;i<3;i++)for(int j=0;j<3;j++) gB[i][j]=0.2*U(g);
    double E[3]={U(g),U(g),U(g)},En[3]={U(g),U(g),U(g)};
    double q=-1,m=0.01+0.05*(U(g)+1),mu=0.1*(U(g)+1.2),vn=U(g),dt=0.5+0.5*(U(g)+1),th=0.5;
    cResponse r; if (ComputeImplicitResponse(B,gB,vn,mu,q,m,dt,th,En,true,r)!=Status::Success) continue;
    double vb,Vb[3]; Evaluate(r,E,vb,Vb);
    const double *b=r.geo.b,*gA=r.geo.grad_absB; double aB=r.geo.absB;
    double d[3]={E[0]-En[0],E[1]-En[1],E[2]-En[2]},db=d[0]*b[0]+d[1]*b[1]+d[2]*b[2],vpol[3];
    for(int i=0;i<3;i++) vpol[i]=m/(q*aB*aB*th*dt)*(d[i]-db*b[i]);
    double vnp1=2*vb-vn, Vgc[3]={Vb[0]-vpol[0],Vb[1]-vpol[1],Vb[2]-vpol[2]};
    auto dot=[](const double*a,const double*c){return a[0]*c[0]+a[1]*c[1]+a[2]*c[2];};
    double lhs=q*dot(E,Vgc), kin=m*vb*(vnp1-vn)/dt;
    double r_w=lhs-(kin+mu*dot(Vb,gA)), r_g=lhs-(kin+mu*dot(Vgc,gA));
    double sc=fabs(lhs)+fabs(kin)+fabs(mu*dot(Vb,gA))+fabs(mu*dot(Vgc,gA));
    max_w=fmax(max_w,fabs(r_w)/sc); max_g=fmax(max_g,fabs(r_g)/sc);
    max_pm=fmax(max_pm,fabs(r_w+mu*dot(vpol,gA))/sc);  // r_written = -mu v_pol.grad|B| exactly?
    n++;
  }
  printf("states %d\nG as written (mirror work with V_bar): max rel residual %.3e\nG with V_bar - v_pol in both terms : max rel residual %.3e\nwritten residual + mu v_pol.grad|B|   : max rel %.3e\n",n,max_w,max_g,max_pm);
}
