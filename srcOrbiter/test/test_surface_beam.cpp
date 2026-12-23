// Deterministic unit tests of the experimental wall adapter. This is the
// same frame and scattering code as Surface::Beam::Processor. The separate
// four-rank experiment tests actual cut faces, input and force accounting.
#include "SurfaceBeam.h"

#include <array>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

namespace {
using namespace Surface::Beam;

void require(bool ok,const char *what) {
  if (!ok) throw std::runtime_error(what);
}

void close(const Vector& a,const Vector& b) {
  for (int j=0;j<3;++j)
    require(std::abs(a[j]-b[j])<1e-10,"unexpected velocity in mesh coordinates");
}

void dcll() {
  // Expectation from the independent NumPy transcription in audit_dcll.py,
  // using these uniforms in Table 2 order. The diffuse normal projection
  // is negative and the two transverse cosines have opposite signs.
  const DCLL p={0.87,0.72,{4,9.57,3.9},{8,2.9,3.9},5,60};
  require(!Check(p),"Table 3 coefficients");
  const std::array<double,12> draws={.11,.45,.48,.79,.53,.44,.13,.17,.92,.14,.07,.44};
  std::size_t i=0;
  auto uniform=[&]{return draws.at(i++);};
  constexpr double mass=15.9994/(1000*Surface::Raw3D::Avogadro);
  const double cmp=std::sqrt(2*Surface::Raw3D::Boltzmann*675/mass);
  // Outward along +y and incident tangent along +z, hence transverse +x.
  Incident hit={{0,-4.6357144404332*cmp,8.029292940211029*cmp},{0,1,0}};
  Vector v{};
  require(!Scatter(hit,mass,675,nullptr,&p,uniform,v),"valid diffuse-CLL beam");
  close(v,{-0.4743481392860398*cmp,6.868278524752249*cmp,7.509015528593094*cmp});
  require(i==draws.size(),"unexpected DCLL draw count");
  const Vector previous=v;
  // Neither an invalid beam nor an energy change can consume any draws.
  hit.velocity[1]*=0.99;
  require(Scatter(hit,mass,675,nullptr,&p,uniform,v),"off-energy beam accepted");
  hit.velocity={0,-1000,0};
  require(Scatter(hit,mass,675,nullptr,&p,uniform,v),"missing incidence plane accepted");
  require(v==previous,"input failure changed the velocity");
  auto bad=p;
  bad.diffuse[1]=0;
  require(Check(bad),"zero diffuse scale accepted");
  bad=p;
  bad.alphaTangential=1.1;
  require(Check(bad),"invalid tangential energy accommodation accepted");
}

// Deliberate out-of-domain diagnostic, separate from the supported 5 eV
// run. Evaluate the algebra alone to test the physical consequence of
// extrapolating this fit. Scatter() must still reject off-beam particles.
// In c_mp units the normal and total tangential incident energies in a
// Maxwellian wall flux are independent unit exponentials. Rotate each
// incident particle into its incidence plane before applying the law.
void equilibriumDiagnostic() {
  const DCLL p={0.87,0.72,{4,9.57,3.9},{8,2.9,3.9},5,60};
  constexpr int count=200000;
  std::mt19937 engine(2016100400u);
  // Bin centers guarantee open uniforms and a reproducible draw order.
  auto uniform=[&] {return (engine()+0.5)/4294967296.0;};
  std::array<double,2> sum{},square{};
  for (int i=0;i<count;++i) {
    const double tangent=std::sqrt(-std::log(uniform()));
    const double normal=-std::sqrt(-std::log(uniform()));
    const auto v=FoldedIndependent({tangent,0,normal},p,1.0,uniform);
    const double energy[]={v[2]*v[2],v[0]*v[0]+v[1]*v[1]};
    for (int j=0;j<2;++j) {
      sum[j]+=energy[j];
      square[j]+=energy[j]*energy[j];
    }
  }
  // Analytical second moments from verify_dcll_energy.physical_gates().
  // Numerical agreement with those moments confirms the implementation.
  // Physical preservation of the equilibrium flux would require two ones.
  const double expectation[]={10.756,28.53250528};
  for (int j=0;j<2;++j) {
    const double mean=sum[j]/count;
    const double se=std::sqrt((square[j]/count-mean*mean)/(count-1));
    require(std::abs(mean-expectation[j])<=5*se,"equilibrium diagnostic disagrees with theory");
    std::cout<<(j==0 ? "Normal" : "Tangential")<<" energy ratio "<<mean
             <<" (SE "<<se<<", theory "<<expectation[j]<<", equilibrium target 1)\n";
  }
}

void rough() {
  constexpr double mass=15.9994/(1000*Surface::Raw3D::Avogadro);
  // Full local normal accommodation and tiny thermal draw at the bottom
  // of a smooth, very deep well guarantee reflection at the exit step.
  // One collision is allowed. No replacement velocity may be returned.
  Rough p={0,1,1,45,{0,0,1},1,{}};
  require(!Check(p),"valid smooth control rejected");
  require(Surface::Raw3D::MakeParameters(0,1,1,45,p.slopes),"smooth control");
  Incident hit={{300,-7500,900},{0,1,0}};
  Vector v=hit.velocity;
  auto uniform=[] {return .5;};
  const char *error=Scatter(hit,mass,373.15,&p,nullptr,uniform,v);
  require(error && std::string(error).find("max_collisions")!=std::string::npos,
          "missing collision limit diagnostic");
  require(v==hit.velocity,"an unfinished trajectory produced a velocity");
  Frame frame;
  p.principal={0,1,0};
  require(Resolve(hit,mass,&p,nullptr,frame),"parallel specimen axis accepted");
  p.principal={1,0,0};
  p.limit=1.5;
  require(Check(p),"fractional collision limit accepted");
  p.limit=1;
  p.anisotropy=0;
  require(Check(p),"invalid anisotropy accepted");

  // Rotate both the physical specimen and incident beam around +y. The
  // microscopic trajectory and random path must be identical in the two
  // material frames, including for anisotropic Gaussian slopes.
  p={.65,.6,0,0,{1,0,0},1000,{}};
  require(Surface::Raw3D::MakeParameters(.65,.6,0,0,p.slopes),"rigid control");
  auto rotate=[](const Vector& a) {return Vector{a[2],a[1],-a[0]};};
  std::size_t i=0;
  auto digits=[&]{return (1+(i++*37)%97)/99.0;};
  require(!Scatter(hit,mass,373.15,&p,nullptr,digits,v),"rigid reflection failed");
  const auto n=i;
  i=0;
  p.principal=rotate(p.principal);
  hit.velocity=rotate(hit.velocity);
  Vector rotated{};
  require(!Scatter(hit,mass,373.15,&p,nullptr,digits,rotated),"rotated reflection failed");
  require(n==i,"rotating a specimen changed the path");
  close(rotate(v),rotated);
}
}

int main() {
  rough();
  dcll();
  equilibriumDiagnostic();
  std::cout<<"PASS experimental beam frame, support, collision limit and prescribed draws\n";
}
