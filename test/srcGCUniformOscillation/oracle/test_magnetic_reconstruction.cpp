// Standalone tests of the same spatial kernels and block parser used by AMPS.
// Compile using c++ -std=c++17, without PIC, MPI or a generated deck.
#include "../../../src/pic/ecsim/magnetic_input.h"
#include "../../../src/pic/ecsim/magnetic_sensor.h"
#include <iostream>
#include <stdexcept>

namespace MD=PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion;
using Pair=std::array<double,2>;
void check(bool ok,const char* reason) { if (!ok) throw std::runtime_error(reason); }

int main() {
  for (auto method:{MD::Spatial::Constant,MD::Spatial::Minmod,MD::Spatial::MC}) {
    for (double a:{-2.,0.,2.}) {
      const double slope=MD::Slope(method,a,a);
      check(slope==(method==MD::Spatial::Constant ? 0. : a),"affine slope");
      check(MD::FaceJump(100,100+a,slope,slope)==(method==MD::Spatial::Constant ? a : 0.),"affine jump");
      check(MD::Slope(method,a,-a)==0. && MD::Slope(method,0.,a)==0.,"extremum/plateau");
      check(MD::FaceJump(1,1+a,0,0)==a,"signed step");
    }
    // Index reflection reverses both one-sided increments and the face
    // normal, so the jumps of the reflected periodic sine must change sign.
    for (int j=0;j<32;++j) {
      auto b=[](int i){return std::sin(i*std::acos(-1.)/16);};
      auto slope=[&](int i){return MD::Slope(method,b(i)-b(i-1),b(i+1)-b(i));};
      check(std::abs(MD::Slope(method,b(j)-b(j+1),b(j-1)-b(j))+slope(j))<1e-15,"reflection");
      check(MD::FaceJump(b(j),b(j+1),slope(j),slope(j+1))==
            -MD::FaceJump(b(j+1),b(j),-slope(j+1),-slope(j)),"face orientation");
    }
    check(std::isnan(MD::Slope(method,INFINITY,0.)),"invalid field");
  }
  check(MD::Slope(MD::Spatial::MC,1.,4.)==2. && MD::Slope(MD::Spatial::MC,-1.,-2.)==-1.5,"MC clipping");
  const double huge=std::numeric_limits<double>::max();
  check(MD::Slope(MD::Spatial::MC,huge,huge)==huge,"finite large slope");
  check(MD::ThirdDifferenceSensor({},{},{})==0. && MD::ThirdDifferenceSensor({1,2},{1,2},{1,2})==0.,
        "constant and affine sensor");
  check(MD::ThirdDifferenceSensor({},{huge,huge},{})==1.,"isolated jump");
  for (double phase:{0.,.37,1.31}) {
    const double kh=2*std::acos(-1.)/32;
    const auto d=[&](double t)->Pair{return {std::cos(t+kh)-std::cos(t),std::sin(t+kh)-std::sin(t)};};
    check(std::abs(MD::ThirdDifferenceSensor(d(phase-kh),d(phase),d(phase+kh))
                   -std::pow(std::sin(kh/2),2))<1e-14,"circular-wave sensor");
  }
  check(std::isnan(MD::ThirdDifferenceSensor({NAN,0},{},{})),"invalid sensor input");
  auto parse=[](const std::string& text,MD::Settings& s) {
    AMPS::Input::Document doc;
    auto status=AMPS::Input::ParseText("#begin magnetic_diffusion\n"+text+"\n#end magnetic_diffusion\n",
                                       "probe.in",".",&doc);
    if (!status.ok()) return false;
    return MD::ParseBlock(doc.root.blocks.at(0),s).ok();
  };
  MD::Settings s;
  check(parse("time = lagged\nspace = minmod\nfixed_speed_over_c = .125 .25 0",s),"input");
  check(s.time==MD::TimeTreatment::Lagged && s.space==MD::Spatial::Minmod &&
        s.speedOverC==std::array<double,3>{.125,.25,0},"effective settings");
  for (const auto& bad:{"time = lagged\nspace = mc\nfixed_speed_over_c = 1 0 0",
                        "time = midpoint\nspace = minmod\nfixed_speed_over_c = 1 0 0",
                        "time = off\nspace = constant\nfixed_speed_over_c = 1 0 0",
                        "time = lagged\nspace = minmod\nfixed_speed_over_c = 1 -1 0",
                        "time = lagged\nspace = minmod\nfixed_speed_over_c = 1 0",
                        "time = lagged\nspace = minmod\nfixed_speed_over_c = 1 0 0 extra",
                        "time = lagged\nspaec = minmod\nfixed_speed_over_c = 1 0 0","time = lagged"}) {
    check(!parse(bad,s),"invalid input accepted");
    check(s.space==MD::Spatial::Minmod && s.speedOverC[1]==.25,"partial settings mutation");
  }
  std::cout<<"PASS magnetic reconstruction kernels, rotation and input contracts\n";
}
