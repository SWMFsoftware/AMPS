// Exact binary inputs bracket the agreed event and pilot boundaries; no
// plasma trajectories are synthesized or scored by this logical control.
#include "ecsim/gauss_admission.h"
#include <cstdio>
using namespace PIC::FieldSolver::Electromagnetic::ECSIM::GaussAdmission;
int main() {
  const Limits cap{.05,.5};
  bool pass=Review(4.,.125,0.,0.,cap)==Decision::Admit &&
            Review(4.,.25,0.,0.,cap)==Decision::Refuse &&
            Review(64.,.625,0.,0.,cap)==Decision::Refuse &&
            Review(64.,.5,0.,.125,cap)==Decision::Unresolved &&
            Review(64.,.5,0.,0.,cap)==Decision::Admit &&
            Review(2.,.0625,0.,0.,{.03125,1.})==Decision::Admit &&
            Review(0.,0.,0.,0.,cap)==Decision::NoRequest &&
            Review(4.,0.,0.,0.,{0.,0.})==Decision::Admit &&
            Review(4.,0.,0.,0.,Limits{})==Decision::Invalid &&
            Review(4.,0.,0.,0.,{.051,.5})==Decision::Invalid;
  auto run=[](int events,int requests,int accept){
    Pilot pilot;
    for (int i=0;i<events;++i) pilot.Record(i<requests,i<accept);
    return pilot.Qualified();
  };
  pass=pass && run(128,32,16) && run(128,33,17) && !run(128,33,16) &&
      !run(128,31,31) && !run(127,32,16) && !run(129,32,16) &&
      !run(128,32,33) && !run(128,128,0);
  std::printf("FO_GAUSS_ADMISSION_V1 %s\n",pass ? "PASS":"FAIL");
  return pass ? 0 : 1;
}
