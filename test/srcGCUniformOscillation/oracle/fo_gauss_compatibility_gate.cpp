// Apply the production interval policy to frozen diagnostic norm records.
// This small adapter has no AMPS field or particle state. Each input line is
// one regional decision in volume-weighted density units, with the already
// frozen relative and absolute limits supplied by the diagnostic packet.
#include "gauss_admission.h"
#include <iostream>

int main() {
  namespace Admission=PIC::FieldSolver::Electromagnetic::ECSIM::GaussAdmission;
  double request=0.,remainder=0.,requestError=0.,remainderError=0.;
  Admission::Limits limits;
  while (std::cin>>request>>remainder>>requestError>>remainderError>>limits.relative>>limits.absolute)
    std::cout<<static_cast<int>(Admission::Review(request,remainder,requestError,remainderError,limits))<<'\n';
  return std::cin.eof() ? 0 : 2;
}
