// Runtime file selection on the dedicated full-orbit verification entry
// point. Read on rank zero before allocating a mesh, then broadcast the
// resolved method and geometry together.
#include "ecsim/amr_policy_input.h"

namespace LinkedFieldMethod {
namespace ECSIM=PIC::FieldSolver::Electromagnetic::ECSIM;
namespace F=LinkedCochainCrossing;
namespace C=LinkedCochainAMR;
namespace V=C::LinkedVacuum;

enum class Mesh { Coarse, Mixed, Fine };
struct Options {
  ECSIM::FieldMethod method=ECSIM::FieldMethod::Native;
  Mesh mesh=Mesh::Coarse;
  bool periodic=false;
};

Options Read(const char* path) {
  int wire[5]{1,int(ECSIM::FieldMethod::Native),int(Mesh::Coarse),0,0};
  ECSIM::AMRPolicies::Settings amr;
  if(PIC::ThisThread==0) {
    namespace In=AMPS::Input;
    In::Document document;
    Options settings;
    auto status=In::ParseFile(path,&document);
    if(status.ok()) status=In::RequireOnlyBlocks(document.root,
                      {"ecsim_method","amr_crossing","amr"},"AMR crossing");
    if(status.ok() && !document.root.assignments.empty())
      status=In::ErrorAt(document.root.begin,"AMR crossing settings belong to a named block");
    bool hasMethod=false,hasMesh=false;
    for(const auto& block:document.root.blocks) {
      if(!status.ok()) break;
      if(block.Label()=="ecsim_method: full_orbit") {
        status=hasMethod ? In::ErrorAt(block.begin,"duplicate ECSIM method block") :
                          ECSIM::ParseFieldMethod(block,settings.method);
        hasMethod=true;
      } else if(block.Label()=="amr_crossing: fixture") {
        const auto* field=block.Find("mesh");
        const auto* topology=block.Find("topology");
        if(hasMesh || !field || !block.blocks.empty() || block.assignments.size()!=1+bool(topology))
          status=In::ErrorAt(block.begin,"expected mesh and optional topology in the AMR crossing block");
        else if(field->value=="coarse") settings.mesh=Mesh::Coarse;
        else if(field->value=="mixed") settings.mesh=Mesh::Mixed;
        else if(field->value=="fine") settings.mesh=Mesh::Fine;
        else status=In::ErrorAt(field->where,"unknown AMR crossing mesh",field->text);
        if(status.ok() && topology) {
          if(topology->value=="periodic-xyz") settings.periodic=true;
          else if(topology->value!="bounded")
            status=In::ErrorAt(topology->where,"unknown AMR crossing topology",topology->text);
        }
        hasMesh=true;
      } else if(block.Label()=="amr: ecsim") {
        status=wire[4] ? In::ErrorAt(block.begin,"duplicate ECSIM AMR policy block") : ECSIM::AMRPolicies::ParseBlock(block,amr);
        wire[4]=1;
        // The paired crossing scorer follows the same IDs through every
        // step. A split would change the reference population. Use the
        // dedicated population card for this policy instead.
        if(status.ok() && amr.population!=ECSIM::AMRPolicies::Population::None)
          status=In::ErrorAt(block.begin,"presplitting requires the AMR population fixture");
      } else status=In::ErrorAt(block.begin,"unknown AMR crossing block label "+block.Label());
    }
    if(!status.ok()) std::fprintf(stderr,"%s\n",status.message.c_str());
    wire[0]=status.ok();
    wire[1]=int(settings.method);
    wire[2]=int(settings.mesh);
    wire[3]=settings.periodic;
  }
  MPI_Bcast(wire,5,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  C::Require(wire[0]!=0,"AMR crossing: invalid runtime input");
  Options result{static_cast<ECSIM::FieldMethod>(wire[1]),static_cast<Mesh>(wire[2]),wire[3]!=0};
  C::Require(result.method!=ECSIM::FieldMethod::Native || result.mesh!=Mesh::Mixed,
             "ECSIM method native requires a uniform crossing mesh");
  if(wire[4]) {
    ECSIM::AMRPolicies::BroadcastSettings(amr);
    ECSIM::AMRPolicies::Configure(amr);
  }
  return result;
}

void RunNative(bool fine) {
  const auto settings=F::ReadSettings(false);
  C::Require(settings.loading!="vacuum" && settings.fault=="none",
             "native crossing supports neutral and driven particle launches");
  auto leaves=C::GetLeaves();
  C::Require(C::CoveredExactly(leaves,false,fine),"native: wrong uniform geometry");
  F::InitializeParticles(settings);
  using PIC::FieldSolver::Electromagnetic::DomainBC;
  DomainBC.SetAll(PIC::Mesh::BCTypeDirichlet);
  DomainBC.RecomputeBCType();
  ECSIM::theta=.5;
  ECSIM::corrCoeff=0.;
  ECSIM::DoDivECorrection=false;
  ECSIM::LinearSolverSettings.Tol=5e-13;
  ECSIM::LinearSolverSettings.MaxIterPerCall=60;
  ECSIM::LinearSolverSettings.MaxRestarts=1;
  ECSIM::LinearSolverSettings.ResidualPolicy=ECSIM::LinearSolverResidualPolicy::Error;
  ECSIM::SetIC=[] { SetUniformSmokeFields(0,.5); };
  ECSIM::Init_IC();
  FILE* data=nullptr;
  if(!PIC::ThisThread) {
    data=std::fopen("native-crossing.f64","wbx");
    C::Require(data,"native: cannot open marker receipts");
  }
  F::WriteMarkers(data,F::ReadMarkers(leaves,false));
  for(int step=0;step<settings.steps;++step) {
    // The native field advance uses its own real mesh storage, matrix
    // assembly and field solve. Preserve the standard solve/push/exchange/
    // next-deposit order. The two experimental field arrays are unused.
    ECSIM::TimeStep();
    PIC::Mover::MoveParticles();
    PIC::Parallel::ExchangeParticleData();
    F::WriteMarkers(data,F::ReadMarkers(leaves,false));
    ECSIM::UpdateJMassMatrix();
    if(!PIC::ThisThread) std::printf("FO_AMR_NATIVE_STEP step=%d residual=%.17g\n",
                                    step,ECSIM::LinearSolverReport.RelativeResidual);
  }
  if(data) C::Require(!std::fclose(data),"native: incomplete marker receipts");
}
} // namespace LinkedFieldMethod
