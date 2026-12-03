// Included inside GCV05::EnergyTrace. This opt-in sidecar records the
// actual increment unknown x, not E_conv*(stored E^{n+theta}-E^n).
// Every coefficient and vector entry is a binary64 value written in
// hexadecimal. The independent replay uses r=b-A*x over these values.
#ifndef AMPS_GCV10_SOLVE_TRACE_H
#define AMPS_GCV10_SOLVE_TRACE_H

FILE *linearFile=nullptr;
int linearSteps=0;

struct LinearTerm {
  int corner,component;
  double fixed;
};

struct LinearRow {
  int corner,component;
  std::vector<LinearTerm> terms;
};

std::vector<LinearRow> linearTopology;

void OpenLinearTrace() {
  const char* mode=std::getenv("AMPS_PHASE2_SOLVE_TRACE");
  if (!mode) return;
  if (std::strcmp(mode,"first")==0) linearSteps=1;
  else if (std::strcmp(mode,"all")==0) linearSteps=P.n_steps;
  else Fatal(__LINE__,"AMPS_PHASE2_SOLVE_TRACE must be first or all");
  if (FS::corrCoeff!=0.0 || FS::DoDivECorrection || FS::theta!=0.5 ||
      _PIC_GC_BM_PAIR_MODE_!=_PIC_GC_BM_PAIR_MODE__S2_CENTRE_ ||
      _PIC_BC__PERIODIC_MODE_!=_PIC_BC__PERIODIC_MODE_ON_)
    Fatal(__LINE__,"Phase 2 solve trace requires periodic S2, theta=1/2, corrCoeff=0 and divE correction disabled");
  char name[64];
  std::snprintf(name,sizeof name,"phase2-solve-rank-%03d.trace",PIC::ThisThread);
  linearFile=std::fopen(name,"w");
  if (!linearFile) Fatal(__LINE__,"could not create Phase 2 solve trace");
  std::fprintf(linearFile,"# PHASE2_SOLVE_TRACE 1\nI %d %d %d %d %a %a %a\n",
      PIC::ThisThread,PIC::nTotalThreads,P.cells_per_dim,linearSteps,FS::E_conv,FS::theta,FS::corrCoeff);
}

void LinearStage(Observe::Stage stage,std::uint64_t deposit) {
  if (!linearFile || step>=linearSteps) return;
  const char* name=nullptr;
  switch (stage) {
    case Observe::Stage::DepositSnapshot: name="snapshot"; break;
    case Observe::Stage::DepositComplete: name="complete"; break;
    case Observe::Stage::BeforeAssembly: name="assemble"; break;
    case Observe::Stage::AfterSolveHalfE: name="publish"; break;
    default: return;
  }
  std::fprintf(linearFile,"G %d %llu %s\n",step,static_cast<unsigned long long>(deposit),name);
}

template<typename PhysicalCorner>
void RecordLinearSolve(std::uint64_t deposit,PhysicalCorner idOf) {
  if (!linearFile || step>=linearSteps) return;
  const auto* solver=FS::Solver;
  const int count=solver->MatrixRowTableLength;
  // SolveControlled leaves both input RHS and returned unknown in its
  // local buffers. ProcessFinalSolution has read x to store x/E_conv+E^n
  // and the halo exchange has published that field. Neither touches x.
  const auto* rhs=solver->SubdomainPartialRHS;
  const auto* solution=solver->SubdomainPartialUnknownsVector;
  if (!rhs || !solution || deposit==0 || count%3!=0 ||
      solver->ControlResidual.size()!=static_cast<std::size_t>(count) ||
      (step>0 && linearTopology.size()!=static_cast<std::size_t>(count)))
    Fatal(__LINE__,"missing or inconsistent Phase 2 solve storage");

  std::fprintf(linearFile,"S %d %llu %d %a\n",step,static_cast<unsigned long long>(deposit),count,
      FS::LinearSolverReport.Tol);
  for (int i=0;i<count;++i) {
    const auto* row=solver->MatrixRowTable[i];
    const int physical=idOf(row->CornerNode);
    const int component=row->iVar;
    const int index=3*row->CornerNode->LinearSolverUnknownVectorIndex+component;
    if (index!=i || rhs[i]!=row->Rhs)
      Fatal(__LINE__,"Phase 2 trace row differs from the physical solver order or RHS");

    const int terms=row->nNonZeroElements;
    if (step==0) {
      linearTopology.push_back({physical,component,{}});
      auto& fixed=linearTopology.back().terms;
      fixed.reserve(terms);
      std::fprintf(linearFile,"T %d %d",physical,component);
      for (int j=0;j<terms;++j) {
        const auto& element=row->Elements[j];
        const auto& packed=row->ElementDataTable[j];
        const LinearTerm term{idOf(element.CornerNode),packed.iVar,element.MatrixElementParameterTable[0]};
        fixed.push_back(term);
        std::fprintf(linearFile," %d %d %a",term.corner,term.component,term.fixed);
      }
      std::fputc('\n',linearFile);
    }
    else {
      const auto& topology=linearTopology[i];
      if (topology.corner!=physical || topology.component!=component ||
          topology.terms.size()!=static_cast<std::size_t>(terms))
        Fatal(__LINE__,"Phase 2 trace topology changed during a fixed-grid replay");
      for (int j=0;j<terms;++j) {
        const auto& element=row->Elements[j];
        const auto& packed=row->ElementDataTable[j];
        const auto& fixed=topology.terms[j];
        if (fixed.corner!=idOf(element.CornerNode) || fixed.component!=packed.iVar ||
            fixed.fixed!=element.MatrixElementParameterTable[0])
          Fatal(__LINE__,"Phase 2 trace fixed coefficient or column changed");
      }
    }
    std::fprintf(linearFile,"R %d %d %a %a %a",physical,component,solution[index],rhs[i],
        solver->ControlResidual[i]);
    // Preserve the rounded assembled tap. Reconstructing it by adding a
    // recomputed mass term to the curl-curl coefficient can alter b-A*x.
    for (int j=0;j<terms;++j) std::fprintf(linearFile," %a",row->ElementDataTable[j].MatrixElementValue);
    std::fputc('\n',linearFile);
  }
}

void CloseLinearTrace() {
  if (!linearFile) return;
  std::fprintf(linearFile,"# PHASE2_SOLVE_COMPLETED %d\n",linearSteps);
  const bool written=std::ferror(linearFile)==0;
  if (std::fclose(linearFile)!=0 || !written) Fatal(__LINE__,"could not finish Phase 2 solve trace");
  linearFile=nullptr;
  linearTopology.clear();
}

#endif
