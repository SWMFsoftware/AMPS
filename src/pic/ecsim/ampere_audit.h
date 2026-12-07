#pragma once

namespace PIC::FieldSolver::Electromagnetic::ECSIM {
// Optional synchronous host audit for the uneliminated Ampère balance.
// AfterSolve sees the returned solver increment, original assembled rows
// and the old integer fields. AfterUpdate sees the new integer fields
// before any physical particle move. The audit only reads those inputs.
namespace AmpereAudit {
enum class Stage { AfterSolve, AfterUpdate };
inline void (*observe)(Stage)=nullptr;
}
}
