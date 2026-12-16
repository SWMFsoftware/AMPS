#!/usr/bin/env python3
"""Install a read-only audit in a private CPU reference build."""
import argparse
import hashlib
from pathlib import Path
import shutil


def replace_once(text, anchor, replacement):
    if text.count(anchor) != 1:
        raise ValueError(f"expected exactly one matching source anchor: {anchor!r}")
    return text.replace(anchor, replacement, 1)


def instrument_div_e(text):
    text = replace_once(text, '#include "Timer.h"', '#include "Timer.h"\n#include "P3LevelAudit.h"')
    text = replace_once(
        text, "      const Real res0 = std::sqrt(mf_dot(residual,",
        '      P3LevelAudit::scalar("rhs", residual, iLev);\n'
        '      P3LevelAudit::scalar("mask", amrexDivESolver[iLev]->dot_mask(), iLev);\n'
        "      const Real res0 = std::sqrt(mf_dot(residual,",
    )
    # The separate records preserve contributions even when their sum nearly
    # cancels. ParallelCopy applies the actual receiving FAB layout.
    text = replace_once(
        text, "  jc.SumBoundary();\n  jf.SumBoundary();",
        '  P3LevelAudit::scalar("own", centerNetChargeNew[iLev], iLev);\n'
        "  jc.SumBoundary();\n  jf.SumBoundary();",
    )
    for part in ("jc", "jf"):
        anchor = f"  tmp.ParallelCopy({part});"
        text = replace_once(text, anchor, anchor + f'\n  P3LevelAudit::scalar("{part}", tmp, iLev);')

    # Keep the previously audited uniform entry untouched. Insert each hook
    # inside the AMR function only, with exact anchors in the pinned source.
    start = text.index("void Pic::amr_divE_correction()")
    beginning, body = text[:start], text[start:]
    body = replace_once(body, "  for (int iIter = 0; iIter < nDivECorrection; iIter++) {", r'''
  if (P3LevelAudit::enabled()) {
    if (n_lev() != 2 || get_dim() != 3) Abort("P3 level audit requires a 3D two-level chart");
    if (fsolver.divESolverBackend != ESolverBackend::AmrexGMRES)
      Abort("P3 level audit requires the masked reference solve");
    P3LevelAudit::cycle = tc->get_cycle();
  }
  auto emitParticles = [&](const char* phase) {
    if (!P3LevelAudit::active()) return;
    for (int level = 0; level < n_lev(); ++level)
      for (const auto& species : parts)
        P3LevelAudit::particles(*species, phase, level);
  };
  for (int iIter = 0; iIter < nDivECorrection; iIter++) {'''.lstrip("\n"))
    body = replace_once(body, "      sum_to_center_amr(true, iLev);", r'''
      if (P3LevelAudit::active()) {
        P3LevelAudit::pass = iIter;
        P3LevelAudit::target = iLev;
        emitParticles("before");
        const auto& geom = Geom(iLev);
        auto& out = P3LevelAudit::record("G", iLev);
        for (int d = 0; d < 3; ++d)
          out << ' ' << geom.ProbLo(d) << ' ' << geom.CellSize(d)
              << ' ' << geom.Domain().length(d) << ' ' << geom.isPeriodic(d);
        out << ' ' << rhoTheta << ' ' << fsolver.theta
            << ' ' << bcField.has(FieldBC::coupled)
            << ' ' << (use_body() && bodyFieldBC != BodyFieldBC::insulating)
            << ' ' << divESolver.get_tol() << '\n';
        // The mover reads the per-box ghost mask, which can differ from
        // a neighboring box's copy of the same integer coordinates.
        for (MFIter mfi(cell_status(iLev)); mfi.isValid(); ++mfi) {
          const auto flags = cell_status(iLev)[mfi].const_array();
          for (BoxIterator cell(mfi.fabbox()); cell.ok(); ++cell) {
            const auto& i = cell();
            P3LevelAudit::record("S", iLev)
                << ' ' << mfi.index() << ' ' << i[0] << ' ' << i[1] << ' ' << i[2]
                << ' ' << flags(i) << '\n';
          }
        }
      }
      sum_to_center_amr(true, iLev);
      if (P3LevelAudit::active()) {
        P3LevelAudit::scalar("old", centerNetChargeOld[iLev], iLev);
        P3LevelAudit::scalar("new", centerNetChargeNew[iLev], iLev);
        P3LevelAudit::scalar("div", centerDivE[iLev], iLev);
      }'''.lstrip("\n"))
    body = replace_once(body, "      calculate_phi(divESolver, iLev, doReport && !useCompactDivELog);",
                        '      P3LevelAudit::matrix(centerMM[iLev], cell_status(iLev), iLev);\n'
                        '      calculate_phi(divESolver, iLev, doReport && !useCompactDivELog);\n'
                        '      P3LevelAudit::scalar("phi", centerPhi[iLev], iLev);')
    body = replace_once(
        body, "          parts[i]->redistribute_particles();\n        }\n      }\n    }",
        '          parts[i]->redistribute_particles();\n        }\n      }\n'
        '      emitParticles("after");\n    }',
    )
    body = replace_once(body, "  inject_particles_for_boundary_cells();", r'''
  if (P3LevelAudit::active()) {
    P3LevelAudit::pass = nDivECorrection;
    P3LevelAudit::target = -1;
    emitParticles("before_inject");
  }
  inject_particles_for_boundary_cells();
  emitParticles("after_inject");'''.lstrip("\n"))
    body = replace_once(
        body, "    sum_to_center_amr(false, iLev);",
        '    sum_to_center_amr(false, iLev);\n'
        '    P3LevelAudit::scalar("history", centerNetChargeOld[iLev], iLev);',
    )
    if not body.endswith("}\n"):
        raise ValueError("unexpected tail after the reference AMR correction")
    return beginning + body[:-2] + "  P3LevelAudit::cycle = -1;\n}\n"


def instrument_mover(text):
    anchor = '#include "Timer.h"'
    text = replace_once(text, anchor, anchor + '\n#include "P3LevelAudit.h"')
    start = text.index("void Particles<NStructReal, NStructInt>::divE_correct_position(")
    end = text.index("\n}\n", start)
    body = text[start:end]
    body = replace_once(
        body, "        p.id() = -1;",
        '        P3LevelAudit::move("delete", speciesID, iLev, p);\n        p.id() = -1;',
    )
    body = replace_once(
        body, "          n_lev() > 1) {\n        continue;",
        '          n_lev() > 1) {\n        P3LevelAudit::move("interface", speciesID, iLev, p);\n'
        "        continue;",
    )
    body = replace_once(
        body, "        if (isBoundaryPhysicalCell)\n          continue;",
        '        if (isBoundaryPhysicalCell) {\n'
        '          P3LevelAudit::move("wall", speciesID, iLev, p);\n          continue;\n        }',
    )
    body = replace_once(body, "        if (leftLevelValid || enteredBody) {", r'''
#if AMREX_SPACEDIM > 2
        P3LevelAudit::move(enteredBody ? "body" : leftLevelValid ? "outside" :
                               eps_D_dot_invDx_Max > epsLimit ? "limited" : "move",
                           speciesID, iLev, p, &eps_D, phi8, &loIdx);
#endif
        if (leftLevelValid || enteredBody) {'''.lstrip("\n"))
    return text[:start] + body + text[end:]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("private_reference_tree", type=Path)
    args = parser.parse_args()
    tree = args.private_reference_tree.resolve()
    if (tree / ".git").exists():
        parser.error("use a private archive, outside any live reference checkout")
    sources = {
        "PicDivE.cpp": ("0f885b69fafdee207c9ca3792555db6b430bffd47d7215cf252bfbcba4ba5428", instrument_div_e),
        "ParticlesMover.cpp": ("6ae879f59a88cdfa6b6d1f4cc136649cf305f676983e0dfff8be6eb580aef6a9", instrument_mover),
    }
    updated = {}
    for filename, (digest, instrument) in sources.items():
        path = tree / "src" / filename
        source = path.read_bytes()
        if hashlib.sha256(source).hexdigest() != digest:
            parser.error(f"source hash mismatch for {filename}")
        updated[path] = instrument(source.decode())
    shutil.copyfile(Path(__file__).with_name("level_audit.h"), tree / "include/P3LevelAudit.h")
    for path, source in updated.items():
        path.write_text(source)


if __name__ == "__main__":
    main()
