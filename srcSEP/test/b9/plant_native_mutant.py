#!/usr/bin/env python3
"""Write a B9 negative-control source into an isolated native build."""

import argparse
from pathlib import Path


# Change the kernel or adapter itself. The independent B9N01 observer stays
# identical for the nominal and mutated builds.
EDITS = {
    "fixed-host-momentum": (
        "legacy_b9_exchange.cpp",
        "    if (stepped.state!=pitch) velocity=E::Encode(frame,mesh.momentum,mesh.pitch[stepped.state]);",
        """    if (stepped.state!=pitch) {
      velocity=E::Encode(frame,mesh.momentum,mesh.pitch[stepped.state]);
      // Defect: impose constant host |v| while retaining the wave-frame work.
      const double factor=std::hypot(initial.parallel,initial.normal)/
          std::hypot(velocity.parallel,velocity.normal);
      velocity.parallel*=factor;
      velocity.normal*=factor;
    }""",
    ),
    "velocity-only-edge": (
        "legacy_b9_exchange.cpp",
        "    const auto pitch=found->pitchState;",
        """    // Defect: classify the rounded velocity into a pitch interval and
    // use its lower node as the discrete state.
    const auto cut=std::upper_bound(mesh.pitch.begin(),mesh.pitch.end(),incoming.pitch);
    const std::size_t pitch=cut==mesh.pitch.begin() ? 0 : cut-mesh.pitch.begin()-1;""",
    ),
    "missing-particle-clock": (
        "util/sep_b9_legacy_exchange.cpp",
        "      return eprime / (frame.gamma * (eprime + frame.alfven * mesh.momentum * mu));",
        """      // Defect: publish primed rates without the particle's E'/E clock.
      static_cast<void>(mu);
      return 1.0L;""",
    ),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mutant", choices=EDITS)
    parser.add_argument("build", type=Path, help="isolated configured native build directory")
    args = parser.parse_args()
    relative, old, new = EDITS[args.mutant]
    paths = (args.build / "srcSEP" / relative, args.build / "build/main" / relative)
    sources = [path.read_text() for path in paths]
    if sources[0] != sources[1] or sources[0].count(old) != 1:
        parser.error("expected one nominal source site with identical configured copies")
    # Check both copies before modifying either. Rebuild explicitly after
    # the replacement so the chosen binary can be hashed independently.
    mutant = sources[0].replace(old, new, 1)
    for path in paths:
        path.write_text(mutant)


if __name__ == "__main__":
    main()
