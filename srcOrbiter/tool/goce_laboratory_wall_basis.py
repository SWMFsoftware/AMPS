#!/usr/bin/env python3
"""Check the normal-incidence wall repair and reproduce the archived defect."""

import argparse
from pathlib import Path
import re
import struct
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SOURCE = ROOT / "src/models/surface/Surface_particle_interaction.cpp"
PLATE = ROOT / "srcOrbiter/test/flat-plate/plate.mail"


def function(text, name):
    start = re.search(r"(?m)^.*\b" + re.escape(name) + r"\(", text).start()
    opening = text.index("{", start)
    depth = 1
    for index in range(opening + 1, len(text)):
        depth += (text[index] == "{") - (text[index] == "}")
        if depth == 0:
            return text[start:index + 1]
    raise ValueError(f"Unterminated function body for {name}")


def front_faces(path):
    # CutCell on the archived x86 run wrote three native doubles per face,
    # ordered as in the CEA geometry. The first two faces form the plate.
    normals = struct.unpack("<36d", path.read_bytes())
    lines = PLATE.read_text().splitlines()
    points = [tuple(map(float, row.split())) for row in lines[1:9]]
    for i, line in enumerate(lines[9:11]):
        a, b, _ = [points[int(vertex) - 1] for vertex in line.split()]
        normal = normals[i * 3:i * 3 + 3]
        edge = tuple(y - x for x, y in zip(a, b))
        if not (normal[0] > .79 and normal[1] > .47 and normal[2] > .35):
            raise ValueError("Unexpected front face normal")
        yield "{" + ",".join("{" + ",".join(v.hex() for v in xyz) + "}"
                             for xyz in (normal, edge, (0., 0., 0.))) + "}"


ADAPTER = r'''
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include "constants.h"
#define _COMPILATION_MODE_ 0
#define _COMPILATION_MODE__HYBRID_ 1
namespace CutCell {
struct cTriangleFace { double ExternalNormal[3], e0Orthogonal[3], e1Orthogonal[3]; };
}
namespace PIC::MolecularData {
double GetMass(int) { return 28.0134 / (1000 * 6.02214076e23); }
}
namespace Surface::QuasiSpecularReflection {
struct Nocilla {
  static double SampleFluxNormalSpeedRatio(double);
  static void FluxNormalMoments(double,double*,double*);
  static int SolveAccommodation(double,double,double,double,double,double,double,double*,double*,double*,double*);
  static void Reemit(double*,double,double,double,int,CutCell::cTriangleFace*);
  static void ReemitAccommodation(double*,double,double,double,double,int,CutCell::cTriangleFace*);
  static long int nColdLimitReemissions, nInconsistentReemissions;
};
long int Nocilla::nColdLimitReemissions=0, Nocilla::nInconsistentReemissions=0;
struct Schamberg { static void Reflect(double*,double,double,double,double,int,CutCell::cTriangleFace*); };
}
namespace {
std::mt19937 engine;
std::uniform_real_distribution<double> uniform(0.0, 1.0);
double rnd() { return uniform(engine); }
}
'''

DIAGNOSTIC = r'''
int main() {
  using namespace Surface::QuasiSpecularReflection;
  CutCell::cTriangleFace front[] = {@FRONT_FACES@};
  const double incoming[] = {-3180*.8,-3180*.48,-3180*.36};
  std::cout << std::setprecision(17);
  int direct_inward = 0, accommodation_inward = 0;
  bool schamberg_axis_speed = true;
  for (auto& face : front) {
    const auto n = face.ExternalNormal;
    const auto e0 = face.e0Orthogonal;
    const double l0 = std::sqrt(Dot(e0,e0));
    for (int i=0; i<3; ++i) e0[i] /= l0;
    auto e1 = face.e1Orthogonal;
    e1[0]=n[1]*e0[2]-n[2]*e0[1]; e1[1]=n[2]*e0[0]-n[0]*e0[2]; e1[2]=n[0]*e0[1]-n[1]*e0[0];
    double t[3];
    for (int i=0; i<3; ++i) t[i]=incoming[i]-Dot(incoming,n)*n[i];
    const double lt=std::sqrt(Dot(t,t));
    std::cout << "face " << n[0] << ' ' << n[1] << ' ' << n[2] << " legacy_projection_m_s " << lt;
    if (lt>0) std::cout << " legacy_tangent_normal_cosine " << Dot(t,n)/lt;
    std::cout << '\n';
    for (int mode : {0,1}) {
      engine.seed(370148);
      int inward=0, first=0;
      double minimum=0.0;
      for (int i=1; i<=20000; ++i) {
        double v[]={incoming[0],incoming[1],incoming[2]};
        if (mode==0) Nocilla::Reemit(v,802.,0.,318.,0,&face);
        else Nocilla::ReemitAccommodation(v,1.,1.,1.,318.,0,&face);
        const double vn=Dot(v,n);
        if (!(vn>0.0) || !std::isfinite(Dot(v,v))) {
          if (first==0) first=i;
          minimum=std::min(minimum,vn);
          ++inward;
        }
      }
      if (mode==0) direct_inward+=inward;
      else accommodation_inward+=inward;
      std::cout << "Nocilla " << (mode ? "full_accommodation" : "direct") << " inward " << inward
                << " first_draw " << first << " min_normal_m_s " << minimum << '\n';
    }
    // The zero-cone speed is prescribed and must not depend on basis
    // roundoff. A small positive exponent magnifies an apparent tilt.
    for (double nu : {1.0,.01}) {
      double v[]={incoming[0],incoming[1],incoming[2]};
      Schamberg::Reflect(v,0.,nu,0.,318.,0,&face);
      const double normal=Dot(v,n),speed=std::sqrt(Dot(v,v));
      schamberg_axis_speed=schamberg_axis_speed&&std::abs(normal-3180.0)<1.0e-8&&std::abs(speed-3180.0)<1.0e-8;
      std::cout << "Schamberg nu " << nu << " outgoing_normal_m_s " << normal
                << " outgoing_speed_m_s " << speed << '\n';
    }
  }
  const bool historical=@LEGACY@;
  if (historical) return direct_inward>0&&accommodation_inward>0&&!schamberg_axis_speed ? 0 : 1;
  return direct_inward==0&&accommodation_inward==0&&schamberg_axis_speed ? 0 : 1;
}
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("normal_file", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--surface-source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--expect-legacy-defect", action="store_true",
                        help="require reproduction of the archived uncorrected behavior")
    args = parser.parse_args()
    text = args.surface_source.read_text()
    names = ("RndOpen", "Dot", "Nocilla::SampleFluxNormalSpeedRatio", "ScaledErfc",
             "Nocilla::FluxNormalMoments", "Nocilla::SolveAccommodation", "Nocilla::ReemitAccommodation",
             "Nocilla::Reemit", "Schamberg::Reflect")
    if "inline double IncidentTangent(" in text:
        names = (*names[:2], "IncidentTangent", *names[2:])
    source = ADAPTER + "\n\n".join(function(text, name) for name in names)
    source += DIAGNOSTIC.replace("@FRONT_FACES@", ",\n".join(front_faces(args.normal_file))).replace(
        "@LEGACY@", "true" if args.expect_legacy_defect else "false")
    args.output.mkdir(parents=True, exist_ok=False)
    source_path = args.output / "wall-basis-probe.cpp"
    source_path.write_text(source)
    binary = args.output / "wall-basis-probe"
    subprocess.run(["g++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror", "-pedantic",
                    "-I", str(ROOT / "src/general"), str(source_path), "-o", str(binary)], check=True)
    with (args.output / "wall-basis-probe.log").open("x") as log:
        subprocess.run([str(binary.resolve())], stdout=log, check=True)


if __name__ == "__main__":
    main()
