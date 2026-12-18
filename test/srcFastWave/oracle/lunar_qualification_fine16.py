"""Prepare the fine-16 fixture while preserving the stock eight draws."""
import argparse
from pathlib import Path

def with_two_cohorts(text):
    def edit(before, after):
        nonlocal text
        if text.count(before) != 1:
            raise ValueError(f"expected one fixture statement: {before}")
        text = text.replace(before, after)

    edit("constexpr int ppc=8;", """constexpr int ppc=8;
// Each additional fine-cell cohort supplies one independent sample per
// octant with half the original marker weight. Physical density and mean
// inlet flux are held fixed. The fixture-only contrast is applied to
// loading and the reservoir, outside the Maxwell and mover kernels.
constexpr int fineCohorts=2;
constexpr int finePpc=ppc*fineCohorts;""")
    edit("std::pow(FineWidth(),3)/ppc;", "std::pow(FineWidth(),3)/finePpc;")
    edit("""        for(int o=0;o<8;++o) {
          std::mt19937_64 position(Key(1,cell,o));""", """        for(int o=0;o<finePpc;++o) {
          // Draws 0–7 reuse the stock RNG keys. For 8–15 the keys differ
          // but the same three low bits select the physical octant.
          std::mt19937_64 position(Key(1,cell,o));""")
    edit("""    const double weight=n0*side*side*side/ppc;
    for(int j=0;j<subdivisions;++j) for(int k=0;k<subdivisions;++k) for(int s=0;s<2;++s) {""",
         """    const double baseWeight=n0*side*side*side/ppc;
    const int cohorts=fine ? fineCohorts : 1;
    const double weight=baseWeight/cohorts;
    // Superpose independent Poisson samples with the original mean.
    // The first retains the stock seed stream. Two cohorts at half weight
    // double expected marker arrivals at the same expected physical flux.
    for(int j=0;j<subdivisions;++j) for(int k=0;k<subdivisions;++k)
      for(int s=0;s<2;++s) for(int cohort=0;cohort<cohorts;++cohort) {""")
    edit("fine ? Key(4,physicalTile,cycle,s) : original);",
         "fine ? Key(cohort==0 ? 4 : 11,physicalTile,cycle,s) : original);")
    edit("arrivals(n0*incoming*side*side*dt/weight);",
         "arrivals(n0*incoming*side*side*dt/baseWeight);")
    edit('  Check(stepSI==.1 || stepSI==.05,"wind fixture: illegal step");',
         '''  Check(finePopulation && s0Mode==S0Mode::Absent && argc!=10,
        "fine-16 fixture requires ordinary fine-weight wind");
  Check(stepSI==.1 || stepSI==.05,"wind fixture: illegal step");''')
    edit("ppc,PIC::nTotalThreads,requested.c_str(),method.c_str());",
         "(finePopulation ? finePpc : ppc),PIC::nTotalThreads,requested.c_str(),method.c_str());")
    edit("planned+=2LL*ppc*sub*sub*sub;", "planned+=2LL*(finePopulation ? finePpc : ppc)*sub*sub*sub;")
    return text


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="unmodified bounded_wind_comparison.h")
    parser.add_argument("destination", type=Path, help="new file for a private fixture build")
    args = parser.parse_args()
    candidate = with_two_cohorts(args.source.read_text())
    with args.destination.open("x") as output:
        output.write(candidate)
