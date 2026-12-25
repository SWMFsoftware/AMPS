"""Replay the S=10 control with read-only velocity diagnostics in a private SPARTA build.

Use the original solver archive, recompiling only the two translation units
where particles enter the box or strike the wall. Check each replay against
the complete original force history before accepting any additional tallies.
Replays never increase the number of independent trajectories.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np
from scipy.special import hyp1f1

import goce_common_force as common
import goce_slab_seed_spread as campaign
import goce_slab_moments as moments


REPEAT = common.ARCHIVE/"goce-s10-seed-repeat-20261224"
REPEAT_SHA = "85be1565b10234f0e60ba8dbba5929a7a6c4732e7fef95274e50c35a3dc17d36"
SOURCE = common.SPARTA/"sparta-d45cd118e48c77190e32be8163a63e692d91a3e0/src"
BUILD = common.SPARTA/"sparta-build/src"
ARCHIVE = BUILD/"libsparta_.a"
EMIT = SOURCE/"fix_emit_face.cpp"
WALL = SOURCE/"surf_collide_cll.cpp"

# All counters are per single-process trajectory. Use the velocity at
# the moment of insertion and before/after the real CLL call. Do not
# consume a random number, mutate a particle or replace its trajectory.
# For each pair of coplanar triangles, columns are the sample count and
# sums of incoming, reflected and expected reflected velocities [m/s].
# The last row holds upstream X-high face counts, sums of velocities
# and their componentwise squares for the same time period.
OBSERVER = r"""
#include <cmath>
#include <cstdio>
#include <cstdlib>
struct Replay {
  double a[7][10] = {};
  double rice[240001];
  Replay() {
    FILE *f = fopen("../rice.bin", "rb");
    if (!f || fread(rice, sizeof(double), 240001, f) != 240001) abort();
    fclose(f);
  }
  ~Replay() {
    FILE *f = fopen("velocity.txt", "w");
    if (!f) abort();
    for (auto &row : a) {
      for (auto value : row) fprintf(f, "%.17g ", value);
      fprintf(f, "\n");
    }
    fclose(f);
  }
} obs;

void upstream(const double *v) {
  double *r = obs.a[6];
  ++r[0];
  for (int i=0; i<3; ++i) {
    r[1+i] += v[i];
    r[4+i] += v[i]*v[i];
  }
}

void impact(int face, const double *n, const double *v, const double *b) {
  if (face < 0 || face >= 12) abort();
  double *r = obs.a[face/2];
  const double w = -(v[0]*n[0]+v[1]*n[1]+v[2]*n[2]);
  // The normal recoil is Rice distributed at a given inward speed w.
  // Interpolate the conditional mean on a 0.05 m/s grid. The residual
  // tangent fraction sqrt(1-alpha_t) uses SPARTA's energy convention.
  const double x = 20*w;
  if (!(x >= 0 && x < 240000)) abort();
  const int k = static_cast<int>(x);
  const double normal = obs.rice[k]+(x-k)*(obs.rice[k+1]-obs.rice[k]);
  ++r[0];
  for (int i=0; i<3; ++i) {
    r[1+i] += v[i];
    r[4+i] += b[i];
    r[7+i] += std::sqrt(1.-0.76)*(v[i]+w*n[i])+normal*n[i];
  }
}
"""


def build(out, control):
    """Link observers ahead of the static library, preserving its compiler flags."""
    common.check(ARCHIVE, "f9dc09c3331d7a1498fb8c8874e7067d05bb70c175b93c40daea59b26cea5d37")
    common.check(EMIT, "9db0a26a9aba6a5e8f52194db0e2d5a8c97d5a738802f893f7b809ffba01ea04")
    common.check(WALL, "f3d8bc0a5b52e1672e361e9b0843bd7ab6bc68b67cc257972827a4ede2396896")
    # Evaluate the independent expectation only for the exact archived
    # oxygen wall. The lookup has no influence on the native SPARTA force.
    an = control["cll_normal_energy_accommodation"]
    if an != 0.76 or control["cll_tangential_momentum_accommodation"] != 1-np.sqrt(1-0.76):
        raise ValueError("Expected the S=10 equal-energy CLL fixture")
    variance = an*moments.slab.KB*control["wall_temperature_k"]/control["mass_kg"]
    speeds = np.arange(240001)/20
    rice = np.sqrt(np.pi/2*variance)*hyp1f1(-0.5, 1, -(1-an)*speeds**2/(2*variance))
    rice.tofile(out/"rice.bin")
    (out/"observer.cpp").write_text(OBSERVER)
    emission = EMIT.read_text().replace(
        "p->dtremain = dt * random->uniform();",
        """p->dtremain = dt * random->uniform();
          if (update->ntimestep > 800 && normal[0] == -1.0) upstream(v);""")
    (out/EMIT.name).write_text("extern void upstream(const double *);\n"+emission)
    wall = WALL.read_text().replace("if (!velreset) cll(ip,norm);", """
    if (velreset || jp || reaction) abort();
    double entry[3] = {ip->v[0],ip->v[1],ip->v[2]};
    cll(ip,norm);
    if (update->ntimestep > 800) impact(isurf,norm,entry,ip->v);""")
    (out/WALL.name).write_text(
        "extern void impact(int,const double *,const double *,const double *);\n"+wall)
    cmd = ["/usr/bin/c++", "-O3", "-DNDEBUG", "-DSPARTA_GZIP", "-DSPARTA_BIG",
           "-std=c++11", "-DSPARTA_UNORDERED_MAP", "-I"+str(SOURCE),
           "-I"+str(BUILD/"include"), "-I"+str(SOURCE/"STUBS"),
           "observer.cpp", EMIT.name, WALL.name, str(BUILD/"CMakeFiles/spa_.dir/main.cpp.o"),
           str(ARCHIVE), str(BUILD/"STUBS/libpkg_mpi_stubs.a"), "-o", "replay"]
    with (out/"build.log").open("x") as log:
        subprocess.run(cmd, cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True)
    return cmd


def replay(out, workers):
    """Copy inputs only, then compare each native replay with its source."""
    common.check(campaign.SOURCE/"plan.json", campaign.SOURCE_SHA)
    common.check(REPEAT/"plan.json", REPEAT_SHA)
    origin = common.verified_plan(campaign.SOURCE)
    repeat = common.load(REPEAT/"plan.json")
    out.mkdir(parents=True)
    cmd = build(out, origin["native_slab_control"])
    jobs = [(campaign.SOURCE, campaign.SOURCE_SHA, k, j) for k, j in origin["control_jobs"].items()]
    jobs.extend((REPEAT, REPEAT_SHA, k, j) for k, j in repeat["jobs"].items())
    common.save(out/"plan.json", dict(
        original=campaign.SOURCE_SHA, repeat=REPEAT_SHA, build=cmd,
        jobs=[name for _, _, name, _ in jobs], created_utc=common.stamp(),
        source_sha256=common.digest(Path(__file__)),
        sha256={p.name: common.digest(p) for p in out.iterdir()}))

    def execute(item):
        folder, sha, name, spec = item
        old, new = folder/name, out/name
        common.verify_job(old, spec, sha)
        new.mkdir()
        for f in spec["input_sha256"]:
            shutil.copyfile(old/f, new/f)
        with (new/"stdout.log").open("x") as stream:
            subprocess.run(["../replay", "-in", "slab.in"], cwd=new, stdout=stream,
                           stderr=subprocess.STDOUT, check=True)
        common.check(new/"force-blocks.out", common.digest(old/"force-blocks.out"))
        log = (new/"stdout.log").read_text()
        hits = int(re.findall(r"^SurfColl occurs\s*= (\d+)", log, re.M)[-1])
        rows = np.loadtxt(new/"velocity.txt")
        if rows.shape != (7, 10) or rows[:6, 0].sum() != hits or not rows[6, 0]:
            raise ValueError(f"Invalid replay counts in {name}")
        common.save(new/"verified.json", {f: common.digest(new/f)
                    for f in ("force-blocks.out", "stdout.log", "velocity.txt")})

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i, _ in enumerate(pool.map(execute, jobs), 1):
            if i == 4 or i % 32 == 0 or i == len(jobs):
                print(common.stamp(), "reproduced", i, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    replay(args.destination.resolve(), args.workers)
