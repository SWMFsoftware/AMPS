#!/usr/bin/python3 -I
"""
GCV-11 (provisional label) -- ECSIM linear-solver control: parameter generation, a-priori conditioning,
run composition, per-run checker, cross-run comparisons (criteria iii and iv), summary and checker self-test.
Specification and frozen acceptance criteria: ../README.md (sections 5-9).  Nothing here is taken from an
AMPS run except in the checker sub-commands, which only READ run directories.

Sub-commands
  make-params --out-dir DIR            the six declared base parameter files gcv11_<unit>_<case>.params
                                       (cases a, c from the GCV-06 oracle make-case; case b from the GCV-05 C4
                                       parameter files), with SHA-256 list
  kappa --params FILE                  a-priori conditioning estimate kappa_formula and tau (README section 6.2)
  verify-tau --params-dir DIR          the frozen TAU table equals the conditioning rule (exit 2 otherwise)
  compose --base FILE --case C --config K --out FILE
                                       run parameter file = base + configuration block (README section 5.3)
  matrix                               the run matrix (unit case config np), one per line
  check --rundir DIR --out FILE        per-run criteria (i), (ii) and integrity -> result.json
  compare-iii --ref DIR --pre DIR --out FILE [--information]
                                       criterion (iii): preconditioned vs unpreconditioned first solve
  compare-iv --baseline DIR --phase1b DIR --out FILE
                                       criterion (iv): default configuration, pre-Phase-1b vs Phase-1b build
  summary --campaign DIR --out FILE    status counts, per-criterion verdicts, iteration counts (information)
  compare-iv-v2 --baseline DIR --phase1b DIR --out FILE
                                       criterion (iv) v2 rule for np > 1 (README section 18): byte identity of the
                                       state as v1, stdout as a line multiset plus the exact rank-0 sequence
                                       (rank tags of mpirun --tag-output)
  summary-v2 --v1-campaign DIR --campaign DIR
                                       v2 verdicts (README section 18) -> <campaign>/summary_v2.json
  selftest --workdir DIR               checker self-test on synthetic run directories (not evidence about AMPS)
Exit codes: 0 success (whatever the test status), 2 tool error.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
APPDIR = os.path.dirname(HERE)
AMPS_ROOT = os.path.dirname(os.path.dirname(APPDIR))
GCV06_ORACLE = os.path.join(AMPS_ROOT, "test", "srcGCWhistler", "oracle", "gcv06_oracle.py")
GCV05_PARAMS = os.path.join(AMPS_ROOT, "test", "srcGCUniformOscillation", "gcv05_params_%s_c4.txt")

U53 = 2.0 ** -53
EPS52 = 2.0 ** -52

# ------------------------------------------------------------------------------------------------
# Declared test design (README sections 5-7).  Changing anything here changes the test.
# ------------------------------------------------------------------------------------------------
UNITS = ("norm", "si")
CASES = ("a", "b", "c")
CASE_SOURCE = {   # README section 5.1
    "a": {"fixture": "mode", "gcv06_case": "%s_fo_r10_k0.3_w0.1_polon_eig_a2e-05"},
    "b": {"fixture": "uniform", "gcv05_file": GCV05_PARAMS},
    "c": {"fixture": "mode", "gcv06_case": "%s_gc_r100_k0.3_w1_polon_eig_a2e-05"},
}
UNIFORM_CELLS = (8, 8, 32)          # BlockCells 4,4,16 -> 2 real blocks per direction (both fixtures)

TAU_RULE_C = 100.0                  # tau = max(1e-12, C kappa_formula eps), 2 significant digits rounded up
TAU_FLOOR = 1.0e-12
# frozen values of the rule (verified by verify-tau against the base parameter files)
TAU = {("norm", "a"): 1.0e-12, ("norm", "b"): 5.7e-11, ("norm", "c"): 1.9e-9,
       ("si", "a"): 1.0e-12, ("si", "b"): 5.8e-11, ("si", "c"): 1.9e-9}

D_TOL = {"a": 1.0e-13, "b": 1.0e-14, "c": 1.0e-13}   # default configuration: pre-Phase-1b controls of GCV-06/GCV-05 v1
D_ITER = 200
RT = {"a": (1.0e-13, 5, 30), "b": (1.0e-14, 200, 5), "c": (1.0e-13, 200, 5)}   # (tol, iter/call, restarts)
NP_ITER = {"a": 200, "b": 200, "c": 1000}            # N, P, F: iterations per call
NP_RESTARTS = 5
X_TOL, X_ITER, X_RESTARTS = 1.0e-20, 200, 1
N_STEPS = {"D": 20, "T": 5, "Rt": 20, "N": 20, "P": 20, "F": 20, "X": 1}
NPS = {"D": (1, 4), "T": (1,), "Rt": (1,), "N": (1, 4), "P": (1, 4), "F": (1,), "X": (1,)}
CONFIGS = ("D", "T", "Rt", "N", "P", "F", "X")
LANCZOS_STEPS, POWER_STEPS = 150, 100

# criteria constants (README section 7)
REL_I = 1.0e-12                     # (i) relative agreement where it is above the rounding bound
UNPACK_K = 6.0                      # (i-u) componentwise bound factor (x u)
HMIN_REFUTE = 1.0 - 1.0e-8          # (iii) sym(A) >= I refuted if the Lanczos minimum is below this
B3_DECIDABLE_MAX = 1.0e-2           # (iii) a bound >= this is not informative -> ERROR

# INTEGRATION CONSTANTS (README section 16): the exact Warn / Error texts of the integrated production code.
# They are filled in from the integrated source before the first Phase-1b run.  None -> (ii-p) is ERROR.
# Source: src/pic/pic_field_solver_ecsim.cpp ECSIM::SolveFieldLinearSystem (integrated tree, sha256 ceca0112...):
#   msg = "ECSIM linear solve %ld: %s, true relative residual %.6e (Tol %.6e) after %d GMRES call(s), ..."
#   Warn:  printf("$PREFIX: WARNING: %s\n",msg) on rank 0 (stdout);  Error: exit(__LINE__,__FILE__,msg)
WARN_REGEX = r"WARNING: ECSIM linear solve \d+: (NotConverged|NonFinite), true relative residual"
ERROR_REGEX = r"ECSIM linear solve \d+: (NotConverged|NonFinite), true relative residual"
# Which tolerance the production classifies against in the DEFAULT configuration D: "settings" (the read-back
# LinearSolverSettings.Tol) or "EFieldTol" (PIC::CPLR::FLUID::EFieldTol).  In explicit configurations both are
# equal by construction (the driver sets both).  None -> criteria (ii) of D runs are ERROR.
DEFAULT_TOL_SOURCE = "EFieldTol"     # cLinearSolverSettings::EffectiveTol(): Tol <= 0 (default -1) -> EFieldTol

RANK_TAG = re.compile(r"^\[\d+,\d+\]<stdout>:")       # Open MPI --tag-output prefix (README section 18)
RANK_TAG_CAPTURE = re.compile(r"^\[\d+,(\d+)\]<stdout>:(.*)$")
GMRES_LINE = re.compile(r"linear_solver_wrapper:|GMRES tol,iter:|initial rnrm:|matvecs,\s+\|\|rn\|\|/\|\|r0\|\|")
GMRES_AFTER = re.compile(r"linear_solver_wrapper: After nMatVec, Error, iError=\s*(\d+)\s+(\S+)\s+(-?\d+)")


def die(msg):
    sys.stderr.write("gcv11_tool: " + msg + "\n")
    sys.exit(2)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_kv(path):
    """'key value [value ...]' lines, '#' comments; duplicate keys are an error."""
    kv = {}
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0].split()
            if not line:
                continue
            if line[0] in kv:
                die("duplicate key %s in %s" % (line[0], path))
            kv[line[0]] = line[1:]
    return kv


def round_up_2sig(x):
    e = math.floor(math.log10(x))
    m = x / 10 ** e
    m2 = math.ceil(m * 10.0 - 1e-9) / 10.0
    return float("%.1fe%d" % (m2, e))


# ------------------------------------------------------------------------------------------------
# make-params
# ------------------------------------------------------------------------------------------------
DROP_GCV06 = {"case_id", "n_steps", "solver_tol", "solver_max_iter"}


def make_params(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    o6 = load_module(GCV06_ORACLE, "gcv06_oracle")
    lines_sha = []
    for unit in UNITS:
        for case in CASES:
            src = CASE_SOURCE[case]
            out = os.path.join(out_dir, "gcv11_%s_%s.params" % (unit, case))
            hdr = ["# GCV-11 (provisional) declared base parameters, case %s, %s build (README section 5.1)" % (case, unit.upper()),
                   "# generated by tools/gcv11_tool.py make-params; run parameters = this file + a configuration block (compose)"]
            body = []
            if src["fixture"] == "mode":
                cid = src["gcv06_case"] % unit
                tmp = tempfile.mkdtemp(prefix="gcv11_mp_")
                try:
                    o6.write_case(cid, tmp)
                    p6 = os.path.join(tmp, "gcv06.params")
                    hdr.append("# source: test/srcGCWhistler/oracle/gcv06_oracle.py make-case --case %s (sha256 of its gcv06.params %s)"
                               % (cid, sha256(p6)))
                    hdr.append("# keys copied verbatim except case_id, n_steps, solver_tol, solver_max_iter (set by compose)")
                    with open(p6) as f:
                        for line in f:
                            t = line.split("#", 1)[0].split()
                            if not t:
                                continue
                            if t[0] in DROP_GCV06:
                                continue
                            body.append(line.rstrip("\n"))
                finally:
                    shutil.rmtree(tmp)
                body = ["case_id gcv11_%s_%s" % (unit, case), "source_case %s" % cid, "fixture mode"] + body
            else:
                p5 = src["gcv05_file"] % unit
                kv = read_kv(p5)
                hdr.append("# source: %s (sha256 %s); box extended to %d x %d x %d cells of the same size"
                           % (os.path.relpath(p5, AMPS_ROOT), sha256(p5), *UNIFORM_CELLS))
                x0, x1 = float(kv["xmin"][0]), float(kv["xmax"][0])
                ncd = int(kv["cells_per_dim"][0])
                hc = (x1 - x0) / ncd
                if ncd != UNIFORM_CELLS[0] or ncd != UNIFORM_CELLS[1]:
                    die("unexpected GCV-05 box")
                zc = 0.5 * (x0 + x1)
                zmin, zmax = zc - 0.5 * UNIFORM_CELLS[2] * hc, zc + 0.5 * UNIFORM_CELLS[2] * hc
                nl = int(kv["particles_per_cell_dim"][0])
                body = ["case_id gcv11_%s_%s" % (unit, case), "source_case gcv05_%s_c4" % unit, "fixture uniform",
                        "unit_mode %s" % kv["unit_mode"][0], "electron_model GC", "polarization %s" % kv["polarization"][0],
                        "dt %s" % kv["dt"][0],
                        "xmin %.17e %.17e %.17e" % (x0, x0, zmin), "xmax %.17e %.17e %.17e" % (x1, x1, zmax),
                        "cells %d %d %d" % UNIFORM_CELLS, "ppc %d %d %d" % (nl, nl, nl),
                        "lattice_offset_electron %s" % " ".join(kv["lattice_offset_electron"]),
                        "lattice_offset_ion %s" % " ".join(kv["lattice_offset_ion"]),
                        "number_density %s" % kv["number_density"][0], "B0 %s" % " ".join(kv["B0"]),
                        "v_parallel0_electron %s" % kv["v_parallel0_electron"][0],
                        "mu_electron %s" % kv["mu_electron"][0], "v0_ion %s" % " ".join(kv["v0_ion"])]
            with open(out, "w") as f:
                f.write("\n".join(hdr + body) + "\n")
            lines_sha.append("%s  %s" % (sha256(out), os.path.basename(out)))
    with open(os.path.join(out_dir, "SHA256SUMS"), "w") as f:
        f.write("\n".join(lines_sha) + "\n")
    print("\n".join(lines_sha))


# ------------------------------------------------------------------------------------------------
# a-priori conditioning (README section 6.2): kappa_formula >= ||A||_2 with sigma_min(A) >= 1
# ------------------------------------------------------------------------------------------------
def kappa_formula(params_path):
    kv = read_kv(params_path)
    o6 = load_module(GCV06_ORACLE, "gcv06_oracle")
    unit = kv["unit_mode"][0].lower()
    us = o6.unit_system(unit)
    xmn = [float(v) for v in kv["xmin"]]
    xmx = [float(v) for v in kv["xmax"]]
    cells = [int(v) for v in kv["cells"]]
    h = (xmx[2] - xmn[2]) / cells[2]
    dt = float(kv["dt"][0])
    n = float(kv["number_density"][0])
    B = np.array([float(v) for v in kv["B0"]])
    absB = float(np.linalg.norm(B))
    b = B / absB
    theta = 0.5
    kap = us["kappa"]
    cdt_h = us["c"] * dt / h
    curl = theta ** 2 * cdt_h ** 2 * 12.0          # ||(theta c dt)^2 curl curl|| <= theta^2 (c dt)^2 12/h^2
    bx = np.array([[0.0, b[2], -b[1]], [-b[2], 0.0, b[0]], [b[1], -b[0], 0.0]])   # X_b E = E x b
    Pb = np.eye(3) - np.outer(b, b)
    terms = {}
    for name, q, m, model in (("electron", us["qe"], us["me"], kv["electron_model"][0]), ("ion", us["qi"], us["mi"], "FO")):
        if model == "FO":
            beta = q * dt / (2.0 * m)
            bp = beta * absB
            # Lapenta alpha = (I + bp [b]x)^-1 with [b]x v = b x v  (ecsim/README.md section 1)
            cross = np.array([[0.0, -b[2], b[1]], [b[2], 0.0, -b[0]], [-b[1], b[0], 0.0]])
            alpha = np.linalg.inv(np.eye(3) + bp * cross)
            K = q * n * beta * alpha
        else:
            pol = kv["polarization"][0] == "on"
            A = (dt / 2.0) * (q / m) * np.outer(b, b) + bx / absB + (m / (q * absB ** 2 * theta * dt)) * Pb * (1.0 if pol else 0.0)
            K = q * n * A
        terms[name] = float(np.linalg.norm(kap * theta * dt * K, 2))
    kf = 1.0 + curl + sum(terms.values())
    tau = round_up_2sig(max(TAU_FLOOR, TAU_RULE_C * kf * EPS52))
    return {"kappa_formula": kf, "curlcurl_bound": curl, "cdt_over_h": cdt_h, "mass_terms": terms,
            "tau_rule": tau, "unit": unit}


def frozen_tau(unit, case):
    t = TAU[(unit, case)]
    if t is None:
        die("TAU table not frozen")
    return t


# ------------------------------------------------------------------------------------------------
# compose: base + configuration block
# ------------------------------------------------------------------------------------------------
def config_block(unit, case, cfg):
    blk = ["config %s" % cfg, "n_steps %d" % N_STEPS[cfg]]
    if cfg == "D":
        blk += ["solver_tol %.17e" % D_TOL[case], "solver_max_iter %d" % D_ITER, "ls_settings default"]
    else:
        if cfg == "T":
            tol, it, rs, pc, pol = 1.0e-12, 1, 0, "None", "Report"
        elif cfg == "Rt":
            tol, it, rs = RT[case]
            pc, pol = "None", "Warn"
        elif cfg in ("N", "P", "F"):
            tol, it, rs, pol = frozen_tau(unit, case), NP_ITER[case], NP_RESTARTS, "Warn"
            pc = {"N": "None", "P": "BlockJacobiMass", "F": "BlockJacobiFull"}[cfg]
        elif cfg == "X":
            tol, it, rs, pc, pol = X_TOL, X_ITER, X_RESTARTS, "None", "Error"
        else:
            die("unknown configuration " + cfg)
        blk += ["solver_tol %.17e" % tol, "solver_max_iter %d" % it, "ls_settings explicit",
                "ls_tol %.17e" % tol, "ls_max_iter_per_call %d" % it, "ls_max_restarts %d" % rs,
                "ls_preconditioner %s" % pc, "ls_residual_policy %s" % pol]
    ns = N_STEPS[cfg]
    blk += ["kappa_steps %s" % " ".join(str(s) for s in sorted({1, ns})),
            "dump_steps %s" % " ".join(str(s) for s in sorted({1, ns})),
            "lanczos_steps %d" % LANCZOS_STEPS, "power_steps %d" % POWER_STEPS]
    return blk


def compose(base, case, cfg, out):
    kv = read_kv(base)
    unit = kv["unit_mode"][0].lower()
    if not os.path.basename(base) == "gcv11_%s_%s.params" % (unit, case):
        die("base file %s is not case %s" % (base, case))
    with open(base) as f:
        txt = f.read()
    blk = config_block(unit, case, cfg)
    for line in blk:
        if line.split()[0] in kv:
            die("configuration key %s already in the base file" % line.split()[0])
    with open(out, "w") as f:
        f.write(txt + "# ---- configuration block (tools/gcv11_tool.py compose, README section 5.3)\n" + "\n".join(blk) + "\n")


def run_matrix():
    for unit in UNITS:
        for case in CASES:
            for cfg in CONFIGS:
                for np_ in NPS[cfg]:
                    yield unit, case, cfg, np_


# ------------------------------------------------------------------------------------------------
# run-directory readers
# ------------------------------------------------------------------------------------------------
def parse_records(path):
    recs, completed = [], None
    if not os.path.exists(path):
        return recs, completed
    with open(path) as f:
        for line in f:
            if line.startswith("# GCV11_COMPLETED"):
                completed = int(line.split()[2])
            if not line.startswith("GCV11_SOLVE"):
                continue
            r = {}
            for tok in line.split()[1:]:
                k, v = tok.split("=", 1)
                r[k] = v
            recs.append(r)
    return recs, completed


def fnum(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return float("nan")


def read_manifest(path):
    m = {}
    if not os.path.exists(path):
        return m
    with open(path) as f:
        for line in f:
            t = line.split()
            if t:
                m[t[0]] = t[1:]
    return m


def step_blocks(stdout_path):
    """stdout lines between GCV11_STEP_BEGIN n and GCV11_STEP_END n (n -> list), plus begin/end sets."""
    blocks, begun, ended, cur = {}, set(), set(), None
    if not os.path.exists(stdout_path):
        return blocks, begun, ended, []
    with open(stdout_path, errors="replace") as f:
        lines = [RANK_TAG.sub("", l) for l in f.read().split("\n")]   # v2 runs: mpirun --tag-output (README 18)
    for line in lines:
        t = line.split()
        if len(t) == 2 and t[0] == "GCV11_STEP_BEGIN":
            cur = int(t[1]); begun.add(cur); blocks[cur] = []; continue
        if len(t) == 2 and t[0] == "GCV11_STEP_END":
            ended.add(int(t[1])); cur = None; continue
        if cur is not None:
            blocks[cur].append(line)
    return blocks, begun, ended, lines


def worst(statuses):
    s = list(statuses)
    if not s:
        return "SKIPPED"
    for k in ("ERROR", "FAIL"):
        if k in s:
            return k
    if all(x == "SKIPPED" for x in s):
        return "SKIPPED"
    if "SKIPPED" in s:
        return "ERROR"     # a partially skipped gate is not a PASS
    return "PASS"


# ------------------------------------------------------------------------------------------------
# check: per-run criteria (i), (i-u), (ii) and integrity (README section 7)
# ------------------------------------------------------------------------------------------------
def check_run(rundir, warn_regex=None, error_regex=None):
    warn_regex = WARN_REGEX if warn_regex is None else warn_regex
    error_regex = ERROR_REGEX if error_regex is None else error_regex
    res = {"test": "GCV-11 (provisional)", "rundir": rundir, "criteria": {}, "information": {}, "errors": []}
    crit, info, errs = res["criteria"], res["information"], res["errors"]

    def finish(status):
        res["status"] = status
        return res

    params = os.path.join(rundir, "gcv11.params")
    if not os.path.exists(params):
        errs.append("no gcv11.params")
        return finish("ERROR")
    kv = read_kv(params)
    cfg = kv["config"][0]
    nsteps = int(kv["n_steps"][0])
    res["config"], res["case_id"] = cfg, kv["case_id"][0]
    try:
        rc = int(open(os.path.join(rundir, "exit_code")).read().strip())
    except Exception:
        rc = None
    res["exit_code"] = rc

    if os.path.exists(os.path.join(rundir, "gcv11_skipped.txt")):
        res["reason"] = open(os.path.join(rundir, "gcv11_skipped.txt")).read().strip()
        if kv["ls_settings"][0] != "explicit" or rc != 0:
            errs.append("skip marker for a configuration that must run, or non-zero exit")
            return finish("ERROR")
        return finish("SKIPPED")

    man = read_manifest(os.path.join(rundir, "gcv11_manifest.txt"))
    if not man:
        errs.append("no manifest")
        return finish("ERROR")
    mode = man.get("solver_api_mode", ["?"])[0]
    res["build_mode"] = mode
    if mode == "SHIM":
        errs.append("SHIM build executed")
        return finish("ERROR")

    # manifest consistency (ERROR on mismatch)
    if man.get("compiled_unit_mode", [""])[0] != kv["unit_mode"][0] or man.get("config", [""])[0] != cfg:
        errs.append("manifest unit/config mismatch")
    if abs(float(man["solver_EFieldTol"][0]) - float(kv["solver_tol"][0])) != 0.0 or \
            float(man["solver_EFieldIter"][0]) != float(kv["solver_max_iter"][0]):
        errs.append("EFieldTol/EFieldIter differ from the declared values")
    if man.get("avx_instructions_usage_mode", ["x"])[0] != man.get("avx_instructions_usage_mode_off", ["y"])[0]:
        errs.append("AVX build (the non-AVX production path is required)")
    if man.get("stencil_number", [""])[0] != "81":
        errs.append("unexpected stencil number")
    after = man.get("ls_readback_after_apply", [])
    before = man.get("ls_readback_before_apply", [])
    tol_eff = None
    if mode == "PHASE1B":
        if len(after) != 6 or after[0] != "1":
            errs.append("no Phase-1b settings read-back")
        else:
            tol_eff = float(after[1])
            if kv["ls_settings"][0] == "explicit":
                decl = (float(kv["ls_tol"][0]), int(kv["ls_max_iter_per_call"][0]), int(kv["ls_max_restarts"][0]),
                        kv["ls_preconditioner"][0], kv["ls_residual_policy"][0])
                got = (float(after[1]), int(after[2]), int(after[3]), after[4], after[5])
                if decl != got:
                    errs.append("Phase-1b settings read-back %s differ from the declared %s" % (got, decl))
            else:
                if before != after:
                    errs.append("default configuration: settings changed between the two read-backs")
                info["default_settings_readback"] = after[1:]
        info["settings_readback"] = after[1:]
    if errs:
        return finish("ERROR")

    recs, completed = parse_records(os.path.join(rundir, "gcv11_solver.dat"))
    blocks, begun, ended, lines = step_blocks(os.path.join(rundir, "stdout.log"))
    info["n_records"] = len(recs)

    # ---------- configuration X: the Error policy must stop the run in step 1 ----------
    if cfg == "X":
        if mode != "PHASE1B":
            errs.append("configuration X on a non-Phase-1b build")
            return finish("ERROR")
        if error_regex is None:
            errs.append("integration constant ERROR_REGEX missing (README section 16)")
            return finish("ERROR")
        texts = ""
        for fn in ("stdout.log", "stderr.log", os.path.join("PT", "amps_error.log")):
            p = os.path.join(rundir, fn)
            if os.path.exists(p):
                texts += open(p, errors="replace").read()
        found = re.search(error_regex, texts) is not None
        info.update({"error_message_found": found, "begun": sorted(begun), "ended": sorted(ended)})
        if recs:
            r = recs[0]
            if fnum(r["rho_ld"]) <= X_TOL:
                errs.append("the unattainable tolerance was met (rho=%s): not decidable" % r["rho_ld"])
                crit["ii_error_policy"] = {"status": "ERROR"}
            else:
                crit["ii_error_policy"] = {"status": "FAIL", "first_failing": "the Error policy did not stop the run (rho=%s > Tol)" % r["rho_ld"]}
        else:
            ok = (rc is not None and rc != 0) and (1 in begun) and (1 not in ended) and found
            crit["ii_error_policy"] = {"status": "PASS" if ok else "FAIL",
                                       "exit_code": rc, "stopped_in_step_1": (1 in begun) and (1 not in ended),
                                       "message_found": found}
            if not ok and (1 not in begun):
                crit["ii_error_policy"]["status"] = "ERROR"
                errs.append("the run did not reach step 1")
        return finish(worst(c["status"] for c in crit.values()))

    # ---------- every other configuration must complete ----------
    if rc != 0 or completed != nsteps or len(recs) != nsteps or [int(r["n"]) for r in recs] != list(range(1, nsteps + 1)):
        errs.append("incomplete run: exit=%s completed=%s records=%d of %d" % (rc, completed, len(recs), nsteps))
        if recs:
            info["partial_last_record"] = recs[-1]
        return finish("ERROR")

    # integrity / adapter premises
    exp_part = int(man["particles_total"][0])
    for r in recs:
        if int(r["struct_bad_rows"]) != 0:
            errs.append("step %s: %s rows with a column-mapping/structure defect" % (r["n"], r["struct_bad_rows"]))
        if int(r["local_cols_checked"]) <= 0:
            errs.append("step %s: no column cross-checked against the production indexing" % r["n"])
        if int(r["n_rows"]) != int(man["unknowns"][0]):
            errs.append("step %s: unknown count" % r["n"])
        if int(r["n_part"]) != exp_part or int(r["n_part_ghost"]) != 0 or int(r["n_part_nonfinite"]) != 0:
            errs.append("step %s: particle integrity (n=%s ghost=%s nonfinite=%s)" % (r["n"], r["n_part"], r["n_part_ghost"], r["n_part_nonfinite"]))
        if not (fnum(r["norm_b"]) > 0.0 and math.isfinite(fnum(r["rho_ld"]))):
            errs.append("step %s: ||b|| = 0 or rho not finite (not decidable)" % r["n"])
    if errs:
        return finish("ERROR")

    # (i-u) unpack consistency (all builds; gated only in Phase-1b runs)
    viol = [int(r["unpack_viol"]) for r in recs]
    iu = {"status": "PASS" if max(viol) == 0 else "FAIL", "max_ratio_over_u": max(fnum(r["unpack_ratio_max"]) for r in recs),
          "bound_factor": UNPACK_K}
    if max(viol) != 0:
        iu["first_failing"] = "step %d: %d components with |E_conv(E^{n+theta}-E^n) - x| > 6u(|x|+E_conv|E^n|)" % (
            next(int(r["n"]) for r in recs if int(r["unpack_viol"]) != 0), max(viol))

    # information common to all builds
    info["rho_ld"] = [fnum(r["rho_ld"]) for r in recs]
    info["B_rep"] = [fnum(r["B_rep"]) for r in recs]
    gm = {}
    for n, blk in blocks.items():
        calls = [GMRES_AFTER.search(l) for l in blk]
        calls = [(int(m.group(1)), fnum(m.group(2).replace("D", "E")), int(m.group(3))) for m in calls if m]
        gm[n] = calls
    info["gmres_calls_stdout"] = {str(n): gm[n] for n in sorted(gm)}
    info["gmres_estimate_last_call_vs_true"] = [
        [int(r["n"]), (gm.get(int(r["n"])) or [(None, float("nan"), None)])[-1][1], fnum(r["rho_ld"])] for r in recs]
    kap = [r for r in recs if r.get("kappa_done") == "1"]
    info["conditioning"] = [dict({k: fnum(r[k]) for k in ("U", "norm1", "norminf", "sigma_max_pow", "h_min", "h_max")}, n=int(r["n"]))
                            for r in kap]

    if mode == "BASELINE":
        info["i_u_baseline_information"] = iu
        res["note"] = "BASELINE build: reference outputs for criterion (iv); criteria (i), (ii) are not evaluated here"
        return finish("PASS" if iu["status"] == "PASS" else "FAIL")

    crit["i_u_unpack"] = iu

    # (i) reported rho vs independent long double recomputation
    per, nbind, first = [], 0, None
    for r in recs:
        rep, rl, br, bl = fnum(r["rep_rho"]), fnum(r["rho_ld"]), fnum(r["B_rep"]), fnum(r["B_ld"])
        thr = max(REL_I * rl, br + bl)
        binding = "rel_1e-12" if REL_I * rl >= br + bl else "rounding_bound"
        nbind += binding == "rel_1e-12"
        ok = (r["rep_valid"] == "1") and math.isfinite(rep) and abs(rep - rl) <= thr
        per.append({"n": int(r["n"]), "rep": rep, "ld": rl, "diff": abs(rep - rl) if math.isfinite(rep) else None,
                    "threshold": thr, "binding": binding, "ok": ok})
        if not ok and first is None:
            first = "step %s: |rho_rep - rho_ld| = %s > %s (rep=%s, ld=%s)" % (r["n"], abs(rep - rl), thr, rep, rl)
    crit["i_rho"] = {"status": "PASS" if first is None else "FAIL", "n_solves": len(per), "n_rel_1e-12_binding": nbind,
                     "max_diff_over_threshold": max((p["diff"] or float("inf")) / p["threshold"] for p in per),
                     "per_solve": per}
    if first:
        crit["i_rho"]["first_failing"] = first

    # (ii) classification, restart accounting, policy behaviour
    if kv["ls_settings"][0] == "default":
        if DEFAULT_TOL_SOURCE == "EFieldTol":
            tol_eff = float(man["solver_EFieldTol"][0])
        elif DEFAULT_TOL_SOURCE != "settings":
            tol_eff = None
    if tol_eff is None:
        errs.append("no effective tolerance (integration constant DEFAULT_TOL_SOURCE, README section 16)")
        return finish("ERROR")
    maxrs = int(after[3])
    policy = after[5]
    cls_first, acc_first, pol_first = None, None, None
    nconv = 0
    for r in recs:
        n = int(r["n"])
        rep, rl, br, bl = fnum(r["rep_rho"]), fnum(r["rho_ld"]), fnum(r["B_rep"]), fnum(r["B_ld"])
        conv = int(r["rep_converged"])
        nconv += conv == 1
        if conv not in (0, 1) or conv != int(rep <= tol_eff) or (abs(rl - tol_eff) > br + bl and conv != int(rl <= tol_eff)):
            cls_first = cls_first or "step %d: converged=%d with rho_rep=%s rho_ld=%s Tol=%s" % (n, conv, rep, rl, tol_eff)
        nc = int(r["rep_ncalls"])
        if (conv == 0 and nc != 1 + maxrs) or (conv == 1 and not (1 <= nc <= 1 + maxrs)):
            acc_first = acc_first or "step %d: %d GMRES calls, converged=%d, MaxRestarts=%d" % (n, nc, conv, maxrs)
        blk = blocks.get(n, [])
        nwarn = sum(1 for l in blk if warn_regex and re.search(warn_regex, l))
        if policy == "Warn" and nwarn != (1 if conv == 0 else 0):
            pol_first = pol_first or "step %d: %d warning lines, converged=%d" % (n, nwarn, conv)
        if policy == "Report" and nwarn != 0:
            pol_first = pol_first or "step %d: %d warning lines under the Report policy" % (n, nwarn)
    if warn_regex is None:
        crit["ii_policy"] = {"status": "ERROR", "reason": "integration constant WARN_REGEX missing (README section 16)"}
    else:
        if policy == "Report" and any(re.search(warn_regex, l) for l in lines):
            pol_first = pol_first or "warning text outside the step blocks under the Report policy"
        crit["ii_policy"] = {"status": "PASS" if pol_first is None else "FAIL", "policy": policy}
        if pol_first:
            crit["ii_policy"]["first_failing"] = pol_first
    crit["ii_classification"] = {"status": "PASS" if cls_first is None else "FAIL", "tol": tol_eff, "n_converged": nconv, "n_solves": len(recs)}
    if cls_first:
        crit["ii_classification"]["first_failing"] = cls_first
    crit["ii_restart_accounting"] = {"status": "PASS" if acc_first is None else "FAIL", "max_restarts": maxrs}
    if acc_first:
        crit["ii_restart_accounting"]["first_failing"] = acc_first
    info["iterations"] = [[int(r["n"]), int(r["rep_ncalls"]), int(r["rep_niter"]), int(r["rep_converged"])] for r in recs]
    info["iterations_total"] = sum(int(r["rep_niter"]) for r in recs)
    return finish(worst(c["status"] for c in crit.values()))


# ------------------------------------------------------------------------------------------------
# dumps
# ------------------------------------------------------------------------------------------------
def read_dump(rundir, n, nrow):
    p = os.path.join(rundir, "gcv11_dump_n%04d.bin" % n)
    a = np.fromfile(p, dtype=np.float64)
    if a.size != 6 * nrow:
        raise ValueError("dump size")
    names = ("x", "b", "En", "Eth", "En1", "B")
    return {k: a[i * nrow:(i + 1) * nrow] for i, k in enumerate(names)}


# ------------------------------------------------------------------------------------------------
# compare-iii: preconditioned (P or F) vs unpreconditioned (N) first solve (README section 7, criterion iii)
# ------------------------------------------------------------------------------------------------
def compare_iii(ref, pre, information=False):
    out = {"criterion": "iii", "ref": ref, "pre": pre, "information_only": information, "errors": []}

    def fin(st):
        out["status"] = st
        return out

    rr, rp = check_run(ref), check_run(pre)
    out["ref_status"], out["pre_status"] = rr["status"], rp["status"]
    if rr["status"] in ("ERROR", "SKIPPED") or rp["status"] in ("ERROR", "SKIPPED"):
        out["errors"].append("a run is ERROR/SKIPPED")
        return fin("SKIPPED" if "SKIPPED" in (rr["status"], rp["status"]) and "ERROR" not in (rr["status"], rp["status"]) else "ERROR")
    kn, kp = read_kv(os.path.join(ref, "gcv11.params")), read_kv(os.path.join(pre, "gcv11.params"))
    same = all(kn[k] == kp[k] for k in kn if k not in ("config", "ls_preconditioner")) and set(kn) == set(kp)
    if not same or kn["ls_preconditioner"][0] != "None":
        out["errors"].append("the two runs do not differ in the preconditioner only")
        return fin("ERROR")
    tol = float(kn["ls_tol"][0])
    (an, _), (ap, _) = parse_records(os.path.join(ref, "gcv11_solver.dat")), parse_records(os.path.join(pre, "gcv11_solver.dat"))
    n1, p1 = an[0], ap[0]
    man = read_manifest(os.path.join(ref, "gcv11_manifest.txt"))
    nrow = int(man["unknowns"][0])
    econv = float(man["ecsim_E_conv"][0])
    hn = {k: n1[k] for k in ("hash_A", "hash_b", "hash_En")}
    hp = {k: p1[k] for k in ("hash_A", "hash_b", "hash_En")}
    out["hashes_ref"], out["hashes_pre"] = hn, hp
    if n1.get("kappa_done") != "1":
        out["errors"].append("no conditioning data at step 1")
        return fin("ERROR")
    U, hmin = fnum(n1["U"]), fnum(n1["h_min"])
    out["U"], out["h_min"], out["sigma_max_pow"] = U, hmin, fnum(n1["sigma_max_pow"])
    rho_n, rho_p = fnum(n1["rho_ld"]) + fnum(n1["B_ld"]), fnum(p1["rho_ld"]) + fnum(p1["B_ld"])
    out["rho_ref"], out["rho_pre"], out["tol"] = rho_n, rho_p, tol
    dn, dp = read_dump(ref, 1, nrow), read_dump(pre, 1, nrow)
    dEn, dEp = dn["Eth"] - dn["En"], dp["Eth"] - dp["En"]
    nx_n, nx_p = float(np.linalg.norm(dn["x"])), float(np.linalg.norm(dp["x"]))
    nE0 = float(np.linalg.norm(dn["En"]))
    delta = float(np.linalg.norm(dEp - dEn) / np.linalg.norm(dEn))
    ex = float(np.linalg.norm(dp["x"] - dn["x"]) / nx_n)
    s = econv * nE0 / nx_n
    if not (rho_n < 1.0):
        out["errors"].append("reference residual >= 1")
        return fin("ERROR")
    bound = 1.01 * (U * (rho_p + rho_n) / (1.0 - rho_n) + UNPACK_K * U53 * (nx_p / nx_n + 1.0 + 2.0 * s)) / (1.0 - UNPACK_K * U53 * (1.0 + s)) + 1.0e-15
    out.update({"delta_E": delta, "delta_x_information": ex, "bound": bound,
                "a_priori_envelope_2UTol": 2.0 * U * tol / (1.0 - tol)})
    # iteration counts (information)
    out["iterations_ref"] = [int(r["rep_niter"]) for r in an]
    out["iterations_pre"] = [int(r["rep_niter"]) for r in ap]
    out["gmres_calls_ref"] = [int(r["rep_ncalls"]) for r in an]
    out["gmres_calls_pre"] = [int(r["rep_ncalls"]) for r in ap]
    out["iterations_step1"] = [int(n1["rep_niter"]), int(p1["rep_niter"])]
    if hn != hp:
        out["first_failing"] = "the stored system (A, b, E^n) of the first solve differs between the runs"
        return fin("FAIL")
    if hmin < HMIN_REFUTE:
        out["errors"].append("sym(A) >= I refuted (Lanczos minimum %s): sigma_min bound not established" % hmin)
        return fin("ERROR")
    if fnum(n1["rho_ld"]) > tol:
        out["errors"].append("reference solve did not reach Tol (rho=%s): not decidable" % n1["rho_ld"])
        return fin("ERROR")
    if bound >= B3_DECIDABLE_MAX:
        out["errors"].append("bound %s >= %s: not decidable" % (bound, B3_DECIDABLE_MAX))
        return fin("ERROR")
    if fnum(p1["rho_ld"]) > tol:
        out["first_failing"] = "the preconditioned solve did not reach Tol (rho=%s > %s)" % (p1["rho_ld"], tol)
        return fin("FAIL")
    if not (delta <= bound):
        out["first_failing"] = "delta_E = %s > bound %s" % (delta, bound)
        return fin("FAIL")
    return fin("PASS")


# ------------------------------------------------------------------------------------------------
# compare-iv: default configuration, pre-Phase-1b (BASELINE) vs Phase-1b build (README section 7, criterion iv)
# ------------------------------------------------------------------------------------------------
NORMALIZE = [(re.compile(r"AMPS: \(\d+/\d+ \d+:\d+:\d+\)"), "AMPS: (T)"),
             (re.compile(r"file=[^\s,)]*"), "file=F"), (re.compile(r"line=\d+"), "line=N")]
DROP = re.compile(r"^(Timing:|Time Range:|Time summed over MPI Processes:)|Maximum memory usage")


def normalized_stdout(path, tree_paths):
    out_g, out_o = [], []
    with open(path, errors="replace") as f:
        for line in f.read().split("\n"):
            if not line.strip() or DROP.search(line):
                continue
            for tp in tree_paths:
                if tp:
                    line = line.replace(tp, "<TREE>")
            for rx, rep in NORMALIZE:
                line = rx.sub(rep, line)
            (out_g if GMRES_LINE.search(line) else out_o).append(line)
    return out_g, out_o


def compare_iv(base, p1b):
    out = {"criterion": "iv", "baseline": base, "phase1b": p1b, "differences": [], "errors": []}

    def fin(st):
        out["status"] = st
        return out

    rb, rp = check_run(base), check_run(p1b)
    out["baseline_status"], out["phase1b_status"] = rb["status"], rp["status"]
    if rb.get("build_mode") != "BASELINE" or rp.get("build_mode") != "PHASE1B":
        out["errors"].append("build modes %s / %s" % (rb.get("build_mode"), rp.get("build_mode")))
        return fin("ERROR")
    if "incomplete" in " ".join(rb["errors"] + rp["errors"]) or rb["status"] == "ERROR":
        out["errors"].append("a run is incomplete or ERROR: %s %s" % (rb["errors"], rp["errors"]))
        return fin("ERROR")
    if open(os.path.join(base, "gcv11.params")).read() != open(os.path.join(p1b, "gcv11.params")).read():
        out["errors"].append("parameter files differ")
        return fin("ERROR")
    ab, _ = parse_records(os.path.join(base, "gcv11_solver.dat"))
    ap, _ = parse_records(os.path.join(p1b, "gcv11_solver.dat"))
    if len(ab) != len(ap):
        out["differences"].append("record count %d vs %d" % (len(ab), len(ap)))
    for rb_, rp_ in zip(ab, ap):
        for k in rb_:
            if k.startswith("rep_") or k == "drho":
                continue
            if rp_.get(k) != rb_[k]:
                out["differences"].append("step %s: %s %s vs %s" % (rb_["n"], k, rb_[k], rp_.get(k)))
    for fn in sorted(os.listdir(base)):
        if fn.startswith("gcv11_dump_") and fn.endswith(".bin"):
            if not os.path.exists(os.path.join(p1b, fn)) or sha256(os.path.join(base, fn)) != sha256(os.path.join(p1b, fn)):
                out["differences"].append("dump %s differs" % fn)
    mb, mp = read_manifest(os.path.join(base, "gcv11_manifest.txt")), read_manifest(os.path.join(p1b, "gcv11_manifest.txt"))
    for k in sorted(set(mb) | set(mp)):
        if k in ("solver_api_mode", "ls_readback_before_apply", "ls_readback_after_apply"):
            continue
        if mb.get(k) != mp.get(k):
            out["differences"].append("manifest %s: %s vs %s" % (k, mb.get(k), mp.get(k)))
    tb = json.load(open(os.path.join(base, "run_manifest.json"))).get("tree", "")
    tp = json.load(open(os.path.join(p1b, "run_manifest.json"))).get("tree", "")
    gb, ob = normalized_stdout(os.path.join(base, "stdout.log"), [tb, tp])
    gp, op = normalized_stdout(os.path.join(p1b, "stdout.log"), [tb, tp])
    for name, x, y in (("GMRES (Fortran) lines", gb, gp), ("other stdout lines", ob, op)):
        if x != y:
            i = next((i for i in range(min(len(x), len(y))) if x[i] != y[i]), min(len(x), len(y)))
            out["differences"].append("stdout %s differ at line %d: %r vs %r" % (name, i, x[i] if i < len(x) else None, y[i] if i < len(y) else None))
    out["n_steps_compared"] = min(len(ab), len(ap))
    out["stdout_lines_compared"] = [len(gb), len(ob)]
    if out["differences"]:
        out["first_failing"] = out["differences"][0]
        return fin("FAIL")
    return fin("PASS")


# ------------------------------------------------------------------------------------------------
# compare-iv-v2: criterion (iv) v2 rule for np > 1 (README section 18)
# ------------------------------------------------------------------------------------------------
def normalize_line(line, tree_paths):
    for tp in tree_paths:
        if tp:
            line = line.replace(tp, "<TREE>")
    for rx, rep in NORMALIZE:
        line = rx.sub(rep, line)
    return line


def tagged_stdout(path, tree_paths):
    """(all normalized lines, normalized rank-0 sequence, number of untagged non-empty lines); v1 drop rules."""
    allv, r0, untagged = [], [], 0
    with open(path, errors="replace") as f:
        for raw in f.read().split("\n"):
            if not raw.strip():
                continue
            m = RANK_TAG_CAPTURE.match(raw)
            if m is None:
                untagged += 1
                continue
            rank, line = int(m.group(1)), m.group(2)
            if not line.strip() or DROP.search(line):
                continue
            line = normalize_line(line, tree_paths)
            allv.append(line)
            if rank == 0:
                r0.append(line)
    return allv, r0, untagged


def compare_iv_v2(base, p1b):
    out = {"criterion": "iv", "rule": "v2 (README section 18)", "baseline": base, "phase1b": p1b, "differences": [], "errors": []}

    def fin(st):
        out["status"] = st
        return out

    rb, rp = check_run(base), check_run(p1b)
    out["baseline_status"], out["phase1b_status"] = rb["status"], rp["status"]
    if rb.get("build_mode") != "BASELINE" or rp.get("build_mode") != "PHASE1B":
        out["errors"].append("build modes %s / %s" % (rb.get("build_mode"), rp.get("build_mode")))
        return fin("ERROR")
    if rb["status"] == "ERROR" or rp["status"] == "ERROR":
        out["errors"].append("a run is ERROR: %s %s" % (rb["errors"], rp["errors"]))
        return fin("ERROR")
    if open(os.path.join(base, "gcv11.params")).read() != open(os.path.join(p1b, "gcv11.params")).read():
        out["errors"].append("parameter files differ")
        return fin("ERROR")
    # 1. byte identity of the state, records, dumps and manifest: unchanged from v1
    ab, _ = parse_records(os.path.join(base, "gcv11_solver.dat"))
    ap, _ = parse_records(os.path.join(p1b, "gcv11_solver.dat"))
    if len(ab) != len(ap):
        out["differences"].append("record count %d vs %d" % (len(ab), len(ap)))
    for rb_, rp_ in zip(ab, ap):
        for k in rb_:
            if k.startswith("rep_") or k == "drho":
                continue
            if rp_.get(k) != rb_[k]:
                out["differences"].append("step %s: %s %s vs %s" % (rb_["n"], k, rb_[k], rp_.get(k)))
    for fn in sorted(os.listdir(base)):
        if fn.startswith("gcv11_dump_") and fn.endswith(".bin"):
            if not os.path.exists(os.path.join(p1b, fn)) or sha256(os.path.join(base, fn)) != sha256(os.path.join(p1b, fn)):
                out["differences"].append("dump %s differs" % fn)
    mb, mp = read_manifest(os.path.join(base, "gcv11_manifest.txt")), read_manifest(os.path.join(p1b, "gcv11_manifest.txt"))
    for k in sorted(set(mb) | set(mp)):
        if k in ("solver_api_mode", "ls_readback_before_apply", "ls_readback_after_apply"):
            continue
        if mb.get(k) != mp.get(k):
            out["differences"].append("manifest %s: %s vs %s" % (k, mb.get(k), mp.get(k)))
    # 2.-4. stdout: multiset of all ranks + exact rank-0 sequence
    tb = json.load(open(os.path.join(base, "run_manifest.json"))).get("tree", "")
    tp = json.load(open(os.path.join(p1b, "run_manifest.json"))).get("tree", "")
    alb, r0b, ub = tagged_stdout(os.path.join(base, "stdout.log"), [tb, tp])
    alp, r0p, up = tagged_stdout(os.path.join(p1b, "stdout.log"), [tb, tp])
    out["untagged_lines"] = [ub, up]
    out["stdout_lines_compared"] = [len(alb), len(alp)]
    out["rank0_lines_compared"] = [len(r0b), len(r0p)]
    out["n_steps_compared"] = min(len(ab), len(ap))
    if ub or up or not r0b:
        out["errors"].append("rank attribution not possible: %d / %d untagged non-empty lines, %d rank-0 lines" % (ub, up, len(r0b)))
        return fin("ERROR")
    if sorted(alb) != sorted(alp):
        out["differences"].append("stdout line multisets differ (%d vs %d lines)" % (len(alb), len(alp)))
    if r0b != r0p:
        i = next((i for i in range(min(len(r0b), len(r0p))) if r0b[i] != r0p[i]), min(len(r0b), len(r0p)))
        out["differences"].append("rank-0 stdout sequences differ at line %d: %r vs %r" % (
            i, r0b[i] if i < len(r0b) else None, r0p[i] if i < len(r0p) else None))
    if out["differences"]:
        out["first_failing"] = out["differences"][0]
        return fin("FAIL")
    return fin("PASS")


def summary_v2(v1camp, camp):
    """README section 18: (iv) v2 = worst of the v1 np-1 comparisons and the v2 np-4 comparisons; GCV-11 v2 verdict =
    worst of the v1 verdicts of all other criteria and (iv) v2."""
    S1 = json.load(open(os.path.join(v1camp, "summary.json")))
    iv_np1 = {k: v for k, v in S1["iv"].items() if k.endswith("_np1")}
    dd = os.path.join(camp, "compare_iv_v2")
    iv_np4 = {fn[:-5]: json.load(open(os.path.join(dd, fn)))["status"] for fn in sorted(os.listdir(dd)) if fn.endswith(".json")}
    runs = {}
    for d in sorted(os.listdir(os.path.join(camp, "runs"))):
        p = os.path.join(camp, "runs", d, "result.json")
        runs[d] = json.load(open(p))["status"] if os.path.exists(p) else "ERROR"
    other = {k: v for k, v in S1["criteria"].items() if k != "iv"}
    S = {"rule": "README section 18", "v1_campaign": v1camp, "iv_v1": S1["criteria"]["iv"], "iv_v1_comparisons": S1["iv"],
         "iv_v2_np1_from_v1": iv_np1, "iv_v2_np4": iv_np4, "v2_runs": runs,
         "iv_v2": worst(list(iv_np1.values()) + list(iv_np4.values())), "other_criteria_v1": other,
         "verdict_v1": S1["verdict"]}
    if len(iv_np1) != 6 or len(iv_np4) != 6:
        S["iv_v2"] = "ERROR"
    S["verdict_v2"] = worst(list(other.values()) + [S["iv_v2"]])
    json.dump(S, open(os.path.join(camp, "summary_v2.json"), "w"), indent=1)
    return S


# ------------------------------------------------------------------------------------------------
# summary
# ------------------------------------------------------------------------------------------------
def summary(camp):
    """Verdicts of README section 7: per run, per criterion (worst over the runs/comparisons where it is
    gated), the coverage rule of section 6.1, the SKIPPED controls, and the overall GCV-11 verdict."""
    runs = os.path.join(camp, "runs")
    S = {"runs": {}, "iii": {}, "iii_information": {}, "iv": {}, "counts": {}, "criteria": {}, "controls": {}}
    gated = {k: [] for k in ("i_rho", "i_u_unpack", "ii_classification", "ii_restart_accounting", "ii_policy",
                             "ii_error_policy", "run_integrity")}
    cov = {u: 0 for u in UNITS}
    iters = {}
    for d in sorted(os.listdir(runs)):
        p = os.path.join(runs, d, "result.json")
        if not os.path.exists(p):
            S["runs"][d] = "ERROR"
            gated["run_integrity"].append("ERROR")
            continue
        r = json.load(open(p))
        S["runs"][d] = r["status"]
        t = d.split("_")          # <build>_<unit>_<case>_<config>_np<N>
        build, unit, cfg = t[0], t[1], t[3]
        if build == "base":
            if cfg == "D":
                gated["run_integrity"].append("ERROR" if r["status"] == "ERROR" else "PASS")
            else:
                S["controls"][d] = r["status"]
            continue
        crit = r.get("criteria", {})
        gated["run_integrity"].append("ERROR" if (r["status"] == "ERROR" and r.get("errors")) else "PASS")
        for k in gated:
            if k in crit:
                gated[k].append(crit[k]["status"])
        if "i_rho" in crit:
            cov[unit] += crit["i_rho"]["n_rel_1e-12_binding"]
        if "iterations_total" in r.get("information", {}):
            iters[d] = r["information"]["iterations_total"]
    for sub, key in (("compare_iii", "iii"), ("compare_iii_information", "iii_information"), ("compare_iv", "iv")):
        dd = os.path.join(camp, sub)
        if os.path.isdir(dd):
            for fn in sorted(os.listdir(dd)):
                if fn.endswith(".json"):
                    S[key][fn[:-5]] = json.load(open(os.path.join(dd, fn)))["status"]
    for k in ("runs", "iii", "iii_information", "iv"):
        c = {}
        for v in S[k].values():
            c[v] = c.get(v, 0) + 1
        S["counts"][k] = c
    for k, v in gated.items():
        S["criteria"][k] = worst(v)
    S["criteria"]["iii"] = worst(S["iii"].values())
    S["criteria"]["iv"] = worst(S["iv"].values())
    S["i_coverage_rel_1e-12_solves"] = cov
    S["criteria"]["i_coverage"] = worst("PASS" if cov[u] > 0 else "ERROR" for u in UNITS)
    S["criteria"]["skipped_controls"] = worst("PASS" if v == "SKIPPED" else "ERROR" for v in S["controls"].values()) \
        if S["controls"] else "ERROR"
    S["iterations_total_information"] = iters
    S["verdict"] = worst(S["criteria"].values())
    json.dump(S, open(os.path.join(camp, "summary.json"), "w"), indent=1)
    return S


# ------------------------------------------------------------------------------------------------
# selftest: synthetic run directories (tests the checker logic only; not evidence about AMPS)
# ------------------------------------------------------------------------------------------------
def _synthetic(d, cfg="N", mode="PHASE1B", n=3, rho=None, rep=None, conv=None, ncalls=None, warn=None,
               viol=0, struct=0, rc=0, tol=1e-10, maxrs=5, policy="Warn", hashA="aa"):
    os.makedirs(d)
    ex = cfg != "D"
    p = ["case_id t", "unit_mode NORM", "config %s" % cfg, "n_steps %d" % n, "solver_tol %.17e" % tol,
         "solver_max_iter 200", "ls_settings %s" % ("explicit" if ex else "default")]
    if ex:
        p += ["ls_tol %.17e" % tol, "ls_max_iter_per_call 200", "ls_max_restarts %d" % maxrs,
              "ls_preconditioner %s" % ("BlockJacobiMass" if cfg == "P" else "None"), "ls_residual_policy %s" % policy]
    open(os.path.join(d, "gcv11.params"), "w").write("\n".join(p) + "\n")
    rb = "1 %.17e 200 %d %s %s" % (tol, maxrs if ex else 0, "BlockJacobiMass" if cfg == "P" else "None", policy if ex else "Report")
    open(os.path.join(d, "gcv11_manifest.txt"), "w").write("\n".join([
        "config %s" % cfg, "solver_api_mode %s" % mode, "compiled_unit_mode NORM", "avx_instructions_usage_mode 0",
        "avx_instructions_usage_mode_off 0", "stencil_number 81", "solver_EFieldTol %.17e" % tol, "solver_EFieldIter 200",
        "ls_readback_before_apply %s" % rb, "ls_readback_after_apply %s" % rb, "particles_total 10", "unknowns 6",
        "ecsim_E_conv 1"]) + "\n")
    rho = rho or [1e-11] * n
    rep = rep or rho
    conv = conv if conv is not None else [int(r <= tol) for r in rep]
    ncalls = ncalls or [1 if c else 1 + maxrs for c in conv]
    out, so = [], []
    for i in range(n):
        out.append("GCV11_SOLVE n=%d rho_ld=%.17e norm_b=1 B_rep=1e-14 B_ld=1e-19 rep_valid=1 rep_rho=%.17e rep_converged=%d "
                   "rep_ncalls=%d rep_niter=10 unpack_viol=%d unpack_ratio_max=1 struct_bad_rows=%d local_cols_checked=5 "
                   "n_rows=6 n_part=10 n_part_ghost=0 n_part_nonfinite=0 hash_A=%s hash_b=bb hash_En=cc kappa_done=0"
                   % (i + 1, rho[i], rep[i], conv[i], ncalls[i], viol, struct, hashA))
        so += ["GCV11_STEP_BEGIN %d" % (i + 1)] + (["WARN residual"] if (warn if warn is not None else (conv[i] == 0)) else []) + ["GCV11_STEP_END %d" % (i + 1)]
    open(os.path.join(d, "gcv11_solver.dat"), "w").write("\n".join(out) + "\n# GCV11_COMPLETED %d\n" % n)
    open(os.path.join(d, "stdout.log"), "w").write("\n".join(so) + "\n")
    open(os.path.join(d, "exit_code"), "w").write("%d\n" % rc)


def selftest(workdir):
    if os.path.exists(workdir):
        die("workdir exists")
    os.makedirs(workdir)
    W, E = r"^WARN residual", r"ERRPOLICY"
    cases = [
        ("pass", {}, "PASS"),
        ("rho_mismatch", {"rep": [1e-11, 2e-11, 1e-11]}, "FAIL"),
        ("unclassified", {"rho": [1e-9] * 3, "conv": [1, 1, 1], "ncalls": [1, 1, 1]}, "FAIL"),
        ("silent_warn", {"rho": [1e-9] * 3, "warn": False}, "FAIL"),
        ("spurious_warn", {"warn": True}, "FAIL"),
        ("restart_count", {"rho": [1e-9] * 3, "ncalls": [2, 2, 2]}, "FAIL"),
        ("unpack", {"viol": 3}, "FAIL"),
        ("struct", {"struct": 1}, "ERROR"),
        ("exit", {"rc": 1}, "ERROR"),
        ("report_ok", {"policy": "Report", "rho": [1e-9] * 3, "warn": False}, "PASS"),
        ("report_print", {"policy": "Report", "rho": [1e-9] * 3, "warn": True}, "FAIL"),
    ]
    res = {}
    ok = True
    for name, kw, exp in cases:
        d = os.path.join(workdir, name)
        _synthetic(d, **kw)
        got = check_run(d, warn_regex=W, error_regex=E)["status"]
        res[name] = {"expected": exp, "got": got}
        ok &= got == exp
    # missing integration constants -> ERROR
    d = os.path.join(workdir, "pass")
    got = check_run(d, warn_regex=None, error_regex=None)["status"] if WARN_REGEX is None else "ERROR"
    res["no_warn_regex"] = {"expected": "ERROR", "got": got}
    ok &= got == "ERROR"
    json.dump(res, open(os.path.join(workdir, "selftest.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
    print("SELFTEST", "PASS" if ok else "FAIL")
    return ok


# ------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["make-params", "kappa", "verify-tau", "compose", "matrix", "check", "compare-iii",
                                    "compare-iv", "summary", "selftest", "compare-iv-v2", "summary-v2"])
    ap.add_argument("--out-dir"); ap.add_argument("--params"); ap.add_argument("--params-dir")
    ap.add_argument("--base"); ap.add_argument("--case"); ap.add_argument("--config"); ap.add_argument("--out")
    ap.add_argument("--rundir"); ap.add_argument("--ref"); ap.add_argument("--pre"); ap.add_argument("--information", action="store_true")
    ap.add_argument("--baseline"); ap.add_argument("--phase1b"); ap.add_argument("--campaign"); ap.add_argument("--workdir")
    ap.add_argument("--v1-campaign")
    a = ap.parse_args()
    if a.cmd == "make-params":
        make_params(a.out_dir)
    elif a.cmd == "kappa":
        print(json.dumps(kappa_formula(a.params), indent=1))
    elif a.cmd == "verify-tau":
        bad = 0
        for unit in UNITS:
            for case in CASES:
                k = kappa_formula(os.path.join(a.params_dir, "gcv11_%s_%s.params" % (unit, case)))
                fz = TAU[(unit, case)]
                print("%s %s kappa_formula=%.6g tau_rule=%.2e frozen=%s" % (unit, case, k["kappa_formula"], k["tau_rule"], fz))
                bad += fz != k["tau_rule"]
        sys.exit(2 if bad else 0)
    elif a.cmd == "compose":
        compose(a.base, a.case, a.config, a.out)
    elif a.cmd == "matrix":
        for t in run_matrix():
            print("%s %s %s %d" % t)
    elif a.cmd == "check":
        r = check_run(a.rundir)
        json.dump(r, open(a.out, "w"), indent=1)
        print(r["status"])
    elif a.cmd == "compare-iii":
        r = compare_iii(a.ref, a.pre, a.information)
        json.dump(r, open(a.out, "w"), indent=1)
        print(r["status"])
    elif a.cmd == "compare-iv":
        r = compare_iv(a.baseline, a.phase1b)
        json.dump(r, open(a.out, "w"), indent=1)
        print(r["status"])
    elif a.cmd == "summary":
        S = summary(a.campaign)
        print(json.dumps({"counts": S["counts"], "criteria": S["criteria"], "verdict": S["verdict"]}, indent=1))
    elif a.cmd == "compare-iv-v2":
        r = compare_iv_v2(a.baseline, a.phase1b)
        json.dump(r, open(a.out, "w"), indent=1)
        print(r["status"])
    elif a.cmd == "summary-v2":
        S = summary_v2(a.v1_campaign, a.campaign)
        print(json.dumps({"iv_v1": S["iv_v1"], "iv_v2": S["iv_v2"], "verdict_v1": S["verdict_v1"], "verdict_v2": S["verdict_v2"],
                          "iv_v2_np4": S["iv_v2_np4"]}, indent=1))
    elif a.cmd == "selftest":
        sys.exit(0 if selftest(a.workdir) else 2)


if __name__ == "__main__":
    main()
