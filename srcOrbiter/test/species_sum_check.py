#!/usr/bin/env python3
"""Check of the per-species force record of the drag-coefficient test with several species (MakefileTest/Table, test
"Sphere-drag-two-species"; WP1 changes 1b and 1c of studies/spacecraft_drag/CAMPAIGN_PLAN.md).

Why a separate test
  The single-species test (input/test/sphere-drag-coefficient.in) has one species, so there the sum over the species
  is a sum of one term. This check reads the runs of the build of input/test/sphere-drag-two-species.conf (N2 and O,
  masses from input/test/nrlmsis-species.input) and checks bookkeeping only: the drag of each species against an
  independent free-molecular reference is V5/V6 of the campaign plan's WP2, not this test.
  It is the nightly form of studies/spacecraft_drag/verification/wp1_species_sum_check.py, whose criteria it keeps;
  what that script hard-coded (species, masses, densities, seeds) is read here from the inputs.

Runs (the Table's Run section), from the run directory RUNS:
      RUNS/<case>/   cd there; mpirun -np N ../amps -i ../sphere-drag-two-species.in -case <case>
                     amps.log: stdout+stderr; run.status: the exit status; AMPS writes PT/plots/.

Criteria (per case unless stated)
  S1 run        exit status 0; drag-coefficient-test.dat, test_Orbiter_Drag_Coefficient.dat, force.json and
                force-history.jsonl exist.
  S2 record     check_force_record() of sphere_drag_check.py (the single-species test's check) passes: the record
                against both text outputs, its internal consistency, and the species sums of hits (exact),
                momentum-rate sums, hit rate and (dp.U/|U|)^2 sums against the existing totals within the binary64
                bound 2 gamma_N sum|x|.
  S3 species    the record lists exactly the upstream species of the case's input, each with hits > 0; each inflow
                mass is binary64-equal to the 'mass=' expression of that species in the species file (--species-file;
                only numbers, + - * / and parentheses are evaluated, in the order written, as the C++ initializer
                does), and each number density equals the input's.
  S4 drag       the species drags add up to the total drag, which PrintOutputFile() computes from the separate
                accumulator dpTotal: |sum_s drag_s - drag| <= 2 gamma_(N+8) sum_k (|U_k|/|U|) sum_s sum|dp_k|_s / L
                (N = hits + processes x threads + species; the 8 covers the dot products and divisions).
  S5 history    every line of force-history.jsonl is a record; output_number increases by one from line to line;
                the last line is the same JSON object as force.json.
  S6 seed       the record's random_seed.run_seed is the case's run.seed (null without one); and every pair of cases
                (which must differ only in the seed) has different Cd that agree within 4 combined standard
                deviations, |Cd_i - Cd_j| <= 4 sqrt(sigma_i^2 + sigma_j^2).

Output: one line per criterion, "PASS ..." or "FAIL ...", and "INFO ..." lines, to stdout and --report. The Table's
Check reports every line that is not PASS/INFO. Exit status 0 when every criterion passed, 1 otherwise; an input that
cannot be read is a FAIL line (never a PASS).

Usage (NumPy is needed by sphere_drag_check.py):
    python3 -B srcOrbiter/test/species_sum_check.py --runs RUNS --in input/test/sphere-drag-two-species.in \\
        --species-file input/test/nrlmsis-species.input --case diffuse --case diffuse-seed7 --report REPORT
"""

import argparse
import ast
import json
import math
import operator
import os
import sys

import sphere_drag_check as sdc   # the single-species checker, in this directory

SIGMAS = 4.0
U = 2.0 ** -53                    # unit round-off of binary64


def gamma(n):
    """Higham's gamma_n = n u / (1 - n u): the relative error bound of a sum of n + 1 binary64 terms."""
    return n * U / (1.0 - n * U)


# ------------------------------------------------------------------------------------------- the species file
_OPS = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv}


def _evaluate(node):
    """Evaluate a numeric expression tree: numbers, + - * /, unary minus, parentheses. Anything else (a name such as
    _AMU_, a call) raises ValueError, so an expression this check cannot evaluate exactly is never guessed."""
    if isinstance(node, ast.Expression):
        return _evaluate(node.body)
    if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)) and not isinstance(node.value, bool):
        return float(node.value)
    if isinstance(node, ast.BinOp) and type(node.op) in _OPS:
        return _OPS[type(node.op)](_evaluate(node.left), _evaluate(node.right))
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -_evaluate(node.operand)
    raise ValueError("not a plain numeric expression")


def species_masses(path, names):
    """{name: mass [kg]} from the '#component=NAME' blocks of an AMPS species file ('mass=EXPR' lines; '!' starts a
    comment). Python evaluates EXPR left to right with binary64 operations, as the C++ initializer does, so the
    result is binary64-equal to the executable's mass when EXPR is a plain numeric expression.

    Names are matched as ampsConfig.pl matches them: it upper-cases the component names, so the executable's symbol
    of '#component=He' is 'HE' (PIC::MolecularData::ChemTable) and the runtime input names it 'HE'. Either spelling
    may be asked for; the result is keyed by the names as given. (Until 2026-12-07 the match was case-sensitive,
    which only the species N2 and O of the nightly test, already upper-case, passed.)"""
    wanted = {}
    for n in names:
        wanted.setdefault(n.upper(), []).append(n)
    masses, current = {}, None
    with open(path) as f:
        for raw in f:
            line = raw.split("!", 1)[0].strip()
            if line.startswith("#component="):
                current = line.split("=", 1)[1].strip().upper()
            elif current in wanted and line.startswith("mass="):
                expression = line.split("=", 1)[1].strip()
                value = _evaluate(ast.parse(expression, mode="eval"))
                for n in wanted[current]:
                    masses[n] = value
    return masses


# ------------------------------------------------------------------------------------------- the runtime input
def case_inputs(path, case):
    """The upstream species (in input order) with their number densities [m^-3] and the run seed (None if unset) of
    one case of the runtime input, after the case is overlaid on the common blocks."""
    app = sdc.resolve_case(path, case)
    up = app.find("upstream")
    species = [(b.name, float(b.keys["number_density_m-3"])) for b in up.blocks if b.kind == "species"]
    run = app.find("run")
    seed = int(run.keys["seed"]) if run is not None and "seed" in run.keys else None
    return species, seed


# ------------------------------------------------------------------------------------------- one case
def check_case(case, runs, inp, species_file, out):
    """S1-S5 of one case; appends report lines to out; returns (number of failed criteria, record or None)."""
    failed = 0
    run = os.path.join(runs, case)
    plots = os.path.join(run, "PT", "plots")
    files = {name: os.path.join(plots, name) for name in ("drag-coefficient-test.dat",
                                                           "test_Orbiter_Drag_Coefficient.dat",
                                                           "force.json", "force-history.jsonl")}
    try:
        with open(os.path.join(run, "run.status")) as f:
            status = f.read().strip()
    except OSError:
        status = None
    missing = [n for n, p in files.items() if not os.path.exists(p)]
    if status != "0" or missing:
        out.append("FAIL %s S1 run: exit status %s, missing %s (see %s/amps.log)" % (case, status, missing, run))
        return 1, None
    out.append("PASS %s S1 run: exit status 0, the outputs exist" % case)

    with open(files["force.json"]) as f:
        record = json.load(f)
    result = sdc.read_result(files["drag-coefficient-test.dat"])

    # S2: the single-species test's record check (its lines are reported with the criterion name)
    ok, lines = sdc.check_force_record(case, files["drag-coefficient-test.dat"], result)
    failed += 0 if ok else 1
    out.extend(line.replace(" %s force record" % case, " %s S2 force record" % case, 1) for line in lines)

    # S3: the species, their masses and densities
    expected, seed = case_inputs(inp, case)
    names = [s["name"] for s in record["species"]]
    inflow = {s["name"]: s for s in record["inflow"]["species"]}
    bad = []
    if sorted(names) != sorted(n for n, _ in expected):
        bad.append("species %r, input %r" % (names, [n for n, _ in expected]))
    bad += ["%s has no hits" % s["name"] for s in record["species"] if s["hits"] <= 0]
    try:
        masses = species_masses(species_file, {n for n, _ in expected})
    except (OSError, SyntaxError, ValueError) as e:
        masses = {}
        bad.append("cannot evaluate the masses of %s (%s)" % (species_file, e))
    for name, density in expected:
        if name not in inflow:
            bad.append("%s is not in the record's inflow" % name)
            continue
        if name not in masses:
            bad.append("%s has no evaluable mass in %s" % (name, species_file))
        elif inflow[name]["mass_kg"] != masses[name]:
            bad.append("%s mass %r != species file %r" % (name, inflow[name]["mass_kg"], masses[name]))
        if inflow[name]["number_density_m-3"] != density:
            bad.append("%s density %r != input %r" % (name, inflow[name]["number_density_m-3"], density))
    failed += 1 if bad else 0
    out.append("%s %s S3 species: %s" % ("FAIL" if bad else "PASS", case, "; ".join(bad) if bad else
               "%s with hits %s; masses equal the species file, densities the input" %
               (names, [s["hits"] for s in record["species"]])))

    # S4: the species drags against the total drag (separate accumulator), within the binary64 bound
    total, L = record["total"], record["sample_length_iterations"]
    velocity = record["inflow"]["velocity_m_s"]
    speed = math.sqrt(sum(v * v for v in velocity))
    n = total["hits"] + record["mpi_processes"] * record["openmp_threads_per_process"] + len(record["species"])
    scale = sum(abs(velocity[k]) / speed * sum(s["abs_momentum_rate_sum_N"][k] for s in record["species"])
                for k in range(3)) / L
    bound = 2.0 * gamma(n + 8) * scale
    difference = abs(math.fsum(s["drag_N"] for s in record["species"]) - total["drag_N"])
    ok = difference <= bound
    failed += 0 if ok else 1
    out.append("%s %s S4 drag: |sum of the species drags - total drag| = %.3e N, bound %.3e N (total %.9e N)" % (
        "PASS" if ok else "FAIL", case, difference, bound, total["drag_N"]))

    # S5: the history
    with open(files["force-history.jsonl"]) as f:
        history = [json.loads(line) for line in f.read().splitlines() if line.strip()]
    numbers = [h["output_number"] for h in history]
    ok = bool(history) and all(b == a + 1 for a, b in zip(numbers, numbers[1:])) and history[-1] == record
    failed += 0 if ok else 1
    out.append("%s %s S5 history: %d lines, output numbers %s, last line %s force.json" % (
        "PASS" if ok else "FAIL", case, len(history), numbers,
        "equals" if history and history[-1] == record else "differs from"))

    # S6, first part: the seed of the case is the one recorded
    recorded = (record["random_seed"] or {}).get("run_seed")
    ok = recorded == seed and (seed is not None or record["random_seed"] is None)
    failed += 0 if ok else 1
    out.append("%s %s S6 seed: run.seed %s, recorded %s" % ("PASS" if ok else "FAIL", case, seed, recorded))
    return failed, record


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", required=True, help="the run directory with one subdirectory per case")
    ap.add_argument("--in", dest="inp", required=True, help="the runtime input of the runs")
    ap.add_argument("--species-file", required=True, help="the species file of the build")
    ap.add_argument("--case", action="append", required=True)
    ap.add_argument("--report")
    args = ap.parse_args()

    out, failed, records = [], 0, {}
    for case in args.case:
        try:
            f, records[case] = check_case(case, args.runs, args.inp, args.species_file, out)
        except (OSError, ValueError, KeyError, TypeError) as e:   # unreadable or malformed input: a FAIL line
            f, records[case] = 1, None
            out.append("FAIL %s: cannot check (%r)" % (case, e))
        failed += f

    # S6, second part: the cases differ only in the seed, so their Cd differ and agree statistically
    cases = list(args.case)
    for i in range(len(cases)):
        for j in range(i + 1, len(cases)):
            a, b = records[cases[i]], records[cases[j]]
            if a is None or b is None:
                out.append("FAIL %s/%s S6 samples: a run was not checked" % (cases[i], cases[j]))
                failed += 1
                continue
            cd = (a["total"]["Cd"], b["total"]["Cd"])
            sigma = math.hypot(a["total"]["sigma_Cd"], b["total"]["sigma_Cd"])
            z = abs(cd[0] - cd[1]) / sigma if sigma > 0 else float("inf")
            ok = cd[0] != cd[1] and z <= SIGMAS
            failed += 0 if ok else 1
            out.append("%s %s/%s S6 samples: Cd %.9g and %.9g, |difference| = %.2f combined sigma (limit %g, must "
                       "not be 0)" % ("PASS" if ok else "FAIL", cases[i], cases[j], cd[0], cd[1], z, SIGMAS))
    out.append("INFO %d cases, %d failed criteria" % (len(cases), failed))

    text = "\n".join(out) + "\n"
    sys.stdout.write(text)
    if args.report:
        with open(args.report, "w") as f:
            f.write(text)
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
