"""Portable B11 campaign keys shared by the driver and result reader."""

from dataclasses import dataclass
from pathlib import Path
import hashlib
import json


ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "validation/physics/b11_legacy_benchmark_fixture.json"
NATIVE_DEPENDENCIES = (
    ROOT / "component_tests.cpp", ROOT / "util/sep_b9_native_validation.cpp",
    ROOT / "util/sep_b9_native_validation.h", ROOT / "util/sep_b9_legacy_exchange.cpp",
    ROOT / "legacy_b9_exchange.cpp", ROOT / "legacy_b9_exchange.h",
    ROOT / "focused_transport_dmumu.cpp",
    ROOT / "coefficient_providers.cpp", Path(__file__).resolve(),
    Path(__file__).with_name("run_b11_legacy_benchmark.py"),
)
STORAGE = {"integrated": "self-consistent-integrated",
           "wave-number-resolved": "self-consistent-spectral"}
# Both signs of anisotropy run in both propagation directions and both
# line orientations. Common keys isolate the coordinate transform from
# finite-cohort variation. Off, null and ordinary kicks are separate probes.
SMOKE = tuple((arm, branch, orientation)
              for arm in ("feedback-growth", "feedback-growth-frozen",
                          "feedback-damping", "feedback-damping-frozen")
              for branch in (1, -1) for orientation in (1, -1)) + (
                  ("feedback-off", 1, 1), ("feedback-null-frozen", 1, 1), ("jokipii", 1, 1))

SOURCE_CASES = ("identity", "initial-power", "reflecting-diffusion",
                "clock-equilibrium", "spectral-interface", "bounded-history", "flux-onset")


@dataclass(frozen=True)
class Case:
    model: str
    arm: str
    branch: int
    orientation: int
    ranks: int
    representatives: int
    seed: int

    @property
    def key(self):
        return (f"{self.model}:{self.arm}:b{self.branch}:o{self.orientation}:"
                f"mpi{self.ranks}:rep{self.representatives}:seed{self.seed}")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def native_hashes():
    return {str(path.relative_to(ROOT)): digest(path) for path in NATIVE_DEPENDENCIES}


def fixture(path=FIXTURE):
    result = json.loads(path.read_text())
    if result["schema"] != 1:
        raise ValueError("unknown B11 fixture schema")
    return result


def matrix(suite, contract):
    if suite == "smoke":
        cfg = contract["smoke"]
        return [Case(model, arm, branch, orientation, ranks, cfg["representatives"], cfg["seed"])
                for model in STORAGE for arm, branch, orientation in SMOKE for ranks in cfg["layouts"]]
    if suite == "controls":
        cfg = contract["weekly_preflight"]
        return [Case("integrated", arm, 1, 1, cfg["layout"], count, seed)
                for i, count in enumerate(cfg["representatives"])
                for j, sign in enumerate(("growth", "damping"))
                for seed in range(cfg["first_seed"]+(2*i+j)*cfg["pairs_per_preparation"],
                                  cfg["first_seed"]+(2*i+j+1)*cfg["pairs_per_preparation"])
                for arm in (f"feedback-{sign}", f"feedback-{sign}-frozen")]
    raise ValueError("unknown B11 suite")


def pending(suite):
    if suite == "smoke":
        return {f"{model}:{row}": "B8 acceptance is pending for this wave representation"
                for model in STORAGE for row in ("externally-maintained-source", "native-initial-slope")}
    return {**{f"{model}:powered-feedback":
               "predecessor acceptance, bias and refusal budgets, and a powered design within 120 minutes are pending"
               for model in STORAGE},
            "B11:cascade-disposition": "owner decision on the B7 cascade handoff is pending"}


def campaign_evidence(payload, suite, revision, executable, manifest=FIXTURE):
    """Enforce the complete key/operand set and typed refusal semantics."""
    try:
        contract = fixture(manifest)
        cases = {case.key: case for case in matrix(suite, contract)}
        skipped = pending(suite)
        additional = {"B11:native-symmetry"} if suite == "smoke" else {
            "B11:refined-reference", "B11:finite-weight-preflight"}
        rows = payload["results"]
        keys = [row["check"] for row in rows]
        if len(keys) != len(set(keys)) or set(keys) != set(cases) | set(skipped) | additional:
            raise ValueError("missing, duplicate or unexpected B11 case keys")
        if (payload["schema"] != 1 or payload["suite"] != suite or payload["revision"] != revision or
                payload["fixture_sha256"] != digest(manifest) or
                payload["source_sha256"] != native_hashes() or
                payload["executable_sha256"] != digest(executable) or
                payload["omp_threads"] != 1):
            raise ValueError("B11 report build, source, executable, fixture or layout identity differs")
        for row in rows:
            key, verdict = row["check"], row["status"]
            if verdict not in ("PASS", "FAIL", "SKIP", "ERROR"):
                raise ValueError("unknown B11 status: "+str(verdict))
            if key in skipped:
                if verdict != "SKIP" or row["reason"] != skipped[key]:
                    raise ValueError("missing B11 prerequisite was scored")
            elif key in cases:
                if row["case"] != vars(cases[key]):
                    raise ValueError("wrong B11 seed, arm or layout: "+key)
                outcome = row["outcome"]
                if (outcome == "budget-refusal") != (suite == "controls" and verdict == "SKIP"):
                    raise ValueError("masked or unexpected B11 refusal: "+key)
                if (verdict == "PASS") != (outcome == "completed") or (
                        outcome == "budget-refusal" and (not row["exit_code"] or
                                                          cases[key].arm.endswith("-frozen"))):
                    raise ValueError("inconsistent native B11 outcome: "+key)
            elif verdict == "SKIP":
                raise ValueError("required B11 control was skipped: "+key)
    except (KeyError, TypeError, ValueError, OSError, AttributeError) as error:
        return [("B11:evidence-identity", "ERROR", str(error))]
    return [("B11:evidence-identity", "PASS", "exact case keys and source/build identities")]
