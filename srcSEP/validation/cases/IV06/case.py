"""Run the legacy scalar-feedback software regression through linked AMPS."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from integrated_case_runner import run_integrated_case


def run_case(**kwargs):
    # Preserve the old score, including its three controls. The generated
    # reference records the same prescribed exponential and literal bin as
    # the test, and the plotted baseline is the one-way control. Tag this
    # historical scalar reference accurately in JSON.
    result = run_integrated_case("IV06", **kwargs)
    result["message"] = f"IV06 linked scalar software regression {result['status'].lower()}"
    result["configuration"] = [
        "reference=historical-scalar-control" if entry == "reference=independent-python"
        else entry for entry in result["configuration"]
    ]
    return result
