"""Exercise the nodal vacuum certificate and caller-visible verdicts."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from scipy import sparse

from fo_amr_nodal_crossing import CertificateError, VacuumEquation


def threshold_controls():
    no_curl = sparse.csr_matrix((2, 1))
    volume = np.ones(2)
    equation = VacuumEquation(sparse.eye(2), no_curl, volume, 1/16)
    # Both r and 10^14 r are binary64-exact. Their ratio equals the
    # declared decimal certificate exactly, including in the rational path.
    rhs = np.array([10**14 * 2.**-47, 0.])
    magnetic = np.zeros(1)
    boundary = 2.**-47
    for residual in (np.nextafter(boundary, 0.), boundary):
        midpoint = np.array([rhs[0], residual])
        equation.certify(rhs, magnetic, midpoint)
    try:
        equation.certify(rhs, magnetic, np.array([rhs[0], np.nextafter(boundary, np.inf)]))
    except CertificateError:
        print("PASS: residuals below and at the exact threshold accept, above rejects")
    else:
        raise AssertionError("above-threshold residual was accepted")

    # This perturbation passes an unweighted 1e-14 test but fails the
    # volume-weighted test when confined to the small-volume corner.
    volume = np.array([1., 1/64])
    equation = VacuumEquation(sparse.diags(volume), no_curl, volume, 1/16)
    rhs = np.array([1., 0.])
    midpoint = np.array([1., 2.**-43])
    assert volume[1]*midpoint[1] < 1e-14
    try:
        equation.certify(rhs, magnetic, midpoint)
    except CertificateError:
        print("PASS: small-volume residual rejected by weighted certificate")
    else:
        raise AssertionError("small-volume residual was accepted")


def receipt_controls(source):
    scorer = Path(__file__).with_name("fo_amr_nodal_crossing.py")
    raw = np.fromfile(source/"nodal.f64", dtype="<f8")
    version, ne, nb, steps, _ = map(float, raw[:5])
    assert version == 2 and raw[5] == 0
    ne, nb, steps = map(int, (ne, nb, steps))
    first = 8+ne+nb
    row_size = 11+3*ne+nb+320
    with tempfile.TemporaryDirectory() as tmp:
        campaign = Path(tmp)
        case = campaign/source.name
        case.mkdir()
        for name in ("nodal-geometry.tsv", "nodal-scaling.f64"):
            shutil.copyfile(source/name, case/name)

        def expect(data, status, message):
            data.tofile(case/"nodal.f64")
            result = subprocess.run([sys.executable, "-B", str(scorer), str(campaign)],
                                    capture_output=True, text=True, check=False)
            assert result.returncode == status and message in result.stderr, result
            print(result.stderr.strip())

        bad = raw.copy()
        bad[first+1] = bad[first+7] = bad[first+9] = 0.
        bad[first+11] += 1e-9
        expect(bad, 2, "weighted original residual exceeds certificate")
        print("PASS: false-low solver receipt yields ERROR")

        # The last endpoint is absent from subsequent Schur equations.
        # Its perturbation must leave certification intact and fail physics.
        bad = raw.copy()
        last = first+(steps-1)*row_size
        bad[last+11+2*ne] += 1e-9
        expect(bad, 1, "e_next difference")
        print("PASS: certified step with corrupt endpoint yields FAIL")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path, help="passing v2 vacuum run directory")
    args = parser.parse_args()
    threshold_controls()
    receipt_controls(args.receipt)
