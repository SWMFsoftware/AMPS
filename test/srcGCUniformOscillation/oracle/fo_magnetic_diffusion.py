"""Score the frozen full-orbit magnetic EMF card against an independent periodic Maxwell solve."""
import argparse
import json
from pathlib import Path

import numpy as np
from solver_config import cold_expected, check_receipts

SHAPE = (32, 32, 16)
CASES = ("constant", "gain", "loss", "null", "mixed", "limited", "off")
TOL = 2e-11
AXES = (0, 1, 2)


def waves():
    """C(k) = exp(i sum(kh)/2) i D cross, for both arrays indexed at cell lower indices.

    D_d = 2 sin(k_d h/2) prod_{j!=d} cos(k_j h/2) is in cell units.
    The common phase carries the centre/corner half-cell offset in each
    dimension. Ampere uses the conjugate phase with the same i D cross.
    """
    kh = np.stack(np.meshgrid(*(2*np.pi*np.fft.fftfreq(n) for n in SHAPE), indexing="ij"), axis=-1)
    derivative = np.empty_like(kh)
    for d in range(3):
        derivative[..., d] = (2*np.sin(kh[..., d]/2)*np.cos(kh[..., (d+1) % 3]/2)
                              * np.cos(kh[..., (d+2) % 3]/2))
    return derivative, np.exp(.5j*kh.sum(axis=-1))[..., None]


def seed(kind):
    xyz = np.indices(SHAPE)
    e = np.zeros(SHAPE + (3,))
    b = np.zeros_like(e)
    if kind == "constant":
        b[:] = (1, .25, -.5)
    elif kind in ("gain", "loss"):
        b[..., 1] = (-1.)**xyz[0]
        if kind == "gain":
            e[..., 2] = b[..., 1]
    elif kind == "null":
        b[..., 2] = (-1.)**(xyz[0]+xyz[1])
    else:
        angle = 2*np.pi*sum(m*(x+.5)/n for m, x, n in zip((3, 2, 1), xyz, SHAPE))
        b[..., 0] = .5*np.cos(angle)
        b[..., 1] = -.75*np.sin(angle)
        b[..., 2] = .25*np.cos(angle+.3)
    return e, b


def limited_emf(b):
    """Compute each oriented interface field directly from four periodic cells.

    Indices first label the cell to the left of the interface. Translate
    the face average to the lower-corner index only after constructing
    left/right states. This checks production's two successive halo phases.
    """
    emf = np.zeros_like(b)
    for axis, speed in enumerate((1/8, 1/16, 1/32)):
        right = np.roll(b, -1, axis)
        left = np.roll(b, 1, axis)
        dl, dr = b-left, right-b
        slope = .5*(np.sign(dl)+np.sign(dr))*np.minimum(np.abs(dl), np.abs(dr))
        jump = (right-.5*np.roll(slope, -1, axis))-(b+.5*slope)
        face = np.roll(jump, 1, axis)
        for tangent in set(AXES)-{axis}:
            face = .5*(face+np.roll(face, 1, tangent))
        emf += .5*speed*np.cross(np.eye(3)[axis], face)
    return emf


def reference(kind, *, omit_rhs=False, reverse=False):
    """Eliminate B_theta from the vacuum midpoint equations at each Fourier mode.

    (I+s² L) E_theta = E0+s C^dag B0-s² L E_u, with s=c dt/(2h).
    L=|D|² I-DD^T. Its parallel inverse has eigenvalue one, and both
    transverse inverse eigenvalues are 1/(1+s²|D|²). Recover both stored
    integer fields and compute field-energy change independently of the work.
    """
    e0, b0 = seed(kind)
    fft = lambda x: np.fft.fftn(x, axes=AXES)
    inv = lambda x: np.fft.ifftn(x, axes=AXES).real
    d, phase = waves()
    norm2 = (d*d).sum(axis=-1, keepdims=True)
    curl = lambda x: phase*1j*np.cross(d, x)
    adj = lambda x: phase.conj()*1j*np.cross(d, x)
    s = 1 if kind in ("gain", "loss") else 1/16
    if kind == "off":
        emf = np.zeros_like(b0)
    elif kind == "limited":
        emf = limited_emf(b0)
    else:
        emf = inv(adj(fft(b0)))/16  # (a/2c) times dimensionless Ampere curl
        # The null and axial seeds have only axial directional transfer or
        # vanishing transfer. Isotropic reconstruction therefore gives the
        # same answer as the fixture's axis-only speed on these seeds.
    if reverse:
        emf = -emf
    rhs = fft(e0)+s*adj(fft(b0))
    if not omit_rhs:
        rhs -= s*s*adj(curl(fft(emf)))
    em = (rhs+s*s*d*(d*rhs).sum(axis=-1, keepdims=True))/(1+s*s*norm2)
    enew = 2*inv(em)-e0
    delta = -2*s*inv(curl(fft(emf)))
    bnew = b0-2*s*inv(curl(em+fft(emf)))
    average_dot = lambda a, b: (a*b).sum(axis=-1).mean()
    work = np.array((2*average_dot(b0, delta), average_dot(bnew-b0, delta)))
    energy = average_dot(enew-e0, enew+e0)+average_dot(bnew-b0, bnew+b0)
    return (emf, inv(em), enew, bnew), work, energy


def read_fields(path, ranks, prefix="magnetic-fields-"):
    data = np.concatenate([np.fromfile(path/f"{prefix}{i}.bin").reshape(-1, 15) for i in range(ranks)])
    if not np.isfinite(data).all() or not np.array_equal(data[:, :3], data[:, :3].astype(int)):
        raise ValueError("nonfinite output or nonintegral coordinate")
    indices = np.ravel_multi_index(data[:, :3].astype(int).T, SHAPE)
    if not np.array_equal(np.sort(indices), np.arange(np.prod(SHAPE))):
        raise ValueError("owner lattice has duplicates or holes")
    return np.split(data[np.argsort(indices), 3:].reshape(SHAPE+(12,)), 4, axis=-1)


def score(path, kind, ranks, units):
    lines = (path/"run.log").read_text().splitlines()
    receipt, = [l.split() for l in lines if l.startswith("FO_MAGNETIC_V1 ")]
    courant, residual, rhs, old, change = map(float, receipt[3:])
    expected_courant = 2 if kind in ("gain", "loss") else .125
    if receipt[1:3] != [kind, str(ranks)] or abs(courant-expected_courant)>1e-15:
        raise ValueError("unexpected fixture or timestep")
    expected = cold_expected("laboratory", 1)
    expected.update(unit_system=units, dt=expected_courant*2/(1 if units=="NORM" else 299792458.),
                    magnetic_emf="off" if kind=="off" else "lagged-minmod" if kind=="limited" else "lagged-constant")
    check_receipts(path/"run.log", [expected])
    diagnostics = [l.split() for l in lines if l.startswith("ECSIM_MAGNETIC_EMF_V1 ")]
    if kind != "off":
        method = "minmod" if kind=="limited" else "constant"
        speed = ((.125, .0625, .03125) if kind=="limited" else
                 (.125, 0., 0.) if kind in ("gain","loss","null") else (.125,)*3)
        if len(diagnostics)!=1 or diagnostics[0][1]!=method or tuple(map(float,diagnostics[0][2:5]))!=speed:
            raise ValueError("missing or wrong EMF method/speeds")
    elif diagnostics:
        raise ValueError("native control executed EMF")
    actual = read_fields(path, ranks)
    wanted, work, _ = reference(kind)
    maxima = dict(zip(("emf", "Etheta", "Enew", "Bnew"),
                      (float(np.max(np.abs(a-b))) for a,b in zip(actual, wanted))))
    old_e, old_b = seed(kind)
    # This independent physical measurement uses the returned field arrays,
    # not any term accumulated by the production magnetic work diagnostic.
    de = ((actual[2]-old_e)*(actual[2]+old_e)).sum(axis=-1).mean()
    db = ((actual[3]-old_b)*(actual[3]+old_b)).sum(axis=-1).mean()
    energy = float(de+db)
    # Check the before/after magnetic-divergence identity at every Fourier
    # mode, using the centre-to-corner derivative at the correct staggering.
    d, phase = waves()
    divergence = np.sum(1j*d*phase.conj()*np.fft.fftn(actual[3]-old_b, axes=AXES), axis=-1)
    div_change = float(np.max(np.abs(np.fft.ifftn(divergence))))
    wr = max(abs(np.array((old, change))-work))
    ok = (max(maxima.values())<=TOL and wr<=TOL and abs(energy-old-change)<=TOL and div_change<=TOL
          and np.isfinite([residual,rhs,old,change]).all() and 0<=residual<=1e-12*rhs)
    if kind in ("gain","loss"):
        ok = ok and abs(energy-(.25 if kind=="gain" else -.15)) <= TOL
    return dict(status="PASS" if ok else "FAIL", max_absolute=maxima,
                solve_relative=residual/rhs if rhs else None, signed_work=[old,change],
                field_energy_change_8pi_per_volume=energy, work_error=float(wr), div_change=div_change)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("kind", choices=CASES)
    parser.add_argument("ranks", type=int, choices=(1,4))
    parser.add_argument("units", choices=("NORM","SI"))
    args = parser.parse_args()
    try:
        result = score(args.directory,args.kind,args.ranks,args.units)
    except (ValueError, IndexError, OSError) as exc:
        result = dict(status="ERROR",reason=str(exc))
    with (args.directory/"result.json").open("x") as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write("\n")
    print(result)
    raise SystemExit({"PASS":0,"FAIL":1,"ERROR":2}[result["status"]])
