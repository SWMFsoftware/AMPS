"""Offline magnetic feedback test on the axial periodic ECSIM midpoint fixture.

Compare a law's first-order perturbation dynamics, its actual finite-amplitude
response, and the original front/wave acceptance matrix. Raw coordinates are
E at corner j and B, v_e, v_i at centre j+1/2, in NORM; each complex number
encodes the two real transverse components y+i*z. Input is a fresh output
directory, plus the frozen legacy score JSON (fo-three-local p2 result.json).
The reported spectral error is an estimated arithmetic resolution. It is not
an interval proof; the flat-slope candidate also has an energy-norm proof on
the circular carrier. This test produces no observation or qualification of
nonperiodic, nonlinear-shock or multidimensional application runs.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import splu

from fo_front_wave import K0, wave_mode, wave_operator
from fo_selective_midpoint import (campaign, frozen_generator, initial,
                                   midpoint_step, midpoint_system, sensor)

# Three independent physical energy contributions on this cold wave are
# h(|E|²+|B|²)/(8π) and h m_s n_s |v_s|²/2. Similarity transformation
# by their square roots makes matrix condition estimates independent of
# the arbitrary magnitudes of the stored field and particle coordinates.
ENERGY_WEIGHTS = np.array([1/(8*np.pi), 1/(8*np.pi), .5, 12.5])
EPS = np.finfo(float).eps
RADIUS_TOL = 1e-7
HISTORY_TOL = 1e-10
ANGLE = .37


def activation(chi, law, derivative=False):
    """Scalar corner response f and its derivative with respect to raw χ."""
    if law == 'off':
        return np.zeros_like(chi)
    if law == 'raw':
        return np.ones_like(chi) if derivative else chi
    if law == 'saturating':
        return 8/(1+7*chi)**2 if derivative else 8*chi/(1+7*chi)
    if law != 'plateau':
        raise ValueError('unknown magnetic sensor law')
    # The two C¹ smoothsteps give a finite plateau on a resolved sinusoid
    # and strong activation at a front. f(0)=0 avoids artificial diffusion
    # on affine data. f remains positive at the carrier, which allows the
    # original signed-work test to detect bypass of the magnetic operator.
    p, left, right = 1/1024, 1/64, 1/8
    a = np.clip(chi/p, 0, 1)
    b = np.clip((chi-left)/(right-left), 0, 1)
    if derivative:
        return 6*a*(1-a)+(1-p)*6*b*(1-b)/(right-left)
    return p*a*a*(3-2*a)+(1-p)*b*b*(3-2*b)


def sensor_derivative(b, db):
    """Directional derivative of χ at a smooth, nonconstant circular wave.

    Columns of db perturb real or imaginary magnetic components separately.
    A real-linear derivative of |z| is Re(conj(z) dz)/|z|. Frozen carriers
    have nonzero first and third differences at every point; the routine
    deliberately refuses the nondifferentiable constant-field case.
    """
    v = b - np.roll(b, 1)
    u, w = np.roll(v, 1), np.roll(v, -1)
    dv = db - np.roll(db, 1, axis=0)
    du, dw = np.roll(dv, 1, axis=0), np.roll(dv, -1, axis=0)
    q = w-2*v+u
    d = np.abs(u)+2*np.abs(v)+np.abs(w)
    def d_norm(z, dz):
        if np.any(np.abs(z) == 0):
            raise ValueError('nondifferentiable increment on the proposed carrier')
        return np.real(np.conj(z/np.abs(z))[:, None]*dz)
    dd = d_norm(u, du)+2*d_norm(v, dv)+d_norm(w, dw)
    return (d_norm(q, dw-2*dv+du) - (np.abs(q)/d)[:, None]*dd)/d[:, None]


class WaveStep:
    """Period-32 guide-field/cold species problem with unchanged native coupling."""
    def __init__(self, grid, time, cap, law):
        self.n = n = 32*grid
        self.h = h = 32/n
        self.dt = 2*np.pi/(wave_mode(0)[0]*48*time)
        self.cap = cap
        self.law = law
        self.native, self.curl = midpoint_system(n, True)
        self.eye = sparse.eye(4*n, format='csc')
        self.scales = np.repeat(np.sqrt(ENERGY_WEIGHTS), n)
        # Follow the native low-frequency branch into the constant
        # diffusivity f(χ*) of an exact discrete circular wave. The decay
        # multiplier is complex even at θ=1/2; only its phase is removed
        # in the absolute growth diagnostic.
        chi = np.sin(K0*h/2)**2
        eig, vec = np.linalg.eig(wave_operator(h, .5*h*cap*activation(chi, law)))
        idx, = np.flatnonzero((-eig.imag > 0) & (-eig.imag < 1))
        mode = 1e-5*vec[:, idx]/vec[0, idx]
        self.positions = h*(np.arange(n)[None, :]+np.array([0, .5, .5, .5])[:, None])
        self.carrier = mode[:, None]*np.exp(1j*K0*self.positions)
        self.multiplier = (1+.5*self.dt*eig[idx])/(1-.5*self.dt*eig[idx])

    def coefficient(self, old):
        return .5*self.h*self.cap*activation(sensor(old[1]), self.law)

    def step(self, old, prescribed=None):
        k = self.coefficient(old) if prescribed is None else prescribed
        generator = frozen_generator(self.native, self.curl, k, 4)
        return midpoint_step(old, self.dt, self.eye, generator)

    def jacobian(self):
        """Differentiate the full implicit step at x, with explicit old-time K.

        (I-dt L/2) dy = (I+dt L/2) dx + dt dL[K'(B) dB] (x+y)/2.
        The feedback term only enters B rows as -C diag(dK) C† B_mid.
        Solve this equation for all real-basis columns, including imaginary
        perturbations. The co-rotating coordinates turn the phase-symmetric
        carrier trajectory into a relative equilibrium.
        """
        x = self.carrier
        dt, n = self.dt, self.n
        k = self.coefficient(x)
        g = frozen_generator(self.native, self.curl, k, 4)
        y = midpoint_step(x, dt, self.eye, g)
        carrier_error = np.max(abs(y-self.multiplier*x))/np.max(abs(x))
        ident = np.eye(4*n)
        basis = np.hstack([ident, 1j*ident])
        dk = .5*self.h*self.cap*activation(sensor(x[1]), self.law, True)[:, None]
        dk = dk*sensor_derivative(x[1], basis[n:2*n])
        rhs = (self.eye+.5*dt*g) @ basis
        adj = self.curl.getH() @ (.5*(y[1]+x[1]))
        rhs[n:2*n] -= dt*(self.curl @ (adj[:, None]*dk))
        columns = splu((self.eye-.5*dt*g).tocsc()).solve(rhs)
        columns *= np.exp(-1j*np.angle(self.multiplier))
        mat = np.vstack([columns.real, columns.imag])
        return mat, carrier_error


def physical_to_real(x):
    return np.concatenate([x.ravel().real, x.ravel().imag])


def real_to_physical(x, n):
    return (x[:4*n]+1j*x[4*n:]).reshape(4, n)


def spectra(step):
    """Evaluate absolute and relative growth with arithmetic controls.

    The eigenvalues of the similarity-transformed Jacobian are dimensionless
    gains per push. An empirical directional finite-difference check provides
    an independent audit of the analytic derivative. The diagonalization
    defect is back-transformed through the computed eigenbasis; a singular
    eigenbasis prevents a numerical resolution claim from that estimate.
    """
    mat, carrier_error = step.jacobian()
    scale = np.tile(step.scales, 2)
    weighted = mat*scale[:, None]/scale[None, :]
    values, vectors = linalg.eig(weighted)
    radius = float(np.max(np.abs(values)))
    cond = np.linalg.cond(vectors)
    residual = np.linalg.norm(weighted@vectors-vectors*values, 'fro')/np.linalg.norm(vectors, 'fro')
    resolution = cond*(residual + 32*len(scale)*EPS*np.linalg.norm(weighted, 2) + carrier_error)
    # A spatially uniform addition to transverse B has zero curl and
    # leaves every ΔB and the selected K unchanged. Its exact gain is one
    # in physical units. In co-rotating coordinates it simply rotates.
    uniform = np.zeros_like(step.carrier)
    uniform[1] = 1
    phase = np.exp(-1j*np.angle(step.multiplier))
    neutral_error = np.max(abs(mat@physical_to_real(uniform)-physical_to_real(phase*uniform)))
    rng = np.random.default_rng(41)
    direction = rng.standard_normal(step.carrier.shape)+1j*rng.standard_normal(step.carrier.shape)
    direction /= np.max(abs(direction))
    tangent = real_to_physical(mat@physical_to_real(direction), step.n)
    dx = np.max(abs(step.carrier))
    errors = []
    for relative in (2.**-19, 2.**-21, 2.**-23):
        eps = dx*relative
        fitted = phase*(step.step(step.carrier+eps*direction)-step.step(step.carrier-eps*direction))/(2*eps)
        errors.append(float(np.max(abs(fitted-tangent))/np.max(abs(tangent))))
    # The exact contraction proof applies when the entire coefficient
    # derivative is zero on this circular carrier. Numerical values close
    # to a neutral mode then have independent physical corroboration.
    flat = bool(np.all(activation(sensor(step.carrier[1]), step.law, True)*step.cap == 0))
    if carrier_error>HISTORY_TOL or neutral_error>HISTORY_TOL or min(errors)>RADIUS_TOL:
        status = 'ERROR'
    elif radius-resolution > 1+RADIUS_TOL:
        status = 'FAIL'
    elif radius <= 1+RADIUS_TOL and (flat or resolution<=RADIUS_TOL):
        status = 'PASS'
    else:
        status = 'SKIPPED'
    return dict(status=status, absolute_radius=radius, relative_radius=radius/abs(step.multiplier),
                carrier_magnitude=float(abs(step.multiplier)), neutral_relative_gain=1/abs(step.multiplier),
                carrier_residual=float(carrier_error), neutral_error=float(neutral_error),
                eigen_residual=float(residual), eigenbasis_condition=float(cond),
                estimated_resolution=float(resolution), fd_relative_errors=errors, flat_contraction=flat), mat


def record_history(step, launch, count, prescribed=None, shift=0):
    """Trace live or shared K. A shift is used solely by the placement fault.

    Return the K expected by the independent scorer even for a deliberately
    miswired actual update. Comparing the recorded action against its own
    shifted coefficient would make the fault invisible.
    """
    fields = [launch]
    coeff = []
    for it in range(count):
        k = step.coefficient(fields[-1]) if prescribed is None else prescribed[it]
        coeff.append(k)
        fields.append(step.step(fields[-1], np.roll(k, shift) if shift else k))
    return np.asarray(fields), np.asarray(coeff)


def audit_history(step, y, k):
    """Independently reconstruct each original equation in real space.

    B is centre-sampled, E is corner-sampled and the cold velocities use
    CIC. Faraday is Bdot=-i D+ (E + K i D- B), with D± ordinary staggered
    differences. Both physical components share one scalar K(x). Moving K
    across either difference alters the physics at a varying front.
    """
    mid = (y[1:]+y[:-1])/2
    e, b, ve, vi = mid.transpose(1, 0, 2)
    adj = 1j*(b-np.roll(b, 1, axis=1))/step.h
    electric = e+k*adj
    gather = .5*(e+np.roll(e, -1, axis=1))
    current = ve-vi
    rhs = np.stack([adj+2*np.pi*(current+np.roll(current, 1, axis=1)),
                    -1j*(np.roll(electric, -1, axis=1)-electric)/step.h,
                    -gather+25j*ve, .04*gather-1j*vi], axis=1)
    scale = np.max(abs(y[0]), axis=1)
    residual = np.max(abs(np.diff(y, axis=0)-step.dt*rhs)/scale[None,:,None], axis=2)
    energy = step.h*np.sum(abs(y)**2*ENERGY_WEIGHTS[None,:,None], axis=(1,2))
    work = -step.h*step.dt*np.sum(k*abs(adj)**2,axis=1)/(4*np.pi*energy[0])
    closure = (energy[1:]-energy[0])/energy[0]-np.cumsum(work)
    return residual, work, closure


def spatial_modes(step, trace):
    # FFTs are taken on integer array indices j. Remove k·offset from the
    # centre-based B and species velocities for comparison on physical x.
    # Since y+i*z is complex, m and -m are independent data.
    k = 2*np.pi*np.fft.fftfreq(step.n, d=step.h)
    return np.fft.fft(trace, axis=-1)/step.n*np.exp(-1j*step.positions[:,0,None]*k)


def write_history(path, step, y, k, rotated=None):
    r, w, closure = audit_history(step, y, k)
    arrays = dict(fields=y, modes=spatial_modes(step, y), k=k,
                  raw_sensor=np.stack([sensor(b) for b in y[:-1,1]]),
                  normalized_original_residual=r, work_over_initial_energy=w,
                  accumulated_energy_defect=closure)
    if rotated is not None:
        arrays['rotated_fields'] = rotated
        arrays['rotated_modes'] = spatial_modes(step, rotated)
    np.savez_compressed(path, **arrays)
    return dict(max_original_residual=float(np.max(r)), net_work=float(np.sum(w)),
                max_step_work=float(np.max(w)), max_energy_defect=float(np.max(abs(closure))))


def wiring(out):
    # The sideband here supplies independent variation for placement (it
    # is separate from the much smaller linearity probes). A common live
    # time series K(x,n) can be replayed for both transverse orientations
    # without rerunning the selector on the rotated fields.
    step = WaveStep(2, 1, .125, 'saturating')
    x = initial('wave', step.n)
    x[1] += np.max(abs(x[1]))/16*np.exp(3j*K0*step.positions[1])
    y, k = record_history(step, x, 144)
    rotated, _ = record_history(step, x*np.exp(1j*ANGLE), 144, prescribed=k)
    fault, _ = record_history(step, x, 144, prescribed=k, shift=1)
    correct = write_history(out/'shared-history.npz', step, y, k, rotated)
    rotated_audit = audit_history(step, rotated, k)
    fault_audit = write_history(out/'shifted-coefficient-fault.npz', step, fault, k)
    fault_residual = audit_history(step, fault, k)[0]
    covariance = np.max(abs(rotated-y*np.exp(1j*ANGLE))/np.max(abs(x),axis=1)[:,None])
    peak_faraday = float(np.max(fault_residual[:,1]))
    variation = float(np.max(np.ptp(k, axis=1)))
    passed = (covariance < HISTORY_TOL and correct['max_original_residual'] < HISTORY_TOL
              and np.max(rotated_audit[0]) < HISTORY_TOL and peak_faraday > HISTORY_TOL
              and variation > HISTORY_TOL and correct['max_energy_defect'] < HISTORY_TOL)
    return dict(status='PASS' if passed else 'FAIL', shared_rotation_error=float(covariance),
                one_corner_fault_faraday=peak_faraday, spatial_K_range=variation,
                fault_max_original_residual=fault_audit['max_original_residual'], **correct)


def signed_probes(out, name, step, mat):
    """Compare the sign-changing response against the physical-amplitude J.

    At push n the carrier is λⁿ x₀. Uniform amplitude scaling leaves χ
    unchanged and its derivative rescales inversely, cancelling the carrier
    in dK·C†B. Hence the co-rotating Jacobian is the same every step along
    the reference orbit. Large-amplitude separation can leave the linear
    regime. Only the first resolvable step is gated; archive the rest.
    """
    x = step.carrier
    phase = np.exp(1j*np.angle(step.multiplier))
    records = {}
    for mode in (3, step.n//2-1):
        for power in (30, 40):
            seed = np.max(abs(x[1]))*2.**(-power)
            direction = np.zeros_like(x)
            direction[1] = np.exp(1j*mode*K0*step.positions[1])
            plus, kp = record_history(step, x+seed*direction, 32)
            minus, km = record_history(step, x-seed*direction, 32)
            odd = (plus-minus)/(2*seed)
            expected = physical_to_real(direction)
            size, errors = [], []
            for j in range(1, len(odd)):
                expected = mat@expected
                truth = (phase**j)*real_to_physical(expected, step.n)
                size.append(float(np.max(abs(truth))))
                errors.append(float(np.max(abs(odd[j]-truth))/size[-1]))
            # Subtracting two rounded O(|carrier|) states to measure a
            # signal O(seed) incurs O(u |carrier|/seed) relative error.
            # The larger seed also has a finite O(seed²) secant error.
            floor = float(128*EPS*np.max(abs(x))/(seed*size[0]))
            resolved = floor < 1
            verdict = ('SKIPPED' if not resolved else
                       'PASS' if errors[0] <= floor+RADIUS_TOL else 'FAIL')
            tag = f'm{mode}-eps2minus{power}'
            records[tag] = dict(status=verdict, one_step_secant_floor=floor,
                                relative_tangent_errors=errors, tangent_gains=size,
                                measured_gains=np.max(abs(odd[1:]),axis=(1,2)).tolist())
            residual_plus, work_plus, closure_plus = audit_history(step, plus, kp)
            residual_minus, work_minus, closure_minus = audit_history(step, minus, km)
            np.savez_compressed(out/f'{name}-{tag}.npz', plus=plus, minus=minus, odd_modes=spatial_modes(step, odd),
                                plus_K=kp, minus_K=km, plus_residual=residual_plus, minus_residual=residual_minus,
                                plus_work=work_plus, minus_work=work_minus,
                                plus_energy_defect=closure_plus, minus_energy_defect=closure_minus)
    return records


def run_screen(out, archive):
    original = json.loads(archive.read_text())['trials']
    out.mkdir()
    reports = {}
    historical_checks = []
    locations = [(grid, time) for grid in (1, 2) for time in (1, 2)]
    # Complete the controls before evaluating the candidate. All statuses,
    # including the known saturating failures, are preserved individually.
    for law, cap in [('off',0.), ('raw',.125), ('saturating',.125), ('saturating',.25), ('plateau',.25)]:
        for grid,time in locations:
            step = WaveStep(grid, time, cap, law)
            key = f'{law}-a{cap:g}-g{grid}-t{time}'
            report, mat = spectra(step)
            if law == 'saturating':
                expected = original[str(cap)]['rows'][f'wave-g{grid}-t{time}']['numerics']
                historical_checks.append(report['status'] == expected)
            elif law in ('off','raw'):
                historical_checks.append(report['status'] == 'PASS')
            if law in ('saturating','plateau','off'):
                x = initial('wave', step.n)
                y, k = record_history(step, x, 144*time)
                rotated, rotated_k = record_history(step, x*np.exp(1j*ANGLE), 144*time)
                original_eq = write_history(out/f'{key}-history.npz',step,y,k,rotated)
                cov = np.max(abs(y*np.exp(1j*ANGLE)-rotated)/np.max(abs(x),axis=1)[:,None],axis=(1,2))
                exceed = np.flatnonzero(cov>HISTORY_TOL)
                loss = None
                if len(exceed):
                    it = int(exceed[0])
                    difference = (rotated[it]-y[it]*np.exp(1j*ANGLE))/np.max(abs(x),axis=1)[:,None]
                    component, site = np.unravel_index(np.argmax(abs(difference)), difference.shape)
                    index = int(np.argmax(abs(np.fft.fft(difference[component]))))
                    loss = dict(step=it, group=('E','B','v_e','v_i')[component], site=int(site),
                                signed_spatial_mode=index if index<(step.n+1)//2 else index-step.n)
                report['history'] = dict(first_rotation_loss=loss,
                                         max_live_K_difference=float(np.max(abs(rotated_k-k))),
                                         peak_rotation_error=float(np.max(cov)), **original_eq)
                if law == 'off':
                    # An unrouted or spuriously active diffusion operator on the
                    # native control could otherwise pass the wave stability test.
                    historical_checks.append(not len(exceed) and original_eq['net_work']==0
                        and original_eq['max_step_work']==0 and original_eq['max_energy_defect']<HISTORY_TOL
                        and original_eq['max_original_residual']<HISTORY_TOL)
            if grid==2 and law in ('saturating','plateau','off'):
                report['signed_probes'] = signed_probes(out, key, step, mat)
            reports[key] = report
            print(key, report['status'], report['absolute_radius'], flush=True)
    placement = wiring(out)
    # The selection and gates in campaign are shared with the archived
    # baseline. A below-floor native front carries no suppression verdict.
    candidate = campaign(.25, lambda b: activation(sensor(b), 'plateau'))
    spectral = [r['status'] for k,r in reports.items() if k.startswith('plateau-')]
    probes = [p['status'] for r in reports.values() for p in r.get('signed_probes',{}).values()]
    gates = spectral+probes+[placement['status'], candidate['status']]
    if not all(historical_checks) or 'ERROR' in gates:
        status = 'ERROR'
    elif 'FAIL' in gates:
        status = 'FAIL'
    elif 'SKIPPED' in gates:
        status = 'SKIPPED'
    else:
        status = 'PASS'
    # A below-floor front is unscored by the original card. The summary
    # keeps that SKIPPED verdict while permitting a linked successor if
    # every *applicable* row (including every numerical row) passed.
    front_scores = [r['physical'] for name,r in candidate['rows'].items() if name.startswith('front-')]
    linked_eligible = (all(historical_checks) and all(s=='PASS' for s in spectral+probes)
                       and placement['status']=='PASS' and 'PASS' in front_scores
                       and all(row['numerics']=='PASS' and row['physical']!='FAIL'
                               for row in candidate['rows'].values()))
    result = dict(status=status, linked_trial_eligible=linked_eligible,
                  counts_historical=[sum(historical_checks),len(historical_checks)],
                  frozen_radius_tolerance=RADIUS_TOL, spectral=reports, wiring=placement, candidate=candidate)
    with (out/'feedback.json').open('x') as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write('\n')
    print('overall',status,'paired physical screen',candidate['status'])
    return status


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('new_output_directory', type=Path)
    parser.add_argument('archived_saturating_results', type=Path)
    args = parser.parse_args()
    try:
        status = run_screen(args.new_output_directory, args.archived_saturating_results)
    except (OSError, ValueError, KeyError, IndexError, ArithmeticError, RuntimeError, np.linalg.LinAlgError) as error:
        # A missing archive, occupied output path or invalid numerical input
        # cannot establish a physical failure. Leave partial evidence intact.
        print(f'ERROR: {error}', file=sys.stderr)
        raise SystemExit(2)
    raise SystemExit({'PASS':0,'FAIL':1,'ERROR':2,'SKIPPED':3}[status])
