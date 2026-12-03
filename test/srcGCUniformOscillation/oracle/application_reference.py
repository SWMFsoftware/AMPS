"""Independent parallel dispersion and alias diagnostics for the SW-1 pilot.

Velocities are in c_sim, lengths in d_i, frequencies in |Omega_i| unless
specified. Positive k is along B. The signed frequency convention is
exp(i k x - i omega t). The right-hand electric phasor is (0, 1, i).
"""
import itertools
import math

import numpy as np


def sw1():
    """Convert the declared SW-1 SI inputs into the adapter's code scales.

    Use d_i = sqrt(m_i/(mu_0 n q_i^2)), Omega_i = q_i |B|/m_i and
    v_t = sqrt(T/m) with T in joules. With lengths in d_i and velocities
    in c_sim, the numeric cyclotron frequency is v_A/c_sim. The nominal
    advective step is dt = 0.25 * (d_i/2)/|U| for the common base mesh.
    """
    charge, proton = 1.602e-19, 1.673e-27
    b, n, c_sim = 5e-9, 5e6, 8e6
    alfven = b / math.sqrt(4e-7 * math.pi * n * proton)
    return {
        "di_m": math.sqrt(proton / (4e-7 * math.pi * n * charge**2)),
        "omega_i_rad_s": charge * b / proton,
        "c_sim_m_s": c_sim,
        "alfven_over_c": alfven / c_sim,
        "wind_over_c": 4e5 / c_sim,
        "electron_vt_over_c": math.sqrt(12 * charge / (proton / 100)) / c_sim,
        "ion_vt_over_c": math.sqrt(8 * charge / proton) / c_sim,
        "dt_omega_i": 0.25 * 0.5 * alfven / 4e5,
    }


def weideman_coefficients(order=32):
    """Fourier coefficients for Weideman's upper-half-plane rational form."""
    # Map the real line to the sample circle with t = L tan(theta/2).
    # The shifted FFT integrates the weighted Gaussian for the polynomial
    # coefficients. The endpoint at |t|=infinity has zero weight.
    samples = 2 * order
    scale = math.sqrt(order / math.sqrt(2))
    t = scale * np.tan(np.arange(-samples + 1, samples) * math.pi / (2 * samples))
    f = np.r_[0.0, np.exp(-t * t) * (scale * scale + t * t)]
    a = np.fft.fft(np.fft.fftshift(f)).real / len(f)
    return scale, a[1:order + 1][::-1]


_SCALE, _A = weideman_coefficients()


def plasma_z(z):
    """Landau-continued Z(z) = i sqrt(pi) w(z), including damped roots."""
    z = complex(z)
    if z.imag < 0:
        # w(z)+w(-z) = 2 exp(-z^2). This is the analytic continuation of
        # the response, rather than the lower-half-plane real-axis integral.
        return 2j * math.sqrt(math.pi) * np.exp(-z*z) - plasma_z(-z)
    den = _SCALE - 1j*z
    w = 2*np.polyval(_A, (_SCALE + 1j*z)/den)/den**2 + 1/(math.sqrt(math.pi)*den)
    return 1j * math.sqrt(math.pi) * w


def electrostatic(omega, k, populations):
    """Parallel Maxwellian dielectric for independent physical roots.

    Each tuple is (omega_p, drift, v_t), with frequencies, k and
    velocities in consistent units. Susceptibility is
    (omega_p/(k*v_t))^2 (1 + zeta*Z(zeta)), for v_t = sqrt(T/m).
    """
    if k <= 0:
        raise ValueError("parallel dielectric expects k > 0")
    total = 1.0 + 0j
    for plasma, drift, vt in populations:
        zeta = (omega - k*drift)/(math.sqrt(2)*k*vt)
        total += (plasma/(k*vt))**2 * (1 + zeta*plasma_z(zeta))
    return total


def ion_transverse(omega, k, ion_vt, drift=0.0, helicity=1):
    """Full-orbit proton contribution divided by omega_pi^2.

    Set omega_pi=1, use an explicit signed cyclotron rate and refer the ion
    distribution to its drift. Magnetic forcing from the translating bulk
    is included in the (omega-kU) numerator for parallel propagation.
    """
    normal = sw1()
    # omega and signed ion cyclotron frequency are in |Omega_i|.
    # The normalized Doppler term is k U/(v_A/c_sim).
    nu = omega - k*drift/normal["alfven_over_c"]
    thermal = math.sqrt(2)*k*ion_vt/normal["alfven_over_c"]
    if thermal == 0:
        return -nu/(nu + helicity)
    return nu/thermal*plasma_z((nu + helicity)/thermal)


def transverse(omega, k, *, ion_vt, drift=0.0, helicity=1, gc=True):
    """Cold-electron / warm-ion transverse dispersion divided by omega_pi^2.

    The isotropic, uniform GC transverse susceptibility keeps the Hall and
    polarization terms of -omega_pe^2 * nu/(nu+sigma Omega_e). Intrinsic
    magnetization cancels the isotropic pressure-curvature term in this
    parallel continuum limit. The full-orbit electron comparison keeps the
    cold electron cyclotron denominator. Supply a separate discrete
    calibration before applying this continuum model to grid modes.
    """
    normal = sw1()
    va = normal["alfven_over_c"]
    nu = omega - k*drift/va
    cyclotron = -100*helicity
    if gc:
        # Low-frequency expansion in nu/Omega_e. The first power is the
        # Hall response and the second is the polarization response.
        electrons = 100*(-nu/cyclotron+(nu/cyclotron)**2)
    else:
        electrons = -100*nu/(nu+cyclotron)
    return (va*omega)**2 - k*k + electrons + ion_transverse(omega,k,ion_vt,drift,helicity)


def root(function, initial):
    """Local complex Newton solve near a nominated branch seed.

    For this analytic dispersion a centered perturbation along the real
    axis estimates dD/domega. The absolute residual is a condition on
    the normalized dispersion equation. Other branches require other seeds.
    """
    x = complex(initial)
    for _ in range(30):
        f = function(x)
        if abs(f) < 1e-12:
            return x
        eps = 1e-5*max(1, abs(x))
        slope = (function(x+eps)-function(x-eps))/(2*eps)
        if abs(slope) == 0:
            break
        x -= f/slope
    raise ValueError("dispersion root did not converge")


def parallel_reference():
    """Warm rest and moving comparison roots plus the cold branch control."""
    normal = sw1()
    k = 2*math.pi/16
    vt = normal["ion_vt_over_c"]
    u = normal["wind_over_c"]
    stable = root(lambda z: transverse(z, k, ion_vt=vt), k)
    cold = root(lambda z: transverse(z, k, ion_vt=0.0), k)
    moving = root(lambda z: transverse(z, k, ion_vt=vt, drift=u), stable + k*u/normal["alfven_over_c"])
    reference = root(lambda z: transverse(z, k, ion_vt=vt, gc=False), stable)
    return {
        "scope": "parallel continuum GC Hall/polarization and warm full-orbit ion response",
        "mode": [1, 0, 0],
        "k_di": k,
        "eigenvector": {"Ey": [1, 0], "Ez": [0, 1]},
        "stable_rest_omega_over_omega_i": [stable.real, stable.imag],
        "cold_seed_baseline_omega_over_omega_i": [cold.real, cold.imag],
        "drifting_ion_branch_omega_over_omega_i": [moving.real, moving.imag],
        "cold_full_orbit_electron_comparison": [reference.real, reference.imag],
        "polarization": "right-handed, B parallel to x",
        "stage_a_wave_verdict": "pending linked signed-seed calibration",
    }


def discrete_curl(kh, h):
    """Real symbol of the compact staggered curl derivative after phase alignment.

    The derivative itself carries i. Its stencil differences along each
    axis and uses four-point averaging transverse to it, giving
    (2/h) sin(k_d h/2) cos(k_a h/2) cos(k_b h/2).
    """
    a = np.asarray(kh)/2
    cosine = np.cos(a)
    return 2/h*np.sin(a)*cosine[[1,2,0]]*cosine[[2,0,1]]


def alias_candidates(mode, shape, spacing, dt, flow, order=3):
    """Nominate CIC spatial aliases near the vacuum midpoint branch.

    Speeds are in c_sim and the returned frequencies are in 1/(d_i/c_sim).
    This is a nomination diagnostic. The magnetized warm-plasma branch
    and the numerical coupling require the Stage-A/Stage-C comparisons.
    """
    kh = 2*np.pi*np.asarray(mode)/shape
    d = discrete_curl(kh,spacing)
    omega = 2/dt*math.atan(np.linalg.norm(d)*dt/2)
    aliases = np.asarray(list(itertools.product(range(-order, order+1), repeat=3)))
    aliases = aliases[np.any(aliases,axis=1)]
    phase = kh + 2*np.pi*aliases
    frequencies = phase @ flow / spacing
    spacing_in_time = 2*np.pi/dt
    # Temporal aliases differ by 2*pi/dt. Compare the wrapped frequency
    # mismatch for each nonzero spatial alias. CIC gather times deposit
    # gives the fourth power of the sinc factor in each direction.
    separation = (omega-frequencies+spacing_in_time/2) % spacing_in_time-spacing_in_time/2
    weights = np.prod(np.sinc(phase/(2*np.pi))**4,axis=1)
    ordered = sorted((float(abs(err)), float(weight), alias.tolist())
                     for err,weight,alias in zip(separation,weights,aliases) if weight>1e-12)
    return {"vacuum_midpoint_omega": omega, "alias_order": order, "closest": ordered[:4],
            "cic_alias_weight_sum": float(np.sum(weights))}
