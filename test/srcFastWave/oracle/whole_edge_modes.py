"""Uniform-grid cold fast-branch dispersion for a 3-D whole-edge reconstruction."""
from itertools import product
from functools import lru_cache
from types import SimpleNamespace

import numpy as np
from fw_bloch import B0, SPECIES, generator, physical_mode
from whole_edge_reconstruction import WholeEdgeLine


def curl_symbol(d):
    """Positive Cartesian normals, so curl(E)_x = d_y E_z - d_z E_y."""
    x,y,z = d
    return np.array([[0,-z,y],[z,0,-x],[-y,x,0]],dtype=complex)


def fast_frequency(model):
    # Restrict to the propagating positive cold branches below the ion
    # cyclotron frequency of this fixture. The faster root continues the
    # perpendicular fast wave. Site-local free gyro modes have no net field
    # and can otherwise be mistaken for extra plasma-wave roots.
    matrix,_ = generator(model)
    w, vectors = np.linalg.eig(1j*matrix)
    omega_i = abs(SPECIES[0][0]*B0/SPECIES[0][1])
    active = (w.real > 1e-5) & (w.real < .99*omega_i) & (np.linalg.norm(vectors[:6],axis=0)>1e-6)
    if not np.any(active) or np.max(np.abs(w[active].imag)) > 1e-11:
        raise ValueError("cannot resolve cold fast branch")
    return float(max(w[active].real))


def discrete_model(k, h, lifted, particle_sites=None):
    # Use a seven-cell strip to evaluate just the interior cell of a Bloch
    # mode. Its three neighboring phase factors are exact for arbitrary kh,
    # regardless of the auxiliary strip length. The same one-dimensional
    # factors build every tensor metric and every particle interpolation.
    line = WholeEdgeLine(np.full(7,h))
    phases = np.exp(1j*(np.arange(7)[:,None]-3)*k*h)

    def factors(t):
        if not lifted:
            nodal = 1-t[:,None]+t[:,None]*np.exp(1j*k*h)
            integral = np.full_like(nodal,1/h)
            return nodal,integral
        n,i = line.maps(t)
        rows = slice(3*len(t),4*len(t))
        return n[rows]@phases, i[rows]@phases

    t,weights = np.polynomial.legendre.leggauss(4)
    n, i = factors((t+1)/2)
    mn = weights @ np.abs(n)**2 / 2
    mi = weights @ np.abs(i)**2 / 2
    em = [mi[d]*mn[(d+1)%3]*mn[(d+2)%3]*h**3 for d in range(3)]
    bm = [mn[d]*mi[(d+1)%3]*mi[(d+2)%3]*h**3 for d in range(3)]
    # Integrate reconstructed fields over one cell for the Cartesian
    # observer. Raw cochains remain lower-cell-anchored line and surface
    # integrals. The product is separable on a uniform periodic lattice.
    nodal_mean = weights @ n / 2
    interval_mean = weights @ i / 2
    mean_e = [interval_mean[d]*nodal_mean[(d+1)%3]*nodal_mean[(d+2)%3] for d in range(3)]
    mean_b = [nodal_mean[d]*interval_mean[(d+1)%3]*interval_mean[(d+2)%3] for d in range(3)]
    if particle_sites is None:
        abscissa = (np.polynomial.legendre.leggauss(2)[0]+1)/2
        particle_sites = list(product(abscissa, repeat=3))
    points, indices = np.unique(np.asarray(particle_sites).ravel(), return_inverse=True)
    n, i = factors(points)
    gather = [np.diag([i[p[d],d]*n[p[(d+1)%3],(d+1)%3]*n[p[(d+2)%3],(d+2)%3]
                       for d in range(3)]) for p in indices.reshape(-1,3)]
    return SimpleNamespace(h=h,k=k,sites=particle_sites,ne=3,nf=3,ME=np.diag(em),MB=np.diag(bm),
                           C=curl_symbol(np.expm1(1j*k*h)),gather=np.array(gather),
                           cell_mean_E=np.diag(mean_e),cell_mean_B=np.diag(mean_b))


def dispersion():
    from score_analytic_wave import continuum
    magnitude, axial_reference, *_ = continuum()
    rows = []
    for direction in ((1,0,0),(2,1,0),(2,1,1)):
        k = magnitude*np.array(direction)/np.linalg.norm(direction)
        # Continuum Maxwell plus one cold momentum vector per species, using
        # i k × for curl and physical E and B as variables. No spatial basis,
        # particle shape or midpoint time error enters this reference.
        model = SimpleNamespace(h=1., k=k, sites=[0], ne=3,nf=3, ME=np.eye(3),MB=np.eye(3),
                                C=curl_symbol(1j*k),gather=np.array([np.eye(3)]))
        reference = fast_frequency(model)
        if direction==(1,0,0) and abs(reference/axial_reference-1)>1e-12:
            raise ValueError("axial cold dielectric and continuum mode disagree")
        for h in (1.,.5,.25):
            raw = fast_frequency(discrete_model(k,h,False))
            lifted = fast_frequency(discrete_model(k,h,True))
            rows.append(dict(direction=direction, h=h, continuum=reference, original=raw/reference-1,
                             lift=lifted/reference-1))
    return rows


@lru_cache(maxsize=16)
def axial_calibration(method,h,vacuum,dt):
    """Discrete frequency and *probe* impedance for outgoing/incoming separation.

    The compact observer subtracts oppositely travelling waves on each
    side of a refinement interface. Reusing the impedance of the original
    point readout after changing its reconstruction would create a false
    reflected signal even in a uniform plasma.
    """
    from score_analytic_wave import continuum
    from compact_packet import calibration
    if method == 'whole-edge':
        return calibration(method,h,vacuum,dt)
    if method not in ('probe','lift'):
        raise ValueError('unknown whole-edge observer')
    # For periodic whole-edge measures, at the left observation plane
    # E_y=e_y/h, B_z=b_z/h² times the dimensionless recovery factor
    # of the three adjacent cell means. The other two coordinates have
    # zero wavenumber. Positive Fourier convention is exp(i kx-i wt).
    f,k,z = calibration('whole-edge',h,vacuum,dt)
    q = np.exp(1j*k*h)
    recovery = 1/(3*q) + 5/6 - q/6
    if method == 'probe':
        return f,k,z*recovery
    frequency, impedance = [],[]
    for wave, transfer in zip(k,recovery):
        grid = discrete_model(np.array([wave,0.,0.]),h,True)
        if vacuum:
            cy = grid.C[2,1]
            omega = abs(cy)*np.sqrt(grid.MB[2,2]/grid.ME[1,1])
            b_over_e = cy/(1j*omega)
        else:
            matrix,_ = generator(grid)
            om, index, vectors = physical_mode(matrix,continuum(wave)[1])
            omega = om[index].real
            b_over_e = vectors[5,index]/vectors[1,index]
        frequency.append(2/dt*np.arctan(dt*omega/2))
        impedance.append(b_over_e*transfer/h)
    return np.array(frequency),k,np.array(impedance)
