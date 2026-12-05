"""Integer-state full-orbit kinetic energy partition on the SW-1 mesh."""
import numpy as np

from application_screen import load_run


TERMS = ('box_bulk', 'between_cells', 'within_cells')
DIRECTIONS = ('parallel', 'perpendicular_sum')


def partition(rows):
    """Return mass, number, projected momentum, and a [term, direction] energy.

    One row per physical cell: marker count, represented mass, three means
    in the (b0, y, b0 cross y) basis, and two centered second moments.
    The latter already include represented mass. The centered sum in the
    transverse plane contains both degrees of freedom; all channels use the
    kinetic-energy factor 1/2, including the parallel channel.

    Direct centering of the cell means resolves small differences in a
    wind with large common flow. Computing between = total - bulk - within
    would make the kinetic closure tautological and lose this check.
    """
    count, mass = rows[:, 0], rows[:, 1]
    velocity, centered = rows[:, 2:5], rows[:, 5:7]
    empty = count == 0
    if (not np.isfinite(rows).all() or (count < 0).any() or (count != np.floor(count)).any()
            or (rows[empty, 1:] != 0).any() or (mass[~empty] <= 0).any()
            or (centered < 0).any() or (centered[count == 1] != 0).any()):
        raise ValueError('invalid cell population, mass or centered moment')
    total_mass = mass.sum()
    if total_mass <= 0:
        raise ValueError('empty species population')
    momentum = mass @ velocity
    mean = momentum / total_mass
    bulk = 0.5 * total_mass * mean**2
    between = 0.5 * (mass @ ((velocity - mean)**2))
    return (total_mass, count.sum(), momentum,
            np.array([[bulk[0], bulk[1:].sum()], [between[0], between[1:].sum()],
                      0.5 * centered.sum(axis=0)]))


def measure(folder, info, frames, certify):
    """Independently compare the new records with the original Cartesian sums.

    APP_MOMENTS sums the raw marker velocities in the grid frame. Rotate
    those global sums only after the MPI reduction. Independently the new
    observer rotates each velocity *before* updating weighted cell means and
    Welford variances. Their agreement tests both mass factors and projection.
    """
    _, _, _, records = load_run(folder)
    setup = records['APP_SETUP'][()]
    nx, ny, nz, steps = map(int, setup[:4])
    masses = setup[12:14]
    wind, electron_thermal, ion_thermal = setup[14:17]
    # The declared case fixes b=(1,0,1)/sqrt(2). Rows map Cartesian
    # velocities to components along b, y and b cross y respectively.
    b = np.sqrt(0.5)
    projection = np.array([[b, 0., b], [0., 1., 0.], [-b, 0., b]])
    history = np.empty((steps+1, 2, len(TERMS), len(DIRECTIONS)))
    errors = {}

    def check(name, difference, scale, limit):
        error = certify(name, difference, scale, limit)
        errors[name] = max(errors.get(name, 0.), error)

    source = folder/'sw1-cell-energy.bin'
    for t, frame in enumerate(frames(source, (nz, ny, nx), steps+1, version=2, columns=15, first=0)):
        for s, (particle_mass, thermal) in enumerate(zip(masses, (electron_thermal, ion_thermal))):
            cells = frame[..., 7*s:7*s+7].reshape(-1, 7)
            mass, count, momentum, energies = partition(cells)
            row = records['APP_MOMENTS'][t, s]
            ref_mass = particle_mass * row[1]
            if count != row[0] or (t == 0 and (cells[:,0] != 64).any()):
                raise ValueError(f'wrong population at state {t}, species {s}')
            check('represented mass', mass-ref_mass, ref_mass, 1e-12)
            # At zero imposed charge level all particles of a species carry
            # its base weight on this uniform grid, also after cell crossing.
            marker_mass = ref_mass / row[0]
            check('mass per cell', cells[:,1]-cells[:,0]*marker_mass,
                  marker_mass*max(1., cells[:,0].max()), 1e-12)
            ref_momentum = projection @ (particle_mass * row[3:6])
            check('momentum', momentum-ref_momentum, ref_mass*max(wind, thermal), 1e-12)
            # Project the Cartesian raw second-moment tensor. For this b,
            # <v_parallel²> = (<vx²> + 2<vx vz> + <vz²>)/2.
            parallel = 0.25 * particle_mass * (row[6]+2*row[13]+row[8])
            kinetic = np.array([parallel, row[11]-parallel])
            bulk = 0.5 * ref_momentum**2 / ref_mass
            ref_bulk = np.array([bulk[0], bulk[1:].sum()])
            scale = info['energy_scale']
            check('kinetic by direction', energies.sum(axis=0)-kinetic, scale, 1e-10)
            check('global bulk', energies[0]-ref_bulk, scale, 1e-10)
            check('centered by direction', energies[1:].sum(axis=0)-(kinetic-ref_bulk), scale, 1e-10)
            if t == 0:
                check('quiet launch between cells', energies[1], scale, 1e-10)
            history[t, s] = energies
    return history, errors


def contrast(left, right, resolution):
    """Compare launch-relative energy histories at equal integer states.

    Fractions use the signed global-spread contrast (between plus within).
    A denominator inside the two-run accounting resolution has no reported
    fraction. Occupancy noise and subcell shear remain part of these
    mesh-scale moments; this bookkeeping does not measure entropy.
    """
    diff = (left-left[0]) - (right-right[0])
    onset = np.full(diff.shape[1:], -1, dtype=int)
    for index in np.ndindex(onset.shape):
        resolved = np.flatnonzero(abs(diff[(slice(None),)+index]) > resolution)
        if resolved.size:
            onset[index] = resolved[0]
    # Report parallel, perpendicular and their sum. Perpendicular is the
    # sum over two degrees of freedom in both numerator and denominator.
    final = diff[-1]
    final = np.concatenate((final, final.sum(axis=-1, keepdims=True)), axis=-1)
    fractions = []
    for s in range(2):
        spread = final[s,1]+final[s,2]
        fractions.append([float(x/y) if abs(y)>resolution else None for x,y in zip(final[s,2],spread)])
    return dict(resolution=resolution, onset=onset.tolist(), final=final.tolist(),
                within_fraction_of_spread=fractions, per_state=diff.tolist())
