"""Resolved, finite-time magnetic feedback on the stationary two-frame slab.

The common energy-coordinate finite volume geometry is independent of native
B9's pitch-node process. A host interval uses its immutable bin energies for
all particle scattering. Each emitting/receiving bin gets its own signed
work and a single atomic end-of-interval update. All energies are magnetic J
except the explicitly labelled particle kinetic work, which pays twice that
amount with opposite sign. No spacecraft data enter this controlled solver.
"""
from dataclasses import dataclass
import json
import math

import numpy as np
from scipy import sparse
from scipy.integrate import quad

from solar_orbiter_joint_continuum import phase_grid, uniformized_step
from solar_orbiter_qualification import PHYSICS


@dataclass
class SlabState:
    population: np.ndarray   # host-time populations divided by n_wave V
    magnetic_J: np.ndarray   # flat order (+, k_0..k_last), then (-, k_0..k_last)


class InfeasibleReservoir(Exception):
    """A scored batch cannot be published on its finite magnetic resources."""
    def __init__(self, index, stored, requested):
        self.index = index
        self.stored_J = stored
        self.requested_J = requested
        super().__init__(f"Bin {index}: {stored:.17g} J + {requested:.17g} J is negative")


class ResolvedSlab:
    def __init__(self, cells, plus_fraction=.75, epsilon=.2, prepared=1, density=250.,
                 minus_axis_offset_cells=0.):
        """Prepare the shell, clipped physical B6 shape, and unit-energy links.

        On either emitting orbit k(y) = C/|y-y_center|, where y is opposite
        branch kinetic energy in units of m v0². Split each weak derivative
        strip at all actual native k edges before integrating D'(y). A node
        interval can contain contributions from several bins. Each partial
        conductance then pays precisely its own bin and scales only with W_j.
        """
        if not math.isfinite(density) or density <= 0:
            raise ValueError("positive finite wave-frame SEP number density required")
        self.grid = phase_grid(cells, plus_fraction, prepared, epsilon, 0.,
                               minus_axis_offset_cells=minus_axis_offset_cells)
        grid = self.grid
        deck = grid.deck
        v0 = deck["speed_m_per_s"]
        va = deck["alfven_m_per_s"]
        ga = 1/math.sqrt(1-(va/deck["light_speed_m_per_s"])**2)
        m = float(deck["physical_proton"]["mass_kg"])
        omega = float(deck["physical_proton"]["charge_c"])*float(deck["cell"]["field_t"])/m
        rho = m*float(deck["cell"]["number_density_per_m3"])
        volume = float(deck["cell"]["volume_m3"])
        self.count_scale = density*volume
        # Positive y change raises K_pl by m v0² h/(2 gamma_A) for either
        # branch. Particle count times -1/2 converts to magnetic joules.
        self.forward_payment = -self.count_scale*m*v0**2*grid.width/(4*ga)
        threshold = 2*ga**3*va*omega/v0**2
        band_low, band_high = map(float, deck["band_rad_per_m"])
        bend = float(deck["bendover_m"])
        owner = json.loads((PHYSICS/"b6_legacy_fixture.json").read_bytes())["legacy_grid"]
        self.bins = owner["centers"]
        lo, hi = map(float, (owner["min_k_per_m"], owner["max_k_per_m"]))
        self.edges_per_m = lo*np.exp((np.arange(self.bins+1)-.5)*math.log(hi/lo)/(self.bins-1))
        clipped = np.clip(self.edges_per_m, band_low, band_high)

        def shape(k):
            return (1+(bend*k)**2)**(-5/6)
        # Number of physical bins is fixed by the B6 owner. Off-support
        # bins store exactly zero; an unsupported positive seed is invalid.
        norms = np.array([quad(shape, a, b, epsabs=0, epsrel=1.e-12)[0] if b > a else 0.
                          for a, b in zip(clipped[:-1], clipped[1:])])
        fractions = norms/norms.sum()
        self.support = np.tile(norms > 0, 2)
        self.initial = SlabState(grid.initial.copy(), deck["initial_magnetic_J"]*np.r_[
            plus_fraction*fractions, (1-plus_fraction)*fractions])

        left_nodes, right_nodes, owners, coefficients = [], [], [], []
        prefactor = math.pi*omega/(2*rho*va**2*ga**2*volume*grid.width**2)
        for branch_index, orbit in enumerate(grid.orbits):
            positive = (orbit.lower+orbit.upper)/2 > orbit.center
            for j in np.flatnonzero(norms):
                near, far = threshold/clipped[j+1], threshold/clipped[j]
                low = np.maximum(orbit.lower, orbit.center+np.where(positive, near, -far))
                high = np.minimum(orbit.upper, orbit.center+np.where(positive, far, -near))
                active = high > low
                if not np.any(active):
                    continue
                midpoint, half = (high[active]+low[active])/2, (high[active]-low[active])/2
                angular_factor = np.zeros_like(half)
                center, slope = orbit.center[active], orbit.slope[active]
                for point in (midpoint-half/math.sqrt(3), midpoint+half/math.sqrt(3)):
                    x = (point-center)/slope
                    k = threshold/abs(point-center)
                    # D'_j ∝ (1-x²) k S(k) W_j/(gamma_A² ∫_j S dk).
                    # Weak derivative ∂_x y contributes the factor slope².
                    angular_factor += half/grid.width*(1-x*x)*k*shape(k)*slope**2
                coeff = prefactor*angular_factor/norms[j]
                if not np.all(np.isfinite(coeff)) or np.any(coeff < 0):
                    raise ArithmeticError("invalid partial conductance")
                left_nodes.append(orbit.left[active])
                right_nodes.append(orbit.right[active])
                owners.append(np.full(len(coeff), branch_index*self.bins+j, dtype=int))
                coefficients.append(coeff)
        self.left = np.concatenate(left_nodes)
        self.right = np.concatenate(right_nodes)
        self.owner = np.concatenate(owners)
        self.coefficient = np.concatenate(coefficients)

    def initial_bin_power(self):
        """Return magnetic J/s per bin at t=0 from phase-space current.

        F_i=N_i/J_i is the invariant phase density on the common mesh.
        The weak link's signed flux is kappa_j*(F_left-F_right). Comparing
        its spectrum with a separately integrated one-branch orbit is
        sensitive to a wrong bin owner even when the global sums conserve.
        """
        density = self.initial.population/self.grid.jacobian_mass
        flux = self.coefficient*self.initial.magnetic_J[self.owner]*(
            density[self.left]-density[self.right])
        return np.bincount(self.owner, self.forward_payment*flux,
                           minlength=2*self.bins).reshape(2, self.bins)


    def advance(self, previous, seconds, *, frozen):
        """Return a new accepted state and the signed proposed payment per bin.

        Use the positive Poisson mixture for dN/dt=G(W_old)N. The signed
        lower rows integrate dW_j/dt = -nV ΔK_pl/2 × (forward-backward
        number flux)_j in the SAME exponential. Holding the waves fixed
        removes the resulting work through an external reservoir. A negative
        candidate in the live arm returns a refusal with the original state
        untouched, including its population and every other spectral bin.
        """
        energy = previous.magnetic_J
        count = len(previous.population)
        if (not math.isfinite(seconds) or seconds <= 0 or energy.shape != (2*self.bins,)
                or previous.population.shape != self.grid.initial.shape or np.any(energy < 0)
                or np.any(energy[~self.support] != 0) or not np.all(np.isfinite(energy))
                or np.any(previous.population < 0) or not np.all(np.isfinite(previous.population))):
            raise ValueError("invalid slab state or batch length")
        kappa = self.coefficient*energy[self.owner]
        forward = kappa/self.grid.jacobian_mass[self.left]
        backward = kappa/self.grid.jacobian_mass[self.right]
        # The same line flux enters the conservative particle incidence
        # and the physically resonant reward row. Duplicate (i,j) entries
        # are summed by CSR when neighboring strips involve multiple bins.
        row = np.r_[self.right, self.left, self.left, self.right, count+self.owner, count+self.owner]
        col = np.r_[self.left, self.right, self.left, self.right, self.left, self.right]
        rates = np.r_[forward, backward, -forward, -backward,
                      self.forward_payment*forward, -self.forward_payment*backward]
        op = sparse.coo_matrix((rates, (row, col)), shape=(count+len(energy),)*2).tocsr()
        op.eliminate_zeros()
        frequency = float(-op.diagonal()[:count].min())
        if frequency > 0:
            frequency = np.nextafter(frequency, np.inf)
            transition = sparse.eye(op.shape[0], format="csr")+op/frequency
            if np.any(transition[:count,:count].data < 0):
                raise ArithmeticError("negative transition in the particle block")
        else:
            transition = None
        candidate = uniformized_step(transition, frequency, seconds,
                                     np.r_[previous.population, np.zeros_like(energy)])
        if not np.all(np.isfinite(candidate)) or np.any(candidate[:count] < 0):
            raise ArithmeticError("nonfinite or negative candidate particle state")
        request = candidate[count:]
        new_energy = energy.copy() if frozen else energy+request
        if not np.all(np.isfinite(new_energy)):
            raise ArithmeticError("nonfinite magnetic-energy readback")
        bad = np.flatnonzero(new_energy < 0)
        if len(bad):
            j = int(bad[0])
            raise InfeasibleReservoir(j, float(energy[j]), float(request[j]))
        return SlabState(candidate[:count], new_energy), request

    def history(self, host_step, duration=100., *, frozen):
        """Report per-bin receipts and independent before/after readbacks."""
        if not math.isfinite(host_step) or not math.isfinite(duration) or host_step <= 0:
            raise ValueError("finite cut and positive finite host step required")
        n_steps = round(duration/host_step)
        if n_steps < 1 or duration != host_step*n_steps:
            raise ValueError("cut must be exactly divisible by a positive host step")
        start = self.initial
        state = start
        requested = np.zeros_like(start.magnetic_J)
        cuts = []
        for step in range(n_steps):
            state, receipt = self.advance(state, host_step, frozen=frozen)
            requested += receipt
            by_branch = requested.reshape(2, self.bins).sum(axis=1)
            delta = state.population-start.population
            particle_work = self.count_scale*float(delta @ self.grid.kinetic_J)
            impulse = self.count_scale*float(delta @ self.grid.parallel_momentum)
            cuts.append(dict(seconds=(step+1)*host_step,
                             magnetic_would_receive_J=by_branch.tolist(),
                             decoded_particle_work_J=particle_work,
                             energy_residual_J=particle_work+2*by_branch.sum(),
                             impulse_residual_J=self.grid.deck["alfven_m_per_s"]*impulse
                                                + 2*(by_branch[0]-by_branch[1]),
                             count_residual=float(delta.sum()),
                             min_population_fraction=float(state.population.min()),
                             min_populated_wave_energy_J=float(state.magnetic_J[start.magnetic_J>0].min()),
                             bin_publish_error_J=float(np.max(abs(state.magnetic_J-start.magnetic_J-
                                                                 (0. if frozen else requested))))))
        return dict(cuts=cuts, initial_bin_J=start.magnetic_J.reshape(2, self.bins).tolist(),
                    final_bin_J=state.magnetic_J.reshape(2, self.bins).tolist(),
                    requested_bin_J=requested.reshape(2,self.bins).tolist(), frozen=frozen)
