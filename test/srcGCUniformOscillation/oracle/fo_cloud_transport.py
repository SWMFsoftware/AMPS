#!/usr/bin/env python3
"""Replay a complete full-orbit cloud trace, resolving both charge species and every cell.

Use a separate output directory. Production arrays are witnesses for the replay:
no charge or current from those files enters the trajectory integrals. All saved
maps are extensive, in signed elementary-charge units in the normalized fixture.
"""
import argparse
import itertools
import json
from pathlib import Path
import resource
import sys
import time

import numpy as np


OFFSETS = list(itertools.product((0, 1), repeat=3))
SIGN = np.array([-1., 1.])
CENTRE = np.array([4.125, 3.875, 4.125])
RADIUS = 1.0625
ROUND = 2.e-12


class InvalidTrace(ValueError):
    """Missing, incomplete, inconsistent or unsupported trajectory evidence."""


def need(ok, reason):
    if not ok:
        raise InvalidTrace(reason)


def peak(x):
    return float(np.max(np.abs(x), initial=0.))


def read_array(path, width=None):
    need(path.is_file() and path.stat().st_size % 8 == 0, f"missing/truncated {path}")
    a = np.fromfile(path, dtype=np.float64)
    need(np.isfinite(a).all(), f"nonfinite {path}")
    if width:
        need(a.size % width == 0, f"partial record in {path}")
        return a.reshape(-1, width)
    return a


def read_log(path, *, padded=False):
    header = None
    states, inventories, hits = {}, {}, {}
    ended = 0
    for line in path.read_text().splitlines():
        toks = line.split()
        if not toks or not toks[0].startswith('FO_CLOUD_'):
            continue
        kind = toks.pop(0)
        if kind == 'FO_CLOUD_V1':
            need(header is None and len(toks) == 8, "invalid/duplicate header")
            geom, mode, mesh, h, dt, count, last, ranks = toks
            header = geom, mode, int(mesh), float(h), float(dt), int(count), int(last), int(ranks)
        elif kind in ('FO_CLOUD_STATE', 'FO_CLOUD_INVENTORY'):
            dest = states if kind == 'FO_CLOUD_STATE' else inventories
            need(len(toks) == (6 if dest is states else 5), f"invalid {kind}")
            k = int(toks[0])
            need(k not in dest, f"repeated {kind} at {k}")
            dest[k] = np.array(toks[1:], dtype=float)
            need(np.isfinite(dest[k]).all(), f"nonfinite {kind}")
        elif kind == 'FO_CLOUD_HIT':
            need(len(toks) == 11, "incomplete hit record")
            k = int(toks[0])
            hits.setdefault(k, []).append([float(x) for x in toks[1:]])
        elif kind == 'FO_CLOUD_END':
            ended += 1
    need(header is not None and ended == 1, "missing header or unique completion")
    geom, mode, n, h, dt, count, last, ranks = header
    modes = ('native', 'relocate', 'relocate-box') if padded else ('native', 'project', 'prescribed')
    geometries = ('sphere', 'empty') if padded else ('sphere', 'empty', 'periodic')
    need(geom in geometries and mode in modes,
         "unsupported cloud geometry or current")
    length = 16. if padded else 8.
    need(2 <= n <= 64 and h*n == length and dt > 0 and count > 0 and ranks > 0 and last >= 2,
         "bad lattice, timestep or missing two-push interval")
    steps = set(range(last+1))
    need(set(states) == steps and (not inventories or set(inventories) == steps), "incomplete inventory/state")
    need(set(hits) <= steps-{0} and (not hits or geom == 'sphere'), "unexpected collection")
    return header, states, inventories, hits


def markers(run, k, ranks, length, *, physical=False):
    # An empty file is a legitimate rank with zero owners. A missing file
    # cannot stand for such a rank. MPI rank is never used as marker identity.
    prefix = "cloud-physical-particles" if physical else "cloud-particles"
    a = np.concatenate([read_array(run/f'{prefix}-{k}-{r}.bin', 9) for r in range(ranks)])
    order = np.argsort(a[:, 0])
    a = a[order]
    need(np.all(a[:, :2] == np.floor(a[:, :2])) and np.all(np.diff(a[:, 0]) > 0),
         f"nonintegral/duplicate marker ID or species at step {k}")
    need(np.all((a[:, 1] == 0) | (a[:, 1] == 1)) and np.all(a[:, 2] > 0), "invalid particle type/weight")
    need(np.all((a[:, 3:6] >= 0.) & (a[:, 3:6] <= length)), "endpoint outside simulation box")
    return a


class Mesh:
    def __init__(self, n, h, periodic):
        self.n, self.h, self.periodic = n, h, periodic
        self.side = n if periodic else n+1
        flat = np.arange(n**3)
        base = np.array([flat%n, (flat//n)%n, flat//n**2]).T
        self.cell_corner = {o: self.ids(base+o, self.side) for o in OFFSETS}

    def ids(self, ix, side):
        # Canonicalize each coordinate before flattening; that keeps periodic
        # normal faces single valued across a seam, including multiple wraps.
        if self.periodic:
            ix = ix % side
        else:
            ix = np.clip(ix, 0, side-1)
        return ix[:, 0] + side*(ix[:, 1] + side*ix[:, 2])

    def scatter(self, x, weight, species, centre):
        """Direct-centre or corner tensor CIC. Bounded centre support at an
        exterior face is normalized onto the nearest physical centre. This
        clamping does not apply to the internal spherical surface: the field
        and the retained-charge footprint there live on the Cartesian mesh."""
        z = x/self.h - (0.5 if centre else 0.)
        side = self.n if centre else self.side
        if not self.periodic:
            z = np.clip(z, 0., side-1.)
        base = np.floor(z).astype(int)
        frac = z-base
        out = np.zeros(2*side**3)
        for offset in OFFSETS:
            index = self.ids(base+offset, side) + species*side**3
            coeff = np.where(np.array(offset), frac, 1-frac).prod(axis=1)
            out += np.bincount(index, weight*coeff, minlength=len(out))
        return out.reshape(2, -1)

    def transfer(self, start, end, charge, species):
        """Exact line integral of the transverse centre hats on each straight leg.

        Between consecutive centre knots dS_i/dx = +/-1/h on the active
        interval. Thus integral q dx_d/h S_j S_k crosses the normal face at
        that interval's right centre index. Two Gauss samples integrate the
        quadratic transverse product exactly, including oblique paths. Cross
        all knots in unwrapped coordinates before folding a periodic face.
        """
        z0 = start/self.h-.5
        dz = (end-start)/self.h
        cuts = [np.zeros(len(start)), np.ones(len(start))]
        for d in range(3):
            lower = np.floor(np.minimum(z0[:, d], z0[:, d]+dz[:, d]))
            for j in range(1, 1+int(np.ceil(peak(dz[:, d])))):
                with np.errstate(invalid='ignore', divide='ignore'):
                    t = (lower+j-z0[:, d])/dz[:, d]
                cuts.append(np.where((t > 0) & (t < 1), t, 1.))
        cuts = np.sort(cuts, axis=0)
        out = np.zeros((3, 2*self.side**3))
        for a, b in zip(cuts[:-1], cuts[1:]):
            use = b > a
            if not np.any(use):
                continue
            span = (b[use]-a[use])[:, None]*dz[use]
            zm = z0[use]+((a[use]+b[use])*.5)[:, None]*dz[use]
            base = np.floor(zm).astype(int)
            quad = [zm-span/np.sqrt(12.), zm+span/np.sqrt(12.)]
            if self.periodic:
                frac = [pt-base for pt in quad]
            else:
                # A constant exterior plateau has zero derivative in its
                # normal direction. In either transverse direction it gives
                # its entire shape weight to a single exterior centre.
                base = np.clip(base, 0, self.n-1)
                frac = [np.clip(pt, 0., self.n-1.)-base for pt in quad]
            for d in range(3):
                u, v = (d+1)%3, (d+2)%3
                current = charge[use]*span[:, d]
                if not self.periodic:
                    current = np.where((zm[:, d]>=0) & (zm[:, d]<self.n-1), current, 0.)
                for ou, ov in itertools.product((0, 1), repeat=2):
                    ix = base.copy()
                    ix[:, u] += ou
                    ix[:, v] += ov
                    ix[:, d] += 1
                    indices = self.ids(ix, self.side)+species[use]*self.side**3
                    coeff = sum((f[:, u] if ou else 1-f[:, u]) *
                                (f[:, v] if ov else 1-f[:, v]) for f in frac)*.5
                    out[d] += np.bincount(indices, current*coeff, minlength=out.shape[1])
        return out.reshape(3, 2, -1).transpose(1, 0, 2)

    def incidence(self, face):
        """Sum outgoing integrated face charges. No time or area multiplier."""
        out = np.zeros((2, self.n**3))
        for d in range(3):
            offset = tuple(int(i==d) for i in range(3))
            out += face[:, d, self.cell_corner[offset]] - face[:, d, self.cell_corner[(0, 0, 0)]]
        return out

    def native_flux(self, old, kick, dt):
        """Outward one-step native current in extensive charge units. The
        Lapenta mover's actual midpoint velocity is (v_old+v_kick)/2. Even on
        absorption the solve has seen the untruncated kicked speed, scattered
        at the old position. The four corners on a face carry equal weights
        in div_h. Multiplying charge-density current by area*time gives dt/h
        times the corner sum with represented physical charge included."""
        sp = old[:, 1].astype(int)
        q = old[:, 2]*SIGN[sp]
        out = np.zeros((2, self.n**3))
        for d in range(3):
            vel = (old[:, 6+d]+kick[:, d])*.5
            j = self.scatter(old[:, 3:6], q*vel, sp, False)
            for offset in OFFSETS:
                out += ((1 if offset[d] else -1)*dt/(4*self.h))*j[:, self.cell_corner[offset]]
        return out


def recover(old, new, events, mesh, dt, *, sphere_centre=CENTRE):
    # The join is by stable marker key across owners. A lost ID is legal only
    # when the sphere callback supplies a real first-contact event. Counting
    # missing IDs as wall hits or reconnecting paths by nearest position can
    # conserve global charge while manufacturing local transport.
    ids = old[:, 0]
    idx = np.searchsorted(ids, new[:, 0])
    need((idx < len(ids)).all() and np.array_equal(ids[idx], new[:, 0]), "unbooked injected marker")
    need(np.array_equal(old[idx, 1:3], new[:, 1:3]), "species or represented charge changed across owners")
    live = np.zeros(len(old), dtype=bool)
    live[idx] = True
    kick = np.empty((len(old), 3))
    end = np.empty_like(kick)
    kick[idx] = new[:, 6:9]
    predicted = old[idx, 3:6]+dt*kick[idx]
    mismatch = new[:, 3:6]-predicted
    if mesh.periodic:
        mismatch -= mesh.n*mesh.h*np.rint(mismatch/(mesh.n*mesh.h))
    need(peak(mismatch) < ROUND*mesh.h, "unrecorded path break or changed periodic displacement")
    end[idx] = predicted if mesh.periodic else new[:, 3:6]
    hit = np.asarray(events, dtype=float).reshape(-1, 10)
    need(np.isfinite(hit).all() and np.all(hit[:, 0:2] == np.floor(hit[:, 0:2])) and
         np.array_equal(np.sort(hit[:, 0]), ids[~live]), "missing/duplicate hit, undeclared outer exit or unbooked loss")
    idx = np.searchsorted(ids, hit[:, 0])
    need(np.array_equal(old[idx, 1:3], hit[:, 1:3]) and np.all(hit[:, 9]==0), "unexpected hit weight/species/policy")
    if len(hit):
        contact = hit[:, 3:6]
        kick[idx] = hit[:, 6:9]
        end[idx] = contact
        dr = dt*kick[idx]
        rel = old[idx, 3:6]-sphere_centre
        # Stable quadratic first root using c/(-b+sqrt(b*b-a*c)).
        a = np.sum(dr*dr, axis=1)
        b = np.sum(rel*dr, axis=1)
        c = np.sum(rel*rel, axis=1)-RADIUS**2
        discr = b*b-a*c
        need((b < 0).all() and (c >= -ROUND).all() and (discr >= 0).all(), "logged hit misses absorbing sphere")
        t = c/(-b+np.sqrt(discr))
        need(np.all((t >= -ROUND) & (t <= 1+ROUND)) and
             peak(old[idx, 3:6]+t[:, None]*dr-contact) <= ROUND*mesh.h, "wrong contact or time fraction")
    return end, kick, hit


class PeriodicHistory:
    """Resolve the two signed maps at the launched density mode and in both
    gradient lobes. An unchanged global charge does not constrain either the
    amplitude or phase of a cell defect. Keep complex Fourier coefficients
    and signed averages with a fixed, physical phase origin at x=0."""
    def __init__(self, run, header):
        geom, mode, n, h, dt, count, last, ranks = header
        launch = json.loads((run/'run.json').read_text())
        meta = launch['loading']
        self.mode = np.asarray(meta['mode'], dtype=int)
        self.dt = dt
        self.n = n
        need(geom == 'periodic' and meta['geometry'] == geom and meta['dt'] == dt and
             meta['cells'] == n and meta['marker_count'] == count and launch['ranks'] == ranks and
             launch['argv'][-2:] == [str(last), 'trace'] and launch['exit_code'] == 0 and
             launch['packet_sha256'] == meta['sha256'], "periodic history requires the matching completed trace receipt")
        need(self.mode.shape==(3,) and np.any(self.mode != 0) and np.all(2*abs(self.mode)<n) and
             np.array_equal(self.mode, meta['mode']), "invalid physical gradient mode")
        self.meta = {k:meta[k] for k in ('orientation', 'mode', 'amplitude', 'sites', 'seed')}
        self.meta.update(packet_sha256=launch['packet_sha256'], executable_sha256=launch['executable_sha256'])
        g = np.arange(n**3)
        centre = (np.column_stack((g%n,(g//n)%n,g//n**2))+.5)*2*np.pi/n
        phase = centre @ self.mode
        self.wave = np.exp(-1j*phase)
        self.bins = np.minimum((np.mod(phase,2*np.pi)*8/(2*np.pi)).astype(int),7)
        # For n(x)=n0[1+A cos(k.x)], the signed directional derivative
        # along k is proportional to -sin(k.x). Exclude extrema from both
        # halves; otherwise roundoff in sin(2*pi) assigns the same physical
        # phase to opposite signs. These half-domain means are complementary
        # to (and easier to compare than) the eight narrower bins.
        gradient = -np.sin(phase)
        self.halves = (gradient>64*np.finfo(float).eps, gradient< -64*np.finfo(float).eps)
        need(all(x.any() for x in self.halves), "gradient lobes absent on lattice")
        self.unit = (1./16)*h**3  # upstream single-sign charge per physical cell
        self.strobes = {}
        # A Cayley rotation in the prescribed |B|=1/8 field advances
        # 2 atan(|Omega_e| dt / 2) per step. For self-consistent trajectories
        # these are matched guide-phase sample times, not actual orbit counts.
        angle = 2*np.arctan(dt/16.)
        for cycle in range(1,int((last+.5)*angle/(2*np.pi))+1):
            k = int(np.rint(cycle*2*np.pi/angle))
            self.strobes[k] = dict(cycle=cycle, step=k, endpoint_time=k*dt,
                                   guide_phase_offset_rad=float(k*angle-cycle*2*np.pi))
        self.samples = []

    def moments(self, a):
        # The 2/N cosine-amplitude convention gives a real coefficient +A
        # for A cos(k.x). Particle density is normalized by n0, with the
        # native/trajectory replay in extensive charge divided by n0*h^3.
        coeff = 2*np.mean(a*self.wave, axis=1)/self.unit
        half = [a[:, m].mean(axis=1)/self.unit for m in self.halves]
        octants = [[float(np.mean(x[self.bins==i])/self.unit) if np.any(self.bins==i)
                    else None for i in range(8)] for x in a]
        return dict(complex_e_i=np.column_stack((coeff.real,coeff.imag)).tolist(),
                    rising_e_i=half[0].tolist(), falling_e_i=half[1].tolist(), phase_bins_e_i=octants)

    def add(self, k, native_sum, trajectory_sum):
        item = dict(step=k, cumulative_native=self.moments(native_sum),
                    cumulative_trajectory=self.moments(trajectory_sum))
        self.samples.append(item)
        if k in self.strobes:
            self.strobes[k].update(item)

    def publish(self, output):
        data = dict(self.meta, elementary_charge_per_upstream_cell=self.unit,
                    normalization="signed accumulated charge/(n0 h^3), complex Fourier coefficient uses 2/N",
                    stroboscopic_samples=list(self.strobes.values()), samples=self.samples)
        (output/'signed-gradient.json').write_text(json.dumps(data, allow_nan=False)+'\n')


def replay(run, output, save_steps=False, legacy_trace=False, periodic_history=False):
    begin = time.monotonic()
    header, states, inventories, hits = read_log(run/'run.log')
    geom, mode, n, h, dt, count, last, ranks = header
    mesh = Mesh(n, h, geom == 'periodic')
    gradient = PeriodicHistory(run, header) if periodic_history else None
    use_div = any(run.glob('cloud-divJ-*.bin'))
    use_species = any(run.glob('cloud-species-*.bin'))
    # The earlier two-step development binary predates the two extra witness
    # channels. Its weaker check must be requested explicitly. A lost channel
    # in a present-day trace is an evidence error, even if every file is gone.
    if not legacy_trace:
        need(use_div and use_species and bool(inventories), "missing solve-current/species/inventory witness")
    retained = np.zeros((2, n**3))
    cumulative_native = np.zeros_like(retained)
    cumulative_trajectory = np.zeros_like(retained)
    old, qold, qolder, fold = None, None, None, None
    maxima, rows = {}, []
    # Dimensionless relative check uses charge in the local two-push window.
    # A one-marker floor admits roundoff at a new frontier; uniform large
    # upstream/global totals never mask a failed local or single-hit check.
    def check(key, difference, scale):
        ratio = peak(difference/np.maximum(qmarker, scale))
        maxima[key] = max(maxima.get(key, 0.), ratio)
        if not np.isfinite(ratio) or ratio > ROUND:
            raise ArithmeticError(f"{key} at step {k}: {ratio:.8g} > {ROUND}")
    for k in range(last+1):
        cur = markers(run, k, ranks, n*h)
        sp = cur[:, 1].astype(int)
        number = cur[:, 2]
        if k == 0:
            need(np.array_equal(cur[:, 0], np.arange(count)), "incomplete initial population")
            qmarker = float(np.min(number))
        qplasma = mesh.scatter(cur[:, 3:6], SIGN[sp]*number, sp, True)
        localabs = np.sum(np.abs(qplasma)+np.abs(retained), axis=0)
        if use_species:
            prod = read_array(run/f'cloud-species-{k}-0.bin', 2).T
            need(prod.shape == qplasma.shape, "species grid length")
            check("species_number_shape", h**3*prod-SIGN[:, None]*qplasma, abs(qplasma))
        if inventories:
            inventory = inventories[k]
            need(np.array_equal(np.bincount(sp, minlength=2), inventory[:2]), "species inventory count")
            numbers = np.bincount(sp, weights=number, minlength=2)
            check("represented_number", numbers-inventory[2:], numbers)
        row = dict(step=k, survivors=int(len(cur)))
        if k:
            end, kick, hit = recover(old, cur, hits.get(k, []), mesh, dt)
            sold = old[:, 1].astype(int)
            q = SIGN[sold]*old[:, 2]
            face = mesh.transfer(old[:, 3:6], end, q, sold)
            sh = hit[:, 1].astype(int)
            dq = hit[:, 2]*SIGN[sh]
            retained += mesh.scatter(hit[:, 3:6], dq, sh, True)
            localabs = np.sum(np.abs(qplasma)+np.abs(retained), axis=0)
            row['hit_count_e_i'] = np.bincount(sh, minlength=2).tolist()
            native_amount = mesh.native_flux(old, kick, dt)
            if use_div:
                jd = read_array(run/f'cloud-divJ-{k}-0.bin')
                need(jd.size == n**3, "solve-current divergence grid length")
                check("consumed_current", dt*h*h*jd-native_amount.sum(axis=0), localabs+abs(qold).sum(axis=0))
        qnew = qplasma+retained
        prod = read_array(run/f'cloud-rho-{k}-0.bin')
        need(prod.size == n**3, "charge grid length")
        check("charge_and_reservoir", prod*h**3-qnew.sum(axis=0), localabs)
        retained_sum = retained.sum(axis=1)
        check("signed_body_inventory", states[k][0]-retained_sum.sum(), abs(retained_sum).sum())
        row['retained_e_i'] = retained_sum.tolist()
        row['retained_net'] = float(retained_sum.sum())
        if k:
            one = qnew-qold+mesh.incidence(face)
            check("one_push", one, abs(qnew)+abs(qold))
            if k >= 2:
                # Solved current in step k is centred between the two charge
                # intervals. Pair its curl-divergence ledger with the very
                # same two pushes. A single difference is offset half a step.
                dq = (qnew-qolder)*.5
                trajectory = dq+mesh.incidence(.5*(fold+face))
                native = dq+native_amount
                prod = read_array(run/f'cloud-native-density-defect-{k}-0.bin')
                need(prod.size == n**3, "native-defect grid length")
                check("native_defect", prod*h**3-native.sum(axis=0), (abs(qnew)+abs(qolder)).sum(axis=0))
                check("two_push", trajectory, abs(qnew)+abs(qolder))
                cumulative_native += native
                cumulative_trajectory += trajectory
                row['native_max_e_i'] = np.max(abs(native), axis=1).tolist()
                row['trajectory_max_e_i'] = np.max(abs(trajectory), axis=1).tolist()
                if gradient is not None:
                    gradient.add(k, cumulative_native, cumulative_trajectory)
                if save_steps or k == last or (gradient is not None and k in gradient.strobes):
                    np.savez_compressed(output/f'face-ledger-{k}.npz', charge=qnew, retained=retained,
                        trajectory=trajectory, native=native, cumulative_native=cumulative_native,
                        cumulative_trajectory=cumulative_trajectory, faces_half=.5*(fold+face))
            fold = face
        old, qolder, qold = cur, qold, qnew
        rows.append(row)
    if gradient is not None:
        gradient.publish(output)
    return dict(status='PASS', geometry=geom, mode=mode, n=n, h=h, dt=dt, steps=last, ranks=ranks,
        starting_markers=count, weights_in='signed represented elementary charges', rounding_limit=ROUND,
        legacy_trace=legacy_trace, independent_current_observed=use_div, independent_species_density_observed=use_species,
        max_relative_errors=maxima, steps_data=rows, elapsed_s=time.monotonic()-begin,
        peak_process_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        particle_trace_bytes=sum(p.stat().st_size for p in run.glob('cloud-particles-*.bin')),
        no_loss_particle_trace_bytes=72*count*(last+1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--save-all-steps', action='store_true', help='save all two-push maps (default: final and cumulative)')
    parser.add_argument('--legacy-trace', action='store_true',
        help='allow the early two-step preflight format without the species/current/inventory witnesses')
    parser.add_argument('--periodic-history', action='store_true',
        help='record the signed complex density-gradient mode, both gradient lobes and guide gyroperiods')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    try:
        report = replay(args.run, args.output, args.save_all_steps, args.legacy_trace, args.periodic_history)
    except ArithmeticError as error:
        report = dict(status='FAIL', reason=str(error))
    except (ValueError, OSError, KeyError) as error:
        report = dict(status='ERROR', reason=str(error))
    (args.output/'result.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(report['status'], args.output/'result.json', report.get('reason',''))
    return 0 if report['status'] == 'PASS' else 1


if __name__ == '__main__':
    sys.exit(main())
