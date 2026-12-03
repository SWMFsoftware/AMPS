"""Independent observations of the two wave owners in magnetic joules."""

import math
import sys


def grid(edges, strictly_increasing):
    if (len(edges) < 2 or any(not math.isfinite(k) or k <= 0 for k in edges) or
            any(b < a or (strictly_increasing and b == a)
                for a, b in zip(edges, edges[1:]))):
        raise ValueError("B12 needs finite positive ordered wavenumber edges")
    return list(zip(edges, edges[1:]))


def energies(rows, count):
    if len(rows) != count or any(not math.isfinite(e) or e < 0 for e in rows):
        raise ValueError("B12 needs nonnegative magnetic joules for every bin")


def remap(source_edges, values, destination_edges):
    """Project constant-per-dk donor bins onto clipped reporting intervals.

    Sum both disjoint exterior pieces explicitly. Repeated reporting edges
    are valid for clipped zero-width bins and receive exactly zero joules.
    """
    source = grid(source_edges, strictly_increasing=True)
    targets = grid(destination_edges, strictly_increasing=False)
    energies(values, len(source))

    def overlap(low, high):
        return math.fsum(e*max(0., min(b, high)-max(a, low))/(b-a)
                         for (a, b), e in zip(source, values))

    result = [overlap(a, b) for a, b in targets]
    exterior = math.fsum((overlap(0., destination_edges[0]),
                          overlap(destination_edges[-1], math.inf)))
    initial = math.fsum(values)
    residual = math.fsum((*result, exterior, -initial))
    # Each term uses a bounded nonnegative overlap, one product and one
    # ratio. Accumulate with fsum and scale by operand ulp in magnetic J.
    if abs(residual) > 32*max(sys.float_info.epsilon*initial, float.fromhex("0x0.0000000000001p-1022")):
        raise ArithmeticError("B12 rebin does not conserve magnetic energy")
    return result, exterior


def compare_wave_owners(a_edges, four, b_edges, two, pairing, band):
    """Read A's [+,−][L,R] and B's authoritative arrays on common support."""
    if len(four) != 2 or len(two) != 2 or any(len(branch) != 2 for branch in four):
        raise ValueError("B12 expects two branches and two helicities in A")
    low, high = band
    if not low < high:
        raise ValueError("B12 needs a nonempty physical support")
    if pairing == "integrated":
        # Each two-wave datum is a branch total [J]. There is no measured
        # integrated bin array. Compare only on the certified whole band.
        if list(b_edges) != [low, high]:
            raise ValueError("integrated B12 comparison requires full physical support")
        grid(b_edges, strictly_increasing=True)
        energies(two, 2)
        legacy = two
    elif pairing == "resolved":
        edges = grid(b_edges, strictly_increasing=False)
        if b_edges[0] != low or b_edges[-1] != high:
            raise ValueError("B12 resolved report must span the declared physical support")
        for branch in two:
            energies(branch, len(edges))
            if any(l == r and e != 0 for (l, r), e in zip(edges, branch)):
                raise ValueError("resolved B12 readback stores energy outside physical support")
        legacy = [list(branch) for branch in two]
    else:
        raise ValueError("unknown B12 wave representation")
    mapped = []
    for branch in four:
        for helicity in branch:
            energies(helicity, len(a_edges)-1)
        # L and R are independent magnetic energies, so sum them exactly
        # once. Propagation labels are fixed relative to B.
        bins, outside = remap(a_edges, [math.fsum(p) for p in zip(*branch)], b_edges)
        if outside != 0.:
            raise ValueError("B12 A owner has energy outside the common support")
        mapped.append(bins if pairing == "resolved" else bins[0])
    return mapped, legacy


def expected_helicity(branch, mu_branch, charge):
    """Translate the branch-oriented wave-frame pitch into RC helicity."""
    if branch not in (-1, 1) or not math.isfinite(charge) or charge == 0 or not -1 <= mu_branch <= 1:
        raise ValueError("invalid B12 resonance sign inputs")
    if mu_branch == 0:
        return None
    return "R" if branch*mu_branch*charge > 0 else "L"


def check_resonance(probe, readback):
    # Independent expected bin comes from the frozen sign/edge probe,
    # rather than the RC selector used by the actual coefficient readback.
    helicity = expected_helicity(probe["branch"], probe["mu_branch"], probe["charge_c"])
    if probe["bin"] is None:
        if (readback["bin"] is not None or readback["helicity"] is not None or
                readback["variance_density_t2m"] != 0 or readback["magnetic_debit_j"] != 0):
            raise AssertionError("gap produced a B12 resonance or debit")
        return
    if (helicity, probe["bin"]) != (readback["helicity"], readback["bin"]):
        raise AssertionError("wrong B12 helicity or resonant bin")
    # ∫P_h dk = 2 mu0 E_B,h/V with E_B,h magnetic joules in a cell.
    expected = 2*probe["mu0_h_per_m"]*probe["energy_j"][helicity]/(
        probe["volume_m3"]*probe["width_per_m"])
    if not math.isclose(readback["variance_density_t2m"], expected, rel_tol=1e-13):
        raise AssertionError("wrong B12 selected-helicity power")


def transfer_balance(particles, wave_before, wave_after, external_j, mass_kg, c):
    """Decode work in the plasma-rest frame from raw momentum magnitudes.

    External energy enters with positive sign. In a closed cell the
    magnetic-energy factor is two because linear Alfvén waves also carry
    an equal kinetic part.
    """
    if min(mass_kg, c) <= 0 or not all(map(math.isfinite, (mass_kg, c, external_j))):
        raise ValueError("invalid SI constants or external account in B12 ledger")
    energies(wave_before, len(wave_after))
    energies(wave_after, len(wave_before))
    if any(weight <= 0 or min(before, after) < 0 or
           not all(map(math.isfinite, (weight, before, after))) for weight, before, after in particles):
        raise ValueError("invalid represented count or momentum in B12 ledger")

    def kinetic(p):
        return (p*c)**2/(math.hypot(mass_kg*c*c, p*c)+mass_kg*c*c)

    work = math.fsum(weight*(kinetic(after)-kinetic(before))
                     for weight, before, after in particles)
    magnetic = math.fsum(a-b for a, b in zip(wave_after, wave_before))
    return work, magnetic, math.fsum((work, 2*magnetic, -external_j))
