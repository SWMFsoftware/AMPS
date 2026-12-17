"""Count-space reference for tabulated gyrotropic particle intensity.

The scorer needs actual instrument response, live time and a particle
distribution expressed in the detector frame. This module performs the
integral after those inputs have been supplied in common coordinates.
"""

from dataclasses import dataclass
import math


@dataclass(frozen=True)
class EnergyPitchGrid:
    """Piecewise-constant energy-pitch bins, indexed by energy then pitch.

    Edges are kinetic energy [MeV] and pitch cosine in a declared frame
    and signed axis. Values are either differential directional intensity
    [protons/(cm² s sr MeV)] or azimuth-mean effective area [cm²]. Area
    includes detection efficiency. It is not a geometric factor in cm² sr.
    """

    energy_MeV: tuple
    pitch_cosine: tuple
    values: tuple
    coordinates: str

    def __post_init__(self):
        # Copy mutable inputs so coverage and values cannot change between
        # admission and integration. Incomplete rows cannot represent gaps.
        object.__setattr__(self, "energy_MeV", tuple(self.energy_MeV))
        object.__setattr__(self, "pitch_cosine", tuple(self.pitch_cosine))
        object.__setattr__(self, "values", tuple(tuple(row) for row in self.values))
        for edges, lower, upper in ((self.energy_MeV, 0, math.inf),
                                    (self.pitch_cosine, -1, 1)):
            if len(edges) < 2 or any(not lower <= edge <= upper or not math.isfinite(edge)
                                     for edge in edges):
                raise ValueError("invalid energy or pitch support")
            if any(b <= a for a, b in zip(edges, edges[1:])):
                raise ValueError("energy and pitch edges must increase strictly")
        if not isinstance(self.coordinates, str) or not self.coordinates.strip():
            raise ValueError("the detector frame and pitch axis are required")
        if len(self.values) != len(self.energy_MeV) - 1:
            raise ValueError("invalid response or intensity energy dimension")
        for row in self.values:
            if len(row) != len(self.pitch_cosine) - 1 or any(
                    not 0 <= value < math.inf for value in row):
                raise ValueError("invalid response or intensity pitch row")


def overlaps(a, b):
    """Yield corresponding bin indices and common interval widths."""
    i = j = 0
    while i < len(a) - 1 and j < len(b) - 1:
        edge_a, edge_b = a[i + 1], b[j + 1]
        width = min(edge_a, edge_b) - max(a[i], b[j])
        if width > 0:
            yield i, j, width
        # Touching endpoints have measure zero. Advance both indices there.
        i += edge_a <= edge_b
        j += edge_b <= edge_a


def count_rate(intensity, area):
    """Expected count rate [s⁻¹] from binned intensity and effective area.

    Since the intensity is gyrotropic in this axis, the product of intensity
    and azimuthal-mean effective area integrates over solid angle as
    2π dμ. No isotropic 4π factor applies to a partial acceptance.
    """
    if intensity.coordinates != area.coordinates:
        raise ValueError("response and intensity coordinates differ")
    e, mu = intensity.energy_MeV, intensity.pitch_cosine
    ae, amu = area.energy_MeV, area.pitch_cosine
    # Refuse to interpret missing intensity in an accepting region as zero.
    # Explicitly zero effective-area cells require no model flux.
    for i, row in enumerate(area.values):
        for j, coefficient in enumerate(row):
            if coefficient > 0 and (ae[i] < e[0] or ae[i + 1] > e[-1] or
                                    amu[j] < mu[0] or amu[j + 1] > mu[-1]):
                raise ValueError("model does not cover the detector response support")
    pitch = tuple(overlaps(mu, amu))
    result = 2 * math.pi * math.fsum(
        intensity.values[i][j] * area.values[k][l] * dE * dmu
        for i, k, dE in overlaps(e, ae)
        for j, l, dmu in pitch
    )
    if not math.isfinite(result):
        raise ValueError("detector count rate overflow")
    return result


def check_intervals(intervals, name):
    last_stop = -math.inf
    for item in intervals:
        start, stop = item[:2]
        if not (math.isfinite(start) and math.isfinite(stop) and stop > start):
            raise ValueError(f"invalid {name} endpoints")
        if start < last_stop:
            raise ValueError(f"unordered or overlapping {name}")
        last_stop = stop


def exposure_counts(history, area, live_intervals):
    """Integrate over half-open live intervals [s] on one shared clock.

    History is a sequence of (start_s, stop_s, intensity) with intensity
    constant per segment. Effective area is fixed in those common
    coordinates. Use variable_exposure_counts for a changing response.
    """
    live = tuple(live_intervals)
    check_intervals(live, "live intervals")
    response = ((live[0][0], live[-1][1], area),) if live else ()
    return variable_exposure_counts(history, response, live)


def variable_exposure_counts(history, response_history, live_intervals):
    """Fold time-dependent acceptance and intensity on admitted intervals.

    Both histories contain (start_s, stop_s, EnergyPitchGrid) on the same
    seconds clock. Split each live interval at either history's next edge.
    Changing pitch axes must be accompanied by a corresponding intensity
    frame change. A missing response in live time cannot stand for zero area.
    """
    history, response_history, live_intervals = map(tuple, (history, response_history,
                                                           live_intervals))
    check_intervals(history, "model intervals")
    check_intervals(response_history, "response intervals")
    check_intervals(live_intervals, "live intervals")
    source = response = 0
    terms = []
    for start, stop in live_intervals:
        time = start
        while time < stop:
            while source < len(history) and history[source][1] <= time:
                source += 1
            while response < len(response_history) and response_history[response][1] <= time:
                response += 1
            if source == len(history) or history[source][0] > time:
                raise ValueError("model has uncovered live time")
            if response == len(response_history) or response_history[response][0] > time:
                raise ValueError("response has uncovered live time")
            cut = min(stop, history[source][1], response_history[response][1])
            terms.append((cut-time)*count_rate(history[source][2], response_history[response][2]))
            time = cut
    result = math.fsum(terms)
    if not math.isfinite(result):
        raise ValueError("detector exposure counts overflow")
    return result
