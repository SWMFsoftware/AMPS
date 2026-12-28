"""Exact dyadic OFF reference for unresolved two-push cold C16 cells.

Only replay the small subset of incident masters whose long-double
enclosures overlap the gate. A direct integer evaluation separates
physical input rounding (part of the recorded test) from postprocessing
roundoff (which must not decide the test). No solver state is modified.
"""
from collections import defaultdict
import csv
from fractions import Fraction
from itertools import product
import struct

import numpy as np

from phase5_cases import digest
from phase5_response import require

# The tape stores binary64 marker positions and weights and the C++
# long-double laboratory current, serialized with max_digits10. The
# following are fixed denominator capacities, not quantization steps.
# Conversion fails on an input that would require even one truncated bit.
# One charge deposition uses three shape factors and one marker weight.
# A transport term uses dt times one current, divided by a dyadic width.
BITS = 160
ONE = 1 << BITS
DENOMINATOR = ONE**4
MARKER = struct.Struct('<7dQQII')


def scaled(x, bits=BITS):
    n, d = x.as_integer_ratio()
    value, tail = divmod(n << bits, d)
    require(tail == 0, 'exact reference needs a larger common denominator')
    return value


def rows(path):
    with path.open(newline='') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def exact_defect(observer, master_ids):
    """Compute the signed prefix for each selected free corner in C.

    The two-cell buffer makes every selected master and *every leaf
    incident on it* regular and coarse. Check this on the actual trace.
    We can then form shape functions in integer coarse-cell coordinates
    and sum contributions before combining the two opposite charges.
    """
    require(np.finfo(np.longdouble).nmant == 63 and MARKER.size == 80,
            'unsupported current precision or marker file format')
    hashes = {name: sha for sha, name in (line.split('  ', 1) for line in
              (observer/'SHA256SUMS').read_text().splitlines())}

    def tape(name):
        path = observer/('population_'+name)
        require(digest(path) == hashes[path.name], 'changed OFF record')
        return path

    config, = rows(tape('config_v1-r0.tsv'))
    # Marker and contact tapes use role labels (0 electron, 1 ion).
    # Current rows use the physical species index and include the sign.
    # The signed channel simply adds these two laboratory current rows.
    require(config['steps'] == config['run_steps'] == '2' and config['body'] == '1'
            and {config['species_i'], config['species_e']} == {'0', '1'},
            'expected two cold sphere pushes')
    dt = scaled(float(config['dt']))
    physical = Fraction(float(config['marker_weight_unit'])) * Fraction(float(config['charge_C']))
    owned, origins, corner_map = {}, {}, defaultdict(dict)
    for rank in range(4):
        for row in rows(tape(f'trace_v1-r{rank}.tsv')):
            m = int(row['master'])
            if m not in master_ids:
                continue
            leaf, c = int(row['leaf']), int(row['corner'])
            require(float(row['factor']) == 1. and int(row['width']) == 2,
                    'exact cold reference expected a regular coarse chart')
            low = tuple(int(row[k])//2 for k in 'ijk')
            require(owned.setdefault(leaf, rank) == rank and origins.setdefault(low, leaf) == leaf
                    and c not in corner_map[leaf], 'duplicate cold master trace')
            corner_map[leaf][c] = m
    require({m for row in corner_map.values() for m in row.values()} == master_ids, 'missing exact master')

    def deposit(index, point, low, weight):
        if low not in origins:
            return
        # S_i is the product of three multilinear hats. Positions at
        # domain walls are allowed on boundary events. All products are
        # exact integers with denominator ONE**4, including signed weight.
        local = tuple(4*scaled(x)-u*ONE for u, x in zip(low, point))
        require(all(0 <= r <= ONE for r in local), 'marker outside its coarse cell')
        for c, m in corner_map[origins[low]].items():
            amount = weight
            for d in range(3):
                amount *= local[d] if c & (1 << d) else ONE-local[d]
            index[m] += amount

    inventory = [defaultdict(int) for _ in range(3)]
    forcing = [defaultdict(int) for _ in range(3)]
    current = {}
    for rank in range(4):
        for step in range(3):
            selected = {}
            for row in rows(tape(f'cells_v1-r{rank}-s{step}.tsv')):
                if float(row['h']) != .25:
                    continue
                low = tuple(int(float(row[d+'0'])*4) for d in 'xyz')
                if low in origins:
                    require(owned[origins[low]] == rank, 'incorrect cold leaf owner')
                    selected[int(row['cell'])] = low
            for marker in MARKER.iter_unpack(tape(f'particles_v1-r{rank}-s{step}.bin').read_bytes()):
                cell = marker[8]
                if cell in selected:
                    sign = 1 if marker[9] else -1
                    deposit(inventory[step], marker[:3], selected[cell], sign*scaled(marker[6]))
        for row in rows(tape(f'transport_v1-r{rank}.tsv')):
            point = tuple(float(row[d]) for d in 'xyz')
            low = tuple(min(int(x*4), 15) for x in point)
            sign = (1 if int(row['species']) else -1)*(1 if row['kind'] == 'in' else -1)
            deposit(forcing[int(row['step'])], point, low, sign*scaled(float(row['weight'])))
        # The current contains the species sign and the full midpoint
        # velocity already. No comoving subtraction enters this diagnostic.
        for row in rows(tape(f'current_v1-r{rank}.tsv')):
            leaf = int(row['leaf'])
            if leaf in owned:
                key = (int(row['step']), leaf, int(row['corner']), int(row['species']))
                require(key not in current and owned[leaf] == rank, 'duplicate current row')
                current[key] = tuple(scaled(np.longdouble(row['j'+d]), 3*BITS) for d in 'xyz')

    # On a trilinear cell, d_d S_c = +/- (S_c + S_(c xor 2^d)) / h.
    # Thus both corners of an edge enter the transport term, with the
    # derivative sign set by the *test* corner. Here 1/h=4 in solver units.
    for (step, leaf, species) in product((1, 2), owned, (0, 1)):
        for c, m in corner_map[leaf].items():
            for d in range(3):
                sign = 1 if c & (1 << d) else -1
                pair = (current[step, leaf, c, species][d] +
                        current[step, leaf, c ^ (1 << d), species][d])
                forcing[step][m] += sign*4*dt*pair
    result = {}
    for m in master_ids:
        # Telescope only the state difference. Retain the earlier maximum
        # even if the second increment cancels the first one exactly.
        first = inventory[1][m]-inventory[0][m]-forcing[1][m]
        both = inventory[2][m]-inventory[0][m]-forcing[1][m]-forcing[2][m]
        result[m] = physical*Fraction(max(abs(first), abs(both)), DENOMINATOR)
    return result
