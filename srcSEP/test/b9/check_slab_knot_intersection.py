"""Independent 80-decimal check of the two-branch finite-time-accumulation witness."""
import argparse
from decimal import Decimal, localcontext
import json
from pathlib import Path


def audit(packet, logs):
    with localcontext() as context:
        context.prec = 80
        # Both programs receive exactly these binary64 SI background values.
        # Compute the high-precision physical constants from those encodings.
        fields = packet.read_text().splitlines()[0].split()[:6]
        field, rho, mass, charge, mu0, c = [Decimal.from_float(float(x)) for x in fields]
        v0 = Decimal(2_000_000)
        va = field / (mu0*rho).sqrt()
        gamma = 1 / (1-(va/c)**2).sqrt()
        relative = 2*gamma**2-1
        d = 2*gamma**2*va/v0
        offset = 2*(gamma*va/v0)**2
        scale = (v0/c)**2
        edge = Decimal('1e-8')*(Decimal('29.5')*Decimal(1_000_000).ln()/127).exp()
        u = gamma*charge*field / (Decimal.from_float(float(edge))*mass*v0)

        # y and z are branch kinetic energies in units m*v0^2. On the
        # positive edge, z=A(y); on the fourth negative subdivision lying
        # between -1 and -u/P(z), y=B(z). Both transformations are affine
        # in the corresponding parallel momentum, with no subtraction of mc².
        def momentum(y):
            return (y*(2+scale*y)).sqrt()

        def forward(y):
            return relative*y+offset+d*u

        def backward(z):
            return relative*z+offset-d*(5*momentum(z)+4*u)/9

        def slope(y):
            z = forward(y)
            return relative*(relative-5*d*(1+scale*z)/(9*momentum(z)))

        lo, hi = Decimal('0.50913'), Decimal('0.50915')
        derivative_range = [slope(lo), slope(hi)]
        if not (lo < backward(forward(lo)) < backward(forward(hi)) < hi and
                0 < derivative_range[0] < derivative_range[1] < Decimal('0.974')):
            raise ArithmeticError('noncontracting two-mark energy map')
        for _ in range(195):
            mid = (lo+hi)/2
            if backward(forward(mid)) > mid:
                lo = mid
            else:
                hi = mid
        root = (lo+hi)/2
        # Parse both strict and sanitized compiled-rate measurements. Check
        # the limiting contraction, and independently compare 95 two-mark
        # returns with the predicted change in escape and residence times.
        rows = []
        for log in logs:
            matches = [line for line in log.read_text().splitlines()
                       if line.startswith('two-frame attracting intersection ')]
            if len(matches) != 1:
                raise ValueError('missing or duplicated compiled knot witness')
            row = {k: Decimal(v) for k, v in (pair.split('=') for pair in matches[0].split()[3:])}
            if (abs(row['y']-root) > Decimal('1e-13') or
                    abs(row['derivative']-slope(root)) > Decimal('1e-13') or row['complete_pairs'] != 96):
                raise AssertionError('compiled intersection or measured pair count')
            for quantity in ('wait_s', 'escape_probability'):
                ratio = row['terminal_'+quantity]/row['initial_'+quantity]
                if abs(ratio/slope(root)**95-1) > Decimal('0.005'):
                    raise AssertionError('compiled rate scaling for '+quantity)
            rows.append({k: str(v) for k, v in row.items()})
        return dict(scope='Counterexample to non-explosion for the two-branch off-grid generator',
                    fixed_energy_y_bracket=list(map(str, [lo, hi])), derivative_bounds=list(map(str, derivative_range)),
                    wave_grid_edge_rad_per_m=str(edge), maximum_pitch_spacing='0.01',
                    positive_pitch=str(u/momentum(root)), negative_pitch=str(-(5+4*u/momentum(forward(root)))/9),
                    compiled_rows=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('packet', type=Path)
    parser.add_argument('strict', type=Path)
    parser.add_argument('sanitized', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    result = audit(args.packet, (args.strict, args.sanitized))
    with args.output.open('x') as file:
        json.dump(result, file, indent=2, allow_nan=False)
        file.write('\n')
