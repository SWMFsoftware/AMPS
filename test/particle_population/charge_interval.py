#!/usr/bin/env python3
"""Check directed enclosures against exact rational arithmetic.

This is a local numerical control. Each record is a finite binary64 input to
the C++ audit, supplied in hexadecimal without decimal regeneration. The
oracle computes the eight gradients directly from trilinear factors and
performs its entire accumulation with fractions. No trajectory files or
observations are needed.
"""
from fractions import Fraction as F
from pathlib import Path
import random
import subprocess
import sys


def binary(text):
    """Parse C++ hexfloat as an exact rational, retaining long double bits."""
    mantissa, power = text.split("p")
    integral, _, fractional = mantissa.partition(".")
    return F(int(integral + fractional, 16)) * F(2)**(int(power) - 4*len(fractional))


def check(executable):
    rng = random.Random(8054)
    payload, answer = [], []
    for _ in range(64):
        # Include scales far beyond the range of the regression test, while
        # avoiding overflow and subnormal arithmetic even on binary64.
        h = 2.0**rng.randint(-8, 8)
        dt = rng.uniform(.001, 2.)
        x = [rng.random()*h for _ in range(3)]
        w = rng.uniform(-1., 1.) * 2.0**rng.randint(-40, 40)
        j = [[rng.uniform(-2., 2.) for _ in range(3)] for _ in range(8)]
        payload.append(" ".join(v.hex() for v in [h, dt, w, *x, *sum(j, [])]))
        for c in range(8):
            shape = F(1)
            flow = F(0)
            for d in range(3):
                xi = F(x[d])/F(h)
                shape *= xi if c & (1 << d) else 1-xi
            for corner, values in enumerate(j):
                # At a corner all transverse hats equal one or zero.
                # This reproduces the derivative without enumerating
                # low/high pairs as the C++ contraction does.
                for d, value in enumerate(values):
                    if (corner ^ c) & ~(1 << d) == 0:
                        flow += F(value) * (1 if c & (1 << d) else -1) / F(h)
            answer.append(F(w)*shape-F(dt)*flow)
    raw = subprocess.run([str(Path(executable).resolve()), "--interval"],
                         input="\n".join(payload)+"\n", text=True, capture_output=True, check=True)
    lines = raw.stdout.splitlines()
    if len(lines) != len(answer):
        raise ValueError("truncated interval evidence")
    for exact, line in zip(answer, lines):
        lo, estimate, hi = map(binary, line.split())
        if not (lo <= exact <= hi and lo <= estimate <= hi):
            raise AssertionError(f"enclosure misses {exact} in {line}")
    print(f"PASS independent rational enclosures={len(answer)} seed=8054")


if __name__ == "__main__":
    check(sys.argv[1])
