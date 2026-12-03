#!/usr/bin/env python3
"""The B8 native-rate scorer's binary64 ulp must equal math.ulp exactly.

run_b8_native_rates.py bounds two comparisons with unit-in-the-last-place
allowances: 2*ulp(1.0) for the host wave clock and 4*ulp(seed) + rtol*|change|
for each wave increment. It replaced math.ulp, which Python 3.8 lacks, with
binary64_ulp. Any difference from math.ulp would silently widen or narrow
those allowances, so these checks require bit-for-bit equality with
  * an independent frexp spacing formula (available on every Python 3), and
  * math.ulp itself when the interpreter provides it (Python >= 3.9).
They also require that the scorer itself never calls math.ulp again.
This is a scorer-infrastructure check; it qualifies no B8 physics.
"""
import ast
import math
from pathlib import Path
import random
import struct
import sys
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_b8_native_rates as scorer  # noqa: E402

MAX = sys.float_info.max
TINY = math.ldexp(1.0, -1074)          # smallest positive subnormal


def frexp_spacing(value):
    """Independent oracle: spacing of binary64 values at |value| toward +inf.

    For x = m*2**e with 0.5 <= m < 1, doubles in [2**(e-1), 2**e) are spaced
    2**(e-53); the subnormal spacing 2**-1074 is the floor. The largest
    finite double keeps the spacing of its own binade (2**971).
    """
    value = abs(value)
    if value == 0.0:
        return TINY
    _, exponent = math.frexp(value)
    return math.ldexp(1.0, max(exponent - 53, -1074))


def bits(value):
    return struct.pack(">d", value)


def sample():
    """Edge cases, every power of two, random bit patterns and the seed domain."""
    rng = random.Random(20261203)
    values = [0.0, -0.0, TINY, -TINY, math.ldexp(1.0, -1022), math.ldexp(1.0, -1022) - TINY,
              0.5, 1.0, -1.0, 2.0, 1.0 / 3.0, 0.1, MAX, -MAX]
    values += [math.ldexp(1.0, e) for e in range(-1074, 1024)]
    for _ in range(100000):
        candidate = struct.unpack(">d", struct.pack(">Q", rng.getrandbits(64)))[0]
        if math.isfinite(candidate):
            values.append(candidate)
    values += [rng.random() for _ in range(100000)]   # B8 seeds are fractions in [0, 1]
    return values


class Binary64Ulp(unittest.TestCase):
    def test_anchors_used_by_the_scorer(self):
        self.assertEqual(bits(scorer.binary64_ulp(1.0)), bits(math.ldexp(1.0, -52)))
        self.assertEqual(bits(scorer.binary64_ulp(0.0)), bits(TINY))
        self.assertEqual(bits(scorer.binary64_ulp(-0.0)), bits(TINY))
        self.assertEqual(bits(scorer.binary64_ulp(0.5)), bits(math.ldexp(1.0, -53)))
        self.assertEqual(bits(scorer.binary64_ulp(MAX)), bits(math.ldexp(1.0, 971)))
        self.assertEqual(scorer.binary64_ulp(math.inf), math.inf)
        self.assertEqual(scorer.binary64_ulp(-math.inf), math.inf)
        self.assertTrue(math.isnan(scorer.binary64_ulp(math.nan)))

    def test_equals_independent_frexp_spacing(self):
        for value in sample():
            self.assertEqual(bits(scorer.binary64_ulp(value)), bits(frexp_spacing(value)), repr(value))

    @unittest.skipUnless(hasattr(math, "ulp"), "math.ulp needs Python >= 3.9")
    def test_equals_math_ulp(self):
        for value in sample() + [math.inf, -math.inf]:
            self.assertEqual(bits(scorer.binary64_ulp(value)), bits(math.ulp(value)), repr(value))

    def test_scorer_does_not_call_math_ulp(self):
        tree = ast.parse(Path(scorer.__file__).read_text())
        calls = [node.lineno for node in ast.walk(tree)
                 if isinstance(node, ast.Attribute) and node.attr == "ulp"
                 and isinstance(node.value, ast.Name) and node.value.id == "math"]
        self.assertEqual(calls, [], "math.ulp is unavailable on the Python 3.8 nightly")


if __name__ == "__main__":
    unittest.main(verbosity=2)
