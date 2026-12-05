#!/usr/bin/env python3
"""Verify the non-nominal X deck's log1p and expm1 errors in x87 ulps."""
from decimal import Decimal, getcontext
import json
from pathlib import Path
import sys

getcontext().prec = 90


def binary(value):
    mantissa, exponent = value.split("p")
    integer, fraction = mantissa.removeprefix("0x").split(".")
    return Decimal(int(integer + fraction, 16)) * Decimal(2) ** (
        int(exponent) - 4 * len(fraction))


def main():
    rows = []
    for line in Path(sys.argv[1]).read_text().splitlines():
        name, operand, result = line.split()
        x, y = binary(operand), binary(result)
        if name == "log1p":
            exact = (1 + x).ln()
        elif name == "expm1":
            exact = x.exp() - 1
        else:
            raise ValueError(name)
        # x87 has 64 significant bits. Evaluate ulp at the true binary
        # exponent of the result, not at the textual exponent (the C++
        # long-double hex printer is allowed a leading digit from 1 to f).
        k = int((y.ln() / Decimal(2).ln()).to_integral_value(rounding="ROUND_FLOOR"))
        err = abs(y - exact) / Decimal(2) ** (k - 63)
        rows.append(dict(operation=name, operand=operand, result=result, error_ulp=float(err)))
    if len(rows) != 4 or max(r["error_ulp"] for r in rows) > 2:
        raise ValueError(f"development X escape libm enclosure fails: {rows}")
    print(json.dumps(dict(scope="two X development intervals", precision_decimal=90, rows=rows)))


if __name__ == "__main__":
    main()
