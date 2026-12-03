"""Bind the optional native Dot2 certifier to the archived-system replay."""
import ctypes
from dataclasses import dataclass
import math
from pathlib import Path

import numpy as np


@dataclass
class Certificate:
    status: str
    interval: tuple = ()
    residual: np.ndarray = None
    component_error: np.ndarray = None

    def report(self):
        # Infinity is part of the b=0 contract. Keep JSON portable.
        return {"status": self.status,
                "relative_residual_bound": [
                    endpoint if math.isfinite(endpoint) else "+inf" for endpoint in self.interval]}


class ResidualCertifier:
    def __init__(self, path):
        self.library = ctypes.CDLL(str(Path(path).resolve()))
        self.kernel = self.library.phase3_certify
        size = ctypes.c_size_t
        vector = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        indices = np.ctypeslib.ndpointer(dtype=np.uintp, flags="C_CONTIGUOUS")
        self.kernel.argtypes = [size, size, indices, vector, vector, vector,
                                ctypes.c_double, vector, vector, vector]
        self.kernel.restype = ctypes.c_int

    def prepare(self, system):
        """Reuse the immutable row layout across all Krylov calls in a replay."""
        rhs = np.ascontiguousarray(system.rhs, dtype=np.float64)
        columns = np.ascontiguousarray(system.columns, dtype=np.uintp)
        coefficients = np.ascontiguousarray(system.coefficients, dtype=np.float64)
        if (columns.ndim != 2 or columns.shape != coefficients.shape
                or rhs.shape != (columns.shape[0],)):
            raise ValueError("invalid original-system dimensions")
        rows, width = columns.shape

        def certify(vector):
            x = np.ascontiguousarray(vector, dtype=np.float64)
            if x.shape != rhs.shape:
                raise ValueError("solver unknown and RHS have different layouts")
            residual, component_error = np.empty_like(rhs), np.empty_like(rhs)
            interval = np.empty(2)
            code = self.kernel(rows, width, columns, coefficients, rhs, x, system.tolerance,
                               residual, component_error, interval)
            if code == 3:
                return Certificate("unsupported_arithmetic")
            if code == 4:
                raise ValueError("invalid original-system input to the certificate")
            if code not in (0, 1, 2):
                raise RuntimeError(f"unexpected certificate status {code}")
            status = ("certified", "definite_miss", "overlap")[code]
            return Certificate(status, tuple(interval.tolist()), residual, component_error)

        return certify
