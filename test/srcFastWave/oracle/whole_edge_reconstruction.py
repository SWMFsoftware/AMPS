"""Compatible reconstruction from existing whole-edge degrees on a periodic line.

This is a linear verification model for the axial fast-wave slab. Coordinates
and fields are in the compact fixture's solver units. No new electric unknown
is introduced. A tensor product of these factors applies on a Cartesian grid.
A general octree also needs shared traces on its hanging faces.
"""
import numpy as np
from scipy import sparse


class WholeEdgeLine:
    """Map one integral per interval or one value per node to a local field."""

    def __init__(self, widths):
        self.widths = np.asarray(widths, dtype=float)
        if self.widths.ndim != 1 or self.widths.size < 3 or not np.all(
                np.isfinite(self.widths) & (self.widths > 0)):
            raise ValueError("need three or more periodic intervals of positive finite width")
        n = len(self.widths)
        i = np.arange(n)
        self.cells = (i[:, None] + [-1, 0, 1]) % n
        self.incidence = sparse.csr_matrix(
            (np.tile([-1., 1.], n),
             (np.repeat(i, 2), (i[:, None] + [0, 1]).ravel() % n)),
            shape=(n, n))

        # On cell i use the dimensionless coordinate t=(x-x_i)/h_i. Fit
        # the coefficients of 1,t,t² to the three original *integrals*.
        # The adjacent spans are measured with their own widths, even
        # across a refinement jump or the periodic seam. The polynomial
        # represents h_i times the physical field, so reconstruction and
        # integration use reciprocal factors of h_i.
        relative_widths = self.widths[self.cells] / self.widths[:, None]
        left = np.column_stack((-relative_widths[:, 0], np.zeros(n), np.ones(n)))
        right = left + relative_widths
        powers = np.arange(1, 4)
        moments = (right[:, :, None]**powers - left[:, :, None]**powers) / powers
        self.coefficients = np.linalg.inv(moments)

    def maps(self, sites):
        """Return nodal and integral interpolation rows at each site's cell fraction."""
        t = np.asarray(sites, dtype=float)
        if t.ndim != 1 or not np.all(np.isfinite(t) & (t >= 0) & (t <= 1)):
            raise ValueError("cell coordinates must be in [0,1]")
        n, m = len(self.widths), len(t)
        rows = np.arange(n*m).reshape(n, m)
        powers = np.arange(3)

        def stencil(factors):
            r, c, v = np.broadcast_arrays(rows[:, :, None], self.cells[:, None, :], factors)
            return sparse.csr_matrix((v.ravel(), (r.ravel(), c.ravel())), shape=(n*m, n))

        values = (t[:, None]**powers) @ self.coefficients
        integrals = (t[:, None]**(powers+1)/(powers+1)) @ self.coefficients
        integral_shape = stencil(values / self.widths[:, None, None])
        left_node = sparse.csr_matrix((np.ones(n*m), (rows.ravel(), np.repeat(np.arange(n),m))),
                                      shape=(n*m, n))
        # Start the nodal interpolant at the left endpoint and integrate
        # the reconstructed differences u[j+1]-u[j]. Its right endpoint
        # is u[i+1], since the integral shape preserves the cell moment.
        # Hence d(Nu)/dx = I(G u) throughout each cell. In a product
        # mesh the three derivatives commute, and Faraday can retain its
        # original integral incidence, irrespective of the changed metric.
        nodal_shape = left_node + stencil(integrals) @ self.incidence
        return nodal_shape.tocsr(), integral_shape.tocsr()
