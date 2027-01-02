"""Copies of the particles on a rectangular lattice: a finite number of them, or infinitely many.

Copies close to the targets are ordinary sources for the FMM. The potential of all the others is smooth
where the targets are, so it is interpolated: F(d), the sum of G(d - T) over their displacements T, is
tabulated once, and each solve takes the sources to a small grid, multiplies by F between that grid and
one around the targets, and interpolates there. All this is in double precision, whatever the backend.

F is summed over growing blocks of copies, symmetric about the centre, and the limit is extrapolated from
the powers of the block's size that remain. If the plain sum diverges, as for charges with 1/r, F is relative
to its value at d = 0: that constant has no effect on fields, nor on the potential if the charges add up to 0.
If even that diverges, the answer depends on the shape of the block, and there is none to return.
"""
import itertools
import math
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import sympy as sp

from .bessel import NUMPY
from .kernel import source_numbers
from .utils import output_size

_TABLE = 26            # Chebyshev points per axis for F
_BLOCKS = (5, 7, 10, 14, 20, 28, 40)   # sizes of the blocks of copies for the extrapolation
_LARGEST = 100_000     # copies in the last of those
_MOST = 4_000_000      # copies to add up without it


def _function(kernel):
    """The kernel as a NumPy function of x, y and z, of which a two-dimensional one ignores the last."""
    if kernel is None:
        return lambda x, y, z: 1.0 / np.sqrt(x * x + y * y + z * z)
    scalar = {name: np.vectorize(getattr(math, name), otypes=[float]) for name in ("erf", "erfc", "gamma")}
    f = sp.lambdify(kernel.variables, kernel.expr, modules=[scalar, NUMPY, "numpy"])

    def g(x, y, z):
        with np.errstate(under="ignore"):
            return f(*(x, y, z)[:len(kernel.variables)]) * np.ones(np.broadcast(x, y, z).shape)
    return g


def _points(p):
    """Chebyshev points of the first kind on [-1, 1]."""
    return np.cos(math.pi * (np.arange(p) + 0.5) / p)


def _interpolate(t, p):
    """[i, k]: value at t[i] of the polynomial that is 1 at point k and 0 at the others."""
    order = np.arange(p)
    # Point values to coefficients of the Chebyshev polynomials, by discrete orthogonality.
    coefficients = 2.0 / p * np.cos(np.outer(order, math.pi * (order + 0.5) / p))
    coefficients[0] *= 0.5
    return np.cos(np.outer(np.arccos(np.clip(t, -1.0, 1.0)), order)) @ coefficients


def _shifts(counts, period):
    """Displacements of the copies with indices up to counts[d] on either side."""
    axes = [np.arange(-n, n + 1) for n in counts]
    return np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3) * period


class Lattice:
    """Copies of sources in one box, seen from targets in another.

    period: distance between copies along x, y and z; None where there are none.
    copies: how many there are along each axis, counting the original in the middle; None for infinitely many.
    """

    def __init__(self, kernel, source_order, sources, targets, period, copies, points):
        self.period = np.array([p or 0.0 for p in period], dtype=float)
        self.repeated = [p is not None for p in period]
        self.g, self.p, self.source_order = _function(kernel), points, source_order
        self.dim = 3 if kernel is None else kernel.dim
        boxes = [(x.min(axis=0), x.max(axis=0)) for x in (sources, targets)]
        self.centre = [0.5 * (low + high) for low, high in boxes]
        half = [0.5 * (high - low) for low, high in boxes]
        reach = np.abs(self.centre[1] - self.centre[0]) + half[0] + half[1]   # most of |target - source|
        size = reach.max() or min(p for p in period if p)
        # A flat box still needs some thickness, for derivatives across it.
        self.half = [np.maximum(h, 0.05 * size) for h in half]
        self.reach = np.abs(self.centre[1] - self.centre[0]) + self.half[0] + self.half[1]
        size = self.reach.max()
        # Copies whose sources can be closer than `size` to a target, beyond how far apart both can be.
        self.near = np.array([math.ceil((e + size) / p - 1e-9) - 1 if p else 0
                              for e, p in zip(self.reach, self.period)])
        self.outer = None
        if copies is not None:
            self.outer = np.array([(c - 1) // 2 for c in copies])
            self.near = np.minimum(self.near, self.outer)
        self.near_shifts = _shifts(self.near, self.period)
        self.matrix = None
        if self.outer is None or (self.outer > self.near).any():
            self._tabulate()

    def _sum(self, d, counts, inside, relative):
        """Sum of G(d - T) over the copies up to counts, but not those up to `inside`."""
        T = _shifts(counts, self.period)
        index = np.rint(np.divide(T, self.period, out=np.zeros_like(T), where=self.period > 0))
        T = T[(np.abs(index) > inside).any(axis=1)]
        step = max(1, 2_000_000 // len(d))

        def part(i):
            t = T[i:i + step]
            v = self.g(*(d[:, None, k] - t[None, :, k] for k in range(3)))
            if relative:
                v = v - self.g(*(-t[None, :, k] for k in range(3)))
            return v.sum(axis=1)
        with ThreadPoolExecutor(os.cpu_count()) as pool:
            return sum(pool.map(part, range(0, len(T), step)), np.zeros(len(d)))

    def _infinite(self, d):
        dims, L = sum(self.repeated), max(self.period)
        far = np.array([1e3, 2e3, 1e4, 2e4]) * L
        with np.errstate(all="ignore"):
            v = np.array([complex(self.g(*(r * u for u in (0.48, 0.6, 0.64)))) for r in far])
            degree = np.log2(np.abs(v[1::2] / v[::2]))
        if v.imag.any():
            raise ValueError("copies of an oscillating kernel cannot be summed to infinity: give copies")
        unit = max(np.abs(self.g(*(L * u for u in (0.48, 0.6, 0.64)))), 1e-300)
        if np.abs(v[2]) < 1e-30 * unit or degree[0] < -30:   # decays exponentially
            return self._short(d, unit)
        rise = np.real(v[1::2] - v[::2])
        if rise[0] and abs(rise[1] / rise[0] - 1) < 1e-6:   # a logarithm, whose derivatives are powers
            degree = np.zeros(2)
        if abs(degree[0] - degree[1]) > 1e-6:
            raise ValueError("this kernel does not decay as a power of the distance, or faster: give copies")
        degree = round(degree[1] * 1e6) / 1e6
        if dims + degree - 2 > -1e-6:
            raise ValueError(
                f"an infinite lattice along {dims} ax{'es' if dims > 1 else 'is'} has no definite sum for a kernel "
                f"that decays as r^{degree:g}: it depends on the shape of the whole. Repeat fewer axes, or give copies")
        relative = dims + degree > -1e-6
        first = dims + degree - 2 * relative
        # With b blocks, eliminate the b - 1 leading powers of the size, which go down in steps of 2.
        # Their proportions stay the same, and are close to a cube's: `each` copies, an odd number, per unit of size.
        each = np.array([2 * round((L / p - 1) / 2) + 1 if p else 0 for p in self.period])
        base = max(math.ceil((n + 0.5) / e - 0.5) for n, e in zip(self.near, each) if e)
        blocks = np.array([base + b * max(1, math.ceil(base / 2)) for b in _BLOCKS])
        blocks = blocks[[np.prod((2.0 * blocks[i] + 1) * each[each > 0]) < _LARGEST for i in range(len(blocks))]]
        if len(blocks) < 4:
            raise ValueError("the periods are too different to add up infinitely many copies: give copies")
        sums, inside = [], self.near
        total = 0.0
        for b in blocks:
            counts = np.where(self.repeated, ((2 * b + 1) * each - 1) // 2, 0)
            total = total + self._sum(d, counts, inside, relative)
            inside = counts
            sums.append(total)

        def limit(k):
            x = (blocks[k:] + 0.5) / (blocks[-1] + 0.5)
            powers = [0.0, *(first - 2 * j for j in range(len(x) - 1))]
            return np.linalg.solve(np.stack([x**power for power in powers], 1), np.array(sums[k:]))[0]
        best, check = limit(0), limit(1)
        self.error = np.abs(best - check).max() / max(np.abs(best).max(), 1e-300)
        if not self.error < 1e-7:
            raise ValueError("the sum over the lattice did not converge for this kernel: give copies")
        return best

    def _short(self, d, unit):
        total, inside, b = 0.0, self.near, int(self.near.max())
        needed = min(p for p in self.period if p)
        while np.abs(self.g(*(needed * u for u in (0.48, 0.6, 0.64)))) > 1e-15 * unit:
            needed *= 1.5
        if np.prod([2 * needed / p + 1 for p in self.period if p]) > _MOST:
            raise ValueError("this kernel decays too slowly over a period to add up its copies: give copies")
        while True:
            b += max(1, b // 4)
            counts = np.where(self.repeated, b, 0)
            more = self._sum(d, counts, inside, False)
            total, inside = total + more, counts
            if np.abs(more).max() <= 1e-15 * max(np.abs(total).max(), 1e-15 * unit):
                self.error = 1e-15
                return total

    def _tabulate(self):
        node = _points(_TABLE)
        rng = np.random.default_rng(0)
        some = rng.uniform(0.5, 1.5, (20, 3)) * self.reach
        value = self.g(*some.T)
        even = all(np.allclose(self.g(*(some * np.where(np.arange(3) == d, -1, 1)).T), value, rtol=1e-12, atol=0)
                   for d in range(3))
        # A kernel that is even along every axis needs one octant only.
        axis = np.arange(_TABLE // 2 if even else _TABLE)
        grid = np.stack(np.meshgrid(*(node[axis] * r for r in self.reach), indexing="ij"), -1)
        d = grid.reshape(-1, 3)
        if self.outer is None:
            F = self._infinite(d)
        else:
            if np.prod(2.0 * self.outer + 1) > _MOST:
                raise ValueError("too many copies to add up: leave out copies for infinitely many")
            F = self._sum(d, self.outer, self.near, False)
            self.error = 0.0
        F = F.reshape(grid.shape[:3])
        if even:
            full = np.concatenate([axis, axis[::-1]])
            F = F[np.ix_(full, full, full)]
        # From the table to F between the points of the two grids: [target xyz][source xyz].
        node = _points(self.p)
        p = self.p
        for k in range(3):
            x = self.centre[1][k] + self.half[1][k] * node
            y = self.centre[0][k] + self.half[0][k] * node
            at = (x[:, None] - y[None, :]).ravel() / self.reach[k]
            F = np.tensordot(F, _interpolate(at, _TABLE), axes=(0, 1))   # the next axis comes to the front
        F = F.reshape((p,) * 6).transpose(0, 2, 4, 1, 3, 5)
        self.matrix = F.reshape(p**3, p**3)

    def tile(self, positions):
        """Sources for the FMM: every close copy, the original included."""
        return (positions[None] + self.near_shifts[:, None, :positions.shape[1]]).reshape(-1, positions.shape[1])

    def add(self, library, positions, targets, S, out, computed, source_order=None):
        """Add what the distant copies of sources S, (n, source size), do at the targets to `out`.

        computed: which of the potential, the field and its gradient are its columns.
        library: the compiled one of any `FMM`.
        source_order: that of S, if not the one given at first. Positions may be only some of the sources.
        """
        if self.matrix is None:
            return
        numbers = source_numbers(self.source_order if source_order is None else source_order, self.dim)
        powers = np.array([(*n, 0)[:3] for n in numbers], dtype=np.int32)
        if self.dim == 2:   # the grids are three-dimensional, but nothing depends on z
            out, wanted = np.zeros((len(out), output_size(3, *computed))), out
        parts = 2 if np.iscomplexobj(S) else 1
        node = _points(self.p)
        apart = node[:, None] - node + np.eye(self.p)
        weight = 1.0 / apart.prod(axis=1)
        grid = np.zeros((parts, self.p**3))
        library.fmmgen_gather(self.p, node, weight, self.centre[0], self.half[0], positions, len(positions),
                              S.view(np.float64), len(powers), powers, parts, grid)
        if np.iscomplexobj(S) or np.iscomplexobj(self.matrix):
            value = self.matrix @ (grid[0] + 1j * grid[1])
            grid = np.stack([value.real, value.imag])
        else:
            grid = (self.matrix @ grid[0])[None]
        library.fmmgen_spread(self.p, node, weight, self.centre[1], self.half[1], targets, len(targets),
                              np.ascontiguousarray(grid), parts, out.shape[1], out.view(np.float64))
        if self.dim == 2:
            kept = [k for part, k in zip(computed, ([1], [1, 1, 0], [1, 1, 0, 1, 0, 0])) if part]
            wanted += out[:, np.concatenate(kept) == 1]


def check_lattice(period, copies, dim):
    """(period, copies) with an entry for each of x, y and z, or an error."""
    def three(v, name):
        v = tuple(v) if np.iterable(v) else (v,)
        if len(v) > dim:
            raise ValueError(f"{name} must have at most {dim} entries")
        return v + (None,) * (3 - len(v))
    period = three(period, "period")
    if not any(p is not None for p in period):
        raise ValueError("period needs a distance along at least one axis")
    if not all(p is None or (np.isfinite(p) and p > 0) for p in period):
        raise ValueError("period must consist of positive distances, and None for axes without copies")
    period = tuple(None if p is None else float(p) for p in period)
    if copies is not None:
        copies = tuple(1 if c is None else c for c in three(copies, "copies"))
        for c, p in itertools.zip_longest(copies, period):
            if c != int(c) or c < 1 or c % 2 == 0:
                raise ValueError("copies must be odd numbers: the original is in the middle")
            if c > 1 and p is None:
                raise ValueError("copies along an axis need a period there")
        copies = tuple(map(int, copies))
    return period, copies
