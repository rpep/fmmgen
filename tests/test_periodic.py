"""Evaluation away from the particles, and copies of them on a lattice."""
import os

import numpy as np
import pytest
import sympy as sp

import fmmgen
from fmmgen.kernel import helmholtz, power_law, yukawa
from fmmgen.periodic import Lattice

TARGETS = fmmgen.available_targets()
if not TARGETS["cpu"]:
    pytest.skip(TARGETS["cpu"].detail, allow_module_level=True)
vulkan = pytest.mark.skipif(not TARGETS["vulkan"] and not os.environ.get("FMMGEN_REQUIRE_VULKAN"),
                            reason=TARGETS["vulkan"].detail)
BACKENDS = [("cartesian", "cpu"), ("spherical", "cpu"), ("kernel-independent", "cpu"), ("interpolation", "cpu"),
            pytest.param("cartesian", "vulkan", marks=vulkan),
            pytest.param("kernel-independent", "vulkan", marks=vulkan)]
DIPOLES = [b for b in BACKENDS if b != ("spherical", "cpu")]


def error(got, expected):
    return max(np.linalg.norm(g - e) / np.linalg.norm(e) for g, e in zip(got, expected))


def solver(backend, target="cpu", **options):
    return fmmgen.FMM(8 if backend == "interpolation" else 6, backend=backend, target=target, **options)


def strengths(rng, n, order):
    q = rng.uniform(-1, 1, (n, 3)) if order else rng.uniform(-1, 1, n)
    return q if order else q - q.mean()


def pairs(x, y, q):
    """Laplace potential and field at y, by NumPy. Coincident points do not act."""
    phi, field = np.zeros(len(y)), np.zeros((len(y), 3))
    for i in range(len(y)):
        d = y[i] - x
        r = np.sqrt((d * d).sum(axis=1))
        keep = r > 0
        d, r, s = d[keep], r[keep], q[keep]
        if q.ndim == 1:
            phi[i], field[i] = (s / r).sum(), (s / r**3) @ d
        else:   # S . grad G
            along = (s * d).sum(axis=1)
            phi[i] = -(along / r**3).sum()
            field[i] = (s / r[:, None]**3 - 3 * (along / r**5)[:, None] * d).sum(axis=0)
    return phi, field


@pytest.mark.parametrize("backend, target", BACKENDS)
def test_targets(backend, target):
    rng = np.random.default_rng(0)
    x, q = rng.uniform(-1, 1, (4000, 3)), strengths(rng, 4000, 0)
    # Beside the particles, among them, and exactly on some.
    y = np.concatenate([rng.uniform(-1.6, 1, (700, 3)), x[:100]])
    expected = pairs(x, y, q)
    tree = solver(backend, target).build(x, targets=y)
    phi, field = tree(q)
    assert phi.shape == (800,) and field.shape == (800, 3)
    assert error((phi, field), expected) < 2e-5
    assert error(tree(q, method="direct"), expected) < 1e-12
    if backend in ("cartesian", "spherical"):
        assert error(tree(q, method="barnes-hut"), expected) < 5e-3


@pytest.mark.parametrize("backend, target", DIPOLES)
def test_dipoles_at_targets(backend, target):
    rng = np.random.default_rng(1)
    x, y, q = rng.uniform(-1, 1, (3000, 3)), rng.uniform(-1, 1.5, (500, 3)), strengths(rng, 3000, 1)
    assert error(solver(backend, target, source_order=1).build(x, targets=y)(q), pairs(x, y, q)) < 5e-5


@pytest.mark.parametrize("target, accurate", [("cpu", False), pytest.param("vulkan", False, marks=vulkan),
                                              pytest.param("vulkan", True, marks=vulkan)])
def test_planar_and_accurate_targets(target, accurate):
    rng = np.random.default_rng(2)
    x, y, q = rng.uniform(-1, 1, (3000, 2)), rng.uniform(-1, 1.5, (500, 2)), strengths(rng, 3000, 0)
    full = [np.pad(p, ((0, 0), (0, 1))) for p in (x, y)]
    fmm = fmmgen.FMM(6, domain=fmmgen.Plane(), target=target, accurate=accurate)
    assert error(fmm.build(x, targets=y)(q), pairs(*full, q)) < 2e-5


@pytest.mark.parametrize("backend, target", BACKENDS)
def test_few_targets_and_few_sources(backend, target):
    rng = np.random.default_rng(3)
    for n, m in ((1, 1), (1, 3000), (3000, 1)):
        x, y, q = rng.uniform(-1, 1, (n, 3)), rng.uniform(-1, 1, (m, 3)), rng.uniform(1, 2, n)
        assert error(solver(backend, target).build(x, targets=y)(q), pairs(x, y, q)) < 5e-5


def film_series(x, y, q, Lx, Ly):
    """Exact sum over a film's copies, for targets above every source: a Fourier series in the plane."""
    area, reach = Lx * Ly, 30 / (y[:, 2].min() - x[:, 2].max())
    i, j = (np.arange(-n, n + 1) for n in (int(reach * Lx / 2 / np.pi) + 1, int(reach * Ly / 2 / np.pi) + 1))
    kx, ky = (v.ravel() for v in np.meshgrid(2 * np.pi * i / Lx, 2 * np.pi * j / Ly))
    kx, ky = kx[(kx != 0) | (ky != 0)], ky[(kx != 0) | (ky != 0)]
    k = np.hypot(kx, ky)
    slope = np.stack([1j * kx, 1j * ky, -k])
    s = q[:, None] if q.ndim == 1 else q @ slope
    phi, field = np.zeros(len(y)), np.zeros((len(y), 3))
    for m in range(len(y)):
        d = y[m] - x
        wave = s * np.exp(1j * (np.outer(d[:, 0], kx) + np.outer(d[:, 1], ky)) - np.outer(d[:, 2], k)) / k
        phi[m] = 2 * np.pi / area * (wave.sum().real - (q @ d[:, 2] if q.ndim == 1 else q[:, 2].sum()))
        field[m] = -2 * np.pi / area * (slope @ wave.sum(axis=0)).real
    return phi, field


@pytest.mark.parametrize("order", [0, 1])
@pytest.mark.parametrize("backend, target", BACKENDS)
def test_infinite_film(backend, target, order):
    if backend == "spherical" and order:
        pytest.skip("charges only")
    rng = np.random.default_rng(4)
    box = np.array([1.0, 0.8, 0.2])
    x, q = rng.uniform(-0.5, 0.5, (500, 3)) * box, strengths(rng, 500, order)
    y = rng.uniform(-0.5, 0.5, (40, 3)) * box + [0, 0, 0.5]
    # Every source is far from the targets, and most of their potential cancels, which takes a small angle.
    theta = 0.15 if backend in ("cartesian", "spherical") else None
    tree = solver(backend, target, source_order=order, domain=fmmgen.Space(period=(1.1, 0.8))).build(
        x, targets=y, theta=theta)
    assert error(tree(q), film_series(x, y, q, 1.1, 0.8)) < 1e-4


@pytest.mark.parametrize("order", [0, 1])
@pytest.mark.parametrize("Lx, Ly", [(1.0, 1.0), (1.0, 5.0), (3.0, 3.0)])
def test_lattice_to_many_digits(Lx, Ly, order):
    rng = np.random.default_rng(5)
    x, q = rng.uniform(-0.5, 0.5, (30, 3)), strengths(rng, 30, order)
    y = rng.uniform(-0.5, 0.5, (30, 3)) + [0, 0, 1.3]
    lattice = Lattice(None, order, x, y, (Lx, Ly, None), None, 14)
    phi, field = pairs(lattice.tile(x), y, np.concatenate([q] * len(lattice.near_shifts)))
    out = np.column_stack([phi, field])
    lattice.add(fmmgen.FMM(4)._library.lib, x, y, q.reshape(30, -1), out, (True, True, False))
    assert error((out[:, 0], out[:, 1:]), film_series(x, y, q, Lx, Ly)) < 1e-8


@pytest.mark.parametrize("order", [0, 1])
@pytest.mark.parametrize("backend, target", BACKENDS)
def test_finite_copies(backend, target, order):
    if backend == "spherical" and order:
        pytest.skip("charges only")
    rng = np.random.default_rng(6)
    x, q = rng.uniform(-0.5, 0.5, (400, 3)) * [1, 1, 0.1], strengths(rng, 400, order)
    period, copies = (1.05, 1.2), (7, 5)
    shifts = np.array([(i * 1.05, j * 1.2, 0.0) for i in range(-3, 4) for j in range(-2, 3)])
    expected = pairs((x[None] + shifts[:, None]).reshape(-1, 3), x, np.concatenate([q] * len(shifts)))
    # At the particles, without targets of their own.
    tree = solver(backend, target, source_order=order, domain=fmmgen.Space(period, copies)).build(x)
    assert error(tree(q), expected) < 5e-5


def test_field_repeats_and_ignores_where_the_cell_starts():
    """Moving particles by whole periods changes nothing."""
    rng = np.random.default_rng(7)
    x, q = rng.uniform(0, 1, (300, 3)) * [1, 1, 0.2], strengths(rng, 300, 0)
    moved = x.copy()
    moved[:100, 0] += 1.0
    fmm = fmmgen.FMM(10, backend="kernel-independent", domain=fmmgen.Space(period=(1.0, 1.0)))
    a, b = fmm.build(x), fmm.build(moved)
    assert error(b(q)[1:], a(q)[1:]) < 1e-6
    ends = fmm.build(x, targets=[[0.0, 0.3, 0.5], [1.0, 0.3, 0.5]])(q)
    np.testing.assert_allclose(ends[1][0], ends[1][1], rtol=1e-5)


def test_net_charge_in_a_film():
    """The field of a charged sheet is 2 pi sigma on average, whatever constant the potential has."""
    rng = np.random.default_rng(8)
    x = rng.uniform(0, 1, (400, 3)) * [1, 1, 0.01]
    y = np.array([[0.2, 0.3, 3.0], [0.7, 0.1, -3.0]])
    phi, field = fmmgen.FMM(8, domain=fmmgen.Space(period=(1.0, 1.0))).build(x, targets=y)(np.ones(400))
    np.testing.assert_allclose(field, 2 * np.pi * 400 * np.array([[0, 0, 1], [0, 0, -1]]), atol=0.1)


@pytest.mark.parametrize("kernel, period", [(yukawa(4.0), (1.0, 1.0, 1.0)), (power_law(6), (1.0, 1.0, 1.0)),
                                            (power_law(sp.Rational(5, 2)), (1.0, 1.0))])
def test_other_kernels(kernel, period):
    rng = np.random.default_rng(9)
    x, q = rng.uniform(-0.5, 0.5, (200, 3)), rng.uniform(1, 2, 200)
    f = sp.lambdify(kernel.variables, kernel.expr, "numpy")
    big = 30
    axes = [np.arange(-big, big + 1) if d < len(period) else [0] for d in range(3)]
    shifts = np.stack(np.meshgrid(*axes, indexing="ij"), -1).reshape(-1, 3)
    # The pairs of one target with 200 particles and their copies.
    d = x[0] - x[:, None] - shifts
    d = d.reshape(-1, 3)
    keep = (d != 0).any(axis=1)
    values = np.repeat(q, len(shifts))[keep] * f(*d[keep].T)
    expected = values.sum()
    got = fmmgen.FMM(8, kernel=kernel, backend="interpolation", domain=fmmgen.Space(period=period)).build(
        x, targets=x[:1])(q)[0][0]
    if len(period) == 2:   # and beyond the block, as an integral over the rest of the plane
        angle = np.linspace(0, 2 * np.pi, 20001)[:-1]
        wide = np.maximum(abs(np.cos(angle)), abs(np.sin(angle)))
        expected += q.sum() * 2 * np.pi * np.mean(wide**0.5) * 2 / 30.5**0.5
    assert abs(got - expected) < 1e-5 * abs(expected)


def test_no_definite_sum():
    x = np.random.default_rng(0).uniform(0, 1, (50, 3))
    with pytest.raises(ValueError, match="shape of the whole"):
        fmmgen.FMM(4, domain=fmmgen.Space(period=(1.0, 1.0, 1.0))).build(x)
    # But a finite number has one.
    fmmgen.FMM(4, domain=fmmgen.Space(period=(1.0, 1.0, 1.0), copies=(3, 3, 3))).build(x)
    with pytest.raises(ValueError, match="oscillating"):
        fmmgen.FMM(4, backend="kernel-independent", kernel=helmholtz(3.0),
                   domain=fmmgen.Space(period=(1.0,))).build(x)


def test_errors():
    x = np.random.default_rng(0).uniform(0, 1, (50, 3))
    fmm = fmmgen.FMM(4)
    for options in (dict(targets=np.zeros((2, 2))), dict(targets=np.zeros((0, 3))), dict(targets=[[np.nan, 0, 0]])):
        with pytest.raises(ValueError):
            fmm.build(x, **options)
    for options in (dict(period=(None, None)), dict(period=(1.0, -1.0)), dict(copies=(3, 3)),
                    dict(period=(1.0, 1.0), copies=(2, 3)), dict(period=(1.0,), copies=(3, 3)),
                    dict(period=(1.0,) * 4)):
        with pytest.raises(ValueError):
            fmmgen.Space(**options)
    with pytest.raises(ValueError, match="at most 2"):
        fmmgen.Plane(period=(1.0,) * 3)
    with pytest.raises(TypeError, match="domain must be"):
        fmmgen.FMM(4, domain=2)


def test_domains_as_values():
    """As keys, and as they are printed in the table of `compare`."""
    assert fmmgen.Plane(period=1) == fmmgen.Plane(period=(1.0, None)) != fmmgen.Plane()
    assert fmmgen.Plane() != fmmgen.Space() and len({fmmgen.Space(), fmmgen.Space()}) == 1
    assert [repr(d) for d in (fmmgen.Space(), fmmgen.Plane((1, None), (3,)))] == [
        "Space()", "Plane(period=(1.0, None), copies=(3, 1))"]


@pytest.mark.parametrize("potential, field", [(True, False), (False, True)])
def test_one_output(potential, field):
    rng = np.random.default_rng(10)
    x, q = rng.uniform(-0.5, 0.5, (300, 3)), strengths(rng, 300, 0)
    film = fmmgen.Space(period=(1.1, 1.1))
    both = fmmgen.FMM(6, domain=film)(x, q)
    one = fmmgen.FMM(6, potential=potential, field=field, domain=film)(x, q)
    np.testing.assert_allclose(one, both[0 if potential else 1], rtol=1e-9, atol=1e-9)
