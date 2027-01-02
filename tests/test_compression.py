"""Expansions without the numbers that a pde of the kernel gives."""
import numpy as np
import pytest
import sympy as sp

import fmmgen
from fmmgen import Kernel
from fmmgen.backend import CartesianBackend
from fmmgen.kernel import _Compression, helmholtz_cos, multi_indices, numeric_derivative_tensor, yukawa

r = sp.Symbol("r", positive=True)
BIHARMONIC = Kernel.radial(r, r, pde={(4, 0, 0): 1, (0, 4, 0): 1, (0, 0, 4): 1, (2, 2, 0): 2, (2, 0, 2): 2,
                                      (0, 2, 2): 2})


@pytest.mark.parametrize("kernel", [yukawa(1.5), helmholtz_cos(2.0), BIHARMONIC], ids=["yukawa", "cos", "biharmonic"])
def test_the_pde_gives_the_other_derivatives(kernel):
    small = _Compression(kernel, 6, 0, 1)
    D = numeric_derivative_tensor(kernel, 6, (0.7, -0.4, 1.1))
    for n in multi_indices(3, 6):
        got = sum(float(c) * float(D[k]) for k, c in small.expand(n).items())
        assert got == pytest.approx(float(D[n]), rel=1e-9, abs=1e-9)
        assert set(small.expand(n)) <= set(small.multipole)


def test_sizes():
    for p in range(1, 7):
        assert _Compression(yukawa(1.0), p, 0, 1).sizes() == ((p + 1)**2, (p + 1)**2)
    # A quadrupole zz is partly a charge in a pde with a term of order 0.
    assert _Compression(yukawa(1.0), 4, 2, 1).lowest == 0


def test_full_expansions_if_the_pde_does_not_help():
    x, y, z = sp.symbols("x y z", real=True)
    # Two terms with the highest derivative along z.
    pde = {(3, 0, 1): 1, (1, 2, 1): 1, (1, 0, 3): 1, (2, 1, 1): 1, (0, 3, 1): 1, (0, 1, 3): 1}
    kernel = Kernel(2 / sp.sqrt(x**2 + y**2 + z**2), (x, y, z), pde=pde, method="symbolic")
    fmm = fmmgen.FMM(3, kernel)
    assert not fmm._operators(fmm._source_orders).compress


TARGETS = [t for t, status in fmmgen.available_targets().items() if status]


@pytest.mark.parametrize("target", TARGETS)
@pytest.mark.parametrize("kernel, options", [
    (yukawa(1.0), {}), (yukawa(6.0), dict(source_order=1)), (yukawa(2.0), dict(source_order=2)),
    (yukawa(1.0), dict(source_order=(0, 1))), (yukawa(1.0), dict(gradient=True)), (helmholtz_cos(1.0), {}),
    (BIHARMONIC, {}), (None, dict(source_order=2)), (None, dict(source_order=3))],
    ids=["yukawa", "dipoles", "quadrupoles", "both", "gradient", "cos", "biharmonic", "1/r-2", "1/r-3"])
def test_as_accurate_as_full_expansions(kernel, options, target, monkeypatch):
    rng = np.random.default_rng(0)
    x, errors = rng.uniform(-1, 1, (4000, 3)), []
    for compressed in (True, False):
        if not compressed:
            monkeypatch.setattr(CartesianBackend, "compressed", lambda self, problem: False)
        fmm = fmmgen.FMM(5, kernel, target=target, accurate=target == "vulkan", **options)
        operators = fmm._operators(fmm._source_orders)
        assert operators.compress == compressed
        q = np.random.default_rng(1).normal(size=(4000, fmm.source_size))
        errors.append(fmm.build(x, ncrit=16).errors(q, samples=None))
    a, b = errors
    for name in b:
        # Not the mean: a point where the potential nearly cancels can decide it.
        for what in ("whole", "median", "p99"):
            assert getattr(a[name], what) < 1.3 * getattr(b[name], what) + 3e-6
    assert b["potential"].whole < 1e-3


@pytest.mark.parametrize("target", TARGETS)
def test_several_sets(target):
    rng = np.random.default_rng(0)
    x, q = rng.uniform(-1, 1, (2000, 3)), rng.normal(size=(2000, 2))
    tree = fmmgen.FMM(5, yukawa(1.0), target=target).build(x, ncrit=16)
    phi, field = tree(q)
    for k in range(2):
        for got, want in zip((phi[:, k], field[:, k]), tree(q[:, k])):
            assert np.linalg.norm(got - want) < (1e-12 if target == "cpu" else 1e-5) * np.linalg.norm(want)
