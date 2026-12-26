"""Kernels whose own length and energy are far from 1, and planar kernels, against direct sums in NumPy."""
import numpy as np
import pytest
import sympy as sp

import fmmgen
from fmmgen.backend import _is_laplace
from fmmgen.kernel import (Kernel, ewald_real, gaussian_screened_coulomb, lennard_jones, power_law, softened_power,
                           yukawa)


def test_laplace_is_recognised_at_every_scale():
    x, y, z = sp.symbols("x y z")
    assert _is_laplace(power_law(1)) and _is_laplace(Kernel(1 / sp.sqrt(x**2 + y**2 + z**2), (x, y, z)))
    for kernel in (gaussian_screened_coulomb(3e6), softened_power(1e-8), yukawa(1e-9), ewald_real(1e-8)):
        assert not _is_laplace(kernel)


@pytest.fixture(scope="module", autouse=True)
def cache(tmp_path_factory):
    status = fmmgen.available_targets()["cpu"]
    if not status:
        pytest.skip(status.detail)
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("FMMGEN_CACHE_DIR", str(tmp_path_factory.mktemp("cache")))
        yield


def check(fmm, x, potential):
    q = np.random.default_rng(1).uniform(-1, 1, len(x))
    r = np.linalg.norm(x[:, None] - x, axis=2) + np.diag(np.full(len(x), np.inf))
    exact = potential(r) @ q
    tree = fmm.build(x, ncrit=20)
    for method, tolerance in (("direct", 1e-12), ("fmm", 1e-3)):
        assert np.linalg.norm(tree(q, method=method)[0] - exact) < tolerance * np.linalg.norm(exact)


@pytest.mark.parametrize("unit, epsilon", [(1e-9, 1e-21), (1e3, 1e25)])
def test_lennard_jones_in_any_unit(unit, epsilon):
    # sigma^12 is a fraction whose numerator or denominator no integer type, nor always a double, can hold.
    x = np.stack(np.meshgrid(*[np.linspace(-1, 1, 8)] * 3), axis=-1).reshape(-1, 3) * unit
    sigma = 0.1 * unit
    check(fmmgen.FMM(order=4, kernel=lennard_jones(epsilon, sigma)), x,
          lambda r: 4 * epsilon * ((sigma / r) ** 12 - (sigma / r) ** 6))


def test_planar_yukawa():
    x = np.random.default_rng(0).uniform(-1, 1, (500, 2))
    fmm = fmmgen.FMM(order=4, kernel=yukawa(2.0), domain=fmmgen.Plane())
    check(fmm, x, lambda r: np.where(np.isinf(r), 0, np.exp(-2 * r) / r))
