"""The interpolation backend: what is generated, and results against direct sums."""
import os

import numpy as np
import pytest
import sympy as sp

import fmmgen
from fmmgen.interpolation import homogeneous_degree
from fmmgen.kernel import (Kernel, gaussian_screened_coulomb, helmholtz, lennard_jones, power_law, softened_power,
                           yukawa)
from fmmgen.printers import CCodePrinter, CXXCodePrinter

NAME = "interpolation"
X, Y, Z = sp.symbols("x y z")
R = sp.sqrt(X**2 + Y**2 + Z**2)
GAUSS = Kernel(sp.exp(-4 * R**2), (X, Y, Z))
KERNELS = {
    "laplace": (None, 0), "fractional": (power_law(sp.Rational(5, 2)), 0), "gauss": (GAUSS, 0),
    "erf": (gaussian_screened_coulomb(3.0), 0), "growing": (softened_power(0.3, -1), 0),
    "neither-even-nor-odd": (Kernel(X / R**3 + 1 / R, (X, Y, Z)), 0),
    "dipoles": (power_law(1), 1), "quadrupoles": (yukawa(2.0), 2),
}


def error(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


def points(name, n):
    x = np.random.default_rng(0).uniform(-1, 1, (n, 3))
    return x**5 if name == "cluster" else x


# ---- generation ----

def test_degree():
    for a in (1, sp.Rational(5, 2), 6, 2.3):
        assert homogeneous_degree(power_law(a)) == pytest.approx(-float(a), abs=1e-12)
    # Each looks like a power of r close to, or far from, its own length.
    for kernel in (lennard_jones(1, 0.1), yukawa(1e-9), softened_power(1e-6), gaussian_screened_coulomb(3e6)):
        assert homogeneous_degree(kernel) is None


def test_half_powers_need_no_pow():
    x = sp.Symbol("x")
    for printer, root in ((CCodePrinter(minpow=64), "sqrt"), (CXXCodePrinter(minpow=64), "std::sqrt")):
        for p in (-7, -3, 3, 5):
            code = printer.doprint((x + 2) ** sp.Rational(p, 2))
            assert "pow" not in code and root in code
            value = eval(code.replace("std::", ""), {"x": 1.7, "sqrt": np.sqrt})
            assert value == pytest.approx(3.7 ** (p / 2), rel=1e-14)


def test_files(tmp_path):
    man = fmmgen.generate(yukawa(1.0), 6, "ops", backend=NAME, orders=[4, 6], source_order=1, src_dir=str(tmp_path))
    assert man.files == ["ops_interpolation.h"] and man.dependencies == []
    assert "FMMGEN_INTERPOLATION_SOURCES 3 " in (tmp_path / "ops_interpolation.h").read_text()


@pytest.mark.parametrize("kernel, options, error", [
    (yukawa(1.0), dict(orders=[1]), ValueError), (yukawa(1.0), dict(orders=[13]), ValueError),
    (yukawa(1.0), dict(targets="vulkan", orders=[9]), ValueError), (yukawa(1.0), dict(targets="cuda"), ValueError),
    (yukawa(1.0), dict(planar=True), ValueError),
    (yukawa(1.0), dict(language="fortran"), NotImplementedError), (helmholtz(1.0), dict(orders=[4]), ValueError),
    (yukawa(1.0, dim=2, pde=None), dict(orders=[4]), ValueError),
])
def test_restrictions(tmp_path, kernel, options, error):
    with pytest.raises(error):
        fmmgen.generate(kernel, 4, "ops", backend=NAME, src_dir=str(tmp_path), **options)


def test_shaders(tmp_path):
    def shaders():
        return {f.name for f in tmp_path.glob("*.comp")}

    def run(**kw):
        return fmmgen.generate(power_law(1), 4, "ops", backend=NAME, src_dir=str(tmp_path), **kw)

    man = run(orders=[4, 6], targets=("cpu", "vulkan"))
    assert "vulkan" in man.dependencies and set(man.files) == shaders() | {"ops_interpolation.h"}
    assert len(shaders()) == 17
    run(orders=[4], targets="vulkan")
    assert len(shaders()) == 9          # those of order 6 are gone
    run(orders=[4])
    assert not shaders()


# ---- end to end ----

@pytest.fixture(scope="module", params=["cpu", "vulkan"])
def target(request):
    status = fmmgen.available_targets()[request.param]
    if not status:
        if request.param == "vulkan" and os.environ.get("FMMGEN_REQUIRE_VULKAN"):
            pytest.fail(status.detail)
        pytest.skip(status.detail)
    return request.param


@pytest.fixture(scope="module")
def solver(tmp_path_factory, target):
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("FMMGEN_CACHE_DIR", str(tmp_path_factory.mktemp("cache")))
        yield lambda kernel=None, order=6, **kw: fmmgen.FMM(order=order, kernel=kernel, backend=NAME,
                                                                  target=target, **kw)


@pytest.mark.parametrize("name", KERNELS)
def test_accuracy(solver, target, name):
    kernel, source_order = KERNELS[name]
    # The potential, then the field, which differentiates the interpolant and so loses some accuracy. At order 12
    # rounding is what limits the field of a kernel that is smooth at r = 0, in the small cells of a cluster.
    # The GPU stops at single precision, which the field in small cells feels most.
    cases = ((4, (5e-3, 3e-2)), (8, (3e-6, 3e-5)), (12, (3e-8, 1e-5))) if target == "cpu" else (
        (4, (5e-3, 3e-2)), (8, (3e-5, 3e-3)))
    for order, tolerances in cases:
        fmm = solver(kernel, order, source_order=source_order)
        for shape in ("cube", "cluster"):
            x = points(shape, 6000)
            q = np.random.default_rng(1).uniform(-1, 1, (len(x), fmm.source_size))
            tree = fmm.build(x, ncrit=40)
            for got, exact, tolerance in zip(tree(q), tree(q, method="direct"), tolerances):
                assert error(got, exact) < tolerance


@pytest.mark.parametrize("name", ["laplace", "neither-even-nor-odd", "dipoles", "quadrupoles"])
def test_direct_sum_agrees_with_the_cartesian_backend(solver, name):
    kernel, source_order = KERNELS[name]
    x = points("cube", 500)
    fmm = solver(kernel, 4, source_order=source_order)
    q = np.random.default_rng(1).uniform(-1, 1, (len(x), fmm.source_size))
    other = fmmgen.FMM(order=3, kernel=kernel, source_order=source_order)
    for a, b in zip(fmm.build(x)(q, method="direct"), other.build(x)(q, method="direct")):
        assert error(a, b) < 1e-12


@pytest.mark.parametrize("unit", [1e-9, 1e3])
def test_units(solver, unit):
    g = np.stack(np.meshgrid(*[np.linspace(-1, 1, 14)] * 3), axis=-1).reshape(-1, 3)
    x = unit * (g + np.random.default_rng(0).uniform(-0.01, 0.01, g.shape))
    q = np.random.default_rng(1).uniform(-1, 1, len(x))
    tree = solver(lennard_jones(1e-21, 0.1 * unit), 8).build(x, ncrit=20)
    for got, exact in zip(tree(q), tree(q, method="direct")):
        assert error(got, exact) < 1e-4


def test_coincident_particles(solver):
    # They act on each other if the kernel is finite there, but never on themselves.
    x = np.repeat(points("cube", 1500), 2, axis=0)
    q = np.random.default_rng(1).uniform(-1, 1, len(x))
    r2 = ((x[:, None] - x) ** 2).sum(axis=2)
    exact = np.exp(-4 * r2) @ q - q
    tree = solver(GAUSS, 8).build(x, ncrit=20)
    assert error(tree(q, method="direct")[0], exact) < 1e-12
    assert error(tree(q)[0], exact) < 1e-5


@pytest.mark.parametrize("n", [1, 2, 50])
def test_few_particles(solver, n):
    x, q = points("cube", n), np.ones(n)
    tree = solver().build(x, ncrit=1)
    for got, exact in zip(tree(q), tree(q, method="direct")):
        np.testing.assert_allclose(got, exact, atol=1e-3 * np.abs(exact).max())


def test_options(solver):
    x, q = points("cube", 1000), np.ones(1000)
    fmm = solver()
    rounding = 1e-13 if fmm.target == "cpu" else 1e-5   # other code, which rounds differently
    for options, both in zip((dict(field=False), dict(potential=False)), fmm(x, q)):
        np.testing.assert_allclose(solver(**options)(x, q), both, rtol=0, atol=rounding * np.abs(both).max())
    with pytest.raises(ValueError, match="interpolation"):
        solver(dim=2)
    with pytest.raises(ValueError, match="opening angle"):
        solver().build(x, theta=0.5)
    with pytest.raises(ValueError, match="Barnes-Hut"):
        solver().build(x)(q, method="barnes-hut")
