"""Kernels of two dimensions, -log(r) and K0(k r), and the Bessel functions in them."""
import ctypes
import itertools
import os
import re
import shutil
import subprocess
from pathlib import Path

import mpmath
import numpy as np
import pytest
import sympy as sp

import fmmgen
from fmmgen.bessel import besselk, definitions, needed
from fmmgen.kernel import Kernel, generate_kernel_code, laplace_2d, yukawa, yukawa_2d

TARGETS = fmmgen.available_targets()
if not TARGETS["cpu"]:
    pytest.skip(TARGETS["cpu"].detail, allow_module_level=True)
vulkan = pytest.mark.skipif(not TARGETS["vulkan"] and not os.environ.get("FMMGEN_REQUIRE_VULKAN"),
                            reason=TARGETS["vulkan"].detail)
ON = pytest.mark.parametrize("target", ["cpu", pytest.param("vulkan", marks=vulkan)])
EIGEN = Path(__file__).parents[1] / "third_party" / "eigen"
CXX = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++")


def error(got, exact):
    return np.linalg.norm(got - exact) / np.linalg.norm(exact)


def compiled(tmp_path, text, command, name="bessel"):
    source = tmp_path / name
    source.write_text(text)
    library = tmp_path / f"{name}.so"
    subprocess.run([*command, "-O2", "-shared", "-fPIC", source, "-o", library, "-lm"], cwd=tmp_path, check=True)
    return ctypes.CDLL(str(library))


def on_array(function, number=ctypes.c_double, by_reference=False):
    function.restype = number
    if by_reference:
        return lambda x: np.array([function(ctypes.byref(number(v))) for v in x])
    function.argtypes = [number]
    return lambda x: np.array([function(v) for v in x])


# Everywhere, and in particular on either side of 2, where the formula changes.
RNG = np.random.default_rng(0)
X = np.concatenate([10 ** RNG.uniform(-300, -8, 100), 10 ** RNG.uniform(-8, 0, 300), RNG.uniform(1, 4, 400),
                    2 + np.arange(-20, 21) * 2.0**-51, RNG.uniform(4, 700, 300)])


def far_from(got, nu, x):
    """The largest relative error, against 30 digits."""
    with mpmath.workdps(30):
        return max(abs(float(mpmath.mpf(float(g)) / mpmath.besselk(nu, mpmath.mpf(float(v))) - 1))
                   for g, v in zip(got, x))


@pytest.mark.parametrize("nu", [0, 1])
@pytest.mark.parametrize("language", ["numpy", "c", "fortran", "glsl"])
def test_bessel_functions_are_accurate_everywhere(language, nu, tmp_path):
    x, limit = X, 3e-15
    if language == "numpy":
        def f(x):
            return besselk(nu, x)
    elif language == "c":
        text = f"#include <math.h>\n{needed('besselK0(', 'c')}double f(double x) {{ return besselK{nu}(x); }}\n"
        f = on_array(compiled(tmp_path, text, ["gcc"], "b.c").f)
    elif language == "fortran":
        if not shutil.which("gfortran"):
            pytest.skip("gfortran not available")
        text = "\n".join(["module b", "implicit none", "integer, parameter :: wp = kind(1.0d0)", "contains",
                          *definitions("fortran").values(), "end module", ""])
        library = compiled(tmp_path, text, ["gfortran", "-std=f2003", "-Wall", "-Werror"], "b.f90")
        f = on_array(getattr(library, f"__b_MOD_besselk{nu}"), by_reference=True)
    else:   # the text of the shader, as C++ in single precision
        text = re.sub(r"(\d\.\d+(?:e[+-]?\d+)?)", r"\1f", "\n".join(definitions("glsl").values()))
        text = ("#include <cmath>\nusing std::log; using std::exp; using std::sqrt;\n" + text +
                f'extern "C" float f(float x) {{ return besselK{nu}(x); }}\n')
        f = on_array(compiled(tmp_path, text, [CXX], "b.cpp").f, ctypes.c_float)
        x, limit = X[(X > 1e-37) & (X < 80)].astype(np.float32), 2e-6
    assert far_from(f(x), nu, x) < limit
    ends = f(np.array([0.0, np.inf, np.nan, 1e30]))
    assert ends[0] == np.inf and ends[1] == ends[3] == 0 and np.isnan(ends[2])


def test_bessel_functions_agree_with_eigen(tmp_path):
    if not (EIGEN / "unsupported").exists():
        pytest.skip("Eigen's submodule is not checked out")
    text = """#include <unsupported/Eigen/SpecialFunctions>
extern "C" double f(int nu, double x) { return nu ? Eigen::numext::bessel_k1(x) : Eigen::numext::bessel_k0(x); }"""
    f = compiled(tmp_path, text, [CXX, "-std=c++17", f"-isystem{EIGEN}"], "e.cpp").f
    f.restype, f.argtypes = ctypes.c_double, [ctypes.c_int, ctypes.c_double]
    for nu in (0, 1):
        np.testing.assert_allclose(besselk(nu, X), [f(nu, v) for v in X], rtol=5e-15)


@pytest.mark.parametrize("k", [1e-6, 1.0, 40.0])
def test_high_derivatives_do_not_cancel(k):
    """Those with respect to r^2, up to the 24th, are (-k/2)^m K_m(k r) / r^m."""
    R = sp.Symbol("R", positive=True)
    derivatives = yukawa_2d(k).radial_derivs(24)
    r = np.random.default_rng(1).uniform(0.5, 4, 20)
    for m in (1, 2, 5, 12, 24):
        symbol = next(iter(derivatives[m].free_symbols), R)
        got = sp.lambdify(symbol, derivatives[m], [{"besselK0": lambda x: besselk(0, x),
                                                    "besselK1": lambda x: besselk(1, x)}, "numpy"])(r)
        exact = [float((-mpmath.mpf(k) / 2)**m * mpmath.besselk(m, mpmath.mpf(k) * v) / mpmath.mpf(v)**m) for v in r]
        np.testing.assert_allclose(got, exact, rtol=1e-13)


def test_sympy_besselk_is_understood():
    x, y = sp.symbols("x y")
    r = sp.sqrt(x**2 + y**2)
    k = Kernel(sp.besselk(2, 3 * r), (x, y))
    value, gradient = k.lambdify()
    assert float(value(0.3, 0.4)) == pytest.approx(float(mpmath.besselk(2, 1.5)), rel=1e-14)
    slope = 3 * float(mpmath.diff(lambda z: mpmath.besselk(2, z), 1.5))
    assert float(gradient[0](0.3, 0.4)) == pytest.approx(0.6 * slope, rel=1e-13)


def by_hand(x, s, k):
    """Potential and field of charges (n, 1) or dipoles (n, 2), for -log(r) if k is None, or K0(k r)."""
    d = x[:, None] - x
    r = np.linalg.norm(d, axis=2)
    np.fill_diagonal(r, 1.0)
    if k is None:
        g, slope, bend = -np.log(r), -1 / r, 1 / r**2
    else:
        g, slope = besselk(0, k * r), -k * besselk(1, k * r)
        bend = k * k * g - slope / r   # as its Laplacian is k^2 g
    for v in (g, slope, bend):
        np.fill_diagonal(v, 0.0)
    u = d / r[..., None]
    if s.shape[1] == 1:
        return g @ s[:, 0], -np.einsum("ij,j,ijk->ik", slope, s[:, 0], u)
    along = np.einsum("jk,ijk->ij", s, u)
    field = -np.einsum("ij,ij,ijk->ik", bend - slope / r, along, u) - np.einsum("ij,jk->ik", slope / r, s)
    return (slope * along).sum(1), field


@ON
@pytest.mark.parametrize("order", [0, 1], ids=["charges", "dipoles"])
@pytest.mark.parametrize("k", [None, 3.0], ids=["log", "K0"])
def test_against_numpy(k, order, target):
    rng = np.random.default_rng(2)
    x, s = rng.uniform(-1, 1, (1500, 2)), rng.normal(size=(1500, order + 1))
    kernel = laplace_2d() if k is None else yukawa_2d(k)
    fmm = fmmgen.FMM(8, kernel, source_order=order, target=target)
    assert fmm.domain == fmmgen.Plane() and fmm.source_size == order + 1
    tree = fmm.build(x, ncrit=16)
    exact = by_hand(x, s, k)
    assert tree(s)[1].shape == (1500, 2)
    # The GPU's single precision allows no better than about 2e-5.
    for method, limit in (("direct", 1e-13), ("fmm", 4e-5 if target == "vulkan" else 2e-5), ("barnes-hut", 1e-3)):
        for got, e in zip(tree(s, method=method), exact):
            assert error(got, e) < limit, method


@ON
def test_quadrupoles_one_output_and_other_points(target):
    rng = np.random.default_rng(3)
    x, y, s = rng.uniform(-1, 1, (900, 2)), rng.uniform(-1, 1, (300, 2)), rng.normal(size=(900, 3))
    options = dict(source_order=2, target=target)
    phi, field = fmmgen.FMM(8, yukawa_2d(2.0), **options).build(x, targets=y, ncrit=16)(s)
    for name, both in (("potential", phi), ("field", field)):
        fmm = fmmgen.FMM(8, yukawa_2d(2.0), **options, **{"potential": False, "field": False, name: True})
        tree = fmm.build(x, targets=y, ncrit=16)
        got = tree(s)
        assert got.shape == both.shape and error(got, both) < 2e-5
        assert error(got, tree(s, method="direct")) < 1e-3


@ON
@pytest.mark.parametrize("k", [1e-6, 200.0])
@pytest.mark.parametrize("size", [1e-6, 1e6])
def test_any_unit_of_length_and_screening(k, size, target):
    rng = np.random.default_rng(4)
    x, q = size * rng.uniform(-1, 1, (1000, 2)), rng.normal(size=1000)
    tree = fmmgen.FMM(8, yukawa_2d(k / size), target=target).build(x, ncrit=16)
    for got, exact in zip(tree(q), tree(q, method="direct")):
        assert error(got, exact) < 2e-5


def strip(x, q):
    """Charges with -log(r), repeated infinitely often along x at a distance 1, whose sum is known."""
    d = x[:, None] - x
    a, b = 2 * np.pi * d[..., 0], 2 * np.pi * d[..., 1]
    c = 2 * np.cosh(b) - 2 * np.cos(a)
    np.fill_diagonal(c, 1.0)
    g = -0.5 * np.log(c)
    np.fill_diagonal(g, -np.log(2 * np.pi))   # copies of the source itself
    fx, fy = 2 * np.pi * np.sin(a) / c, 2 * np.pi * np.sinh(b) / c
    return g @ q, np.stack([fx @ q, fy @ q], 1)


@ON
@pytest.mark.parametrize("axis", [0, 1])
def test_strip_of_logarithms_against_its_exact_sum(axis, target):
    rng = np.random.default_rng(5)
    x, q = rng.uniform(0, [1, 0.7], (600, 2)), rng.normal(size=600)
    q -= q.mean()
    phi, field = strip(x, q)
    turn = [0, 1] if axis == 0 else [1, 0]
    period = (1.0, None) if axis == 0 else (None, 1.0)
    got = fmmgen.FMM(10, laplace_2d(), domain=fmmgen.Plane(period=period), target=target)(x[:, turn], q, ncrit=16)
    assert error(got[0] - got[0].mean(), phi - phi.mean()) < 1e-5 and error(got[1][:, turn], field) < 1e-5


@pytest.mark.parametrize("order, wanted", [(0, {}), (1, dict(potential=False)), (1, dict(field=False))])
def test_lattice_of_vortices_against_its_copies(order, wanted):
    rng = np.random.default_rng(6)
    x, s = rng.uniform(0, 1, (200, 2)), rng.normal(size=(200, order + 1))
    shifts = np.array([(i, 1.2 * j) for i, j in itertools.product(range(-14, 15), repeat=2)])
    options = dict(source_order=order, **wanted)
    copies = (x + shifts[:, None]).reshape(-1, 2)
    exact = fmmgen.FMM(10, yukawa_2d(3.0), **options).build(copies, targets=x)(
        np.tile(s, (len(shifts), 1)), method="direct")
    got = fmmgen.FMM(10, yukawa_2d(3.0), domain=fmmgen.Plane(period=(1.0, 1.2)), **options)(x, s, ncrit=16)
    for g, e in zip(*(v if isinstance(v, tuple) else (v,) for v in (got, exact))):
        assert error(g, e) < 1e-5


@pytest.mark.parametrize("options, error_type, message", [
    (dict(domain=fmmgen.Space()), ValueError, "for points in a Plane"),
    (dict(backend="spherical"), ValueError, "three-dimensional"),
    (dict(backend="kernel-independent"), ValueError, "three-dimensional"),
    (dict(backend="interpolation"), ValueError, "three-dimensional"),
    (dict(far_kernel=yukawa(1.0)), ValueError, "same dimension")])
def test_what_does_not_go_together(options, error_type, message):
    with pytest.raises(error_type, match=message):
        fmmgen.FMM(4, laplace_2d(), **options)


def test_doubly_periodic_logarithms_have_no_definite_sum():
    with pytest.raises(ValueError, match="no definite sum"):
        fmmgen.FMM(4, laplace_2d(), domain=fmmgen.Plane(period=(1, 1)))(np.eye(2), np.ones(2))


@pytest.mark.parametrize("split", [False, True])
@pytest.mark.parametrize("language", ["c", "c++", "fortran"])
def test_exported_code_in_every_language(language, split, tmp_path):
    """The code of the export, compiled without warnings, takes one source through every stage."""
    if language == "fortran" and (split or not shutil.which("gfortran")):
        pytest.skip("no split Fortran, or no gfortran")
    p, k = 12, 2.0
    generate_kernel_code(yukawa_2d(k), p, "ops", orders=[p], language=language, src_dir=str(tmp_path),
                         include_dir=str(tmp_path), CSE=True, split=split)
    quiet = "-Wno-unknown-pragmas"   # those of OpenMP
    compiler, extension = {"c": (["gcc", "-std=c99", quiet], "c"), "c++": ([CXX, quiet], "cpp"),
                           "fortran": (["gfortran", "-std=f2003"], "f90")}[language]
    files = sorted(tmp_path.glob(f"*.{extension}"))
    subprocess.run([*compiler, "-O1", "-Wall", "-Werror", "-Wno-unused", "-shared", "-fPIC", *files, "-o", "ops.so",
                    "-lm"], cwd=tmp_path, check=True)
    library = ctypes.CDLL(str(tmp_path / "ops.so"))

    def call(name, x, *arrays):
        double, pointer = ctypes.c_double, ctypes.POINTER(ctypes.c_double)
        coordinates, last = [double(v) for v in x], []
        if language == "fortran":
            stem, _, order = name.partition("_")   # those of one order are private
            f, coordinates = getattr(library, f"__ops_MOD_{stem.lower()}"), [ctypes.byref(c) for c in coordinates]
            last = [ctypes.byref(ctypes.c_int(int(order)))] if order else []
        elif language == "c++":
            symbol = next(line.split()[-1] for line in subprocess.run(
                ["nm", tmp_path / "ops.so"], capture_output=True, text=True).stdout.splitlines()
                if re.search(rf"_Z{len(name)}{name}dd", line))
            f = getattr(library, symbol[symbol.index("_Z"):])
        else:
            f = getattr(library, name)
        f.restype = None
        f(*coordinates, *(a.ctypes.data_as(pointer) for a in arrays), *last)

    source, target = np.array([0.1, -0.05]), np.array([2.9, 1.1])
    centres = [np.zeros(2), np.array([0.1, 0.1]), np.array([3.1, 1.0]), np.array([3.0, 1.05])]
    n = (p + 1) * (p + 2) // 2
    M, M2, L, L2, out, near = (np.zeros(m) for m in (n, n, n, n, 3, 3))
    q = np.array([1.5])
    call(f"S2M_{p}", centres[0] - source, q, M)
    call(f"M2M_{p}", centres[1] - centres[0], M, M2)
    call(f"M2L_{p}", centres[2] - centres[1], M2, L)
    call(f"L2L_{p}", centres[3] - centres[2], L, L2)
    call(f"L2P_{p}", target - centres[3], L2, out)
    call("P2P", target - source, q, near)
    d = target - source
    r = np.linalg.norm(d)
    exact = [1.5 * float(mpmath.besselk(0, k * r)), *(1.5 * k * float(mpmath.besselk(1, k * r)) * d / r)]
    np.testing.assert_allclose(near, exact, rtol=1e-13)
    np.testing.assert_allclose(out, exact, rtol=1e-7)
