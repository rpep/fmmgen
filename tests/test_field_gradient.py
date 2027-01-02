"""The gradient of the field from every backend, against sums of SymPy's derivatives in NumPy."""
import ctypes
import itertools
import re
import shutil
import subprocess

import numpy as np
import pytest
import sympy as sp

import fmmgen
from fmmgen import FMM, Plane, Space
from fmmgen.kernel import Kernel, helmholtz, laplace_2d, power_law, shell_indices, softened_power, yukawa

pytestmark = pytest.mark.skipif(not fmmgen.available_targets()["cpu"], reason="no C++ compiler")
X = sp.symbols("x y z")
R = sp.sqrt(sum(v**2 for v in X))
R2 = sp.sqrt(X[0]**2 + X[1]**2)
KERNELS = {"laplace": (None, 1 / R), "yukawa": (yukawa(1.0), sp.exp(-R) / R),
           "helmholtz": (helmholtz(2.0), sp.exp(2 * sp.I * R) / R),
           "power": (Kernel(R**sp.Rational(-5, 2), X), R**sp.Rational(-5, 2)),
           "soft": (softened_power(1e-3), 1 / sp.sqrt(R**2 + sp.Float(1e-6))),
           "laplace_2d": (laplace_2d(), -sp.log(R2))}


def exact(expr, order, x, y, s):
    """[potential, field, field gradient] at y of sources s at x."""
    shell = shell_indices(3, order)
    d = y[:, None] - x[None]
    same = (d == 0).all(axis=2)
    d[same] = 1.0

    def total(axes):
        out = 0
        for m, i in shell.items():
            e = sp.diff(expr, *[X[a] for a in (*itertools.chain(*([k] * n for k, n in enumerate(m))), *axes)]) \
                if sum(m) + len(axes) else expr
            g = sp.lambdify(X, e, "numpy", cse=True)(*np.moveaxis(d, 2, 0))
            out = out + np.where(same, 0, g) @ s[:, i]
        return out
    gradient = [[-total(sorted((i, j))) for j in range(3)] for i in range(3)]
    return total(()), -np.stack([total((i,)) for i in range(3)], 1), np.moveaxis(np.array(gradient), 2, 0)


def flat(x):
    return np.pad(x, ((0, 0), (0, 3 - x.shape[1])))


def error(got, expected):
    return np.linalg.norm(got - expected) / np.linalg.norm(expected)


def skip_without(target):
    status = fmmgen.available_targets()[target]
    if not status:
        pytest.skip(status.detail)


CARTESIAN = dict(order=5)
SPHERICAL = dict(order=10, backend="spherical")
CASES = [   # kernel, source order, whether the sources lie in the plane, tolerance, options
    *(("laplace", s, False, 1e-4, CARTESIAN) for s in (0, 1, 2)), ("power", 1, False, 1e-4, CARTESIAN),
    ("laplace", 1, False, 1e-4, dict(CARTESIAN, domain=Plane())), ("yukawa", 1, False, 1e-4,
                                                                 dict(CARTESIAN, domain=Plane())),
    ("laplace", 1, True, 1e-4, dict(CARTESIAN, domain=Plane())), ("yukawa", 2, True, 1e-4,
                                                                dict(CARTESIAN, domain=Plane())),
    ("soft", 0, False, 1e-4, dict(CARTESIAN, far_kernel=power_law(1))),
    ("laplace_2d", 0, False, 1e-4, dict(order=6)), ("laplace_2d", 1, False, 1e-4, dict(order=6)),
    ("laplace", 0, False, 1e-4, dict(CARTESIAN, target="vulkan")),
    ("power", 1, False, 1e-4, dict(CARTESIAN, target="vulkan", accurate=True)),
    ("laplace", 1, True, 1e-4, dict(CARTESIAN, target="vulkan", domain=Plane())),
    ("laplace_2d", 0, False, 1e-4, dict(order=6, target="vulkan")),
    ("laplace", 0, False, 1e-7, SPHERICAL), ("laplace", 1, False, 1e-7, SPHERICAL),
    ("soft", 1, False, 1e-5, dict(SPHERICAL, far_kernel=power_law(1))),
    ("laplace", 0, False, 1e-7, dict(SPHERICAL, domain=Plane())),
    ("laplace", 1, True, 1e-7, dict(SPHERICAL, domain=Plane())),
    ("laplace", 0, False, 2e-5, dict(order=8, backend="spherical", target="vulkan")),
    ("laplace", 1, True, 2e-5, dict(order=8, backend="spherical", target="vulkan", domain=Plane())),
    *((k, s, False, 2e-5, dict(order=8, backend="kernel-independent", target=t))
      for k, s in (("laplace", 1), ("yukawa", 0), ("helmholtz", 0), ("helmholtz", 1)) for t in ("cpu", "vulkan")),
    *((k, s, False, 2e-5, dict(order=8, backend="interpolation", target=t))
      for k, s in (("power", 0), ("yukawa", 2)) for t in ("cpu", "vulkan")),
    *(("soft", 0, False, 2e-5, dict(order=8, backend=b, target=t, far_kernel=power_law(1)))
      for b in ("kernel-independent", "interpolation") for t in ("cpu", "vulkan")),
]


@pytest.mark.parametrize("name, source_order, flat_sources, tolerance, options", CASES, ids=[
    "-".join(map(str, (k, s, o.get("backend", "cartesian"), o.get("target", "cpu"),
                       "in-plane" if f else "plane" if "domain" in o else "space")))
    for k, s, f, _, o in CASES])
def test_every_backend(name, source_order, flat_sources, tolerance, options):
    skip_without(options.get("target", "cpu"))
    kernel, expr = KERNELS[name]
    rng = np.random.default_rng(0)
    fmm = FMM(kernel=kernel, source_order=source_order, gradient=True, **options)
    dim, d = fmm.domain.dim, 2 if name == "laplace_2d" else 3
    x, y = rng.uniform(-1, 1, (1200, dim)), rng.uniform(-1, 1, (150, dim))
    y[:10] = x[:10]
    s = rng.uniform(-1, 1, (len(x), source_order + 1 if flat_sources else fmm.source_size)) + 0j
    if name == "helmholtz":
        s += 1j * rng.uniform(-1, 1, s.shape)
    else:
        s = s.real
    full = s
    if flat_sources or d == 2:
        full = np.zeros((len(s), (source_order + 1) * (source_order + 2) // 2))
        full[:, [i for n, i in shell_indices(3, source_order).items() if n[2] == 0]] = s
    potential, field, gradient = exact(expr, source_order, flat(x), flat(y), full)
    expected = potential, field[:, :d], gradient[:, :d, :d]
    tree = fmm.build(x, targets=y, ncrit=40)
    for method, most in (("direct", 1e-12), ("fmm", tolerance)):
        got = tree(s, method=method)
        assert [g.shape for g in got] == [(150,), (150, d), (150, d, d)]
        for g, e in zip(got, expected):
            assert error(g, e) < most, method


@pytest.mark.parametrize("backend, order", [("cartesian", 6), ("kernel-independent", 8)])
def test_copies(backend, order):
    """The distant ones, on a grid of their own, too."""
    rng = np.random.default_rng(1)
    x, s = rng.uniform(-0.5, 0.5, (300, 3)), rng.uniform(-1, 1, (300, 3))
    y = rng.uniform(-0.5, 0.5, (50, 3))
    shifts = np.array([(1.1 * i, 1.3 * j, 0.0) for i in range(-7, 8) for j in range(-3, 4)])
    expected = exact(1 / R, 1, (x + shifts[:, None]).reshape(-1, 3), y, np.tile(s, (len(shifts), 1)))
    options = dict(order=order, source_order=1, backend=backend, gradient=True,
                   domain=Space(period=(1.1, 1.3), copies=(15, 7)))
    got = FMM(**options).build(x, targets=y)(s)
    assert max(map(error, got, expected)) < 2e-5
    only = FMM(potential=False, field=False, **options).build(x, targets=y)(s)
    assert error(only, got[2]) < 1e-9


@pytest.mark.parametrize("wanted", [dict(), dict(potential=False), dict(potential=False, field=False)], ids=str)
def test_copies_of_a_two_dimensional_kernel(wanted):
    """Its three numbers are picked from the six of a grid in space."""
    rng = np.random.default_rng(4)
    x, q = rng.uniform(-0.5, 0.5, (300, 2)), rng.uniform(-1, 1, 300)
    q -= q.mean()
    shifts = np.array([(1.1 * i, 1.3 * j, 0.0) for i in range(-7, 8) for j in range(-7, 8)])
    expected = exact(-sp.log(R2), 0, (flat(x) + shifts[:, None]).reshape(-1, 3), flat(x[:50]) + 0.01 * np.eye(3)[0],
                     np.tile(q, len(shifts))[:, None])
    expected = expected[0], expected[1][:, :2], expected[2][:, :2, :2]
    fmm = FMM(8, laplace_2d(), gradient=True, domain=Plane(period=(1.1, 1.3), copies=(15, 15)), **wanted)
    got = fmm.build(x, targets=x[:50] + [0.01, 0.0])(q)
    got = got if isinstance(got, tuple) else (got,)
    for g, e in zip(got, expected[-len(got):]):
        assert error(g, e) < 1e-5


@pytest.mark.parametrize("target", ["cpu", "vulkan"])
@pytest.mark.parametrize("backend", ["cartesian", "spherical", "kernel-independent", "interpolation"])
def test_any_of_the_three(backend, target):
    skip_without(target)
    rng = np.random.default_rng(2)
    x, q = rng.uniform(-1, 1, (300, 3)), rng.uniform(-1, 1, 300)
    options = dict(order=4, backend=backend, target=target, gradient=True)
    every = FMM(**options)(x, q)
    for potential, field in ((True, False), (False, True), (False, False)):
        got = FMM(potential=potential, field=field, **options)(x, q)
        got = got if isinstance(got, tuple) else (got,)
        expected = [r for r, wanted in zip(every, (potential, field, True)) if wanted]
        assert len(got) == len(expected)
        for g, e in zip(got, expected):
            assert error(g, e) < (1e-9 if target == "cpu" else 1e-5)


@pytest.mark.parametrize("backend, source_order, least", [
    ("cartesian", 0, 2), ("cartesian", 1, 3), ("spherical", 1, 3), ("interpolation", 0, 3), ("interpolation", 1, 3)])
def test_least_order(backend, source_order, least):
    """The order that second derivatives need, and that it does work."""
    options = dict(source_order=source_order, backend=backend, gradient=True)
    with pytest.raises(ValueError, match="gradient of the field needs an order of at least"):
        FMM(least - 1, **options)
    fmm = FMM(least, **options)
    rng = np.random.default_rng(3)
    x, s = rng.uniform(-1, 1, (400, 3)), rng.uniform(-1, 1, (400, fmm.source_size))
    tree = fmm.build(x, ncrit=10)
    assert error(tree(s)[2], tree(s, method="direct")[2]) < 0.3


def test_errors():
    rng = np.random.default_rng(5)
    x, q = rng.uniform(-1, 1, (500, 3)), rng.uniform(-1, 1, 500)
    errors = FMM(5, gradient=True).build(x).errors(q)
    assert list(errors) == ["potential", "field", "gradient"] and 0 < errors["gradient"].whole < 1e-3
    table = str(fmmgen.compare(x, q, order=[4, 5], gradient=True, repeats=1))
    assert "gradient whole" in table


def compile_code(folder, language):
    compiler, extension = {"c": (["gcc", "-std=c99"], "c"), "c++": (["g++", "-std=c++17"], "cpp"),
                           "fortran": (["gfortran", "-std=f2003"], "f90")}[language]
    if not shutil.which(compiler[0]):
        pytest.skip(f"{compiler[0]} not available")
    # Operators for the plane ignore z.
    quiet = ["-Wno-unused-dummy-argument"] if language == "fortran" else ["-Wno-unused", "-Wno-unknown-pragmas"]
    subprocess.run([*compiler, "-O1", "-Wall", "-Werror", *quiet, "-shared", "-fPIC", f"ops.{extension}",
                    "-o", "ops.so", "-lm"], cwd=folder, check=True)
    library = ctypes.CDLL(str(folder / "ops.so"))
    source = (folder / f"ops.{extension}").read_text()
    symbols = subprocess.run(["nm", folder / "ops.so"], capture_output=True, text=True).stdout

    def call(name, x, *arrays, order=3):
        coordinates, n = [ctypes.c_double(v) for v in x], ctypes.c_int(order)
        if not re.search(rf"{name}\((double )?x, (double )?y, (double )?z,", source):   # some for the plane
            coordinates.pop()
        if language == "fortran":
            f, coordinates = getattr(library, f"__ops_MOD_{name.lower()}"), [ctypes.byref(c) for c in coordinates]
            n = ctypes.byref(n)
        elif language == "c++":
            f = getattr(library, re.search(rf"\b_?(_Z{len(name)}{name}ddd?P\w+)", symbols)[1])
        else:
            f = getattr(library, name)
        f.restype = None
        pointers = [a.ctypes.data_as(ctypes.POINTER(ctypes.c_double)) for a in arrays]
        f(*coordinates, *pointers, *([] if name.startswith("P2P") else [n]))
    return call


@pytest.mark.parametrize("language", ["c", "c++", "fortran"])
@pytest.mark.parametrize("backend, kernel, options", [
    ("cartesian", "laplace", dict(planar=True, compress=True)), ("cartesian", "yukawa", dict(planar=True)),
    ("spherical", "laplace", dict(planar="in-plane")), ("spherical", "laplace", dict(unroll=True))],
    ids=["laplace", "any kernel", "spherical", "unrolled"])
def test_exported_code(tmp_path, backend, kernel, options, language):
    """Dipoles through the operators as they are written, for the plane and compressed too."""
    if backend == "spherical" and language == "fortran":
        pytest.skip("C and C++ only")
    expr = KERNELS[kernel][1]
    p = 6
    man = fmmgen.generate(Kernel(expr, X), p, "ops", orders=[p], backend=backend, source_order=1, gradient=True,
                          language=language, src_dir=str(tmp_path), include_dir=str(tmp_path), **options)
    text = (tmp_path / man.files[0]).read_text()
    assert "FMMGEN_OUTPUTSIZE 10" in text or "FMMGEN_OUTPUTSIZE = 10" in text
    call = compile_code(tmp_path, language)
    in_plane = options.get("planar") == "in-plane"
    suffixes = {"": "full", **({"xy": "in-plane" if in_plane else "planar"} if "planar" in options else {}),
                **({"c": "compressed"} if "compress" in options else {})}
    upper = np.triu_indices(3)
    for suffix, variant in suffixes.items():
        flat_points = suffix == "xy"
        height = 0.0 if flat_points else 1.0
        source, target = np.array([[0.1, -0.05, 0.08 * height]]), np.array([[2.96, 1.04, -0.77 * height]])
        centres = np.zeros(3), np.array([3.0, 1.0, -0.8 * height])
        s = np.array([[0.7, -0.4, 0.0 if in_plane else 0.5]])
        given = s[0, :2].copy() if in_plane else s[0].copy()
        potential, field, gradient = exact(expr, 1, source, target, s)
        expected = np.concatenate([potential, field[0], gradient[0][upper]])
        size = man.layouts[p] if variant == "full" else man.variants["planar" if flat_points else variant][p]
        assert size["output"] == 10
        M, L = np.zeros(size["multipole"]), np.zeros(size["local"])
        direct, far, treecode = np.zeros(10), np.zeros(10), np.zeros(10)
        if suffix != "c":
            call(f"P2P{suffix}", target[0] - source[0], given, direct)
            np.testing.assert_allclose(direct, expected, rtol=1e-12, atol=1e-13)
        call(f"S2M{suffix}", centres[0] - source[0], given, M, order=p)
        call(f"M2L{suffix}", centres[1] - centres[0], M, L, order=p)
        call(f"L2P{suffix}", target[0] - centres[1], L, far, order=p)
        call(f"M2P{suffix}", target[0] - centres[0], M, treecode, order=p)
        for got in (far, treecode):
            np.testing.assert_allclose(got, expected, atol=5e-4 * np.abs(expected).max(), rtol=0)


def test_two_dimensional_layout():
    problem = fmmgen.Problem(laplace_2d(), gradient=True)
    assert fmmgen.backends()["cartesian"].layout(problem, 4).output == 6
