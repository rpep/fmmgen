"""Several sets of sources at once give what each gives on its own."""
import ctypes
import re
import shutil
import subprocess

import numpy as np
import pytest

import fmmgen
from fmmgen.backend import generate
from fmmgen.kernel import (buckingham, ewald_real, gaussian_screened_coulomb, helmholtz, helmholtz_cos, laplace_2d,
                           lennard_jones, morse, power_law, softened_power, yukawa, yukawa_2d)

N = 400


def solve_apart(tree, s, method):
    results = [tree(s[:, v], method) for v in range(s.shape[1])]
    if isinstance(results[0], tuple):
        return tuple(np.stack(r, axis=1) for r in zip(*results))
    return np.stack(results, axis=1)


def check(fmm, sets=3, methods=("fmm", "barnes-hut", "direct"), tolerance=1e-13, size=None, **build):
    rng = np.random.default_rng(0)
    x = rng.uniform(-1, 1, (N, fmm.domain.dim))
    size = size or fmm.source_size
    s = rng.uniform(-1, 1, (N, sets, size))
    if fmm._complex:
        s = s + 1j * rng.uniform(-1, 1, s.shape)
    tree = fmm.build(x, ncrit=20, **build)
    for method in methods:
        got, apart = tree(s, method), solve_apart(tree, s, method)
        if not isinstance(got, tuple):
            got, apart = (got,), (apart,)
        points = N if build.get("targets") is None else len(build["targets"])
        assert [g.shape for g in got] == ([(points, sets)] * fmm.potential
                                          + [(points, sets, fmm._dim)] * fmm.field
                                          + [(points, sets, fmm._dim, fmm._dim)] * fmm.gradient)
        for g, a in zip(got, apart):
            assert np.abs(a).max() > 0 and np.abs(g - a).max() < tolerance * np.abs(a).max()
        if size == 1 and sets > 1:   # charges without an axis for their components
            flat = tree(s[:, :, 0], method)
            for f, g in zip(flat if isinstance(flat, tuple) else (flat,), got):
                assert np.abs(f - g).max() < tolerance * np.abs(g).max()


@pytest.mark.parametrize("sets", [1, 2, 3, 5, 8, 11])
def test_any_number(sets):
    check(fmmgen.FMM(order=4), sets)


CASES = {
    "dipoles": dict(source_order=1), "quadrupoles": dict(source_order=2),
    "potential": dict(field=False), "field": dict(source_order=1, potential=False),
    "plane": dict(domain=fmmgen.Plane()), "plane-dipoles": dict(source_order=1, domain=fmmgen.Plane()),
    "2d": dict(kernel=laplace_2d()), "2d-dipoles": dict(kernel=yukawa_2d(1.0), source_order=1),
    "periodic": dict(kernel=yukawa(2.0), domain=fmmgen.Space(period=2.0)),
    "periodic-dipoles": dict(source_order=1, domain=fmmgen.Plane(period=(2.0, 2.0))),
    "gradient": dict(gradient=True), "gradient-alone": dict(gradient=True, potential=False, field=False),
    "gradient-plane-dipoles": dict(gradient=True, source_order=1, domain=fmmgen.Plane()),
    "gradient-2d": dict(gradient=True, kernel=laplace_2d()),
    "far-kernel": dict(kernel=softened_power(0.01), far_kernel=power_law(1)),
    "far-kernel-in-general": dict(kernel=lennard_jones(sigma=0.05), far_kernel=power_law(6)),
}


@pytest.mark.filterwarnings("ignore:kernel and far_kernel")
@pytest.mark.parametrize("options", CASES.values(), ids=CASES.keys())
def test_problems(options):
    check(fmmgen.FMM(order=4, **options))


@pytest.mark.parametrize("kernel", [
    yukawa(1.0), power_law(3), lennard_jones(sigma=0.05), morse(), buckingham(rho=0.3), ewald_real(0.5),
    gaussian_screened_coulomb(3.0), softened_power(0.1), helmholtz_cos(1.0)], ids=lambda k: k.name)
def test_kernels(kernel):
    # The terms of some nearly cancel, in an order that depends on how the sum is written.
    check(fmmgen.FMM(order=3, kernel=kernel), methods=("fmm", "direct"), tolerance=1e-11)


def test_in_plane_sources():
    fmm = fmmgen.FMM(order=4, source_order=1, domain=fmmgen.Plane())
    check(fmm, size=2)
    check(fmmgen.FMM(order=4, source_order=2, domain=fmmgen.Plane()), size=3)


def test_other_targets():
    check(fmmgen.FMM(order=4), targets=np.random.default_rng(3).uniform(-1, 1, (57, 3)))


@pytest.mark.filterwarnings("ignore:kernel and far_kernel")
@pytest.mark.parametrize("options", [
    dict(), dict(kernel=yukawa(1.0), source_order=1), dict(kernel=helmholtz(1.0)),
    dict(kernel=helmholtz(1.0), source_order=1), dict(source_order=2, potential=False), dict(field=False),
    dict(kernel=softened_power(0.01), far_kernel=power_law(1), source_order=1),
], ids=["charges", "dipoles", "complex", "complex-dipoles", "quadrupoles", "potential", "far-kernel"])
def test_kernel_independent(options):
    fmm = fmmgen.FMM(order=3, backend="kernel-independent", **options)
    check(fmm, methods=("fmm", "direct"), tolerance=1e-12)
    assert len(fmm._compiled) == 2


@pytest.mark.parametrize("sets", [2, 9])
def test_kernel_independent_with_uneven_points(sets):
    # Leaves of different sizes, so that points and expansions act on each other directly
    fmm = fmmgen.FMM(order=3, backend="kernel-independent", kernel=helmholtz(1.0))
    rng = np.random.default_rng(1)
    x = np.concatenate([rng.uniform(-1, 1, (1500, 3)), rng.normal(0.4, 0.01, (1500, 3))])
    y = np.concatenate([rng.uniform(-1, 1, (300, 3)), rng.normal(0.4, 0.02, (300, 3))])
    q = rng.normal(size=(3000, sets)) + 1j * rng.normal(size=(3000, sets))
    for targets in (None, y):
        tree = fmm.build(x, ncrit=40, targets=targets)
        for g, a in zip(tree(q), solve_apart(tree, q, "fmm")):
            assert np.abs(g - a).max() < 1e-12 * np.abs(a).max()


@pytest.mark.parametrize("options", [
    dict(backend="spherical", order=6), dict(backend="spherical", order=6, source_order=1),
    dict(backend="interpolation", order=4), dict(backend="interpolation", order=4, source_order=1),
    dict(backend="kernel-independent", order=4, gradient=True),
], ids=["spherical", "spherical-dipoles", "interpolation", "interpolation-dipoles", "kernel-independent-gradient"])
def test_backends_that_do_one_after_the_other(options):
    fmm = fmmgen.FMM(**options)
    check(fmm, methods=("fmm", "direct"), tolerance=1e-12)
    assert len(fmm._compiled) == 1


GPU = {
    "charges": dict(), "dipoles": dict(source_order=1), "quadrupoles": dict(source_order=2),
    "yukawa": dict(kernel=yukawa(1.0), potential=False),
    "far-kernel": dict(kernel=softened_power(0.01), far_kernel=power_law(1)), "accurate": dict(accurate=True),
    "2d": dict(kernel=laplace_2d()), "kernel-independent": dict(backend="kernel-independent"),
    "complex": dict(backend="kernel-independent", kernel=helmholtz(1.0)),
    "complex-dipoles": dict(backend="kernel-independent", kernel=helmholtz(1.0), source_order=1, accurate=True),
    "kernel-independent-far-kernel": dict(backend="kernel-independent", kernel=softened_power(0.01),
                                          far_kernel=power_law(1), source_order=1),
    "interpolation": dict(backend="interpolation"),
    "gradient": dict(source_order=1, gradient=True),
}


@pytest.mark.filterwarnings("ignore:kernel and far_kernel")
@pytest.mark.parametrize("options", GPU.values(), ids=GPU.keys())
def test_on_a_gpu(options):
    if not fmmgen.available_targets()["vulkan"]:
        pytest.skip("no Vulkan")
    fmm = fmmgen.FMM(order=4, target="vulkan", **options)
    check(fmm, methods=("fmm",), tolerance=3e-6)
    assert len(fmm._compiled) == 1 + (options.get("backend") != "interpolation")


@pytest.mark.parametrize("backend", ["cartesian", "kernel-independent"])
@pytest.mark.parametrize("sets", [2, 8])
def test_on_a_gpu_with_uneven_points_and_sizes(backend, sets):
    if not fmmgen.available_targets()["vulkan"]:
        pytest.skip("no Vulkan")
    rng = np.random.default_rng(1)
    x = np.concatenate([rng.uniform(-1, 1, (1500, 3)), rng.normal(0.4, 0.01, (1500, 3))])
    y = np.concatenate([rng.uniform(-1, 1, (300, 3)), rng.normal(0.4, 0.02, (300, 3))])
    q = rng.normal(size=(3000, sets)) * 10.0 ** np.linspace(-30, 30, sets)   # too far apart for one scale
    fmm = fmmgen.FMM(order=4, backend=backend, target="vulkan")
    for targets in (None, y):
        tree = fmm.build(x, ncrit=40, targets=targets)
        for g, a in zip(tree(q), solve_apart(tree, q, "fmm")):
            for v in range(sets):
                assert np.abs(g[:, v] - a[:, v]).max() < 3e-6 * np.abs(a[:, v]).max()


@pytest.mark.parametrize("backend", ["cartesian", "kernel-independent"])
def test_compiler_flags_choose_the_simd_width(backend, monkeypatch):
    # Any width, whatever this processor has. More than there are sets means all of them.
    from fmmgen.runtime import _find_compiler

    compiler = _find_compiler().path
    try:
        for lanes in (1, 8):
            monkeypatch.setenv("CXX", f"{compiler} -DFMMGEN_LANES={lanes}")
            _find_compiler.cache_clear()
            assert f"-DFMMGEN_LANES={lanes}" in _find_compiler().flags
            check(fmmgen.FMM(order=3, backend=backend), sets=2, methods=("fmm", "direct"))
    finally:
        monkeypatch.undo()
        _find_compiler.cache_clear()


def test_one_set_compiles_nothing_more(monkeypatch):
    fmm = fmmgen.FMM(order=4, source_order=0)
    monkeypatch.setattr("fmmgen.runtime._library", None)
    x = np.random.default_rng(0).random((N, 3))
    fmm(x, np.ones(N)), fmm(x, np.ones((N, 1)))
    phi, field = fmm(x, np.ones((N, 1, 1)))
    assert phi.shape == (N, 1) and field.shape == (N, 1, 3) and len(fmm._compiled) == 1


def test_errors_and_wrong_shapes():
    fmm = fmmgen.FMM(order=4, source_order=1)
    rng = np.random.default_rng(0)
    tree = fmm.build(rng.random((N, 3)))
    assert tree.errors(rng.random((N, 2, 3)))["field"].whole < 1e-2
    for shape in ((N, 3, 2), (N - 1, 2, 3), (N, 2, 3, 1), (N, 0, 3)):
        with pytest.raises(ValueError, match="sources must have shape|at least one"):
            tree(np.zeros(shape))
    with pytest.raises(ValueError, match="sources must have shape"):
        fmmgen.FMM(order=4).build(rng.random((N, 3)))(np.zeros((N, 0)))


def declared(text, language):
    """{function: arguments} of the operators in a source file, for one order. In Fortran only those that take the order
    are public."""
    if language == "fortran":
        found = re.findall(r"^subroutine (\w+)\((.*)\)", text, re.M)
        return {name: [a.strip() for a in args.split(",")] for name, args in found if not name[-1].isdigit()}
    found = re.findall(r"^void (\w+)\((.*)\) \{", text, re.M)
    return {name: [a.split()[-1] for a in args.split(",")] for name, args in found if "int order" not in args}


@pytest.mark.parametrize("language", ["c", "c++", "fortran"])
@pytest.mark.parametrize("problem", ["laplace", "dipoles", "general"])
def test_every_operator_in_every_language(tmp_path, language, problem):
    compiler = {"c": "gcc", "c++": "g++", "fortran": "gfortran"}[language]
    if shutil.which(compiler) is None:
        pytest.skip(f"no {compiler}")
    kernel, options = {"laplace": (power_law(1), dict(compress=True, planar=True)),
                       "dipoles": (power_law(1), dict(compress=True, planar="in-plane", source_order=1)),
                       "general": (yukawa(1.0), dict(planar=True, source_order=1))}[problem]
    extension = {"c": "c", "c++": "cpp", "fortran": "f90"}[language]
    sets, libraries = 4, []
    for vectors in (1, sets):
        d = tmp_path / str(vectors)
        d.mkdir()
        manifest = generate(kernel, 4, "ops", orders=[4], language=language, src_dir=str(d), include_dir=str(d),
                            **options, **(dict(vectors=vectors) if vectors > 1 else {}))
        strict = ["-std=f2003"] if language == "fortran" else ["-Wall", "-Werror", "-Wno-unknown-pragmas",
                                                                "-Wno-unused-variable", "-Wno-psabi"]
        subprocess.run([compiler, "-O1", "-fopenmp-simd", *strict, "-shared", "-fPIC", f"ops.{extension}", "-o",
                        "ops.so", "-lm"], cwd=d, check=True)
        libraries.append((ctypes.CDLL(str(d / "ops.so")), declared((d / f"ops.{extension}").read_text(), language),
                          manifest))
    (one, functions, single), (several, same, manifest) = libraries
    assert len(functions) >= 14 and set(functions) == set(same)
    assert manifest.options["vectors"] == sets
    assert {k: sets * v for k, v in single.layouts[4].items()} == manifest.layouts[4]

    rng = np.random.default_rng(0)
    double = ctypes.POINTER(ctypes.c_double)
    points = 70   # P2P_batch takes them 64 at a time

    def run(library, name, coordinates, *arrays, bounds=()):
        arrays = [a.ctypes.data_as(double) for a in arrays]
        if language == "fortran":
            f = getattr(library, f"__ops_MOD_{name.lower()}")
            ints = [ctypes.byref(ctypes.c_int(b)) for b in bounds]
            coordinates = [ctypes.byref(ctypes.c_double(c)) for c in coordinates]
            f(*coordinates, *arrays[:-1], *ints, arrays[-1], *[ctypes.byref(ctypes.c_int(4))] * ("P2P" not in name))
        elif language == "c++":
            f = next(getattr(library, m) for m in mangled if re.match(rf"_Z\d+{name}[d]", m))
            f(*map(ctypes.c_double, coordinates), *arrays[:-1], *map(ctypes.c_size_t, bounds), arrays[-1])
        else:
            f = getattr(library, name)
            f(*map(ctypes.c_double, coordinates), *arrays[:-1], *map(ctypes.c_size_t, bounds), arrays[-1])

    if language == "c++":
        listed = subprocess.run(["nm", str(tmp_path / "1" / "ops.so")], capture_output=True, text=True).stdout
        mangled = [w.lstrip("_").join(["_", ""]) for w in re.findall(r"_Z\w+", listed)]
    for name, arguments in functions.items():
        batch = "batch" in name
        coordinates = [a for a in arguments if a in (("tx", "ty", "tz") if batch else ("x", "y", "z"))]
        where = rng.uniform(1, 2, len(coordinates))
        size = 40 if not batch else points * 6
        given = rng.uniform(-1, 1, (size, sets))
        start = rng.uniform(-1, 1, (40, sets))
        extra = [np.ascontiguousarray(rng.uniform(-1, 0, points)) for _ in coordinates] if batch else []
        bounds = ((1, points) if language == "fortran" else (0, points)) if batch else ()
        wanted = np.empty_like(start)
        for v in range(sets):
            result = np.ascontiguousarray(start[:, v])
            run(one, name, where, *extra, np.ascontiguousarray(given[:, v]), result, bounds=bounds)
            wanted[:, v] = result
        got = start.copy()
        run(several, name, where, *extra, given, got, bounds=bounds)
        assert np.abs(wanted - start).max() > 0, name
        assert np.abs(got - wanted).max() < 1e-13 * np.abs(wanted).max(), name


def test_what_vectors_cannot_do(tmp_path):
    for options in (dict(vectors=3), dict(vectors=16, targets=("cpu", "vulkan")), dict(vectors=2, targets="cuda")):
        for kernel in (power_law(1), yukawa(1.0)):
            with pytest.raises((ValueError, NotImplementedError)):
                generate(kernel, 3, "ops", orders=[3], src_dir=str(tmp_path), **options)
    for options in (dict(vectors=3), dict(vectors=16, targets=("cpu", "vulkan"))):
        with pytest.raises((ValueError, NotImplementedError)):
            generate(power_law(1), 3, "ops", backend="kernel-independent", src_dir=str(tmp_path), **options)
