"""A second kernel for whatever goes through expansions (far_kernel=)."""
import ctypes
import shutil
import subprocess
import warnings

import numpy as np
import pytest
from test_runtime import cache, error  # noqa: F401  (a fixture)

import fmmgen
from fmmgen.kernel import (gaussian_screened_coulomb, helmholtz, lennard_jones, power_law, softened_power, yukawa)

N = 3000
SOFT = 0.004
LJ = lennard_jones(1.0, 0.03), power_law(6, coeff=-4 * 0.03**6)
KERNELS = {
    "softened": (softened_power(SOFT), power_law(1)),
    "erf": (gaussian_screened_coulomb(60.0), power_law(1)),
    "lennard-jones": LJ,
}
BACKENDS = ["cartesian", "spherical", "kernel-independent", "interpolation"]


def particles(size=1, dim=3, n=N):
    r = np.random.default_rng(3)
    return r.uniform(-1, 1, (n, dim)), r.uniform(-1, 1, (n, size) if size > 1 else n)


def softened(x, y, q):
    d = y[:, None] - x[None]
    d = np.pad(d, ((0, 0), (0, 0), (0, 3 - d.shape[2])))
    r = np.sqrt((d**2).sum(2) + SOFT**2)
    w = np.where((d == 0).all(2), 0, q)
    return (w / r).sum(1), ((w / r**3)[..., None] * d).sum(1)


def skip_without(target):
    status = fmmgen.available_targets()[target]
    if not status:
        pytest.skip(status.detail)


@pytest.mark.parametrize("target", ["cpu", "vulkan"])
@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("name,source_order,dim", [
    ("softened", 0, 3), ("softened", 0, 2), ("erf", 1, 3), ("lennard-jones", 0, 3)])
def test_against_direct_sums(name, source_order, dim, backend, target):
    skip_without(target)
    if name == "lennard-jones" and backend in ("spherical", "kernel-independent"):
        pytest.skip("1/r^6 satisfies no equation that this backend could use")
    if backend == "spherical" and source_order:
        pytest.skip("not there for any kernel")
    kernel, far = KERNELS[name]
    x, q = particles(3 if source_order else 1, dim)
    if name == "lennard-jones":   # nothing in contact, as that would hide everything else
        edge = round(N ** (1 / 3))
        x = (np.indices((edge,) * 3).reshape(3, -1).T + 0.5) * 2 / edge - 1 + 0.15 / edge * np.resize(x, (edge**3, 3))
        q = np.resize(q, edge**3)
    fmm = fmmgen.FMM(6, kernel, far_kernel=far, backend=backend, target=target, source_order=source_order,
                     domain=[fmmgen.Plane(), fmmgen.Space()][dim - 2])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        tree = fmm.build(x, ncrit=40)
        got, exact = tree(q), tree(q, method="direct")
    assert np.isfinite(shortest_far(tree))   # some pairs do use the far kernel
    if name == "softened":
        for a, b in zip(exact, softened(x, x, q)):
            assert error(a, b) < 1e-12
    for a, b in zip(got, exact):
        assert error(a, b) < 1e-4


def shortest_far(tree):
    return min(solver.shortest_far() for solver in tree._solvers.values())


@pytest.mark.parametrize("backend", BACKENDS)
def test_other_points_and_particles_in_one_place(backend):
    # A softened source acts on another particle in the same place, but not on itself, nor on a point there.
    x, q = particles()
    y = np.vstack([particles(n=200)[0] * 0.9, x[:5]])
    fmm = fmmgen.FMM(6, softened_power(SOFT), far_kernel=power_law(1), backend=backend)
    for a, b in zip(fmm.build(x, targets=y)(q), softened(x, y, q)):
        assert error(a, b) < 1e-4
    twice, exact = np.vstack([x, x[:1]]), softened(x, x, q)[0]
    exact[0] += 2.0 / SOFT
    assert abs(fmm.build(twice)(np.append(q, 2.0))[0][0] - exact[0]) < 1e-5 * abs(exact[0])


@pytest.mark.parametrize("backend", BACKENDS)
def test_periodic(backend):
    x, q = particles(n=1500)
    q -= q.mean()
    copies = (5, 5)
    fmm = fmmgen.FMM(6, softened_power(SOFT), far_kernel=power_law(1), backend=backend,
                     domain=fmmgen.Space(period=(2.5, 2.5), copies=copies))
    got = fmm(x, q)
    shifts = [(2.5 * i, 2.5 * j, 0) for i in range(-2, 3) for j in range(-2, 3)]
    exact = [sum(v) for v in zip(*(softened(x + s, x, q) for s in shifts))]
    for a, b in zip(got, exact):
        assert error(a, b) < 1e-4


@pytest.mark.parametrize("backend,target", [
    *((b, "cpu") for b in BACKENDS), ("kernel-independent", "vulkan"), ("interpolation", "vulkan")])
def test_warns_if_the_kernels_differ(backend, target):
    skip_without(target)
    x, one = particles(n=1500)
    fmm = fmmgen.FMM(6, softened_power(1.0), far_kernel=power_law(1), backend=backend, target=target)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warnings.filterwarnings("ignore", ".*PR124802")   # GCC 15.2, as this compiles
        fmm(x[:20], one[:20])   # direct sums only
    with pytest.warns(UserWarning, match="kernel and far_kernel differ by") as caught:
        tree = fmm.build(x, ncrit=20)
        tree(one)
        tree(one)
    assert [w.filename for w in caught] == [__file__]
    with pytest.warns(UserWarning, match="kernel and far_kernel differ by") as caught:
        fmm(x, one, ncrit=20)
    assert caught[0].filename == __file__
    # One charge at a time: this softening is far too large, which shows which pairs use the far kernel.
    shortest = shortest_far(tree)
    for i in range(5):
        q = np.zeros(len(x))
        q[i] = 1
        r = np.linalg.norm(x - x[i], axis=1)
        near = np.isclose(tree(q)[0], 1 / np.sqrt(r**2 + 1), rtol=1e-3)
        assert near[(r < shortest) & (r > 0)].all() and not near.all()


def test_bad_input_is_rejected():
    with pytest.raises(TypeError, match="far_kernel must be"):
        fmmgen.FMM(4, far_kernel="1/r")
    with pytest.raises(ValueError, match="real"):
        fmmgen.FMM(4, helmholtz(1.0), far_kernel=power_law(1), backend="kernel-independent")
    with pytest.raises(ValueError, match="Laplace"):
        fmmgen.FMM(4, softened_power(0.1), far_kernel=yukawa(1.0), backend="spherical")
    with pytest.raises(ValueError, match="give far_kernel"):
        fmmgen.generate(yukawa(1.0), 4, "operators", near_kernel=power_law(1))


def test_a_backend_without_it(monkeypatch):
    class Plain(fmmgen.Backend):
        name = "plain"

    monkeypatch.setitem(fmmgen.backend._REGISTRY, "plain", Plain())
    with pytest.raises(ValueError, match="no far_kernel"):
        fmmgen.FMM(4, softened_power(0.1), far_kernel=power_law(1), backend="plain")


def direct_sum_function(folder, language, name):
    """P2P or P2P_batch of generated code as a function of ctypes."""
    source, library = f"operators.{dict(c='c', fortran='f90').get(language, 'cpp')}", folder / "operators.so"
    compiler = {"c": "gcc", "fortran": "gfortran"}.get(language, "g++")
    if shutil.which(compiler) is None:
        pytest.skip(f"{compiler} not available")
    if not library.exists():
        subprocess.run([compiler, "-O1", "-shared", "-fPIC", source, "-o", library.name], cwd=folder, check=True)
    symbols = {"c": name, "fortran": f"__operators_MOD_{name.lower()}", "c++": None}
    if language != "c++":
        return getattr(ctypes.CDLL(str(library)), symbols[language])
    listed = subprocess.run(["nm", library], check=True, capture_output=True, text=True).stdout.split()
    symbol = next(s for s in listed if f"{len(name)}{name}" in s and "_Z" in s)
    lib = ctypes.CDLL(str(library))
    return next(getattr(lib, s) for s in (symbol, symbol[1:]) if hasattr(lib, s))


@pytest.mark.parametrize("language", ["c", "c++", "fortran"])
@pytest.mark.parametrize("backend,name,source_order", [
    ("cartesian", "softened", 0), ("cartesian", "erf", 1), ("cartesian", "lennard-jones", 1), ("spherical", "erf", 0)])
def test_generated_code(tmp_path, backend, name, source_order, language):
    kernel, far = KERNELS[name]
    texts = []
    cases = {"a": dict(kernel=kernel, far_kernel=far), "b": dict(kernel=far), "c": dict(kernel=kernel)}
    for folder, options in cases.items():
        if folder == "c" and backend == "spherical":
            options["backend"] = "cartesian"
        d = tmp_path / folder
        d.mkdir()
        options = {"backend": backend, "source_order": source_order, "language": language, **options}
        order = 1 + source_order
        man = fmmgen.generate(order=order, name="operators", orders=[order], src_dir=str(d), include_dir=str(d),
                              **options)
        texts.append(next(d.glob("operators.[cf]*")).read_text())
        if folder == "a":
            assert man.kernel == kernel.name and man.options["far_kernel"] == far.name
    # Only the direct sums are different.
    assert texts[0] != texts[1]
    start = {"fortran": "subroutine M2L_"}.get(language, "void M2L_")
    bodies = [t[t.index(start):].split("\nend subroutine" if language == "fortran" else "\n}")[0] for t in texts]
    assert bodies[0] == bodies[1]
    values = []
    x, S = [0.02, -0.03, 0.015], [0.7, -0.4, 1.1]
    for folder in "ac":
        out = (ctypes.c_double * 4)()
        point = [ctypes.c_double(v) for v in x]
        if language == "fortran":
            point = [ctypes.byref(v) for v in point]
        f = direct_sum_function(tmp_path / folder, language, "P2P")
        f.restype = None
        f(*point, (ctypes.c_double * 3)(*S), out)
        values.append(list(out))
    assert np.allclose(values[0], values[1], rtol=1e-12, atol=0)
