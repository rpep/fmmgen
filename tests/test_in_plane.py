"""Sources whose moments lie in the plane z = 0, as the points do: (n, 2) in a `Plane`, and planar="in-plane"."""
import ctypes
import os

import numpy as np
import pytest

import fmmgen
from fmmgen import generator
from fmmgen.kernel import power_law, shell_indices, softened_power, yukawa
from test_far_kernel import direct_sum_function

TARGETS = fmmgen.available_targets()
pytestmark = pytest.mark.skipif(not TARGETS["cpu"], reason=TARGETS["cpu"].detail)
vulkan = pytest.mark.skipif(not TARGETS["vulkan"] and not os.environ.get("FMMGEN_REQUIRE_VULKAN"),
                            reason=TARGETS["vulkan"].detail)
GRID = ["kernel-independent", "interpolation"]


def in_space(m, order):
    """In-plane moments with all of their components."""
    components = sorted(shell_indices(3, order), key=shell_indices(3, order).get)
    out = np.zeros((len(m), len(components)))
    out[:, [i for i, n in enumerate(components) if n[2] == 0]] = m
    return out


def particles(order, n=2000):
    rng = np.random.default_rng(order)
    return rng.uniform(-1, 1, (n, 2)), rng.normal(size=(n, order + 1))


def error(got, expected):
    return np.abs(got - expected).max() / np.abs(expected).max()


@pytest.mark.parametrize("backend, target, options", [
    ("cartesian", "cpu", dict(source_order=1)),
    ("cartesian", "cpu", dict(source_order=2)),
    ("cartesian", "cpu", dict(source_order=1, kernel=yukawa(1.0))),
    ("cartesian", "cpu", dict(source_order=1, kernel=softened_power(1e-3), far_kernel=power_law(1))),
    ("spherical", "cpu", dict(source_order=1)),
    ("spherical", "cpu", dict(source_order=1, kernel=softened_power(1e-3), far_kernel=power_law(1))),
    *((b, "cpu", dict(source_order=1)) for b in GRID),
    *(pytest.param(b, "vulkan", dict(source_order=1), marks=vulkan) for b in ["cartesian", "spherical", *GRID]),
    pytest.param("cartesian", "vulkan", dict(source_order=1, kernel=yukawa(1.0), accurate=True), marks=vulkan)])
def test_same_results_as_in_space(backend, target, options):
    s = options["source_order"]
    x, m = particles(s)
    exact = {k: v for k, v in options.items() if k != "accurate"}
    potential, field = fmmgen.FMM(s + 1, **exact).build(np.pad(x, ((0, 0), (0, 1))))(in_space(m, s), method="direct")
    options = dict(options, backend=backend, target=target)
    limit = 1e-5 if target == "cpu" else 1e-4
    tree = fmmgen.FMM(6, domain=fmmgen.Plane(), **options).build(x)
    for sources in in_space(m, s), m:
        got = tree(sources)
        assert error(got[0], potential) < limit and error(got[1], field) < limit
        assert np.abs(got[1][:, 2]).max() <= 1e-6 * np.abs(field).max()
        exact = tree(sources, method="direct")
        assert error(exact[0], potential) < 1e-12 and error(exact[1], field) < 1e-12
    if backend not in GRID:
        got = tree(m, method="barnes-hut")
        assert error(got[0], potential) < 1e-3 and error(got[1], field) < 1e-3
        assert all(e.whole < limit for e in tree.errors(m).values())


@pytest.mark.parametrize("backend", ["cartesian", "spherical", *GRID])
def test_targets_and_copies(backend):
    x, m = particles(1, 1000)
    y = np.random.default_rng(5).uniform(-1, 1.5, (300, 2))
    tree = fmmgen.FMM(6, domain=fmmgen.Plane((2.4, None), (3, 1)), source_order=1, backend=backend).build(x, targets=y)
    for got, expected in zip(tree(m), tree(in_space(m, 1), method="direct")):
        assert error(got, expected) < 1e-5


@pytest.mark.parametrize("period", [(1.0, 0.8), (1.0, None), (None, 0.8)], ids=["film", "strip-x", "strip-y"])
@pytest.mark.parametrize("backend", ["cartesian", "spherical", *GRID])
def test_infinitely_many_copies(backend, period):
    rng = np.random.default_rng(3)
    x, m = rng.uniform(-0.5, 0.5, (40, 2)) * [1, 0.8], rng.normal(size=(40, 2))

    def field(copies):
        """By adding up this many on each side."""
        total, r = 0, x[:, None] - x
        for shift in np.ndindex(*[1 if p is None else 2 * copies + 1 for p in period]):
            shift = [0 if p is None else (i - copies) * p for i, p in zip(shift, period)]
            d = r + shift
            R = np.sqrt((d**2).sum(-1))
            R[R == 0] = np.inf
            total += (m / R[..., None]**3 - 3 * (d * m).sum(-1)[..., None] * d / R[..., None]**5).sum(1)
        return total

    # What is missing falls as a power of the size, so two sizes tell what infinitely many would give.
    power = 1 if None not in period else 2
    few, many = 2 * 10 + 1, 2 * 31 + 1
    exact = (many**power * field(31) - few**power * field(10)) / (many**power - few**power)
    got = fmmgen.FMM(6, domain=fmmgen.Plane(period), source_order=1, backend=backend)(x, m, ncrit=20)[1]
    assert error(got[:, :2], exact) < 3e-6


def test_only_what_is_wanted():
    x, m = particles(1)
    potential, field = fmmgen.FMM(6, domain=fmmgen.Plane(), source_order=1)(x, m)
    for backend in "cartesian", "spherical":
        make = lambda **kw: fmmgen.FMM(6, domain=fmmgen.Plane(), source_order=1, backend=backend, **kw)  # noqa: E731
        assert error(make(field=False)(x, m), potential) < 1e-5
        assert error(make(potential=False)(x, m), field) < 1e-5


def test_the_shape_decides(monkeypatch):
    """Operators for sources in the plane are compiled for the first such sources, and not before."""
    x, m = particles(1, 200)
    built = []
    library = fmmgen.runtime._library
    monkeypatch.setattr(fmmgen.runtime, "_library", lambda *a: built.append(a[2]["planar"]) or library(*a))
    fmm = fmmgen.FMM(3, domain=fmmgen.Plane(), source_order=1)
    tree = fmm.build(x)
    tree(in_space(m, 1))
    assert built == [True]
    first = np.column_stack(tree(m))
    np.testing.assert_array_equal(first, np.column_stack(tree(m)))
    np.testing.assert_allclose(first, np.column_stack(fmm(x, m)), rtol=1e-12)
    assert built == [True, "in-plane"]
    fmmgen.FMM(3, domain=fmmgen.Plane())
    assert built[2:] == ["in-plane"]   # charges have no direction


def test_input():
    x, m = particles(1, 10)
    fmm = fmmgen.FMM(3, domain=fmmgen.Plane(), source_order=1)
    for sources in m[:5], np.zeros((10, 4)), np.zeros(10):
        with pytest.raises(ValueError, match=r"\(10, 3\), or \(10, 2\) if they lie in the plane"):
            fmm(x, sources)
    with pytest.raises(ValueError, match=r"\(10, 3\), not"):
        fmmgen.FMM(3, source_order=1)(np.pad(x, ((0, 0), (0, 1))), m)
    with pytest.raises(ValueError, match=r"\(n, 2\) in a Plane"):
        fmm(np.zeros((10, 3)), m)
    with pytest.raises(ValueError, match="planar must be"):
        fmmgen.generate(power_law(1), 3, "operators", planar="flat")


@pytest.mark.parametrize("order, source_order", [(3, 1), (6, 1), (5, 2)])
def test_sizes(order, source_order):
    symbols = generator.sp.symbols("x y z")
    M, L = generator._keep_sets_planar(order, symbols, source_order, in_plane=True)
    assert all(n[2] == 0 for n in [*M, *L])
    assert len(M) == generator.Nterms_planar_M(order, source_order, 0)
    backend = fmmgen.backend.get_backend("cartesian")
    for kernel in power_law(1), yukawa(1.0):
        layout = backend.layout(fmmgen.backend.Problem(kernel, source_order), order, "in-plane")
        assert (layout.multipole, layout.local) == (len(M), len(L))


@pytest.mark.parametrize("language", ["c", "c++", "fortran"])
@pytest.mark.parametrize("backend, kernel", [("cartesian", power_law(1)), ("cartesian", yukawa(1.0)),
                                             ("spherical", power_law(1))])
def test_generated_code_takes_two_numbers(tmp_path, backend, kernel, language):
    if backend == "spherical" and language == "fortran":
        pytest.skip("this backend writes no Fortran")
    man = fmmgen.generate(kernel, 3, "operators", backend=backend, orders=[3], source_order=1, language=language,
                          planar="in-plane", src_dir=str(tmp_path), include_dir=str(tmp_path))
    assert man.layouts[3]["source"] == man.variants["planar"][3]["source"] == 2
    text = "".join(f.read_text() for f in tmp_path.glob("operators.*") if f.suffix != ".json")
    assert "SOURCESIZE = 2" in text or "SOURCESIZE 2" in text
    if language == "fortran":
        text = text.lower()

    def call(name, *arguments):
        f = direct_sum_function(tmp_path, language, name)
        f.restype = None
        if language == "fortran":
            arguments = [ctypes.byref(a) if isinstance(a, ctypes.c_double) else a for a in arguments]
        f(*arguments)

    x, S = [0.3, -0.4], [0.7, -0.4]
    r = np.hypot(*x)
    g = lambda r: float(kernel.profile.subs(list(kernel.profile.free_symbols)[0], r))  # noqa: E731
    slope = (g(r + 1e-5) - g(r - 1e-5)) / 2e-5
    point, zero = [ctypes.c_double(v) for v in x], ctypes.c_double(0.0)
    # The one for the plane has no z in the Cartesian Laplace code.
    for name in "P2P", "P2Pxy":
        out = (ctypes.c_double * 4)()
        two = name == "P2Pxy" and backend == "cartesian" and kernel.name == power_law(1).name
        call(name, *point, *([] if two else [zero]), (ctypes.c_double * 2)(*S), out)
        assert out[0] == pytest.approx(slope * np.dot(x, S) / r, rel=1e-6)
        assert out[3] == 0
