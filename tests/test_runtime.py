"""fmmgen.FMM: compile and run from Python. Needs a C++ compiler; imports nothing from the source tree."""
import subprocess
import sys

import numpy as np
import pytest

import fmmgen
from fmmgen import runtime
from fmmgen.kernel import yukawa

pytestmark = pytest.mark.skipif(not fmmgen.available_targets()["cpu"], reason="no C++ compiler")
N = 3000


@pytest.fixture(scope="module", autouse=True)
def cache(tmp_path_factory):
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("FMMGEN_CACHE_DIR", str(tmp_path_factory.mktemp("cache")))
        mp.setattr(runtime, "_LIBRARIES", {})   # other tests may have loaded some from another directory
        yield


def points(dim=3, n=N):
    return np.random.default_rng(0).uniform(-1, 1, (n, dim))


def sources(size=1, n=N):
    return np.random.default_rng(1).uniform(-1, 1, (n, size))


def error(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


def test_charges_against_numpy():
    x, q = points(), sources()[:, 0]
    tree = fmmgen.FMM(order=4).build(x)
    d = x[:, None] - x
    r = np.linalg.norm(d, axis=2)
    np.fill_diagonal(r, np.inf)
    phi, field = (q / r).sum(1), ((q / r**3)[..., None] * d).sum(1)
    exact = tree(q, method="direct")
    assert error(exact[0], phi) < 1e-12 and error(exact[1], field) < 1e-12
    # Barnes-Hut is much less accurate than the FMM at the same opening angle.
    for method, tolerance in (("fmm", 1e-4), ("barnes-hut", 5e-3)):
        got = tree(q, method=method)
        assert error(got[0], phi) < tolerance and error(got[1], field) < tolerance


@pytest.mark.parametrize("options", [
    dict(kernel=yukawa(1.0)),
    dict(source_order=1, potential=False),
    dict(source_order=1, domain=fmmgen.Plane()),
    dict(source_order=2, field=False),
], ids=["yukawa", "dipole-field", "planar-dipoles", "quadrupole-potential"])
def test_other_problems_against_direct_sum(options):
    fmm = fmmgen.FMM(order=4, **options)
    tree = fmm.build(points(fmm.domain.dim))
    s = sources(fmm.source_size)
    got, exact = tree(s), tree(s, method="direct")
    if not isinstance(got, tuple):
        got, exact = (got,), (exact,)
    assert [g.shape for g in got] == [(N,)] * fmm.potential + [(N, 3)] * fmm.field
    for g, e in zip(got, exact):
        assert error(g, e) < 5e-3


def test_trees_are_independent_and_reusable():
    fmm = fmmgen.FMM(order=4)
    a, b = fmm.build(points()), fmm.build(points(n=500) * 1e-9)
    q = sources()[:, 0]
    first = a(q)[0]
    b(q[:500])
    assert np.array_equal(a(q)[0], first)
    assert a(2 * q)[0] == pytest.approx(2 * first, rel=1e-12)


def test_second_use_does_not_compile(monkeypatch):
    fmmgen.FMM(order=4)
    monkeypatch.setattr(runtime, "_LIBRARIES", {})
    monkeypatch.setattr(runtime, "_compile", lambda *a: pytest.fail("compiled again"))
    fmmgen.FMM(order=4)


def test_vulkan():
    status = fmmgen.available_targets()["vulkan"]
    if not status:
        with pytest.raises(RuntimeError, match="not available"):
            fmmgen.FMM(order=4, target="vulkan")
        pytest.skip(status.detail)
    x, q = points(), sources()[:, 0]
    cpu = fmmgen.FMM(order=4)(x, q)
    for accurate, tolerance in ((False, 1e-4), (True, 2e-6)):
        gpu = fmmgen.FMM(order=4, target="vulkan", accurate=accurate)(x, q)
        assert error(gpu[1], cpu[1]) < tolerance


@pytest.mark.parametrize("backend", ["kernel-independent", "interpolation"])
def test_accurate_backends_with_their_own_tree(backend):
    status = fmmgen.available_targets()["vulkan"]
    if not status:
        pytest.skip(status.detail)
    rng = np.random.default_rng(5)
    x, q = rng.standard_normal((20000, 3)), rng.uniform(-1, 1, 20000)
    x /= np.linalg.norm(x, axis=1)[:, None]   # close pairs dominate the field on a surface
    others = np.concatenate([x[:500], x[:500] + 1e-3])
    errors = {}
    for accurate in (False, True):
        fmm = fmmgen.FMM(order=8, backend=backend, target="vulkan", accurate=accurate)
        for name, targets in (("own", None), ("others", others)):
            tree = fmm.build(x, targets=targets)   # which also picks the size of the leaves
            errors[accurate, name] = error(tree(q)[1], tree(q, method="direct")[1])
    assert errors[True, "own"] < 1e-6 and errors[True, "others"] < 2e-6
    assert errors[False, "own"] > 5 * errors[True, "own"]


@pytest.mark.parametrize("target", ["cpu", "vulkan"])
@pytest.mark.parametrize("backend", ["cartesian", "spherical", "kernel-independent", "interpolation"])
def test_potential_or_field_alone(backend, target):
    if backend == "spherical" and target == "vulkan":
        pytest.skip("spherical runs on the CPU only")
    status = fmmgen.available_targets()[target]
    if not status:
        pytest.skip(status.detail)
    x, q, others = points(), sources(), points(n=200) + 0.01
    options = dict(order=4, backend=backend, target=target)
    alone = [fmmgen.FMM(field=False, **options), fmmgen.FMM(potential=False, **options)]
    both = fmmgen.FMM(**options)
    for targets in (None, others):
        for method in ("fmm", "direct"):
            expected = both.build(x, targets=targets, ncrit=128)(q, method=method)
            for fmm, want in zip(alone, expected):
                got = fmm.build(x, targets=targets, ncrit=128)(q, method=method)
                assert got.shape == want.shape
                assert error(got, want) < (1e-12 if target == "cpu" else 1e-5)


def test_bad_input_is_rejected():
    fmm = fmmgen.FMM(order=4)
    for bad in (points(2), np.full((3, 3), np.nan), np.empty((0, 3)), np.zeros((100, 3))):
        with pytest.raises(ValueError):
            fmm.build(bad)
    with pytest.raises(ValueError, match="sources must have shape"):
        fmm(points(), sources(3))
    with pytest.raises(ValueError, match="backend must be"):
        fmmgen.FMM(order=3, backend="multipole")
    with pytest.raises(ValueError):
        fmmgen.FMM(order=4, accurate=True)


def test_cache_must_be_private(tmp_path, monkeypatch):
    tmp_path.chmod(0o777)
    monkeypatch.setenv("FMMGEN_CACHE_DIR", str(tmp_path))
    with pytest.raises(PermissionError):
        runtime._private_cache()


def test_import_does_not_look_for_compilers():
    code = "import fmmgen.runtime as r; assert not r._find_compiler.cache_info().currsize"
    subprocess.run([sys.executable, "-c", code], check=True)
