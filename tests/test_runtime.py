"""fmmgen.FMM: compile and run from Python. Needs a C++ compiler; imports nothing from the source tree."""
import os
import subprocess
import sys

import numpy as np
import pytest

import fmmgen
from fmmgen import runtime
from fmmgen.kernel import laplace_2d, power_law, softened_power, yukawa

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
@pytest.mark.parametrize("backend, kernel", [("kernel-independent", None), ("kernel-independent", "helmholtz"),
                                             ("interpolation", None), ("interpolation", "yukawa")])
def test_charges_and_dipoles_together(backend, kernel, target):
    status = fmmgen.available_targets()[target]
    if not status:
        pytest.skip(status.detail)
    kernel = getattr(fmmgen.kernel, kernel)(1.5) if kernel else None
    n, y = 1500, points(n=200) + 0.01
    # Far from unit size, where charges and dipoles scale differently.
    x, y = 30 * points(n=n), 30 * y
    s = np.random.default_rng(1).normal(size=(n, 4))
    s[:, 1:] *= 30
    both, charges, dipoles = (fmmgen.FMM(order=6, kernel=kernel, backend=backend, target=target, source_order=o)
                              for o in ((0, 1), 0, 1))
    assert (both.source_size, dipoles.source_size) == (4, 3)
    copies = [fmmgen.FMM(order=6, backend=backend, target=target, source_order=o, domain=fmmgen.Space((40.0, 40.0)))
              for o in ((0, 1), 0, 1)] if kernel is None else None
    for fmms, option in (((both, charges, dipoles), {}), ((both, charges, dipoles), dict(targets=y)), (copies, {})):
        for method in ("fmm", "direct") if fmms else ():
            got = fmms[0].build(x, **option)(s, method)
            parts = [f.build(x, **option)(q, method) for f, q in zip(fmms[1:], (s[:, 0], s[:, 1:]))]
            for a, b, c in zip(got, *parts):
                np.testing.assert_allclose(a, b + c, rtol=0, atol=(2e-5 if target == "vulkan" else 1e-12)
                                           * max(abs(b).max(), abs(c).max()))


@pytest.mark.parametrize("target", ["cpu", "vulkan"])
@pytest.mark.parametrize("backend", ["kernel-independent", "interpolation"])
def test_charges_and_dipoles_at_different_points(backend, target):
    status = fmmgen.available_targets()[target]
    if not status:
        pytest.skip(status.detail)
    rng = np.random.default_rng(2)
    x, y, z = rng.uniform(-1, 1, (1200, 3)), rng.uniform(-1, 0.5, (700, 3)), rng.uniform(-1, 1, (150, 3))
    y[:50] = x[:50]   # some are at the same point, where neither acts
    q, p = rng.normal(size=1200), rng.normal(size=(700, 3))
    both, charges, dipoles = (fmmgen.FMM(order=6, backend=backend, target=target, source_order=o)
                              for o in ((0, 1), 0, 1))
    for method in ("fmm", "direct"):
        for targets in (None, z):
            at = np.concatenate([x, y]) if targets is None else targets
            got = both.build((x, y), targets=targets)((q, p), method)
            parts = charges.build(x, targets=at)(q, "direct"), dipoles.build(y, targets=at)(p, "direct")
            for a, b, c in zip(got, *parts):
                assert a.shape == b.shape and error(a, b + c) < (1e-4 if method == "fmm" else 2e-5)
    with pytest.raises(ValueError, match="tuple of 2 arrays"):
        both.build((x, y))(q)
    with pytest.raises(ValueError, match="order 1 must have shape"):
        both.build((x, y))((q, p[:, :2]))
    with pytest.raises(ValueError, match="tuple of positions"):
        charges.build((x, y))


def test_source_orders():
    for wrong in ((), (1, 0), (0, 0), (0, -1), "01"):
        with pytest.raises(ValueError, match="source_order"):
            fmmgen.FMM(source_order=wrong, backend="kernel-independent")
    with pytest.raises(ValueError, match="charges, dipoles and quadrupoles"):
        fmmgen.FMM(source_order=3, backend="spherical")


NAMES = ("charges", "dipoles", "quadrupoles")
TARGETS = [("cartesian", "cpu"), ("cartesian", "vulkan"), ("spherical", "cpu"), ("spherical", "vulkan"),
           ("kernel-independent", "cpu"),
("kernel-independent", "vulkan"), ("interpolation", "cpu"), ("interpolation", "vulkan")]


def coulomb(at, x, name, s):
    """Potential and field of the sources, straight from the derivatives of 1/r."""
    d = at[:, None] - x
    r = np.linalg.norm(d, axis=2)
    r[r == 0] = np.inf
    if name == "charges":
        return (s / r).sum(1), (s[..., None] * d / r[..., None]**3).sum(1)
    if name == "dipoles":
        sd = np.einsum("mnk,nk->mn", d, s)
        return (-sd / r**3).sum(1), (s / r[..., None]**3 - 3 * sd[..., None] * d / r[..., None]**5).sum(1)
    xx, xy, xz, yy, yz, zz = s.T
    q = np.array([[2 * xx, xy, xz], [xy, 2 * yy, yz], [xz, yz, 2 * zz]]) / 2   # symmetric: phi = q_ij d_i d_j (1/r)
    qd, trace = np.einsum("ijn,mnj->mni", q, d), xx + yy + zz
    qdd = np.einsum("mni,mni->mn", qd, d)
    field = (15 * qdd / r**7 - 3 * trace / r**5)[..., None] * d - 6 * qd / r[..., None]**5
    return (3 * qdd / r**5 - trace / r**3).sum(1), field.sum(1)


@pytest.mark.parametrize("backend, target", TARGETS)
def test_named_sources(backend, target):
    status = fmmgen.available_targets()[target]
    if not status:
        pytest.skip(status.detail)
    rng, scale = np.random.default_rng(3), 20.0   # far from unit size, where the kinds scale differently
    n = dict(charges=900, dipoles=700, quadrupoles=500)
    x = {name: rng.uniform(-scale, scale, (n[name], 3)) for name in NAMES}
    x["dipoles"][:40] = x["quadrupoles"][:40] = x["charges"][:40]   # nothing acts on what is at the same point
    s = dict(charges=rng.normal(size=900), dipoles=scale * rng.normal(size=(700, 3)),
             quadrupoles=scale**2 * rng.normal(size=(500, 6)))
    everywhere, others = np.concatenate(list(x.values())), rng.uniform(-scale, scale, (150, 3))
    fmm = fmmgen.FMM(order=6, backend=backend, target=target)
    limit = 2e-3 if backend == "interpolation" else 3e-4
    for targets, at in ((None, everywhere), (others, others)):
        parts = {name: coulomb(at, x[name], name, s[name]) for name in NAMES}
        tree = fmm.build(**x, targets=targets)
        for used in (NAMES, ("charges", "quadrupoles"), ("dipoles",)):
            want = [sum(parts[name][k] for name in used) for k in (0, 1)]
            for method, tolerance in (("fmm", limit), ("direct", 1e-12 if target == "cpu" else 1e-5)):
                got = tree(**{name: s[name] for name in used}, method=method)
                for a, b in zip(got, want):
                    assert a.shape == b.shape and error(a, b) < tolerance, (used, method)
    # All at the same points: each is the sum of what the kinds do alone.
    m = 500
    tree = fmm.build(x["charges"][:m])
    s = {name: v[:m] for name, v in s.items()}
    want = [sum(v) for v in zip(*(coulomb(x["charges"][:m], x["charges"][:m], name, v) for name, v in s.items()))]
    for a, b in zip(tree(**s), want):
        assert error(a, b) < limit
    for a, b in zip(tree(s["charges"]), tree(charges=s["charges"])):
        assert np.array_equal(a, b)


def test_named_sources_other_kernel_and_plane():
    rng = np.random.default_rng(4)
    q, p = rng.normal(size=800), rng.normal(size=(800, 3))
    for target in ("cpu", "vulkan"):
        if not fmmgen.available_targets()[target]:
            continue
        for options in (dict(kernel=yukawa(0.1)), dict(domain=fmmgen.Plane()),
                        dict(domain=fmmgen.Plane(), kernel=yukawa(0.1))):
            fmm = fmmgen.FMM(order=5, target=target, **options)
            tree = fmm.build(10 * points(fmm.domain.dim, 800))
            together, apart = tree(charges=q, dipoles=p), (tree(charges=q), tree(dipoles=p))
            exact = tree(charges=q, dipoles=p, method="direct")
            for got, a, b, e in zip(together, *apart, exact):
                assert error(got, a + b) < 1e-4 and error(got, e) < 1e-3


@pytest.mark.parametrize("backend, target", TARGETS)
@pytest.mark.parametrize("options", ["plane", "gradient", "far_kernel", "2D"])
def test_named_sources_with_other_options(backend, target, options):
    status = fmmgen.available_targets()[target]
    if not status:
        pytest.skip(status.detail)
    if options == "2D" and backend != "cartesian":
        pytest.skip("Cartesian only")
    fmm = fmmgen.FMM(6, backend=backend, target=target, **{
        "plane": dict(domain=fmmgen.Plane()), "gradient": dict(gradient=True), "2D": dict(kernel=laplace_2d()),
        "far_kernel": dict(kernel=softened_power(1e-4), far_kernel=power_law(1))}[options])
    dim, sizes = fmm.domain.dim, (1, 2, 3) if options == "2D" else (1, 3, 6)
    rng = np.random.default_rng(5)
    x = {name: 3 * rng.uniform(-1, 1, (n, dim)) for name, n in zip(NAMES, (700, 500, 300))}
    s = {name: rng.normal(size=(len(x[name]), size)) for name, size in zip(NAMES, sizes)}
    s["charges"] = s["charges"][:, 0]
    at = rng.uniform(-1, 1, (200, dim))
    alone = [fmm.build(x[name], targets=at)(**{name: s[name]}, method="direct") for name in NAMES]
    want = [sum(v) for v in zip(*alone)]
    tree = fmm.build(**x, targets=at)
    for method, tolerance in (("fmm", 2e-3), ("direct", 1e-12)):
        for a, b in zip(tree(**s, method=method), want):
            assert a.shape == b.shape and error(a, b) < tolerance, method
    # Three sets of sources, and sources that lie in the plane.
    three = {name: np.stack([v, 2 * v, -v], axis=1) for name, v in s.items()}
    for a, b in zip(tree(**three), tree(**s)):
        assert a.shape == (200, 3, *b.shape[1:]) and error(a[:, 1], 2 * b) < 2e-5
    if options == "plane":
        full = dict(charges=s["charges"], dipoles=s["dipoles"] * [1, 1, 0])
        for a, b in zip(tree(charges=s["charges"], dipoles=s["dipoles"][:, :2]), tree(**full)):
            assert error(a, b) < 1e-3


def test_named_sources_in_a_film():
    x, y, q, p = points(n=900), points(n=900)[:400] * 0.5 + 0.01, sources(n=900)[:, 0], sources(3, 400)
    fmm = fmmgen.FMM(order=8, backend="kernel-independent", domain=fmmgen.Space(period=(2.5, 2.5)))
    q -= q.mean()
    tree, at = fmm.build(charges=x, dipoles=y), np.concatenate([x, y])
    alone = [fmm.build(x, targets=at)(q), fmm.build(y, targets=at)(dipoles=p)]
    for got, a, b in zip(tree(charges=q, dipoles=p), *alone):
        assert error(got, a + b) < 1e-6
    for got, want in zip(tree(dipoles=p), alone[1]):
        assert error(got, want) < 1e-6


def test_one_call_and_errors_with_names():
    x, y, q, p = points(n=300), points(n=300)[:200] + 0.01, sources(n=300)[:, 0], sources(3, 200)
    fmm = fmmgen.FMM(order=3)
    want = fmm.build(charges=x, dipoles=y)(charges=q, dipoles=p)
    for a, b in zip(fmm(charges=(x, q), dipoles=(y, p)), want):
        assert np.array_equal(a, b)
    for call, message in ((lambda: fmm.build(), "positions are needed"),
                          (lambda: fmm.build(x, charges=x), "not both"),
                          (lambda: fmm.build(x)(), "give sources"),
                          (lambda: fmm.build(x)(q, charges=q), "not both"),
                          (lambda: fmm.build(charges=x)(charges=q, dipoles=p), "no positions of these"),
                          (lambda: fmm(charges=q), "named pairs"),
                          (lambda: fmm.build(x)(dipoles=q), "dipoles must have shape"),
                          (lambda: fmmgen.FMM(order=2).build(x)(quadrupoles=sources(6, 300)), "at least 3")):
        with pytest.raises(ValueError, match=message):
            call()


def test_only_what_is_used_is_compiled(monkeypatch):
    used = []
    monkeypatch.setattr(runtime, "_library", lambda kernel, near, options, vulkan: used.append(options["source_order"]))
    fmm = fmmgen.FMM(order=4)
    fmm.build(points())
    assert used == []
    fmmgen.FMM(order=4, source_order=(0, 1))
    assert used == [(0, 1)]


@pytest.mark.parametrize("target", ["cpu", "vulkan"])
@pytest.mark.parametrize("backend", ["cartesian", "spherical", "kernel-independent", "interpolation"])
def test_potential_or_field_alone(backend, target):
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


def shapes(n=4000):
    """Positions of every kind that an octree suits less well, and some that no tree does."""
    rng = np.random.default_rng(5)
    x = rng.uniform(-1, 1, (n, 3))
    yield "film", x * [1, 1, 0.01]
    yield "wire", x * [1, 0.01, 0.01] + 3
    yield "far apart", np.concatenate([1e-4 * x[:n // 2], 1e-4 * x[n // 2:] + 5])
    yield "line", x * [1, 0, 0]
    yield "in one place", np.concatenate([np.zeros((200, 3)), x[:300]])


@pytest.mark.parametrize("target", ["cpu", "vulkan"])
@pytest.mark.parametrize("backend", ["cartesian", "spherical"])
def test_kd_tree(backend, target):
    status = fmmgen.available_targets()[target]
    if not status:
        pytest.skip(status.detail)
    rng = np.random.default_rng(6)
    fmm = fmmgen.FMM(order=6, backend=backend, target=target, accurate=target == "vulkan")
    for name, x in shapes():
        q, p, y = rng.normal(size=len(x)), rng.normal(size=(len(x), 3)), x[::7] + 0.003
        if name != "in one place":   # where only targets of their own make sense
            tree = fmm.build(x, tree="kd")
            for got, exact in zip(tree(q), tree(q, method="direct")):
                assert error(got, exact) < 3e-5, name
            assert error(tree(q, method="barnes-hut")[0], tree(q, method="direct")[0]) < 1e-2, name
        both = fmm.build(charges=x, dipoles=x[:500], targets=y, tree="kd")
        for got, exact in zip(both(charges=q, dipoles=p[:500]), both(charges=q, dipoles=p[:500], method="direct")):
            assert error(got, exact) < 1e-4, name
    film = next(shapes())[1]
    q = np.resize([1.0, -1.0], len(film))
    repeated = fmmgen.FMM(order=6, backend=backend, target=target, accurate=target == "vulkan",
                          domain=fmmgen.Space(period=(2.1, 2.2)))
    periodic = [repeated.build(film, tree=tree)(q) for tree in ("kd", "octree")]
    assert max(map(error, *periodic)) < 5e-5
    plane = fmmgen.FMM(order=6, backend=backend, target=target, domain=fmmgen.Plane(), accurate=target == "vulkan")
    tree = plane.build(film[:, :2], tree="kd")
    q = rng.normal(size=len(film))
    assert max(map(error, tree(q), tree(q, method="direct"))) < 3e-5


@pytest.mark.parametrize("tree", ["octree", "kd"])
@pytest.mark.parametrize("backend, target", TARGETS)
def test_update(backend, target, tree):
    if tree == "kd" and backend in ("kernel-independent", "interpolation"):
        pytest.skip("needs an octree")
    status = fmmgen.available_targets()[target]
    if not status:
        pytest.skip(status.detail)
    rng = np.random.default_rng(8)
    x, y, v = rng.uniform(-1, 1, (4000, 3)), rng.uniform(-1, 1, (300, 3)), rng.normal(size=(4000, 3))
    q, p = rng.normal(size=4000), rng.normal(size=(500, 3))
    fmm = fmmgen.FMM(order=6, backend=backend, target=target)
    limit = 1e-3 if backend == "interpolation" else 1e-4
    trees = [fmm.build(x, tree=tree), fmm.build(charges=x, dipoles=x[:500], targets=y, tree=tree)]
    s = [dict(charges=q), dict(charges=q, dipoles=p)]
    kept = []
    for step in (0.0, 1e-4, 1e-3, 0.3):   # the last one is much larger than a cell
        x = x + step * v + [3 * step, 0, 0]
        y = y + [3 * step, 0, 0]
        kept.append(trees[0].update(x))
        trees[1].update(charges=x, dipoles=x[:500], targets=y)
        for t, new, sources in zip(trees, (fmm.build(x, tree=tree), fmm.build(
                charges=x, dipoles=x[:500], targets=y, tree=tree)), s):
            for method in ("fmm", "direct"):
                for got, want in zip(t(**sources, method=method), new(**sources, method="direct")):
                    assert error(got, want) < (limit if method == "fmm" else 1e-12)
    own = backend in ("kernel-independent", "interpolation")
    assert kept == ([False] * 4 if own else [True, True, True, False])
    for wrong in (dict(positions=x[1:]), dict(positions=x, targets=y), dict(charges=x)):
        with pytest.raises(ValueError):
            trees[0].update(**wrong)
    if tree == "octree" and not own:
        with pytest.raises(ValueError, match="any one position"):
            trees[0].update(np.where(np.arange(4000)[:, None] < 200, 5.0, x))
        assert error(trees[0](q)[1], fmm.build(x)(q)[1]) < 1e-5


def test_update_of_periodic_copies():
    x = points(n=500)
    fmm, q = fmmgen.FMM(order=6, domain=fmmgen.Space(period=(4.0, 4.0), copies=(3, 3))), sources(n=500)
    tree = fmm.build(x)
    assert not tree.update(x[::-1])
    assert error(tree(q)[1], fmm.build(x[::-1])(q)[1]) < 1e-12


def test_kd_tree_options():
    x = points()
    with pytest.raises(ValueError, match="'kd'"):
        fmmgen.FMM(order=4).build(x, tree="bvh")
    with pytest.raises(ValueError, match="at least 2"):
        fmmgen.FMM(order=4).build(x, tree="kd", ncrit=1)
    with pytest.raises(ValueError, match="needs an octree"):
        fmmgen.FMM(order=4, backend="interpolation").build(x, tree="kd")


def test_default_tree_fits_the_points():
    x, q = points() * (1, 1, 0.01), sources()
    for backend, tree in (("cartesian", "kd"), ("interpolation", "octree")):
        fmm = fmmgen.FMM(order=4, backend=backend)
        for got, want in zip(fmm(x, q), fmm(x, q, tree=tree)):
            np.testing.assert_array_equal(got, want)


@pytest.mark.parametrize("tree", ["octree", "kd"])
def test_vulkan_makes_room_for_long_lists(tree):
    # With so small an angle a cell has far more interactions than the first guess, which a new process starts from.
    status = fmmgen.available_targets()["vulkan"]
    if not status:
        pytest.skip(status.detail)
    x, q = points(n=20000), sources(n=20000)
    cpu, gpu = (fmmgen.FMM(order=2, target=target).build(x, tree=tree, theta=0.12, ncrit=8)(q)
                for target in ("cpu", "vulkan"))
    for got, want in zip(gpu, cpu):
        assert np.linalg.norm(got - want) < 1e-5 * np.linalg.norm(want)


def test_bad_input_is_rejected():
    fmm = fmmgen.FMM(order=4)
    for bad in (points(2), np.full((3, 3), np.nan), np.empty((0, 3))):
        with pytest.raises(ValueError):
            fmm.build(bad)
    with pytest.raises(ValueError, match="any one position"):
        fmm.build(np.zeros((100, 3)), tree="octree")
    with pytest.raises(ValueError, match="sources must have shape"):
        fmm(points(), sources(3, N - 1))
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


def test_versioned_compilers_are_tried_newest_first(tmp_path, monkeypatch):
    first, second = tmp_path / "first", tmp_path / "second"
    for directory, names in ((first, ["g++", "g++-8", "g++-9", "g++-100", "g++-13-old"]),
                             (second, ["g++-9", "g++-21", "x86_64-linux-gnu-g++-14"])):
        directory.mkdir()
        for name in names:
            (directory / name).touch()
    monkeypatch.setenv("PATH", os.pathsep.join([str(first), str(tmp_path / "missing"), str(second)]))
    assert runtime._versioned_gxx() == ["g++-100", "g++-21", "g++-9"]
