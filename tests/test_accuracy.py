"""Error statistics, and comparing settings."""
import numpy as np
import pytest

import fmmgen
from fmmgen.accuracy import Errors

if not fmmgen.available_targets()["cpu"]:
    pytest.skip(fmmgen.available_targets()["cpu"].detail, allow_module_level=True)

N = 3000


@pytest.fixture(scope="module")
def system():
    rng = np.random.default_rng(0)
    return rng.uniform(-1, 1, (N, 3)), rng.uniform(-1, 1, N), rng.uniform(-1, 1, (N, 3))


def test_statistics():
    exact = np.array([[3.0, 4.0], [0.0, 0.0], [0.0, 1.0]])
    e = Errors.between(exact + [[0.5, 0.0], [0.0, 0.1], [0.0, 0.0]], exact)
    rms = np.sqrt(26 / 3)
    assert e.points == 3
    np.testing.assert_allclose((e.whole, e.mean, e.median, e.max, e.worst),
                               (np.sqrt(0.26 / 3) / rms, 0.05, 0.05, 0.1, 0.5 / rms))
    with pytest.raises(ValueError, match="all 0"):
        Errors.between(exact, 0 * exact)


@pytest.mark.parametrize("backend", ["cartesian", "spherical", "kernel-independent", "interpolation"])
def test_errors_of_all_points(system, backend):
    x, q, _ = system
    tree = fmmgen.FMM(4, backend=backend).build(x)
    phi, field = tree(q)
    phi0, field0 = tree(q, method="direct")
    got = tree.errors(q, samples=None)
    assert got["potential"].points == got["field"].points == N
    np.testing.assert_allclose(got["potential"].whole, np.linalg.norm(phi - phi0) / np.linalg.norm(phi0), rtol=1e-6)
    each = np.linalg.norm(field - field0, axis=1) / np.linalg.norm(field0, axis=1)
    np.testing.assert_allclose((got["field"].mean, got["field"].max), (each.mean(), each.max()), rtol=1e-6)


def test_errors_of_a_sample(system):
    x, _, p = system
    tree = fmmgen.FMM(4, source_order=1, potential=False).build(x)
    assert tree.errors(p, method="direct", samples=100)["field"].max < 1e-10
    some, every = (tree.errors(p, samples=n)["field"] for n in (1000, None))
    assert some.points == 1000 and every.mean / 2 < some.mean < 2 * every.mean and some.max <= every.max * (1 + 1e-9)
    with pytest.raises(ValueError, match="samples"):
        tree.errors(p, samples=0)


def test_errors_with_targets_and_copies(system):
    x, q, _ = system
    tree = fmmgen.FMM(6, domain=fmmgen.Space(period=(2.2, 2.2))).build(
        x * (1, 1, 0.1), targets=x[:300] * (1, 1, 0.1) + (0, 0, 0.01))
    e = tree.errors(q - q.mean())["field"]
    assert e.points == 300 and e.whole < 1e-3


def test_compare(system):
    x, q, _ = system
    table = fmmgen.compare(x, q, order=[2, 5], theta=[0.8, 0.4], samples=None, repeats=1)
    assert [r.settings for r in table] == [dict(order=p, theta=t) for p in (2, 5) for t in (0.8, 0.4)]
    whole = [r.errors["field"].whole for r in table]
    assert whole[0] > whole[1] > whole[3] and whole[0] > whole[2] > whole[3]
    assert all(r.build > 0 and r.solve > 0 for r in table)
    want = fmmgen.FMM(5).build(x, theta=0.4).errors(q, samples=None)
    np.testing.assert_allclose(whole[3], want["field"].whole, rtol=1e-6)
    lines = str(table).splitlines()
    assert len(lines) == 5 and lines[0].split()[:4] == ["order", "theta", "build", "solve"]


def test_compare_says_what_does_not_exist(system):
    x, q, _ = system
    table = fmmgen.compare(x, q, order=3, theta=0.3, backend=["cartesian", "interpolation"], repeats=1)
    assert table[0].errors and "opening angle" in table[1].problem and "opening angle" in str(table)
    with pytest.raises(ValueError, match="sources must have shape"):
        fmmgen.compare(x, q[:5], order=[2, 3])
