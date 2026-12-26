"""The kernel-independent backend: which kernels qualify, what is generated, and results against direct sums.

The end-to-end tests are skipped without a C++ compiler, glslc and a Vulkan device. Set FMMGEN_REQUIRE_VULKAN to fail
instead.
"""
import os
import shutil
import subprocess

import numpy as np
import pytest
import sympy as sp

import fmmgen
from fmmgen.backend import get_backend, Problem
from fmmgen.kernel import Kernel, helmholtz, helmholtz_cos, helmholtz_sin, lennard_jones, power_law, yukawa
from fmmgen.kifmm import _C_MATH, SHADERS, decay_rate, helmholtz_constant, is_homogeneous

NAME = "kernel-independent"
KERNELS = {"laplace": None, "yukawa": yukawa(5.0), "helmholtz": helmholtz(5.0), "lossy": helmholtz(5 + 10j)}


def generate(d, kernel=power_law(1), orders=(4,), **kw):
    kw = {"language": "c++", **kw}
    return fmmgen.generate(kernel, max(orders), "ops", backend=NAME, orders=list(orders), src_dir=str(d),
                           **{"targets": "vulkan", **kw})


@pytest.mark.parametrize("kernel, c, decay", [
    (power_law(1), 0, 0), (yukawa(0.7), -0.49, 0.7), (helmholtz(3.0), 9, 0), (helmholtz_cos(3.0), 9, 0),
    (helmholtz(1 + 2j), (1 + 2j) ** 2, 2),
], ids=["laplace", "yukawa", "helmholtz", "cos", "lossy"])
def test_kernels_that_qualify(kernel, c, decay):
    assert helmholtz_constant(kernel) == pytest.approx(c)
    assert decay_rate(helmholtz_constant(kernel)) == pytest.approx(decay)
    assert is_homogeneous(kernel) == (c == 0)


@pytest.mark.parametrize("kernel, why", [
    (power_law(2), "satisfy"), (lennard_jones(), "satisfy"), (helmholtz_sin(1.0), "singular"),
    (yukawa(-1.0), "grow"), (helmholtz(1 - 1j), "grow"),
    (Kernel(1 / sp.sqrt(sp.Symbol("x")**2 + sp.Symbol("y")**2)), "three-dimensional"),
])
def test_kernels_that_do_not(tmp_path, kernel, why):
    ok, reason = get_backend(NAME).supports(Problem(kernel))
    assert not ok and why in reason
    with pytest.raises(ValueError, match=why):
        generate(tmp_path, kernel)
    assert not list(tmp_path.iterdir())


def test_complex_kernels_are_refused_by_the_cartesian_backend(tmp_path):
    with pytest.raises(ValueError, match="complex"):
        fmmgen.generate(helmholtz(1.0), 3, "ops", src_dir=str(tmp_path))
    with pytest.raises(ValueError, match="complex"):
        fmmgen.FMM(order=3, kernel=helmholtz(1.0))


@pytest.mark.parametrize("kw, error", [
    (dict(orders=(1, 4)), ValueError), (dict(orders=(11,)), ValueError),
    (dict(orders=(17,), targets="cpu"), ValueError), (dict(compress=True), ValueError),
    (dict(prefix="a_"), NotImplementedError), (dict(language="fortran"), NotImplementedError),
    (dict(targets="cuda"), ValueError), (dict(nchannels=2), ValueError),
])
def test_unsupported_requests_write_nothing(tmp_path, kw, error):
    with pytest.raises(error):
        generate(tmp_path, **kw)
    assert not list(tmp_path.iterdir())


def test_manifest_and_stale_shaders(tmp_path):
    generate(tmp_path, orders=(3,))
    man = generate(tmp_path, helmholtz(2.0), orders=(4, 5))
    assert man.tiers == ["pass"] and man.functions == []
    assert man.layouts[4] == {"multipole": 112, "local": 112, "source": 2, "output": 8}
    assert {f.name for f in tmp_path.iterdir()} == set(man.files) | {"ops.json"}
    assert f"ops_KI_{SHADERS['to_surface']}_5.comp" in man.files
    # sin and cos of Vulkan are too inaccurate, and pow() of a negative base is undefined.
    kernel = (tmp_path / "ops_KI_P2P.comp").read_text().split("VALUE kernelValue")[1]
    assert not any(f in kernel for f in ("sin(", "cos(", "pow("))


def test_multipole_layout(tmp_path):
    man = generate(tmp_path, helmholtz(2.0), source_order=2, targets=("cpu", "vulkan"))
    assert man.layouts[4]["source"] == 12 and man.source_order == 2
    assert "NUMBERS = 12u" in (tmp_path / "ops_KI_P2P.comp").read_text()
    assert "FMMGEN_KIFMM_SOURCES 6 " in (tmp_path / "ops_kifmm.h").read_text()


def test_the_cpu_needs_no_shaders(tmp_path):
    man = generate(tmp_path, yukawa(1.0), targets="cpu")
    assert man.files == ["ops_kifmm.h"] and man.dependencies == ["eigen"]
    assert "spirv" not in (tmp_path / "ops_kifmm.h").read_text()
    assert set(generate(tmp_path, targets=("cpu", "vulkan")).files) == {
        f.name for f in tmp_path.iterdir()} - {"ops.json"}


@pytest.mark.parametrize("order", range(2, 11))
def test_shared_memory_fits_what_vulkan_guarantees(order):
    surface = 6 * (order - 1) ** 2 + 2
    forward, product = 8 * 3 * order**2, 8 * 27 * 27
    inverse = 8 * 3 * order**2 + 8 * surface   # one plane at a time, with complex numbers
    assert max(forward, product, inverse) <= 16384


@pytest.mark.skipif(not shutil.which("cc"), reason="no C compiler")
@pytest.mark.parametrize("name", ["yukawa", "lossy"])
def test_generated_c_kernel(tmp_path, name):
    kernel = KERNELS[name]
    generate(tmp_path, kernel, targets="cpu")
    (tmp_path / "a.c").write_text(
        '#include "ops_kifmm.h"\n#include <stdio.h>\n'
        "int main(void) { double v[2] = {0}, d[2] = {0}; fmmgen_kifmm_kernel(0.8, 0.5, v, d);\n"
        'printf("%.17g %.17g %.17g %.17g\\n", v[0], v[1], d[0], d[1]); return 0; }\n')
    subprocess.run(["cc", "a.c", "-o", "a", "-lm"], cwd=tmp_path, check=True)
    v = [float(t) for t in subprocess.run([str(tmp_path / "a")], capture_output=True, text=True).stdout.split()]
    R = sp.Symbol("R", positive=True)
    g = kernel.profile
    assert complex(*v[:2]) == pytest.approx(0.5 * complex(g.subs(R, 0.4)), rel=1e-13)
    assert complex(*v[2:]) == pytest.approx(-0.25 * complex(sp.diff(g, R).subs(R, 0.4)) / 0.8, rel=1e-13)


@pytest.mark.skipif(not shutil.which("cc"), reason="no C compiler")
def test_generated_exp_sin_and_cos(tmp_path):
    (tmp_path / "a.c").write_text("""#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
""" + _C_MATH + """
int main(void) {
  double e = 0, t = 0;
  for (double x = -700; x <= 1; x += 0.0137) e = fmax(e, fabs(fmmgen_exp(x) / exp(x) - 1));
  for (double x = -3000; x <= 3000; x += 0.0137)
    t = fmax(t, fmax(fabs(fmmgen_sin(x) - sin(x)), fabs(fmmgen_cos(x) - cos(x))));
  printf("%g %g %g\\n", e, t, fmmgen_exp(-1e5));
}
""")
    subprocess.run(["cc", "-O2", "a.c", "-o", "a", "-lm"], cwd=tmp_path, check=True)
    e, t, small = map(float, subprocess.run([str(tmp_path / "a")], capture_output=True, text=True).stdout.split())
    assert e < 1e-15 and t < 1e-15 and 0 <= small < 1e-300


# ----------------------------------------------------------------------------
# End to end
# ----------------------------------------------------------------------------
@pytest.fixture(scope="module", params=["cpu", "vulkan"])
def solver(tmp_path_factory, request):
    target = request.param
    status = fmmgen.available_targets()[target]
    if not status:
        if target == "vulkan" and os.environ.get("FMMGEN_REQUIRE_VULKAN"):
            pytest.fail(status.detail)
        pytest.skip(status.detail)
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("FMMGEN_CACHE_DIR", str(tmp_path_factory.mktemp("cache")))
        yield lambda name, order=6, **kw: fmmgen.FMM(order=order, kernel=KERNELS[name], target=target, backend=NAME,
                                                     **kw)


def points(shape, n=5000):
    x = np.random.default_rng(0).uniform(-1, 1, (n, 3))
    if shape == "sphere":
        return x / np.linalg.norm(x, axis=1)[:, None]
    return x**3 if shape == "cluster" else x


def charges(name, n=5000):
    q = np.random.default_rng(1).uniform(-1, 1, (2, n))
    return q[0] + 1j * q[1] if name in ("helmholtz", "lossy") else q[0]


def error(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


def numpy_sum(kernel, x, q, some):
    """Potential and field at x[some], independently of the generated code."""
    R = sp.Symbol("R", positive=True)
    g = sp.lambdify(R, kernel.profile, "numpy")
    dg = sp.lambdify(R, sp.diff(kernel.profile, R), "numpy")
    d = x[some, None] - x
    r = np.linalg.norm(d, axis=2)
    away = r > 0
    r[~away] = 1.0
    return (g(r) * away * q).sum(1), -((dg(r) / r * away * q)[..., None] * d).sum(1)


@pytest.mark.parametrize("name", KERNELS)
def test_accuracy(solver, name):
    fmm, q = solver(name), charges(name)
    for shape in ("cube", "sphere", "cluster"):
        x = points(shape)
        # Small leaves, for a deep tree, and ones larger than a surface, for the P2L and M2P stages.
        for ncrit in (20, 256):
            tree = fmm.build(x, ncrit=ncrit)
            exact = tree(q, method="direct")
            got = tree(q)
            assert error(got[0], exact[0]) < 2e-5 and error(got[1], exact[1]) < 2e-4, (shape, ncrit)
        some = np.arange(0, len(x), 100)
        for e, reference in zip(exact, numpy_sum(KERNELS[name] or power_law(1), x, q, some)):
            assert error(e[some], reference) < 1e-12


def test_error_falls_with_order(solver):
    x, q = points("cube"), charges("laplace")
    errors = []
    for order in (3, 5):
        tree = solver("laplace", order).build(x, ncrit=20)
        errors.append(error(tree(q)[0], tree(q, method="direct")[0]))
    assert errors[1] < errors[0] / 10


def test_units_scaling_and_reuse(solver):
    # A domain of any size and place, and charges of any size.
    x, q = points("cube"), charges("yukawa")
    fmm = solver("yukawa")
    laplace = solver("laplace")
    base = laplace.build(x)
    phi, field = base(q)
    tiny = laplace.build(x * 1e-9 + 1e-7)(q * 1e-20)
    assert error(tiny[0] * 1e11, phi) < 1e-5 and error(tiny[1] * 1e2, field) < 1e-4
    assert np.array_equal(base(q)[0], phi)
    assert not base(0 * q)[0].any()
    # With a long decay length, Yukawa on a small domain is Laplace.
    small = fmm.build(x * 1e-6)(q)
    assert error(small[0] * 1e-6, phi) < 2e-5
    # And with a short one, only the nearest particles act.
    tree = fmm.build(x * 100, ncrit=20)
    assert error(tree(q)[0], tree(q, method="direct")[0]) < 2e-5


def test_coincident_and_few_particles(solver):
    fmm = solver("laplace")
    x = np.zeros((300, 3))
    x[-1] = 1.0
    phi, field = fmm.build(x, ncrit=10)(np.ones(300))   # coincident particles do not act on each other
    assert phi[-1] == pytest.approx(299 / 3**0.5, rel=2e-5) and phi[0] == pytest.approx(1 / 3**0.5, rel=2e-5)
    assert np.isfinite(field).all()
    assert not fmm(np.zeros((1, 3)), np.ones(1))[0].any()


def test_options_of_fmm(solver):
    x, q = points("cube", 500), charges("laplace", 500)
    fmm = solver("laplace")
    rounding = 1e-13 if fmm.target == "cpu" else 1e-5   # other code, which rounds differently
    for k, options in enumerate((dict(field=False), dict(potential=False))):
        only = solver("laplace", **options)(x, q)
        np.testing.assert_allclose(only, fmm(x, q)[k], rtol=0, atol=rounding * np.abs(only).max())
    with pytest.raises(ValueError, match="opening angle"):
        fmm.build(x, theta=0.5)
    with pytest.raises(ValueError, match="Barnes-Hut"):
        fmm.build(x)(q, method="barnes-hut")
    with pytest.raises(ValueError, match="dim=3"):
        solver("laplace", dim=2)


def test_double_precision_on_the_cpu(solver):
    if solver("laplace").target != "cpu":
        pytest.skip("the GPU works in single precision")
    for name in ("laplace", "lossy"):
        tree = solver(name, 10).build(points("cluster", 4000))
        q = charges(name, 4000)
        for got, exact in zip(tree(q), tree(q, method="direct")):
            assert error(got, exact) < 3e-8


# ----------------------------------------------------------------------------
# Dipoles and higher multipoles
# ----------------------------------------------------------------------------

def moments(name, fmm, n):
    q = np.random.default_rng(1).uniform(-1, 1, (n, fmm.source_size))
    return q * (1 + 0.5j) if name == "helmholtz" else q


@pytest.mark.parametrize("name, source_order", [("laplace", 1), ("laplace", 3), ("yukawa", 2), ("helmholtz", 1)])
def test_multipoles(solver, name, source_order):
    fmm = solver(name, source_order=source_order)
    for shape, tolerance in (("cube", 5e-5), ("cluster", 5e-4)):
        x = points(shape, 4000)
        q = moments(name, fmm, len(x))
        tree = fmm.build(x, ncrit=40)
        for got, exact in zip(tree(q), tree(q, method="direct")):
            assert error(got, exact) < tolerance


@pytest.mark.parametrize("name, source_order", [("laplace", 3), ("yukawa", 1), ("yukawa", 2)])
def test_multipoles_mean_the_same_as_in_the_cartesian_backend(solver, name, source_order):
    x = points("cube", 300)
    fmm = solver(name, source_order=source_order)
    q = moments(name, fmm, len(x))
    other = fmmgen.FMM(order=source_order + 1, kernel=KERNELS[name], source_order=source_order)
    for a, b in zip(fmm.build(x)(q, method="direct"), other.build(x)(q, method="direct")):
        assert error(a, b) < 1e-12


def test_a_helmholtz_dipole_is_a_pair_of_charges(solver):
    x, h = points("cube", 40), 1e-4
    fmm = solver("helmholtz", source_order=1)
    p = moments("helmholtz", fmm, len(x))
    # A source multiplies the derivative with respect to the target, so to minus its own position.
    pairs = [x] + [x + sign * h * np.eye(3)[d] for d in range(3) for sign in (-1, 1)]
    q = np.concatenate([np.zeros(len(x))] + [-sign * p[:, d] / (2 * h) for d in range(3) for sign in (-1, 1)])
    potential, field = solver("helmholtz").build(np.concatenate(pairs))(q, method="direct")
    # Each dipole's own charges act at its position too: leave them out.
    own = np.zeros((len(x), 4), dtype=complex)
    for i in range(len(x)):
        mine = np.arange(7) * len(x) + i
        a, b = solver("helmholtz").build(np.concatenate(pairs)[mine])(q[mine], method="direct")
        own[i] = a[0], *b[0]
    a, b = fmm.build(x)(p, method="direct")
    assert error(potential[:len(x)] - own[:, 0], a) < 1e-4
    assert error(field[:len(x)] - own[:, 1:], b) < 1e-4


@pytest.mark.parametrize("scale", [1e-9, 1e6])
def test_multipoles_in_any_unit(solver, scale):
    x = points("cube", 3000)
    fmm = solver("laplace", source_order=2)
    q = moments("laplace", fmm, len(x))
    a, b = fmm.build(x, ncrit=40)(q), fmm.build(scale * x, ncrit=40)(1e-20 * q)
    for one, other, power in zip(a, b, (3, 4)):
        assert error(1e20 * scale**power * other, one) < 1e-5


def test_close_multipoles_do_not_overflow(solver):
    x = np.array([[0.0, 0, 0], [1e-6, 0, 0], [1, 1, 1], [-1, -1, -1]])
    fmm = solver("laplace", source_order=2)
    q = moments("laplace", fmm, len(x))
    tree = fmm.build(x)
    for got, exact in zip(tree(q), tree(q, method="direct")):
        assert np.isfinite(got).all() and error(got, exact) < 1e-3
