"""What each target does with the kernels and options of the Cartesian and spherical backends."""
import os
import re
import shutil
import subprocess

import numpy as np
import pytest
import sympy as sp

import fmmgen
from fmmgen.kernel import (Kernel, ewald_real, gaussian_screened_coulomb, helmholtz_cos, lennard_jones, morse,
                           power_law, softened_power, yukawa)

X, Y, Z = sp.symbols("x y z")
ORDER = 4
DOMAINS = {2: fmmgen.Plane(), 3: fmmgen.Space()}
IDS = ["plain", "variants", "float", "yukawa", "jobs"]


def error(a, b):
    return np.linalg.norm(a - b) / np.linalg.norm(b)


# ---- CUDA functions ----

@pytest.mark.parametrize("kw", [dict(), dict(compress=True, planar=True), dict(source_order=1, precision="float"),
                                dict(kernel=yukawa(1.0)), dict(jobs=2)], ids=IDS)
def test_cuda_functions_are_the_cpu_ones(tmp_path, kw):
    text = {}
    for target in ("cpu", "cuda"):
        d = tmp_path / target
        d.mkdir()
        # One cache for both: it must tell them apart.
        cache = {} if "kernel" in kw else dict(cache_dir=str(tmp_path / "cache"))
        fmmgen.generate_code(4, "operators", language="c++", targets=target, src_dir=str(d), include_dir=str(d),
                             **cache, **kw)
        text[target] = {f.name: f.read_text() for f in d.iterdir()}
    assert {k: v.replace("__device__ ", "") for k, v in text["cuda"].items()} == text["cpu"]
    for body in text["cuda"].values():
        assert not re.search(r"(?m)^(?!__device__ ).*\bvoid \w+\(", body)


@pytest.mark.parametrize("kw, error", [(dict(language="fortran"), NotImplementedError),
                                       (dict(cython=True), NotImplementedError)])
def test_cuda_restrictions(tmp_path, kw, error):
    with pytest.raises(error):
        fmmgen.generate_code(3, "operators", targets="cuda", src_dir=str(tmp_path), include_dir=str(tmp_path), **kw)


@pytest.fixture(scope="module", autouse=True)
def cache(tmp_path_factory):
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("FMMGEN_CACHE_DIR", str(tmp_path_factory.mktemp("cache")))
        yield


def need(target):
    status = fmmgen.available_targets()[target]
    if not status:
        if target == "vulkan" and os.environ.get("FMMGEN_REQUIRE_VULKAN"):
            pytest.fail(status.detail)
        pytest.skip(status.detail)


def lattice(n=11):
    x = np.stack(np.meshgrid(*[np.linspace(-1, 1, n)] * 3), axis=-1).reshape(-1, 3)
    return x + np.random.default_rng(0).uniform(-0.03, 0.03, x.shape)


@pytest.mark.parametrize("target", ["vulkan"])
@pytest.mark.parametrize("unit, epsilon", [(1e-9, 1e-21), (1e3, 1e25)])
def test_lennard_jones_in_any_unit(target, unit, epsilon):
    # sigma^12 is a fraction whose numerator or denominator no integer type, nor always a double, can hold.
    need(target)
    sigma = 0.1 * unit
    x = lattice(8) * unit
    q = np.random.default_rng(1).uniform(-1, 1, len(x))
    r = np.linalg.norm(x[:, None] - x, axis=2) + np.diag(np.full(len(x), np.inf))
    exact = (4 * epsilon * ((sigma / r) ** 12 - (sigma / r) ** 6)) @ q
    tree = fmmgen.FMM(order=ORDER, kernel=lennard_jones(epsilon, sigma), target=target).build(x, ncrit=20)
    assert error(tree(q, method="direct")[0], exact) < 1e-12
    assert error(tree(q)[0], exact) < 1e-4


# ---- any kernel on a GPU ----

KERNELS = {
    "yukawa": yukawa(5.0), "dipoles": yukawa(2.0), "plane": yukawa(5.0), "lennard-jones": lennard_jones(1e-2, 0.1),
    "erf": gaussian_screened_coulomb(3.0), "erfc": ewald_real(2.0), "cos": helmholtz_cos(3.0),
    "softened": softened_power(0.1), "morse": morse(1.0, 2.0, 1.0), "fractional": power_law(sp.Rational(5, 2)),
    "anisotropic": Kernel(1 / sp.sqrt(X**2 + 2 * Y**2 + 3 * Z**2), (X, Y, Z)),
}


@pytest.mark.parametrize("name", KERNELS)
def test_gpu_matches_cpu(name):
    need("vulkan")
    dim = 2 if name == "plane" else 3
    kw = dict(order=ORDER, kernel=KERNELS[name], source_order=int(name == "dipoles"), domain=DOMAINS[dim])
    cpu, gpu = fmmgen.FMM(**kw), fmmgen.FMM(target="vulkan", accurate=True, **kw)
    x = lattice()[:, :dim]
    q = np.random.default_rng(1).uniform(-1, 1, (len(x), cpu.source_size))
    a, b = cpu.build(x, ncrit=20), gpu.build(x, ncrit=20)
    exact, on_cpu, on_gpu = a(q, method="direct"), a(q), b(q)
    for e, c, g in zip(exact, on_cpu, on_gpu):
        assert error(c, e) < 2e-2
        assert error(g, c) < 3e-6


@pytest.mark.skipif(not shutil.which("glslc"), reason="glslc not found")
def test_shader_functions_compile_with_every_kernel_function(tmp_path):
    r = sp.Symbol("r", positive=True)
    g = sp.erf(r) + sp.erfc(r) + sp.sin(r) + sp.cos(r) + sp.tanh(r) + sp.log(r) + sp.pi * r
    fmmgen.generate(Kernel.radial(g + sp.Piecewise((r, r >= 2), (r**2 / 2, True)), r), 2, "ops", language="c++",
                    targets=("cpu", "vulkan"), src_dir=str(tmp_path), include_dir=str(tmp_path))
    for f in tmp_path.glob("*.comp"):
        subprocess.run(["glslc", "-O", str(f), "-o", "/dev/null"], check=True)


# ---- spherical harmonics from Python ----

@pytest.mark.parametrize("dim", [2, 3])
def test_spherical_backend(dim):
    need("cpu")
    x = np.random.default_rng(0).uniform(-1, 1, (3000, dim))
    q = np.random.default_rng(1).uniform(-1, 1, 3000)
    tree = fmmgen.FMM(order=10, domain=DOMAINS[dim], backend="spherical").build(x)
    exact = tree(q, method="direct")
    for got, e in zip(tree(q), exact):
        assert error(got, e) < 1e-8
    assert error(tree(q, method="barnes-hut")[0], exact[0]) < 1e-3
    assert error(fmmgen.FMM(order=3, domain=DOMAINS[dim]).build(x)(q, method="direct")[1], exact[1]) < 1e-12
    only = fmmgen.FMM(order=10, domain=DOMAINS[dim], backend="spherical", potential=False)(x, q)
    assert only.shape == (3000, 3)


def test_spherical_dipoles():
    need("cpu")
    x, p = np.random.default_rng(0).uniform(-1, 1, (3000, 3)), np.random.default_rng(1).normal(size=(3000, 3))
    tree = fmmgen.FMM(order=10, source_order=1, backend="spherical").build(x)
    exact = tree(p, method="direct")
    for got, e in zip(tree(p), exact):
        assert error(got, e) < 1e-8
    for got, e in zip(fmmgen.FMM(order=3, source_order=1).build(x)(p, method="direct"), exact):
        assert error(got, e) < 1e-12


@pytest.mark.parametrize("kw", [dict(kernel=yukawa(1.0)), dict(source_order=2)])
def test_spherical_restrictions(kw):
    with pytest.raises(ValueError, match="spherical"):
        fmmgen.FMM(order=4, backend="spherical", **kw)


def test_spherical_order_on_the_gpu():
    with pytest.raises(ValueError, match="at most 16"):
        fmmgen.FMM(order=17, backend="spherical", target="vulkan")


@pytest.mark.parametrize("domain", ["space", "plane"])
@pytest.mark.parametrize("source_order", [0, 1])
def test_spherical_on_the_gpu(source_order, domain):
    status = fmmgen.available_targets()["vulkan"]
    if not status:
        pytest.skip(status.detail)
    rng, flat = np.random.default_rng(2), domain == "plane"
    x = rng.uniform(-7, 7, (3000, 2 if flat else 3))   # not of size 1, for the powers of the scales to matter
    s = rng.uniform(-1, 1, (3000, 3) if source_order else 3000)
    kw = dict(order=8, domain=fmmgen.Plane() if flat else fmmgen.Space(), backend="spherical",
              source_order=source_order)
    tree = fmmgen.FMM(target="vulkan", accurate=True, gradient=True, **kw).build(x)
    exact = tree(s, method="direct")
    for got, e in zip(tree(s), exact):
        assert error(got, e) < 1e-5
    assert error(fmmgen.FMM(target="vulkan", field=False, accurate=True, **kw).build(x)(s), exact[0]) < 1e-5
    if flat and source_order:   # sources that lie in the plane have shaders of their own
        s = s[:, :2]
        tree = fmmgen.FMM(target="vulkan", accurate=True, **kw).build(x)
        for got, e in zip(tree(s), tree(s, method="direct")):
            assert error(got, e) < 1e-5
