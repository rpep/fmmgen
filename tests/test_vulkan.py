"""The 'vulkan' target: shaders from the same expressions as the CPU operators.

The generation tests run anywhere. The end-to-end ones build the example with VULKAN=1 and compare
--gpu with the CPU solver, and are skipped without glslc, the Vulkan loader and a working device.
Set FMMGEN_REQUIRE_VULKAN to fail instead of skipping.
"""
import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

import fmmgen
from fmmgen.kernel import Kernel, yukawa

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"
UNKNOWN = Kernel.radial(sp.besselj(0, sp.Symbol("r", positive=True)), sp.Symbol("r", positive=True))
OPTIONS = dict(CSE=True, minpow=11, harmonic_derivs=True, language="c++")


def generate(d, order=4, **kw):
    fmmgen.generate_code(order, "operators", src_dir=str(d), include_dir=str(d), **{**OPTIONS, **kw})


def test_cpu_output_is_unchanged_by_the_vulkan_target(tmp_path):
    for name, targets in (("a", ("cpu",)), ("b", ("cpu", "vulkan"))):
        (tmp_path / name).mkdir()
        generate(tmp_path / name, compress=True, planar=True, targets=targets)
    a, b = ({f.name: f.read_text() for f in (tmp_path / d).iterdir()} for d in "ab")
    assert set(a) == {"operators.h", "operators.cpp"}
    assert a == {k: b[k] for k in a}
    shaders = {f"operators_M2L{v}_{p}.comp" for v in ("", "c", "xy") for p in (1, 2, 3)}
    shaders |= {f"operators_P2P{v}.comp" for v in ("", "xy", "_accurate", "xy_accurate")}
    assert set(b) - set(a) == shaders | {"operators_vulkan.h"}


def test_shaders_do_not_depend_on_jobs_or_cache(tmp_path):
    out = []
    for i, kw in enumerate((dict(cache_dir=None), dict(jobs=2, cache_dir=None), dict(cache_dir=str(tmp_path / "c")),
                            dict(cache_dir=str(tmp_path / "c")))):
        d = tmp_path / str(i)
        d.mkdir()
        generate(d, targets=("cpu", "vulkan"), **kw)
        out.append({f.name: f.read_text() for f in d.iterdir()})
    assert out[0] == out[1] == out[2] == out[3]


def test_shaders_have_no_pow_or_large_integers(tmp_path):
    # pow() of a negative base is undefined in GLSL, and integer literals stop at 2^31.
    generate(tmp_path, order=7, targets=("cpu", "vulkan"))
    text = (tmp_path / "operators_M2L_6.comp").read_text()
    body = text[text.index("void M2L("):text.index("void main")]
    assert "pow(" not in body and "double" not in text
    assert not re.search(r"(?<![\w.\[])\d+(?![\w.\]])", body)


def test_stale_shaders_are_removed(tmp_path):
    generate(tmp_path, order=5, targets=("cpu", "vulkan"))
    (tmp_path / "operators_mine.comp").write_text("")
    generate(tmp_path, order=3, targets=("cpu", "vulkan"))
    assert not (tmp_path / "operators_M2L_4.comp").exists()
    assert (tmp_path / "operators_mine.comp").exists()


@pytest.mark.parametrize("kw, error", [
    (dict(targets=("cpu", "metal")), ValueError),
    (dict(targets=("cpu", "cuda")), ValueError),
    (dict(targets="vulkan"), ValueError),
    (dict(targets=("cpu", "vulkan"), language="fortran"), NotImplementedError),
    (dict(targets=("cpu", "vulkan"), kernel=yukawa(1.0, dim=1)), NotImplementedError),
    (dict(targets=("cpu", "vulkan"), kernel=UNKNOWN), NotImplementedError),
])
def test_unsupported_requests_write_nothing(tmp_path, kw, error):
    with pytest.raises(error):
        generate(tmp_path, **kw)
    assert not list(tmp_path.iterdir())


def test_manifest_lists_the_shaders(tmp_path):
    x, y, z = sp.symbols("x y z")
    man = fmmgen.generate(Kernel(1 / sp.sqrt(x**2 + y**2 + z**2), (x, y, z)), 2, "ops", language="c++",
                          compress=True, targets=("cpu", "vulkan"), src_dir=str(tmp_path), include_dir=str(tmp_path))
    assert man.options["targets"] == ["cpu", "vulkan"]
    assert set(man.files) == {f.name for f in tmp_path.iterdir() if f.is_file()} - {"ops.json"}


# ---- end to end ----

def _require(ok, why):
    if not ok:
        if os.environ.get("FMMGEN_REQUIRE_VULKAN"):
            pytest.fail(why)
        pytest.skip(why)


def _build(d, **kw):
    _require(shutil.which("glslc"), "glslc not found")
    for f in EXAMPLES.iterdir():
        if f.suffix in (".cpp", ".hpp", ".hxx") and not f.name.startswith("operators") or f.name == "Makefile":
            shutil.copy(f, d)
    (d / "vulkan").mkdir()
    for f in [*(EXAMPLES / "vulkan").glob("*.?pp"), EXAMPLES / "vulkan" / "search.comp"]:
        shutil.copy(f, d / "vulkan")
    generate(d, targets=("cpu", "vulkan"), **kw)
    cxx = os.environ.get("CXX", "g++")
    r = subprocess.run(["make", "-j4", "VULKAN=1", f"CXX={cxx}"], cwd=d, capture_output=True, text=True)
    _require(r.returncode == 0, "the Vulkan example does not build: " + r.stderr[-2000:])
    r = subprocess.run(["./main", "--gpu", "--nodirect", "--nparticles=100"], cwd=d, capture_output=True, text=True)
    _require(r.returncode == 0, "no working Vulkan device: " + r.stderr[-500:])
    return d


@pytest.fixture(scope="module")
def charges(tmp_path_factory):
    return _build(tmp_path_factory.mktemp("charges"), order=6, compress=True, planar=True)


@pytest.fixture(scope="module")
def dipoles(tmp_path_factory):
    return _build(tmp_path_factory.mktemp("dipoles"), order=5, source_order=1, potential=False,
                  compress=True, planar=True)


@pytest.fixture(scope="module")
def quadrupoles(tmp_path_factory):
    return _build(tmp_path_factory.mktemp("quadrupoles"), order=5, source_order=2, field=False, planar=True)


def errors(d, columns, *args, gpu=("--gpu",)):
    """{order: relative L2 error} against direct summation, for the CPU and the GPU."""
    out = []
    for i, extra in enumerate(([], gpu)):
        label = f"r{i}"
        subprocess.run(["./main", f"--label={label}", *args, *extra], cwd=d, check=True, capture_output=True)
        errs = {}
        for f in d.glob(f"field_p_*_label_{label}.txt"):
            a = np.genfromtxt(f, delimiter=",")[:, :-1]
            exact, approx = a[:, 0::2][:, columns], a[:, 1::2][:, columns]
            errs[int(f.name.split("_")[2])] = np.linalg.norm(approx - exact) / np.linalg.norm(exact)
            f.unlink()
        out.append(errs)
    assert out[0] and set(out[0]) == set(out[1])
    return out


def assert_matches(cpu, gpu, floor):
    for p in cpu:
        assert gpu[p] < 1.1 * cpu[p] + floor, (p, cpu, gpu)


VARIANTS = pytest.mark.parametrize("args", [[], ["--compress=1"], ["--dim=2"]], ids=["full", "compressed", "planar"])


@VARIANTS
def test_charges(charges, args):
    for columns in ([0], [1, 2, 3]):
        assert_matches(*errors(charges, columns, "--nparticles=4000", *args), floor=3e-5)


@VARIANTS
def test_dipole_field(dipoles, args):
    assert_matches(*errors(dipoles, [0, 1, 2], "--nparticles=4000", *args), floor=1e-4)


@pytest.mark.parametrize("args", [[], ["--dim=2"]], ids=["full", "planar"])
def test_quadrupole_potential(quadrupoles, args):
    assert_matches(*errors(quadrupoles, [0], "--nparticles=4000", *args), floor=1e-4)


def test_deep_tree_with_tiny_units(charges):
    """Clusters 1e-4 wide in a box 1e-9 m across, with 1e-24 sources: out of range for a float unscaled."""
    rng = np.random.default_rng(0)
    r = rng.uniform(-1, 1, (3000, 3))
    r[:2000] = r[rng.integers(0, 4, 2000)] + 1e-4 * rng.uniform(-1, 1, (2000, 3))
    np.savetxt(charges / "clustered.csv", np.column_stack([r * 1e-9, rng.uniform(-1, 1, 3000) * 1e-24]),
               delimiter=",", fmt="%.17g")
    for columns in ([0], [1, 2, 3]):
        cpu, gpu = errors(charges, columns, "--input=clustered.csv", "--ncrit=16")
        assert np.isfinite(list(gpu.values())).all()
        assert_matches(cpu, gpu, floor=1e-4)


ACCURATE = ("--gpu", "--accurate")


@pytest.mark.parametrize("args", [["--compress=1"], ["--dim=2"]], ids=["compressed", "planar"])
def test_accurate_field(charges, args):
    args = ["--nparticles=4000", *args]
    cpu, gpu = errors(charges, [1, 2, 3], *args, gpu=ACCURATE)
    assert_matches(cpu, gpu, floor=5e-7)
    assert gpu[5] < errors(charges, [1, 2, 3], *args)[1][5]


def test_accurate_dipoles_and_quadrupoles(dipoles, quadrupoles):
    assert_matches(*errors(dipoles, [0, 1, 2], "--nparticles=4000", gpu=ACCURATE), floor=1e-6)
    assert_matches(*errors(quadrupoles, [0], "--nparticles=4000", gpu=ACCURATE), floor=1e-6)
