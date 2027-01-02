"""Run the generated FMM from Python, on NumPy arrays.

    import fmmgen

    fmm = fmmgen.FMM(order=6)                    # generate and compile (cached)
    phi, field = fmm(positions, charges)         # potential and -grad(potential)

    tree = fmm.build(positions)                  # or build the tree once ...
    phi, field = tree(charges)                   # ... and solve many times

    fmm.build(positions, targets=points)         # evaluate elsewhere than at the particles
    fmmgen.FMM(order=6, domain=fmmgen.Plane())   # points in a plane, or repeated forever: see `fmmgen.domain`

    fmmgen.available_targets()                   # what this machine can run

The operators and the C++ tree code of examples/ are compiled with the C++
compiler found on this machine, the first time a combination of kernel, order
and options is used, so nothing is interpreted at run time. Libraries are
cached per user (see `cache_directory`).
"""
import copy
import ctypes
import functools
import hashlib
import os
import platform
import shlex
import shutil
import subprocess
import sys
import tempfile
import threading
import warnings
from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stdout
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import sympy as sp

from .accuracy import at, errors_of, pick
from .domain import Domain, Plane, Space
from .kernel import shell_indices
from .periodic import Lattice, _function, check_lattice
from .utils import output_size

__all__ = ["FMM", "Tree", "Target", "available_targets", "cache_directory"]

_PACKAGE = Path(__file__).resolve().parent
_SOURCES = ("tree.cpp", "calculate.cpp", "utils.cpp", "variant.cpp")
_HEADERS = ("tree.hpp", "calculate.hpp", "utils.hpp", "variant.hpp")
_VULKAN = ("vulkan/vulkan_fmm.cpp", "vulkan/vulkan_fmm.hpp", "vulkan/vulkan_context.hpp")
_KIFMM_HEADERS = ("kifmm/kifmm.hpp", "kifmm/kifmm_tree.hpp", "kifmm/kifmm_operators.hpp", "kifmm/vulkan_kifmm.hpp",
                  "kifmm/fft_factors.hpp", "kifmm/several.hpp", "kifmm/fft_m2l.hpp", "kifmm/interpolation.hpp",
                  "kifmm/vulkan_solver.hpp", "kifmm/vulkan_interpolation.hpp")
# Let the compiler vectorise loops over particles; unlike -ffast-math these change no results.
_VECTOR = ("-O3", "-fopenmp-simd", "-fno-math-errno", "-fno-trapping-math")
_METHODS = {"fmm": 0, "barnes-hut": 1, "direct": 2}

_VULKAN_PROBE = r"""
#include <vulkan/vulkan.h>
#include <cstdio>
#include <cstring>
#include <vector>
int main() {
  uint32_t n = 0;
  vkEnumerateInstanceExtensionProperties(nullptr, &n, nullptr);
  std::vector<VkExtensionProperties> ext(n);
  vkEnumerateInstanceExtensionProperties(nullptr, &n, ext.data());
  const char *name = "VK_KHR_portability_enumeration";
  VkApplicationInfo app{VK_STRUCTURE_TYPE_APPLICATION_INFO};
  app.apiVersion = VK_API_VERSION_1_1;
  VkInstanceCreateInfo info{VK_STRUCTURE_TYPE_INSTANCE_CREATE_INFO};
  info.pApplicationInfo = &app;
  for (auto &e : ext) if (!std::strcmp(e.extensionName, name)) {
    info.flags = VK_INSTANCE_CREATE_ENUMERATE_PORTABILITY_BIT_KHR;
    info.enabledExtensionCount = 1;
    info.ppEnabledExtensionNames = &name;
  }
  VkInstance instance;
  if (vkCreateInstance(&info, nullptr, &instance) != VK_SUCCESS) return 1;
  vkEnumeratePhysicalDevices(instance, &n, nullptr);
  std::vector<VkPhysicalDevice> devices(n);
  vkEnumeratePhysicalDevices(instance, &n, devices.data());
  for (auto d : devices) {
    VkPhysicalDeviceProperties p;
    vkGetPhysicalDeviceProperties(d, &p);
    std::puts(p.deviceName);
  }
  return n ? 0 : 1;
}
"""


@dataclass(frozen=True)
class Target:
    """Whether a target can be used here, and with what, or why not. True if it can."""

    available: bool
    detail: str

    def __bool__(self):
        return self.available


@dataclass(frozen=True)
class _Compiler:
    path: str
    flags: tuple
    link: tuple
    openmp: bool
    version: str

    def run(self, args, cwd):
        return subprocess.run([self.path, *map(str, args)], cwd=cwd, capture_output=True, text=True)


def cache_directory():
    """Where compiled libraries are kept: $FMMGEN_CACHE_DIR, or fmmgen/ in the user's cache directory."""
    if os.environ.get("FMMGEN_CACHE_DIR"):
        return Path(os.environ["FMMGEN_CACHE_DIR"])
    if sys.platform == "darwin":
        return Path.home() / "Library" / "Caches" / "fmmgen"
    return Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "fmmgen"


def _private_cache():
    """The cache directory, created if needed. Libraries in it are executed, so nobody else may write there."""
    d = cache_directory()
    d.mkdir(mode=0o700, parents=True, exist_ok=True)
    st = d.stat()
    if st.st_uid != os.getuid() or st.st_mode & 0o022:
        raise PermissionError(f"{d} must belong to you and not be writable by others: set FMMGEN_CACHE_DIR")
    return d


def _cpp(name):
    """A C++ source: in the package once installed, in examples/ in a source checkout."""
    for d in (_PACKAGE / "cpp", _PACKAGE.parent / "examples"):
        if (d / name).exists():
            return d / name
    raise FileNotFoundError(f"fmmgen's C++ source {name} is missing from this installation")


def _homebrew(*formulae):
    """Prefixes in which Homebrew puts these formulae, if it is installed."""
    roots = [Path(p) for p in ("/opt/homebrew", "/usr/local")] if sys.platform == "darwin" else []
    return [r / "opt" / f for f in formulae for r in roots if (r / "opt" / f).exists()]


@functools.lru_cache(maxsize=None)
def _find_compiler():
    """The first C++17 compiler that works, preferring one with OpenMP. None if there is none."""
    if sys.platform == "win32":
        return None
    chosen = shlex.split(os.environ.get("CXX", ""))
    names = chosen[:1] or [f"g++-{v}" for v in range(20, 8, -1)] + ["g++", "clang++", "c++"]
    paths = list(dict.fromkeys(p for p in map(shutil.which, names) if p))
    openmp = [(("-fopenmp",), ("-fopenmp",))]
    for prefix in _homebrew("libomp"):   # Apple's clang has OpenMP, but not the runtime
        openmp.append((("-Xpreprocessor", "-fopenmp", f"-I{prefix}/include"),
                       (f"-L{prefix}/lib", f"-Wl,-rpath,{prefix}/lib", "-lomp")))
    serial = [((f"-I{_cpp('serial/omp.h').parent}", "-Wno-unknown-pragmas"), ())]
    with tempfile.TemporaryDirectory() as tmp:
        test = Path(tmp) / "test.cpp"
        test.write_text("#include <omp.h>\n#include <vector>\nint main() { std::vector<int> v(1); if constexpr (true) "
                        "return omp_get_max_threads() < 1; }\n")
        for options, has_openmp in ((openmp, True), (serial, False)):
            for path in paths:
                for flags, link in options:
                    flags = ("-std=c++17", "-fPIC", *chosen[1:], *flags)
                    cc = _Compiler(path, flags, link, has_openmp, "")
                    if cc.run([*flags, test, "-o", "test", *link], tmp).returncode:
                        continue
                    if subprocess.run([str(Path(tmp) / "test")], capture_output=True).returncode:
                        continue
                    native = cc.run([*flags, "-march=native", test, "-o", "test", *link], tmp).returncode == 0
                    flags += ("-march=native",) if native else ()
                    version = cc.run(["--version"], tmp).stdout.splitlines()[0]
                    return _Compiler(path, flags, link, has_openmp, version)
    return None


@functools.lru_cache(maxsize=None)
def _find_vulkan():
    """(Target, compile flags, link flags)."""
    cc = _find_compiler()
    if cc is None:
        return Target(False, "needs a C++ compiler"), (), ()
    hint = ": brew install molten-vk vulkan-loader vulkan-headers shaderc" if sys.platform == "darwin" else ""
    if not shutil.which(os.environ.get("GLSLC", "glslc")):
        return Target(False, "glslc, the shader compiler, was not found" + hint), (), ()
    flags = tuple(f"-isystem{p}/include" for p in _homebrew("vulkan-headers"))
    link = tuple(f for p in _homebrew("vulkan-loader") for f in (f"-L{p}/lib", f"-Wl,-rpath,{p}/lib")) + ("-lvulkan",)
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "probe.cpp").write_text(_VULKAN_PROBE)
        if cc.run([*cc.flags, *flags, "probe.cpp", "-o", "probe", *link], tmp).returncode:
            return Target(False, "the Vulkan headers or loader were not found" + hint), (), ()
        try:
            r = subprocess.run([str(Path(tmp) / "probe")], capture_output=True, text=True, timeout=30)
        except subprocess.TimeoutExpired:
            return Target(False, "the Vulkan driver did not respond"), (), ()
        if r.returncode:
            return Target(False, "no Vulkan device or driver was found" + hint), (), ()
    return Target(True, ", ".join(r.stdout.split("\n")[:-1])), flags, link


@functools.lru_cache(maxsize=None)
def _find_eigen():
    """Compile flags for Eigen: $EIGEN3_INCLUDE_DIR, or the copy that comes with fmmgen, or one on this machine.

    The last only matters in a source checkout without its submodules. None if there is none."""
    places = [Path(os.environ["EIGEN3_INCLUDE_DIR"])] if os.environ.get("EIGEN3_INCLUDE_DIR") else [
        _PACKAGE / "cpp" / "eigen", _PACKAGE.parent / "third_party" / "eigen",
        *(p / "include" / "eigen3" for p in _homebrew("eigen")),
        *(Path(p) / "include" / "eigen3" for p in ("/usr", "/usr/local", "/opt/local"))]
    return next(((f"-isystem{p}",) for p in places if (p / "Eigen" / "SVD").exists()), None)


def available_targets():
    """{"cpu": Target, "vulkan": Target}: what `FMM` can run on here.

    Each value is true if the target can be used, and its `detail` says what was found, or what is
    missing. Checked on the first call, not on import, and remembered for the life of the process.
    """
    cc = _find_compiler()
    if sys.platform == "win32":
        cpu = Target(False, "Windows is not supported: use WSL")
    elif cc is None:
        cpu = Target(False, "no working C++17 compiler was found: install one, or set CXX")
    else:
        cpu = Target(True, cc.version + ("" if cc.openmp else ", without OpenMP: one thread only"))
    return {"cpu": cpu, "vulkan": _find_vulkan()[0] if cc else Target(False, "needs a C++ compiler")}


def _machine():
    """Something that changes with the CPU: -march=native code must not be shared between different ones."""
    try:
        if sys.platform == "darwin":
            out = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout
        else:
            with open("/proc/cpuinfo") as fh:
                out = "".join(sorted({line for line in fh if line.startswith(("model name", "flags", "Features"))}))
    except OSError:
        out = ""
    return platform.platform() + platform.machine() + out


def _described(kernel):
    if kernel is None:
        return None
    pde = sorted((k, str(v)) for k, v in (kernel.pde or {}).items())
    return sp.srepr(kernel.expr), sp.srepr(kernel.variables), pde, kernel.method


def _cache_key(kernel, near, options, cc, extra):
    from .backend import get_backend

    backend = get_backend(options["backend"])
    h = hashlib.sha256()
    for f in sorted(_PACKAGE.glob("*.py")):
        h.update(f.read_bytes())
    for name in dict.fromkeys((*_SOURCES, *_HEADERS, *_VULKAN, *_KIFMM_HEADERS, *backend.sources, *backend.gpu_sources,
                               "capi.cpp", "guarded.hpp", "lattice.hpp", "serial/omp.h")):
        h.update(_cpp(name).read_bytes())
    h.update(repr((_described(kernel), _described(near), sorted(options.items()), cc, extra, _machine(),
                   sp.__version__)).encode())
    return h.hexdigest()[:32]


def _compile(d, kernel, near, options, cc, vulkan):
    """Generate the operators in d and build library.so there. near: the kernel for direct sums, if another one."""
    from .backend import generate, get_backend

    backend = get_backend(options["backend"])
    grid = backend.driver == "grid"
    kw = dict(compress=options["compress"]) if options["compress"] else {}
    if options["vectors"] > 1:
        kw["vectors"] = options["vectors"]
    if vulkan:
        kw["targets"] = ("vulkan",) if grid else ("cpu", "vulkan")
    kw["gradient"] = options["gradient"]
    if not grid:
        kw.update(potential=options["potential"], field=options["field"])
    if near is not None:
        kernel, kw["far_kernel"] = near, kernel or _laplace()
    with open(os.devnull, "w") as quiet, redirect_stdout(quiet):
        generate(kernel or _laplace(), options["order"], "operators", backend=options["backend"],
                 orders=[options["order"]], language="c++", source_order=options["source_order"],
                 planar=options["planar"], src_dir=str(d), include_dir=str(d), manifest=False, **kw)

    sources = [_cpp(n) for n in (backend.sources if grid else (*_SOURCES, "capi.cpp"))]
    flags = [*backend.compile_flags(), *cc.flags, f"-I{d}", f"-I{_cpp('tree.hpp').parent}",
             f"-I{_cpp('guarded.hpp').parent}"]
    link = list(cc.link)
    if vulkan:
        _, vk_flags, vk_link = _find_vulkan()
        flags += ["-DFMMGEN_VULKAN", *vk_flags]
        link += vk_link
    wanted = [(name.upper(), int(options[name])) for name in ("potential", "field")]
    if grid:
        flags += [f"-DFMMGEN_{name}={value}" for name, value in wanted]
    if vulkan:
        sources += [_cpp(n) for n in (backend.gpu_sources if grid else ("vulkan/vulkan_fmm.cpp",))]

    def run(command):
        r = subprocess.run([str(c) for c in command], cwd=d, capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(f"compilation failed: {shlex.join(map(str, command))}\n{r.stderr[-4000:]}")
        return r.stderr

    with ThreadPoolExecutor(max_workers=min(8, os.cpu_count() or 1)) as pool:
        if vulkan:
            glslc = os.environ.get("GLSLC", "glslc")
            defines = [f"-DWANT_{name}={value}" for name, value in wanted]
            list(pool.map(lambda f: run([glslc, "-O", "-mfmt=c", *defines, f, "-o", f"{f}.inc"]),
                          sorted(d.glob("*.comp"))))
        jobs = [(_VECTOR if grid else ("-O3",), s, d / f"{s.stem}.o") for s in sources]
        if not grid:
            # As in examples/Makefile: long straight-line code gains nothing from -O3.
            jobs.append((_VECTOR if backend.loops else ("-O1",), d / "operators.cpp", d / "operators.o"))
        messages = list(pool.map(lambda j: run([cc.path, *flags, *j[0], "-c", j[1], "-o", j[2]]), jobs))
    if any("PR124802" in m for m in messages):   # see utils.GCC_15
        warnings.warn(f"{cc.version} miscompiles some FMA code (gcc.gnu.org/PR124802), so fmmgen turned FMA off, which "
                      "is slower. Choose another compiler with $CXX, such as GCC 14 or 15.3.", stacklevel=2)
    run([cc.path, *cc.flags, "-shared", *(j[2] for j in jobs), "-o", "library.so", *link])


class _Library:
    def __init__(self, path):
        self.lib = ctypes.CDLL(str(path))
        self.lock = threading.Lock()   # see capi.cpp
        array = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
        error = [ctypes.c_char_p, ctypes.c_size_t]
        self.lib.fmmgen_create.argtypes = [
            ctypes.POINTER(ctypes.c_void_p), ctypes.c_int, array, ctypes.c_size_t, ctypes.c_size_t, ctypes.c_size_t,
            ctypes.c_double, ctypes.c_int, ctypes.c_int, array, ctypes.c_size_t, *error]
        self.lib.fmmgen_solve.argtypes = [ctypes.c_void_p, array, array, ctypes.c_int, *error]
        size, powers = ctypes.c_size_t, np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
        self.lib.fmmgen_gather.argtypes = [size, *[array] * 5, size, array, size, powers, size, array]
        self.lib.fmmgen_spread.argtypes = [size, *[array] * 5, size, array, size, size, array]
        self.lib.fmmgen_gather.restype = self.lib.fmmgen_spread.restype = None
        self.lib.fmmgen_destroy.argtypes = [ctypes.c_void_p]
        self.lib.fmmgen_destroy.restype = None

    def call(self, name, *args):
        error = ctypes.create_string_buffer(1024)
        with self.lock:
            if getattr(self.lib, name)(*args, error, len(error)):
                raise RuntimeError(error.value.decode(errors="replace"))


_LIBRARIES = {}
_BUILDING = threading.Lock()


def _laplace():
    from .kernel import Kernel

    x, y, z = sp.symbols("x y z")
    return Kernel(1 / sp.sqrt(x**2 + y**2 + z**2), (x, y, z), name="laplace")


def _library(kernel, near, options, vulkan):
    from .backend import get_backend

    backend = get_backend(options["backend"])
    cc = _find_compiler()
    if cc is None:
        raise RuntimeError(f"cannot compile the operators: {available_targets()['cpu'].detail}")
    hooks = any(k is not None and (k.derivs or k._radial_derivs_fn) for k in (kernel, near))
    if hooks or type(backend).__module__ != f"{__package__}.backend":
        key = None   # Python hooks, and backends from elsewhere, cannot be hashed reliably: build afresh
    else:
        key = _cache_key(kernel, near, options, cc, [_find_vulkan()[1:] if vulkan else None, backend.compile_flags()])
    with _BUILDING:
        if key in _LIBRARIES:
            return _LIBRARIES[key]
        cached = _private_cache() / f"{key}.so" if key else None
        if cached is None or not cached.exists():
            with tempfile.TemporaryDirectory() as tmp:
                _compile(Path(tmp), kernel, near, options, cc, vulkan)
                if cached is None:
                    return _Library(Path(tmp) / "library.so")   # stays mapped after the file goes
                # Copy, then rename: another process never sees half a library.
                part = cached.with_suffix(f".{os.getpid()}")
                shutil.copy(Path(tmp) / "library.so", part)
                os.replace(part, cached)
        _LIBRARIES[key] = _Library(cached)
        return _LIBRARIES[key]


class FMM:
    """A compiled FMM for one kernel and expansion order.

    kernel: a scalar `fmmgen.Kernel` of three dimensions, by default Laplace, 1/r, or of two, such as
        `fmmgen.kernel.laplace_2d`.
    far_kernel: another kernel for whatever goes through expansions, while particles that are close are added up with
        `kernel`. By default, None, there is only `kernel`. It is for kernels that become a simpler one with distance,
        as softened gravity becomes 1/r: the backend then has to support only `far_kernel`. Where it starts depends on
        the tree, so it is not a cutoff, and the two must agree there: building a tree warns if they do not.
    order: expansion order. Higher is more accurate and slower.
    source_order: 0 for charges, 1 for dipoles, 2 for quadrupoles, ...
    potential, field: what to compute; the field is minus the gradient of the potential. Leaving one out saves time,
        most of all the field.
    gradient: also compute the gradient of the field, at some cost. A dipole m feels the force `gradient @ m`. The order
        must be at least two more than that of the sources.
    domain: by default that of the kernel, `fmmgen.Space()` for a three-dimensional one and `fmmgen.Plane()` for a
        two-dimensional one. A three-dimensional kernel can also have its points in a `Plane()`, z = 0, which is faster.
        Either can repeat the particles, `Plane(period=(Lx, Ly))`. See `fmmgen.domain`.
    target: "cpu", or "vulkan" to run the expensive stages on a GPU in single precision.
    accurate: with target="vulkan", reduce the single precision error, at some cost in speed. It matters most for the
        field of particles that are much closer to each other than a leaf is wide, as on a surface.
    backend: how a cell is represented.
        "cartesian": Taylor expansions, for any kernel and source order.
        "spherical": spherical harmonics, for Laplace with charges or dipoles. Better at high accuracy. Its order
        runs to 16 with target="vulkan", where single precision limits the accuracy much earlier.
        "kernel-independent": densities on a surface, for Laplace, `fmmgen.kernel.yukawa` and
        `fmmgen.kernel.helmholtz`, with any source order. Its order means something else: it runs from 2 to 16,
        or to 10 with target="vulkan", and 6 gives about 1e-6. With `helmholtz`, which is complex, so are the results.
        "interpolation": values on a grid, for any real kernel and source order. Its order, from 2 to 12, or to 8 with
        target="vulkan", is the number of grid points along an edge: 8 gives about 1e-6 and 12 about 1e-8.
        Or the name of a `fmmgen.Backend` of your own, after `register_backend`.

    The first use of a combination generates and compiles the operators, which takes from seconds to
    minutes, growing quickly with the order; after that they are loaded from `cache_directory()`.
    """

    def __init__(self, order=6, kernel=None, *, source_order=0, potential=True, field=True, gradient=False,
                 domain=None, target="cpu", accurate=False, backend="cartesian", far_kernel=None):
        from .backend import Problem, _is_laplace, backends
        from .kernel import Kernel

        for name, k in (("kernel", kernel), ("far_kernel", far_kernel)):
            if k is not None and not (isinstance(k, Kernel) and k.dim in (2, 3)):
                raise TypeError(f"{name} must be a scalar fmmgen.Kernel of two or three dimensions")
        near, self.far_kernel = None, far_kernel
        if far_kernel is not None:
            near, kernel = kernel or _laplace(), far_kernel   # from here on, `kernel` is that of the expansions
            if near.dim != kernel.dim:
                raise ValueError("kernel and far_kernel must have the same dimension")
            if near.expr.has(sp.I) or kernel.expr.has(sp.I):
                raise ValueError("far_kernel is for real kernels")
        self._dim = 3 if kernel is None else kernel.dim   # of the kernel, and so of the sources and the field
        if domain is None:
            domain = Space() if self._dim == 3 else Plane()
        if not isinstance(domain, Domain):
            raise TypeError("domain must be fmmgen.Space(...) or fmmgen.Plane(...)")
        if domain.dim > self._dim:
            raise ValueError("a two-dimensional kernel is for points in a Plane: it is not defined in Space")
        if not (potential or field or gradient):
            raise ValueError("at least one of potential, field and gradient is needed")
        if order < source_order + 1:
            raise ValueError(f"order must be at least {source_order + 1} for source_order={source_order}")
        if target not in ("cpu", "vulkan"):
            raise ValueError("target must be 'cpu' or 'vulkan'")
        if accurate and target != "vulkan":
            raise ValueError("accurate applies to target='vulkan': the CPU is already double precision")
        if backend not in backends():
            raise ValueError(f"backend must be one of {sorted(backends())}")
        if kernel is not None and _is_laplace(kernel):
            kernel = None
        self._method = backends()[backend]
        self._grid = self._method.driver == "grid"
        # What the generated code computes, which can be more than what is wanted
        computed = self._computed = self._method.outputs(potential, field, gradient)
        problem = Problem(kernel or _laplace(), source_order, 1, *computed)
        ok, why = self._method.supports(problem, order, target)
        if ok and near is not None and not self._method.supports_near_kernel:
            ok, why = False, "it has no far_kernel"
        if ok and gradient and not computed[2]:
            ok, why = False, "it does not compute the gradient of the field"
        if not ok:
            raise ValueError(f"backend='{backend}': {why}")
        if target == "vulkan":
            status = _find_vulkan()[0]
            if not status:
                raise RuntimeError(f"target='vulkan' is not available: {status.detail}")
        self._method.compile_flags()   # raises if something is missing
        self.order, self.kernel, self.source_order = order, near or kernel, source_order
        self.domain = domain
        self._expanded = kernel
        self.potential, self.field, self.gradient = potential, field, gradient
        self.target, self.accurate = target, accurate
        # The trace-free operators are the faster ones, where they exist.
        self._compress = domain.dim == 3 and self._method.compressed(problem)
        self._columns = output_size(self._dim, *computed)
        self.backend, self._complex = backend, kernel is not None and kernel.expr.has(sp.I)
        # A solver on a grid can leave out what is not wanted, and gives zeros for it.
        wanted = (potential, field, gradient) if self._grid else computed
        # The trees of the solvers on a grid are three-dimensional, and take points in the plane as they are.
        # Charges have no part out of the plane, so they need no more than sources that lie in it.
        self._in_plane = domain.dim == 2 and source_order == 0
        planar = not self._grid and domain.dim < self._dim and ("in-plane" if self._in_plane else True)
        options = dict(order=order, source_order=source_order, potential=wanted[0], field=wanted[1],
                       gradient=wanted[2], planar=planar, compress=self._compress, backend=backend, vectors=1)
        self._library = _library(kernel, near, options, target == "vulkan")
        self._vectors = 1   # sets of sources that the library does at once
        # This solver for sources that lie in the plane, and for several sets of them, once there are any
        self._variants = {(self._in_plane, 1): self}
        given = self._in_plane
        self._variant_library = lambda flat, vectors: _library(kernel, near, {
            **options, "planar": "in-plane" if flat and not given else planar, "vectors": vectors}, target == "vulkan")

    @property
    def source_size(self):
        """Numbers per source: 1 for charges, 3 for dipoles, 6 for quadrupoles, ... For a two-dimensional kernel
        1, 2, 3, ..."""
        if self._dim == 2:
            return self.source_order + 1
        return (self.source_order + 1) * (self.source_order + 2) // 2

    def _sets(self, sources):
        """How many sets of sources these are, or None for one without an axis for them."""
        shape = np.shape(sources)
        if len(shape) == 3 or (len(shape) == 2 and self.source_order == 0 and shape[1] != 1):
            return shape[1]
        return None

    def _lie_flat(self, sources):
        """Whether these are sources without components out of the plane."""
        return (self.domain.dim < self._dim and self.source_order > 0
                and np.ndim(sources) in (2, 3) and np.shape(sources)[-1] == self.source_order + 1)

    def _for(self, sources):
        """This solver, or a faster one for these sources, if there is one: for those that lie in the plane, and for
        several sets of them, two, four or eight at once."""
        flat = self._in_plane or (self._lie_flat(sources) and not self._grid)
        sets, vectors = self._sets(sources) or 1, 1
        if self.target in self._method.vector_targets and not (self._grid and self.gradient):
            vectors = next((v for v in (1, 2, 4) if sets <= v), 8)
        if (flat, vectors) not in self._variants:
            other = copy.copy(self)
            other._library, other._in_plane, other._vectors = self._variant_library(flat, vectors), flat, vectors
            self._variants[flat, vectors] = other
        return self._variants[flat, vectors]

    def build(self, positions, *, targets=None, theta=None, ncrit=None):
        """Build a tree over `positions`, (n, 3), or (n, 2) in a `Plane`, to solve for many sets of sources.

        targets: points at which to evaluate instead of at the positions. A source exactly at one
        does not act on it.
        theta: opening angle, 0.4 by default; smaller is more accurate and slower. The kernel-independent
        and interpolation backends have none. ncrit: most particles in a leaf, by default 64. Those backends
        use 128 or 256 on the CPU, depending on the order, and on the GPU whatever should be fastest for these
        positions.
        """
        if self._grid and theta is not None:
            raise ValueError(f"the {self.backend} backend has no opening angle: change the order instead")
        return Tree(self, positions, 0.4 if theta is None else theta,
                    ncrit or self._method.leaf_size(self.order, self.target), targets)

    def __call__(self, positions, sources, **options):
        """Build a tree and solve once. See `build` and `Tree`."""
        return self._for(sources).build(positions, **options)(sources)


def _pad(x):
    """A copy of points in the plane, or in space, with three coordinates."""
    return np.pad(x, ((0, 0), (0, 3 - x.shape[1])))


class Tree:
    """A tree over fixed positions, from `FMM.build`. Call it with sources to solve."""

    _handle = None

    def __init__(self, fmm, positions, theta, ncrit, targets=None, lattice_order=None, warn=True):
        def points(values, name):
            x = np.ascontiguousarray(values, dtype=np.float64)
            if x.ndim != 2 or x.shape[1] != fmm.domain.dim:
                raise ValueError(f"{name} must have shape (n, {fmm.domain.dim}) in a {type(fmm.domain).__name__}, "
                                 f"not {x.shape}")
            if len(x) == 0 or not np.isfinite(x).all():
                raise ValueError(f"{name} must be finite, and there must be at least one")
            return x
        x = points(positions, "positions")
        y = None if targets is None else points(targets, "targets")
        if not theta > 0 or ncrit < 0:
            raise ValueError("theta must be positive and ncrit at least 1")
        self.fmm, self.size, self.targets = fmm, len(x), len(x if y is None else y)
        self._built_from = x.copy(), None if y is None else y.copy(), theta, ncrit   # to build another one
        self._lattice, self._lattice_order, self._variants = None, lattice_order, {}
        if fmm.domain.period is not None:
            period, copies = check_lattice(fmm.domain.period, fmm.domain.copies, fmm.domain.dim)
            self._ends = [_pad(p) for p in (x, x if y is None else y)]
            self._lattice = Lattice(fmm._expanded, fmm.source_order, *self._ends, period, copies,
                                    lattice_order or min(max(fmm.order + 4, 8), 14))
            y = x if y is None else y
            x = self._lattice.tile(x)
        # The tree splits a cell until it holds fewer than ncrit particles, which never happens if that
        # many coincide.
        if not fmm._grid and np.unique(
                x if y is None else np.concatenate([x, y]), axis=0, return_counts=True)[1].max() >= ncrit:
            raise ValueError("ncrit must exceed the number of particles at any one position")
        if fmm._grid and fmm.domain.dim == 2:
            x, y = _pad(x), None if y is None else _pad(y)
        y = np.empty((0, x.shape[1])) if y is None else y
        handle = ctypes.c_void_p()
        gpu = 0 if fmm.target == "cpu" else 2 if fmm.accurate else 1
        fmm._library.call("fmmgen_create", ctypes.byref(handle), x.shape[1], x, len(x), ncrit, fmm.order, theta,
                          int(fmm._compress), gpu, y, len(y))
        self._handle = handle
        if fmm.far_kernel is not None and warn:
            self._check_far()

    def _check_far(self):
        """Warn if the two kernels differ at the shortest distance where the far one is used."""
        shortest = self.fmm._library.lib.fmmgen_shortest_far
        shortest.argtypes, shortest.restype = [ctypes.c_void_p], ctypes.c_double
        r = shortest(self._handle)
        if not np.isfinite(r):
            return
        # Along some directions, as a kernel may depend on them, and out to twice as far, as one may cross 0.
        u = np.random.default_rng(0).normal(size=(8, 3))
        u[:, self.fmm._dim:] = 0.0
        x = (u / np.linalg.norm(u, axis=1)[:, None])[:, None] * (r * np.linspace(1, 2, 9))[:, None]
        near, far = (_function(k)(*np.moveaxis(x, -1, 0)) for k in (self.fmm.kernel, self.fmm._expanded))
        difference = np.abs(near - far).max() / np.abs(near).max()
        if not difference < 1e-3:
            change = "a larger ncrit" if self.fmm._grid else "a larger ncrit or a smaller theta"
            warnings.warn(f"kernel and far_kernel differ by {difference:.1%} at a distance of {r:.3g}, from where on "
                          f"far_kernel is used: {change} takes that further out", stacklevel=4)

    def __call__(self, sources, method="fmm"):
        """Sum over the sources, (n,) or (n, source_size), at every position, leaving out self-interaction,
        or at every target. In a `Plane`, dipoles that lie in it can be (n, 2), and quadrupoles (n, 3), which is faster.

        For k sets of sources at the same positions, give charges as (n, k) and others as (n, k, source_size), with
        results of (n, k) and (n, k, 3). The Cartesian and kernel-independent backends do up to eight sets at once,
        faster than one after the other. The others take as long as k solves.

        method: "fmm", "barnes-hut", or "direct" for the exact sum. The last two always run on the CPU.
        Of periodic copies, it adds up the closest exactly.
        Returns the potential (n,), the field (n, 3) and its gradient (n, 3, 3), as chosen in `FMM`: a tuple if there
        is more than one. With a two-dimensional kernel the last two are (n, 2) and (n, 2, 2). The gradient is
        symmetric: [i, j] is the derivative along i of component j of the field.
        """
        if method not in _METHODS:
            raise ValueError(f"method must be one of {sorted(_METHODS)}")
        if method == "barnes-hut" and self.fmm._grid:
            raise ValueError(f"the {self.fmm.backend} backend has no Barnes-Hut method")
        number = np.complex128 if self.fmm._complex else np.float64
        s = np.ascontiguousarray(sources, dtype=number)
        flat, size, sets = self.fmm._lie_flat(s), self.fmm.source_size, self.fmm._sets(s)
        if s.shape != (self.size, size) and not (size == 1 and s.shape == (self.size,)) and not (
                sets and s.shape[0] == self.size and (s.ndim == 2 or s.shape[2] == size)) and not (
                flat and len(s) == self.size):
            also = f", or ({self.size}, {self.fmm.source_order + 1}) if they lie in the plane" * (
                self.fmm.domain.dim < self.fmm._dim and size > 1)
            several = f"({self.size}, k)" if size == 1 else f"({self.size}, k, {size})"
            raise ValueError(f"sources must have shape ({self.size}, {size}){also}, or {several} for k sets of them, "
                             f"not {s.shape}")
        fmm = self.fmm._for(s)
        if fmm is not self.fmm:
            if fmm not in self._variants:
                x, y, theta, ncrit = self._built_from
                self._variants[fmm] = Tree(fmm, x, theta, ncrit, y, self._lattice_order, warn=False)
            return self._variants[fmm](s, method)
        s = full = s.reshape(self.size, sets or 1, -1)
        if flat:   # with the components out of the plane, which are 0
            shell = shell_indices(3, fmm.source_order)
            full = np.zeros((*s.shape[:2], size), dtype=number)
            full[:, :, [i for i, n in enumerate(shell) if n[2] == 0]] = s
            s = s if fmm._in_plane else full
        out = np.zeros((self.targets, s.shape[1], fmm._columns), dtype=number)
        for v in range(0, s.shape[1], fmm._vectors):
            self._solve(s[:, v:v + fmm._vectors], out[:, v:v + fmm._vectors], method)
        if self._lattice is not None:
            for v in range(s.shape[1]):
                far = np.zeros((self.targets, fmm._columns), dtype=number)
                self._lattice.add(fmm._library.lib, *self._ends, np.ascontiguousarray(full[:, v]), far, fmm._computed)
                out[:, v] += far
        if sets is None:
            out = out[:, 0]
        potential, field, _ = fmm._computed
        d, results = fmm._dim, []
        if fmm.potential:
            results.append(out[..., 0])
        if fmm.field:
            results.append(out[..., int(potential):][..., :d])
        if fmm.gradient:
            pairs = np.zeros((d, d), dtype=int)
            pairs[np.triu_indices(d)] = np.arange(d * (d + 1) // 2)
            results.append(out[..., output_size(d, potential, field):][..., np.maximum(pairs, pairs.T)])
        return results[0] if len(results) == 1 else tuple(results)

    def _solve(self, s, out, method):
        """One run for as many sets of sources as the library does at once, or fewer, (n, sets, numbers), into `out`."""
        together, sets = self.fmm._vectors, s.shape[1]
        if together > 1:   # the sets go next to each other, and those missing are 0
            packed = np.zeros((self.size, s.shape[2], together), dtype=s.dtype)
            packed[:, :, :sets] = s.transpose(0, 2, 1)
            s = packed
        s = np.ascontiguousarray(s.reshape(self.size, -1))
        if self._lattice is not None:
            s = np.tile(s, (len(self._lattice.near_shifts), 1))
        result = out if out.flags.c_contiguous and together == 1 else np.zeros(
            (self.targets, self.fmm._columns, together), dtype=out.dtype)
        self.fmm._library.call("fmmgen_solve", self._handle, s.view(np.float64),
                               result.reshape(self.targets, -1).view(np.float64), _METHODS[method])
        if result is not out:
            out[:] = result[:, :, :sets].transpose(0, 2, 1)

    def errors(self, sources, method="fmm", *, samples=1000, seed=0):
        """How far a solve is from direct sums, which are done at some of the points only, picked at random.

        samples: how many. None for all of them, which takes a time that grows as the square of their number.
        Returns {"potential": errors, "field": errors, "gradient": errors}, of those chosen in `FMM`; see
        `fmmgen.accuracy.Errors`.
        """
        sample = pick(self.targets, samples, seed)
        return errors_of(self.fmm, at(self(sources, method), sample), self._direct(sample, sources))

    def _direct(self, sample, sources):
        """Direct sums at some of the points."""
        x, y, theta, ncrit = self._built_from
        points = (x if y is None else y)[sample]
        return Tree(self.fmm._for(sources), x, theta, ncrit, points, 14, warn=False)(sources, method="direct")

    def __del__(self):
        if self._handle:
            with self.fmm._library.lock:
                self.fmm._library.lib.fmmgen_destroy(self._handle)
            self._handle = None
