"""Run the generated FMM from Python, on NumPy arrays.

    import fmmgen

    fmm = fmmgen.FMM(order=6)                    # generate and compile (cached)
    phi, field = fmm(positions, charges)         # potential and -grad(potential)

    tree = fmm.build(positions)                  # or build the tree once ...
    phi, field = tree(charges)                   # ... and solve many times

    tree(charges=q, dipoles=p)                   # any of charges, dipoles and quadrupoles, in one solve
    fmm(charges=(x, q), dipoles=(y, p))          # and each at their own positions

    fmm.build(positions, targets=points)         # evaluate elsewhere than at the particles
    fmmgen.FMM(order=6, domain=fmmgen.Plane())   # points in a plane, or repeated forever: see `fmmgen.domain`

    fmmgen.available_targets()                   # what this machine can run

The operators and the C++ tree code of examples/ are compiled with the C++
compiler found on this machine, the first time a combination of kernel, order
and options is used, so nothing is interpreted at run time. Libraries are
cached per user (see `cache_directory`).
"""
import ctypes
import functools
import hashlib
import os
import platform
import re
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
from .kernel import source_numbers
from .periodic import Lattice, _function, check_lattice
from .utils import output_size, source_orders, source_size

__all__ = ["FMM", "Tree", "Target", "available_targets", "cache_directory"]

_PACKAGE = Path(__file__).resolve().parent
_SOURCES = ("tree.cpp", "calculate.cpp", "utils.cpp", "variant.cpp")
_HEADERS = ("tree.hpp", "calculate.hpp", "utils.hpp", "variant.hpp")
_VULKAN = ("vulkan/vulkan_fmm.cpp", "vulkan/vulkan_fmm.hpp", "vulkan/vulkan_context.hpp", "vulkan/search.comp")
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


def _versioned_gxx():
    """The names g++-N on the PATH with N at least 9, the newest first."""
    found = set()
    for directory in os.get_exec_path():
        try:
            names = os.listdir(directory or ".")
        except OSError:
            continue
        found.update((int(m[1]), name) for name in names if (m := re.fullmatch(r"g\+\+-(\d+)", name)))
    return [name for version, name in sorted(found, reverse=True) if version >= 9]


@functools.lru_cache(maxsize=None)
def _find_compiler():
    """The first C++17 compiler that works, preferring one with OpenMP. None if there is none."""
    if sys.platform == "win32":
        return None
    chosen = shlex.split(os.environ.get("CXX", ""))
    names = chosen[:1] or [*_versioned_gxx(), "g++", "clang++", "c++"]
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
            if not grid:
                run([glslc, "-O", "-mfmt=c", _cpp("vulkan/search.comp"), "-o", "search.comp.inc"])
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
            ctypes.c_double, ctypes.c_int, ctypes.c_int, array, ctypes.c_size_t,
            np.ctypeslib.ndpointer(np.uintp, flags="C_CONTIGUOUS"), ctypes.c_size_t, ctypes.c_int, *error]
        if hasattr(self.lib, "fmmgen_move"):   # only of trees that this can be done to
            self.lib.fmmgen_move.argtypes = [ctypes.c_void_p, array, array, ctypes.POINTER(ctypes.c_int), *error]
            self.lib.fmmgen_rebuild.argtypes = [ctypes.c_void_p, *error]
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
        the tree, so it is not a cutoff, and the two must agree there: the first solve with a tree warns if they do not.
    order: expansion order. Higher is more accurate and slower.
    source_order: what sources without a name are: 0 for charges (the default), 1 for dipoles, 2 for quadrupoles, ...
        or several, in one solve: with (0, 1) a source is four numbers, a charge and then a dipole. Not needed for
        sources that are given by name, as in `fmm(x, charges=q, dipoles=p)`.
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
        "spherical": spherical harmonics, for Laplace with charges, dipoles and quadrupoles. Better at high accuracy.
        Its order runs to 16 with target="vulkan", where single precision limits the accuracy much earlier.
        "kernel-independent": densities on a surface, for Laplace, `fmmgen.kernel.yukawa` and
        `fmmgen.kernel.helmholtz`, with any source order. Its order means something else: it runs from 2 to 16,
        or to 10 with target="vulkan", and 6 gives about 1e-6. With `helmholtz`, which is complex, so are the results.
        "interpolation": values on a grid, for any real kernel and source order. Its order, from 2 to 12, or to 8 with
        target="vulkan", is the number of grid points along an edge: 8 gives about 1e-6 and 12 about 1e-8.
        Or the name of a `fmmgen.Backend` of your own, after `register_backend`.

    The first use of a combination, of the kinds of source too, generates and compiles the operators, which takes from
    seconds to minutes, growing quickly with the order; after that they are loaded from `cache_directory()`. That
    happens here if source_order is given, and otherwise once it is known what the sources are.
    """

    def __init__(self, order=6, kernel=None, *, source_order=None, potential=True, field=True, gradient=False,
                 domain=None, target="cpu", accurate=False, backend="cartesian", far_kernel=None):
        from .backend import _is_laplace, backends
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
        if target not in ("cpu", "vulkan"):
            raise ValueError("target must be 'cpu' or 'vulkan'")
        if accurate and target != "vulkan":
            raise ValueError("accurate applies to target='vulkan': the CPU is already double precision")
        if backend not in backends():
            raise ValueError(f"backend must be one of {sorted(backends())}")
        if kernel is not None and _is_laplace(kernel):
            kernel = None
        self._source_orders = source_orders(0 if source_order is None else source_order)
        self.order, self.kernel, self.source_order = order, near or kernel, _short(self._source_orders)
        self.domain, self.backend, self.target, self.accurate = domain, backend, target, accurate
        self.potential, self.field, self.gradient = potential, field, gradient
        self._expanded, self._near, self._complex = kernel, near, kernel is not None and kernel.expr.has(sp.I)
        self._method = backends()[backend]
        self._grid = self._method.driver == "grid"
        self._embedded = domain.dim < self._dim   # in a plane, with a kernel and sources of three dimensions
        # What the generated code computes, which can be more than what is wanted
        self._computed = self._method.outputs(potential, field, gradient)
        self._columns = output_size(self._dim, *self._computed)
        self._problem(self._source_orders)
        if target == "vulkan":
            status = _find_vulkan()[0]
            if not status:
                raise RuntimeError(f"target='vulkan' is not available: {status.detail}")
        self._method.compile_flags()   # raises if something is missing
        self._compiled, self._given = {}, source_order is not None
        if self._given:
            self._operators(self._source_orders)

    def _problem(self, orders):
        """What to generate for sources of these orders, after checking that it exists."""
        from .backend import Problem

        if self.order < orders[-1] + 1:
            raise ValueError(f"order must be at least {orders[-1] + 1} for source_order={_short(orders)}")
        problem = Problem(self._expanded or _laplace(), _short(orders), 1, *self._computed)
        ok, why = self._method.supports(problem, self.order, self.target)
        if ok and self._near is not None and not self._method.supports_near_kernel:
            ok, why = False, "it has no far_kernel"
        if ok and self.gradient and not self._computed[2]:
            ok, why = False, "it does not compute the gradient of the field"
        if not ok:
            raise ValueError(f"backend='{self.backend}': {why}")
        return problem

    def _operators(self, orders, flat=False, sets=1):
        """The compiled operators for sources of these orders. flat: they lie in the plane. sets: how many of them there
        are, which some backends do two, four or eight at once."""
        # Charges have no part out of the plane, so they need no more than sources that lie in it. The trees of the
        # solvers on a grid are three-dimensional, and take points in the plane as they are.
        flat, vectors = self._embedded and not self._grid and (flat or orders == (0,)), 1
        if self.target in self._method.vector_targets and not (self._grid and self.gradient):
            vectors = next((v for v in (1, 2, 4) if sets <= v), 8)
        if (orders, flat, vectors) not in self._compiled:
            self._compiled[orders, flat, vectors] = _Operators(self, orders, flat, vectors)
        return self._compiled[orders, flat, vectors]

    @property
    def _library(self):
        return self._operators(self._source_orders).library

    @property
    def source_size(self):
        """Numbers per source without a name: 1 for charges, 3 for dipoles, 6 for quadrupoles, ... For a two-dimensional
        kernel 1, 2, 3, ..."""
        return source_size(self._source_orders, dim=self._dim)

    def build(self, positions=None, *, charges=None, dipoles=None, quadrupoles=None, targets=None, theta=None,
              ncrit=None, tree=None):
        """Build a tree over `positions`, (n, 3), or (n, 2) in a `Plane`, to solve for many sets of sources.

        charges, dipoles, quadrupoles: positions of each, instead of `positions`, if they are not the same. Without
        targets the results are for all of them: the charges, then the dipoles, then the quadrupoles. No source
        acts at its own position, nor on another one there. If `source_order` is several orders, positions can
        also be a tuple of one array for each, and then the sources are a tuple as well.
        targets: points at which to evaluate instead of at the positions. A source exactly at one
        does not act on it.
        tree: "kd", the default, for cells that fit the points in them and are cut in two across their longest side,
        or "octree". They are much the same for a filled cube, and "kd" is up to twice as fast for films, wires,
        surfaces and other uneven systems. The kernel-independent and interpolation backends need an octree.
        theta: opening angle; smaller is more accurate and slower. By default 0.34, or 0.4 for "octree", which gives
        about the same accuracy in most systems. The kernel-independent and interpolation backends have none.
        ncrit: most particles in a leaf, by default 32, or 64 where larger ones are faster: for "octree", at order 8 and
        above on the GPU or 10 on the CPU, and with the spherical backend on the CPU.
        The kernel-independent and interpolation backends use 128 or 256 on the CPU, depending on the order, and on
        the GPU whatever should be fastest for these positions.
        """
        return self._tree(positions, charges, dipoles, quadrupoles, targets, theta, ncrit, tree)

    def _tree(self, positions, charges=None, dipoles=None, quadrupoles=None, targets=None, theta=None, ncrit=None,
              tree=None, set_up=True):
        if tree is None:
            tree = "octree" if self._grid else "kd"
        if tree not in ("octree", "kd"):
            raise ValueError("tree must be 'octree' or 'kd'")
        if tree == "kd" and self._grid:
            raise ValueError(f"the {self.backend} backend needs an octree, as its cells must be on a grid")
        if self._grid and theta is not None:
            raise ValueError(f"the {self.backend} backend has no opening angle: change the order instead")
        named = _named(charges, dipoles, quadrupoles)
        if positions is not None and named:
            raise ValueError("give positions, or those of the charges, dipoles or quadrupoles, not both")
        if isinstance(positions, tuple) and len(self._source_orders) > 1:
            if len(positions) != len(self._source_orders):
                raise ValueError(f"a tuple of positions needs one array for each of several source orders, "
                                 f"not {len(positions)} for source_order={self.source_order}")
            named, positions = dict(zip(self._source_orders, positions)), None
        elif isinstance(positions, tuple) and any(np.ndim(p) == 2 for p in positions):
            raise ValueError("a tuple of positions needs a source_order of several orders")
        if positions is None and not named:
            raise ValueError("positions are needed")
        if theta is None:
            theta = 0.34 if tree == "kd" else 0.4
        if not ncrit and tree == "kd":   # its leaves are fuller than those of an octree
            costly = self.order >= (8 if self.target == "vulkan" else 10)   # M2L, so have fewer cells
            ncrit = 64 if costly or self.backend == "spherical" and self.target == "cpu" else 32
        return Tree(self, named or positions, theta, ncrit or self._method.leaf_size(self.order, self.target), targets,
                    tree=tree, set_up=set_up)

    def __call__(self, positions=None, sources=None, *, charges=None, dipoles=None, quadrupoles=None, **options):
        """Build a tree and solve once: `fmm(x, q)`, `fmm(x, charges=q, dipoles=p)`, or, for sources at different
        points, `fmm(charges=(x, q), dipoles=(y, p))`. See `build` and `Tree`."""
        named = dict(zip(_NAMES, (charges, dipoles, quadrupoles)))
        if positions is not None:
            return self._tree(positions, set_up=False, **options)(sources, **named)
        named = {name: pair for name, pair in named.items() if pair is not None}
        if sources is not None or not named or not all(
                isinstance(pair, tuple) and len(pair) == 2 for pair in named.values()):
            raise ValueError("without positions, sources must be named pairs: charges=(positions, charges)")
        tree = self._tree(None, set_up=False, **{name: x for name, (x, _) in named.items()}, **options)
        return tree(**{name: s for name, (_, s) in named.items()})


_NAMES = ("charges", "dipoles", "quadrupoles")


def _named(charges, dipoles, quadrupoles):
    return {order: v for order, v in enumerate((charges, dipoles, quadrupoles)) if v is not None}


def _pad(x):
    """A copy of points in the plane, or in space, with three coordinates."""
    return np.pad(x, ((0, 0), (0, 3 - x.shape[1])))


def _short(orders):
    return orders if len(orders) > 1 else orders[0]


class _Operators:
    """The compiled operators of an `FMM` for sources of certain orders. in_plane: those take only the numbers of a
    source that lie in the plane. vectors: sets of sources that they do at once."""

    def __init__(self, fmm, orders, in_plane, vectors):
        self.orders, self.in_plane, self.vectors = orders, in_plane, vectors
        # The compressed operators are the faster ones, where they exist.
        self.compress = fmm.domain.dim == 3 and fmm._method.compressed(fmm._problem(orders))
        # A solver on a grid can leave out what is not wanted, and gives zeros for it.
        wanted = (fmm.potential, fmm.field, fmm.gradient) if fmm._grid else fmm._computed
        planar = fmm._embedded and not fmm._grid and ("in-plane" if in_plane else True)
        options = dict(order=fmm.order, source_order=_short(orders), potential=wanted[0], field=wanted[1],
                       gradient=wanted[2], planar=planar, compress=self.compress, backend=fmm.backend, vectors=vectors)
        self.library = _library(fmm._expanded, fmm._near, options, fmm.target == "vulkan")


class Tree:
    """A tree over fixed positions, from `FMM.build`. Call it with sources to solve.

    Each combination of source orders has a solver, which is set up when it is first used.
    """

    def __init__(self, fmm, positions, theta, ncrit, targets=None, lattice_order=None, tree="octree", set_up=True,
                 warn=True):
        """positions: an array, or {source order: array}. set_up: prepare for the sources that are expected."""
        self._build = theta, ncrit, targets is not None, lattice_order, tree
        self._place(fmm, positions, targets)
        if not theta > 0 or ncrit < 0:
            raise ValueError("theta must be positive and ncrit at least 1")
        if tree == "kd" and ncrit < 2:
            raise ValueError("ncrit must be at least 2")
        x, y = self._everything, self._targets
        self._options, self._solvers, self._lattice, self._warn = (theta, ncrit), {}, None, warn
        if fmm.domain.period is not None:
            period, copies = check_lattice(fmm.domain.period, fmm.domain.copies, fmm.domain.dim)
            self._lattice = Lattice(fmm._expanded, fmm.source_order, _pad(x), _pad(x if y is None else y), period,
                                    copies, lattice_order or min(max(fmm.order + 4, 8), 14))
        self._kind = tree
        _check_coincident(fmm, x, y, ncrit, tree)
        if set_up and (fmm._given or self._separate):
            self._solver(fmm._operators(tuple(self._positions) if self._separate else fmm._source_orders))

    def _place(self, fmm, positions, targets):
        def points(values, name):
            x = np.array(values, dtype=np.float64, order="C")   # a copy, as solvers are set up later
            if x.ndim != 2 or x.shape[1] != fmm.domain.dim:
                raise ValueError(f"{name} must have shape (n, {fmm.domain.dim}) in a {type(fmm.domain).__name__}, "
                                 f"not {x.shape}")
            if len(x) == 0 or not np.isfinite(x).all():
                raise ValueError(f"{name} must be finite, and there must be at least one")
            return x
        self._separate = isinstance(positions, dict)
        if self._separate:
            self._positions = {s: points(x, "positions") for s, x in positions.items()}
            everything = np.concatenate(list(self._positions.values()))
        else:
            self._positions = everything = points(positions, "positions")
        self._targets = None if targets is None else points(targets, "targets")
        if self._separate and targets is None:   # a charge and a dipole may well be at the same point
            self._targets = everything
        self.fmm, self._everything, self.size = fmm, everything, len(everything)
        self.targets = self.size if self._targets is None else len(self._targets)

    def _of(self, orders):
        return np.concatenate([self._positions[s] for s in orders]) if self._separate else self._positions

    def update(self, positions=None, *, charges=None, dipoles=None, quadrupoles=None, targets=None):
        """Move the points, for the next solves. Give what was given to `build`, as many points in the same order.

        After small steps the cells are kept, which takes a fraction of the time of `build`. If they no longer suit
        the points the tree is built again, so the accuracy stays that of a new tree. Returns whether they were kept.
        The kernel-independent and interpolation backends, and periodic trees, are always built again.
        """
        theta, ncrit, has_targets, lattice_order, kind = self._build
        if (targets is not None) != has_targets:
            raise ValueError("the tree needs new targets" if has_targets else "the tree has no targets of its own")
        named = _named(charges, dipoles, quadrupoles)
        if isinstance(positions, tuple) and self._separate and len(positions) == len(self._positions):
            named, positions = dict(zip(self._positions, positions)), None
        if (positions is None) == (not named) or bool(named) != self._separate or (
                named and set(named) != set(self._positions)):
            raise ValueError("give positions in the same way as to build")
        new = Tree.__new__(Tree)
        new._place(self.fmm, named or positions, targets)
        same = {s: len(x) for s, x in new._positions.items()} == {
            s: len(x) for s, x in self._positions.items()} if self._separate else new.size == self.size
        if not same or new.targets != self.targets:
            raise ValueError("there must be as many points as before")
        if self.fmm._grid or self._lattice is not None:
            new.__init__(self.fmm, named or positions, theta, ncrit, targets, lattice_order, kind)
            self.__dict__.update(new.__dict__)   # only now, as that may have failed
            return False
        before = self._positions, self._targets, self._everything
        self._positions, self._targets, self._everything = new._positions, new._targets, new._everything
        old = [s for operators, s in self._solvers.items() if not s.move(self._of(operators.orders), self._targets)]
        if old:
            try:
                _check_coincident(self.fmm, self._everything, self._targets, ncrit, kind)
            except ValueError:   # as if nothing had happened
                self._positions, self._targets, self._everything = before
                self._solvers.clear()
                raise
        for solver in old:
            solver.rebuild()
            if self.fmm.far_kernel is not None:
                self._check_far(solver)
        return not old

    def _solver(self, operators):
        if operators not in self._solvers:
            x, orders = self._of(operators.orders), operators.orders
            counts = [len(self._positions[s]) for s in orders] if self._separate and len(orders) > 1 else []
            solver = _Solver(self.fmm, operators, x, self._targets, *self._options, self._lattice, counts, self._kind)
            if self.fmm.far_kernel is not None and self._warn:
                self._warn = False
                self._check_far(solver)
            self._solvers[operators] = solver
        return self._solvers[operators]

    def _check_far(self, solver):
        """Warn if the two kernels differ at the shortest distance where the far one is used."""
        r = solver.shortest_far()
        if not np.isfinite(r):
            return
        # Along some directions, as a kernel may depend on them, and out to twice as far, as one may cross 0.
        u = np.random.default_rng(0).normal(size=(8, 3))
        u[:, self.fmm._dim:] = 0.0
        x = (u / np.linalg.norm(u, axis=1)[:, None])[:, None] * (r * np.linspace(1, 2, 9))[:, None]
        near, far = (_function(k)(*np.moveaxis(x, -1, 0)) for k in (self.fmm.kernel, self.fmm._expanded))
        difference = np.abs(near - far).max() / np.abs(near).max()
        if not difference < 1e-3:
            frame, depth = sys._getframe(1), 2
            while frame.f_back and frame.f_code.co_filename == __file__:   # to where the user called this from
                frame, depth = frame.f_back, depth + 1
            change = "a larger ncrit" if self.fmm._grid else "a larger ncrit or a smaller theta"
            warnings.warn(f"kernel and far_kernel differ by {difference:.1%} at a distance of {r:.3g}, from where on "
                          f"far_kernel is used: {change} takes that further out", stacklevel=depth)

    def __call__(self, sources=None, method="fmm", *, charges=None, dipoles=None, quadrupoles=None):
        """Sum over the sources at every position, leaving out self-interaction, or at every target.

        charges (n,), dipoles (n, 3), quadrupoles (n, 6): any of them. Each S_m multiplies the derivative m of the
            kernel G(target - source): x, y, z, and xx, xy, xz, yy, yz, zz. So for 1/r a dipole p in the usual
            convention is -p. In a `Plane`, dipoles that lie in it can be (n, 2), and quadrupoles (n, 3), which is
            faster. If the tree has positions of each, those that are left out are 0.
        sources: the same without a name, (n,) or (n, source_size), as `source_order` of the `FMM` says. If the tree
            was built from a tuple of positions, a tuple.

        For k sets of sources at the same positions, give charges as (n, k) and others as (n, k, numbers), with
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
        solver, s, full, sets = self._prepare(sources, charges, dipoles, quadrupoles)
        out = solver.solve(s, full, _METHODS[method])
        if sets is None:
            out = out[:, 0]
        fmm = self.fmm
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

    def _prepare(self, sources, charges=None, dipoles=None, quadrupoles=None):
        """(solver, sources (n, sets, numbers) as it takes them, the same with all numbers, how many sets or None)"""
        fmm, named = self.fmm, _named(charges, dipoles, quadrupoles)
        if (sources is None) == (not named):
            raise ValueError("give sources, or charges, dipoles or quadrupoles, not both")
        if named:
            if self._separate and set(named) - set(self._positions):
                raise ValueError("the tree has no positions of these sources: give them to build")
            parts = {s: self._read(v, (s,), _NAMES[s]) for s, v in named.items()}
        elif self._separate:
            orders = tuple(self._positions)
            if not isinstance(sources, tuple) or len(sources) != len(orders):
                raise ValueError(f"sources must be a tuple of {len(orders)} arrays, as the positions were")
            parts = {s: self._read(v, (s,), f"sources of order {s}") for s, v in zip(orders, sources)}
        else:
            every, sets, flat = self._read(sources, fmm._source_orders, "sources")
            sizes = [source_size(s, flat and "in-plane", fmm._dim) for s in fmm._source_orders]
            parts = {s: (part, sets, flat) for s, part in zip(
                fmm._source_orders, np.split(every, np.cumsum(sizes)[:-1], axis=2))}
        orders, counts = tuple(parts), {sets or 1 for _, sets, _ in parts.values()}
        if len(counts) > 1:
            raise ValueError(f"there must be as many sets of each kind of source, not {sorted(counts)}")
        sets = next((k for _, k, _ in parts.values() if k is not None), None)
        operators = fmm._operators(orders, all(flat for s, (_, _, flat) in parts.items() if s), counts.pop())
        full = self._join({s: self._with_z(s, part) if flat and s else part for s, (part, _, flat) in parts.items()})
        s = self._join({s: part for s, (part, _, _) in parts.items()}) if operators.in_plane else full
        return self._solver(operators), s, full, sets

    def _read(self, values, orders, name):
        """(array (n, sets, numbers), sets or None if there is no axis for them, whether they lie in the plane)"""
        fmm, number = self.fmm, np.complex128 if self.fmm._complex else np.float64
        s = np.asarray(values, dtype=number)
        n = len(self._positions[orders[0]]) if self._separate else self.size
        size = source_size(orders, dim=fmm._dim)
        flat = source_size(orders, "in-plane") if fmm._embedded and size > 1 else size
        if s.size and len(s) == n:
            if size == 1 and (s.ndim == 1 or s.shape == (n, 1)):
                return s.reshape(n, 1, 1), None, True
            if size == 1 and s.ndim == 2:
                return s[:, :, None], s.shape[1], True
            if s.ndim in (2, 3) and s.shape[-1] in (size, flat):
                sets = None if s.ndim == 2 else s.shape[1]
                return s.reshape(n, sets or 1, -1), sets, fmm._embedded and s.shape[-1] == flat
        also = f", or ({n}, {flat}) if they lie in the plane" * (flat != size)
        several = f"({n}, k)" if size == 1 else f"({n}, k, {size})"
        raise ValueError(f"{name} must have shape ({n}, {size}){also}, or {several} for k sets of them, not {s.shape}")

    def _with_z(self, order, s):
        """Sources that lie in the plane, with their components out of it, which are 0."""
        numbers = source_numbers(order)
        full = np.zeros((*s.shape[:2], len(numbers)), dtype=s.dtype)
        full[:, :, [i for i, n in enumerate(numbers) if n[2] == 0]] = s
        return full

    def _join(self, parts):
        """One array for {source order: array}. If they have their own positions, it is 0 for the numbers that a
        source does not have."""
        parts = list(parts.values())
        if not self._separate or len(parts) == 1:
            return np.concatenate(parts, axis=2)
        out = np.zeros((sum(map(len, parts)), parts[0].shape[1], sum(s.shape[2] for s in parts)), dtype=parts[0].dtype)
        row = column = 0
        for s in parts:
            out[row:row + len(s), :, column:column + s.shape[2]] = s
            row, column = row + len(s), column + s.shape[2]
        return out

    def errors(self, sources=None, method="fmm", *, charges=None, dipoles=None, quadrupoles=None, samples=1000, seed=0):
        """How far a solve is from direct sums, which are done at some of the points only, picked at random.

        sources, method, charges, dipoles, quadrupoles: as for a solve.
        samples: how many. None for all of them, which takes a time that grows as the square of their number.
        Returns {"potential": errors, "field": errors, "gradient": errors}, of those chosen in `FMM`; see
        `fmmgen.accuracy.Errors`.
        """
        sample, named = pick(self.targets, samples, seed), dict(zip(_NAMES, (charges, dipoles, quadrupoles)))
        return errors_of(self.fmm, at(self(sources, method, **named), sample), self._direct(sample, sources, **named))

    def _direct(self, sample, sources, **named):
        """Direct sums at some of the points."""
        points = (self._positions if self._targets is None else self._targets)[sample]
        return Tree(self.fmm, self._positions, *self._options, points, 14, self._kind, set_up=False,
                    warn=False)(sources, method="direct", **named)


def _coincident(x, count):
    """Whether at least `count` points are at one position."""
    if len(x) < count:
        return False
    if count > 1:   # equal points have equal projections, which are much faster to sort
        # One operation at a time, as those that are fused round differently from place to place.
        along = np.sort(sum(c * v for c, v in zip((0.7548776662466927, 0.5698402909980532, 0.4301597090019468), x.T)))
        if not (along[count - 1:] == along[:len(along) - count + 1]).any():
            return False
    return bool(np.unique(x, axis=0, return_counts=True)[1].max() >= count)


def _check_coincident(fmm, x, y, ncrit, tree):
    # An octree splits a cell until it holds fewer than ncrit particles, which never happens if that many coincide.
    if tree == "octree" and not fmm._grid and _coincident(x if y is None else np.concatenate([x, y]), ncrit):
        raise ValueError("ncrit must exceed the number of particles at any one position")


class _Solver:
    """The compiled tree for sources of certain orders. counts: how many there are of each, one after another, if they
    are at different points."""

    _handle = _order = None

    def __init__(self, fmm, operators, x, y, theta, ncrit, lattice, counts, tree):
        self.fmm, self._operators, self._lattice = fmm, operators, lattice
        self.size, self.targets, self._library = len(x), len(x if y is None else y), operators.library
        if lattice is not None:
            y = x if y is None else y
            self._ends = _pad(x), _pad(y)
            x = lattice.tile(x)
            if counts:   # all copies of the sources of one order, then those of the next
                kind = np.repeat(np.arange(len(counts)), counts)
                self._order = np.argsort(np.tile(kind, len(lattice.near_shifts)), kind="stable")
                x, counts = x[self._order], [n * len(lattice.near_shifts) for n in counts]
            _check_coincident(fmm, x, y, ncrit, tree)
        if fmm._grid and fmm.domain.dim == 2:
            x, y = _pad(x), None if y is None else _pad(y)
        y = np.empty((0, x.shape[1])) if y is None else y
        handle = ctypes.c_void_p()
        gpu = 0 if fmm.target == "cpu" else 2 if fmm.accurate else 1
        self._library.call("fmmgen_create", ctypes.byref(handle), x.shape[1], x, len(x), ncrit, fmm.order, theta,
                           int(operators.compress), gpu, y, len(y), np.array(counts, dtype=np.uintp), len(counts),
                           int(tree == "kd"))
        self._handle = handle

    def move(self, x, y):
        kept = ctypes.c_int()
        self._library.call("fmmgen_move", self._handle, x, np.empty((0, x.shape[1])) if y is None else y,
                           ctypes.byref(kept))
        return bool(kept)

    def rebuild(self):
        self._library.call("fmmgen_rebuild", self._handle)

    def shortest_far(self):
        shortest = self._library.lib.fmmgen_shortest_far
        shortest.argtypes, shortest.restype = [ctypes.c_void_p], ctypes.c_double
        return shortest(self._handle)

    def solve(self, s, full, method):
        """Everything that is computed, (targets, sets, numbers), for sources (n, sets, numbers). full: these with their
        components out of the plane."""
        out = np.zeros((self.targets, s.shape[1], self.fmm._columns), dtype=s.dtype)
        vectors = self._operators.vectors
        for v in range(0, s.shape[1], vectors):
            self._run(s[:, v:v + vectors], out[:, v:v + vectors], method)
        if self._lattice is not None:
            for v in range(s.shape[1]):
                far = np.zeros((self.targets, self.fmm._columns), dtype=s.dtype)
                self._lattice.add(self._library.lib, *self._ends, np.ascontiguousarray(full[:, v]), far,
                                  self.fmm._computed, self._operators.orders)
                out[:, v] += far
        return out

    def _run(self, s, out, method):
        """One run for as many sets of sources as the library does at once, or fewer, (n, sets, numbers), into `out`."""
        together, sets = self._operators.vectors, s.shape[1]
        if together > 1:   # the sets go next to each other, and those missing are 0
            packed = np.zeros((self.size, s.shape[2], together), dtype=s.dtype)
            packed[:, :, :sets] = s.transpose(0, 2, 1)
            s = packed
        s = np.ascontiguousarray(s.reshape(self.size, -1))
        if self._lattice is not None:
            s = np.tile(s, (len(self._lattice.near_shifts), 1))
        if self._order is not None:
            s = s[self._order]
        result = out if out.flags.c_contiguous and together == 1 else np.zeros(
            (self.targets, self.fmm._columns, together), dtype=out.dtype)
        self._library.call("fmmgen_solve", self._handle, s.view(np.float64),
                           result.reshape(self.targets, -1).view(np.float64), method)
        if result is not out:
            out[:] = result[:, :, :sets].transpose(0, 2, 1)

    def __del__(self):
        if self._handle:
            with self._library.lock:
                self._library.lib.fmmgen_destroy(self._handle)
            self._handle = None
