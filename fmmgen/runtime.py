"""Run the generated FMM from Python, on NumPy arrays.

    import fmmgen

    fmm = fmmgen.FMM(order=6)                    # generate and compile (cached)
    phi, field = fmm(positions, charges)         # potential and -grad(potential)

    tree = fmm.build(positions)                  # or build the tree once ...
    phi, field = tree(charges)                   # ... and solve many times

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
import shlex
import shutil
import subprocess
import sys
import tempfile
import threading
from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stdout
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import sympy as sp

__all__ = ["FMM", "Tree", "Target", "available_targets", "cache_directory"]

_PACKAGE = Path(__file__).resolve().parent
_SOURCES = ("tree.cpp", "calculate.cpp", "utils.cpp", "variant.cpp")
_HEADERS = ("tree.hpp", "calculate.hpp", "utils.hpp", "variant.hpp")
_VULKAN = ("vulkan/vulkan_fmm.cpp", "vulkan/vulkan_fmm.hpp")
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


def _cache_key(kernel, options, cc, extra):
    h = hashlib.sha256()
    for f in sorted(_PACKAGE.glob("*.py")):
        h.update(f.read_bytes())
    for name in (*_SOURCES, *_HEADERS, *_VULKAN, "capi.cpp", "serial/omp.h"):
        h.update(_cpp(name).read_bytes())
    described = None
    if kernel is not None:
        pde = sorted((k, str(v)) for k, v in (kernel.pde or {}).items())
        described = (sp.srepr(kernel.expr), sp.srepr(kernel.variables), pde, kernel.method)
    h.update(repr((described, sorted(options.items()), cc, extra, _machine(), sp.__version__)).encode())
    return h.hexdigest()[:32]


def _compile(d, kernel, options, cc, vulkan):
    """Generate the operators in d and build library.so there."""
    from .backend import generate
    from .kernel import Kernel

    if kernel is None:
        x, y, z = sp.symbols("x y z")
        kernel = Kernel(1 / sp.sqrt(x**2 + y**2 + z**2), (x, y, z), name="laplace")
    kw = dict(compress=options["compress"]) if options["compress"] else {}
    if vulkan:
        kw["targets"] = ("cpu", "vulkan")
    with open(os.devnull, "w") as quiet, redirect_stdout(quiet):
        generate(kernel, options["order"], "operators", orders=[options["order"]], language="c++",
                 source_order=options["source_order"], potential=options["potential"], field=options["field"],
                 planar=options["dim"] == 2, src_dir=str(d), include_dir=str(d), manifest=False, **kw)

    sources = [_cpp(n) for n in (*_SOURCES, "capi.cpp")]
    flags, link = [*cc.flags, f"-I{d}", f"-I{_cpp('tree.hpp').parent}"], list(cc.link)
    if vulkan:
        _, vk_flags, vk_link = _find_vulkan()
        sources.append(_cpp("vulkan/vulkan_fmm.cpp"))
        flags += ["-DFMMGEN_VULKAN", *vk_flags]
        link += vk_link

    def run(command):
        r = subprocess.run([str(c) for c in command], cwd=d, capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(f"compilation failed: {shlex.join(map(str, command))}\n{r.stderr[-4000:]}")

    with ThreadPoolExecutor(max_workers=min(8, os.cpu_count() or 1)) as pool:
        if vulkan:
            glslc = os.environ.get("GLSLC", "glslc")
            list(pool.map(lambda f: run([glslc, "-O", "-mfmt=c", f, "-o", f"{f}.inc"]), sorted(d.glob("*.comp"))))
        # -O1 for the operators, as in examples/Makefile: long straight-line code gains nothing from -O3.
        jobs = [("-O3", s, d / f"{s.stem}.o") for s in sources] + [("-O1", d / "operators.cpp", d / "operators.o")]
        list(pool.map(lambda j: run([cc.path, *flags, j[0], "-c", j[1], "-o", j[2]]), jobs))
    run([cc.path, *cc.flags, "-shared", *(j[2] for j in jobs), "-o", "library.so", *link])


class _Library:
    def __init__(self, path):
        self.lib = ctypes.CDLL(str(path))
        self.lock = threading.Lock()   # see capi.cpp
        array = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
        error = [ctypes.c_char_p, ctypes.c_size_t]
        self.lib.fmmgen_create.argtypes = [
            ctypes.POINTER(ctypes.c_void_p), ctypes.c_int, array, ctypes.c_size_t, ctypes.c_size_t, ctypes.c_size_t,
            ctypes.c_double, ctypes.c_int, ctypes.c_int, *error]
        self.lib.fmmgen_solve.argtypes = [ctypes.c_void_p, array, array, ctypes.c_int, *error]
        self.lib.fmmgen_destroy.argtypes = [ctypes.c_void_p]
        self.lib.fmmgen_destroy.restype = None

    def call(self, name, *args):
        error = ctypes.create_string_buffer(1024)
        with self.lock:
            if getattr(self.lib, name)(*args, error, len(error)):
                raise RuntimeError(error.value.decode(errors="replace"))


_LIBRARIES = {}
_BUILDING = threading.Lock()


def _library(kernel, options, vulkan):
    cc = _find_compiler()
    if cc is None:
        raise RuntimeError(f"cannot compile the operators: {available_targets()['cpu'].detail}")
    if kernel is not None and (kernel.derivs or kernel._radial_derivs_fn):
        key = None   # Python hooks cannot be hashed reliably: build afresh
    else:
        key = _cache_key(kernel, options, cc, _find_vulkan()[1:] if vulkan else None)
    with _BUILDING:
        if key in _LIBRARIES:
            return _LIBRARIES[key]
        cached = _private_cache() / f"{key}.so" if key else None
        if cached is None or not cached.exists():
            with tempfile.TemporaryDirectory() as tmp:
                _compile(Path(tmp), kernel, options, cc, vulkan)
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

    kernel: a scalar, three-dimensional `fmmgen.Kernel`. Default: Laplace, 1/r.
    order: expansion order. Higher is more accurate and slower.
    source_order: 0 for charges, 1 for dipoles, 2 for quadrupoles, ...
    potential, field: what to compute; the field is minus the gradient of the potential.
    dim: 3, or 2 for points in the plane z = 0 (the kernel, and dipole moments, stay three-dimensional).
    target: "cpu", or "vulkan" to run the expensive stages on a GPU in single precision (Laplace only).
    accurate: with target="vulkan", reduce the single precision error, at some cost in speed.

    The first use of a combination generates and compiles the operators, which takes from seconds to
    minutes, growing quickly with the order; after that they are loaded from `cache_directory()`.
    """

    def __init__(self, order=6, kernel=None, *, source_order=0, potential=True, field=True, dim=3, target="cpu",
                 accurate=False):
        from .backend import _is_laplace
        from .kernel import Kernel

        if kernel is not None and not (isinstance(kernel, Kernel) and kernel.dim == 3):
            raise TypeError("kernel must be a scalar, three-dimensional fmmgen.Kernel")
        if dim not in (2, 3):
            raise ValueError("dim must be 2 or 3")
        if not (potential or field):
            raise ValueError("at least one of potential and field is needed")
        if order < source_order + 1:
            raise ValueError(f"order must be at least {source_order + 1} for source_order={source_order}")
        if target not in ("cpu", "vulkan"):
            raise ValueError("target must be 'cpu' or 'vulkan'")
        if accurate and target != "vulkan":
            raise ValueError("accurate applies to target='vulkan': the CPU is already double precision")
        if kernel is not None and _is_laplace(kernel):
            kernel = None
        if target == "vulkan":
            if kernel is not None:
                raise NotImplementedError("target='vulkan' supports the Laplace kernel only")
            status = _find_vulkan()[0]
            if not status:
                raise RuntimeError(f"target='vulkan' is not available: {status.detail}")
        self.order, self.kernel, self.source_order, self.dim = order, kernel, source_order, dim
        self.potential, self.field, self.target, self.accurate = potential, field, target, accurate
        # The trace-free operators are the faster ones, where they exist.
        self._compress = kernel is None and source_order <= 1 and dim == 3
        options = dict(order=order, source_order=source_order, potential=potential, field=field, dim=dim,
                       compress=self._compress)
        self._library = _library(kernel, options, target == "vulkan")

    @property
    def source_size(self):
        """Numbers per source: 1 for charges, 3 for dipoles, 6 for quadrupoles, ..."""
        return (self.source_order + 1) * (self.source_order + 2) // 2

    def build(self, positions, *, theta=0.4, ncrit=64):
        """Build a tree over `positions`, (n, dim), to solve for many sets of sources.

        theta: opening angle; smaller is more accurate and slower. ncrit: most particles in a leaf.
        """
        return Tree(self, positions, theta, ncrit)

    def __call__(self, positions, sources, *, theta=0.4, ncrit=64):
        """Build a tree and solve once. See `build` and `Tree`."""
        return self.build(positions, theta=theta, ncrit=ncrit)(sources)


class Tree:
    """A tree over fixed positions, from `FMM.build`. Call it with sources to solve."""

    _handle = None

    def __init__(self, fmm, positions, theta, ncrit):
        x = np.ascontiguousarray(positions, dtype=np.float64)
        if x.ndim != 2 or x.shape[1] != fmm.dim:
            raise ValueError(f"positions must have shape (n, {fmm.dim}), not {x.shape}")
        if len(x) == 0 or not np.isfinite(x).all():
            raise ValueError("positions must be finite, and there must be at least one")
        if not theta > 0 or ncrit < 1:
            raise ValueError("theta must be positive and ncrit at least 1")
        # The tree splits a cell until it holds fewer than ncrit particles, which never happens if that
        # many coincide.
        if np.unique(x, axis=0, return_counts=True)[1].max() >= ncrit:
            raise ValueError("ncrit must exceed the number of particles at any one position")
        self.fmm, self.size = fmm, len(x)
        handle = ctypes.c_void_p()
        gpu = 0 if fmm.target == "cpu" else 2 if fmm.accurate else 1
        fmm._library.call("fmmgen_create", ctypes.byref(handle), fmm.dim, x, len(x), ncrit, fmm.order, theta,
                          int(fmm._compress), gpu)
        self._handle = handle

    def __call__(self, sources, method="fmm"):
        """Sum over the sources, (n,) or (n, source_size), at every position, leaving out self-interaction.

        method: "fmm", "barnes-hut", or "direct" for the exact sum. The last two always run on the CPU.
        Returns the potential (n,), the field (n, 3), or both as a tuple, as chosen in `FMM`.
        """
        if method not in _METHODS:
            raise ValueError(f"method must be one of {sorted(_METHODS)}")
        s = np.ascontiguousarray(sources, dtype=np.float64)
        size = self.fmm.source_size
        if s.shape != (self.size, size) and not (size == 1 and s.shape == (self.size,)):
            raise ValueError(f"sources must have shape ({self.size}, {size}), not {s.shape}")
        columns = int(self.fmm.potential) + 3 * int(self.fmm.field)
        out = np.zeros((self.size, columns))
        self.fmm._library.call("fmmgen_solve", self._handle, s, out, _METHODS[method])
        if not self.fmm.field:
            return out[:, 0]
        if not self.fmm.potential:
            return out
        return out[:, 0], out[:, 1:]

    def __del__(self):
        if self._handle:
            with self.fmm._library.lock:
                self.fmm._library.lib.fmmgen_destroy(self._handle)
            self._handle = None
