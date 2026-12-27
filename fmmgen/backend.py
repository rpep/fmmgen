"""Pluggable backends: how a kernel is turned into FMM operators.

A `Kernel` (or `VectorKernel`) says *what* is summed; a `Backend` decides *how*
(Cartesian Taylor, spherical harmonics, kernel-independent, ...). The tree code
needs only the manifest that `generate` writes next to the sources: function
names, array sizes per order, channels, dependencies.

    from fmmgen import Kernel, generate
    man = generate(Kernel(...), 8, "ops", backend="cartesian", language="c")
    fmmgen.recommend(Problem(kernel), [4, 8, 12])      # advice per order; you decide

Operator tiers
--------------
* "operator": per-displacement calls (`S2M_p(x, y, z, S, M)`, `M2L_p(x, y, z, M, L)`, ...),
  as the Cartesian output always had.
* "batch": `M2L_batch`-style calls over many pairs, for backends that amortise a
  transform across offsets (FFT or rotation based). Declared in the manifest;
  no backend implements it yet, but the contract is reserved so adding one does
  not change this module.
* "pass": whole-tree stages, with no per-displacement functions to call. The
  kernel-independent backend is one: its driver is examples/vulkan/kifmm.cpp.
"""
from dataclasses import dataclass, field
import json
import os

import sympy as sp

from .utils import batch_kinds, output_size, source_orders, source_size

from .kernel import near_field
from .sh_vulkan import MAX_ORDER

__all__ = ["Problem", "Layout", "Manifest", "Backend", "CartesianBackend", "SphericalBackend",
           "KernelIndependentBackend", "register_backend", "backends", "get_backend", "recommend", "generate"]


@dataclass(frozen=True)
class Problem:
    """What to generate: a scalar kernel with `nchannels` channels, and sources of one order, or of several:
    (0, 1) is a charge and a dipole each."""

    kernel: object
    source_order: int = 0
    nchannels: int = 1
    potential: bool = True
    field: bool = True
    gradient: bool = False  # of the field

    @property
    def source_orders(self):
        return source_orders(self.source_order)


@dataclass(frozen=True)
class Layout:
    """Array lengths (in doubles) at expansion order p, so tree code never assumes a basis."""

    multipole: int
    local: int
    source: int  # coefficients of one source (all channels)
    output: int  # entries of F for one target (all channels)


@dataclass
class Manifest:
    backend: str
    kernel: str
    language: str
    orders: list
    source_order: int
    nchannels: int
    tiers: list
    files: list
    functions: list
    layouts: dict
    dependencies: list = field(default_factory=list)
    groups: list = field(default_factory=list)  # one sub-manifest per scalar group of a vector kernel
    prefix: str = ""  # prepended to every function name
    by_order: dict = field(default_factory=dict)  # order -> backend name (parts of a mixed build)
    parts: list = field(default_factory=list)  # one sub-manifest per backend of a mixed build
    options: dict = field(default_factory=dict)  # backend-specific facts a driver may need (see the backend)
    variants: dict = field(default_factory=dict)  # variant name -> {order: layout}: "compressed", "planar"

    def to_dict(self):
        return {k: v for k, v in self.__dict__.items()}

    def write(self, path):
        with open(path, "w") as fh:
            json.dump(self.to_dict(), fh, indent=2, sort_keys=True)


class Backend:
    """One way to represent a cell, for example by Taylor coefficients: what it can do, and the code for it.

    A method of your own is a subclass with at least `name`, `layout` and `generate`. After `register_backend`,
    `fmmgen.generate` and `fmmgen.FMM` take its name as they do those of the built-in ones. The rest has defaults.
    """

    name = "backend"
    tiers = ("operator",)
    dependencies = ()
    # Does `generate` take near_kernel=, another one for direct sums? A "grid" solver then has fmmgen_shortest_far too.
    supports_near_kernel = False
    supports_prefix = False  # can emit functions under a prefix, so it can coexist with other backends

    # Where does `generate` take vectors=, for that many sets of sources at once? Elsewhere they go one after the other.
    # -DFMMGEN_LANES=n in `compile_flags` changes how many of them its code does with one SIMD instruction.
    vector_targets = ()

    # What `FMM` runs it with. "free": examples/tree.cpp, which pairs cells at any offset by an opening angle and calls
    # the generated S2M, M2M, M2L, L2L, L2P, M2P and P2P_batch. "grid": a solver of its own in `sources`, with the
    # C interface of cpp/kifmm_capi.cpp, on an octree whose cells are on a grid. It always gives four columns.
    driver = "free"
    loops = False      # is the generated code loops, which are worth compiling with more optimisation?
    sources = ()       # C++ files to compile with the driver, for "grid": in the package, or absolute paths
    gpu_sources = ()   # more of them, for target="vulkan"

    def supports(self, problem, order=None, target=None):
        """(bool, reason why not). order, target: None if it is not known yet, or does not matter."""
        return True, ""

    def cost(self, problem, order):
        """Relative cost estimate used by backend="auto" (lower is better), or None if unknown."""
        return None

    def layout(self, problem, p, variant="full"):
        """The `Layout` at order p."""
        raise NotImplementedError

    def generate(self, problem, order, name, orders=None, language="c", **options):
        """Write the sources; return a Manifest."""
        raise NotImplementedError

    def compressed(self, problem):
        """Whether there are S2Mc, M2Mc, ... with shorter expansions, which `FMM` should use."""
        return False

    def outputs(self, potential, field, gradient):
        """(potential, field, gradient) that the code computes when these are wanted: some need one for another."""
        return potential, field, gradient

    def leaf_size(self, order, target):
        """Most particles in a leaf by default, or 0 if the solver decides."""
        return 64

    def compile_flags(self):
        """More flags for the C++ compiler. Raise RuntimeError if something that it needs is missing."""
        return ()


def _is_laplace(kernel):
    """True if the scalar kernel is exactly 1/|r| in three dimensions (checked numerically)."""
    if kernel.dim != 3:
        return False
    # At many scales: a screened or softened kernel is 1/r far from, or close to, its own length.
    for scale in (10.0**k for k in range(-15, 16, 3)):
        pt = tuple(scale * c for c in ((0.7, -0.4, 0.9) if scale < 1 else (-1.3, 0.2, 2.1)))
        value = complex(kernel.expr.subs(dict(zip(kernel.variables, pt))))
        if abs(value * (sum(c * c for c in pt) ** 0.5) - 1.0) > 1e-12:
            return False
    return True


def _layouts(backend, problem, orders, planar, variant="full"):
    """Those of a variant for each order, with the sources of planar="in-plane" if it is that."""
    if planar != "in-plane":
        return {p: backend.layout(problem, p, variant).__dict__ for p in orders}
    source = source_size(problem.source_order, planar) * problem.nchannels
    return {p: {**backend.layout(problem, p, planar if variant == "planar" else variant).__dict__, "source": source}
            for p in orders}


class CartesianBackend(Backend):
    """Cartesian Taylor operators, with the fastest generator that applies to the kernel.

    The Laplace kernel 1/r in three dimensions is generated by `generate_code`, which exploits harmonicity
    (cheaper derivative tensors, and the trace-free `compress` variants). Every other kernel goes through
    `generate_kernel_code`, which builds the derivative tensor by a recurrence from the kernel itself. Both
    emit the same operators with the same array layouts, so the choice is invisible to a driver; it is
    recorded in the manifest as `options["engine"]`.

    Variants, emitted alongside the full operators when asked for: `planar=True` (any kernel): sources and
    targets confined to z = 0, operators `S2Mxy_p` ... with smaller arrays; `compress=True` (the Laplace
    kernel, and those with a `pde`): operators `S2Mc_p` ... without what the pde gives, so with (p+1)^2
    coefficients if it is of second order. The manifest lists their layouts under `variants`.
    """

    name = "cartesian"
    supports_prefix = supports_near_kernel = True
    vector_targets = ("cpu", "vulkan")

    def engine(self, problem):
        return "laplace" if _is_laplace(problem.kernel) and problem.nchannels == 1 else "generic"

    def supports(self, problem, order=None, target=None):
        k = problem.kernel
        if not 1 <= k.dim <= 3:
            return False, "dimension must be 1, 2 or 3"
        if k.expr.has(sp.I):
            return False, "complex kernels need the kernel-independent backend, or separate real and imaginary parts"
        if problem.gradient and order is not None and order < problem.source_orders[-1] + 2:
            return False, "the gradient of the field needs an order of at least source_order + 2"
        return True, ""

    def compressed(self, problem):
        from .kernel import compressible

        return self.engine(problem) == "laplace" or compressible(problem.kernel)

    def layout(self, problem, p, variant="full"):
        from .kernel import nterms, planar_sizes, source_indices

        k, s, nch = problem.kernel, problem.source_orders[0], problem.nchannels
        if p < problem.source_orders[-1]:
            raise ValueError("order must be >= source_order")
        out = output_size(k.dim, problem.potential, problem.field, problem.gradient) * nch
        source = source_size(problem.source_order, dim=k.dim) * nch
        if variant == "full":
            return Layout(len(source_indices(k.dim, p, s)) * nch, nterms(k.dim, p - s) * nch, source, out)
        if variant in ("planar", "in-plane"):
            if k.dim != 3:
                raise ValueError("planar variants need a three-dimensional kernel")
            return Layout(*planar_sizes(k.dim, p, problem.source_order, nch, problem.field, variant == "in-plane",
                                        k.profile is not None, problem.gradient), source, out)
        if variant == "compressed":
            from .harmonic import Nkeep
            from .kernel import compressed_sizes

            if self.engine(problem) == "laplace":
                return Layout(Nkeep(p, s), Nkeep(p - s), source, out)
            if not k.pde:
                raise ValueError("compressed variants need the Laplace kernel, or one with a pde")
            return Layout(*compressed_sizes(k, p, s, nch), source, out)
        raise ValueError(f"unknown variant {variant!r}")

    def generate(self, problem, order, name, orders=None, language="c", prefix="", compress=False, planar=False,
                 **options):
        orders = list(orders) if orders is not None else list(
            range(problem.source_orders[-1] + 1 + problem.gradient, order + 1))
        engine, vectors = self.engine(problem), options.get("vectors", 1)
        variants = [v for v, wanted in (("compressed", compress), ("planar", planar)) if wanted]
        layouts = {v: _layouts(self, problem, orders, planar, v) for v in ["full", *variants]}  # validates
        for layout in (every for of in layouts.values() for every in of.values()):
            layout.update({k: v * vectors for k, v in layout.items()})
        targets = options.pop("targets", ("cpu",))
        targets = [targets] if isinstance(targets, str) else list(targets)
        if engine == "laplace":
            from .writer import generate_code

            generate_code(max(orders) + 1, name, orders=orders, language=language, prefix=prefix,
                          source_order=problem.source_order, potential=problem.potential, field=problem.field,
                          gradient=problem.gradient, compress=compress, planar=planar, harmonic_derivs=True,
                          targets=targets,
                          CSE=options.pop("CSE", True), minpow=options.pop("minpow", 64), **options)
        else:
            from .kernel import generate_kernel_code

            generate_kernel_code(problem.kernel, order, name, orders=orders, language=language,
                                 source_order=problem.source_order, nchannels=problem.nchannels,
                                 potential=problem.potential, field=problem.field, gradient=problem.gradient,
                                 prefix=prefix, planar=planar, compress=compress,
                                 targets=targets, **options)
        ext = {"c": ("h", "c"), "c++": ("h", "cpp"), "fortran": (None, "f90")}[language]
        files = [f"{name}.{e}" for e in ext if e]
        if "vulkan" in targets:
            from .vulkan import shader_files

            files += shader_files(name, [f"M2L{v}_{p}" for p in orders
                                         for v in [""] + ["c"] * bool(compress) + ["xy"] * bool(planar)]
                                  + [f"P2P{v}{a}" for v in [""] + ["xy"] * bool(planar) for a in ("", "_accurate")])
        ops = ["S2M", "M2M", "M2L", "L2L", "L2P", "M2P", "P2P"]
        ops = [o for o in ops if o in options.get("operators", ops)]
        suffixes = [""] + (["c"] if compress else []) + (["xy"] if planar else [])
        functions = [f"{prefix}{o}{sfx}_{p}" for p in orders for o in ops if o != "P2P" for sfx in suffixes]
        functions += [f"{prefix}{o}{sfx}" for o in ("P2P", "P2P_batch") if "P2P" in ops
                      for sfx in [""] + (["xy"] if planar else [])]
        if "P2P" in ops and language != "fortran":
            functions += [f"{prefix}P2P_batch{sfx}{kind}" for sfx in [""] + (["xy"] if planar else [])
                          for kind in batch_kinds(problem.source_order).values()]
        if options.get("split"):
            files += [f"{name}_{f}.{ext[1]}" for f in functions]
        return Manifest(self.name, problem.kernel.name, language, orders, problem.source_order, problem.nchannels,
                        list(self.tiers), files, functions,
                        layouts.pop("full"), list(self.dependencies), prefix=prefix,
                        options={"engine": engine, "compress": compress, "planar": planar, "targets": targets,
                                 **({"vectors": vectors} if vectors > 1 else {})},
                        variants=layouts)


class SphericalBackend(Backend):
    """Spherical-harmonic operators for the Laplace kernel 1/r (see `fmmgen.sh`).

    (p+1)^2 real coefficients per expansion instead of the Cartesian (p+1)(p+2)(p+3)/6, an O(p^4) M2L
    or an O(p^3) rotation-based one (`m2l="rotation"`, or the cached `M2Lrot_setup_p`/`M2Lrot_apply_p`
    pair), and accuracy that keeps improving to 1e-8 and beyond, which the Cartesian operators reach only
    at orders that take hours to generate. At moderate accuracy (about 3e-4 and looser) the Laplace-tuned
    Cartesian operators are faster, so which backend is better depends on the order: see `recommend`.

    Options: `m2l` ("plain" or "rotation"), `trunc` ("box" or "total"), `unroll`, `max_unroll`; see
    `fmmgen.sh.generate_sh_code`. Cartesian-only options (CSE, minpow, horner) are ignored.

    `planar` also emits the planar variants (`S2Mxy_p` ...) for the z = 0 plane: for charges, and for dipoles with
    "in-plane", (p+1)(p+2)/2
    coefficients per expansion, listed under `variants` in the manifest. There is no compressed variant, since
    the expansion is already trace-free: asking for one is an error.

    `targets` has "vulkan" for shaders that do M2L and P2P on the GPU, up to order 16 (`fmmgen.sh_vulkan`).
    """

    name = "spherical"
    supports_prefix = supports_near_kernel = True
    dependencies = ("libm",)
    loops = True
    _IGNORED = ("CSE", "minpow", "horner", "report")

    def supports(self, problem, order=None, target=None):
        if not _is_laplace(problem.kernel):
            return False, "only the three-dimensional Laplace kernel 1/r"
        if problem.source_orders[-1] > 2 or problem.nchannels != 1:
            return False, "charges, dipoles and quadrupoles only (source orders up to 2, one channel)"
        if not problem.potential or (problem.gradient and not problem.field):
            return False, "always computes the potential, and the field with its gradient"
        if target == "vulkan" and order is not None and order > MAX_ORDER:
            return False, f"needs an order of at most {MAX_ORDER} on the GPU: single precision gains nothing beyond"
        if problem.gradient and order is not None and order < problem.source_orders[-1] + 2:
            return False, "the gradient of the field needs an order of at least source_order + 2"
        return True, ""

    def outputs(self, potential, field, gradient):
        return True, field or gradient, gradient   # each comes on the way to the next

    def layout(self, problem, p, variant="full"):
        if p < 1:
            raise ValueError("order must be >= 1")
        source, out = source_size(problem.source_order), output_size(3, True, problem.field, problem.gradient)
        if variant in ("planar", "in-plane") and problem.field and (
                variant == "in-plane" or problem.source_orders == (0,)):
            return Layout((p + 1) * (p + 2) // 2, (p + 1) * (p + 2) // 2, source, out)
        if variant not in ("full", "planar", "in-plane"):
            raise ValueError(f"the spherical backend has no {variant!r} variant")
        return Layout((p + 1) ** 2, (p + 1) ** 2, source, out)

    def generate(self, problem, order, name, orders=None, language="c", prefix="", compress=False, planar=False,
                 **options):
        from .sh import generate_sh_code, rot_size

        ok, why = self.supports(problem)
        if not ok:
            raise ValueError(f"spherical backend: {why}")
        if compress:
            raise ValueError("the spherical backend has no compressed variant: its expansion is already trace-free")
        orders = sorted(orders) if orders is not None else list(range(1, order + 1))
        opts = {k: v for k, v in options.items() if k not in self._IGNORED}
        report = generate_sh_code(max(orders) + 1, name, orders=orders, language=language, prefix=prefix,
                                  planar=planar, source_order=problem.source_order, field=problem.field,
                                  gradient=problem.gradient, **opts)
        files = [os.path.basename(f) for f in [report["header"]] + report["sources"]] + report["shaders"]
        info = {"m2l": opts.get("m2l", "plain"), "trunc": opts.get("trunc", "box"), "unroll": report["unroll"],
                "planar": planar, "rotation_table_size": {p: rot_size(p) for p in orders}}
        variants = {"planar": _layouts(self, problem, orders, planar, "planar")} if planar else {}
        return Manifest(self.name, problem.kernel.name, language, orders, problem.source_order, 1,
                        list(self.tiers), files, report["functions"],
                        _layouts(self, problem, orders, planar),
                        list(self.dependencies), prefix=prefix, options=info, variants=variants)


class KernelIndependentBackend(Backend):
    """The kernel-independent FMM (see `fmmgen.kifmm`), with FFT-based M2L.

    For the fundamental solution of laplacian(G) + c G = 0: Laplace, Yukawa and Helmholtz, whose kernel
    exp(i k r) / r is complex and takes complex sources. Sources are charges, dipoles or higher multipoles.
    The order is the number of points along the edge of a cell's surface, so it is not comparable with the
    order of the other backends: 6 gives about 1e-6.
    Targets: "cpu" (the default), in double precision, and "vulkan", in single precision.

    It has no operators to call one at a time. examples/kifmm/ has its drivers, which
    build a tree of their own. Lengths in the manifest's layouts are in real numbers.
    """

    name = "kernel-independent"
    tiers = ("pass",)
    supports_near_kernel = True
    dependencies = ("eigen",)
    driver = "grid"
    vector_targets = ("cpu", "vulkan")
    sources = ("kifmm/kifmm.cpp", "kifmm/kifmm_tree.cpp", "kifmm/kifmm_operators.cpp", "kifmm_capi.cpp")
    gpu_sources = ("kifmm/vulkan_kifmm.cpp",)

    def compile_flags(self):
        from .runtime import _find_eigen

        flags = _find_eigen()
        if flags is None:
            raise RuntimeError("backend='kernel-independent' needs Eigen: run git submodule update --init, or set "
                               "EIGEN3_INCLUDE_DIR")
        return flags

    def outputs(self, potential, field, gradient):
        return True, True, gradient

    def leaf_size(self, order, target):
        return 0 if target == "vulkan" else 128 if order <= 8 else 256

    def supports(self, problem, order=None, target=None):
        from .kifmm import helmholtz_constant

        if problem.nchannels != 1:
            return False, "one channel only"
        if not (problem.potential and problem.field):
            return False, ("generates both the potential and the field: leave one out when compiling, "
                           "with -DFMMGEN_POTENTIAL=0 or -DFMMGEN_FIELD=0, and -DWANT_... for the shaders")
        try:
            helmholtz_constant(problem.kernel)
        except ValueError as e:
            return False, str(e)
        return True, ""

    def layout(self, problem, p, variant="full"):
        from .kifmm import surface_points

        if variant != "full":
            raise ValueError(f"the kernel-independent backend has no {variant!r} variant")
        parts = 2 if problem.kernel.expr.has(sp.I) else 1
        source = source_size(problem.source_order) * parts
        return Layout(surface_points(p) * parts, surface_points(p) * parts, source,
                      output_size(3, gradient=problem.gradient) * parts)

    def generate(self, problem, order, name, orders=None, language="c++", prefix="", src_dir=None, include_dir=None,
                 targets=("cpu",), compress=False, planar=False, near_kernel=None, vectors=1, **options):
        from .kifmm import write_kifmm

        ok, why = self.supports(problem)
        if not ok:
            raise ValueError(f"kernel-independent backend: {why}")
        if compress or planar:
            raise ValueError("the kernel-independent backend has no compressed or planar variants")
        if prefix or language not in ("c", "c++"):
            raise NotImplementedError("the kernel-independent backend has no prefixes, and no Fortran output")
        targets = [targets] if isinstance(targets, str) else list(targets)
        if not targets or set(targets) - {"cpu", "vulkan"}:
            raise ValueError("targets must be 'cpu', 'vulkan' or both")
        orders = sorted(orders) if orders is not None else [order]
        files = write_kifmm(problem.kernel, name, orders, src_dir or include_dir or ".", targets,
                            problem.source_order, near_kernel, problem.gradient, vectors)
        return Manifest(self.name, problem.kernel.name, language, orders, problem.source_order, 1, list(self.tiers),
                        files, [], {p: {k: v * vectors for k, v in self.layout(problem, p).__dict__.items()}
                                    for p in orders},
                        [*self.dependencies, *(["vulkan"] if "vulkan" in targets else [])],
                        options={"targets": targets, **({"vectors": vectors} if vectors > 1 else {})})


class InterpolationBackend(Backend):
    """FMM by interpolation of the kernel (see `fmmgen.interpolation`), with FFT-based M2L.

    For any real three-dimensional kernel that is smooth away from r = 0, with charges or higher multipoles as
    sources. The order is the number of grid points along the edge of a cell, so it is not comparable with
    that of the other backends. `targets` has "vulkan" for compute shaders for the GPU, up to order 8.

    It has no operators to call one at a time. examples/kifmm holds the drivers.
    """

    name = "interpolation"
    tiers = ("pass",)
    supports_near_kernel = True
    driver = "grid"
    sources = ("kifmm/interpolation.cpp", "kifmm/kifmm_tree.cpp", "kifmm_capi.cpp")
    gpu_sources = ("kifmm/vulkan_interpolation.cpp",)

    def compile_flags(self):
        return ("-DFMMGEN_INTERPOLATION",)

    def outputs(self, potential, field, gradient):
        return True, True, gradient

    def leaf_size(self, order, target):
        return 0 if target == "vulkan" else 128 if order <= 8 else 256

    def supports(self, problem, order=None, target=None):
        if problem.kernel.dim != 3 or problem.kernel.expr.has(sp.I):
            return False, "the kernel must be real and three-dimensional"
        if problem.nchannels != 1:
            return False, "one channel only"
        if not (problem.potential and problem.field):
            return False, ("generates both the potential and the field: leave one out when compiling, "
                           "with -DFMMGEN_POTENTIAL=0 or -DFMMGEN_FIELD=0, and -DWANT_... for the shaders")
        if problem.gradient and order is not None and order < 3:
            return False, "the gradient of the field needs an order of at least 3"
        return True, ""

    def layout(self, problem, p, variant="full"):
        if variant != "full":
            raise ValueError(f"the interpolation backend has no {variant!r} variant")
        return Layout(p**3, p**3, source_size(problem.source_order),
                      output_size(3, gradient=problem.gradient))

    def generate(self, problem, order, name, orders=None, language="c++", prefix="", src_dir=None, include_dir=None,
                 targets=("cpu",), compress=False, planar=False, near_kernel=None, **options):
        from .interpolation import write_interpolation

        ok, why = self.supports(problem)
        if not ok:
            raise ValueError(f"interpolation backend: {why}")
        if compress or planar:
            raise ValueError("the interpolation backend has no compressed or planar variants")
        if prefix or language not in ("c", "c++"):
            raise NotImplementedError("the interpolation backend has no prefixes, and no Fortran output")
        targets = [targets] if isinstance(targets, str) else list(targets)
        if not targets or set(targets) - {"cpu", "vulkan"}:
            raise ValueError("the interpolation backend runs on 'cpu' and 'vulkan'")
        orders = sorted(orders) if orders is not None else [order]
        files = write_interpolation(problem.kernel, name, orders, problem.source_order, src_dir or include_dir or ".",
                                    targets, near_kernel, problem.gradient)
        return Manifest(self.name, problem.kernel.name, language, orders, problem.source_order, 1, list(self.tiers),
                        files, [], {p: self.layout(problem, p).__dict__ for p in orders},
                        [*self.dependencies, *(["vulkan"] if "vulkan" in targets else [])],
                        options={"targets": targets})


_REGISTRY = {}


def register_backend(backend):
    _REGISTRY[backend.name] = backend
    return backend


def backends():
    return dict(_REGISTRY)


def get_backend(name):
    try:
        return _REGISTRY[name]
    except KeyError:
        raise ValueError(f"unknown backend {name!r}; registered: {sorted(_REGISTRY)}") from None


register_backend(CartesianBackend())
register_backend(SphericalBackend())
register_backend(KernelIndependentBackend())
register_backend(InterpolationBackend())


def _resolve(problem, backend, orders):
    """{order: Backend} from backend = name | {order or "default": name}; unsupported pairs are errors."""
    spec = backend if isinstance(backend, dict) else {"default": backend}
    unknown = [k for k in spec if k != "default" and k not in orders]
    if unknown:
        raise ValueError(f"backend given for orders {unknown} that are not being generated {list(orders)}")
    out = {}
    for p in orders:
        name = spec.get(p, spec.get("default"))
        if name is None:
            raise ValueError(f"no backend for order {p}: give one or a 'default'")
        b = get_backend(name)
        ok, why = b.supports(problem, p)
        if not ok:
            raise ValueError(f"backend {name!r} does not support this problem at order {p}: {why}")
        out[p] = b
    return out


def recommend(problem, orders):
    """Advice, never a silent choice: for each order, the supporting backends ranked by their cost
    estimate (cheapest first, unknown costs last), as [(name, cost_or_None, reason)]. The caller passes the
    chosen mapping to `generate(backend={order: name, ...})`; the best backend can change with order."""
    table = {}
    for p in orders:
        rows = []
        for b in _REGISTRY.values():
            ok, why = b.supports(problem)
            rows.append((b.name, b.cost(problem, p) if ok else None, "" if ok else why, ok))
        rows.sort(key=lambda r: (not r[3], r[1] is None, r[1] if r[1] is not None else 0))
        table[p] = [(n, c, w) for n, c, w, _ in rows]
    return table


def generate(kernel, order, name, backend="cartesian", source_order=0, nchannels=1, orders=None, language="c",
             manifest=True, far_kernel=None, **options):
    """Generate operators for `kernel`; returns the Manifest.

    backend is a registered name, or a mapping {order: name, "default": name} to use different backends
    at different orders (see `recommend`). Backends coexist: in a mixed build each backend writes its
    own orders to {name}_{backend}.* with every function prefixed "{backend}_" (e.g. cartesian_M2L_4), and
    the manifest lists the parts and which backend serves which order. Backends that cannot emit
    prefixed functions cannot be mixed.
    far_kernel: a kernel for everything that goes through expansions, while direct sums keep `kernel`. The backend then
    has to support only this one. The two have to be close at the distances where a tree code uses expansions.
    A VectorKernel is lowered to its scalar groups, each generated as {name}_g{g}.
    potential, field, gradient: what to compute; the last is of the field, and False by default (see `generate_code`).
    The manifest is also written to {name}.json (in src_dir if given) unless manifest=False.
    """
    from .vector import VectorKernel

    if "near_kernel" in options:
        raise ValueError("give far_kernel, not near_kernel: `kernel` is that for direct sums")
    if far_kernel is not None:
        near_field(far_kernel, kernel)
        options["near_kernel"] = kernel

    def one(pr, nm, base=""):
        if language == "fortran":
            base = ""  # a Fortran group is namespaced by its module, which is named after `nm`
        ords = (list(orders) if orders is not None else
                list(range(pr.source_orders[-1] + 1 + pr.gradient, order + 1)))
        chosen = _resolve(pr, backend, ords)
        for b in chosen.values():
            if far_kernel is not None and not b.supports_near_kernel:
                raise NotImplementedError(f"backend {b.name!r} has no far_kernel")
        opts = {k: v for k, v in options.items() if k not in ("potential", "field", "gradient")}
        names = list(dict.fromkeys(b.name for b in chosen.values()))
        if len(names) == 1:
            opts["prefix"] = base + opts.get("prefix", "")
            return chosen[ords[0]].generate(pr, order, nm, orders=ords, language=language, **opts)
        # mixed build: every backend writes its own orders under its own prefix, so all of it links together
        if "prefix" in opts:
            raise ValueError("prefix cannot be combined with a mixed-backend build (prefixes are the backend names)")
        parts = []
        for bn in names:
            b = get_backend(bn)
            if not b.supports_prefix:
                raise NotImplementedError(f"backend {bn!r} cannot emit prefixed functions, so it cannot be mixed")
            sub = [q for q in ords if chosen[q].name == bn]
            parts.append(b.generate(pr, order, f"{nm}_{bn}", orders=sub, language=language,
                                    prefix=f"{base}{bn}_", **opts))
        return Manifest("mixed", parts[0].kernel, language, ords, pr.source_order, pr.nchannels, ["operator"],
                        [f for m in parts for f in m.files], [], {}, sorted({d for m in parts for d in m.dependencies}),
                        by_order={q: chosen[q].name for q in ords}, parts=[m.to_dict() for m in parts])

    wanted = options.get("potential", True), options.get("field", True), options.get("gradient", False)
    if isinstance(kernel, VectorKernel):
        # each group is its own operator set: distinct files and distinct function prefixes, so the
        # groups of one vector kernel link into a single program
        subs = [one(Problem(g.kernel, g.source_order, g.nchannels, *wanted), f"{name}_g{i}", f"{name}_g{i}_")
                for i, g in enumerate(kernel.groups)]
        man = Manifest(subs[0].backend, kernel.contract, language, subs[0].orders, 0, 0, subs[0].tiers,
                       [f for m in subs for f in m.files], [], {}, [], groups=[m.to_dict() for m in subs])
    else:
        man = one(Problem(kernel if far_kernel is None else far_kernel, source_order, nchannels, *wanted), name)
        if far_kernel is not None:
            man.kernel, man.options["far_kernel"] = kernel.name, far_kernel.name
    if manifest:
        d = options.get("src_dir") or options.get("include_dir") or "."
        man.write(os.path.join(d, f"{name}.json"))
    return man
