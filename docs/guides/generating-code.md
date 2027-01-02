# Generating code

`fmmgen.FMM` generates, compiles and runs everything for you. To use the operators in a program of your own, write them to
files instead, in C, C++, Fortran 90, Vulkan compute shaders or CUDA. The Cartesian operators, for any kernel, come in
all of these:

| Backend | C and C++ | Fortran 90 | Vulkan | CUDA |
|---|---|---|---|---|
| Cartesian | yes | yes | M2L and P2P | yes, not yet run on a GPU |
| spherical | yes | yes | M2L and P2P | no |
| kernel-independent | the kernel, for the solver in `examples/kifmm` | no | all stages | no |
| interpolation | the kernel, for the solver in `examples/kifmm` | no | all stages | no |

Generating operators is a single function call. Here's the minimum needed to get
order-10 potential operators for monopole sources, as C code with a Cython wrapper you
can call straight from Python:

```python
import fmmgen

fmmgen.generate_code(order=10, module_name="operators", source_order=0,
                     potential=True, field=False, cython=True)
```

## Settings, and calling the operators from Python

The most used ones. [Options](../options.md#generating-code) has them all.

```python
import fmmgen
import numpy as np

# Order of the multipole expansion
order = 10
# Order of the sources (i.e. monopole = 0, dipole = 1)
source_order = 0

# This module name is used to label the source files, so
# with this, we get output of 'operators.c' and 'operators.h'
module_name = "operators"

# Set whether ultimately, the field or potential are to be calculated.
# Note that calculating the field constrains the operator functions;
# no 0th order function is generated for the particle-to-multipole
# (P2M) operator.
potential = True
field = False

# Choose a language ('c', 'c++' or 'fortran'). 'fortran' writes <name>.f90, a Fortran 90
# module, and does not support cython, atomic or precision='float'.
language = 'c'

# Choose the floating point precision of the generated code ('double' or 'float')
precision = 'double'

# Choose whether to enable the common-subexpression elimination optimisation:
CSE = True

# Choose at what order expressions like x*x*x*x*x are converted to pow(x, 5)
minpow = 5

# Enable/disable generation of Cython code to allow the use of the functions from Python
# (building it needs Cython: pip install "fmmgen[cython]"):
cython = True

# Wrap generated accumulation statements (e.g. 'M[0] += ...') in
# '#pragma omp atomic', so the operators are safe to call from multiple
# OpenMP threads accumulating into the same array. Requires an
# OpenMP-capable compiler if enabled.
atomic = False

# Exploit the harmonicity of the Laplace Green's function: at order p there
# are only 2p - 1 independent derivatives, so some are computed as
# combinations of others, reducing the operation count of the M2L operator.
harmonic_derivs = True

# Store multipole and local expansions in the trace-free ("harmonic
# compression") basis, which has (p+1)^2 coefficients rather than the
# Nterms(p) = C(p+3,3) of the uncompressed form. This substantially reduces
# the cost of M2L, the dominant operator at high expansion order, at the
# cost of extra work in S2M/M2M/L2P. See fmmgen.harmonic for the underlying
# identity, and REFERENCES.md. `generate` does the same for any kernel with a
# `pde`, such as Yukawa's.
compress = False

# Where the operators should run. "cuda" writes CUDA '__device__' functions instead of plain
# C/C++, and is not compatible with cython=True. ("cpu", "vulkan") adds Vulkan compute shaders.
targets = "cpu"

fmmgen.generate_code(order, module_name,
                     precision=precision,
                     cython=cython,
                     CSE=CSE,
                     source_order=source_order,
                     minpow=minpow,
                     potential=potential,
                     field=field,
                     language=language,
                     atomic=atomic,
                     harmonic_derivs=harmonic_derivs,
                     compress=compress,
                     targets=targets)


# When Cython generation is enabled, it is possible to use the operator functions
# directly from Python by importing them with pyximport. These have the same
# API as the C code that is exported.
import pyximport
pyximport.install()
import operators_wrap as fmm

# To calculate the multipole moments of a charge q located at (0, 0, d)
# about the origin, for example, you can use the following:
d = 2.0
q = 3.0
# Position of the charge:
r = np.array([0.0, 0.0, d])
# Number of entries in a multipole array for quadrupoles:
Nterms = fmmgen.utils.Nterms(2)

# Multipole input array:
Q = np.zeros(Nterms)
Q[0] = q
# Multipole output array:
M = np.zeros(Nterms)
fmm.M2M(*r, Q, M, 2)
print(M)
# Expected output:
#
# M = [3.0,            [monopole moment]
#      0.0, 0.0, 6.0,  [x, y, z dipole moments]
#      0.0, 0.0, 0.0,
#      0.0, 0.0, 6.0]  [xx, xy, xz, yy, yz, zz quadrupole moments]
#
```

## Using them in a tree code

We suggest looking in the `examples` folder for a fully functioning OpenMP-parallelised
implementation of the FMM and Barnes-Hut methods using the code generated operators,
which works for Coulomb, dipole, and higher order sources; all that needs to be done is
change the `source_order` parameter. By making other changes in the `example.py` file,
one can enable or disable optimisations, which affects the run time significantly for
some compilers. `examples/fortran` holds the same example in Fortran 90, which uses
`language='fortran'` to generate its operators.

## Several sets of sources at once

With `vectors=4`, every function does four sets of sources at the same points in one call:

```python
fmmgen.generate(kernel, 6, "operators", language="c++", vectors=4)
```

The numbers of the sets lie next to each other in every array, so what was `M[i]` is `M[4*i + v]` for set `v`, and the same goes
for `S`, `L` and `F`. In Fortran the arrays are `M(4, *)`. Only `P2P_batch` takes them as one long list, in the same order.

Operators are linear in these arrays, so the geometry is computed once, and the rest with SIMD instructions across the sets. In
C and C++ this needs GCC or Clang, whose vector types it uses. The header defines:

| | |
|---|---|
| `FMMGEN_VECTORS` | the number of sets |
| `FMMGEN_SOURCESIZE`, `FMMGEN_OUTPUTSIZE` | numbers for each source and each target, of all sets together |
| `FMMGEN_MULTIPOLESIZE` and the other tables | numbers in an array for one set |
| `FMMGEN_LANES` | how many sets one SIMD instruction does |

Which width is fastest depends on the processor, so that is chosen when you compile: two numbers in double precision, or four
if the compiler targets AVX. Define `FMMGEN_LANES` yourself for another power of two. Eight suits AVX-512, which some processors
slow down for, so it is not used unless you ask:

```bash
g++ -O3 -march=native -DFMMGEN_LANES=8 -c operators.cpp
```

With `targets=("cpu", "vulkan")` the shaders take the same arrays, for 2, 4 or 8 sets. P2P does all sets in one invocation, and M2L
has one for each cell and set, as the expansions of several do not fit in the registers of a GPU.

## Faster generation and compilation

Generating and compiling high orders is expensive: both grow by roughly 2x per order, and order 8
takes tens of seconds for each step (timings vary a lot with the machine and compiler). Three
backwards-compatible options of `generate_code` help, none of which change the generated
operators:

- `jobs=N` (0 for all CPUs) builds and prints the operators in parallel worker processes.
- `split=True` writes each operator to its own file, `<name>_<operator>.cpp` (for example
  `operators_M2L_8.cpp`), so `make -j` can compile them concurrently; `<name>.cpp` keeps only the order-dispatch wrappers.
  It works for every C and C++ generator: also `generate_kernel_code`, and the spherical backend with
  `unroll=True` (its loop code is one small file). The manifest of `generate` lists the files.
- `cache_dir` stores each order's generated text (JSON), so raising `order` only generates the new
  orders. The default, `"auto"`, uses a private per-user directory in the system temporary
  directory (`fmmgen-<uid>`); give a path to use another, or `None` to turn caching off.

The generated operators are scalar straight-line code, so in our tests compiling them with `-O1`
was noticeably quicker than `-O3` with no measurable change in run time. This may differ with
your compiler, so check it on yours. `examples/Makefile` compiles the operators with `OPFLAGS`
(`-O1` by default; set `OPFLAGS=${CXXFLAGS}` to use the same flags as everything else), and
`make generate` uses all three options.

In general, we do not recommend the use of the GNU compiler for this; in testing we find
that the performance of the methods is significantly worse than when compiled with the
Intel compiler. This has a side effect: we find that the symbolic algebra optimisations
have less of an effect on performance with the Intel compiler, which can factor
expressions more effectively to avoid repeated computations than the GNU compiler at
high optimisation levels.

## Backends and the manifest

`fmmgen.generate(kernel, order, name, backend="cartesian", language="c")` is the front door for
any kernel, scalar or tensor-valued. A *backend* decides how the kernel becomes operators. `generate` writes `<name>.json` next to the
sources, a manifest listing the files, the functions, the array sizes per order, the channels and
the dependencies, so a driver can check what was generated:

```python
import fmmgen
from fmmgen.kernel import yukawa

man = fmmgen.generate(yukawa(1.0), 8, "yukawa", orders=[2, 4, 6, 8], language="c++")
man.layouts[4]            # {'multipole': 35, 'local': 35, 'source': 1, 'output': 4}
fmmgen.recommend(fmmgen.Problem(yukawa(1.0)), [4, 8])   # advice per order, never a silent choice
```

The Cartesian backend picks the fastest generator that applies. The Laplace kernel 1/r in three
dimensions goes through `generate_code` (harmonic-aware derivative tensors); every other kernel goes
through `generate_kernel_code`. Both emit the same operators with the same array layouts, and the manifest
records the choice as `options["engine"]`. These variants are emitted alongside the full operators when asked
for, and listed with their layouts under `variants` in the manifest:

- `planar=True` (any three-dimensional kernel): sources and targets confined to the z = 0 plane, with
  moments still full 3D. Operators `S2Mxy_p`, `M2Lxy_p`, ... , `P2Pxy`, `P2P_batchxy` take smaller arrays
  (n_z <= source order for the multipole array, n_z <= 1 for the local array, or 0 without the field, or 2 with its gradient). It is
  also an option of `generate_code` and `generate_kernel_code`, and so of vector and separable kernels.
- `planar="in-plane"`: the same for moments in the plane too, so that n_z = 0 is enough. Every function, also the ones
  not for the plane, takes sources without components out of it: two numbers for a dipole.
- `compress=True` (1/r, and kernels with a `pde`): [compressed](../methods/cartesian.md#compressed-expansions) operators `S2Mc_p`, ... with
  (p+1)^2 coefficients if the equation is of second order.

With `far_kernel`, the direct sums, `P2P` and `P2P_batch`, use `kernel` and everything else uses `far_kernel`:

```python
from fmmgen.kernel import power_law, softened_power

fmmgen.generate(softened_power(0.01), 8, "gravity", far_kernel=power_law(1), language="fortran")
```

[Kernels](kernels.md#a-simpler-kernel-far-away) says when that is a good idea.

### CPU and GPU from one call

`targets=("cpu", "vulkan")`, on `generate` or `generate_code`, also writes the M2L and P2P operators as
Vulkan compute shaders. They are printed from the same expressions as the C or C++ operators, so the two
share their expansions coefficient for coefficient: one program can use both, or choose at runtime.

```python
fmmgen.generate_code(8, "operators", CSE=True, minpow=11, harmonic_derivs=True, compress=True,
                     language="c++", targets=("cpu", "vulkan"))
```

This writes `operators.{h,cpp}` exactly as without the option, plus `operators_*.comp` and
`operators_vulkan.h`. [the examples](https://github.com/rpep/fmmgen/tree/master/examples) shows how to build and run the example FMM with them, on macOS
(through MoltenVK) or elsewhere. The shaders are single precision. They work for any
kernel of two or three dimensions with one channel, in any units.

`targets="cuda"` writes the same operators as CUDA `__device__` functions instead, to call from kernels of your own.
There is no CUDA driver yet (see `TODO.md`).

`FMMGEN_MAXORDER` is an exclusive bound in both generators, so a driver loops
`order < FMMGEN_MAXORDER`.

The spherical-harmonic backend (`backend="spherical"`, Laplace charges or dipoles) uses (p+1)^2 real coefficients
per expansion, an O(p^4) M2L or an O(p^3) rotation-based one (`m2l="rotation"`, or the cached
`M2Lrot_setup_p`/`M2Lrot_apply_p` pair for a uniform tree), and keeps improving at orders where the Cartesian
operators are impractical to generate. In our single-thread micro-benchmarks (worst-case geometry, signed
random charges, a shared machine, timings good to about 20%) the Laplace Cartesian operators were faster at
moderate accuracy, about 3e-4 and looser, and the spherical ones were the only way to 1e-6 and 1e-8, so use
`fmmgen.recommend` as a starting point, not as a verdict, and measure on your own tree. `planar=True` works
here too: for charges in the z = 0 plane, and dipoles with `planar="in-plane"`, the coefficients with n + |m| odd vanish, so the planar expansions hold
(p+1)(p+2)/2 entries, the O(p^4) operators do about a quarter of the work and the z field is exactly zero (the
rotation-based M2L has no planar form, so `M2Lxy_p` is the plain sum). There is no compressed variant, since the
expansion is already trace-free.

The kernel-independent backend (`backend="kernel-independent"`) writes a header with the kernel as a C function, and
shaders with `targets="vulkan"`. It has no operators to call one at a time: `examples/kifmm` has its drivers.

`backend` may also be a mapping, `{4: "cartesian", "default": "other"}`, to use different backends at
different orders. Backends coexist: in a mixed build each backend writes `<name>_<backend>.*` with its
functions prefixed `<backend>_`, so everything links into one program. Backends are registered with
`register_backend`. `examples/kernels` generates a non-Laplace kernel in C++ and Fortran 90 and
checks it against direct summation, and `docs/design/backends-and-passes.md` is the draft design for
tree-level passes and FFT-based backends.
