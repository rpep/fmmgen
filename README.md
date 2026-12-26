# fmmgen
![Python version](https://img.shields.io/badge/Python-%3E%3D%203.12-brightgreen.svg)
![C++14 version](https://img.shields.io/badge/c%2B%2B-14-brightgreen)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3842591.svg)](https://doi.org/10.5281/zenodo.3842591)
[![Arxiv Paper](https://img.shields.io/badge/arxiv-2005.12351-B31B1B)](https://arxiv.org/abs/2005.12351)
[![.github/workflows/actions.yml](https://github.com/rpep/fmmgen/actions/workflows/actions.yml/badge.svg)](https://github.com/rpep/fmmgen/actions/workflows/actions.yml)

<p align="center">
  <img src="https://raw.githubusercontent.com/rpep/fmmgen/master/assets/quadtree_2d.png" width="60%" alt="Adaptive quadtree over a clustered 2D particle distribution">
</p>
<p align="center"><sub>An adaptive quadtree built from a clustered particle distribution, the kind fmmgen's
generated operators and example tree code operate on.</sub></p>

Hand-deriving Cartesian multipole operators for a Fast Multipole or Barnes-Hut code is
tractable up to about 3rd order for simple monopole sources, and a serious undertaking
beyond that - the algebra gets markedly worse again if your sources are dipoles,
quadrupoles, or higher, which is why most Cartesian FMM/Barnes-Hut implementations
you'll find are stuck at low order and monopole sources only. fmmgen does the derivation
symbolically with SymPy, to whatever expansion order and source order you ask for, and
emits optimized C, C++, Fortran 90, or CUDA code for the result: common-subexpression elimination,
exploitation of the Laplace Green's function's harmonicity, and an optional trace-free
("harmonic compression") basis all reduce the operator's operation count before it ever
reaches your compiler.

Generating the operators is only half the problem, so fmmgen also ships a complete,
OpenMP-parallelised reference implementation of both the FMM and Barnes-Hut tree and
traversal in the `examples` folder, built around the generated operators, that you can
drop straight into your own code rather than writing a tree code from scratch.

fmmgen was originally written as part of the PhD research of Ryan Alexander Pepper at the University
of Southampton, and is described in the accompanying paper (see [References](#references)
below). fmmgen is licensed under the MIT License; packages
of it also contain the headers of Eigen, under the MPL 2.0 and compatible licences.

## Features

- **Arbitrary expansion order and source order.** Ask for order-10 quadrupole operators
  as easily as order-2 monopole ones; fmmgen derives the formulae symbolically rather
  than relying on a table of hand-worked cases.
- **Optimized code generation, not just correct code.** Common-subexpression elimination,
  exploitation of the Laplace Green's function's harmonicity, and an optional trace-free
  ("harmonic compression") basis all cut the operation count of the generated operators,
  particularly for the M2L operator at high order.
- **C, C++, Fortran 90, or CUDA output**, plus an optional Cython wrapper (C/C++) so you can
  call the generated operators directly from Python while prototyping. Fortran output is a
  single free-form F90 module with `implicit none`, and supports everything except
  `cython`, `atomic` and single precision.
- **A simpler kernel far away.** `far_kernel=` takes another kernel for the expansions than for particles that are
  close, for [kernels that become simpler with distance](#a-simpler-kernel-far-away).
- **Runs from Python.** `fmmgen.FMM` compiles the generated operators and the tree code with your C++
  compiler and runs them on NumPy arrays, on the CPU or, through Vulkan, a GPU.
- **A ready-to-use tree code.** The `examples` folder contains a complete,
  OpenMP-parallelised FMM and Barnes-Hut implementation built on the generated
  operators, covering monopole, dipole, and quadrupole sources out of the box, in C++ and
  in Fortran 90 (`examples/fortran`, which gives the same results as the C++ version).
- **Peer-reviewed.** fmmgen is described in an accompanying paper (see
  [References](#references)), and has been cited in published work using it for
  large-scale polarizable force fields.

## Installation

fmmgen requires Python 3.12+ and has few dependencies, the main one being SymPy:

```bash
pip install fmmgen
```

That is all it takes to generate code. To run it from Python as well, you need a C++17 compiler, on Linux
or macOS. Without OpenMP (on a Mac: `brew install libomp`, or `gcc`) it uses a single thread. The compiler
in `CXX` is preferred, if set.

## Running from Python

```python
import numpy as np
import fmmgen

x = np.random.uniform(-1, 1, (100_000, 3))
q = np.random.uniform(-1, 1, 100_000)

fmm = fmmgen.FMM(order=6)     # generates and compiles on first use, then cached
phi, field = fmm(x, q)        # potential, and field = -grad(potential)

tree = fmm.build(x)           # for many sources at fixed positions
phi, field = tree(q)
exact, _ = tree(q, method="direct")

phi = fmmgen.FMM(order=6, field=False)(x, q)   # only one of the two, which is faster
```

`fmmgen.available_targets()` says what this machine can run, and what is missing if it cannot:

```python
>>> fmmgen.available_targets()
{'cpu': Target(available=True, detail='g++-15 (Homebrew GCC 15.2.0) 15.2.0'),
 'vulkan': Target(available=True, detail='Apple M2 Pro')}
```

`FMM(order=6, target="vulkan", accurate=True)` runs the expensive stages on the GPU in single precision; see
`examples/README.md` for what that means for speed and accuracy. It takes any kernel made of functions that a
shader can compute, which excludes only the likes of Bessel functions. The [other backends](#choosing-a-backend)
can be faster or more accurate. `FMM(kernel=...)` takes any scalar
three-dimensional [kernel](#other-kernels), such as `fmmgen.kernel.yukawa(1.0)`, and
`source_order=1` dipoles. Compiled libraries are kept in the user's cache directory, or in
`FMMGEN_CACHE_DIR`.

### Choosing the order and theta

Two settings decide the error of the Cartesian and spherical backends, and most of the time they take:

- `order`: how many terms an expansion keeps.
- `theta`, the opening angle: how close two cells may be, for their size, and still act on each other through expansions.
  Smaller is more accurate and slower. The default is 0.4.

These are for 60000 random charges in a cube and in a thin film (1 : 1 : 0.01), with the Cartesian backend on an M2 Pro.
Errors are those of the field at each particle, relative to the field there: the mean, what 99% of the particles are below,
and the worst particle. Times are for one solve on the CPU, and on the GPU with `accurate=True`.

| | order | theta | CPU | GPU | mean | 99% | max |
|---|---|---|---|---|---|---|---|
| cube | 4 | 0.5 | 32 ms | 7 ms | 9e-4 | 5e-3 | 5e-2 |
| | 4 | 0.4 | 53 ms | 9 ms | 3e-4 | 2e-3 | 1e-2 |
| | 4 | 0.3 | 106 ms | 16 ms | 7e-5 | 4e-4 | 2e-3 |
| | 6 | 0.5 | 52 ms | 10 ms | 1e-4 | 6e-4 | 5e-3 |
| | **6** | **0.4** | 81 ms | 13 ms | 2e-5 | 1e-4 | 9e-4 |
| | 6 | 0.3 | 159 ms | 25 ms | 3e-6 | 2e-5 | 1e-4 |
| | 8 | 0.5 | 104 ms | 27 ms | 1e-5 | 8e-5 | 6e-4 |
| | 8 | 0.4 | 160 ms | 42 ms | 2e-6 | 1e-5 | 7e-5 |
| | 8 | 0.3 | 309 ms | 115 ms | 1e-7 | 7e-7 | 6e-6 |
| film | 4 | 0.4 | 32 ms | 6 ms | 1e-4 | 5e-4 | 6e-3 |
| | 6 | 0.5 | 25 ms | 6 ms | 3e-5 | 2e-4 | 2e-3 |
| | **6** | **0.4** | 36 ms | 7 ms | 8e-6 | 5e-5 | 1e-3 |
| | 6 | 0.3 | 59 ms | 10 ms | 9e-7 | 5e-6 | 4e-5 |
| | 8 | 0.4 | 51 ms | 14 ms | 7e-7 | 4e-6 | 8e-5 |

- **The mean hides the worst particles.** The largest error is some 30 to 120 times the mean. It is often at a particle
  where the field nearly cancels, so that a small error is large beside it: relative to the typical field, the worst one at
  order 6 and `theta=0.4` is 2e-5 in the cube. Decide which of these matters to you.
- **Use order 6 rather than 4 with a smaller `theta`.** It is as accurate at 0.5 as order 4 at 0.3, in half the time.
  Beyond that, a higher order and a smaller `theta` cost about the same on the CPU, and on the GPU a smaller `theta` is
  cheaper.
- **The GPU works in single precision**, so its mean error does not go below about 2e-7. Use the CPU for less.
- **Sums that cancel need more care.** In a neutral periodic film, what is left at some distance from it is much smaller than
  what each charge contributes. The error of the field there, relative to that small rest, was 1e-2 at `theta=0.4` and 1e-6
  at 0.15.

Other points, sources and kernels differ, so measure your own, against direct sums at a sample of the points:

```python
tree = fmmgen.FMM(order=6).build(x)
print(tree.errors(q)["field"])       # whole, mean, median, p99, max, worst

print(fmmgen.compare(x, q, order=[4, 6, 8], theta=[0.5, 0.4, 0.3]))     # errors and times of every combination
print(fmmgen.compare(x, q, order=6, backend=["cartesian", "spherical", "interpolation"]))
```

Both take 1000 points unless you say `samples=`, or `samples=None` for all of them. A sample gives a good mean, but can miss
the worst particles. `compare` takes any options of `FMM` and `build`, and tries every value of those that are lists.

### Other points, and periodic systems

Both of these work with every backend, on the CPU and the GPU:

```python
# Evaluate at other points than the particles. A source exactly at one does not act on it.
phi, field = fmm.build(x, targets=points)(q)

# A film: repeat the particles forever at distances Lx and Ly along x and y.
phi, field = fmm.build(x, period=(Lx, Ly))(q)

# A wire along z, and an array of 11 x 5 dots of which `x` is the one in the middle.
fmm.build(x, period=(None, None, Lz))
fmm.build(x, period=(Lx, Ly), copies=(11, 5))
```

An infinite lattice needs a sum that does not depend on how one goes to infinity. For 1/r, and so for charges
and for dipoles in magnetostatics, that is so in one or two dimensions. In three, the result depends on the shape of
the sample far away, so `period` with three distances is an error unless `copies` makes it finite; kernels that decay
faster, like Yukawa or Lennard-Jones, can repeat in all three. Potentials of charges with 1/r are relative to a
constant, which is 0 if they add up to 0. Fields have no such freedom.

Give each particle once: not on both of two opposite faces that touch when repeated. Copies that are closer than about
the size of the sample are added to the tree, at most 8 for a film that is as long as it is wide, but more if it is
much longer in one direction than its period in another. All others, however many, go through one small grid
(`fmmgen/periodic.py`). They limit the relative accuracy to about 5e-6 at order 4, 2e-7 at 6 and 1e-9 at 10 and above. Solving
for 100,000 dipoles at order 6 takes, in ms on an M2 Pro:

| | no copies | infinite film, gap of 1% | infinite, gap as wide as the sample |
|---|---|---|---|
| Cartesian, CPU | 191 | 253 | 220 |
| kernel-independent, CPU | 77 | 213 | 102 |
| Cartesian, GPU | 16 | 49 | 37 |
| kernel-independent, GPU | 8 | 41 | 30 |

### Choosing a backend

`FMM(..., backend=...)` chooses how a group of particles is represented:

| Backend | Kernels | Sources | Runs on |
|---|---|---|---|
| `"cartesian"` (default) | any | charges, dipoles, ... | CPU, GPU |
| `"spherical"` | Laplace | charges | CPU |
| `"kernel-independent"` | Laplace, Yukawa, Helmholtz | charges, dipoles, ... | CPU, GPU |
| `"interpolation"` | any real one | charges, dipoles, ... | CPU, GPU |

Times for one solve with the default `theta` and `ncrit`, for 100000 random charges in a cube on an M2 Pro (8+4 CPU
cores, 19 GPU cores). The errors are those of the field with the Laplace kernel, against direct summation: for the field
as a whole (root mean square, relative to that of the field), then relative to the field at each particle. Those with
Yukawa are much the same.

| Backend | Order | Laplace | Yukawa | Whole field | Least | Mean | Most |
|---|---|---|---|---|---|---|---|
| Cartesian, CPU | 6 | 137 ms | 508 ms | 3e-6 | 3e-8 | 2e-5 | 1e-3 |
| Cartesian, GPU | 6 | 16 ms | 32 ms | 5e-6 | 9e-8 | 2e-5 | 1e-3 |
| Cartesian, GPU, `accurate=True` | 6 | 20 ms | 36 ms | 3e-6 | 3e-8 | 2e-5 | 1e-3 |
| spherical, CPU | 6 | 307 ms | | 2e-7 | 5e-10 | 2e-6 | 2e-4 |
| spherical, CPU | 10 | 1295 ms | | 5e-10 | 3e-12 | 4e-9 | 2e-7 |
| kernel-independent, CPU | 6 | 76 ms | 122 ms | 3e-6 | 1e-8 | 2e-5 | 3e-3 |
| kernel-independent, CPU | 10 | 184 ms | 454 ms | 4e-9 | 5e-13 | 1e-8 | 4e-6 |
| kernel-independent, GPU | 6 | 5.4 ms | 6.1 ms | 5e-6 | 4e-8 | 1e-5 | 2e-3 |
| kernel-independent, GPU | 8 | 7.9 ms | 8.7 ms | 5e-6 | 2e-8 | 2e-6 | 2e-4 |
| kernel-independent, GPU, `accurate=True` | 8 | 9.1 ms | 9.9 ms | 4e-7 | 9e-9 | 2e-6 | 2e-4 |
| interpolation, CPU | 6 | 47 ms | 74 ms | 1e-5 | 6e-8 | 7e-5 | 7e-3 |
| interpolation, CPU | 8 | 86 ms | 119 ms | 6e-7 | 2e-9 | 3e-6 | 4e-4 |
| interpolation, CPU | 12 | 114 ms | 328 ms | 2e-9 | 4e-13 | 8e-9 | 2e-6 |
| interpolation, GPU | 6 | 5.2 ms | 6.0 ms | 8e-6 | 9e-8 | 4e-5 | 4e-3 |
| interpolation, GPU | 8 | 6.5 ms | 7.3 ms | 5e-6 | 3e-8 | 8e-6 | 2e-3 |
| interpolation, GPU, `accurate=True` | 8 | 7.7 ms | 8.6 ms | 1e-6 | 3e-8 | 8e-6 | 2e-3 |

The largest errors relative to the field at a particle are where the contributions of the others nearly cancel. The
error of the whole field is mostly that of the few particles with a very close neighbour, where the field is strongest.

For 100000 random dipoles or quadrupoles (`source_order=1` or `2`), with the larger error of the potential and the field:

| Backend | Order | Laplace, dipoles | Laplace, quadrupoles | Yukawa, dipoles |
|---|---|---|---|---|
| Cartesian, CPU | 6 | 276 ms, 3e-6 | 641 ms, 5e-8 | 878 ms, 2e-6 |
| kernel-independent, CPU | 6 | 83 ms, 3e-6 | 103 ms, 2e-7 | 125 ms, 3e-6 |
| Cartesian, GPU, `accurate=True` | 6 | 25 ms, 3e-6 | 37 ms, 4e-7 | 50 ms, 2e-6 |
| kernel-independent, GPU | 6 | 9 ms, 8e-6 | 11 ms, 5e-6 | 10 ms, 6e-6 |

The order means something different for each, so compare errors. On the GPU, single precision
limits them, most of all where particles are much closer to each other than a leaf is wide, as on a surface.
`accurate=True` carries positions as pairs of floats in the direct sums, which makes a solve some 10 to 40% slower. It
helps the particles with close neighbours, and hardly changes the mean error: for 60000 charges on a sphere, the error of
the whole field goes from 6e-5 to 3e-7 at order 8. The last two backends pick the size of their leaves on the GPU,
unless `ncrit` is given.

### Interpolation FMM

```python
from fmmgen.kernel import power_law

fmm = fmmgen.FMM(order=8, kernel=power_law(2.5), backend="interpolation")
phi, field = fmm(x, q)
```

This is a black-box FMM ([Fong and Darve, 2009](https://github.com/rpep/fmmgen/blob/master/REFERENCES.md)): it replaces the kernel by its interpolant on a grid in each cell, and needs
only the kernel's values. So it takes any kernel, compiles in seconds at every order, and is often the fastest backend
on a CPU. `order` is the number of grid points along the edge of a cell, from 2 to 12. The points are evenly spaced, for
M2L to be done by FFT, and that has a limit: beyond 12 rounding errors grow again. The best errors are
about 1e-9 for uniform points, but only 1e-6 for the field of a kernel without a singularity, like erf(r) / r, in
clustered ones. For more digits use the kernel-independent or spherical backend.

With `target="vulkan"` every stage runs on the GPU, in single precision, so the order stops at 8 and the errors at a few
times 1e-6. In clustered points the field of a kernel without a singularity is only good to about 1e-3.

The kernel has to be smooth over a cell. One that oscillates many times across the domain needs too high an order: with 6
wavelengths of cos(k r) / r along an edge of it, order 8 gave errors of 2e-5, and with 25, 0.8.

### Kernel-independent FMM

```python
from fmmgen.kernel import helmholtz, yukawa

fmm = fmmgen.FMM(order=6, kernel=yukawa(5.0), backend="kernel-independent")   # target="vulkan" for a GPU
phi, field = fmm(x, q)

waves = fmmgen.FMM(order=6, kernel=helmholtz(5.0), backend="kernel-independent")
phi, field = waves(x, q + 0j)      # exp(i k r) / r: complex charges and results
```

This is a different method, which represents each cell by densities on a surface around it ([Ying, Biros and Zorin,
2004](https://github.com/rpep/fmmgen/blob/master/REFERENCES.md)) and does M2L by FFT. `order` is the number of points along an edge of that surface. On the CPU it runs from 2 to
16, in double precision, and each step gains about a digit: 6 gives about 1e-6 and 16 about 1e-13. On a GPU every
stage runs there, in single precision, and it stops at 10; errors level off at about 1e-6, which order 6 reaches. In
strongly clustered points they can be 1e-5 to 1e-4, more so for higher multipoles.

Helmholtz is for low frequencies: at order 6 the error was 1e-5 to 3e-5 with 3 wavelengths across the domain, and 1% to
2% with 6; order 8 gave 1e-4 or better for the latter. Building a tree also computes translation matrices, for each
level unless the kernel is Laplace. That takes about 0.1 s at order 6 and 0.5 s at order 10, and 5 s at order 16.

The matrices are computed with [Eigen](https://eigen.tuxfamily.org), which comes with the package. In a source
checkout it is a submodule: `git submodule update --init`.

### Development

The project uses [uv](https://docs.astral.sh/uv/) for dependency management. To set up a
development environment and run the test suite:

```bash
git submodule update --init
uv sync --all-groups
uv run pytest tests
uv run ruff check fmmgen tests
```

Install the git hooks once to run the same lint on every commit and again before every push,
so a push with failing lint is refused locally:

```bash
uv run pre-commit install
```

(`git push --no-verify` skips the hook; the `lint` job in CI is the check that cannot be skipped.)

## Example

Generating operators is a single function call. Here's the minimum needed to get
order-10 potential operators for monopole sources, as C code with a Cython wrapper you
can call straight from Python:

```python
import fmmgen

fmmgen.generate_code(order=10, module_name="operators", source_order=0,
                     potential=True, field=False, cython=True)
```

`generate_code` has a lot of other knobs (precision, language, CSE, harmonic
compression, GPU output, and so on) for tuning accuracy and performance; the full set
is documented below, along with how to load and call the generated operators from
Python.

<details>
<summary>Full example: every <code>generate_code</code> option, and calling the result from Python</summary>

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
# cost of extra work in S2M/M2M/L2P. Currently supports source_order 0 or 1
# only. See fmmgen.harmonic for the underlying identity, and REFERENCES.md.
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

</details>

We suggest looking in the `examples` folder for a fully functioning OpenMP-parallelised
implementation of the FMM and Barnes-Hut methods using the code generated operators,
which works for Coulomb, dipole, and higher order sources; all that needs to be done is
change the `source_order` parameter. By making other changes in the `example.py` file,
one can enable or disable optimisations, which affects the run time significantly for
some compilers. `examples/fortran` holds the same example in Fortran 90, which uses
`language='fortran'` to generate its operators.

### Faster generation and compilation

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

## Other kernels

fmmgen is not limited to the Laplace kernel. Describe any translation-invariant kernel with
`fmmgen.Kernel` and pass it to `generate_code` (or call `fmmgen.kernel.generate_kernel_code`
directly to choose individual orders):

```python
import sympy as sp
from fmmgen import generate_code
from fmmgen.kernel import Kernel, power_law, lennard_jones

x, y, z, k = sp.symbols("x y z k")
r = sp.sqrt(x**2 + y**2 + z**2)
laplace = {(2, 0, 0): 1, (0, 2, 0): 1, (0, 0, 2): 1}

yukawa = Kernel(sp.exp(-k * r) / r, (x, y, z), params={"k": 0.7},
                pde={**laplace, (0, 0, 0): -k**2})      # pde is optional
generate_code(6, "yukawa", kernel=yukawa, CSE=True)      # orders 1..5: yukawa.h / yukawa.c

# dipole sources of a dispersion kernel (integer powers are printed as multiplications)
from fmmgen.kernel import generate_kernel_code
generate_kernel_code(power_law(6), 8, "disp", source_order=1)
```

This emits S2M, M2M, M2L, L2L, L2P, M2P, P2P and P2P_batch, in 1 to 3 dimensions, in C, C++ or
Fortran 90, with the same array layout as the Laplace operators. Sources of order `source_order`
(0 charges, 1 dipoles, 2 quadrupoles, ...) have potential sum_m S_m d^m G(x - y) over the
multi-indices of that order, derived from the kernel's derivative tensor for any kernel. M2M and L2L
are kernel-independent Taylor shifts. The kernel enters only through the derivative tensor, which is
evaluated by a recurrence in r^2 for radial kernels (no symbolic differentiation of the full kernel),
or by `sp.diff` for non-radial ones. A `pde=` dictionary lets Laplace-, Helmholtz-, Yukawa- and
biharmonic-type kernels get the higher derivatives from lower ones, and a `derivs=` callable replaces
the derivative scheme entirely. `fmmgen.kernel` also ships power laws, Lennard-Jones, Morse,
Buckingham, `erfc(a r)/r`, `erf(a r)/r`, Yukawa and softened gravity.

Kernel parameters are baked in at generation time.

### A simpler kernel far away

Many kernels become a simpler one with distance: softened gravity and `erf(a r)/r` become 1/r, and the r^-12 part of
Lennard-Jones soon vanishes next to r^-6. `far_kernel` is the kernel for everything that goes through expansions, while
particles that are close are still added up with `kernel`:

```python
from fmmgen.kernel import lennard_jones, power_law, softened_power

# The far kernel is 1/r, so the spherical and the kernel-independent backends work too, as does trace-free storage.
fmm = fmmgen.FMM(order=8, kernel=softened_power(0.001), far_kernel=power_law(1), backend="spherical")

# 4 eps ((s/r)^12 - (s/r)^6) without its first term
s, eps = 0.01, 1.0
fmm = fmmgen.FMM(order=6, kernel=lennard_jones(eps, s), far_kernel=power_law(6, coeff=-4 * eps * s**6))
```

By default it is `None`, and `kernel` is used throughout. With it, only `far_kernel` has to be one that the backend
supports. It works for all backends, on the CPU and the GPU, and `fmmgen.generate(..., far_kernel=...)` writes the same
for C, C++, Fortran and Vulkan.

This is not a cutoff, nor an Ewald split: where the far kernel starts depends on the tree, and nothing corrects for the
difference, so the two have to agree closely from there on. `build` compares them at the shortest distance at which the
FMM uses expansions, and warns if they differ by more than 0.1%. More particles per leaf (`ncrit`), or a smaller `theta`
where there is one, take that distance further out. `method="barnes-hut"` uses expansions closer than that, which the
warning does not cover. `method="direct"` uses `kernel` for all pairs, so comparing with it includes the error of
the replacement. Copies of a periodic system that are not part of the tree use `far_kernel`.

### Backends and the manifest

`fmmgen.generate(kernel, order, name, backend="cartesian", language="c")` is the front door for
any kernel, scalar or tensor-valued. A *backend* decides how the kernel becomes operators; the
Cartesian Taylor backend is the one that ships. `generate` writes `<name>.json` next to the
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
records the choice as `options["engine"]`. Two variants are emitted alongside the full operators when asked
for, and listed with their layouts under `variants` in the manifest:

- `planar=True` (any three-dimensional kernel): sources and targets confined to the z = 0 plane, with
  moments still full 3D. Operators `S2Mxy_p`, `M2Lxy_p`, ... , `P2Pxy`, `P2P_batchxy` take smaller arrays
  (n_z <= source order for the multipole array, n_z <= 1 for the local array, or 0 without the field). It is
  also an option of `generate_code` and `generate_kernel_code`, and so of vector and separable kernels.
- `compress=True` (the Laplace kernel only): trace-free operators `S2Mc_p`, ... with (p+1)^2 coefficients.

#### CPU and GPU from one call

`targets=("cpu", "vulkan")`, on `generate` or `generate_code`, also writes the M2L and P2P operators as
Vulkan compute shaders. They are printed from the same expressions as the C or C++ operators, so the two
share their expansions coefficient for coefficient: one program can use both, or choose at runtime.

```python
fmmgen.generate_code(8, "operators", CSE=True, minpow=11, harmonic_derivs=True, compress=True,
                     language="c++", targets=("cpu", "vulkan"))
```

This writes `operators.{h,cpp}` exactly as without the option, plus `operators_*.comp` and
`operators_vulkan.h`. `examples/README.md` shows how to build and run the example FMM with them, on macOS
(through MoltenVK) or elsewhere. The shaders are single precision. They work for any
three-dimensional kernel with one channel, in any units.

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
here too: for charges in the z = 0 plane the coefficients with n + |m| odd vanish, so the planar expansions hold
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

#### Adding a method

To try another way of representing a cell, subclass `fmmgen.Backend`:

```python
class MyMethod(fmmgen.Backend):
    name = "mine"

    def supports(self, problem, order=None, target=None):   # optional: (True, "") or (False, why not)
        return target != "vulkan", "no shaders"

    def layout(self, problem, p, variant="full"):           # how many numbers a cell keeps
        return Layout(multipole=1, local=4, source=1, output=4)

    def generate(self, problem, order, name, **options):    # writes name.h and name.cpp, returns a Manifest
        ...

fmmgen.register_backend(MyMethod())
phi, field = fmmgen.FMM(order=4, backend="mine")(x, q)
```

The generated code has to define `S2M`, `M2M`, `M2L`, `L2L`, `L2P`, `M2P` and `P2P_batch`. The tree, the choice of which
cells interact, direct sums and periodic copies are the same as for the Cartesian and spherical backends. Methods that need
cells on a regular grid set `driver = "grid"` and bring their own solver, as the other two do. `tests/test_own_backend.py`
has a complete method in about 80 lines: a cell is its total charge. `fmmgen.Backend` lists what else can be set.

### Per-particle parameters and mixing rules

Per-particle parameters with a separable mixing rule (Lennard-Jones with geometric or
Lorentz-Berthelot mixing, per-particle epsilon and sigma) are handled by
`fmmgen.separable.SeparableKernel`. The pair interaction is written as a short sum of radial
kernels with per-particle weights, and each group of channels sharing one radial kernel is
generated as one multi-channel operator set, with the functions of group `g` prefixed
`<name>_g<g>_` in C and C++ (a module per group in Fortran):

```python
from fmmgen.separable import SeparableKernel

lj = SeparableKernel.lennard_jones("geometric")   # r^-12 and r^-6 groups, 1 channel each
lj.generate("lj", 8)                              # lj_g0.h/.c and lj_g1.h/.c
```

Geometric mixing gives 2 channels. Lorentz-Berthelot mixing expands binomially into 13 channels
on r^-12 and 7 on r^-6, and `SeparableKernel.lennard_jones_lowrank` compresses the sigma factors
to a given tolerance. The derivative tensor of a group is computed once and shared by its
channels, which saves derivative work but not the contraction in M2L.

### Tensor-valued kernels and Helmholtz

A kernel given as an array is a tensor kernel. `contract` is an einsum-style string,
"kernel,source->output", and defaults to `"ij,j->i"` for a matrix:

```python
import numpy as np
from fmmgen import Kernel
from fmmgen.vector import stokeslet

x, y, z = X = sp.symbols("x y z")
r = sp.sqrt(x**2 + y**2 + z**2)
G = np.eye(3, dtype=int) / r + np.einsum("i,j->ij", np.array(X, dtype=object), np.array(X, dtype=object)) / r**3
vk = Kernel(G)                    # one channel per distinct non-zero entry
st = stokeslet()                  # the same kernel as one biharmonic kernel with order-2 sources
st.generate("stokes", 6)          # one operator set per group: stokes_g0.h/.c, ...
```

Each group is a scalar kernel generated with `nchannels` source channels, and its functions are
prefixed `<name>_g<i>_` in C and C++ (in Fortran each group is its own module), so all groups link
into one program. `stokeslet()` and `kelvin(nu)` use a registered decomposition into a single
biharmonic kernel, which is much cheaper than splitting the channels. `source_weights`, `output` and
`direct` convert between your source vectors, the operator arrays and a direct sum.

`helmholtz_cos(k)` and `helmholtz_sin(k)` are the real and imaginary parts of exp(i k r) / r. For a
complex source a + ib generate each with `nchannels=2`. They are accurate for low frequency only (k times
the box size up to about 4).

## References

The papers and software that the methods here come from are in [REFERENCES.md](https://github.com/rpep/fmmgen/blob/master/REFERENCES.md), by the part of fmmgen that
uses them. The Cartesian operators, with which it began, follow Visscher and Apalkov (2010) and Coles and Masella (2015).

In addition, I would also point anyone interested in the Fast Multipole Method to the [video tutorial series](https://www.youtube.com/playlist?list=PLpa6_YduENMF080NikNninGG-7e1hK1eQ) of Dr. Rio Yokota of the Tokyo Institute of Technology for an overview and short course developing the 2-D method in a step-by-step way.

I would also like to thank J. P. Coles for useful discussions regarding the method and implementation.

## Citations

The following papers have cited or used Fmmgen:

[1] [Efficient Open-Source Implementations of Linear-Scaling Polarizable Embedding: Use Octrees to Save the Trees](https://doi.org/10.1021/acs.jctc.1c00225) M. Scheurer, P. Reinholdt, J. M. H. Olsen, A. Dreuw, J Kongsted, J. Chem. Theory Comput. 17, 6, 3445-3454 (2021)
