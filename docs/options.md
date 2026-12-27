# Options

Everything that can be set, in one place. The guides say more about when to use what.

## `fmmgen.FMM`

What to compute, and how. Each combination is compiled once, and then kept.

| Option | Default | |
|---|---|---|
| `order` | 6 | how many terms an expansion keeps. It means something else for each backend. See [accuracy and speed](guides/accuracy.md) |
| `kernel` | 1/r | the [kernel](guides/kernels.md), an `fmmgen.Kernel` in three dimensions, or [in two](guides/kernels.md#kernels-of-two-dimensions) |
| `far_kernel` | `None` | another kernel for everything that goes through expansions. See [a simpler kernel far away](guides/kernels.md#a-simpler-kernel-far-away) |
| `source_order` | 0 | what sources without a name are: 0 for charges, 1 for dipoles, 2 for quadrupoles, and so on, or [several](guides/sources.md#sources-without-a-name), such as `(0, 1)` |
| `potential` | `True` | whether to compute the potential |
| `field` | `True` | whether to compute the field. Without it a solve is faster |
| `gradient` | `False` | whether to compute the [gradient of the field](getting-started.md#the-gradient-of-the-field) too. It takes up to twice as long, and an `order` of at least `source_order + 2` |
| `domain` | that of the kernel | where the particles are: `fmmgen.Space()`, or `fmmgen.Plane()` for [points in a plane](guides/plane.md). A two-dimensional kernel is always in a `Plane()`. Either can [repeat them](guides/periodic.md). See [below](#domains) |
| `backend` | `"cartesian"` | or `"spherical"`, `"kernel-independent"`, `"interpolation"`, or one [of your own](adding-a-method.md). See [choosing a backend](guides/backends.md) |
| `target` | `"cpu"` | or `"vulkan"`, for [a GPU](guides/gpu.md) |
| `accurate` | `False` | on a GPU, a smaller error from single precision, for some time |

Calling an `FMM` with positions and sources builds a tree and solves. It takes the options of `build` as well.

(domains)=
## `Space` and `Plane`

`fmmgen.Space(...)` takes positions `(n, 3)`, and `fmmgen.Plane(...)` positions `(n, 2)`.

| Option | Default | |
|---|---|---|
| `period` | none | distances at which to [repeat the sources](guides/periodic.md) along each axis, with `None` for an axis without copies |
| `copies` | infinitely many | how many there are along each axis, an odd number |

## `FMM.build`

The tree, for one set of positions.

| Option | Default | |
|---|---|---|
| `tree` | `"kd"` | for [cells that fit the points](guides/trees.md), or `"octree"`, the only one that the kernel-independent and interpolation backends have |
| `theta` | 0.34, or 0.4 for `"octree"` | the opening angle: smaller is more accurate and slower. Cartesian and spherical only |
| `ncrit` | see below | most particles in a leaf. It changes the time much more than the error |
| `charges`, `dipoles`, `quadrupoles` | none | [positions of each](guides/sources.md#at-different-positions), instead of the same for all |
| `targets` | the positions | [other points](guides/periodic.md) at which to evaluate |

By default `ncrit` is 32 or [64](guides/trees.md#the-opening-angle-of-each) for the Cartesian and spherical backends. The other two use 128 on the CPU, or 256 above order 8, and
on the GPU pick what should be fastest for these positions.

## Solving and measuring

A tree is called with the sources, by [name](guides/sources.md) or without: charges are `(n,)`, others `(n, numbers of each)`. For
[several sets of them](guides/accuracy.md#several-sets-of-sources) at once, charges are `(n, sets)` and others
`(n, sets, numbers of each)`.

| Option | Default | |
|---|---|---|
| `method` | `"fmm"` | or `"barnes-hut"`, for Cartesian and spherical, or `"direct"`, for exact sums. The last two run on the CPU |

`Tree.errors` and `fmmgen.compare` [measure errors](guides/accuracy.md), and `compare` also takes any option of `FMM` and `build`,
or a list of values for it:

| Option | Default | |
|---|---|---|
| `samples` | 1000 | at how many points to compare with direct sums, or `None` for all |
| `seed` | 0 | which points those are |
| `method` | `"fmm"` | which method to measure (`errors` only) |
| `repeats` | 3 | solves to time, of which it takes the median (`compare` only) |

## Generating code

`fmmgen.generate` writes the operators of any backend for any kernel, and is where to start. What it does not know itself it
passes on to the backend.

| Option | Default | |
|---|---|---|
| `kernel`, `order`, `name` | | what to generate, up to which order, and the name of the files |
| `backend` | `"cartesian"` | a name, or `{order: name, "default": name}` for different ones at different orders |
| `far_kernel` | `None` | another kernel for everything but the direct sums |
| `source_order` | 0 | as for `FMM` |
| `nchannels` | 1 | sets of sources that are solved together, with one derivative tensor (Cartesian only). One set after the other in every array, and any number of them, but slower than `vectors` |
| `orders` | all up to `order` | a list of the orders to write |
| `language` | `"c"` | or `"c++"` or `"fortran"`. [Which backend writes which](guides/generating-code.md) |
| `manifest` | `True` | whether to write `name.json`, a list of what was generated |

These work with the Cartesian backend, and those marked * with the spherical one too:

| Option | Default | |
|---|---|---|
| `potential`*, `field`* | `True` | what the operators compute. The spherical ones always include the potential |
| `targets` | `("cpu",)` | with `"vulkan"` as well, also GPU shaders. This one the kernel-independent and interpolation backends have too. `"cuda"` on its own writes CUDA functions |
| `planar`* | `False` | also write operators for points in the plane z = 0. `"in-plane"`: the same for dipoles in it, which are then two numbers in every function |
| `vectors` | 1 | [sets of sources that every function does at once](guides/generating-code.md#several-sets-of-sources-at-once), a power of two (C, C++ and Fortran, and up to 8 for shaders). The kernel-independent backend has it too |
| `compress` | `False` | also write [compressed](methods/cartesian.md#compressed-expansions) operators, with (p+1)² coefficients for 1/r and Yukawa. Needs 1/r or a kernel with a `pde` |
| `include_dir`*, `src_dir`* | here | folders for the header and the sources. All backends |
| `prefix`* | none | put before the name of every function, to use several sets in one program (C and C++) |
| `split`* | `False` | one file for each operator, which can then be compiled at the same time |
| `CSE` | `True` | compute what appears several times only once |
| `minpow` | 64 | write powers up to this one as multiplications |
| `horner` | `False` | rewrite polynomials in nested form, which takes fewer operations at high order (1/r only) |

`generate` leaves it to the backend which generator to use. Each can also be called itself.

`fmmgen.generate_code` is for 1/r, and for other kernels with `kernel=`. Its orders stop one below `order`, and `CSE` is off and
`minpow` 0 unless you set them. It has the options above, with `near_kernel` for the direct sums instead of `far_kernel`, and:

| Option | Default | |
|---|---|---|
| `kernel` | 1/r | |
| `near_kernel` | `None` | another kernel for `P2P` and `P2P_batch` |
| `harmonic_derivs` | `False` | compute some derivatives of 1/r from others. `generate` turns it on |
| `precision` | `"double"` | or `"float"` (C and C++) |
| `cython` | `False` | also write a Cython wrapper (C and C++) |
| `atomic` | `False` | make every addition to an output an OpenMP atomic one (C and C++) |
| `jobs` | 1 | processes that generate at the same time, or 0 for one per processor (C and C++) |
| `cache_dir` | `"auto"` | where to keep generated text, so that raising `order` only adds to it, or `None` |
| `save_opscounts` | `None` | a file to write the number of operations to |

`fmmgen.kernel.generate_kernel_code` is for all other kernels, and has two of its own:

| Option | Default | |
|---|---|---|
| `operators` | all | a list of those to write, such as `("S2M", "M2L")` |
| `report` | `None` | a dictionary to fill with the operations and the time of each |

The spherical backend, `fmmgen.sh.generate_sh_code`, has these:

| Option | Default | |
|---|---|---|
| `unroll` | `False` | write out the loops |
| `max_unroll` | 10 | the highest order at which to do that |
| `m2l` | `"plain"` | or `"rotation"`, which grows more slowly with the order |
| `trunc` | `"box"` | which pairs of terms M2L keeps: with `"total"`, only those whose degrees add up to at most the order |
| `pmin` | 1 | the lowest order, if there is no `orders` |

## Kernels

`fmmgen.Kernel` describes a kernel of your own. [Kernels](guides/kernels.md#writing-your-own) has an example.

| Option | Default | |
|---|---|---|
| `expr` | | a SymPy expression |
| `variables` | those of x, y and z that appear | its coordinates, one to three |
| `params` | none | numbers for the other symbols |
| `pde` | none | an equation that it satisfies, which gives higher derivatives from lower ones |
| `derivs` | none | a function that computes the derivatives in another way |
| `radial_derivs` | none | the same for the derivatives with respect to r² only |
| `method` | `"auto"` | how to find the derivatives: `"recurrence"`, `"faa"` or `"symbolic"` |

## Environment variables

| | |
|---|---|
| `FMMGEN_CACHE_DIR` | where compiled libraries are kept. By default `fmmgen` in the user's cache directory |
| `CXX` | the C++ compiler, with any flags, such as `-DFMMGEN_LANES=8` for [another SIMD width](guides/generating-code.md#several-sets-of-sources-at-once) |
| `GLSLC` | the compiler for shaders |
| `EIGEN3_INCLUDE_DIR` | the headers of Eigen, instead of those that come with fmmgen |
| `FMMGEN_VK_DEVICE` | which GPU, by its index from 0 |
| `FMMGEN_VK_PROFILE` | if set, print the time of each stage on the GPU |
| `OMP_NUM_THREADS` | threads on the CPU |
