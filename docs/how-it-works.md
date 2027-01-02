# How it works

This page is a map: what an FMM does, which parts of it fmmgen has, and where each is in the code.

## What is computed

For sources $q_j$ at $y_j$ and a kernel $G$, the potential at each target $x_i$ and the field, minus its gradient:

$$\phi(x_i) = \sum_j q_j\, G(x_i - y_j), \qquad F(x_i) = -\nabla \phi(x_i).$$

Far from a group of sources, their joint effect is smooth and can be described by a few numbers instead of one for each
source. An FMM puts the particles in a tree of cells, and works with such descriptions of cells wherever two of them are far
enough apart.

## The stages

| Stage | What it does |
|---|---|
| S2M | the sources of a leaf to its *multipole* expansion, which describes them from outside |
| M2M | the expansions of children to that of their parent |
| M2L | the multipole expansion of a cell to the *local* expansion of another, which describes the effect of distant sources inside it |
| L2L | the local expansion of a parent to its children |
| L2P | the local expansion of a leaf to the potential and field at its particles |
| P2P | the direct sum between cells that are too close for any of this |
| M2P | a multipole expansion straight to particles, for Barnes-Hut and where neighbouring leaves differ in size |

M2L and P2P take most of the time, so those are what the GPU does first.

## Four ways to describe a cell

What the numbers of an expansion are is what makes one method different from another. In fmmgen that is a *backend*:

| Backend | What it keeps for a cell | Written by |
|---|---|---|
| Cartesian | derivatives of the kernel times moments: a Taylor series | `fmmgen/writer.py` for 1/r, `fmmgen/kernel.py` for the rest |
| spherical | coefficients of spherical harmonics, for 1/r only | `fmmgen/sh.py` |
| kernel-independent | charges on a cube around the cell that have the same effect | `fmmgen/kifmm.py` |
| interpolation | charges on a regular grid in the cell | `fmmgen/interpolation.py` |

Each has [a page of its own](methods/index.md), with its operators and the papers it comes from.
[Choosing a backend](guides/backends.md) compares their speed and accuracy.

## Two drivers

The driver builds the tree, decides which cells interact and calls the stages. There are two, as the methods need different
things from the tree:

| | Free | Grid |
|---|---|---|
| Used by | Cartesian, spherical | kernel-independent, interpolation |
| Code | `examples/tree.cpp`, `examples/calculate.cpp` | `examples/kifmm` |
| Which cells use M2L | any two far enough apart, by the opening angle | cells of the same size, at the few offsets that a regular grid allows |
| Tree | a k-d tree, or an octree | an octree |
| You choose | `order`, `theta`, `ncrit`, `tree` | `order`, `ncrit` |
| M2L | one function for each order | by Fourier transform, for many cells at once |

Both can have leaves at different depths, so particles do not need to be spread evenly.
[Trees and traversal](methods/trees.md) says how each decides which cells interact.

## From Python to compiled code

`fmmgen.FMM(...)`, in `fmmgen/runtime.py`:

1. asks the backend whether it can do this, and stops with its reason if not;
2. writes the operators for that kernel, order and source order;
3. compiles them together with the driver, for this machine;
4. keeps the library in the user's cache directory, under a name that depends on all of the above;
5. loads it, and calls it with your NumPy arrays.

So nothing is interpreted while solving. On a GPU the operators are Vulkan compute shaders, printed from the same expressions.

With `far_kernel`, P2P uses one kernel and all the other stages another: see
[a simpler kernel far away](guides/kernels.md#a-simpler-kernel-far-away).

Periodic copies are added outside the driver, in `fmmgen/periodic.py`, so they work with every backend.

## Where things are

| | |
|---|---|
| `fmmgen/kernel.py` | what a kernel is, those that come with fmmgen, and Cartesian operators for any of them |
| `fmmgen/backend.py` | the backends, and `generate`, which writes the code of one to files |
| `fmmgen/runtime.py` | `FMM` and `Tree`: compiling and running |
| `fmmgen/printers.py` | SymPy expressions to C, C++, Fortran and shaders |
| `fmmgen/accuracy.py` | errors against direct sums, and `compare` |
| `fmmgen/periodic.py` | periodic copies |
| `examples/` | the drivers in C++, and the free one in Fortran as well |
| `tests/` | each method against direct sums, and the languages against each other |
