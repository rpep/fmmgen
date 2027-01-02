# Adding a method

A new way to describe a cell is a new *backend*: a class that says which problems it can solve, how long its expansions are,
and writes the code of its operators. Once it is registered, `fmmgen.FMM` runs it like the built-in ones, with the same tree,
other points, periodic copies, direct sums and [error tools](guides/accuracy.md).

## A complete one

This keeps nothing but the total charge of a cell. It is `tests/test_own_backend.py`, so it is run with every change to
fmmgen. The class:

```{literalinclude} ../tests/test_own_backend.py
:language: python
:start-at: class TotalCharge
:end-before: "@pytest.fixture"
```

and the code that it writes, a header and a source file:

```{literalinclude} ../tests/test_own_backend.py
:language: python
:start-at: HEADER =
:end-before: class TotalCharge
```

To run it, and to see how it compares:

```python
fmmgen.register_backend(TotalCharge())
phi, field = fmmgen.FMM(order=2, backend="total-charge")(x, q)

print(fmmgen.compare(x, q, order=2, theta=[0.5, 0.3], backend=["total-charge", "cartesian"]))
```

- `supports` says whether it can solve a problem and, if not, why. The reason is what the user sees.
- `layout` gives the length of each array at an order, so that a driver never has to assume anything about them.
- `generate` writes the files, and returns a manifest that lists them. The languages it cannot write should be an error.

`fmmgen.FMM` compiles the C++ of a registered backend each time, as it cannot tell whether your class has changed.

## Which driver

| `driver` | Which cells interact | What you write |
|---|---|---|
| `"free"`, the default | any two far enough apart, by the opening angle | the functions `S2M`, `M2M`, `M2L`, `L2L`, `L2P`, `M2P` and `P2P_batch`, for one pair of cells |
| `"grid"` | cells of the same size at a few fixed offsets | a solver, in C++ files that `sources` lists, with the functions of `fmmgen/cpp/kifmm_capi.cpp` |

[Trees and traversal](methods/trees.md) describes both. The grid is for methods that prepare something for each offset or each
level, such as matrices or Fourier transforms.

## What else a class can set

| | Default | |
|---|---|---|
| `driver` | `"free"` | as above |
| `sources`, `gpu_sources` | none | C++ files of a `"grid"` solver, and more of them for the GPU |
| `compile_flags()` | none | flags for the C++ compiler; raise `RuntimeError` if something it needs is missing |
| `outputs(potential, field, gradient)` | the same | what the code computes when these are wanted, if it needs one for the other |
| `leaf_size(order, target)` | 64 | most particles in a leaf, or 0 if the solver decides |
| `compressed(problem)` | `False` | whether there are operators with shorter expansions, `S2Mc`, `M2Mc` and so on, that `FMM` should use |
| `loops` | `False` | whether the code is loops, which gain from more compiler optimisation |
| `cost(problem, order)` | unknown | an estimate, for `fmmgen.recommend` |
| `vector_targets` | `()` | targets for which `generate` takes `vectors=`, for [several sets of sources at once](guides/generating-code.md#several-sets-of-sources-at-once): `("cpu", "vulkan")` for the Cartesian and kernel-independent ones. Elsewhere `FMM` solves for one set after the other. A method that is better off with another SIMD width returns `-DFMMGEN_LANES=n` from `compile_flags` |
| `supports_near_kernel` | `False` | whether `generate` takes `near_kernel=`, another kernel for its direct sums. This is what `far_kernel` needs. A `"grid"` solver then also has the function `fmmgen_shortest_far` |
| `supports_prefix` | `False` | whether `generate` takes `prefix=` for the names of its functions, to be mixed with other backends in one program |

## What to start from

| Your method | Look at |
|---|---|
| has a function for each stage, at any distance between two cells | `SphericalBackend` and `fmmgen/sh.py` |
| needs only values of the kernel, on a regular grid | `InterpolationBackend`, `fmmgen/interpolation.py`, and `examples/kifmm/interpolation.cpp` |
| needs something set up for each level, such as matrices | `KernelIndependentBackend`, `fmmgen/kifmm.py`, and `examples/kifmm/kifmm.cpp` |
| is a Taylor series with cheaper derivatives | the `derivs` option of `fmmgen.Kernel`: no backend needed |

The signs, scales and order of the terms in the Cartesian expansions are at the top of `fmmgen/kernel.py`.

## How to check it

- **One pair of cells first.** S2M, M2L and L2P between two distant cells, against the direct sum. The error should shrink
  with every order, at about the rate that the method promises. An error that stops shrinking is usually a wrong
  coefficient in one term.
- **Then M2M and L2L,** by moving an expansion to another centre and evaluating it at the same point.
- **Then whole solves** of uniform and clustered particles, with `errors` or `fmmgen.compare`. Look at `max` as well as the
  mean.
- **The field on its own.** It should equal minus the gradient of the potential, by finite differences.
