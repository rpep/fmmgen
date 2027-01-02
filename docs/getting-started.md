# Getting started

## Install

```bash
pip install --pre fmmgen
```

It needs Python 3.12 or later, and a C++17 compiler to run anything from Python, on Linux or macOS. Without OpenMP it uses a
single thread: on a Mac, `brew install libomp` provides it.

fmmgen finds a compiler by itself, trying the newest `g++-N` on the `PATH` first, then `g++`, `clang++` and `c++`. To choose
one, set `CXX`, which may include flags. Only that compiler is then tried:

```bash
export CXX=g++-13
```

## Solve something

```python
import numpy as np
import fmmgen

rng = np.random.default_rng(0)
x = rng.uniform(-1, 1, (100_000, 3))      # positions
q = rng.uniform(-1, 1, 100_000)           # charges

fmm = fmmgen.FMM(order=6)
phi, field = fmm(x, q)
```

`phi[i]` is the sum of `q[j] / |x[i] - x[j]|` over all other particles, and `field[i]` is minus its gradient. There are no
factors such as 1/(4π): multiply by your own.

The first `FMM(order=6)` generates and compiles the code, which can take from seconds to minutes. It is then kept, so the
next time it loads at once.

## Solve again for the same positions

Building the tree takes time too. If only the charges change, build it once:

```python
tree = fmm.build(x)
phi, field = tree(q)
phi, field = tree(2 * q)
```

## Several sets of charges at once

For several sets of charges at the same positions, give them as columns:

```python
Q = rng.uniform(-1, 1, (100_000, 4))
phi, field = tree(Q)      # (100_000, 4) and (100_000, 4, 3)
```

Dipoles are then `(n, sets, 3)`. This gives the same as one set after the other, but
[faster](guides/accuracy.md#several-sets-of-sources). The first use compiles more code.

## Check the error

`method="direct"` adds up every pair, which is exact up to rounding, but slow for many particles:

```python
phi, field = tree(q, method="direct")
```

`errors` compares with it at 1000 of the points, picked at random:

```python
errors = tree.errors(q)["field"]
print(errors.mean, errors.max)
```

The largest error is often far above the mean. It is at a particle where the field nearly cancels, so that a small
error is large beside it.

To make the errors smaller, raise `order`, or lower the opening angle, `theta`, from its default of 0.34:

```python
phi, field = fmm.build(x, theta=0.3)(q)
```

[Accuracy and speed](guides/accuracy.md) says which of the two to change, and how to compare settings.

## Other sources and kernels

Name the sources that you have, and they are added up in one solve:

```python
p = rng.uniform(-1, 1, (100_000, 3))
phi, field = fmm(x, dipoles=p)
phi, field = fmm(x, charges=q, dipoles=p)
```

Dipoles have three numbers each, and `quadrupoles` six. A dipole's potential here is `p · ∇G`, with the gradient taken at the
point where the potential is wanted. For G = 1/r that is minus the usual potential of a dipole, so pass `-p` for that.
[Dipoles and quadrupoles](guides/sources.md) has the rest, with sources of each kind at their own positions.

(the-gradient-of-the-field)=
## The gradient of the field

`gradient=True` adds the derivatives of the field, a symmetric matrix for each particle:

```python
phi, field, gradient = fmmgen.FMM(order=6, gradient=True)(x, q)      # gradient is (n, 3, 3)
```

`gradient[i, a, b]` is the derivative along axis `a` of component `b` of `field[i]`. It is what the
[force on a dipole](guides/applications.md#magnetism) takes. A solve with it takes about twice as long, or 1.6 times on a GPU. With
`potential=False` and `field=False` it comes alone.

Any other kernel goes in as `kernel=`. [Many are built in](guides/kernels.md):

```python
from fmmgen.kernel import yukawa

phi, field = fmmgen.FMM(order=6, kernel=yukawa(2.0))(x, q)      # exp(-2 r) / r
```

## Where next

- [Uses, by field](guides/applications.md): signs, constants and settings for gravity, electrostatics, magnetism, waves and others.
- [Choosing a backend](guides/backends.md): other methods, which can be several times faster.
- [Accuracy and speed](guides/accuracy.md): what decides them, and how to measure them.
- [Running on a GPU](guides/gpu.md)
- [Dipoles and quadrupoles](guides/sources.md), with charges or without, at the same points or not.
- [Other points and periodic systems](guides/periodic.md)
- [Kernels](guides/kernels.md): those that are built in, a simpler one far away, and writing your own.
- [Options](options.md): all of them.
- [Generating code](guides/generating-code.md): using the operators from C, C++ or Fortran.
