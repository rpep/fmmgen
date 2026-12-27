# fmmgen

fmmgen adds up the potential and field of many particles quickly, with fast multipole methods (FMM). Adding them up
directly takes a time that grows as the square of the number of particles, and an FMM's grows in proportion to it.

It is three things:

- **A solver for Python.** `fmmgen.FMM` runs on NumPy arrays, on the CPU or a GPU, for the kernel you choose: 1/r,
  Yukawa, Helmholtz, Lennard-Jones and [others that are built in](guides/kernels.md), or one that you write down as a formula.
- **A code generator.** It derives the operators of an FMM symbolically, to the order you ask for, and writes them in
  C, C++, Fortran 90 or as GPU shaders, to use in a program of your own.
- **A place to try methods.** Four kinds of FMM solve the same problem through the same interface, with direct sums to check
  them against, and [one of your own](adding-a-method.md) can join them.

```python
import numpy as np
import fmmgen

x = np.random.uniform(-1, 1, (100_000, 3))
q = np.random.uniform(-1, 1, 100_000)

phi, field = fmmgen.FMM(order=6)(x, q)
```

Start with [getting started](getting-started.md), [uses by field](guides/applications.md) for what to pass in for gravity, chemistry, magnetism and others, [options](options.md) for everything that can be set, [how it works](how-it-works.md) for a map of the project,
or [methods](methods/index.md) for the maths of each and the papers it comes from.

```{toctree}
:hidden:

getting-started
```

```{toctree}
:caption: Guides
:hidden:

guides/applications
guides/backends
guides/accuracy
guides/periodic
guides/sources
guides/plane
guides/trees
guides/gpu
guides/kernels
guides/generating-code
```

```{toctree}
:caption: Methods
:hidden:

Overview <methods/index>
methods/trees
methods/cartesian
methods/spherical
methods/kernel-independent
methods/interpolation
methods/periodic
```

```{toctree}
:caption: The project
:hidden:

how-it-works
adding-a-method
development
design/backends-and-passes
```

```{toctree}
:caption: Reference
:hidden:

options
reference
references
```
