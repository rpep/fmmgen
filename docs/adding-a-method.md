# Adding a method

A new way to describe a cell is a new *backend*: a class that says which problems it can solve, how long its expansions are,
and writes the code of its operators.

:::{note}
A backend that you register works with `fmmgen.generate` and `fmmgen.recommend`. `fmmgen.FMM` so far runs only the four that
come with fmmgen. To run one of your own, call its operators from the C++ driver in `examples`, or from your own tree code.
:::

## The class

This one keeps nothing but the total charge of a cell, and only writes S2M:

```python
import fmmgen
from fmmgen.backend import Layout, Manifest


class TotalCharge(fmmgen.Backend):
    name = "total-charge"

    def supports(self, problem):
        if problem.source_order:
            return False, "charges only"
        return True, ""

    def layout(self, problem, p, variant="full"):
        return Layout(multipole=1, local=4, source=1, output=4)

    def generate(self, problem, order, name, orders=None, language="c", **options):
        orders = orders or [order]
        with open(f"{name}.h", "w") as f:
            for p in orders:
                f.write(f"static inline void S2M_{p}(double x, double y, double z, double *S, double *M) "
                        "{ M[0] += S[0]; }\n")
        return Manifest(self.name, problem.kernel.name, language, orders, problem.source_order, 1, ["operator"],
                        [f"{name}.h"], [f"S2M_{p}" for p in orders],
                        {p: self.layout(problem, p).__dict__ for p in orders})


fmmgen.register_backend(TotalCharge())
fmmgen.generate(fmmgen.kernel.yukawa(1.0), 2, "total", backend="total-charge")
```

- `supports` says whether it can solve a problem and, if not, why. The reason is what the user sees.
- `layout` gives the length of each array at an order, so that a driver never has to assume anything about them.
- `generate` writes the files, and returns a manifest that lists them. The languages it cannot write should be an error.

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
- **Then whole solves** of uniform and clustered particles, against direct sums. Look at the largest error as well as the
  mean.
- **The field on its own.** It should equal minus the gradient of the potential, by finite differences.
