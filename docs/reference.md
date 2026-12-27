# Python reference

## Solving

```{eval-rst}
.. autoclass:: fmmgen.FMM
   :members: build, source_size

.. autoclass:: fmmgen.runtime.Tree
   :members: __call__, errors

.. autofunction:: fmmgen.available_targets
```

## Where the particles are

```{eval-rst}
.. autoclass:: fmmgen.domain.Domain
.. autoclass:: fmmgen.Space
.. autoclass:: fmmgen.Plane
```

## The cache

```{eval-rst}
.. autofunction:: fmmgen.runtime.cache_directory
```

## Measuring errors

```{eval-rst}
.. autofunction:: fmmgen.compare
.. autoclass:: fmmgen.accuracy.Errors
.. autoclass:: fmmgen.accuracy.Result
```

## Kernels

```{eval-rst}
.. autoclass:: fmmgen.Kernel

.. currentmodule:: fmmgen.kernel
.. autofunction:: power_law
.. autofunction:: yukawa
.. autofunction:: helmholtz
.. autofunction:: helmholtz_cos
.. autofunction:: helmholtz_sin
.. autofunction:: lennard_jones
.. autofunction:: morse
.. autofunction:: buckingham
.. autofunction:: ewald_real
.. autofunction:: gaussian_screened_coulomb
.. autofunction:: softened_power
.. autofunction:: laplace_2d
.. autofunction:: yukawa_2d
```

## Generating code

```{eval-rst}
.. autofunction:: fmmgen.generate
.. autofunction:: fmmgen.generate_code
.. autofunction:: fmmgen.kernel.generate_kernel_code
.. autofunction:: fmmgen.recommend
```

## Backends

```{eval-rst}
.. currentmodule:: fmmgen.backend
.. autoclass:: Problem
.. autoclass:: Layout
.. autoclass:: Backend
   :members: supports, cost, layout, generate, compressed, outputs, leaf_size, compile_flags
.. autofunction:: fmmgen.register_backend
.. autofunction:: fmmgen.backends
.. autoclass:: CartesianBackend
.. autoclass:: SphericalBackend
.. autoclass:: KernelIndependentBackend
.. autoclass:: InterpolationBackend
```
