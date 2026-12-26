# Python reference

## Solving

```{eval-rst}
.. autoclass:: fmmgen.FMM
   :members: build, source_size

.. autoclass:: fmmgen.runtime.Tree
   :members: __call__

.. autofunction:: fmmgen.available_targets
.. autofunction:: fmmgen.runtime.cache_directory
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
   :members: supports, cost, layout, generate
.. autofunction:: fmmgen.register_backend
.. autofunction:: fmmgen.backends
.. autoclass:: CartesianBackend
.. autoclass:: SphericalBackend
.. autoclass:: KernelIndependentBackend
.. autoclass:: InterpolationBackend
```
