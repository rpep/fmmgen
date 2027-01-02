# Points in a plane

`domain=fmmgen.Plane()` is for particles in the plane z = 0. It is faster than treating them as particles in space, which
`fmmgen.Space()`, the default for the kernels of three dimensions that this page is about, would do:

```python
flat = fmmgen.Plane()

phi, field = fmmgen.FMM(6, domain=flat)(x, q)                        # charges: x is (n, 2)
phi, field = fmmgen.FMM(6, domain=flat, source_order=1)(x, p)        # dipoles: p is (n, 3) or (n, 2)
```

The shape of the dipoles says which way they may point:

| Dipoles | Direction | For example |
|---|---|---|
| `(n, 3)` | any | polar molecules on a surface, which can tilt; spins of a Heisenberg model |
| `(n, 2)` | in the plane too, which is faster again | polar molecules that lie flat; spins of an XY model |

The first `(n, 2)` dipoles compile operators of their own, which are then kept, like all others.

The field always has three components. That of in-plane dipoles, and of charges, has none out of the plane.

All four [backends](backends.md) take them, on the CPU and, where they have one, the GPU.

## The kernel is still three-dimensional

This is about where things are, not about another physics. Two charges in a plane still act on each other with $1/r$, as they
do in space. In a world that is itself two-dimensional, or for infinitely long parallel lines, it would be $\log r$. That is
another kernel, `laplace_2d()`: see [kernels of two dimensions](kernels.md#kernels-of-two-dimensions).

## Why it is cheaper

The tree is a quadtree, and most of an expansion is zero or never needed. Take Taylor expansions, with a coefficient for each
$(n_x, n_y, n_z)$:

- All displacements lie in the plane, so only the sources themselves can bring in a power of z. Moments keep
  $n_z \le 1$ for dipoles in any direction, and $n_z = 0$ for in-plane ones.
- A local expansion is evaluated in the plane, so it needs $n_z = 0$, and $n_z = 1$ for the field out of the plane. If neither
  the sources nor the kernel tell up from down, that field is zero, and $n_z = 0$ is enough.

At order 6, a dipole expansion then has this many coefficients:

| | `Space()` | `Plane()` | and dipoles `(n, 2)` |
|---|---|---|---|
| moments | 83 | 48 | 27 |
| local | 56 | 36 | 21 |

With 1/r, and other kernels with a `pde`, `Space()` uses compressed expansions instead, of 48 and 36 coefficients. For [spherical harmonics](../methods/spherical.md), in-plane dipoles, like charges, need the half with even $n + m$. The kernel-independent and
interpolation backends treat the plane as part of space, so they gain nothing.

One solve for 100,000 random in-plane dipoles takes, in ms on an M2 Pro:

| | `Space()` | `Plane()` | and dipoles `(n, 2)` |
|---|---|---|---|
| Cartesian, order 4 | 57 | 26 | 24 |
| Cartesian, order 6 | 62 | 29 | 26 |
| spherical, order 8 | 140 | 109 | 63 |
| Cartesian, order 6, GPU | 6.7 | 4.0 | 3.8 |

## Repeating the plane

`period` takes a distance for each axis, or `None` where nothing repeats. See [periodic systems](periodic.md).

```python
fmmgen.Plane(period=(Lx, Ly))      # an infinite film
fmmgen.Plane(period=(Lx, None))    # an infinite strip along x
```

## Quadrupoles

With `source_order=2`, quadrupoles that lie in the plane are the xx, xy and yy components, as those of charges in a flat molecule. A quadrupole
in traceless form also has a zz component. With 1/r, subtracting zz from xx, yy and zz changes nothing, which leaves three
numbers. With any other kernel it does change the result, so give all six.

## In generated code

[`generate`](generating-code.md) takes `planar=True` for a plane, and `planar="in-plane"` if the dipoles lie in it too, in C, C++ and Fortran and
for Vulkan. With the second, every function takes sources without components out of the plane, and `FMMGEN_SOURCESIZE` is 2
for dipoles.
