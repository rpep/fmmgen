# Methods

Every method here does the same sum. They differ in how they describe a cell of particles from far away, and in how the
tree decides which cells use that description. Each page says what the method is, how fmmgen does it, what its order means,
what it cannot do, where its code is and which papers it comes from.

| Method | A cell is described by | Numbers for each cell, at order p | Kernels |
|---|---|---|---|
| [Cartesian](cartesian.md) | a Taylor series of the kernel | (p+1)(p+2)(p+3)/6, or (p+1)² for 1/r | any |
| [Spherical harmonics](spherical.md) | solid harmonics | (p+1)² | 1/r |
| [Kernel-independent](kernel-independent.md) | charges on a cube around it | 6(p-1)² + 2 | Laplace, Yukawa, Helmholtz |
| [Interpolation](interpolation.md) | charges on a grid inside it | p³ | any real one |

The numbers are for charges. The order means something different for each, so compare methods by their errors, as
[Choosing a backend](../guides/backends.md) does.

Two pages are about what surrounds them: [trees and traversal](trees.md), with Barnes-Hut, and
[periodic copies](periodic.md).
