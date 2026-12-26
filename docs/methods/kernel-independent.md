# Kernel-independent FMM

*`backend="kernel-independent"`. Laplace, Yukawa and Helmholtz kernels, any source order, on the CPU and the GPU.*

```python
from fmmgen.kernel import helmholtz, yukawa

fmm = fmmgen.FMM(order=6, kernel=yukawa(5.0), backend="kernel-independent")   # target="vulkan" for a GPU
phi, field = fmm(x, q)

waves = fmmgen.FMM(order=6, kernel=helmholtz(5.0), backend="kernel-independent")
phi, field = waves(x, q + 0j)      # exp(i k r) / r: complex charges and results
```

## The idea

Outside a closed surface around some charges, their potential is fixed by its values on the surface. So one can put other charges
on such a surface that have the same effect outside of it, and forget the originals. No expansion of the kernel is needed,
only its values. The method is that of Ying, Biros and Zorin (2004), and this implementation was inspired by
[exafmm-t](https://github.com/exafmm/exafmm-t) (Wang, Yokota and Barba, 2021).

It needs a kernel that is the fundamental solution of an elliptic equation, here

$$\nabla^2 G + c\, G = 0 \quad \text{away from } r = 0,$$

with $c = 0$ for Laplace, $c = -k^2$ for Yukawa and $c = k^2$ for Helmholtz. fmmgen checks this for the kernel that you pass.

## The operators

Each cell of half-width $h$ has two cubes around its centre, an inner one of half-width $1.05\,h$ and an outer one of $2.95\,h$, with
$p$ points along each edge and $6(p-1)^2 + 2$ in all.

For the effect of a cell on the *outside*, charges $\sigma$ on its inner cube have to match the potential on its outer one:

$$K \sigma = \phi_\text{outer}, \qquad K_{ij} = G(x_i^\text{outer} - y_j^\text{inner}).$$

For the effect of the outside *on* a cell the two cubes swap roles, and the matrix is the transpose of $K$.

| Stage | What it does |
|---|---|
| S2M | the potential of the particles on the outer cube, then solve for $\sigma$ |
| M2M | the same, with the charges of the children instead of particles |
| M2L | the potential of a distant cell's $\sigma$ on the inner cube of this one |
| L2L | solve for charges on the outer cube, and their potential on the inner cubes of the children |
| L2P | the potential and field of the charges on the outer cube, at the particles |

Solving with $K$ amplifies rounding errors, as it is badly conditioned. It is done with the singular value decomposition
$K = U S V^H$, leaving out singular values below four times the rounding error relative to the largest. The inverse is
applied as two factors, first $U^H$ and then $V S^{-1}$: multiplied out into one matrix it loses the digits again.

## M2L by Fourier transform

Because the points of all cells lie on grids with the same spacing, the matrix from the points of one cell to those of another
depends only on the differences between points. Multiplying by it is a convolution, so M2L is a Fourier transform of each cell
on a grid of $(2p)^3$ points, a product for each frequency, and a transform back. The points inside the cube are 0.

Eight siblings are handled together. Combining them first means that two families of eight take 27 products for each
frequency rather than 64.

A kernel that scales as a power of the distance, like 1/r, needs one set of matrices for all levels. Others need one for
each level.

## Order, accuracy and cost

`order` is the number of points along an edge of that surface. On the CPU it runs from 2 to
16, in double precision, and each step gains about a digit: 6 gives about 1e-6 and 16 about 1e-13. On a GPU every
stage runs there, in single precision, and it stops at 10; errors level off at about 1e-6, which order 6 reaches. In
strongly clustered points they can be 1e-5 to 1e-4, more so for higher multipoles.

## Limits

Helmholtz is for low frequencies: at order 6 the error was 1e-5 to 3e-5 with 3 wavelengths across the domain, and 1% to
2% with 6; order 8 gave 1e-4 or better for the latter. Building a tree also computes translation matrices, for each
level unless the kernel is Laplace. That takes about 0.1 s at order 6 and 0.5 s at order 10, and 5 s at order 16.

There are no operators to call one at a time, and no Fortran version.

## Where it is

`fmmgen/kifmm.py` writes the kernel and the shaders. `examples/kifmm` has the solver: `kifmm_operators.cpp` for the matrices, `kifmm.cpp`
for the CPU, `vulkan_kifmm.cpp` for the GPU and `fft_m2l.hpp` for M2L. The matrices are computed with [Eigen](https://eigen.tuxfamily.org), which comes with the package. In a source
checkout it is a submodule: `git submodule update --init`.

## References

```{include} ../../REFERENCES.md
:start-after: '## Kernel-independent FMM (KIFMM): `backend="kernel-independent"`'
:end-before: "## Interpolation, or"
```
