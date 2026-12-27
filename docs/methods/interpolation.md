# Interpolation

*`backend="interpolation"`. Any real kernel that is smooth away from r = 0, any source order, on the CPU and the GPU.*

```python
from fmmgen.kernel import power_law

fmm = fmmgen.FMM(order=8, kernel=power_law(2.5), backend="interpolation")
phi, field = fmm(x, q)
```

## The idea

Between two cells that do not touch, the kernel is smooth, so a polynomial through its values on a grid in each cell describes it
well. The sources of a cell then act like charges on its grid. This is the black-box FMM of Fong and Darve (2009). It needs
nothing but values of the kernel, so it takes any kernel and compiles in seconds at every order.

## The operators

Let $u_a$ be the $p^3$ grid points of a source cell, $v_b$ those of a target cell, and $S_a(y)$ the polynomial that is 1 at $u_a$ and 0
at the other points. Then

$$G(x - y) \approx \sum_{a, b} S_b(x)\, G(v_b - u_a)\, S_a(y).$$

$$
\begin{aligned}
\text{S2M} \quad & M_a = \sum_j q_j\, S_a(y_j) \\
\text{M2M} \quad & M'_a = \sum_c S'_a(u_c)\, M_c \\
\text{M2L} \quad & L_b = \sum_a G(v_b - u_a)\, M_a \\
\text{L2L} \quad & L'_b = \sum_c S_c(v'_b)\, L_c \\
\text{L2P} \quad & \phi(x) = \sum_b L_b\, S_b(x)
\end{aligned}
$$

A dash marks what belongs to the cell that an expansion moves to. The polynomials are products of one for each axis, so
these sums are done an axis at a time. The field takes derivatives of $S_b$ and dipoles take derivatives of $S_a$: the kernel
itself is differentiated only where particles act directly on others, or on a grid.

## Evenly spaced points

Fong and Darve use Chebyshev points, which are the best for interpolation. fmmgen's are evenly spaced, following
Blanchard, Coulaud and Darve (2015). Because the points of all cells lie on grids with the same spacing, the matrix from the points of one cell to those of another
depends only on the differences between points. Multiplying by it is a convolution, so M2L is a Fourier transform of each cell
on a grid of $(2p)^3$ points, a product for each frequency, and a transform back. It is the same code as that of the [kernel-independent](kernel-independent.md) method.

The price is that polynomials through many evenly spaced points swing widely near the ends, which amplifies rounding
errors. That is what limits the order.

## Order, accuracy and cost

`order` is the number of grid points along the edge of a cell, from 2 to 12. The points are evenly spaced, for
M2L to be done by FFT, and that has a limit: beyond 12 rounding errors grow again. The best errors are
about 1e-9 for uniform points, but only 1e-6 for the field of a kernel without a singularity, like erf(r) / r, in
clustered ones. For more digits use the kernel-independent or spherical backend.

With `target="vulkan"` every stage runs on the GPU, in single precision, so the order stops at 8 and the errors at a few
times 1e-6. In clustered points the field of a kernel without a singularity is only good to about 1e-3.

## Limits

The kernel has to be smooth over a cell. One that oscillates many times across the domain needs too high an order: with 6
wavelengths of cos(k r) / r along an edge of it, order 8 gave errors of 2e-5, and with 25, 0.8.

There are no operators to call one at a time, and no Fortran version.

## Where it is

`fmmgen/interpolation.py` writes the kernel and the shaders. `examples/kifmm/interpolation.cpp` is the solver for the CPU and
`vulkan_interpolation.cpp` the one for the GPU.

## References

```{include} ../../REFERENCES.md
:start-after: '## Interpolation, or black-box FMM: `backend="interpolation"`'
:end-before: "## Software"
```
