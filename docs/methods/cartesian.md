# Cartesian expansions

*`backend="cartesian"`, the default. Any kernel, any source order, on the CPU and the GPU.*

## The idea

Far from a cell, the kernel varies little between its sources, so it can be replaced by a Taylor series about the centre.
What the sources contribute then separates from where the target is. This is what fmmgen was first written for, following
Visscher and Apalkov (2010) and Coles and Masella (2015).

## The operators

Let $n = (n_x, n_y, n_z)$ be three powers, with $|n| = n_x + n_y + n_z$, $n! = n_x!\, n_y!\, n_z!$ and
$r^n = x^{n_x} y^{n_y} z^{n_z}$. For charges $q_j$ at $y_j$ in a cell with centre $c$:

$$
\begin{aligned}
\text{S2M} \quad & M_n = \sum_j q_j \frac{(c - y_j)^n}{n!} \\
\text{M2M} \quad & M'_n = \sum_{k \le n} \frac{(c' - c)^{n-k}}{(n-k)!}\, M_k \\
\text{M2L} \quad & L_n = \sum_{|m| \le p - |n|} M_m\, D_{n+m}(R), \qquad D_k(R) = \partial^k G(R) \\
\text{L2L} \quad & L'_n = \sum_{k \ge n} \frac{(c' - c)^{k-n}}{(k-n)!}\, L_k \\
\text{L2P} \quad & \phi(x) = \sum_n L_n \frac{(x - c)^n}{n!}
\end{aligned}
$$

M2M and L2L move an expansion from centre $c$ to $c'$, and $R$ is the vector from the source cell's centre to the target
cell's. Only M2L depends on the kernel, through its derivatives.

A dipole $S$ has the potential $S \cdot \nabla G$, and a source of higher order $s$ has $\sum_{|m| = s} S_m\, \partial^m G$. In
S2M such sources enter at $|m| = s$, so the lower multipoles are 0 and are not stored.

[Kernels of two dimensions](../guides/kernels.md#kernels-of-two-dimensions) use the same formulas with $n = (n_x, n_y)$, so an
expansion of charges has only $(p+1)(p+2)/2$ coefficients. For $K_0(kr)$ the derivatives of any order come down to $K_0$ and $K_1$, through
$K_0' = -K_1$ and $K_1'(z) = -K_0(z) - K_1(z)/z$. All of their terms have the same sign, so they do not cancel. The two functions
themselves come from their series near 0 (NIST, sections 10.25 and 10.31) and, beyond 2, from a fitted polynomial.

## The derivatives

- **For 1/r** they are derived symbolically. As 1/r is harmonic, only $2p + 1$ of the derivatives of order $p$ are independent,
  and the others are combinations of those.
- **For other kernels that depend on the distance only**, they come from a recurrence. With $G = f(s)$, $s = |R|^2$ and
  $E_n^k = \partial^n f^{(k)}(s)$, the product rule gives

  $$E_{n + e_i}^k = 2 x_i\, E_n^{k+1} + 2 n_i\, E_{n - e_i}^{k+1}, \qquad D_n = E_n^0,$$

  so the only symbolic derivatives are those of a function of one variable.
- **For any other kernel** SymPy differentiates the formula.

If you say which linear differential equation the kernel obeys (`pde=`), derivatives of high order in one direction follow
from the others.

All operators are then simplified by finding common subexpressions, and printed as straight-line code: one function for each
order. Coles and Bieri (2020) take a similar approach.

## Compressed expansions

For 1/r the full expansion holds more than it needs to. Since $\nabla^2 G = 0$,

$$D_{k + (0,0,2)} = -D_{k + (2,0,0)} - D_{k + (0,2,0)},$$

and every term with $n_z \ge 2$ can be replaced by ones with $n_z \le 1$. That leaves $(p+1)^2$ numbers rather than
$(p+1)(p+2)(p+3)/6$, which is as many as spherical harmonics need. At order 8, 81 instead of 165.

This is exact, and is called the trace-free form. The identity is old, see Applequist (1989) and Hinsen and Felderhof (1992).

The same works for any kernel that obeys a linear equation with constant coefficients, as Fernando, Lin and Klöckner (2023)
showed. Yukawa has $\nabla^2 G = \lambda^2 G$, which gives

$$D_{k + (0,0,2)} = -D_{k + (2,0,0)} - D_{k + (0,2,0)} + \lambda^2 D_k,$$

and again $(p+1)^2$ numbers. The last term mixes degrees, and where one of those is cut off at order $p$ the result differs from that of a full
expansion, by about as much as cutting off costs anyway. With an equation of fourth order, as for the biharmonic kernel $r$, more
terms are left, but still far fewer than all.

`fmmgen.FMM` uses it in three dimensions for 1/r and every kernel that has a `pde`, with sources of any order. Those in the
library that satisfy one have it. For [your own](../guides/kernels.md), give it: `Kernel(..., pde={(2, 0, 0): 1, (0, 2, 0): 1, (0, 0, 2): 1, (0, 0, 0): -4})`
says that the second derivatives add up to $4G$.

## Order, accuracy and cost

`order` is the highest $|n|$ kept. Accuracy also depends on `theta`, as [the traversal](trees.md) decides how close two cells may
be. The work of an M2L is $\binom{p+6}{6}$ products in the full form, so it grows as $p^6$, and as $p^4$ in the compressed one.

## Limits

- Generating and compiling takes from seconds to minutes, and roughly doubles with each order. Above about 10, use another
  method.
- Kernels that oscillate or decay a lot across a cell need a high order.

## Where it is

`fmmgen/writer.py`, `expansions.py` and `generator.py` for 1/r, `fmmgen/kernel.py` for any other kernel and its compressed form, `fmmgen/harmonic.py` for
the trace-free form and `fmmgen/vulkan.py` for the GPU.

## References

```{include} ../../REFERENCES.md
:start-after: "## Cartesian expansions"
:end-before: "## Spherical harmonics"
```
