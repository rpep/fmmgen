# Spherical harmonics

*`backend="spherical"`. The kernel 1/r, on the CPU and the GPU. For charges and dipoles.*

## The idea

Any function that satisfies Laplace's equation away from some charges can be written in solid harmonics, with $2n + 1$ of them
of each degree $n$. This is the classical FMM of Greengard and Rokhlin. It has no redundant numbers to begin with, and stays
practical at orders where Cartesian operators take too long to generate.

## The harmonics

With $\theta$ and $\varphi$ the angles of $r$ and $P_n^m$ the associated Legendre functions, the regular and irregular solid harmonics
are

$$
R_n^m(r) = \frac{|r|^n P_n^m(\cos\theta)\, e^{im\varphi}}{(n+m)!}, \qquad
I_n^m(r) = \frac{(n-m)!\, P_n^m(\cos\theta)\, e^{im\varphi}}{|r|^{n+1}}.
$$

They are scaled so that moving an expansion takes no further factors:

$$\frac{1}{|r - r'|} = \sum_{n=0}^{\infty} \sum_{m=-n}^{n} \overline{R_n^m(r')}\, I_n^m(r), \qquad |r'| < |r|.$$

## The operators

$$
\begin{aligned}
\text{S2M} \quad & M_n^m = \sum_j q_j\, \overline{R_n^m(y_j - c)} \\
\text{M2M} \quad & M'^{\,m}_n = \sum_{j,k} \overline{R_j^k(c - c')}\; M_{n-j}^{m-k} \\
\text{M2L} \quad & L_n^m = (-1)^{n+m} \sum_{j,k} M_j^k\, I_{j+n}^{k-m}(R) \\
\text{L2L} \quad & L'^{\,m}_n = \sum_{j,k} L_j^k\, R_{j-n}^{k-m}(c' - c) \\
\text{L2P} \quad & \phi(x) = \sum_{n,m} L_n^m\, R_n^m(x - c)
\end{aligned}
$$

As charges are real, the coefficients with negative $m$ follow from the others. An expansion is stored as $(p+1)^2$ real
numbers, with the real part of $M_n^m$ at $n^2 + n + m$ and the imaginary part at $n^2 + n - m$.

A dipole only changes S2M: a derivative of $R_n^m$ is again one harmonic, or a sum of two, of degree $n - 1$.

## Two ways to do M2L

- **Plain**, the sum above, in $O(p^4)$. `fmmgen.FMM` uses it on the CPU.
- **By rotation**, in $O(p^3)$: turn the expansion so that the other cell is along z, where only equal $m$ interact, move it, and
  turn back. This is due to White and Head-Gordon (1996) and Cheng, Greengard and Rokhlin (1999). The rotation matrices come
  from the recurrence of Ivanic and Ruedenberg (1996).

Making a rotation costs as much as it saves until an order of about 20. It pays off earlier if cells sit on a grid, so that one
rotation serves many pairs. Then use `m2l="rotation"` with the functions `M2Lrot_setup_p` and `M2Lrot_apply_p` of the
[generated code](../guides/generating-code.md).

On the GPU M2L is always by rotation, and needs no matrix for each pair of cells. If $P$ swaps y and z, the rotation that puts
the other cell on z is $P R_z(\theta) P R_z(-\varphi)$. $R_z$ only mixes $m$ and $-m$, by a cosine and a sine, and the matrices of
$P$ are constants, three quarters of them zeros, that are written into the shader. The expansions are those of orthonormal
harmonics there, as the numbers above grow beyond what single precision holds.

## Order, accuracy and cost

`order` is the highest degree. M2L keeps all products with both degrees up to it (`trunc="box"`), and so more than the Cartesian
operators of the same order. That is why it is more accurate at the same order, and slower. In the
[comparison](../guides/backends.md) the error of the whole field was 2e-7 at order 6 and 5e-10 at order 10.

## Limits

- Only the kernel 1/r.
- No Fortran.
- Orders to 16 on the GPU. Single precision gains nothing from about 8 on.

## Where it is

`fmmgen/sh.py` writes the C and C++ code, and `fmmgen/sh_vulkan.py` the shaders. `fmmgen/sh_math.py` does the same in NumPy, to read and to test against.

## References

```{include} ../../REFERENCES.md
:start-after: '## Spherical harmonics: `backend="spherical"`'
:end-before: "## Kernel-independent FMM"
```
