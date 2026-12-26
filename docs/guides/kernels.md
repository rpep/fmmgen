# Kernels

The kernel is the function that is summed: what a unit source does at a distance. The default is 1/r, and these come with
fmmgen, in `fmmgen.kernel`:

| Kernel | Formula | For example |
|---|---|---|
| none given, or `power_law(1)` | $1/r$ | gravity, electrostatics, magnetostatics |
| `power_law(a, coeff=1)` | $\text{coeff}\; r^{-a}$ | dispersion, with a = 6 |
| `yukawa(k)` | $e^{-kr}/r$ | screened charges |
| `helmholtz(k)` | $e^{ikr}/r$ | waves, with complex sources |
| `helmholtz_cos(k)`, `helmholtz_sin(k)` | $\cos(kr)/r$, $\sin(kr)/r$ | its real and imaginary parts |
| `lennard_jones(epsilon, sigma)` | $4\epsilon\left[(\sigma/r)^{12} - (\sigma/r)^6\right]$ | atoms without a charge |
| `morse(D, alpha, r0)` | $D\left[e^{-2\alpha(r - r_0)} - 2e^{-\alpha(r - r_0)}\right]$ | bonds |
| `buckingham(A, rho, C)` | $A e^{-r/\rho} - C/r^6$ | ionic solids |
| `ewald_real(alpha)` | $\text{erfc}(\alpha r)/r$ | the short-range part of an Ewald sum |
| `gaussian_screened_coulomb(alpha)` | $\text{erf}(\alpha r)/r$ | charges that are spread out |
| `softened_power(eps, a)` | $(r^2 + \epsilon^2)^{-a/2}$ | softened gravity, with a = 1 |

```python
from fmmgen.kernel import lennard_jones

phi, field = fmmgen.FMM(order=6, kernel=lennard_jones(epsilon=1.0, sigma=0.05))(x, q)
```

Which backends take them:

| Kernel | Cartesian | spherical | kernel-independent | interpolation |
|---|---|---|---|---|
| $1/r$ | yes | yes | yes | yes |
| `yukawa`, `helmholtz_cos` | yes | no | yes | yes |
| `helmholtz` | no | no | yes | no |
| all others | yes | no | no | yes |

Apart from the spherical backend, which has no GPU version, that holds for the CPU and the GPU alike.

A backend can also take a kernel that it does not support if that becomes one that it does further away: see
[a simpler kernel far away](#a-simpler-kernel-far-away).

Forces between particles that have parameters of their own, such as Lennard-Jones with a size for each atom, and kernels that are
matrices, such as `stokeslet()` for viscous flow and `kelvin(nu)` for elastic solids, can be generated as code but not yet run
from `fmmgen.FMM`. They are [further down](#per-particle-parameters-and-mixing-rules).

## A simpler kernel far away

Many kernels become a simpler one with distance: softened gravity and `erf(a r)/r` become 1/r, and the r^-12 part of
Lennard-Jones soon vanishes next to r^-6. `far_kernel` is the kernel for everything that goes through expansions, while
particles that are close are still added up with `kernel`:

```python
from fmmgen.kernel import lennard_jones, power_law, softened_power

# The far kernel is 1/r, so the spherical and the kernel-independent backends work too, as does trace-free storage.
fmm = fmmgen.FMM(order=8, kernel=softened_power(0.001), far_kernel=power_law(1), backend="spherical")

# 4 eps ((s/r)^12 - (s/r)^6) without its first term
s, eps = 0.01, 1.0
fmm = fmmgen.FMM(order=6, kernel=lennard_jones(eps, s), far_kernel=power_law(6, coeff=-4 * eps * s**6))
```

By default it is `None`, and `kernel` is used throughout. With it, only `far_kernel` has to be one that the backend
supports. It works for all backends, on the CPU and the GPU, and `fmmgen.generate(..., far_kernel=...)` writes the same
for C, C++, Fortran and Vulkan.

This is not a cutoff, nor an Ewald split: where the far kernel starts depends on the tree, and nothing corrects for the
difference, so the two have to agree closely from there on. `build` compares them at the shortest distance at which the
FMM uses expansions, and warns if they differ by more than 0.1%. More particles per leaf (`ncrit`), or a smaller `theta`
where there is one, take that distance further out. `method="barnes-hut"` uses expansions closer than that, which the
warning does not cover. `method="direct"` uses `kernel` for all pairs, so comparing with it includes the error of
the replacement. Copies of a periodic system that are not part of the tree use `far_kernel`.

## Writing your own

Describe any other translation-invariant kernel with
`fmmgen.Kernel` and pass it to `generate_code` (or call `fmmgen.kernel.generate_kernel_code`
directly to choose individual orders):

```python
import sympy as sp
from fmmgen import generate_code
from fmmgen.kernel import Kernel, power_law, lennard_jones

x, y, z, k = sp.symbols("x y z k")
r = sp.sqrt(x**2 + y**2 + z**2)
laplace = {(2, 0, 0): 1, (0, 2, 0): 1, (0, 0, 2): 1}

yukawa = Kernel(sp.exp(-k * r) / r, (x, y, z), params={"k": 0.7},
                pde={**laplace, (0, 0, 0): -k**2})      # pde is optional
generate_code(6, "yukawa", kernel=yukawa, CSE=True)      # orders 1..5: yukawa.h / yukawa.c

# dipole sources of a dispersion kernel (integer powers are printed as multiplications)
from fmmgen.kernel import generate_kernel_code
generate_kernel_code(power_law(6), 8, "disp", source_order=1)
```

This emits S2M, M2M, M2L, L2L, L2P, M2P, P2P and P2P_batch, in 1 to 3 dimensions, in C, C++ or
Fortran 90, with the same array layout as the Laplace operators. Sources of order `source_order`
(0 charges, 1 dipoles, 2 quadrupoles, ...) have potential sum_m S_m d^m G(x - y) over the
multi-indices of that order, derived from the kernel's derivative tensor for any kernel. M2M and L2L
are kernel-independent Taylor shifts. The kernel enters only through the derivative tensor, which is
evaluated by a recurrence in r^2 for radial kernels (no symbolic differentiation of the full kernel),
or by `sp.diff` for non-radial ones. A `pde=` dictionary lets Laplace-, Helmholtz-, Yukawa- and
biharmonic-type kernels get the higher derivatives from lower ones, and a `derivs=` callable replaces
the derivative scheme entirely.

Kernel parameters are baked in at generation time.

## Per-particle parameters and mixing rules

Per-particle parameters with a separable mixing rule (Lennard-Jones with geometric or
Lorentz-Berthelot mixing, per-particle epsilon and sigma) are handled by
`fmmgen.separable.SeparableKernel`. The pair interaction is written as a short sum of radial
kernels with per-particle weights, and each group of channels sharing one radial kernel is
generated as one multi-channel operator set, with the functions of group `g` prefixed
`<name>_g<g>_` in C and C++ (a module per group in Fortran):

```python
from fmmgen.separable import SeparableKernel

lj = SeparableKernel.lennard_jones("geometric")   # r^-12 and r^-6 groups, 1 channel each
lj.generate("lj", 8)                              # lj_g0.h/.c and lj_g1.h/.c
```

Geometric mixing gives 2 channels. Lorentz-Berthelot mixing expands binomially into 13 channels
on r^-12 and 7 on r^-6, and `SeparableKernel.lennard_jones_lowrank` compresses the sigma factors
to a given tolerance. The derivative tensor of a group is computed once and shared by its
channels, which saves derivative work but not the contraction in M2L.

## Tensor-valued kernels and Helmholtz

A kernel given as an array is a tensor kernel. `contract` is an einsum-style string,
"kernel,source->output", and defaults to `"ij,j->i"` for a matrix:

```python
import numpy as np
from fmmgen import Kernel
from fmmgen.vector import stokeslet

x, y, z = X = sp.symbols("x y z")
r = sp.sqrt(x**2 + y**2 + z**2)
G = np.eye(3, dtype=int) / r + np.einsum("i,j->ij", np.array(X, dtype=object), np.array(X, dtype=object)) / r**3
vk = Kernel(G)                    # one channel per distinct non-zero entry
st = stokeslet()                  # the same kernel as one biharmonic kernel with order-2 sources
st.generate("stokes", 6)          # one operator set per group: stokes_g0.h/.c, ...
```

Each group is a scalar kernel generated with `nchannels` source channels, and its functions are
prefixed `<name>_g<i>_` in C and C++ (in Fortran each group is its own module), so all groups link
into one program. `stokeslet()` and `kelvin(nu)` use a registered decomposition into a single
biharmonic kernel, which is much cheaper than splitting the channels. `source_weights`, `output` and
`direct` convert between your source vectors, the operator arrays and a direct sum.

`helmholtz_cos(k)` and `helmholtz_sin(k)` are the real and imaginary parts of exp(i k r) / r. For a
complex source a + ib generate each with `nchannels=2`. They are accurate for low frequency only (k times
the box size up to about 4).
