# Choosing a backend

`FMM(..., backend=...)` chooses how a group of particles is represented:

| Backend | Kernels | Sources | Runs on |
|---|---|---|---|
| `"cartesian"` (default) | any | charges, dipoles, ... | CPU, GPU |
| `"spherical"` | Laplace | charges, dipoles, quadrupoles | CPU, GPU |
| `"kernel-independent"` | Laplace, Yukawa, Helmholtz | charges, dipoles, ... | CPU, GPU |
| `"interpolation"` | any real one | charges, dipoles, ... | CPU, GPU |

Times for one solve with the default `theta` and `ncrit`, for 100000 random charges in a cube on an M2 Pro (8+4 CPU
cores, 19 GPU cores). The errors are those of the field with the Laplace kernel, against direct summation: for the field
as a whole (root mean square, relative to that of the field), then relative to the field at each particle. Those with
Yukawa are much the same.

| Backend | Order | Laplace | Yukawa | Whole field | Least | Mean | Most |
|---|---|---|---|---|---|---|---|
| Cartesian, CPU | 6 | 137 ms | 508 ms | 3e-6 | 3e-8 | 2e-5 | 1e-3 |
| Cartesian, GPU | 6 | 16 ms | 32 ms | 5e-6 | 9e-8 | 2e-5 | 1e-3 |
| Cartesian, GPU, `accurate=True` | 6 | 20 ms | 36 ms | 3e-6 | 3e-8 | 2e-5 | 1e-3 |
| spherical, CPU | 6 | 307 ms | | 2e-7 | 5e-10 | 2e-6 | 2e-4 |
| spherical, CPU | 10 | 1295 ms | | 5e-10 | 3e-12 | 4e-9 | 2e-7 |
| spherical, GPU | 6 | 18 ms | | 3e-6 | 6e-9 | 2e-6 | 8e-5 |
| spherical, GPU | 8 | 39 ms | | 3e-6 | 5e-9 | 2e-7 | 1e-5 |
| spherical, GPU, `accurate=True` | 8 | 43 ms | | 2e-7 | 8e-10 | 2e-7 | 7e-6 |
| kernel-independent, CPU | 6 | 76 ms | 122 ms | 3e-6 | 1e-8 | 2e-5 | 3e-3 |
| kernel-independent, CPU | 10 | 184 ms | 454 ms | 4e-9 | 5e-13 | 1e-8 | 4e-6 |
| kernel-independent, GPU | 6 | 5.4 ms | 6.1 ms | 5e-6 | 4e-8 | 1e-5 | 2e-3 |
| kernel-independent, GPU | 8 | 7.9 ms | 8.7 ms | 5e-6 | 2e-8 | 2e-6 | 2e-4 |
| kernel-independent, GPU, `accurate=True` | 8 | 9.1 ms | 9.9 ms | 4e-7 | 9e-9 | 2e-6 | 2e-4 |
| interpolation, CPU | 6 | 47 ms | 74 ms | 1e-5 | 6e-8 | 7e-5 | 7e-3 |
| interpolation, CPU | 8 | 86 ms | 119 ms | 6e-7 | 2e-9 | 3e-6 | 4e-4 |
| interpolation, CPU | 12 | 114 ms | 328 ms | 2e-9 | 4e-13 | 8e-9 | 2e-6 |
| interpolation, GPU | 6 | 5.2 ms | 6.0 ms | 8e-6 | 9e-8 | 4e-5 | 4e-3 |
| interpolation, GPU | 8 | 6.5 ms | 7.3 ms | 5e-6 | 3e-8 | 8e-6 | 2e-3 |
| interpolation, GPU, `accurate=True` | 8 | 7.7 ms | 8.6 ms | 1e-6 | 3e-8 | 8e-6 | 2e-3 |

The largest errors relative to the field at a particle are where the contributions of the others nearly cancel. The
error of the whole field is mostly that of the few particles with a very close neighbour, where the field is strongest.

For 100000 random dipoles or quadrupoles (`source_order=1` or `2`), with the larger error of the potential and the field:

| Backend | Order | Laplace, dipoles | Laplace, quadrupoles | Yukawa, dipoles |
|---|---|---|---|---|
| Cartesian, CPU | 6 | 276 ms, 3e-6 | 641 ms, 5e-8 | 878 ms, 2e-6 |
| kernel-independent, CPU | 6 | 83 ms, 3e-6 | 103 ms, 2e-7 | 125 ms, 3e-6 |
| Cartesian, GPU, `accurate=True` | 6 | 25 ms, 3e-6 | 37 ms, 4e-7 | 50 ms, 2e-6 |
| kernel-independent, GPU | 6 | 9 ms, 8e-6 | 11 ms, 5e-6 | 10 ms, 6e-6 |

The order means something different for each, so compare errors. On the GPU, single precision
limits them, most of all where particles are much closer to each other than a leaf is wide, as on a surface.
`accurate=True` carries positions as pairs of floats in the direct sums, which makes a solve some 10 to 40% slower. It
helps the particles with close neighbours, and hardly changes the mean error: for 60000 charges on a sphere, the error of
the whole field goes from 6e-5 to 3e-7 at order 8. The last two backends pick the size of their leaves on the GPU,
unless `ncrit` is given. Orders above 8 of the spherical backend gain nothing on the GPU, and take several times as long.

To measure your own problem, give `fmmgen.compare` a list of backends: see [accuracy and speed](accuracy.md).

## In short

- **Start with the default.** The Cartesian backend takes any kernel and any source.
- **For speed**, try `"interpolation"` or, for Laplace, Yukawa and Helmholtz, `"kernel-independent"`.
- **For many digits**, use `"kernel-independent"` on the CPU, up to order 16, or `"spherical"` for 1/r.
- **For waves**, exp(ikr)/r, only `"kernel-independent"` takes the complex kernel.

You can also add [a method of your own](../adding-a-method.md). Each of these has a page on how it works and what its limits are: [Cartesian](../methods/cartesian.md),
[spherical](../methods/spherical.md), [kernel-independent](../methods/kernel-independent.md) and
[interpolation](../methods/interpolation.md).
