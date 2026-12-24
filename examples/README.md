# Examples

- This directory: the C++ example (OpenMP FMM and Barnes-Hut). Build it with `make`; it can
  be tweaked by editing `example.py`.
- `fortran/`: the same program in Fortran 90, with its own README.

Source Order:- 0 for Charges, 1 for Dipoles, 2 for Quadrupoles, etc.

Pass `--input FILE` to read particles (one per line: positions then source strengths, comma
separated) instead of generating them; the file format is the one written to
`particles_n_<N>.txt`. Both examples read it, so the same file can be given to each to compare
results.

## Running on a GPU

`./main --gpu` runs M2L and P2P on the GPU through Vulkan, and the other stages on the CPU
(`vulkan/vulkan_fmm.cpp`). It needs `glslc`, the Vulkan headers and loader, and a driver. On a Mac:

```bash
brew install molten-vk vulkan-loader vulkan-headers shaderc
make generate VULKAN=1
make -j VULKAN=1
./main --gpu --compress=1
```

`VULKAN_PREFIX` says where the headers and loader are if they are neither in Homebrew nor on the
compiler's default path. `FMMGEN_VK_DEVICE=1` picks another GPU by index.

The GPU stages are single precision (Apple GPUs have no double precision), so there is a floor below which
raising the order does not reduce the error. Nearly all of it comes from P2P, where rounded positions are
subtracted. `--accurate` carries positions as pairs of floats in P2P, which lowers the floor of the field
about 40 times. Relative L2 errors against the exact result, 20000 random charges, `--compress=1`:

| Order | CPU field | `--gpu` | `--gpu --accurate` |
|---|---|---|---|
| 4 | 1.2e-5 | 1.4e-5 | 1.2e-5 |
| 6 | 8.9e-7 | 6.8e-6 | 9.0e-7 |
| 8 | 7.4e-8 | 6.8e-6 | 1.7e-7 |

Times for one solve on an M2 Pro (8+4 CPU cores, 19 GPU cores), `--compress=1`:

| Particles | Order | CPU | `--gpu` | `--gpu --accurate` |
|---|---|---|---|---|
| 10000 | 4 | 8 ms | 3 ms | 3 ms |
| 10000 | 6 | 11 ms | 5 ms | 4 ms |
| 10000 | 8 | 17 ms | 11 ms | 11 ms |
| 200000 | 4 | 364 ms | 29 ms | 46 ms |
| 200000 | 6 | 393 ms | 37 ms | 53 ms |
| 200000 | 8 | 490 ms | 72 ms | 93 ms |

`kifmm/` has the CPU and GPU drivers of the kernel-independent backend, and the one of the interpolation backend, which
`fmmgen.FMM` uses; this example does not.
