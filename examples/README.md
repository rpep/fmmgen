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

The GPU stages are single precision (Apple GPUs have no double precision), so errors stop falling with the
order: for 20000 random charges, at about 2e-6 (potential) and 6e-6 (field), relative to the exact result.

Times for one solve on an M2 Pro (8+4 CPU cores, 19 GPU cores), `--compress=1`, random charges:

| Particles | Order | CPU | GPU |
|---|---|---|---|
| 10000 | 4 | 8 ms | 4 ms |
| 200000 | 4 | 359 ms | 46 ms |
| 200000 | 6 | 399 ms | 64 ms |
| 200000 | 8 | 499 ms | 189 ms |
| 1000000 | 4 | 1680 ms | 186 ms |
| 1000000 | 6 | 1968 ms | 274 ms |

M2L slows down abruptly once an operator no longer fits in the GPU's registers. On this GPU that is
at order 8 with `--compress=1`, and at order 6 without it; the uncompressed operators at order 8 are far
slower than the CPU. Use `--compress=1` and an order of at most 7: single precision gains little beyond that.
