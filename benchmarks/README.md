# Benchmarks

The same work on different machines, with a check that it was the same.

```bash
git clone --recursive https://github.com/rpep/fmmgen && cd fmmgen
uv run benchmarks/run.py            # a few minutes; --quick for about two, most of it compiling
uv run benchmarks/compare.py benchmarks/results/apple-m5.json benchmarks/results/nvidia-l40s.json
```

What it needs, besides [uv](https://docs.astral.sh/uv/):

- macOS: `brew install gcc molten-vk vulkan-loader vulkan-headers`
- Linux with an NVIDIA GPU: `sudo apt install g++ libvulkan-dev` and NVIDIA's own driver. If no GPU is found, or only
  `llvmpipe`, which is a CPU, the driver was installed without its graphics part: `/usr/share/vulkan/icd.d` or
  `/etc/vulkan/icd.d` should have an `nvidia_icd.json`. In a container, set `NVIDIA_DRIVER_CAPABILITIES=all`.
  `FMMGEN_VK_DEVICE=1` picks another GPU than the first.

`uv run benchmarks/sizes.py` times solves with each method from 10,000 to 1,000,000 charges, and writes
`benchmarks/results/<cpu>-sizes.csv`. It does not measure errors.

## What it measures

- **Direct sums on the GPU in each precision**: single, doubles emulated with pairs of floats, and the GPU's own
  doubles, for potential and field of `1/r`, with their errors. Compilers like to simplify away what makes the emulation
  exact. Three ways to stop them are tried, since which of them work, and which are fast, depends on the driver. The
  emulation also needs an `fma` that rounds once, which the software driver of Mesa does not have. Where something did
  not work, the errors show it, and `compare.py` leaves it out.
- **Solves with each method** on the CPU and the GPU: the times to build the tree and to solve, and the errors. On the GPU
  these are in single precision.

`--only interpolation`, `--target vulkan` and `--precision-only` do a part of it.

## What is the same

- The problems, and settings such as the order and `ncrit`. Some have defaults that depend on the machine, so all are
  given. They are not the best ones for every machine: this compares machines, and does not find the best time of each.
- The compiled shaders, which are stored in `shaders/`, as two versions of `glslc` can make different ones. A shader that
  is missing there is compiled and added: commit it, or copy the folder, before running on the next machine.
- The generated C++, and fmmgen itself. The results have hashes of all of it, and `compare.py` begins by comparing them.

Not the same: the machine code. Each GPU driver compiles the shaders for its GPU, and the C++ is compiled with
`-march=native`, so that a CPU with wider vectors uses them. `OMP_NUM_THREADS` sets the number of threads.

The results also have what is needed to tell the machines apart: the CPU and its cores, memory, operating system,
compiler, the GPU with its memory, driver and support for doubles, whether a laptop was on its battery, and how busy the
machine was at the start. The name of the machine and of the user are not in it.

If `memory_the_cpu_can_write_gb` in the results is far less than `memory_gb`, then the GPU reads some of its input over
PCIe, because its resizable BAR is off, and that slows down the solves.
