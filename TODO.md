# To do

- CUDA driver, so that `fmmgen.FMM(target="cuda")` works. `targets="cuda"` already prints the operators as
  `__device__` functions, but they have only been compiled as C++, never with nvcc or on an NVIDIA GPU.
- `backend="auto"` with a tolerance, which needs measured errors and timings of each backend, as orders are not
  comparable between them.
- `backend="spherical"` with `target="vulkan"`.
- `backend="interpolation"` with `target="vulkan"`. M2L can use the shaders of the kernel-independent backend.
