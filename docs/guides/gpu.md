# Running on a GPU

```python
fmm = fmmgen.FMM(order=6, target="vulkan", accurate=True)
phi, field = fmm(x, q)
```

This needs a Vulkan driver, its headers and loader, and the `glslc` compiler. On a Mac,
`brew install molten-vk vulkan-loader vulkan-headers shaderc` installs them all. `fmmgen.available_targets()` says whether
a GPU can be used and, if not, what is missing. `FMMGEN_VK_DEVICE=1` picks another GPU by its index.

With the Cartesian backend, M2L and P2P run on the GPU and the other stages on the CPU. With the kernel-independent and
interpolation backends every stage runs on the GPU. The spherical backend has no GPU version.

## Single precision

The GPU works in single precision, as Apple's have no double precision at all. So there is an error below which a higher
order does not help. Nearly all of it comes from the direct sums, where rounded positions are subtracted. `accurate=True`
carries positions there as pairs of floats, which lowers the error of the field some 40 times.
[Choosing a backend](backends.md) has times and errors with and without it.

## Without Python

The C++ example runs on a GPU too: see
[its instructions](https://github.com/rpep/fmmgen/tree/master/examples#running-on-a-gpu).
