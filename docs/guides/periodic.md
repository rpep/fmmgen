# Other points and periodic systems

Both of these work with every backend, on the CPU and the GPU:

```python
# Evaluate at other points than the particles. A source exactly at one does not act on it.
phi, field = fmm.build(x, targets=points)(q)

# A film: repeat the particles forever at distances Lx and Ly along x and y.
film = fmmgen.Space(period=(Lx, Ly))
phi, field = fmmgen.FMM(6, domain=film)(x, q)

# A wire along z, and an array of 11 x 5 dots of which `x` is the one in the middle.
fmmgen.Space(period=(None, None, Lz))
fmmgen.Space(period=(Lx, Ly), copies=(11, 5))

# Points in a plane, repeated along both axes, or along x only.
fmmgen.Plane(period=(Lx, Ly))
fmmgen.Plane(period=(Lx, None))
```

An infinite lattice needs a sum that does not depend on how one goes to infinity. For 1/r, and so for charges
and for dipoles in magnetostatics, that is so in one or two dimensions. In three, the result depends on the shape of
the sample far away, so `period` with three distances is an error unless `copies` makes it finite; kernels that decay
faster, like Yukawa or Lennard-Jones, can repeat in all three. Potentials of charges with 1/r are relative to a
constant, which is 0 if they add up to 0. Fields have no such freedom.

Of the [two-dimensional kernels](kernels.md#kernels-of-two-dimensions), $K_0$ can repeat along both axes. $-\log r$ can along one,
with potentials relative to a constant like those of 1/r, and along both only with `copies`.

Give each particle once: not on both of two opposite faces that touch when repeated. Copies that are closer than about
the size of the sample are added to the tree, at most 8 for a film that is as long as it is wide, but more if it is
much longer in one direction than its period in another. All others, however many, go through one small grid
(`fmmgen/periodic.py`). They limit the relative accuracy to about 5e-6 at order 4, 2e-7 at 6 and 1e-9 at 10 and above. Solving
for 100,000 dipoles at order 6 takes, in ms on an M2 Pro:

| | no copies | infinite film, gap of 1% | infinite, gap as wide as the sample |
|---|---|---|---|
| Cartesian, CPU | 191 | 253 | 220 |
| kernel-independent, CPU | 77 | 213 | 102 |
| Cartesian, GPU | 16 | 49 | 37 |
| kernel-independent, GPU | 8 | 41 | 30 |
