# Accuracy and speed

Two settings decide the error of the Cartesian and spherical backends, and most of the time they take:

- `order`: how many terms an expansion keeps.
- `theta`, the opening angle: how close two cells may be, for their size, and still act on each other through expansions.
  Smaller is more accurate and slower. The default is 0.4.

These are for 60000 random charges in a cube and in a thin film (1 : 1 : 0.01), with the Cartesian backend on an M2 Pro.
Errors are those of the field at each particle, relative to the field there: the mean, what 99% of the particles are below,
and the worst particle. Times are for one solve on the CPU, and on the GPU with `accurate=True`.

| | order | theta | CPU | GPU | mean | 99% | max |
|---|---|---|---|---|---|---|---|
| cube | 4 | 0.5 | 32 ms | 7 ms | 9e-4 | 5e-3 | 5e-2 |
| | 4 | 0.4 | 53 ms | 9 ms | 3e-4 | 2e-3 | 1e-2 |
| | 4 | 0.3 | 106 ms | 16 ms | 7e-5 | 4e-4 | 2e-3 |
| | 6 | 0.5 | 52 ms | 10 ms | 1e-4 | 6e-4 | 5e-3 |
| | **6** | **0.4** | 81 ms | 13 ms | 2e-5 | 1e-4 | 9e-4 |
| | 6 | 0.3 | 159 ms | 25 ms | 3e-6 | 2e-5 | 1e-4 |
| | 8 | 0.5 | 104 ms | 27 ms | 1e-5 | 8e-5 | 6e-4 |
| | 8 | 0.4 | 160 ms | 42 ms | 2e-6 | 1e-5 | 7e-5 |
| | 8 | 0.3 | 309 ms | 115 ms | 1e-7 | 7e-7 | 6e-6 |
| film | 4 | 0.4 | 32 ms | 6 ms | 1e-4 | 5e-4 | 6e-3 |
| | 6 | 0.5 | 25 ms | 6 ms | 3e-5 | 2e-4 | 2e-3 |
| | **6** | **0.4** | 36 ms | 7 ms | 8e-6 | 5e-5 | 1e-3 |
| | 6 | 0.3 | 59 ms | 10 ms | 9e-7 | 5e-6 | 4e-5 |
| | 8 | 0.4 | 51 ms | 14 ms | 7e-7 | 4e-6 | 8e-5 |

- **The mean hides the worst particles.** The largest error is some 30 to 120 times the mean. It is often at a particle
  where the field nearly cancels, so that a small error is large beside it: relative to the typical field, the worst one at
  order 6 and `theta=0.4` is 2e-5 in the cube. Decide which of these matters to you.
- **Use order 6 rather than 4 with a smaller `theta`.** It is as accurate at 0.5 as order 4 at 0.3, in half the time.
  Beyond that, a higher order and a smaller `theta` cost about the same on the CPU, and on the GPU a smaller `theta` is
  cheaper.
- **The GPU works in single precision**, so its mean error does not go below about 2e-7. Use the CPU for less.
- **Sums that cancel need more care.** In a neutral periodic film, what is left at some distance from it is much smaller than
  what each charge contributes. The error of the field there, relative to that small rest, was 1e-2 at `theta=0.4` and 1e-6
  at 0.15.

Other points, sources and kernels differ, so measure your own, against direct sums at a sample of the points:

```python
tree = fmmgen.FMM(order=6).build(x)
print(tree.errors(q)["field"])       # whole, mean, median, p99, max, worst

print(fmmgen.compare(x, q, order=[4, 6, 8], theta=[0.5, 0.4, 0.3]))     # errors and times of every combination
print(fmmgen.compare(x, q, order=6, backend=["cartesian", "spherical", "interpolation"]))
```

Both take 1000 points unless you say `samples=`, or `samples=None` for all of them. A sample gives a good mean, but can miss
the worst particles. `compare` takes any options of `FMM` and `build`, and tries every value of those that are lists.

## Several sets of sources

When several sets of sources have the same positions, such as the three components of a current, or many right-hand sides of a
linear system, solve for them together:

```python
phi, field = tree(Q)       # Q: (n, sets) charges, or (n, sets, 3) dipoles
```

The Cartesian and kernel-independent backends then share the geometry of up to eight sets, on the CPU and the GPU. How many
times faster that was than one set after the other, on an Apple M2 Pro. With the Cartesian backend on the CPU, for 30,000
random points in a cube:

| | 2 sets | 3 | 4 | 8 |
|---|---|---|---|---|
| 1/r, order 4 | 1.5 | 1.6 | 2.1 | 2.7 |
| 1/r, order 8 | 1.6 | 1.6 | 2.1 | 2.4 |
| 1/r, dipoles, order 6 | 1.5 | 1.5 | 2.1 | 2.4 |
| Yukawa, order 6 | 2.0 | 2.5 | 3.4 | 5.2 |

With the kernel-independent one at order 6, and on the GPU for 200,000 points:

| | 2 sets | 4 | 8 |
|---|---|---|---|
| kernel-independent, CPU, 1/r | 1.7 | 2.7 | 3.9 |
| Helmholtz | 1.9 | 3.2 | 4.2 |
| dipoles | 1.25 | 2.1 | 2.85 |
| kernel-independent, GPU, 1/r | 1.2 | 1.3 | 1.6 |
| Helmholtz | 1.3 | 1.5 | 1.8 |
| dipoles | 1.1 | 1.25 | 1.6 |
| Cartesian, GPU, 1/r | 1.3 | 1.65 | 1.8 |
| Yukawa | 1.2 | 1.5 | 1.7 |
| dipoles | 1.2 | 1.7 | 1.9 |

Kernels that take longer to compute than 1/r gain more. The errors are the same. The first use compiles operators for 2, 4 or 8
sets, whichever is enough, and `Tree` keeps another tree for them, so if there will only be several sets, `fmm(x, Q)` builds
one tree rather than two.

The spherical and interpolation backends solve for one set after the other, and so does the kernel-independent one with
`gradient=True`.

## What the errors are

| | |
|---|---|
| `whole` | root mean square of the error, relative to that of the exact values |
| `mean`, `median`, `p99`, `max` | of the error at each point, relative to the exact value there. 99% of the points are below `p99` |
| `worst` | the largest error at any point, relative to the root mean square of the exact values |
| `points` | how many points were compared |

`errors` returns these for `"potential"`, `"field"` and `"gradient"`, those of them that the `FMM` computes. `compare` returns a list with, for each combination, its `settings`,
the times to `build` and to `solve` in seconds, and `errors`, or in `problem` why it could not be run. Printing the list gives
a table.

Direct sums use `kernel` for all pairs, so with a [far kernel](kernels.md#a-simpler-kernel-far-away) the errors include what that
leaves out. For a periodic system the closest copies are added up exactly, and more distant ones as described in
[its guide](periodic.md).
