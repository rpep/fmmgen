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
