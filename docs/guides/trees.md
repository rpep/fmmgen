# Choosing a tree, and moving points

The points are sorted into a tree of cells, so that groups that are far apart can act on each other as a whole. There are two
kinds:

```python
tree = fmm.build(x)                     # a k-d tree, whose cells fit the points, if the backend can
tree = fmm.build(x, tree="octree")
phi, field = fmm(x, q, tree="octree")
```

- An **octree** cuts a cube into eight, then each of those, until there are fewer than `ncrit` points in each. Its cells are on
  a grid. The kernel-independent and interpolation backends rely on that, and have no other.
- A **k-d tree** cuts the points in two, across the middle of the longest side of the box around them, and fits a new box around each half. Cells
  stay close to cubes, and there are no empty or oversized ones. It is the default of the Cartesian and spherical backends.

In a plane an octree cuts into four, and a k-d tree works the same way.

## Which one

For films, wires, surfaces and clusters, a k-d tree. An octree can be a little faster in a filled cube, most of all where cells cost more, as
with Yukawa on a GPU, where it took 32 ms against 44 ms. Times for 100,000 charges (50,000 with the spherical backend on the CPU) at order 6 on an M2
Pro, in ms, with each tree's default `theta` and `ncrit`:

| | Cartesian, CPU | | Cartesian, GPU | | spherical, CPU | | spherical, GPU | |
|---|---|---|---|---|---|---|---|---|
| | octree | kd | octree | kd | octree | kd | octree | kd |
| cube | 137 | 133 | 20 | 22 | 263 | 91 | 22 | 24 |
| film, 1 : 1 : 0.01 | 80 | 34 | 12 | 8 | 57 | 24 | 13 | 8 |
| strip, 1 : 0.13 : 0.01 | 70 | 44 | 13 | 9 | | | 13 | 8 |
| surface of a sphere | 52 | 36 | 12 | 8 | | | 12 | 9 |
| clusters | 253 | 222 | 47 | 40 | 228 | 141 | 51 | 43 |

The spherical backend gains in the cube because the octree's leaves happen to be too small there, which `ncrit=128` also cures.

## Moving points

`tree.update(x)` moves the points of a tree. Give what was given to `build`, targets included, as many points in the same order:

```python
for step in range(1000):
    x += dt * v
    tree.update(x)
    phi, field = tree(q)
```

After small steps it keeps the cells, which takes about 3 ms for 100,000 points on an M2 Pro, against about 10 ms for a new tree.
When the cells no longer suit the points it builds the tree again, so the accuracy stays that of a new one. An octree keeps its
cells for longer, as they are less closely fitted. It returns
whether the cells were kept. The kernel-independent and interpolation backends, and periodic systems, always build again.

## The opening angle of each

Two cells act on each other as a whole if they are [far enough apart for their sizes](../methods/trees.md), by `theta`. A box that fits its points is
smaller than a cell of an octree with the same ones, so with the same `theta` it is opened later, and the error is larger. The default is
therefore 0.34 for a k-d tree, and 0.4 for an octree. The mean errors are then within a factor of three of each other, except where
an octree is more careful than it needs to be, as for points along a line, or for the far field of a neutral
periodic film, where its errors were 3 to 5 times smaller. A smaller `theta` makes up for that.

`ncrit` is 32 for a k-d tree and 64 for an octree. It is 64 for both where larger leaves are faster: at order 8 and above on the GPU, 10
and above on the CPU, and with the spherical backend on the CPU. A k-d tree stops as soon as there are
fewer points than that, whereas cutting into eight often goes far below it.
