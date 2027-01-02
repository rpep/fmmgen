# Trees and traversal

The particles go into cells, which are split while they hold too many: `ncrit` or more in the free driver, more than `ncrit`
in the grid one. Crowded regions get small cells and empty ones none. There are two kinds of tree:

- An **octree** splits a cube into eight. The grid driver always uses one, as M2L relies on where its cells are. For points
  [in a plane](../guides/plane.md) the free driver uses a quadtree.
- A **k-d tree** takes the box around the points of a cell, splits it in two across the middle of its longest side, and fits a new
  box around each half. It is the default of the free driver. Cells stay close to cubes, and none are empty or much larger
  than what they hold. As they split in two and not in eight, leaves are also fuller.

[Choosing a tree](../guides/trees.md) compares their speed.

What differs between the two drivers is how they decide which cells act on each other through expansions.

## Free: any two cells that are far enough apart

*Used by the Cartesian and spherical methods. Code: `examples/tree.cpp` and `examples/calculate.cpp`.*

Take two cells with radii $r_A$ and $r_B$, from centre to corner, whose centres are $R$ apart. They act on each other through
their expansions if

$$r_A + r_B < \theta R.$$

If not, the larger one is split and the question asked again for its children. Two leaves that are still too close are added
up directly. Starting from the root paired with itself, this covers every pair of particles exactly once. It is the
traversal of Dehnen (2002), and is often called a *dual* traversal, as it goes down two trees at once.

`theta` is the opening angle. In a k-d tree $r$ is the distance to the furthest particle rather than
to a corner, which is smaller for the same ones, so the same `theta` accepts cells that are closer together and is less accurate. That
is why its default is 0.34, and 0.4 for an octree. Two cells that are just accepted at 0.4 have centres 2.5 times as far apart as their radii
together. The error of an expansion falls roughly as a power of `theta` that grows with the order.

The offset between two such cells can be anything, so M2L has to be a function that takes any offset.

## Grid: cells of the same size, at a few offsets

*Used by the kernel-independent and interpolation methods. Code: `examples/kifmm/kifmm_tree.cpp`.*

A cell takes part in M2L with those children of its parent's neighbours that do not touch it, as in the original FMM of
Greengard and Rokhlin (1987). All are of its own size, and there are only a few possible offsets between them. So whatever
M2L needs can be computed once for each, and M2L itself done by Fourier transform.

Leaves at different depths need more than that. Following Carrier, Greengard and Rokhlin (1988), each cell has four lists:

| List | Which cells | Stage |
|---|---|---|
| U | leaves that touch this leaf | P2P |
| V | children of the parent's neighbours that do not touch it | M2L |
| W | smaller cells near this leaf, that do not touch it though their parents do | M2P: from their expansion to the particles |
| X | larger leaves, for which this cell is in W | P2L: from their particles to this cell's local expansion |

Where a W or X interaction would involve fewer particles than an expansion has numbers, they are added up directly instead.
There is no opening angle: accuracy depends on the order alone.

## Barnes-Hut

`method="barnes-hut"` uses the free driver's tree but no local expansions. Each target goes down the tree by itself, and takes
a cell's multipole expansion as soon as its half-width is no more than `theta` times its distance. The time grows as
$N \log N$, not $N$. It is there to compare with, always runs on the CPU, and is the method of Barnes and Hut (1986), with
expansions of any order.

## References

```{include} ../../REFERENCES.md
:start-after: "## Fast multipole and tree methods"
:end-before: "## Cartesian expansions"
```
