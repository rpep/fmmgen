# Periodic copies

*`period=` and `copies=` of a domain, `Space` or `Plane`, with every backend. [The guide](../guides/periodic.md) says how to use them.*

## The idea

Copies of the particles that are close to the targets are ordinary sources, so they go into the tree. The effect of all the
others, however many, is smooth where the targets are. So it can be tabulated on a small grid once, when the tree is built.

## How it is done

Let $T$ be the displacement of a copy. Everything beyond the closest copies adds up to one function of the vector $d$ between
target and source:

$$F(d) = \sum_{T\ \text{far}} G(d - T).$$

1. $F$ is computed at 26 Chebyshev points along each axis.
2. From that table follows a matrix $F(v_b - u_a)$ between a grid around the sources and one around the targets, with $p + 4$ points along
   each edge for order $p$, but at least 8 and at most 14.
3. Each solve takes the sources to their grid, multiplies by the matrix, and interpolates at the targets, much as the
   [interpolation](interpolation.md) method does between cells.

For infinitely many copies, the sum is taken over larger and larger blocks of copies, symmetric about the middle. What is
left out goes down as known powers of the block's size, so the limit is extrapolated from several sizes. Leaving out the
smallest block gives an estimate of the error, and an error message if it is above 1e-7. Kernels that decay exponentially are
simply added up until nothing changes.

## Sums that do not converge

For charges with 1/r the plain sum grows without limit. Then $F(d) - F(0)$ is used, which changes potentials by a constant, or by
nothing if the charges add up to 0, and never the field. If even that has no limit, as for 1/r repeated in three dimensions, the
answer depends on the shape of the whole sample. fmmgen raises an error rather than choosing one.

## Where it is

`fmmgen/periodic.py`.

## References

The combination of these steps is fmmgen's own and does not follow one paper. The interpolation is that of Fong and Darve
(2009), in the [references](../references.md).
