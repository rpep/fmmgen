# Dipoles and quadrupoles

Sources can be charges, dipoles and quadrupoles, alone or together, with every backend, on the CPU and the GPU:

```python
fmm = fmmgen.FMM(order=6)
phi, field = fmm(x, dipoles=p)
phi, field = fmm(x, charges=q, dipoles=p, quadrupoles=Q)
```

All that are given are added up in one solve. Each number of a source multiplies a derivative of the kernel, taken at the point
where the potential is wanted:

| | Shape | Order of the numbers | Potential |
|---|---|---|---|
| `charges` | `(n,)` | | $q\,G$ |
| `dipoles` | `(n, 3)` | x, y, z | $\sum_a p_a\,\partial_a G$ |
| `quadrupoles` | `(n, 6)` | xx, xy, xz, yy, yz, zz | $\sum_{a \le b} Q_{ab}\,\partial_a \partial_b G$ |

- For 1/r that makes a dipole minus the usual one, so pass `-p`.
- Each pair of axes comes once in a quadrupole. If yours is a symmetric matrix that is summed over all nine entries, double xy, xz and
  yz.
- In [a plane](plane.md), sources that lie in it can be `(n, 2)` and `(n, 3)`. With a [two-dimensional kernel](kernels.md#kernels-of-two-dimensions)
  they always are.

## At different positions

The kinds need not be at the same points, nor be as many:

```python
tree = fmm.build(charges=x, dipoles=y)
phi, field = tree(charges=q, dipoles=p)      # at all of them: first x, then y
phi, field = tree(dipoles=p)                 # the charges are 0

phi, field = fmm(charges=(x, q), dipoles=(y, p))      # the same as the first, in one call
```

With `targets` the results are at those points instead. Where a charge and a dipole are at the same point, neither acts on the
other.

## What it costs

Nothing if you don't use it: every combination has code of its own, which is generated and compiled when it is first needed.

For 50,000 sources of each kind at the same points, one solve took 40% to 80% of the time of one for each kind, mostly about
60%, and at different points mostly 50% to 90%. The default `ncrit` can suit the larger number of points badly. With the spherical
backend and all three kinds at different points, one solve took nearly twice as long as separate ones, but 80% with `ncrit=128`.

The `order` must be at least one more than that of the highest sources, 0 for charges, 1 for dipoles and 2 for quadrupoles, and two
more for the [gradient of the field](../getting-started.md#the-gradient-of-the-field).

## Sources without a name

`source_order` says what sources without a name are, and has them compiled when the `FMM` is made, rather than at the first
solve:

```python
phi, field = fmmgen.FMM(order=6, source_order=1)(x, p)            # dipoles
phi, field = fmmgen.FMM(order=6, source_order=(0, 1))(x, s)       # s is (n, 4): a charge, then a dipole
phi, field = fmmgen.FMM(order=6, source_order=3)(x, octupoles)    # for these there is no name
```

[`generate`](generating-code.md) takes the same `source_order`. Code for several orders has one more direct sum for each of
them, `P2P_batch_s0`, `P2P_batch_s1` and so on, for sources with the numbers of only that order. There are none in Fortran.
