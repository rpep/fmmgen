"""Where the particles are, and whether they repeat: the `domain` of an `fmmgen.FMM`."""
from dataclasses import dataclass
from typing import ClassVar

from .periodic import check_lattice


@dataclass(frozen=True, repr=False)
class Domain:
    """`Space` or `Plane`.

    period: repeat the sources at these distances along each axis, with None for one without copies. Results are for the
        original, or the targets.
    copies: how many there are along each axis, odd as the original is in the middle; by default infinitely many. That
        needs a kernel with a definite sum, which 1/r has in one or two dimensions but not in three, where it depends on
        the shape of the whole. If the sum of the kernel itself diverges, as it does for charges with 1/r, potentials
        are relative to a constant, which is 0 if the charges add up to 0.
    """
    period: tuple = None
    copies: tuple = None
    dim: ClassVar[int]

    def __post_init__(self):
        if self.period is None:
            if self.copies is not None:
                raise ValueError("copies needs a period")
            return
        period, copies = check_lattice(self.period, self.copies, self.dim)
        object.__setattr__(self, "period", period[:self.dim])
        object.__setattr__(self, "copies", copies and copies[:self.dim])

    def __repr__(self):
        given = [f"{name}={getattr(self, name)}" for name in ("period", "copies") if getattr(self, name) is not None]
        return f"{type(self).__name__}({', '.join(given)})"


class Space(Domain):
    """Three-dimensional space, with positions (n, 3).

    `Space()` is all of it, `Space(period=(Lx, Ly))` a film, and `Space(period=(None, None, Lz))` a wire along z.
    """
    dim = 3


class Plane(Domain):
    """A plane, with positions (n, 2). It is the domain of two-dimensional kernels, and for a three-dimensional one the
    plane z = 0, where the kernel is the same as in space.

    There, dipoles, and higher sources, can have all of their components, (n, 3), or only those in the plane, (n, 2),
    which is faster. `Plane(period=(Lx, Ly))` is an infinite film, and `Plane(period=(Lx, None))` a strip along x.
    """
    dim = 2
