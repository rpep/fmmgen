"""Vulkan compute shaders for the spherical-harmonic backend: M2L; P2P is that of `fmmgen.vulkan`.

The driver, its units and the header are those of the Cartesian backend (see `fmmgen.vulkan`): M2L and P2P run on the
GPU in single precision, and the other stages on the CPU.

M2L is O(p^3), by rotation. The matrix that rotates the harmonics of degree n so that the displacement d is along z
would have to be computed for every pair of cells, but with P, the reflection that swaps y and z, the rotation is

    P Rz(theta) P Rz(-phi)

where theta and phi are the angles of d. Rz only mixes the entries m and -m, by the cosine and sine of an angle, and the
matrices of P are constants, which are their own inverses and three quarters zeros. In between is a shift along z, and
afterwards the same back. The shader is straight-line code with all of those constants in it.

Expansions are uploaded as coefficients of orthonormal harmonics, whose size does not grow like (2n)! as that of the
ones in `fmmgen.sh_math` does: the header has the factors between them.
"""
from functools import lru_cache

import numpy as np

from . import sh_math as sm
from .utils import output_derivatives, source_size

MAX_ORDER = 16   # single precision gains nothing from 12 on


@lru_cache(maxsize=None)
def swap_matrices(p):
    """[B_n], with S_n(x, z, y) = B_n S_n(x, y, z) for the orthonormal harmonics S_n of degree n."""
    points = np.random.default_rng(0).normal(size=(6 * p + 6, 3))
    points /= np.linalg.norm(points, axis=1)[:, None]
    slot = sm.slot_scale(p)
    size = np.array([1 if k >= 0 else -1 for n in range(p + 1) for k in range(-n, n + 1)])   # M has conjugates
    scale = size * slot**2 / sm.basis_scales(p)[1]
    here = np.array([scale * sm.solid_R(p, *x) for x in points])
    there = np.array([scale * sm.solid_R(p, *x) for x in points[:, [0, 2, 1]]])
    out = []
    for n in range(p + 1):
        s = slice(n * n, (n + 1)**2)
        # The last digits depend on the maths library: rounded, the shader is the same on every machine.
        B = np.linalg.lstsq(here[:, s], there[:, s], rcond=None)[0].T.round(10) + 0.0
        out.append(np.where(abs(B) < 1e-9, 0.0, B))
    return out


class _Code:
    """Straight-line code on expansions, which are lists of names, or None for entries that are 0."""

    def __init__(self):
        self.lines, self.count = [], 0

    def sum(self, terms):
        """A new variable for the sum of [(number, name, ...)], products of a constant and names."""
        text = ""
        for c, *names in terms:
            if c == 0.0 or None in names:
                continue
            size = f"{abs(c):.17g}"
            factors = [size if "." in size or "e" in size else size + ".0"] * bool(abs(abs(c) - 1.0) > 1e-12) + names
            sign = "-" if c < 0 else "+"
            text += (f" {sign} " if text else sign.strip("+")) + "*".join(factors or ["1.0"])
        if not text:
            return None
        self.count += 1
        self.lines.append(f"  float v{self.count} = {text};")
        return f"v{self.count}"

    def turn(self, p, c, cos, sin, sign):
        """Rotate about z by sign times the angle whose multiples have these cosines and sines, (number, names...)."""
        out = list(c)
        for n in range(1, p + 1):
            for m in range(1, n + 1):
                a, b = c[sm.ire(n, m)], c[sm.iim(n, m)]
                out[sm.ire(n, m)] = self.sum([(cos[m][0], *cos[m][1:], a), (-sign * sin[m][0], *sin[m][1:], b)])
                out[sm.iim(n, m)] = self.sum([(cos[m][0], *cos[m][1:], b), (sign * sin[m][0], *sin[m][1:], a)])
        return out

    def swap(self, p, c):
        out = []
        for n, B in enumerate(swap_matrices(p)):
            out += [self.sum(list(zip(row, c[n * n:(n + 1)**2]))) for row in B]
        return out

    def multiples(self, p, name, cos, sin):
        """Cosines and sines of 0 to p times an angle."""
        c, s = [(1.0,), (1.0, cos)], [(0.0,), (1.0, sin)]
        for m in range(2, p + 1):
            self.lines.append(f"  float {name}c{m} = {c[-1][1]}*{cos} - {s[-1][1]}*{sin}, "
                              f"{name}s{m} = {s[-1][1]}*{cos} + {c[-1][1]}*{sin};")
            c.append((1.0, f"{name}c{m}"))
            s.append((1.0, f"{name}s{m}"))
        return c, s


def m2l_body(p, keep=None):
    """GLSL statements that add to L what M does at the displacement (x, y, z). keep: the entries that expansions in the
    plane z = 0 have, in their order."""
    code, shift = _Code(), sm.zshift_table(p)
    code.lines += ["  float across2 = x*x + y*y;", "  float r1 = inversesqrt(across2 + z*z);",
                   "  float across = sqrt(across2), to = across > 0.0 ? 1.0/across : 0.0;",
                   "  float cp = across > 0.0 ? x*to : 1.0, sp = y*to;"]
    code.lines += [f"  float r{k} = r{k - 1}*r1;" for k in range(2, p + 2)]
    phi = code.multiples(p, "p", "cp", "sp")
    if keep is None:
        code.lines.append("  float ct = z*r1, st = across*r1;")
        theta = code.multiples(p, "t", "ct", "st")
    else:   # a right angle
        theta = tuple([(v[m % 4],) for m in range(p + 1)] for v in ((1.0, 0.0, -1.0, 0.0), (0.0, 1.0, 0.0, -1.0)))
    places = {i: k for k, i in enumerate(keep if keep is not None else range((p + 1)**2))}
    c = [f"M[{places[i]}]" if i in places else None for i in range((p + 1)**2)]
    c = code.swap(p, code.turn(p, code.swap(p, code.turn(p, c, *phi, -1)), *theta, 1))
    # Each power of 1/r goes with a degree, so that none is large.
    c = [v and code.sum([(1.0, f"r{int(i**0.5) + 1}", v)]) for i, v in enumerate(c)]
    local = []
    for n in range(p + 1):
        for m in range(-n, n + 1):
            v = code.sum([(shift[n, j, abs(m)], c[j * j + j + m]) for j in range(abs(m), p + 1)])
            local.append(v if n == 0 or v is None else code.sum([(1.0, f"r{n}", v)]))
    c = code.turn(p, code.swap(p, code.turn(p, code.swap(p, local), *theta, -1)), *phi, 1)
    code.lines += [f"  L[{k}] += {c[i]};" for i, k in places.items() if c[i]]
    return "\n".join(code.lines)


def write_sh_vulkan(name, orders, out_dir, prefix="", source_order=0, field=True, gradient=False, planar=False,
                    half=False, near_kernel=None):
    """Write the shaders and {name}_vulkan.h. planar: also those for the plane z = 0, or "in-plane"; half: if expansions
    there have only half of the entries. near_kernel: for P2P, if not 1/r. Returns the file names."""
    from .generator import in_plane_sources
    from .kernel import _ops_P2P_orders, _planar_ops, power_law
    from .vulkan import KernelShaders, m2l_text, shader_files

    if max(orders) > MAX_ORDER:
        raise ValueError(f"spherical orders for the GPU run to {MAX_ORDER}, as single precision gains nothing beyond")
    kernel = near_kernel or power_law(1)
    coords = list(kernel.variables)
    shaders = KernelShaders(kernel, coords, source_order, source_size(source_order, planar), debug=False)
    scales, stems = [], []
    for p in orders:
        for variant, suffix in (("full", ""), ("planar", "xy"))[:1 + bool(planar)]:
            keep = None if variant == "full" else sm.planar_keep(p) if half else list(range((p + 1)**2))
            entries = list(range((p + 1)**2)) if keep is None else keep
            degrees = [int(i**0.5) for i in entries]
            operator = f"M2L{suffix}_{p}"
            stem = f"{name}_{operator}"
            shaders.texts.append((operator, m2l_text(p, variant, m2l_body(p, keep), degrees, degrees)))
            shaders.functions.append(None)
            shaders.m2l.append((p, variant, operator, degrees, degrees, 0))
            into, out = sm.basis_scales(p)
            scales += [f"static const double {stem}_{which}[] = {{{', '.join(repr(float(v)) for v in values)}}};"
                       for which, values in (("into", into[entries]), ("out", 1.0 / out[entries]))]
            stems.append(stem)
    scales += [f"#define FMMGEN_{prefix.upper()}VULKAN_SCALES 1",
               "/* As the table of M2L: what turns M into the coefficients that it takes, and its results into L. */",
               f"static const double *const {prefix}fmmgen_vulkan_scales[][2] = {{",
               *(f"  {{{stem}_into, {stem}_out}}," for stem in stems), "};"]
    orders = _ops_P2P_orders(kernel, True, field, source_order, gradient=gradient)
    if planar == "in-plane":
        orders = [in_plane_sources(ops, source_order) for ops in orders]
    degrees = output_derivatives(3, True, field, gradient)
    shaders.add_p2p("full", orders, degrees)
    if planar:
        shaders.add_p2p("planar", [_planar_ops(ops, range(len(ops)), {}, coords[2]) for ops in orders], degrees)
    shaders.write(name, out_dir, prefix, scales)
    return shader_files(name, [operator for operator, _ in shaders.texts])
