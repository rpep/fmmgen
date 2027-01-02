"""The kernel-independent FMM: Vulkan compute shaders, and the kernel as a C function for the CPU.

A cell is represented by densities on a cube around it that reproduce its potential, instead of
by the coefficients of an expansion (Ying, Biros and Zorin, J. Comput. Phys. 196, 591, 2004).
All that needs of the kernel is its value, so the shaders here are the same for every kernel
except for one function, which is printed from the SymPy expression, and another for sources that are
not charges: the potential of a multipole satisfies the same equation as that of a charge. M2L is a convolution
between two such cubes, and is done by FFT.

`write_kifmm` writes {name}_kifmm.h, which has the kernel as a C function in double precision. That
is all the CPU solver needs, and both solvers compute their translation matrices from it. For Vulkan
it also writes, for each order p (points along an edge of the cube):

* {name}_KI_P2S_{p}.comp (particles to a surface: S2M and P2L), {name}_KI_S2P_{p}.comp (the
  reverse: L2P and M2P), {name}_KI_translate_{p}.comp (M2M, L2L and the change from potentials
  to densities) and {name}_KI_{forward,product,inverse}_{p}.comp (M2L);
* {name}_KI_P2P.comp.

The header embeds the shaders, once glslc has compiled them, if FMMGEN_VULKAN is defined.

examples/kifmm/ has the drivers, kifmm.cpp and vulkan_kifmm.cpp. They need Eigen for the singular value decompositions.
M2L is grouped by parent, and the pseudo-inverse is applied as two factors. Inspired by exafmm-t (Wang, Yokota
and Barba, JOSS 6, 3145, 2021).

The shaders work in units of the root cell's half-width H, and in single precision. For the
kernel G they evaluate H G(H d), which for a kernel like 1/r does not depend on H.

A density on a closed surface can reproduce any solution of a second-order elliptic equation
outside of it, so the kernel has to be the fundamental solution of one: laplacian(G) + c G = 0
away from the origin. That covers Laplace, Yukawa and Helmholtz.
"""
import os
import re

import sympy as sp

from .kernel import _ops_P2P, near_field, shell_indices, source_numbers, source_orders
from .printers import CCodePrinter, GLSLCodePrinter, lanes
from .utils import GCC_15, coefficients
from . import vulkan
from .vulkan import for_sets

MIN_ORDER = 2
MAX_ORDER = {"cpu": 16, "vulkan": 10}
SHADERS = {"to_surface": "P2S", "to_points": "S2P", "translate": "translate", "forward": "forward",
           "product": "product", "inverse": "inverse"}   # as the driver calls them
_r, _s, _u = sp.symbols("r s u", positive=True)


def helmholtz_constant(kernel):
    """c such that laplacian(G) + c G = 0 for r > 0, or a ValueError saying why the kernel does not qualify."""
    if kernel.dim != 3 or kernel.profile is None:
        raise ValueError("the kernel must be three-dimensional and depend on the distance only")
    R = sp.Symbol("R", positive=True)
    g = kernel.profile
    c = sp.simplify(-(sp.diff(g, R, 2) + 2 * sp.diff(g, R) / R) / g)
    if c.free_symbols:
        raise ValueError("the kernel must satisfy laplacian(G) + c G = 0, as those of Laplace, Yukawa and Helmholtz do")
    c = complex(c)
    if abs(complex(sp.limit(R * g, R, 0))) == 0:
        raise ValueError("the kernel must be singular at r = 0")
    decay = decay_rate(c)
    if decay and abs(complex((5 * g).subs(R, 5 / decay))) > abs(complex(g.subs(R, 1 / decay))):
        raise ValueError("the kernel must not grow with distance")
    return c


def decay_rate(c):
    """a, where solutions of laplacian(G) + c G = 0 fall off as exp(-a r)."""
    return abs((c**0.5).imag) if c.imag or c.real < 0 else 0.0


def _scaled(kernel):
    """The kernel s G(s r), and minus its radial derivative over r, split into real and imaginary parts.

    Returns [value], [slope] and [bend], with two entries each for a complex kernel. slope times the displacement
    is the field, and with the direction n of the displacement slope delta_ij + bend n_i n_j is its gradient."""
    g = kernel.profile.subs(sp.Symbol("R", positive=True), _s * _r)
    value = sp.powsimp(sp.expand(_s * g))
    slope = sp.expand(-sp.diff(value, _r) / _r)
    bend = sp.expand(sp.diff(slope, _r) * _r)
    parts = [e.as_real_imag() for e in (value, slope, bend)]
    if all(sp.simplify(im) == 0 for _, im in parts):
        return [[sp.powsimp(sp.expand(re_))] for re_, _ in parts]
    return [[sp.powsimp(sp.expand(e)) for e in p] for p in parts]


def is_homogeneous(kernel):
    """Whether G(s r) = G(r) / s, so that one set of translation matrices serves every level."""
    return not any(e.has(_s) for part in _scaled(kernel) for e in part)


def _reciprocal(e):
    """Negative powers of r as powers of u = 1/r."""
    return e.replace(lambda p: p.is_Pow and p.base == _r and p.exp.is_Integer and p.exp < 0,
                     lambda p: _u ** (-p.exp))


def _statements(exprs, names, printer, kind):
    """Assignments of exprs to names, after common subexpression elimination."""
    temporaries, reduced = sp.cse(exprs, symbols=(sp.Symbol(f"t{i}") for i in range(10000)))
    lines = [f"  {kind} {t} = {printer.doprint(e)};" for t, e in temporaries]
    return lines + [f"  {n} = {printer.doprint(e)};" for n, e in zip(names, reduced)]


def _source_exprs(kernel, source_order, gradient=False):
    """The potential and field of one source, as `_order_exprs` gives them, summed over its orders. If there are
    several, those of a source with only the numbers of the first follow, then of the second, and so on."""
    parts, first, each = len(_scaled(kernel)[0]), 0, []
    for s in source_orders(source_order):
        each.append(_order_exprs(kernel, s, first, gradient))
        first += len(shell_indices(3, s)) * parts
    return [[sum(e[1:], e[0]) for e in zip(*each)], *each] if len(each) > 1 else each


def _order_exprs(kernel, source_order, first, gradient=False):
    """Potential and field of one source, for the kernel s G(s r): four expressions, or eight with every real
    part followed by its imaginary part for a complex kernel. With `gradient` that of the field follows: xx, xy,
    xz, yy, yz and zz.

    The numbers S[first + i] of a source multiply the derivatives D_m G, |m| = source_order, as in the Cartesian
    operators. With f_0 = G and f_(k+1) = f_k' / r, those are sums of polynomials P_k(x) f_k. To stay within
    the range of a float for close pairs, they are written in terms of the direction e = x / r and
    h_k = r^(2k) f_k, which like the kernel is about 1/r, times a power of u = 1/r."""
    e = sp.symbols("ex ey ez")
    shell = sorted(shell_indices(3, source_order).items(), key=lambda item: item[1])
    parts = len(_scaled(kernel)[0])

    def differentiate(polynomials, d):
        out = [sp.diff(p, e[d]) for p in polynomials] + [sp.Integer(0)]
        for k, p in enumerate(polynomials):
            out[k + 1] += p * e[d]
        return out

    def contract(part):
        total = [sp.Integer(0)] * (source_order + 1)
        for m, i in shell:
            term = [sp.Symbol(f"S[{first + parts * i + part}]")]
            for d in range(3):
                for _ in range(m[d]):
                    term = differentiate(term, d)
            total = [a + b for a, b in zip(total, term)]
        out = [total] + [[-p for p in differentiate(total, d)] for d in range(3)]
        if gradient:
            out += [differentiate(out[1 + i], j) for i in range(3) for j in range(i, 3)]
        return out

    f = _s * kernel.profile.subs(sp.Symbol("R", positive=True), _s * _r)
    h = []
    for k in range(source_order + 2 + gradient):
        re_, im = sp.expand(_r ** (2 * k) * f).as_real_imag()
        h.append([sp.powsimp(sp.expand(v)) for v in ((re_, im) if parts == 2 else (re_,))])
        f = sp.expand(sp.diff(f, _r) / _r)
    q = [contract(part) for part in range(parts)]
    out = []
    for row in range(10 if gradient else 4):
        power = _u ** (source_order + (row > 0) + (row > 3))
        terms = range(len(q[0][row]))
        re_ = sum(q[0][row][k] * h[k][0] for k in terms)
        if parts == 1:
            out.append(power * re_)
        else:
            out.append(power * (re_ - sum(q[1][row][k] * h[k][1] for k in terms)))
            out.append(power * sum(q[0][row][k] * h[k][1] + q[1][row][k] * h[k][0] for k in terms))
    return out


def _with_phases(exprs, printer):
    """(lines, exprs): sin and cos of the same angle come from one call."""
    angles = sorted({f.args[0] for e in exprs for f in e.atoms(sp.sin, sp.cos)}, key=str)
    lines = []
    for i, a in enumerate(angles):
        lines.append(f"  vec2 phase{i} = unitPhase({printer.doprint(a)});")
        exprs = [e.subs({sp.cos(a): sp.Symbol(f"phase{i}.x"), sp.sin(a): sp.Symbol(f"phase{i}.y")}) for e in exprs]
    return lines, exprs


def _glsl_sources(kernel, source_order, gradient=False):
    if source_orders(source_order) == (0,):
        return _CHARGES
    printer, bodies, parts = GLSLCodePrinter(minpow=64), [], len(_scaled(kernel)[0])
    for kind in _source_exprs(kernel, source_order, gradient):
        lines, exprs = _with_phases([_reciprocal(e) for e in kind], printer)
        names = [f"total[{i}]" for i in range(len(exprs))]
        bodies.append(dict(POTENTIAL="\n".join(lines + _statements(exprs[:parts], names, printer, "float")),
                           FIELD="\n".join(lines + _statements(exprs, names, printer, "float"))))
    text = _MULTIPOLES.replace("@NUMBERS@", str(len(source_numbers(source_order)) * parts))
    return each_kind(text, "VALUE sourcePotential(", bodies)


_MODE = "layout(constant_id = 1) const uint MODE = 0u;\n"


def each_kind(text, start, bodies):
    """GLSL functions sourcePotential and sourceField: the template `text`, from `start`, with each of `bodies` filled
    in. If there are several, the first is for a source with the numbers of several orders, and the others for
    one with those of only one; the constant MODE says which to call."""
    split = text.index(start)
    head, functions, out = text[:split], text[split:], []
    for i, body in enumerate(bodies):
        one = functions
        for name, code in body.items():
            one = one.replace(f"@{name}@", code)
        if len(bodies) > 1:
            one = one.replace("sourcePotential(", f"sourcePotential{i}(").replace("sourceField(", f"sourceField{i}(")
        out.append(one)
    if len(bodies) > 1:
        head += _MODE + "const uint KIND = MODE >> 2u;\n\n"
        for kind, name in (("VALUE", "sourcePotential"), ("FIELD", "sourceField")):
            choices = "".join(f"  if (KIND == {i}u) return {name}{i}(d, q);\n" for i in range(1, len(bodies)))
            out.append(f"{kind} {name}(vec3 d, Source q) {{\n{choices}  return {name}0(d, q);\n}}\n\n")
    return head + "".join(out)


def direct_sums(source_order):
    """The P2P shader after the functions for the kernel and the sources."""
    return _P2P.replace(_MODE, "") if len(source_orders(source_order)) > 1 else _P2P


def _glsl_coefficients(kernel, source_order):
    """Functions for what each number of a source is multiplied by: in its potential, and in the field too."""
    parts = len(_scaled(kernel)[0])
    n = len(source_numbers(source_order)) * parts
    if source_orders(source_order) == (0,):
        value = ["g[0] = value;"] if parts == 1 else ["g[0] = value.x; g[1] = value.y;"]
        field = [f"g[{1 + d}] = d.{c} * slope;" if parts == 1 else
                 f"g[{2 + 2 * d}] = d.{c} * slope.x; g[{3 + 2 * d}] = d.{c} * slope.y;" for d, c in enumerate("xyz")]
        bodies = [["  VALUE value = kernelValue(r, u);", *(f"  {v}" for v in value)],
                  ["  VALUE value, slope;", "  kernelBoth(r, u, value, slope);", *(f"  {v}" for v in value + field)]]
    else:
        printer = GLSLCodePrinter(minpow=64)
        lines, exprs = _with_phases([_reciprocal(e) for e in _source_exprs(kernel, source_order)[0]], printer)
        rows = coefficients(exprs, [sp.Symbol(f"S[{i}]") for i in range(n)])
        # An imaginary source gives i times what a real one does.
        flat = [rows[parts * row + c][m] for row in range(4) for m in range(0, n, parts) for c in range(parts)]
        bodies = [["  float ex = d.x * u, ey = d.y * u, ez = d.z * u;", *lines,
                   *_statements(e, [f"g[{i}]" for i in range(len(e))], printer, "float")] for e in (flat[:n], flat)]
    return "\n".join(
        f"void {name}(vec3 d, out float g[{size}]) {{\n  float r2 = dot(d, d);\n"
        "  float u = r2 == 0.0 ? 0.0 : inversesqrt(r2), r = r2 * u;\n" + "\n".join(body) + "\n}\n"
        for name, size, body in zip(("potentialCoefficients", "sourceCoefficients"), (n, 4 * n), bodies))


def _products(rows, numbers, parts, to, q):
    """GLSL statements that add the products of coefficients g and the numbers of a source to those of `rows` rows.

    to, q: format strings of the names of these, which hold a number for each set of sources."""
    lines = []
    for row in range(rows):
        for c in range(parts):
            terms = []
            for m in range(numbers // parts):
                g = [f"g[{(row * (numbers // parts) + m) * parts + k}]" for k in range(parts)]
                a = [q.format(m * parts + k) for k in range(parts)]
                if parts == 1:
                    terms.append(f"{g[0]} * {a[0]}")
                else:
                    terms.append(f"{g[0]} * {a[c]} {'+' if c else '-'} {g[1]} * {a[1 - c]}")
            lines.append(f"{to.format(row * parts + c)} += {' + '.join(terms)};")
    return lines


def _several(template, vectors, numbers, parts):
    """One of the shaders for several sets of sources, from its template."""
    fields, sets = range(4 * parts), range(vectors)
    indent = "      "

    def each(text, items):
        return "\n".join(text.format(i) for i in items)

    def element(name, v):
        return f"{name}[{v // 4}][{v % 4}]" if vectors == 8 else f"{name}[{v}]"

    def value(names, v):
        return f"vec2({', '.join(element(n, v) for n in names)})" if parts == 2 else element(names[0], v)

    zero = "fmmgen_vector(0.0)"
    wanted = ["WANT_POTENTIAL" if i < parts else "WANT_FIELD" for i in fields]
    densities = [", ".join(f"density[base + {v}u * push.sets + k]{part}" for v in sets)
                 for part in ((".x", ".y") if parts == 2 else ("",))]
    filled = {
        "NUMBERS": numbers, "COEFFICIENTS": 4 * numbers, "PARTS": parts, "FIELDS": 4 * parts,
        "SUMS": each(f"  fmmgen_vector sum{{0}} = {zero};", fields),
        "PARTIAL": each(f"    fmmgen_vector part{{0}} = {zero};", fields),
        "LOAD": each("      fmmgen_vector q{0} = sources[s].moments[{0}];", range(numbers)),
        "SKIP": each("      q{0} *= float(!skip);", range(numbers)),
        "PRODUCTS": "\n".join(indent + p for p in _products(4, numbers, parts, "part{0}", "q{0}")),
        "ADD": each("    sum{0} += part{0};", fields),
        "STORE": "\n".join(f"  if ({w} != 0) results[t * {4 * parts}u + {i}u] += sum{i};"
                           for i, w in enumerate(wanted)),
        "VALUES": each(f"  fmmgen_vector sum{{0}} = {zero};", range(parts)),
        "POTENTIAL": "\n".join(indent + p for p in _products(1, numbers, parts, "sum{0}", "q{0}")),
        "CHECK": "\n".join(f"  check[at + {v}u * push.sets] += {value([f'sum{c}' for c in range(parts)], v)};"
                           for v in sets),
        "DENSITY": "\n".join(f"      fmmgen_vector q{c} = fmmgen_vector({d});" for c, d in enumerate(densities)),
        "CHARGE": "\n".join(indent + p for p in _products(4, parts, parts, "sum{0}", "q{0}")),
    }
    dot = "vec2(dot(vec4(a.x, -a.y, a.z, -a.w), b{0}), dot(a, b{0}.yxwz))" if parts == 2 else "dot(a, b{0})"
    filled.update({
        "TOTALS": each("  VALUE total{0} = ZERO;", sets), "PARTIALS": each("    VALUE partial{0} = ZERO;", sets),
        "DOTS": each("      vec4 b{0} = x[v + {0}u * push.from + j]; partial{0} += " + dot + ";", sets),
        "SCALE": each("    total{0} += term.scale * partial{0};", sets),
        "WRITE": each("  y[target + {0}u * push.to] = total{0} + "
                      "(push.accumulate != 0u ? y[target + {0}u * push.to] : ZERO);", sets)})
    return re.sub(r"@([A-Z]+)@", lambda m: str(filled[m[1]]), template)


def _glsl_kernel(kernel, gradient=False):
    value, slope, bend = _scaled(kernel)
    printer, n = GLSLCodePrinter(minpow=64), len(value)
    lines, exprs = _with_phases([_reciprocal(sp.expand(e)) for e in value + slope + bend * gradient], printer)
    names = ["value", "slope", "bend"] if n == 1 else [f"{v}.{c}" for v in ("value", "slope", "bend") for c in "xy"]
    only_value = lines + _statements(exprs[:n], names[:n], printer, "float")
    return (_KERNEL.replace("@VALUE@", "\n".join(only_value)).replace("@BEND@", ", out VALUE bend" * gradient)
            .replace("@BOTH@", "\n".join(lines + _statements(exprs, names, printer, "float"))))


def vectorisable(code):
    """(code, helpers): C code that calls our own exp, sin and cos, and their definitions if it does."""
    code, uses = re.subn(r"\b(exp|sin|cos)\(", r"fmmgen_\1(", code)
    return code, _C_MATH if uses else ""


def _c_sources(kernel, source_order, gradient=False):
    kinds, out = _source_exprs(kernel, source_order, gradient), []
    what = "Potential, field and its gradient" if gradient else "Potential and field"
    for kind, exprs in enumerate(kinds):
        body = "\n".join(_statements([_reciprocal(e) for e in exprs], [f"out[{i}]" for i in range(len(exprs))],
                                     CCodePrinter(minpow=64), "double"))
        out.append(f"/* {what} at (x, y, z), r from a source, for the kernel s G(s r). */\n"
                   f"static inline void fmmgen_kifmm_source{kind or ''}(double x, double y, double z, double r, "
                   "double s,\n"
                   "                                       const double *S, double *out) {\n"
                   f"  const double u = 1.0 / r, ex = x*u, ey = y*u, ez = z*u;\n{body}\n"
                   "  (void)s; (void)ex; (void)ey; (void)ez;\n}\n")
    if len(kinds) > 1:
        cases = "".join(f"  if (kind == {k}) fmmgen_kifmm_source{k}(x, y, z, r, s, S, out);\n  else "
                        for k in range(1, len(kinds)))
        out.append(f"#define FMMGEN_KIFMM_KINDS {len(kinds) - 1}\n"
                   "/* kind: 0 for a source with all of the numbers, k for one with those of the k-th order. */\n"
                   "static inline void fmmgen_kifmm_source_of(int kind, double x, double y, double z, double r,\n"
                   "                                          double s, const double *S, double *out) {\n"
                   f"{cases}fmmgen_kifmm_source(x, y, z, r, s, S, out);\n}}\n")
    return "".join(out)


def coefficient_names(exprs):
    """What to assign those of a potential and three components of a field to: out[i step], with a factor on each."""
    n = len(exprs) // 4
    return [f"out[{i}*step] = {'field' if i >= n else 'potential'}*" for i in range(len(exprs))]


def _c_coefficients(kernel, source_order):
    parts = len(_scaled(kernel)[0])
    n = len(source_numbers(source_order)) * parts
    # An imaginary source gives i times what a real one does.
    rows = coefficients(_source_exprs(kernel, source_order)[0], [sp.Symbol(f"S[{i}]") for i in range(n)])
    exprs = [_reciprocal(rows[parts * row + c][m])
             for row in range(4) for m in range(0, n, parts) for c in range(parts)]
    names = [f"  {n}" for n in coefficient_names(exprs)]
    temporaries, exprs = sp.cse(exprs, symbols=(sp.Symbol(f"t{i}") for i in range(10000)))
    printer = CCodePrinter(minpow=64)
    body = "\n".join([f"  const double {t} = {printer.doprint(e)};" for t, e in temporaries]
                     + [f"{n}({printer.doprint(e)});" for n, e in zip(names, exprs)])
    return ("/* What each number of a source is multiplied by in its potential and field, for the kernel s G(s r),\n"
            "   times the factors `potential` and `field`. */\n"
            "static inline void fmmgen_kifmm_coefficients(double x, double y, double z, double r, double s,\n"
            "                                             double potential, double field, double *out, size_t step) {\n"
            f"  const double u = 1.0 / r, ex = x*u, ey = y*u, ez = z*u;\n{body}\n"
            "  (void)s; (void)ex; (void)ey; (void)ez;\n}\n")


def _c_kernel(kernel, source_order, gradient=False, vectors=1):
    value, slope, bend = _scaled(kernel)
    names = [f"value[{i}]" for i in range(len(value))] + [f"slope[{i}]" for i in range(len(value))]
    body = "\n".join(_statements(value + slope, names, CCodePrinter(minpow=64), "double"))
    body, helpers = vectorisable(body)
    if gradient:
        names = [f"bend[{i}]" for i in range(len(bend))]
        extra = "\n".join(_statements(bend, names, CCodePrinter(minpow=64), "double"))
        body += ("\n  (void)s;\n}\n\n/* r times the derivative of that slope. */\n"
                 "static inline void fmmgen_kifmm_bend(double r, double s, double *bend) {\n" + vectorisable(extra)[0])
    several = _c_coefficients(kernel, source_order) if vectors > 1 else ""
    sources, more = vectorisable(_c_sources(kernel, source_order, gradient) + several)
    helpers = helpers or more
    return (helpers +
            "/* s G(s r), and minus its derivative over r: real part, then the imaginary part if there is one. */\n"
            f"static inline void fmmgen_kifmm_kernel(double r, double s, double *value, double *slope) {{\n{body}\n"
            "  (void)s;\n}\n\n" + sources)


def surface_points(p):
    return 6 * (p - 1) ** 2 + 2


def _shaders(kernel, p, source_order, gradient=False, vectors=1):
    """{shader: GLSL} for order p, or for P2P if p is None."""
    components = len(_scaled(kernel)[0])
    n = surface_points(p) if p else 0
    head = ["#version 450", f"// Generated by fmmgen: kernel-independent FMM, {f'order {p}' if p else 'P2P'}.",
            f"#define COMPLEX {int(components == 2)}", f"#define GRADIENT {int(gradient)}"]
    if p:
        head += [f"const uint ORDER = {p}u;      // surface points along an edge of the cube",
                 f"const uint SURFACE = {n}u;  // surface points in total",
                 f"const uint STRIDE = {(n + 3) // 4 * 4}u;   // rounded up, for vec4 access"]
    head = "\n".join(head) + "\n" + _COMMON
    particles, m2l = head + _glsl_kernel(kernel, gradient), head + _M2L_COMMON
    if vectors > 1:
        numbers = len(source_numbers(source_order)) * components
        sources = particles + _glsl_coefficients(kernel, source_order)
        if not p:
            return {"P2P": for_sets(sources + _several(_P2P_SETS, vectors, numbers, components), vectors)}
        charges = particles + _glsl_coefficients(kernel, 0)
        return {**_shaders(kernel, p, source_order),
                "P2S": for_sets(sources + _several(_P2S_SETS, vectors, numbers, components), vectors),
                "S2P": for_sets(charges + _several(_S2P_SETS, vectors, components, components), vectors),
                "translate": head + _several(_TRANSLATE_SETS, vectors, numbers, components)}
    sources = particles + _glsl_sources(kernel, source_order, gradient)
    if not p:
        return {"P2P": sources + direct_sums(source_order)}
    return {"P2S": sources + _P2S, "S2P": particles + _S2P, "translate": head + _TRANSLATE,
            "forward": m2l + _FORWARD, "product": m2l + _PRODUCT, "inverse": m2l + _INVERSE}


def output_files(name, orders, targets):
    shaders = [f"{name}_KI_{s}_{p}.comp" for p in orders for s in SHADERS.values()] + [f"{name}_KI_P2P.comp"]
    return shaders * ("vulkan" in targets) + [f"{name}_kifmm.h"]


def _near(kernel, source_order, vulkan, has_helpers, gradient=False, vectors=1):
    """(lines for the header, GLSL for P2P) for direct sums with a kernel of any form."""
    from . import interpolation

    names = [str(v) for v in kernel.variables]
    x = ", ".join(f"double {v}" for v in names)
    exprs = _ops_P2P(kernel, True, True, source_order, gradient=gradient)
    body = interpolation._function(f"void fmmgen_kifmm_near({x}, const double *S, double *out)", exprs,
                                   [f"out[{i}] = " for i in range(10)], names)
    if vectors > 1:
        body += interpolation.coefficient_function(f"void fmmgen_kifmm_near_coefficients({x}, double potential, "
                                                   "double field, double *out, size_t step)", exprs,
                                                   source_order, names)
    body, helpers = vectorisable(body)
    out = [helpers * (not has_helpers) + "/* Potential and field of one source at the origin, for direct sums. */",
           "#define FMMGEN_KIFMM_NEAR 1", body]
    if not vulkan:
        return out, None
    head = ("#version 450\n// Generated by fmmgen: kernel-independent FMM, P2P.\n#define COMPLEX 0\n"
            f"#define GRADIENT {int(gradient)}\n" + _COMMON)
    text, constants, n = interpolation.direct_shader(kernel, source_order, head, "fmmgen_kifmm_near_constants",
                                                       gradient, vectors)
    return [*out, f"#define FMMGEN_KIFMM_NEAR_CONSTANTS {n}", constants, ""], text


def write_kifmm(kernel, name, orders, out_dir, targets=("cpu",), source_order=0, near_kernel=None, gradient=False,
                vectors=1):
    """Write the header for `kernel`, and the shaders if targets has "vulkan". Returns the file names.

    near_kernel: another one for direct sums. gradient: whether to compute that of the field. vectors: sets of
    sources to solve for at once, a power of two, without the gradient."""
    if gradient and vectors > 1:
        raise ValueError("the gradient is for one set of sources at a time")
    near_field(kernel, near_kernel)
    check_vectors(vectors, targets)
    c = helmholtz_constant(kernel)
    most = min(MAX_ORDER[t] for t in targets)
    if any(not MIN_ORDER <= p <= most for p in orders):
        raise ValueError(f"kernel-independent orders run from {MIN_ORDER} to {most} for {', '.join(targets)}: "
                         "pass orders=[...]")
    remove_shaders(name, "KI", out_dir)
    texts, near, functions = {}, [], _c_kernel(kernel, source_order, gradient, vectors)
    if near_kernel is not None:
        near, near_shader = _near(near_kernel, source_order, "vulkan" in targets, _C_MATH in functions, gradient,
                                  vectors)
    if "vulkan" in targets:
        options = (source_order, gradient, vectors)
        texts[f"{name}_KI_P2P"] = near_shader if near else _shaders(kernel, None, *options)["P2P"]
        for p in orders:
            texts.update({f"{name}_KI_{s}_{p}": t for s, t in _shaders(kernel, p, *options).items()})
    for stem, text in texts.items():
        with open(os.path.join(out_dir, f"{stem}.comp"), "w") as fh:
            fh.write(text)

    guard = f"FMMGEN_{re.sub(r'[^A-Za-z0-9]', '_', name).upper()}_KIFMM_H"
    out = [f"#ifndef {guard}", f"#define {guard}", "/* Generated by fmmgen: see fmmgen/kifmm.py. */",
           "#include <math.h>", "#include <stddef.h>", "#include <stdint.h>", "#include <string.h>", GCC_15,
           f"#define FMMGEN_KIFMM_COMPONENTS {len(_scaled(kernel)[0])}  /* 1 for a real kernel, 2 for a complex one */",
           f"#define FMMGEN_KIFMM_SOURCES {len(source_numbers(source_order))}  /* values per source */",
           f"#define FMMGEN_KIFMM_SOURCE_ORDER {source_orders(source_order)[0]}  /* the lowest */",
           "/* The order of the derivative of the kernel that each value of a source multiplies. */",
           "static const int fmmgen_kifmm_source_orders[] = {"
           + ", ".join(str(sum(n)) for n in source_numbers(source_order)) + "};",
           f"#define FMMGEN_KIFMM_OUTPUTS {10 if gradient else 4}  /* potential, field, and maybe its gradient */",
           f"#define FMMGEN_KIFMM_HOMOGENEOUS {int(is_homogeneous(kernel))}",
           f"#define FMMGEN_KIFMM_DECAY {decay_rate(c)!r}  /* a, where the kernel falls off as exp(-a r) */", "",
           *vectors_macro(vectors), functions, *near]
    if texts:
        out += embedded_shaders("kifmm", f"{name}_KI", orders, SHADERS)
    out += ["#endif", ""]
    with open(os.path.join(out_dir, f"{name}_kifmm.h"), "w") as fh:
        fh.write("\n".join(out))
    return output_files(name, orders, targets)


def check_vectors(vectors, targets):
    if vectors < 1 or vectors & (vectors - 1):
        raise ValueError("vectors must be a power of two")
    if "vulkan" in targets:
        vulkan.check_vectors(vectors)


def vectors_macro(vectors):
    if vectors == 1:
        return []
    return [f"#define FMMGEN_VECTORS {vectors}  /* sets of sources that are solved for at once */", lanes(8)]


def remove_shaders(name, label, out_dir):
    """Delete shaders left by an earlier run, which would otherwise still be picked up by a *.comp glob."""
    stale = re.compile(re.escape(f"{name}_{label}_") + r"\w+\.comp(?:\.inc)?")
    for old in os.listdir(out_dir):
        if stale.fullmatch(old):
            os.remove(os.path.join(out_dir, old))


def embedded_shaders(backend, stem, orders, members):
    """C tables of the compiled shaders {stem}_P2P and, for each order p, {stem}_{shader}_{p}.

    backend: for the names in C. members: {member of the struct for an order: shader}"""
    def ref(shader):
        return f"{{{stem}_{shader}_spirv, sizeof({stem}_{shader}_spirv)}}"

    kind = f"Fmmgen{backend.capitalize()}"
    out = ["#ifdef FMMGEN_VULKAN",
           f"/* Compile every {stem}_*.comp first, with glslc -O -mfmt=c x.comp -o x.comp.inc */",
           "typedef struct {", "  const uint32_t *spirv;", "  size_t bytes;", f"}} {kind}Shader;", "",
           "typedef struct {", "  int order;", f"  {kind}Shader {', '.join(members)};", f"}} {kind}Order;", ""]
    for shader in ["P2P", *(f"{s}_{p}" for p in orders for s in members.values())]:
        out += [f"static const uint32_t {stem}_{shader}_spirv[] =", f'#include "{stem}_{shader}.comp.inc"', ";"]
    out += ["", f"static const {kind}Shader fmmgen_{backend}_p2p = {ref('P2P')};",
            f"static const {kind}Order fmmgen_{backend}_orders[] = {{"]
    out += [f"  {{{p}, " + ",\n   ".join(ref(f"{s}_{p}") for s in members.values()) + "}," for p in orders]
    return out + ["};", "#endif", ""]


# The C library's exp, sin and cos keep a compiler from vectorising the loops over particles, except on
# some platforms, and those loops are most of the work. These are accurate to about 2e-16 (exp for
# arguments up to 700, sin and cos up to 1e6) and have no branches.
_C_MATH = """\
static inline double fmmgen_exp(double x) {
  const double shift = 6755399441055744.0;   /* 1.5 * 2^52: adding it leaves the nearest integer in the low bits */
  const double low = x < -708.0 ? -708.0 : x, t = low * 1.4426950408889634 + shift, n = t - shift;
  const double y = (low - n * 0.6931471803691238) - n * 1.9082149292705877e-10;
  double sum = 1.0/6227020800.0, power;
  uint64_t bits;
  sum = sum*y + 1.0/479001600.0; sum = sum*y + 1.0/39916800.0; sum = sum*y + 1.0/3628800.0;
  sum = sum*y + 1.0/362880.0; sum = sum*y + 1.0/40320.0; sum = sum*y + 1.0/5040.0; sum = sum*y + 1.0/720.0;
  sum = sum*y + 1.0/120.0; sum = sum*y + 1.0/24.0; sum = sum*y + 1.0/6.0; sum = sum*y + 0.5;
  sum = sum*y + 1.0; sum = sum*y + 1.0;
  memcpy(&bits, &t, 8);
  bits = (bits + 1023) << 52;
  memcpy(&power, &bits, 8);
  return sum * power;
}

/* sin(x + quarter * pi/2) */
static inline double fmmgen_sine(double x, uint64_t quarter) {
  const double shift = 6755399441055744.0, t = x * 0.6366197723675814 + shift, n = t - shift;
  const double y = (x - n * 1.5707963267341256) - n * 6.077100506506192e-11, z = y*y;
  double s = 1.0/355687428096000.0, c = 1.0/20922789888000.0, value;
  uint64_t bits;
  s = s*z - 1.0/1307674368000.0; s = s*z + 1.0/6227020800.0; s = s*z - 1.0/39916800.0; s = s*z + 1.0/362880.0;
  s = s*z - 1.0/5040.0; s = s*z + 1.0/120.0; s = s*z - 1.0/6.0; s = y + y*z*s;
  c = c*z - 1.0/87178291200.0; c = c*z + 1.0/479001600.0; c = c*z - 1.0/3628800.0; c = c*z + 1.0/40320.0;
  c = c*z - 1.0/720.0; c = c*z + 1.0/24.0; c = c*z - 0.5; c = c*z + 1.0;
  memcpy(&bits, &t, 8);
  bits += quarter;
  value = (bits & 1) ? c : s;
  return (bits & 2) ? -value : value;
}
static inline double fmmgen_sin(double x) { return fmmgen_sine(x, 0); }
static inline double fmmgen_cos(double x) { return fmmgen_sine(x, 1); }

"""


# ----------------------------------------------------------------------------
# GLSL. Only the kernel depends on the problem. Everything stays within the limits that
# Vulkan 1.1 guarantees: 128 invocations per workgroup, 16 KiB of shared memory.
# ----------------------------------------------------------------------------

_COMMON = """\
const uint GROUP_SIZE = 64u;
const uint NONE = 0xffffffffu;
layout(local_size_x = 64, local_size_y = 1, local_size_z = 1) in;

// Particles are stored relative to the centre of their leaf, so close pairs keep
// full accuracy wherever they are in the domain. The offset between two centres
// is exact in single precision, but must be computed by the host: a compiler that
// reassociates x + (a - b) into (x + a) - b would lose all of that accuracy.
struct Block {
  float shiftX;  // Receiving cell's centre minus the source leaf's centre.
  float shiftY;
  float shiftZ;
  uint begin;  // Source particles.
  uint end;
};

vec2 complexMul(vec2 a, vec2 b) {
  return vec2(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x);
}

// Charges, densities, matrices and potentials.
#if COMPLEX
#define VALUE vec2
#define ZERO vec2(0.0)
#else
#define VALUE float
#define ZERO 0.0
#endif

// What to compute, a choice made by whoever compiles this. The compiler drops what leads to the zeros.
#ifndef WANT_POTENTIAL
#define WANT_POTENTIAL 1
#endif
#ifndef WANT_FIELD
#define WANT_FIELD 1
#endif
vec4 wanted(vec4 v) { return vec4(WANT_POTENTIAL != 0 ? v.x : 0.0, WANT_FIELD != 0 ? v.yzw : vec3(0.0)); }
mat2x4 wanted(mat2x4 v) { return mat2x4(wanted(v[0]), wanted(v[1])); }

// What each particle gets is a FIELD: the potential, the field and, with GRADIENT, the xx, xy, xz, yy, yz and zz
// components of the gradient of the field. PART is one, or its real or imaginary part.
#if GRADIENT
#define PART mat3x4
mat3x4 wanted(mat3x4 v) { return mat3x4(wanted(v[0]), v[1], v[2]); }
#else
#define PART vec4
#endif
#if COMPLEX && GRADIENT
struct FIELD { PART re; PART im; };
FIELD wanted(FIELD v) { return FIELD(wanted(v.re), wanted(v.im)); }
void add(inout FIELD a, FIELD b) { a.re += b.re; a.im += b.im; }
#define ADD(a, b) add(a, b)
#define NO_FIELD FIELD(PART(0.0), PART(0.0))
#else
#if COMPLEX
#define FIELD mat2x4
#else
#define FIELD PART
#endif
#define ADD(a, b) a += b
#define NO_FIELD FIELD(0.0)
#endif

"""

_KERNEL = """\
layout(constant_id = 0) const float s = 1.0;  // the root cell's half-width

// value: the potential. slope and bend: see fmmgen_kifmm_kernel and fmmgen_kifmm_bend. n: the direction of d.
#if GRADIENT
PART outputs(vec3 d, vec3 n, float value, float slope, float bend) {
  vec3 e = bend * n;
  return PART(value, d * slope, e.x * n.x + slope, e.x * n.y, e.x * n.z, e.y * n.y + slope, e.y * n.z,
              e.z * n.z + slope, 0.0, 0.0);
}
#endif

// cos and sin. Vulkan only promises an absolute error of 2^-11 for its own; these polynomials
// reach single precision.
vec2 unitPhase(float angle) {
  float turns = angle * 0.6366197723675814;
  float nearest = floor(turns + 0.5);
  float x = (turns - nearest) * 1.5707963267948966;
  float x2 = x * x;
  float sine = x + x * x2 * (-1.6666654611e-1 + x2 * (8.3321608736e-3 - x2 * 1.9515295891e-4));
  float cosine = 1.0 - 0.5 * x2 + x2 * x2 * (4.166664568e-2 + x2 * (-1.388731625e-3 + x2 * 2.443315712e-5));
  int quadrant = int(nearest) & 3;
  vec2 turned = (quadrant & 1) != 0 ? vec2(-sine, cosine) : vec2(cosine, sine);
  return (quadrant & 2) != 0 ? -turned : turned;
}

// The kernel at distance r = 1 / u.
VALUE kernelValue(float r, float u) {
  VALUE value;
@VALUE@
  return value;
}

// Also minus its derivative over r.
void kernelBoth(float r, float u, out VALUE value, out VALUE slope@BEND@) {
@BOTH@
}

VALUE times(VALUE a, VALUE b) {
#if COMPLEX
  return complexMul(a, b);
#else
  return a * b;
#endif
}

// Potential at displacement d = target - source of a charge q. Coincident points do not interact.
VALUE potential(vec3 d, VALUE q) {
  float r2 = dot(d, d);
  if (r2 == 0.0) return ZERO;
  float u = inversesqrt(r2);
  return times(kernelValue(r2 * u, u), q);
}

// Potential, and minus its gradient with respect to the target.
FIELD field(vec3 d, VALUE q) {
  float r2 = dot(d, d);
  float u = r2 == 0.0 ? 0.0 : inversesqrt(r2);  // a branch would make P2P 15% slower
  VALUE value, slope;
#if GRADIENT
  VALUE bend;
  kernelBoth(r2 * u, u, value, slope, bend);
  bend = times(bend, q);
#else
  kernelBoth(r2 * u, u, value, slope);
#endif
  value = times(value, q);
  slope = times(slope, q);
#if COMPLEX && GRADIENT
  return FIELD(outputs(d, d * u, value.x, slope.x, bend.x), outputs(d, d * u, value.y, slope.y, bend.y));
#elif GRADIENT
  return outputs(d, d * u, value, slope, bend);
#elif COMPLEX
  return mat2x4(vec4(value.x, d * slope.x), vec4(value.y, d * slope.y));
#else
  return vec4(value, d * slope);
#endif
}

"""

_CHARGES = """\
#if COMPLEX
struct Source { float x; float y; float z; float re; float im; };
vec3 position(Source q) { return vec3(q.x, q.y, q.z); }
VALUE charge(Source q) { return vec2(q.re, q.im); }
#else
#define Source vec4
vec3 position(Source q) { return q.xyz; }
VALUE charge(Source q) { return q.w; }
#endif
VALUE sourcePotential(vec3 d, Source q) { return potential(d, charge(q)); }
FIELD sourceField(vec3 d, Source q) { return field(d, charge(q)); }

"""

# See _source_exprs.
_MULTIPOLES = """\
const uint NUMBERS = @NUMBERS@u;
struct Source { float x; float y; float z; float moments[NUMBERS]; };
vec3 position(Source q) { return vec3(q.x, q.y, q.z); }

VALUE sourcePotential(vec3 d, Source q) {
  float r2 = dot(d, d);
  if (r2 == 0.0) return ZERO;
  float u = inversesqrt(r2), r = r2 * u, ex = d.x * u, ey = d.y * u, ez = d.z * u;
  float S[NUMBERS] = q.moments;
#if COMPLEX
  float total[2];
#else
  float total[1];
#endif
@POTENTIAL@
#if COMPLEX
  return vec2(total[0], total[1]);
#else
  return total[0];
#endif
}

FIELD sourceField(vec3 d, Source q) {
  float r2 = dot(d, d);
  float u = r2 == 0.0 ? 0.0 : inversesqrt(r2), r = r2 * u, ex = d.x * u, ey = d.y * u, ez = d.z * u;
  float S[NUMBERS] = q.moments;
  float total[(GRADIENT != 0 ? 10 : 4) * (1 + COMPLEX)];
@FIELD@
#if COMPLEX && GRADIENT
  return FIELD(PART(total[0], total[2], total[4], total[6], total[8], total[10], total[12], total[14], total[16],
                    total[18], 0.0, 0.0),
               PART(total[1], total[3], total[5], total[7], total[9], total[11], total[13], total[15], total[17],
                    total[19], 0.0, 0.0));
#elif GRADIENT
  return PART(total[0], total[1], total[2], total[3], total[4], total[5], total[6], total[7], total[8], total[9],
              0.0, 0.0);
#elif COMPLEX
  return mat2x4(total[0], total[2], total[4], total[6], total[1], total[3], total[5], total[7]);
#else
  return vec4(total[0], total[1], total[2], total[3]);
#endif
}

"""

_P2P = """\
// Near field: one invocation per target, looping over its leaf's source blocks.
// Constants, as a test at run time inside the loop would take longer than some kernels.
layout(constant_id = 1) const uint MODE = 0u;
const bool ACCURATE = (MODE & 1u) != 0u;  // positions have a second float, with what the first rounds off
const bool SEPARATE = (MODE & 2u) != 0u;  // the targets are other points than the sources
layout(push_constant) uniform Push { uint first; uint last; uint zero; } pc;

layout(std430, binding = 0) readonly buffer Targets { uvec4 targets[]; };  // xyz bits, leaf
layout(std430, binding = 1) readonly buffer Sources { Source sources[]; };
layout(std430, binding = 2) readonly buffer Offsets { uint offsets[]; };
layout(std430, binding = 3) readonly buffer Blocks { Block blocks[]; };
layout(std430, binding = 4) buffer Results { FIELD results[]; };
layout(std430, binding = 5) readonly buffer SourceLow { vec4 sourceLow[]; };
layout(std430, binding = 6) readonly buffer TargetLow { vec4 targetLow[]; };

// Fast-math compilers (Metal's) reorder sums. They cannot see through an exclusive or with this zero.
vec3 opaque(vec3 v) { return uintBitsToFloat(floatBitsToUint(v) ^ pc.zero); }

void main() {
  uint t = pc.first + gl_GlobalInvocationID.x;
  if (t >= pc.last) return;
  vec3 x = uintBitsToFloat(targets[t].xyz);
  uint leaf = targets[t].w;
  uint last = offsets[leaf + 1u];
  FIELD sum = NO_FIELD;
  for (uint b = offsets[leaf]; b < last; ++b) {
    Block block = blocks[b];
    vec3 shift = vec3(block.shiftX, block.shiftY, block.shiftZ);
    vec3 local = x + shift, error = vec3(0.0);
    if (ACCURATE) {
      local = opaque(local);
      vec3 e = opaque(local - shift);
      error = opaque(opaque(shift - opaque(local - e)) + opaque(x - e) + targetLow[t].xyz);
    }
    FIELD part = NO_FIELD;  // adding up each leaf first loses fewer digits
    for (uint s = block.begin; s < block.end; ++s) {
      Source source = sources[s];
      vec3 d = local - position(source);
      if (ACCURATE) d = opaque(d) + (error - sourceLow[s].xyz);
      ADD(part, sourceField(d, source));
    }
    ADD(sum, part);
  }
  ADD(results[t], wanted(sum));
}
"""

_P2S = """\
// Check potentials on a cell's surface from particles. Serves both P2M (outer
// surface, own particles) and P2L (inner surface, X-list particles).
layout(push_constant) uniform Push { uint first; uint last; float alpha; } pc;

struct Item { uint row; uint blockBegin; uint blockEnd; float halfWidth; };

layout(std430, binding = 0) readonly buffer Items { Item items[]; };
layout(std430, binding = 1) readonly buffer Blocks { Block blocks[]; };
layout(std430, binding = 2) readonly buffer Sources { Source sources[]; };
layout(std430, binding = 3) readonly buffer Surface { vec4 surface[]; };
layout(std430, binding = 4) buffer Check { VALUE check[]; };

void main() {
  uint id = pc.first + gl_GlobalInvocationID.x;
  if (id >= pc.last) return;
  Item item = items[id / SURFACE];
  uint k = id % SURFACE;
  vec3 offset = pc.alpha * item.halfWidth * surface[k].xyz;
  VALUE sum = ZERO;
  for (uint b = item.blockBegin; b < item.blockEnd; ++b) {
    Block block = blocks[b];
    vec3 local = offset + vec3(block.shiftX, block.shiftY, block.shiftZ);
    for (uint s = block.begin; s < block.end; ++s) {
      Source source = sources[s];
      sum += sourcePotential(local - position(source), source);
    }
  }
  check[item.row * STRIDE + k] += sum;
}
"""

_S2P = """\
// Potential and field at particles from equivalent densities on surfaces.
// Serves both L2P (outer surface, own cell) and M2P (inner surface, W list).
layout(push_constant) uniform Push { uint first; uint last; float alpha; } pc;

struct Entry { float shiftX; float shiftY; float shiftZ; float halfWidth; uint row; };

layout(std430, binding = 0) readonly buffer Targets { uvec4 targets[]; };
layout(std430, binding = 1) readonly buffer Offsets { uint offsets[]; };
layout(std430, binding = 2) readonly buffer Entries { Entry entries[]; };
layout(std430, binding = 3) readonly buffer Surface { vec4 surface[]; };
layout(std430, binding = 4) readonly buffer Density { VALUE density[]; };
layout(std430, binding = 5) buffer Results { FIELD results[]; };

void main() {
  uint t = pc.first + gl_GlobalInvocationID.x;
  if (t >= pc.last) return;
  vec3 x = uintBitsToFloat(targets[t].xyz);
  uint leaf = targets[t].w;
  uint last = offsets[leaf + 1u];
  FIELD sum = NO_FIELD;
  for (uint e = offsets[leaf]; e < last; ++e) {
    Entry entry = entries[e];
    vec3 local = x + vec3(entry.shiftX, entry.shiftY, entry.shiftZ);
    float scale = pc.alpha * entry.halfWidth;
    uint base = entry.row * STRIDE;
    for (uint k = 0u; k < SURFACE; ++k) {
      ADD(sum, field(local - scale * surface[k].xyz, density[base + k]));
    }
  }
  ADD(results[t], wanted(sum));
}
"""

# The same three for several sets of sources, whose numbers lie next to each other in a fmmgen_vector: a vec2, a vec4 or
# a mat2x4. The kernel is evaluated once for all of them. For M2L, more sets are more cells.
_SOURCE_SETS = """\
struct Source { vec4 position; fmmgen_vector moments[@NUMBERS@]; };  // with a complex kernel, real part, imaginary part
"""

_P2P_SETS = _SOURCE_SETS + _P2P
for _old, _new in {
    "buffer Results { FIELD results[]; }": "buffer Results { fmmgen_vector results[]; }",
    "  FIELD sum = NO_FIELD;": "@SUMS@",
    "    FIELD part = NO_FIELD;  // adding up each leaf first loses fewer digits": "@PARTIAL@",
    "      Source source = sources[s];\n": "",
    "position(source)": "sources[s].position.xyz",
    "      ADD(part, sourceField(d, source));": """\
      float g[@COEFFICIENTS@];
      sourceCoefficients(d, g);
@LOAD@
@PRODUCTS@""",
    "    ADD(sum, part);": "@ADD@",
    "  ADD(results[t], wanted(sum));": "@STORE@",
}.items():
    assert _P2P_SETS.count(_old) == 1, _old
    _P2P_SETS = _P2P_SETS.replace(_old, _new)

_P2S_SETS = _SOURCE_SETS + """\
// Check potentials on a cell's surface from particles. sets: values between those of one set and of the next.
layout(push_constant) uniform Push { uint first; uint last; float alpha; uint sets; } push;

struct Item { uint row; uint blockBegin; uint blockEnd; float halfWidth; };

layout(std430, binding = 0) readonly buffer Items { Item items[]; };
layout(std430, binding = 1) readonly buffer Blocks { Block blocks[]; };
layout(std430, binding = 2) readonly buffer Sources { Source sources[]; };
layout(std430, binding = 3) readonly buffer Surface { vec4 surface[]; };
layout(std430, binding = 4) buffer Check { VALUE check[]; };

void main() {
  uint id = push.first + gl_GlobalInvocationID.x;
  if (id >= push.last) return;
  Item item = items[id / SURFACE];
  uint k = id % SURFACE;
  vec3 offset = push.alpha * item.halfWidth * surface[k].xyz;
@VALUES@
  for (uint b = item.blockBegin; b < item.blockEnd; ++b) {
    Block block = blocks[b];
    vec3 local = offset + vec3(block.shiftX, block.shiftY, block.shiftZ);
    for (uint s = block.begin; s < block.end; ++s) {
      float g[@NUMBERS@];
      potentialCoefficients(local - sources[s].position.xyz, g);
@LOAD@
@POTENTIAL@
    }
  }
  uint at = item.row * STRIDE + k;
@CHECK@
}
"""

_S2P_SETS = """\
// Potential and field at particles from equivalent densities on surfaces. sets: as in the reverse.
layout(push_constant) uniform Push { uint first; uint last; float alpha; uint sets; } push;

struct Entry { float shiftX; float shiftY; float shiftZ; float halfWidth; uint row; };

layout(std430, binding = 0) readonly buffer Targets { uvec4 targets[]; };
layout(std430, binding = 1) readonly buffer Offsets { uint offsets[]; };
layout(std430, binding = 2) readonly buffer Entries { Entry entries[]; };
layout(std430, binding = 3) readonly buffer Surface { vec4 surface[]; };
layout(std430, binding = 4) readonly buffer Density { VALUE density[]; };
layout(std430, binding = 5) buffer Results { fmmgen_vector results[]; };

void main() {
  uint t = push.first + gl_GlobalInvocationID.x;
  if (t >= push.last) return;
  vec3 x = uintBitsToFloat(targets[t].xyz);
  uint leaf = targets[t].w;
  uint last = offsets[leaf + 1u];
@SUMS@
  for (uint e = offsets[leaf]; e < last; ++e) {
    Entry entry = entries[e];
    vec3 local = x + vec3(entry.shiftX, entry.shiftY, entry.shiftZ);
    float scale = push.alpha * entry.halfWidth;
    uint base = entry.row * STRIDE;
    for (uint k = 0u; k < SURFACE; ++k) {
      float g[@COEFFICIENTS@];
      sourceCoefficients(local - scale * surface[k].xyz, g);
@DENSITY@
@CHARGE@
    }
  }
@STORE@
}
"""

_TRANSLATE = """\
// Batched dense matrix-vector products: y[dst] (+)= sum_t scale * M[mat] x[src].
// Used for the split pseudo-inverses and for the M2M and L2L translations.
// Grouping all terms of one destination in a single item avoids write races.
layout(push_constant) uniform Push { uint first; uint last; uint itemOffset; uint terms; uint accumulate; } pc;

struct Term { uint dst; uint src; uint matrix; float scale; };

layout(std430, binding = 0) readonly buffer Terms { Term terms[]; };
layout(std430, binding = 1) readonly buffer Matrices { vec4 matrices[]; };
layout(std430, binding = 2) readonly buffer Input { vec4 x[]; };
layout(std430, binding = 3) buffer Output { VALUE y[]; };

void main() {
  uint id = pc.first + gl_GlobalInvocationID.x;
  if (id >= pc.last) return;
  uint item = pc.itemOffset + (id / SURFACE) * pc.terms;
  uint row = id % SURFACE;
  // Each vec4 holds four real or two complex entries.
#if COMPLEX
  const uint width = STRIDE / 2u;
#else
  const uint width = STRIDE / 4u;
#endif
  VALUE sum = ZERO;
  for (uint t = 0u; t < pc.terms; ++t) {
    Term term = terms[item + t];
    if (term.src == NONE) continue;
    uint m = (term.matrix * SURFACE + row) * width;
    uint v = term.src * width;
    VALUE partial = ZERO;
    for (uint j = 0u; j < width; ++j) {
      vec4 a = matrices[m + j];
      vec4 b = x[v + j];
#if COMPLEX
      partial += vec2(dot(vec4(a.x, -a.y, a.z, -a.w), b), dot(a, b.yxwz));
#else
      partial += dot(a, b);
#endif
    }
    sum += term.scale * partial;
  }
  uint target = terms[item].dst * STRIDE + row;
  y[target] = pc.accumulate != 0u ? y[target] + sum : sum;
}
"""

# from, to: what lies between the values of one set and of the next, in vec4 of the input and in values of the output.
_TRANSLATE_SETS = _TRANSLATE
for _old, _new in {
    "uint accumulate; } pc;": "uint accumulate; uint from; uint to; } push;",
    "  VALUE sum = ZERO;": "@TOTALS@",
    "    VALUE partial = ZERO;": "@PARTIALS@",
    "      vec4 b = x[v + j];\n": "",
    """\
#if COMPLEX
      partial += vec2(dot(vec4(a.x, -a.y, a.z, -a.w), b), dot(a, b.yxwz));
#else
      partial += dot(a, b);
#endif
""": "@DOTS@\n",
    "    sum += term.scale * partial;": "@SCALE@",
    "  y[target] = pc.accumulate != 0u ? y[target] + sum : sum;": "@WRITE@",
}.items():
    assert _TRANSLATE_SETS.count(_old) == 1, _old
    _TRANSLATE_SETS = _TRANSLATE_SETS.replace(_old, _new)
_TRANSLATE_SETS = _TRANSLATE_SETS.replace("pc.", "push.")

_M2L_COMMON = """\
// M2L works on families: the eight children of one parent. Spectra are stored
// frequency-major, [frequency][family][child], so that the Hadamard stage, which
// handles one frequency per workgroup, reads contiguous memory.
const uint GRID = 2u * ORDER;       // convolution grid edge
#if COMPLEX
const uint MODES = GRID;          // kx modes kept: all of them,
#else
const uint MODES = ORDER + 1u;      // or half, by symmetry, for real input
#endif

uint spectrumIndex(uint frequency, uint families, uint family, uint child) {
  return (frequency * families + family) * 8u + child;
}

"""

_FORWARD = """\
// Forward DFT of upward equivalent densities. Orders are tiny (grid edge <= 20)
// and 7/8 of the input is zero padding, so pruned dense 1D transforms beat a
// general FFT here and work for every order. One workgroup produces one kx plane
// of one child, which keeps shared memory small.
layout(push_constant) uniform Push { uint familyOffset; uint families; } pc;

layout(std430, binding = 0) readonly buffer Families { uint firstChild[]; };
layout(std430, binding = 1) readonly buffer Lattice { int latticeToSurface[]; };
layout(std430, binding = 2) readonly buffer Twiddles { vec2 twiddles[]; };
layout(std430, binding = 3) readonly buffer Density { VALUE density[]; };
layout(std430, binding = 4) writeonly buffer Spectra { vec2 spectra[]; };

shared vec2 planeX[ORDER * ORDER];
shared vec2 planeY[GRID * ORDER];

void main() {
  uint family = gl_WorkGroupID.x >> 3u;
  uint child = gl_WorkGroupID.x & 7u;
  uint kx = gl_WorkGroupID.y;
  uint base = (firstChild[pc.familyOffset + family] + child) * STRIDE;

  for (uint i = gl_LocalInvocationIndex; i < ORDER * ORDER; i += GROUP_SIZE) {
    vec2 sum = vec2(0.0);
    for (uint x = 0u; x < ORDER; ++x) {
      int k = latticeToSurface[i * ORDER + x];
      if (k < 0) continue;
      vec2 twiddle = twiddles[(kx * x) % GRID];
#if COMPLEX
      sum += complexMul(density[base + uint(k)], twiddle);
#else
      sum += density[base + uint(k)] * twiddle;
#endif
    }
    planeX[i] = sum;
  }
  barrier();
  for (uint i = gl_LocalInvocationIndex; i < GRID * ORDER; i += GROUP_SIZE) {
    uint ky = i % GRID;
    uint z = i / GRID;
    vec2 sum = vec2(0.0);
    for (uint y = 0u; y < ORDER; ++y) {
      sum += complexMul(planeX[z * ORDER + y], twiddles[(ky * y) % GRID]);
    }
    planeY[i] = sum;
  }
  barrier();
  for (uint i = gl_LocalInvocationIndex; i < GRID * GRID; i += GROUP_SIZE) {
    uint ky = i % GRID;
    uint kz = i / GRID;
    vec2 sum = vec2(0.0);
    for (uint z = 0u; z < ORDER; ++z) {
      sum += complexMul(planeY[z * GRID + ky], twiddles[(kz * z) % GRID]);
    }
    spectra[spectrumIndex(kx * GRID * GRID + i, pc.families, family, child)] = sum;
  }
}
"""

_PRODUCT = """\
// Frequency-space M2L. A workgroup handles one frequency for 64 target families
// and caches that frequency's kernel table in shared memory once.
//
// Each family/neighbour pair is an 8x8 complex block, but its entries depend only
// on the offset between the children: along each axis it is a 2x2 Toeplitz matrix
//   | y0 |   | m0  m+ | | x0 |    y0 = m0 (x0 + x1) + (m+ - m0) x1
//   | y1 | = | m-  m0 | | x1 |    y1 = m0 (x0 + x1) + (m- - m0) x0
// which takes 3 products instead of 4, so 27 instead of 64 in three dimensions.
// The kernel factors are precomputed, and the final additions are shared by all
// neighbours. Factors of touching children are built from zeros, so no near-field
// test is required.
//
// The products are deliberately written without local arrays: Metal does not
// reliably unroll loops over them, and the resulting spills more than double the
// run time.
const uint PRODUCTS = 27u;
const uint TABLE = 27u * PRODUCTS;

layout(push_constant) uniform Push { uint targetOffset; uint targetFamilies; uint sourceFamilies; } pc;

layout(std430, binding = 0) readonly buffer Neighbours { uint neighbours[]; };
layout(std430, binding = 1) readonly buffer Kernel { vec2 kernel[]; };
layout(std430, binding = 2) readonly buffer SourceSpectra { vec2 sourceSpectra[]; };
layout(std430, binding = 3) writeonly buffer TargetSpectra { vec2 targetSpectra[]; };

shared vec2 cached[TABLE];

#define DECLARE9(a, b, c, d, e, f, g, h, i) \\
  vec2 a = vec2(0.0), b = a, c = a, d = a, e = a, f = a, g = a, h = a, i = a

// The nine products of one z factor; v0..v3 are the sources combined along z.
#define PRODUCTS9(o, a, b, c, d, e, f, g, h, i, v0, v1, v2, v3)  \\
  a += complexMul(cached[row + o + 0u], (v0 + v2) + (v1 + v3)); \\
  b += complexMul(cached[row + o + 1u], v1 + v3);         \\
  c += complexMul(cached[row + o + 2u], v0 + v2);         \\
  d += complexMul(cached[row + o + 3u], v2 + v3);         \\
  e += complexMul(cached[row + o + 4u], v3);          \\
  f += complexMul(cached[row + o + 5u], v2);          \\
  g += complexMul(cached[row + o + 6u], v0 + v1);         \\
  h += complexMul(cached[row + o + 7u], v1);          \\
  i += complexMul(cached[row + o + 8u], v0)

void main() {
  uint frequency = gl_WorkGroupID.y;
  for (uint i = gl_LocalInvocationIndex; i < TABLE; i += GROUP_SIZE) {
    cached[i] = kernel[frequency * TABLE + i];
  }
  barrier();

  uint family = gl_WorkGroupID.x * GROUP_SIZE + gl_LocalInvocationIndex;
  if (family >= pc.targetFamilies) return;

  DECLARE9(a0, a1, a2, a3, a4, a5, a6, a7, a8);  // z factor (x0 + x1)
  DECLARE9(b0, b1, b2, b3, b4, b5, b6, b7, b8);  // z factor x1
  DECLARE9(c0, c1, c2, c3, c4, c5, c6, c7, c8);  // z factor x0

  uint links = (pc.targetOffset + family) * 27u;
  for (uint d = 0u; d < 27u; ++d) {
    uint neighbour = neighbours[links + d];
    if (neighbour == NONE) continue;
    uint base = spectrumIndex(frequency, pc.sourceFamilies, neighbour, 0u);
    vec2 x0 = sourceSpectra[base];
    vec2 x1 = sourceSpectra[base + 1u];
    vec2 x2 = sourceSpectra[base + 2u];
    vec2 x3 = sourceSpectra[base + 3u];
    vec2 x4 = sourceSpectra[base + 4u];
    vec2 x5 = sourceSpectra[base + 5u];
    vec2 x6 = sourceSpectra[base + 6u];
    vec2 x7 = sourceSpectra[base + 7u];
    uint row = d * PRODUCTS;
    PRODUCTS9(0u, a0, a1, a2, a3, a4, a5, a6, a7, a8,
          (x0 + x4), (x1 + x5), (x2 + x6), (x3 + x7));
    PRODUCTS9(9u, b0, b1, b2, b3, b4, b5, b6, b7, b8, x4, x5, x6, x7);
    PRODUCTS9(18u, c0, c1, c2, c3, c4, c5, c6, c7, c8, x0, x1, x2, x3);
  }

  // Undo the factorisation along x and y, then z.
  uint base = spectrumIndex(frequency, pc.targetFamilies, family, 0u);
  vec2 s0 = a0 + a1 + a3 + a4;
  vec2 s1 = a0 + a2 + a3 + a5;
  vec2 s2 = a0 + a1 + a6 + a7;
  vec2 s3 = a0 + a2 + a6 + a8;
  targetSpectra[base] = s0 + (b0 + b1 + b3 + b4);
  targetSpectra[base + 1u] = s1 + (b0 + b2 + b3 + b5);
  targetSpectra[base + 2u] = s2 + (b0 + b1 + b6 + b7);
  targetSpectra[base + 3u] = s3 + (b0 + b2 + b6 + b8);
  targetSpectra[base + 4u] = s0 + (c0 + c1 + c3 + c4);
  targetSpectra[base + 5u] = s1 + (c0 + c2 + c3 + c5);
  targetSpectra[base + 6u] = s2 + (c0 + c1 + c6 + c7);
  targetSpectra[base + 7u] = s3 + (c0 + c2 + c6 + c8);
}
"""

_INVERSE = """\
// Inverse DFT onto the downward check surface, pruned to the ORDER^3 lattice
// corner. kx planes are processed PLANES at a time; the host picks PLANES so the
// shared arrays fit the device.
layout(constant_id = 1) const uint PLANES = 1u;

layout(push_constant) uniform Push { uint familyOffset; uint families; } pc;

struct Family { uint firstChild; float scale; };

layout(std430, binding = 0) readonly buffer Families { Family familyTable[]; };
layout(std430, binding = 1) readonly buffer Lattice { uint surfaceToLattice[]; };
layout(std430, binding = 2) readonly buffer Twiddles { vec2 twiddles[]; };
layout(std430, binding = 3) readonly buffer Spectra { vec2 spectra[]; };
layout(std430, binding = 4) buffer Check { VALUE check[]; };

shared vec2 planesZ[PLANES * GRID * ORDER];
shared vec2 planesY[PLANES * ORDER * ORDER];
shared VALUE sums[SURFACE];

vec2 conjugateTwiddle(uint k) {
  vec2 w = twiddles[k % GRID];
  return vec2(w.x, -w.y);
}

void main() {
  for (uint k = gl_LocalInvocationIndex; k < SURFACE; k += GROUP_SIZE) sums[k] = ZERO;
  uint family = gl_WorkGroupID.x >> 3u;
  uint child = gl_WorkGroupID.x & 7u;
  const uint slab = GRID * ORDER;
  const uint tile = ORDER * ORDER;

  for (uint first = 0u; first < MODES; first += PLANES) {
    for (uint i = gl_LocalInvocationIndex; i < PLANES * slab; i += GROUP_SIZE) {
      uint kx = first + i / slab;
      if (kx >= MODES) break;
      uint ky = i % GRID;
      uint z = (i / GRID) % ORDER;
      vec2 sum = vec2(0.0);
      for (uint kz = 0u; kz < GRID; ++kz) {
        uint frequency = (kx * GRID + kz) * GRID + ky;
        sum += complexMul(spectra[spectrumIndex(frequency, pc.families, family, child)],
                  conjugateTwiddle(kz * z));
      }
      planesZ[i] = sum;
    }
    barrier();
    for (uint i = gl_LocalInvocationIndex; i < PLANES * tile; i += GROUP_SIZE) {
      uint plane = i / tile;
      if (first + plane >= MODES) break;
      uint y = i % ORDER;
      uint z = (i / ORDER) % ORDER;
      vec2 sum = vec2(0.0);
      for (uint ky = 0u; ky < GRID; ++ky) {
        sum += complexMul(planesZ[(plane * ORDER + z) * GRID + ky],
                  conjugateTwiddle(ky * y));
      }
      planesY[i] = sum;
    }
    barrier();
    for (uint k = gl_LocalInvocationIndex; k < SURFACE; k += GROUP_SIZE) {
      uint point = surfaceToLattice[k];
      uint x = point % ORDER;
      uint yz = point / ORDER;
      VALUE sum = ZERO;
      for (uint plane = 0u; plane < PLANES && first + plane < MODES; ++plane) {
        uint kx = first + plane;
        vec2 term = complexMul(planesY[plane * tile + yz], conjugateTwiddle(kx * x));
#if COMPLEX
        sum += term;
#else
        // Interior modes stand for themselves and their conjugate partner.
        sum += (kx == 0u || kx == ORDER) ? term.x : 2.0 * term.x;
#endif
      }
      sums[k] += sum;
    }
    barrier();
  }

  Family entry = familyTable[pc.familyOffset + family];
  uint base = (entry.firstChild + child) * STRIDE;
  for (uint k = gl_LocalInvocationIndex; k < SURFACE; k += GROUP_SIZE) {
    check[base + k] += entry.scale * sums[k];
  }
}
"""
