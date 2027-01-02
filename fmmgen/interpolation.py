"""FMM by interpolation of the kernel, also called the black-box FMM: the kernel as C functions.

A cell is represented by charges on a grid of p^3 points in it. They follow from the polynomial that
interpolates the kernel between those points, so the method needs nothing but values of the kernel
(Fong and Darve, J. Comput. Phys. 228, 8712, 2009). The points are evenly spaced, which makes M2L a
convolution, done by FFT.

`write_interpolation` writes {name}_interpolation.h, which is all that the driver on the CPU,
examples/kifmm/interpolation.cpp, needs. The one on the GPU, vulkan_interpolation.cpp, also needs compute shaders,
named {name}_IP_*.comp.
"""
import math
import os
import re
from fractions import Fraction

import sympy as sp

from . import kifmm
from .kernel import R, _ops_P2P, _ops_P2P_orders, near_field, source_numbers, source_orders
from .kifmm import coefficient_names, vectorisable
from .printers import CCodePrinter
from .utils import GCC_15, coefficients
from .vulkan import _CONSTANT, _Constants, _functions, _glsl_body, _printer, _scaled, for_sets

# Interpolation on many evenly spaced points amplifies rounding: beyond order 12 the error grows again.
# In single precision, on the GPU, that already happens beyond order 8.
MIN_ORDER, MAX_ORDER = 2, {"cpu": 12, "vulkan": 8}


def homogeneous_degree(kernel):
    """d such that G(s r) = s^d G(r), or None. Checked numerically, at many scales."""
    point = (0.7, -0.4, 0.9)

    def value(scale):
        return kernel.expr.subs({v: sp.Float(c, 40) * scale for v, c in zip(kernel.variables, point)}).evalf(30)

    values = {k: value(sp.Integer(10) ** k) for k in (-15, -9, -3, 0, 3, 9, 15)}
    if not all(v.is_finite and v != 0 for v in values.values()):
        return None
    d = float(sp.log(abs(values[3] / values[0]), 10)) / 3
    near = Fraction(d).limit_denominator(16)
    d = sp.Rational(near.numerator, near.denominator) if abs(near - d) < 1e-14 else sp.Float(d)
    if any(abs(v / values[0] / sp.Integer(10) ** (k * d) - 1) > 1e-12 for k, v in values.items()):
        return None
    return float(d)


def _function(head, exprs, names, variables, group=False):
    temporaries, exprs = sp.cse(exprs, symbols=(sp.Symbol(f"t{i}") for i in range(10000)))
    printer = CCodePrinter(minpow=64)
    x, y, z = variables
    lines = [f"  const double {R} = sqrt({x}*{x} + {y}*{y} + {z}*{z});"]
    lines += [f"  const double {t} = {printer.doprint(e)};" for t, e in temporaries]
    values = [f"({printer.doprint(e)})" if group else printer.doprint(e) for e in exprs]
    lines += [f"  {n}{v};" for n, v in zip(names, values)]
    return "\n".join([f"static inline {head} {{", *lines, f"  (void){R};", "}", ""])


def coefficient_function(head, exprs, source_order, names):
    """C code for what each number of a source is multiplied by in the potential and field `exprs`."""
    S = sp.MatrixSymbol("S", len(source_numbers(source_order)), 1)
    out = [e for row in coefficients(exprs, list(S)) for e in row]
    return _function(head, out, coefficient_names(out), names, group=True)


def _source_ops(kernel, source_order, gradient=False, variables=None):
    """{order: the potential and field of that part of a source, whose numbers follow those of lower orders}"""
    return dict(zip(source_orders(source_order), _ops_P2P_orders(kernel, True, True, source_order,
                                                                 variables=variables, gradient=gradient)))


def _one_order_each(kernel, near, source_order, x, variables, out, gradient):
    """C functions for a source that only has the numbers of one of several orders."""
    code, orders = "", source_orders(source_order)
    direct = _source_ops(near, source_order, gradient, kernel.variables)
    for i, (s, ops) in enumerate(direct.items()):
        code += _function(f"void fmmgen_interpolation_sources{i + 1}({x}, const double *S, double *out)", ops, out,
                          variables)
        code += _function(f"void fmmgen_interpolation_potential{i + 1}({x}, const double *S, double *out)",
                          _source_ops(kernel, source_order)[s][:1], out, variables)
    v = ", ".join(variables)
    sources = "".join(f"  if (kind == {i + 1}) fmmgen_interpolation_sources{i + 1}({v}, S, out);\n  else "
                      for i in range(len(orders)))
    potentials = "".join(f"  if (kind == {i + 1}) fmmgen_interpolation_potential{i + 1}({v}, S, out);\n  else "
                         for i in range(len(orders)))
    return (f"{code}\n#define FMMGEN_INTERPOLATION_KINDS {len(orders)}\n"
            f"#define FMMGEN_INTERPOLATION_KIND_ORDERS {{{', '.join(map(str, orders))}}}\n"
            "/* kind: 0 for a source with all of the numbers, k for one with those of the k-th source order. */\n"
            f"static inline void fmmgen_interpolation_sources_of(int kind, {x}, const double *S, double *out) {{\n"
            f"{sources}fmmgen_interpolation_sources({v}, S, out);\n}}\n"
            f"static inline double fmmgen_interpolation_potential_of_kind(int kind, {x}, const double *S) {{\n"
            f"  double out[1];\n{potentials}fmmgen_interpolation_potential_of({v}, S, out);\n  return out[0];\n}}\n")


def write_interpolation(kernel, name, orders, source_order, out_dir, targets=("cpu",), near_kernel=None,
                        gradient=False):
    """Write the header for `kernel`, and the shaders if targets has "vulkan". Returns the file names.

    near_kernel: another one for direct sums. gradient: whether to compute that of the field."""
    near = near_field(kernel, near_kernel)
    most = min(MAX_ORDER[t] for t in targets)
    if any(not MIN_ORDER <= p <= most for p in orders):
        raise ValueError(f"interpolation orders run from {MIN_ORDER} to {most} for {', '.join(targets)}: "
                         "pass orders=[...]")
    variables = [str(v) for v in kernel.variables]
    x = ", ".join(f"double {v}" for v in variables)
    out = [f"out[{i}] = " for i in range(10)]
    sources, charge = (_ops_P2P(kernel, True, True, s, gradient=gradient) for s in (source_order, 0))
    S = sp.MatrixSymbol("S", 1, 1)
    direct = _ops_P2P(near, True, True, source_order, variables=kernel.variables, gradient=gradient)
    code = "\n".join([
        "/* Potential and field of one source at the origin, for direct sums. */",
        _function(f"void fmmgen_interpolation_sources({x}, const double *S, double *out)", direct, out, variables),
        "/* The same for a charge. */",
        _function(f"void fmmgen_interpolation_charge({x}, const double *S, double *out)", charge, out, variables),
        "/* Only the potential. */",
        _function(f"void fmmgen_interpolation_potential_of({x}, const double *S, double *out)", sources[:1], out,
                  variables),
        f"static inline double fmmgen_interpolation_potential({x}, const double *S) {{\n  double out[1];\n"
        f"  fmmgen_interpolation_potential_of({', '.join(variables)}, S, out);\n  return out[0];\n}}\n",
        _function(f"void fmmgen_interpolation_kernel_at({x}, double *out)", [charge[0].subs(S[0, 0], 1)], out,
                  variables),
        f"static inline double fmmgen_interpolation_kernel({x}) {{\n  double out[1];\n"
        f"  fmmgen_interpolation_kernel_at({', '.join(variables)}, out);\n  return out[0];\n}}\n"])
    if len(source_orders(source_order)) > 1:
        code += _one_order_each(kernel, near, source_order, x, variables, out, gradient)
    code, helpers = vectorisable(code)
    numbers = source_numbers(source_order)
    degree = homogeneous_degree(kernel)
    guard = f"FMMGEN_{re.sub(r'[^A-Za-z0-9]', '_', name).upper()}_INTERPOLATION_H"
    text = [f"#ifndef {guard}", f"#define {guard}", "/* Generated by fmmgen: see fmmgen/interpolation.py. */",
            "#include <math.h>", "#include <stdint.h>", "#include <string.h>", GCC_15,
            f"#define FMMGEN_INTERPOLATION_SOURCES {len(numbers)}  /* numbers per source */",
            f"#define FMMGEN_INTERPOLATION_SOURCE_ORDER {source_orders(source_order)[-1]}  /* the highest */",
            f"#define FMMGEN_INTERPOLATION_OUTPUTS {len(sources)}  /* potential, field, and maybe its gradient */",
            f"#define FMMGEN_INTERPOLATION_HOMOGENEOUS {int(degree is not None)}  /* whether G(s r) = s^DEGREE G(r) */",
            f"#define FMMGEN_INTERPOLATION_DEGREE {degree or 0.0}", "",
            "/* The derivative of the kernel that each number of a source multiplies. */",
            f"static const int fmmgen_interpolation_derivatives[{len(numbers)}][3] = {{"
            + ", ".join("{%d, %d, %d}" % n for n in numbers) + "};",
            "static const int fmmgen_interpolation_source_orders[] = {"
            + ", ".join(str(sum(n)) for n in numbers) + "};", "",
            helpers + code]
    kifmm.remove_shaders(name, "IP", out_dir)
    shaders = {}
    if "vulkan" in targets:
        shaders, constants, count = _shaders(kernel, orders, source_order, near, gradient)
        text += [f"#define FMMGEN_INTERPOLATION_CONSTANTS {count}",
                 "/* Numbers in the shaders that depend on their unit of length u and the factor f on the kernel. */",
                 constants, "static double fmmgen_interpolation_size(double r) {",
                 "  return fabs(fmmgen_interpolation_kernel(r / sqrt(3.0), r / sqrt(3.0), r / sqrt(3.0)));", "}", ""]
        text += kifmm.embedded_shaders("interpolation", f"{name}_IP", orders, _SHADERS)
    text += ["#endif", ""]
    for shader, glsl in shaders.items():
        with open(os.path.join(out_dir, f"{name}_IP_{shader}.comp"), "w") as fh:
            fh.write(glsl)
    with open(os.path.join(out_dir, f"{name}_interpolation.h"), "w") as fh:
        fh.write("\n".join(text))
    return [f"{name}_IP_{s}.comp" for s in shaders] + [f"{name}_interpolation.h"]


# ----------------------------------------------------------------------------
# GLSL, in single precision. The host works in units of the root cell's half-width H, and stores for a source of
# order s and a kernel times f what fmmgen/vulkan.py calls F' = F H^(s+1+d) f. Particles, P2L, M2P and M2L use the
# shaders of the kernel-independent backend, with the points of a grid for those on a surface.
# ----------------------------------------------------------------------------

_SHADERS = {"particles_to_grid": "P2M", "to_points": "P2S", "from_points": "S2P", "translate": "SHIFT",
            "forward": "forward", "product": "product", "inverse": "inverse", "grid_to_particles": "L2P"}

_KERNEL = """\
const uint NUMBERS = @NUMBERS@u;
struct Source { float x; float y; float z; float moments[NUMBERS]; };
vec3 position(Source q) { return vec3(q.x, q.y, q.z); }
@FUNCTIONS@
@SOURCES@FIELD field(vec3 d, float charge) {
  float S[1];
  S[0] = charge;
  float F[@OUTPUTS@];
@CHARGE@
  return @RESULT@;
}

"""

_SOURCES = """\
float sourcePotential(vec3 d, Source q) {
  float S[NUMBERS] = q.moments;
  float F[1];
@POTENTIAL@
  return F[0];
}

FIELD sourceField(vec3 d, Source q) {
  float S[NUMBERS] = q.moments;
  float F[@OUTPUTS@];
@FIELD@
  return @RESULT@;
}

"""

# A particle does not act on itself. Others may be at the same place, if the kernel is finite there; but if the targets
# are other points, one that is at a source stands for that particle.
_SKIP = ("ADD(part, sourceField(d, source));", """\
bool skip = SEPARATE ? d == vec3(0.0) : s == t;
      d.x = skip ? 1.0 : d.x;  // nothing times something finite is faster than a branch
      part += sourceField(d, source) * float(!skip);""")

_P2P_SETS = kifmm._P2P_SETS.replace("      sourceCoefficients(d, g);\n", """\
      bool skip = SEPARATE ? d == vec3(0.0) : s == t;
      d.x = skip ? 1.0 : d.x;
      sourceCoefficients(d, g);
""").replace("@LOAD@", "@LOAD@\n@SKIP@")

_POLYNOMIAL = """\
const float WEIGHT[ORDER] = float[ORDER](@WEIGHTS@);

// The polynomials that are 1 at point i along each axis and 0 at the others, at t, and their derivatives.
void polynomial(uint i, vec3 t@ARGUMENTS@) {
  p0 = vec3(WEIGHT[i]);
@START@
  for (uint j = 0u; j < ORDER; ++j) {
    if (j == i) continue;
    vec3 u = t - (2.0 * float(j) / float(ORDER - 1u) - 1.0);
@STEP@
  }
@FINISH@
}

"""

_P2M = """\
// From the sources of a leaf to its grid. One workgroup per leaf, a few sources at a time.
layout(push_constant) uniform Push { uint first; } pc;

struct Leaf { uint cell; uint begin; uint end; float inverse; };

layout(std430, binding = 0) readonly buffer Leaves { Leaf leaves[]; };
layout(std430, binding = 1) readonly buffer Sources { float sources[]; };
layout(std430, binding = 2) writeonly buffer Charges { float charges[]; };

const uint NUMBERS = @NUMBERS@u;
const uint BATCH = @BATCH@u;        // what fits in 16 KiB
const uint ROW = @DERIVATIVES@u * ORDER;
shared float along[BATCH * 3u * ROW];  // [source][axis][derivative][point]
shared float moments[BATCH * NUMBERS];
shared float grid[SURFACE];

void main() {
  uint self = gl_LocalInvocationIndex;
  Leaf leaf = leaves[pc.first + gl_WorkGroupID.x];
  for (uint k = self; k < SURFACE; k += GROUP_SIZE) grid[k] = 0.0;
  // A source multiplies derivatives with respect to the target, so to minus its own position.
  @SCALES@
  for (uint begin = leaf.begin; begin < leaf.end; begin += BATCH) {
    uint count = min(BATCH, leaf.end - begin);
    if (self < count) {
      uint at = (begin + self) * (3u + NUMBERS);
      vec3 t = leaf.inverse * vec3(sources[at], sources[at + 1u], sources[at + 2u]);
      for (uint k = 0u; k < NUMBERS; ++k) moments[self * NUMBERS + k] = @SCALE@ * sources[at + 3u + k];
      uint to = self * 3u * ROW;
      for (uint i = 0u; i < ORDER; ++i) {
        vec3 @NAMES@;
        polynomial(i, t, @NAMES@);
@KEEP@
      }
    }
    barrier();
    for (uint k = self; k < SURFACE; k += GROUP_SIZE) {
      uint x = k % ORDER, y = ROW + (k / ORDER) % ORDER, z = 2u * ROW + k / (ORDER * ORDER);
      float sum = 0.0;
      for (uint b = 0u; b < count; ++b) {
        uint a = b * 3u * ROW, m = b * NUMBERS;
@TERMS@
      }
      grid[k] += sum;
    }
    barrier();
  }
  for (uint k = self; k < SURFACE; k += GROUP_SIZE) charges[leaf.cell * STRIDE + k] = grid[k];
}
"""

_SHIFT = """\
// Between the grids of a parent and its children: a matrix along each axis, for `terms` sources per target.
// One workgroup per target.
layout(push_constant) uniform Push { uint first; uint last; uint terms; } pc;

struct Term { uint target; uint source; uint octant; };

layout(std430, binding = 0) readonly buffer Terms { Term terms[]; };
layout(std430, binding = 1) readonly buffer Matrices { float matrices[]; };  // [input][output]
layout(std430, binding = 2) readonly buffer Input { float values[]; };
layout(std430, binding = 3) buffer Output { float result[]; };

const uint PLANE = ORDER * ORDER;
shared float one[SURFACE];
shared float two[SURFACE];
shared float total[SURFACE];

void main() {
  uint self = gl_LocalInvocationIndex;
  uint item = (pc.first + gl_WorkGroupID.x) * pc.terms;
  for (uint k = self; k < SURFACE; k += GROUP_SIZE) total[k] = 0.0;
  for (uint t = 0u; t < pc.terms; ++t) {
    Term term = terms[item + t];
    if (term.source == NONE) continue;
    uint base = term.source * STRIDE;
    // Matrices 0 and 1 go up from the lower and the upper child, 2 and 3 down.
    uvec3 matrix = (((uvec3(term.octant) >> uvec3(2u, 1u, 0u)) & 1u) + (term.octant >> 3u) * 2u) * PLANE;
    // Each step takes the slowest axis and makes it the fastest, so three restore the order.
    for (uint k = self; k < SURFACE; k += GROUP_SIZE) {
      uint r = k / ORDER, j = matrix.x + k % ORDER;
      float sum = 0.0;
      for (uint i = 0u; i < ORDER; ++i) sum += values[base + i * PLANE + r] * matrices[j + i * ORDER];
      one[k] = sum;
    }
    barrier();
    for (uint k = self; k < SURFACE; k += GROUP_SIZE) {
      uint r = k / ORDER, j = matrix.y + k % ORDER;
      float sum = 0.0;
      for (uint i = 0u; i < ORDER; ++i) sum += one[i * PLANE + r] * matrices[j + i * ORDER];
      two[k] = sum;
    }
    barrier();
    for (uint k = self; k < SURFACE; k += GROUP_SIZE) {
      uint r = k / ORDER, j = matrix.z + k % ORDER;
      float sum = 0.0;
      for (uint i = 0u; i < ORDER; ++i) sum += two[i * PLANE + r] * matrices[j + i * ORDER];
      total[k] += sum;
    }
    barrier();
  }
  uint base = terms[item].target * STRIDE;
  for (uint k = self; k < SURFACE; k += GROUP_SIZE) result[base + k] += total[k];
}
"""

_L2P = """\
// Interpolate the potential of a leaf at a target, and minus its gradient.
layout(push_constant) uniform Push { uint first; uint last; } pc;

struct Leaf { uint cell; uint begin; uint end; float inverse; };

layout(std430, binding = 0) readonly buffer Targets { uvec4 targets[]; };  // xyz bits, leaf
layout(std430, binding = 1) readonly buffer Leaves { Leaf leaves[]; };
layout(std430, binding = 2) readonly buffer Potentials { float potentials[]; };
layout(std430, binding = 3) buffer Results { FIELD results[]; };

void main() {
  uint t = pc.first + gl_GlobalInvocationID.x;
  if (t >= pc.last) return;
  Leaf leaf = leaves[targets[t].w];
  if (leaf.cell == NONE) return;
  vec3 at = leaf.inverse * uintBitsToFloat(targets[t].xyz);
  // Along x, y and z: the polynomial of a point and its derivative.
  vec2 px[ORDER], py[ORDER], pz[ORDER];
  for (uint i = 0u; i < ORDER; ++i) {
    vec3 a, b;
    polynomial(i, at, a, b);
    px[i] = vec2(a.x, b.x);
    py[i] = vec2(a.y, b.y);
    pz[i] = vec2(a.z, b.z);
  }
  uint k = leaf.cell * STRIDE;
  vec4 sum = vec4(0.0);        // 1, x, y, z
  for (uint z = 0u; z < ORDER; ++z) {
    vec3 plane = vec3(0.0);    // 1, x, y
    for (uint y = 0u; y < ORDER; ++y) {
      vec2 line = vec2(0.0);   // 1, x
      for (uint x = 0u; x < ORDER; ++x) line += potentials[k + x] * px[x];
      plane += vec3(py[y].x * line, py[y].y * line.x);
      k += ORDER;
    }
    sum += vec4(pz[z].x * plane, pz[z].y * plane.x);
  }
  sum.yzw *= -leaf.inverse;
  results[t] += wanted(sum);
}
"""

# The same with the gradient of the field.
_L2P_GRADIENT = _L2P[:_L2P.index("  // Along x, y and z")] + """\
  // Along x, y and z: the polynomial of a point and its first two derivatives.
  vec3 px[ORDER], py[ORDER], pz[ORDER];
  for (uint i = 0u; i < ORDER; ++i) {
    vec3 a, b, c;
    polynomial(i, at, a, b, c);
    px[i] = vec3(a.x, b.x, c.x);
    py[i] = vec3(a.y, b.y, c.y);
    pz[i] = vec3(a.z, b.z, c.z);
  }
  uint k = leaf.cell * STRIDE;
  vec4 first = vec4(0.0);          // 1, x, y, z
  vec3 second = vec3(0.0), third = vec3(0.0);  // xx, xy, yy and xz, yz, zz
  for (uint z = 0u; z < ORDER; ++z) {
    vec3 plane = vec3(0.0), curved = vec3(0.0);  // 1, x, y and xx, xy, yy
    for (uint y = 0u; y < ORDER; ++y) {
      vec3 line = vec3(0.0);       // 1, x, xx
      for (uint x = 0u; x < ORDER; ++x) line += potentials[k + x] * px[x];
      plane += vec3(py[y].x * line.xy, py[y].y * line.x);
      curved += vec3(py[y].x * line.z, py[y].y * line.y, py[y].z * line.x);
      k += ORDER;
    }
    first += vec4(pz[z].x * plane, pz[z].y * plane.x);
    second += pz[z].x * curved;
    third += vec3(pz[z].y * plane.yz, pz[z].z * plane.x);
  }
  first.yzw *= -leaf.inverse;
  float scale = -leaf.inverse * leaf.inverse;
  second *= scale;
  third *= scale;
  ADD(results[t], wanted(PART(first, second.x, second.y, third.x, second.z, third.y, third.z, 0.0, 0.0)));
}
"""


def _fill(template, **values):
    for k, v in values.items():
        template = template.replace(f"@{k}@", str(v))
    return template


def _polynomial(p, derivatives):
    """GLSL to evaluate the interpolating polynomials of p points with derivatives 0 to `derivatives` - 1."""
    nodes = [Fraction(2 * i, p - 1) - 1 for i in range(p)]
    weights = []
    for i, a in enumerate(nodes):
        weight = Fraction(1)
        for j, b in enumerate(nodes):
            weight *= a - b if i != j else 1
        weights.append(repr(float(1 / weight)))
    orders = range(derivatives)
    # A power series in the distance from t, times one factor at a time.
    step = [f"    p{d} = p{d} * u" + f" + p{d - 1}" * (d > 0) + ";" for d in reversed(orders)]
    return _fill(_POLYNOMIAL, WEIGHTS=", ".join(weights), ARGUMENTS="".join(f", out vec3 p{d}" for d in orders),
                 START="\n".join(f"  p{d} = vec3(0.0);" for d in orders if d), STEP="\n".join(step),
                 FINISH="\n".join(f"  p{d} *= {float(math.factorial(d))};" for d in orders if d > 1))


def _p2m(p, source_order):
    shell = {n: k for k, n in enumerate(source_numbers(source_order))}
    derivatives = source_orders(source_order)[-1] + 1
    names = [f"p{d}" for d in range(derivatives)]
    batch = min(64, (16384 - 4 * p**3) // (4 * (3 * derivatives * p + len(shell))))
    row = derivatives * p
    keep = [f"        along[to + {axis * row + d * p}u + i] = p{d}.{'xyz'[axis]};" for axis in range(3)
            for d in range(derivatives)]
    terms = ["        sum += " + " * ".join([f"moments[m + {k}u]"] + [
        f"along[a + {'xyz'[axis]} + {n[axis] * p}u]" for axis in range(3)]) + ";" for n, k in shell.items()]
    scales = [" * ".join(["1.0"] + ["-leaf.inverse"] * sum(n)) for n in shell]
    single = len(source_orders(source_order)) == 1
    return _polynomial(p, derivatives) + _fill(
        _P2M, NUMBERS=len(shell), BATCH=batch, DERIVATIVES=derivatives, NAMES=", ".join(names),
        KEEP="\n".join(keep), TERMS="\n".join(terms),
        SCALES=f"float scale = {scales[0]};" if single else f"float scales[NUMBERS] = float[]({', '.join(scales)});",
        SCALE="scale" if single else "scales[k]")


def _with_inverse(code):
    """Multiply by 1/R instead of dividing by R: that is a single instruction on a GPU, and division is slow."""
    def powers(m):
        return "*".join(["inverseR"] * m[1].count("R"))

    out = re.sub(r"\(1 / \(((?:R\*)*R)\)\)", lambda m: f"({powers(m)})", code)
    out = re.sub(r"/\(?((?:R\*)*R)\b\)?", lambda m: f"*({powers(m)})", out)
    if out == code:
        return code
    out, n = re.subn(r"float R = sqrt\((.*)\);", r"""float R2 = \1;
  float inverseR = inversesqrt(max(R2, 1e-37));
  float R = R2*inverseR;""", out)
    return out if n == 1 else code


def direct_shader(kernel, source_order, head, function, gradient=False, vectors=1):
    """(GLSL for P2P with any kernel, the C function for the constants in it, their number)"""
    constants = _Constants()
    if vectors > 1:
        numbers, variables = len(source_numbers(source_order)), list(kernel.variables)
        parts = _source_ops(kernel, source_order)
        ops = [constants.extract(sum((_scaled(e, s + 1 + (k > 0), variables) for s, e in zip(parts, each)),
                                     sp.Integer(0))) for k, each in enumerate(zip(*parts.values()))]
        rows = coefficients(ops, list(sp.MatrixSymbol("S", numbers, 1)))
        code = _glsl_body(_printer(), "g", sp.Matrix([e for row in rows for e in row]), variables, operator="=")
        code = re.sub(r"\bconstants\[(\d+)\]", rf"{_CONSTANT}\1", _with_inverse(code))
        text = "\n".join([
            *(f"layout(constant_id = {i + 2}) const float {_CONSTANT}{i} = 1.0;" for i in range(len(constants.found))),
            _functions(code), f"void sourceCoefficients(vec3 d, out float g[{4 * numbers}]) {{",
            *(f"  float {v} = d.{c};" for v, c in zip(variables, "xyz")), code, "}", ""])
        text += kifmm._several(_P2P_SETS, vectors, numbers, 1)
        return for_sets(head + text, vectors), constants.c_function(function), len(constants.found)
    particles = _particles(kernel, kernel, source_order, constants, gradient)[0]
    direct = kifmm.direct_sums(source_order).replace(*_SKIP)
    return (head + particles(len(constants.found)) + direct, constants.c_function(function), len(constants.found))


def _particles(kernel, near, source_order, constants, gradient):
    """What the shaders need of the kernel, for direct sums and for expansions, as functions of how many constants
    there are, which is known once both exist."""
    variables, printer = list(kernel.variables), _printer()

    def body(parts, components=None):
        """parts: {order of the source: potential, field, ...}. Dividing order s by H^s puts all in the same unit."""
        ops = [constants.extract(sum((_scaled(e, s + 1 + (k > 0) + (k > 3), variables) for s, e in zip(parts, each)),
                                     sp.Integer(0)))
               for k, each in list(enumerate(zip(*parts.values())))[:components]]
        code = _glsl_body(printer, "F", sp.Matrix(ops), variables)
        code = _with_inverse(code)
        code = re.sub(r"\bconstants\[(\d+)\]", rf"{_CONSTANT}\1", code)
        lines = [f"  float {v} = d.{c};" for v, c in zip(variables, "xyz")]
        return "\n".join(lines + [f"  F[{k}] = 0.0;" for k in range(len(ops))] + [code])

    def text(k):
        sources = _source_ops(k, source_order, gradient, variables)
        kinds = [sources] + [{s: ops} for s, ops in sources.items()] * (len(sources) > 1)
        bodies = [dict(POTENTIAL=body(kind, 1), FIELD=body(kind)) for kind in kinds]
        charge = body({0: _ops_P2P(k, True, True, 0, variables=variables, gradient=gradient)})
        n = 10 if gradient else 4
        filled = _fill(_KERNEL, NUMBERS=len(source_numbers(source_order)), CHARGE=charge,
                       FUNCTIONS=_functions("\n".join([charge, *(c for b in bodies for c in b.values())])),
                       SOURCES=kifmm.each_kind(_SOURCES, "float sourcePotential(", bodies))
        filled = _fill(filled, OUTPUTS=n,
                       RESULT="PART(" + ", ".join([*(f"F[{i}]" for i in range(n)), *["0.0"] * (-n % 4)]) + ")")
        return lambda n: "".join(f"layout(constant_id = {i + 2}) const float {_CONSTANT}{i} = 1.0;\n"
                                 for i in range(n)) + filled

    far = text(kernel)
    return (far if near is kernel else text(near)), far


def _shaders(kernel, orders, source_order, near, gradient=False):
    """({name: GLSL}, the C function for the constants in it, their number)"""
    constants = _Constants()
    direct, particles = _particles(kernel, near, source_order, constants, gradient)
    n = len(constants.found)
    direct, particles = direct(n), particles(n)

    def head(p):
        lines = ["#version 450", f"// Generated by fmmgen: FMM by interpolation, {f'order {p}' if p else 'P2P'}.",
                 "#define COMPLEX 0", f"#define GRADIENT {int(gradient)}"]
        if p:
            lines += [f"const uint ORDER = {p}u;      // points along an edge",
                      f"const uint SURFACE = {p**3}u;  // in total", "const uint STRIDE = SURFACE;"]
        return "\n".join(lines) + "\n" + kifmm._COMMON

    texts = {"P2P": head(None) + direct + kifmm.direct_sums(source_order).replace(*_SKIP)}
    for p in orders:
        m2l = head(p) + kifmm._M2L_COMMON
        texts.update({f"{k}_{p}": t for k, t in {
            "P2M": head(p) + _p2m(p, source_order), "P2S": head(p) + particles + kifmm._P2S,
            "S2P": head(p) + particles + kifmm._S2P, "SHIFT": head(p) + _SHIFT,
            "forward": m2l + kifmm._FORWARD, "product": m2l + kifmm._PRODUCT, "inverse": m2l + kifmm._INVERSE,
            "L2P": head(p) + _polynomial(p, 2 + gradient) + (_L2P_GRADIENT if gradient else _L2P)}.items()})
    return texts, constants.c_function("fmmgen_interpolation_constants"), n
