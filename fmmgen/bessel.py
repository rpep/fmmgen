"""The modified Bessel functions K0 and K1, which C++ compilers do not all have, and Fortran and GLSL lack.

Up to x = 2 from their series at 0, with w = x^2/4,

    K0 = sum_k w^k / k!^2 (H_k - log(x/2) - gamma),
    K1 = 1/x + x/2 sum_k w^k / (k! (k+1)!) (log(x/2) + gamma - (H_k + H_(k+1)) / 2),

with the harmonic numbers H_k, and beyond as exp(-x) / sqrt(x) times a polynomial of t = 4/x - 1, fitted at Chebyshev
points. The relative error is below 2e-15 up to x = 700, and below 2e-6 in single precision up to x = 80. Beyond that
exp(-x) runs out of range and they become 0.
"""
import math

import numpy as np
import sympy as sp

_K0_FAR = [
    1.2185953385133905, -0.031071461824889898, 0.0030328918102627113, -0.0004797690567328844,
    9.956054792466011e-05, -2.473520542848972e-05, 7.0022377776472354e-06, -2.1911673837417864e-06,
    7.428430680863342e-07, -2.689759865539584e-07, 1.0266057487973019e-07, -4.1056738724915364e-08,
    1.7902060143687665e-08, -8.025205604904476e-09, 2.2120358587711888e-09, -6.643878631843235e-10,
    1.9632122484351887e-09, -1.2366923277096287e-09, -6.13945904009317e-10, 4.3927260002107633e-10,
    2.889904815815699e-10, -1.7597528809195706e-10]
_K0_FAR_SINGLE = [
    1.2185953302796027, -0.031071447367836423, 0.0030331495262600956, -0.00047995674715343496,
    9.831780428167593e-05, -2.4088339678095412e-05, 8.853803646224048e-06, -2.9827135345202866e-06]
_K1_FAR = [
    1.363151890371342, 0.10334973775386565, -0.00556672988006082, 0.0007357241548718385, -0.00013959022011346224,
    3.2843866502355955e-05, -8.961198796205966e-06, 2.7300301043527215e-06, -9.067774956896138e-07,
    3.230567198853934e-07, -1.2171111254116978e-07, 4.815434679085478e-08, -2.0750670896396213e-08,
    9.213894020289533e-09, -2.5887978063524e-09, 7.966242798504094e-10, -2.17513288712739e-09,
    1.3615859404460648e-09, 6.677145127578851e-10, -4.77441121785095e-10, -3.1756371994308864e-10,
    1.9273808087540517e-10]
_K1_FAR_SINGLE = [
    1.3631519003181627, 0.10334972057025359, -0.00556704141039783, 0.0007359473820389142,
    -0.00013808642703846513, 3.207374494489142e-05, -1.1206273929881e-05, 3.6742938402880317e-06]


def _near(nu, terms):
    """Coefficients of the two series in w: that without the logarithm, and that which multiplies it."""
    plain, log, harmonic = [], [], 0.0
    for k in range(terms):
        size = 1 / (math.factorial(k) * math.factorial(k + nu))
        plain.append(size * (harmonic - np.euler_gamma) if nu == 0 else
                     size * (np.euler_gamma - harmonic - 0.5 / (k + 1)))
        log.append(-size if nu == 0 else size)
        harmonic += 1 / (k + 1)
    return plain, log


def _nested(coefficients, variable, number):
    """The polynomial in nested form, one line for each few terms."""
    text = number(coefficients[-1])
    for c in reversed(coefficients[:-1]):
        text = f"{number(c)} + {variable}*({text})"
    return text


def _function(nu, language):
    single = language == "glsl"
    fortran = language == "fortran"
    far = globals()[f"_K{nu}_FAR" + "_SINGLE" * single]
    plain, log = _near(nu, 7 if single else 13)

    def number(v):
        text = f"{v:.9e}" if single else repr(float(v))
        if fortran:
            return text.replace("e", "d") if "e" in text else text + "d0"
        return text
    # A log b + c, with b multiplied out as that is all K1 needs beyond K0.
    parts = [_nested(plain, "w", number), _nested(log, "w", number), _nested(far, "t", number)]
    near = "a + l*b" if nu == 0 else ("1.0d0/x + 0.5d0*x*(a + l*b)" if fortran else "1.0/x + 0.5*x*(a + l*b)")
    return parts, near


def _wrap(text, indent, end=""):
    lines, line = [], indent
    for piece in text.split(" "):
        if len(line) + len(piece) > 100:
            lines.append(line.rstrip() + end)
            line = indent + "  "
        line += piece + " "
    return "\n".join([*lines, line.rstrip()])


def definitions(language):
    """{name: text} of besselK0 and besselK1 for "c", "c++", "fortran" or "glsl"."""
    out = {}
    tiny = ["    if (x < 1.0d-30) then", "      value = 1.0d0/x", "      return", "    end if"]
    for nu in (0, 1):
        (a, b, f), near = _function(nu, language)
        name = f"besselK{nu}"
        if language == "fortran":
            out[name] = "\n".join([
                f"pure function {name}(x) result(value)", "  real(wp), intent(in) :: x",
                "  real(wp) :: value, w, l, a, b, t", "  if (x <= 2.0d0) then", "    w = 0.25d0*x*x",
                "    l = log(0.5d0*x)", *(tiny if nu else []),
                _wrap(f"a = {a}", "    ", " &"), _wrap(f"b = {b}", "    ", " &"),
                f"    value = {near}", "  else", "    t = 4.0d0/x - 1.0d0",
                _wrap(f"value = {f}", "    ", " &"), "    value = value*exp(-x)/sqrt(x)", "  end if",
                f"end function {name}", ""])
            continue
        real, start = ("float", "") if language == "glsl" else ("double", "static inline ")
        out[name] = "\n".join([
            f"{start}{real} {name}({real} x) {{", "  if (x <= 2.0) {", f"    {real} w = 0.25*x*x, l = log(0.5*x);",
            *(["    if (x < 1e-30) return 1.0/x;"] if nu else []),
            _wrap(f"{real} a = {a};", "    "), _wrap(f"{real} b = {b};", "    "), f"    return {near};", "  }",
            f"  {real} t = 4.0/x - 1.0;", _wrap(f"{real} f = {f};", "  "), "  return f*exp(-x)/sqrt(x);", "}", ""])
    return out


def needed(text, language):
    """The definitions that some generated code needs, to be put before it."""
    found = [d for name, d in definitions(language).items() if f"{name}(" in text]
    if not found or language in ("fortran", "glsl"):
        return "\n".join(found)
    texts = definitions(language).values()
    return "\n".join(["#ifndef FMMGEN_BESSEL_K", "#define FMMGEN_BESSEL_K", *texts, "#endif", ""])


def besselk(nu, x):
    """K0 or K1 of an array."""
    x = np.asarray(x, dtype=float)
    plain, log = _near(int(nu), 13)
    near, far = np.clip(x, None, 2.0), np.clip(x, 2.0, None)
    with np.errstate(divide="ignore", invalid="ignore", under="ignore"):
        w = near**2 / 4
        small = np.polyval(plain[::-1], w) + np.log(near / 2) * np.polyval(log[::-1], w)
        if nu == 1:
            small = 1 / near + np.where(near > 0, near / 2 * small, 0.0)
        large = np.polyval(globals()[f"_K{int(nu)}_FAR"][::-1], 4 / far - 1) * np.exp(-far) / np.sqrt(far)
    return np.where(x <= 2, small, large)


class _BesselK(sp.Function):
    nargs = 1

    def _eval_evalf(self, prec):
        return sp.besselk(self.nu, self.args[0])._eval_evalf(prec)

    def _eval_is_positive(self):
        return self.args[0].is_positive

    def _latex(self, printer, exp=None):
        return f"K_{self.nu}" + (f"^{{{exp}}}" if exp else "") + rf"\left({printer._print(self.args[0])}\right)"


class besselK0(_BesselK):
    """K0, for expressions of kernels. Unlike those of `sympy.besselk`, its derivatives need K0 and K1 only, and
    all of their terms have the same sign, so that none cancel."""
    nu = 0

    def fdiff(self, argindex=1):
        return -besselK1(self.args[0])


class besselK1(_BesselK):
    """K1: see `besselK0`."""
    nu = 1

    def fdiff(self, argindex=1):
        z = self.args[0]
        return -besselK0(z) - besselK1(z) / z


def _lowered(nu, z):
    """K of any integer order, from K0 and K1."""
    n = abs(int(nu))
    a, b = besselK0(z), besselK1(z)
    for k in range(1, n):
        a, b = b, a + 2 * k / z * b
    return a if n == 0 else b


def rewrite(e):
    """e, with K0 and K1 for `sympy.besselk` of integer order."""
    return e.replace(lambda f: isinstance(f, sp.besselk) and f.args[0].is_Integer, lambda f: _lowered(*f.args))


NUMPY = {"besselK0": lambda x: besselk(0, x), "besselK1": lambda x: besselk(1, x)}
